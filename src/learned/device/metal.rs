use std::cell::RefCell;
use std::collections::HashMap;
use std::ffi::c_void;
use std::ptr::NonNull;

use anyhow::{Result, anyhow, bail, ensure};
use objc2::AnyThread;
use objc2::rc::{Retained, autoreleasepool};
use objc2::runtime::{NSObjectProtocol, ProtocolObject};
use objc2::sel;
use objc2_foundation::NSString;
use objc2_metal::{
    MTLBuffer, MTLCommandBuffer, MTLCommandBufferStatus, MTLCommandEncoder, MTLCommandQueue,
    MTLCompileOptions, MTLComputeCommandEncoder, MTLComputePipelineState,
    MTLCreateSystemDefaultDevice, MTLDevice, MTLLibrary, MTLMathFloatingPointFunctions,
    MTLMathMode, MTLResourceOptions, MTLSize,
};
use objc2_metal_performance_shaders::{
    MPSDataType, MPSMatrix, MPSMatrixDescriptor, MPSMatrixMultiplication,
};

use crate::learned::device::{Launch, Plain, Ptr, Table, spread};

const SOURCE: &str = concat!(
    include_str!("kernels.metal"),
    "\n",
    include_str!("nearest.metal")
);
// A handle is the buffer's index above this bit and a byte offset below, so the shared code adds
// offsets to it as it does to a CUDA pointer.
const SHIFT: u32 = 40;
const SKINNY: usize = 16;

type Buffer = Retained<ProtocolObject<dyn MTLBuffer>>;
type Pipeline = Retained<ProtocolObject<dyn MTLComputePipelineState>>;
type Encoder = Retained<ProtocolObject<dyn MTLComputeCommandEncoder>>;
type Commands = Retained<ProtocolObject<dyn MTLCommandBuffer>>;
type Key = (bool, bool, usize, usize, usize, u32, u32);

trait Bind {
    fn bind(&self, device: &Device, encoder: &Encoder, index: usize);
}

impl Bind for Ptr {
    fn bind(&self, device: &Device, encoder: &Encoder, index: usize) {
        let (buffer, offset) = device.resolve(*self);
        // SAFETY: the buffer is one the device holds, and the kernel reads it from this offset.
        unsafe { encoder.setBuffer_offset_atIndex(Some(&buffer), offset, index) };
    }
}

macro_rules! scalar {
    ($($kind:ty),*) => {$(
        impl Bind for $kind {
            fn bind(&self, _: &Device, encoder: &Encoder, index: usize) {
                let bytes = NonNull::from(self).cast::<c_void>();
                // SAFETY: the bytes are this value's own, and Metal copies them before returning.
                unsafe { encoder.setBytes_length_atIndex(bytes, size_of::<$kind>(), index) };
            }
        }
    )*};
}

scalar!(i32, u64, f32);

macro_rules! metal_kernels {
    ($($name:ident($($arg:ident: $kind:ty),*);)*) => {
        struct Kernels {
            $($name: Pipeline,)*
            dot: Pipeline,
        }

        impl Kernels {
            fn load(
                device: &ProtocolObject<dyn MTLDevice>,
                library: &ProtocolObject<dyn MTLLibrary>,
            ) -> Result<Self> {
                Ok(Self {
                    $($name: pipeline(device, library, stringify!($name))?,)*
                    dot: pipeline(device, library, "dot")?,
                })
            }
        }

        impl Device {
            $(
                #[allow(clippy::too_many_arguments)] // one argument per kernel parameter
                pub(crate) fn $name(&self, launch: Launch, $($arg: $kind),*) -> Result<()> {
                    self.dispatch(&self.kernels.$name, launch, &[$(&$arg as &dyn Bind),*])
                }
            )*
        }
    };
}

kernels!(metal_kernels);

fn pipeline(
    device: &ProtocolObject<dyn MTLDevice>,
    library: &ProtocolObject<dyn MTLLibrary>,
    name: &str,
) -> Result<Pipeline> {
    let function = library
        .newFunctionWithName(&NSString::from_str(name))
        .ok_or_else(|| anyhow!("the Metal library has no {name}"))?;
    device
        .newComputePipelineStateWithFunction_error(&function)
        .map_err(|error| anyhow!("{name}: {error}"))
}

#[derive(Default)]
struct Pending {
    commands: Option<Commands>,
    encoder: Option<Encoder>,
}

pub(crate) struct Device {
    device: Retained<ProtocolObject<dyn MTLDevice>>,
    queue: Retained<ProtocolObject<dyn MTLCommandQueue>>,
    kernels: Kernels,
    buffers: RefCell<Vec<Buffer>>,
    pending: RefCell<Pending>,
    products: RefCell<HashMap<Key, Retained<MPSMatrixMultiplication>>>,
}

impl Device {
    pub(crate) fn missing() -> Option<String> {
        MTLCreateSystemDefaultDevice()
            .is_none()
            .then(|| "no Metal device".to_string())
    }

    pub(crate) fn new() -> Result<(Self, String)> {
        let device = MTLCreateSystemDefaultDevice().ok_or_else(|| anyhow!("no Metal device"))?;
        let queue = device
            .newCommandQueue()
            .ok_or_else(|| anyhow!("no Metal command queue"))?;
        let options = MTLCompileOptions::new();
        // Fast math would reorder the compensated sums away and round exp and log loosely.
        if options.respondsToSelector(sel!(setMathMode:)) {
            options.setMathMode(MTLMathMode::Safe);
            options.setMathFloatingPointFunctions(MTLMathFloatingPointFunctions::Precise);
        } else {
            #[allow(deprecated)] // the math mode setter arrived in macOS 15
            options.setFastMathEnabled(false);
        }
        let library = device
            .newLibraryWithSource_options_error(&NSString::from_str(SOURCE), Some(&options))
            .map_err(|error| anyhow!("the Metal kernels did not compile: {error}"))?;
        let kernels = Kernels::load(&device, &library)?;
        let name = device.name().to_string();
        let null = device
            .newBufferWithLength_options(16, MTLResourceOptions::StorageModeShared)
            .ok_or_else(|| anyhow!("no Metal buffer"))?;
        Ok((
            Self {
                device,
                queue,
                kernels,
                buffers: RefCell::new(vec![null]),
                pending: RefCell::new(Pending::default()),
                products: RefCell::new(HashMap::new()),
            },
            name,
        ))
    }

    fn resolve(&self, at: Ptr) -> (Buffer, usize) {
        let index = (at.0 >> SHIFT) as usize;
        let offset = (at.0 & ((1 << SHIFT) - 1)) as usize;
        (self.buffers.borrow()[index].clone(), offset)
    }

    fn fits(&self, at: Ptr, bytes: usize) -> Result<(Buffer, usize)> {
        let (buffer, offset) = self.resolve(at);
        ensure!(
            offset + bytes <= buffer.length(),
            "{bytes} bytes overrun a Metal buffer of {}",
            buffer.length()
        );
        Ok((buffer, offset))
    }

    fn host(&self, at: Ptr, bytes: usize) -> Result<*mut u8> {
        let (buffer, offset) = self.fits(at, bytes)?;
        // SAFETY: fits holds the offset inside the buffer's shared memory.
        Ok(unsafe { buffer.contents().cast::<u8>().as_ptr().add(offset) })
    }

    pub(crate) fn alloc(&self, bytes: usize) -> Result<Ptr> {
        let buffer = self
            .device
            .newBufferWithLength_options(bytes.max(16), MTLResourceOptions::StorageModeShared)
            .ok_or_else(|| anyhow!("Metal could not hold {bytes} bytes"))?;
        // SAFETY: the buffer was made at least this many bytes long.
        unsafe { std::ptr::write_bytes(buffer.contents().cast::<u8>().as_ptr(), 0, bytes) };
        let mut buffers = self.buffers.borrow_mut();
        buffers.push(buffer);
        Ok(Ptr(((buffers.len() - 1) as u64) << SHIFT))
    }

    pub(crate) fn mark(&self) -> usize {
        self.buffers.borrow().len()
    }

    // Buffers are named by their place in the list, so only the newest are ever let go.
    pub(crate) fn release(&self, mark: usize) -> Result<()> {
        self.flush()?;
        self.buffers.borrow_mut().truncate(mark);
        Ok(())
    }

    // Memory is shared, so a copy is a plain one once the device has finished what it was given.
    // Offsets are only four byte aligned, so a copy moves bytes rather than values.
    pub(crate) fn upload<T: Plain>(&self, at: Ptr, values: &[T]) -> Result<()> {
        self.flush()?;
        let bytes = size_of_val(values);
        let to = self.host(at, bytes)?;
        // SAFETY: host holds the bytes inside the buffer, and the device has finished with it.
        unsafe { std::ptr::copy_nonoverlapping(values.as_ptr().cast::<u8>(), to, bytes) };
        Ok(())
    }

    pub(crate) fn download<T: Plain>(&self, at: Ptr, len: usize) -> Result<Vec<T>> {
        self.flush()?;
        let bytes = len * size_of::<T>();
        let from = self.host(at, bytes)?;
        let mut values = vec![T::default(); len];
        // SAFETY: host holds the bytes inside the buffer, and Plain takes any bytes they hold.
        unsafe { std::ptr::copy_nonoverlapping(from, values.as_mut_ptr().cast::<u8>(), bytes) };
        Ok(values)
    }

    pub(crate) fn wide(&self) -> bool {
        false
    }

    // Metal has no f64, so the kernels leave a row's sums in f32.
    pub(crate) fn sums(&self, at: Ptr, len: usize) -> Result<Vec<f64>> {
        let sums = self.download::<f32>(at, len)?;
        Ok(sums.into_iter().map(f64::from).collect())
    }

    fn commands(&self) -> Result<Commands> {
        let mut pending = self.pending.borrow_mut();
        if pending.commands.is_none() {
            let commands = self
                .queue
                .commandBuffer()
                .ok_or_else(|| anyhow!("no Metal command buffer"))?;
            pending.commands = Some(commands);
        }
        Ok(pending.commands.clone().expect("opened above"))
    }

    fn encoder(&self) -> Result<Encoder> {
        let commands = self.commands()?;
        let mut pending = self.pending.borrow_mut();
        if pending.encoder.is_none() {
            let encoder = commands
                .computeCommandEncoder()
                .ok_or_else(|| anyhow!("no Metal compute encoder"))?;
            pending.encoder = Some(encoder);
        }
        Ok(pending.encoder.clone().expect("opened above"))
    }

    fn close_encoder(&self) {
        if let Some(encoder) = self.pending.borrow_mut().encoder.take() {
            encoder.endEncoding();
        }
    }

    fn flush(&self) -> Result<()> {
        self.close_encoder();
        let Some(commands) = self.pending.borrow_mut().commands.take() else {
            return Ok(());
        };
        commands.commit();
        commands.waitUntilCompleted();
        if commands.status() != MTLCommandBufferStatus::Completed {
            let error = commands
                .error()
                .map_or_else(|| "no error given".to_string(), |error| error.to_string());
            bail!("a Metal command buffer failed: {error}");
        }
        Ok(())
    }

    fn dispatch(&self, pipeline: &Pipeline, launch: Launch, args: &[&dyn Bind]) -> Result<()> {
        let encoder = self.encoder()?;
        encoder.setComputePipelineState(pipeline);
        for (index, arg) in args.iter().enumerate() {
            arg.bind(self, &encoder, index);
        }
        let size = |width, height| MTLSize {
            width,
            height,
            depth: 1,
        };
        encoder.dispatchThreadgroups_threadsPerThreadgroup(
            size(launch.groups.0 as usize, launch.groups.1 as usize),
            size(launch.threads as usize, 1),
        );
        Ok(())
    }

    fn matrix(&self, table: Table) -> Retained<MPSMatrix> {
        let (buffer, offset) = self.resolve(table.at);
        // SAFETY: a descriptor is plain sizes, and product has checked them against the buffer.
        let descriptor = unsafe {
            MPSMatrixDescriptor::matrixDescriptorWithRows_columns_rowBytes_dataType(
                table.rows,
                table.cols,
                table.stride * size_of::<f32>(),
                MPSDataType::Float32,
            )
        };
        // SAFETY: the buffer is one the device holds, and the descriptor fits it from the offset.
        unsafe {
            MPSMatrix::initWithBuffer_offset_descriptor(
                MPSMatrix::alloc(),
                &buffer,
                offset,
                &descriptor,
            )
        }
    }

    fn skinny_product(
        &self,
        alpha: f32,
        (a, a_turned): (Table, bool),
        (b, b_turned): (Table, bool),
        beta: f32,
        c: Table,
        inner: usize,
    ) -> Result<()> {
        let strides = |table: Table, turned: bool| match turned {
            true => (1, table.stride as i32),
            false => (table.stride as i32, 1),
        };
        let ((a_rows, a_cols), (b_rows, b_cols)) = (strides(a, a_turned), strides(b, b_turned));
        let (m, n, k) = (c.rows as i32, c.cols as i32, inner as i32);
        self.dispatch(
            &self.kernels.dot,
            spread(c.rows * c.cols),
            &[
                &a.at,
                &a_rows,
                &a_cols,
                &b.at,
                &b_rows,
                &b_cols,
                &c.at,
                &(c.stride as i32),
                &m,
                &n,
                &k,
                &alpha,
                &beta,
            ],
        )
    }

    pub(crate) fn product(
        &self,
        alpha: f32,
        (a, a_turned): (Table, bool),
        (b, b_turned): (Table, bool),
        beta: f32,
        c: Table,
    ) -> Result<()> {
        for table in [a, b, c] {
            self.fits(table.at, table.bytes())?;
        }
        let inner = if a_turned { a.rows } else { a.cols };
        if c.rows.min(c.cols).min(inner) < SKINNY {
            return self.skinny_product(alpha, (a, a_turned), (b, b_turned), beta, c, inner);
        }
        self.close_encoder();
        let commands = self.commands()?;
        let key = (
            a_turned,
            b_turned,
            c.rows,
            c.cols,
            inner,
            alpha.to_bits(),
            beta.to_bits(),
        );
        let kernel = self
            .products
            .borrow_mut()
            .entry(key)
            // SAFETY: the kernel holds only the shape and scalars it is given.
            .or_insert_with(|| unsafe {
                MPSMatrixMultiplication::initWithDevice_transposeLeft_transposeRight_resultRows_resultColumns_interiorColumns_alpha_beta(
                    MPSMatrixMultiplication::alloc(),
                    &self.device,
                    a_turned,
                    b_turned,
                    c.rows,
                    c.cols,
                    inner,
                    f64::from(alpha),
                    f64::from(beta),
                )
            })
            .clone();
        // SAFETY: each table was checked against its buffer above, and the command buffer is open.
        autoreleasepool(|_| unsafe {
            kernel.encodeToCommandBuffer_leftMatrix_rightMatrix_resultMatrix(
                &commands,
                &self.matrix(a),
                &self.matrix(b),
                &self.matrix(c),
            );
        });
        Ok(())
    }
}

impl Drop for Device {
    fn drop(&mut self) {
        let _ = self.flush();
    }
}
