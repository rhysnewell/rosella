use std::rc::Rc;

use anyhow::{Result, ensure};
use ndarray::Array2;

use crate::learned::VIEWS_PER_STEP;
use crate::learned::device::loss::{Kind, Loss};
use crate::learned::device::net::DeviceNet;
use crate::learned::device::{Device, Ptr, Table, current, spread};
use crate::learned::loss::Mates;
use crate::learned::net::Net;
use crate::learned::towers::{Towers, depth_drop, lift};

type Losses = (f64, Vec<(f64, usize)>);

fn upload(
    device: &Device,
    at: Ptr,
    features: &Array2<f32>,
    (rows, width): (usize, usize),
) -> Result<Table> {
    ensure!(
        features.nrows() <= rows && features.ncols() == width,
        "a batch of {} by {} does not fit the device tables",
        features.nrows(),
        features.ncols()
    );
    device.upload(at, features.as_slice().expect("a batch is contiguous"))?;
    Ok(Table::new(at, features.nrows(), width))
}

pub struct Trainer {
    device: Rc<Device>,
    joint: DeviceNet,
    depth: DeviceNet,
    loss: Loss,
    split: usize,
    width: usize,
    features: Ptr,
    joined: Ptr,
}

impl Trainer {
    pub fn new(towers: &Towers, decay: f64) -> Result<Option<Self>> {
        let Some(device) = current() else {
            return Ok(None);
        };
        let (rows, split) = (VIEWS_PER_STEP, towers.split);
        let joint = DeviceNet::new(device.clone(), &towers.joint, rows, decay, Some(split))?;
        let depth = DeviceNet::new(device.clone(), &towers.depth, rows, decay, None)?;
        let width = split + depth.input_width();
        let floats = |count: usize| device.alloc(count * size_of::<f32>());
        Ok(Some(Self {
            features: floats(rows * width)?,
            joined: floats(rows * joint.input_width())?,
            loss: Loss::new(device.clone(), rows, Kind::PerPositive)?,
            joint,
            depth,
            split,
            width,
            device,
        }))
    }

    fn launch(
        &mut self,
        (features, labels, mates): (&Array2<f32>, &[u32], &Mates),
        drop: Option<(f32, u64)>,
        temperature: f32,
    ) -> Result<()> {
        let device = self.device.clone();
        let table = upload(
            &device,
            self.features,
            features,
            (VIEWS_PER_STEP, self.width),
        )?;
        let rows = table.rows;
        self.loss.prepare(labels, mates)?;
        let below = depth_drop(drop);
        self.depth.forward(table.cols_from(self.split), below)?;
        let depth = self.depth.output();
        let joined = Table::new(self.joined, rows, self.split + depth.cols);
        device.join(
            spread(rows * joined.cols),
            table.at,
            self.width as i32,
            self.split as i32,
            depth.at,
            depth.cols as i32,
            lift(),
            joined.at,
            rows as i32,
        )?;
        self.joint.forward(joined, drop)?;
        let gradient = self.joint.gradient();
        self.loss
            .launch(self.joint.output(), temperature, gradient)?;
        self.joint.backward(Some(self.split))?;
        let count = rows * depth.cols;
        let (from, to) = (self.joint.input_gradient, self.depth.gradient);
        device.scaled_copy(spread(count), from, to, count as i32, lift())?;
        self.depth.backward(None)
    }

    pub fn gradients(
        &mut self,
        batch: (&Array2<f32>, &[u32], &Mates),
        drop: Option<(f32, u64)>,
        temperature: f32,
    ) -> Result<Losses> {
        self.launch(batch, drop, temperature)?;
        self.loss.read()
    }

    pub fn step(
        &mut self,
        batch: (&Array2<f32>, &[u32], &Mates),
        drop: Option<(f32, u64)>,
        (rate, momentum): (f64, f64),
        temperature: f32,
    ) -> Result<Losses> {
        self.launch(batch, drop, temperature)?;
        self.joint.update(rate, momentum)?;
        self.depth.update(rate, momentum)?;
        self.loss.read()
    }

    pub fn grads(&self) -> Result<[Vec<Vec<f32>>; 2]> {
        Ok([self.joint.grads()?, self.depth.grads()?])
    }

    pub fn copy_into(&self, towers: &mut Towers) -> Result<()> {
        self.joint.copy_into(&mut towers.joint)?;
        self.depth.copy_into(&mut towers.depth)
    }
}

pub struct Single {
    device: Rc<Device>,
    net: DeviceNet,
    loss: Loss,
    features: Ptr,
    rows: usize,
}

impl Single {
    pub fn new(net: &Net, rows: usize, decay: f64) -> Result<Option<Self>> {
        let Some(device) = current() else {
            return Ok(None);
        };
        let trained = DeviceNet::new(device.clone(), net, rows, decay, None)?;
        Ok(Some(Self {
            features: device.alloc(rows * trained.input_width() * size_of::<f32>())?,
            loss: Loss::new(device.clone(), rows, Kind::Supervised)?,
            net: trained,
            rows,
            device,
        }))
    }

    fn launch(&mut self, features: &Array2<f32>, labels: &[u32], temperature: f32) -> Result<()> {
        let shape = (self.rows, self.net.input_width());
        let table = upload(&self.device, self.features, features, shape)?;
        self.loss.prepare(labels, &Mates::default())?;
        self.net.forward(table, None)?;
        let gradient = self.net.gradient();
        self.loss.launch(self.net.output(), temperature, gradient)?;
        self.net.backward(None)
    }

    pub fn gradients(
        &mut self,
        features: &Array2<f32>,
        labels: &[u32],
        temperature: f32,
    ) -> Result<Losses> {
        self.launch(features, labels, temperature)?;
        self.loss.read()
    }

    pub fn step(
        &mut self,
        features: &Array2<f32>,
        labels: &[u32],
        (rate, momentum): (f64, f64),
        temperature: f32,
    ) -> Result<Losses> {
        self.launch(features, labels, temperature)?;
        self.net.update(rate, momentum)?;
        self.loss.read()
    }

    pub fn grads(&self) -> Result<Vec<Vec<f32>>> {
        self.net.grads()
    }

    pub fn copy_into(&self, net: &mut Net) -> Result<()> {
        self.net.copy_into(net)
    }
}

// Rows go up in chunks a 4 GB card holds beside both towers' activations.
const EMBED_CHUNK: usize = 8192;

// The device stays open through a run, so each embedding gives back what it took.
pub fn embed(towers: &Towers, input: ndarray::ArrayView2<f32>) -> Result<Option<Array2<f32>>> {
    let Some(device) = current() else {
        return Ok(None);
    };
    let mark = device.mark();
    let embedded = embed_on(&device, towers, input);
    let released = device.release(mark);
    let embedded = embedded?;
    released?;
    Ok(Some(embedded))
}

fn embed_on(
    device: &Rc<Device>,
    towers: &Towers,
    input: ndarray::ArrayView2<f32>,
) -> Result<Array2<f32>> {
    let rows = EMBED_CHUNK.min(input.nrows()).max(1);
    let mut depth = DeviceNet::inference(device.clone(), &towers.depth, rows)?;
    let mut joint = DeviceNet::inference(device.clone(), &towers.joint, rows)?;
    depth.hold_running(&towers.depth)?;
    joint.hold_running(&towers.joint)?;
    let (split, width) = (towers.split, input.ncols());
    let floats = |count: usize| device.alloc(count * size_of::<f32>());
    let (features, joined) = (floats(rows * width)?, floats(rows * joint.input_width())?);
    let mut out = Array2::zeros((input.nrows(), towers.joint.width()));
    for (chunk, mut target) in input
        .axis_chunks_iter(ndarray::Axis(0), rows)
        .zip(out.axis_chunks_iter_mut(ndarray::Axis(0), rows))
    {
        let table = upload(device, features, &chunk.to_owned(), (rows, width))?;
        depth.infer(table.cols_from(split))?;
        let below = depth.output();
        let into = Table::new(joined, table.rows, split + below.cols);
        device.join(
            spread(table.rows * into.cols),
            table.at,
            width as i32,
            split as i32,
            below.at,
            below.cols as i32,
            lift(),
            into.at,
            table.rows as i32,
        )?;
        joint.infer(into)?;
        let embedded = device.download::<f32>(joint.output().at, table.rows * target.ncols())?;
        let dim = target.dim();
        target.assign(&ndarray::ArrayView2::from_shape(dim, &embedded)?);
    }
    Ok(out)
}
