use std::{
    collections::BTreeMap,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
    sync::{Mutex, MutexGuard, OnceLock, PoisonError},
    time::{Duration, Instant},
};

use anyhow::Result;
use log::debug;

pub const TIMINGS_FILE: &str = "timings.tsv";

#[derive(Default)]
struct Stage {
    calls: u32,
    wall: Duration,
    cpu: Duration,
    peak: u64,
}

struct Ledger {
    stages: BTreeMap<&'static str, Stage>,
    open: BTreeMap<&'static str, u32>,
    watches: Vec<Option<u64>>,
    cpu_at: Duration,
    idle_peak: u64,
    run_peak: u64,
}

// CPU since the last scope boundary is shared over the scopes open across it, so stages side by
// side split the cores. The memory peak goes whole to each of them.
impl Ledger {
    fn settle(&mut self) {
        let now = process_cpu();
        let spent = now.saturating_sub(self.cpu_at);
        self.cpu_at = now;
        let peak = interval_peak();
        self.run_peak = self.run_peak.max(peak);
        for watched in self.watches.iter_mut().flatten() {
            *watched = (*watched).max(peak);
        }
        let open = self.open.values().sum::<u32>();
        if open == 0 {
            self.idle_peak = self.idle_peak.max(peak);
            return;
        }
        for (name, scopes) in &self.open {
            self.stages.entry(name).or_default().cpu += spent * *scopes / open;
        }
    }

    fn watch(&mut self) -> usize {
        self.settle();
        match self.watches.iter().position(Option::is_none) {
            Some(free) => {
                self.watches[free] = Some(0);
                free
            }
            None => {
                self.watches.push(Some(0));
                self.watches.len() - 1
            }
        }
    }

    fn peak_of(&mut self, watch: usize) -> u64 {
        self.settle();
        self.watches[watch].unwrap_or_default()
    }

    fn unwatch(&mut self, watch: usize) -> u64 {
        self.settle();
        self.watches[watch].take().unwrap_or_default()
    }
}

static LEDGER: Mutex<Ledger> = Mutex::new(Ledger {
    stages: BTreeMap::new(),
    open: BTreeMap::new(),
    watches: Vec::new(),
    cpu_at: Duration::ZERO,
    idle_peak: 0,
    run_peak: 0,
});
static START: OnceLock<Instant> = OnceLock::new();

fn ledger() -> MutexGuard<'static, Ledger> {
    LEDGER.lock().unwrap_or_else(PoisonError::into_inner)
}

fn process_cpu() -> Duration {
    let (user, sys) = user_and_sys();
    user + sys
}

fn rusage() -> Option<libc::rusage> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::zeroed();
    // SAFETY: getrusage fills the struct it is pointed at.
    let filled = unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) } == 0;
    // SAFETY: a zeroed rusage is valid, and getrusage filled it.
    filled.then(|| unsafe { usage.assume_init() })
}

fn user_and_sys() -> (Duration, Duration) {
    let time = |at: libc::timeval| Duration::new(at.tv_sec as u64, at.tv_usec as u32 * 1000);
    rusage().map_or((Duration::ZERO, Duration::ZERO), |usage| {
        (time(usage.ru_utime), time(usage.ru_stime))
    })
}

fn megabytes(bytes: u64) -> f64 {
    bytes as f64 / (1024.0 * 1024.0)
}

// macOS keeps an interval peak apart from the one wait4 reads, so it is reset at each boundary.
#[cfg(target_os = "macos")]
fn interval_peak() -> u64 {
    unsafe extern "C" {
        fn proc_reset_footprint_interval(pid: libc::c_int) -> libc::c_int;
    }
    let mut info = std::mem::MaybeUninit::<libc::rusage_info_v4>::zeroed();
    // SAFETY: proc_pid_rusage fills the struct it is pointed at, and a zeroed one is valid.
    unsafe {
        let pid = libc::getpid();
        let read = libc::proc_pid_rusage(pid, libc::RUSAGE_INFO_V4, info.as_mut_ptr().cast());
        proc_reset_footprint_interval(pid);
        if read == 0 {
            info.assume_init().ri_interval_max_phys_footprint
        } else {
            0
        }
    }
}

#[cfg(not(target_os = "macos"))]
const RSS_SAMPLE: Duration = Duration::from_millis(20);

// Linux has one high water mark and wait4 reads it at exit, so it is never reset. An interval
// that raised it peaked there, and any other interval reads the sampled resident size.
#[cfg(not(target_os = "macos"))]
fn interval_peak() -> u64 {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    static SAMPLED: AtomicU64 = AtomicU64::new(0);
    static HIGH_WATER: AtomicU64 = AtomicU64::new(0);
    static SAMPLER: std::sync::Once = std::sync::Once::new();
    SAMPLER.call_once(|| {
        let _ = std::thread::Builder::new()
            .name("rss-sampler".into())
            .spawn(|| {
                loop {
                    SAMPLED.fetch_max(resident(), Relaxed);
                    std::thread::sleep(RSS_SAMPLE);
                }
            });
    });
    let now = resident();
    let sampled = SAMPLED.swap(now, Relaxed);
    let high = high_water();
    if high > HIGH_WATER.swap(high, Relaxed) {
        high
    } else {
        sampled.max(now)
    }
}

#[cfg(not(target_os = "macos"))]
fn resident() -> u64 {
    let statm = std::fs::read_to_string("/proc/self/statm").unwrap_or_default();
    let pages = statm
        .split_whitespace()
        .nth(1)
        .and_then(|pages| pages.parse::<u64>().ok())
        .unwrap_or(0);
    // SAFETY: sysconf only reads a system setting.
    pages * unsafe { libc::sysconf(libc::_SC_PAGESIZE) } as u64
}

#[cfg(not(target_os = "macos"))]
fn high_water() -> u64 {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let high_water = status
        .lines()
        .find_map(|line| line.strip_prefix("VmHWM:"))
        .and_then(|kb| kb.trim().trim_end_matches("kB").trim().parse::<u64>().ok());
    high_water.unwrap_or_else(|| rusage().map_or(0, |usage| usage.ru_maxrss as u64)) * 1024
}

pub const STAGE_COLUMNS: &str = "stage\tseconds\tuser_seconds\tsys_seconds\tpeak_rss_mb";

pub struct Stopwatch {
    started: Instant,
    user: Duration,
    sys: Duration,
    watch: usize,
}

impl Stopwatch {
    pub fn start() -> Self {
        let watch = ledger().watch();
        let (user, sys) = user_and_sys();
        Self {
            started: Instant::now(),
            user,
            sys,
            watch,
        }
    }

    pub fn row(&self, stage: &str) -> String {
        let peak = ledger().peak_of(self.watch);
        let (user, sys) = user_and_sys();
        format!(
            "{stage}\t{:.3}\t{:.3}\t{:.3}\t{:.1}",
            self.started.elapsed().as_secs_f64(),
            user.saturating_sub(self.user).as_secs_f64(),
            sys.saturating_sub(self.sys).as_secs_f64(),
            megabytes(peak)
        )
    }
}

impl Drop for Stopwatch {
    fn drop(&mut self) {
        ledger().unwatch(self.watch);
    }
}

pub fn stages_path(directory: &Path, sample: &str) -> PathBuf {
    directory.join(format!("{sample}.timings.tsv"))
}

// A rerun replaces only the stage it repeats, so depth remade from a kept BAM keeps the
// mapping's row.
pub fn timed<T>(path: &Path, stage: &str, run: impl FnOnce() -> Result<T>) -> Result<T> {
    let watch = Stopwatch::start();
    let done = run()?;
    record(path, &watch.row(stage))?;
    Ok(done)
}

pub fn record(path: &Path, row: &str) -> Result<()> {
    let stage = row.split('\t').next().unwrap_or_default();
    let kept = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => String::new(),
        Err(error) => return Err(error.into()),
    };
    let mut rows = kept
        .lines()
        .skip(1)
        .filter(|line| line.split('\t').next() != Some(stage))
        .chain([row])
        .collect::<Vec<_>>();
    rows.insert(0, STAGE_COLUMNS);
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    crate::report_sink::write_atomically(path, |mut file| {
        Ok(file.write_all(format!("{}\n", rows.join("\n")).as_bytes())?)
    })
}

pub fn start() {
    let _ = START.set(Instant::now());
}

pub struct Scope {
    name: &'static str,
    started: Instant,
    watch: usize,
}

impl Drop for Scope {
    fn drop(&mut self) {
        let elapsed = self.started.elapsed();
        let mut ledger = ledger();
        let peak = ledger.unwatch(self.watch);
        if let Some(scopes) = ledger.open.get_mut(self.name) {
            *scopes -= 1;
            if *scopes == 0 {
                ledger.open.remove(self.name);
            }
        }
        let stage = ledger.stages.entry(self.name).or_default();
        stage.calls += 1;
        stage.wall += elapsed;
        stage.peak = stage.peak.max(peak);
    }
}

// Stages must not nest inside one another. They may run concurrently, in which case the
// accumulated time is thread seconds and `report` divides by that rather than by the wall.
pub fn scope(name: &'static str) -> Scope {
    let mut ledger = ledger();
    let watch = ledger.watch();
    *ledger.open.entry(name).or_default() += 1;
    Scope {
        name,
        started: Instant::now(),
        watch,
    }
}

type Row = (&'static str, Option<u32>, Duration, Duration, u64);

pub fn report(path: impl AsRef<Path>) -> Result<()> {
    let (rows, share_of) = rows();
    crate::report_sink::write_atomically(path.as_ref(), |file| {
        let mut out = BufWriter::new(file);
        writeln!(
            out,
            "stage\tcalls\tseconds\tpercent\tcpu_seconds\tpeak_rss_mb"
        )?;
        for (name, calls, elapsed, cpu, peak) in &rows {
            let percent = if share_of.is_zero() {
                0.0
            } else {
                elapsed.as_secs_f64() / share_of.as_secs_f64() * 100.0
            };
            writeln!(
                out,
                "{}\t{}\t{:.3}\t{:.1}\t{:.3}\t{:.1}",
                name,
                calls.map_or_else(String::new, |calls| calls.to_string()),
                elapsed.as_secs_f64(),
                percent,
                cpu.as_secs_f64(),
                megabytes(*peak)
            )?;
            debug!(
                "{} {:.3}s {:.1}% {:.3}s cpu {:.1} MB peak{}",
                name,
                elapsed.as_secs_f64(),
                percent,
                cpu.as_secs_f64(),
                megabytes(*peak),
                calls.map_or_else(String::new, |calls| format!(" over {calls} calls"))
            );
        }
        out.flush()?;
        Ok(())
    })
}

fn rows() -> (Vec<Row>, Duration) {
    let total = START.get().map(Instant::elapsed).unwrap_or_default();
    let mut ledger = ledger();
    ledger.settle();
    let total_cpu = ledger.cpu_at;
    let measured = ledger
        .stages
        .values()
        .map(|stage| stage.wall)
        .sum::<Duration>();
    let measured_cpu = ledger
        .stages
        .values()
        .map(|stage| stage.cpu)
        .sum::<Duration>();
    let mut rows = ledger
        .stages
        .iter()
        .map(|(name, stage)| (*name, Some(stage.calls), stage.wall, stage.cpu, stage.peak))
        .collect::<Vec<_>>();
    rows.sort_by(|left, right| right.2.cmp(&left.2).then(left.0.cmp(right.0)));
    rows.push((
        "unaccounted",
        None,
        total.saturating_sub(measured),
        total_cpu.saturating_sub(measured_cpu),
        ledger.idle_peak,
    ));
    rows.push(("total", None, total, total_cpu, ledger.run_peak));
    (rows, measured.max(total))
}
