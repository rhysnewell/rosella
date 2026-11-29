use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use ndarray::Array2;

use super::coverage_table::CoverageTable;
use crate::learned::windows::WINDOW;

pub const CONTIGS: &str = "contigs.tsv";
pub const TABLE: &str = "coverage.tsv.gz";
const SUFFIX: &str = ".depth.zst";
const PER_CONTIG: usize = 8 + 8 + 4;
const LEVEL: i32 = 3;

#[derive(PartialEq)]
pub struct Contigs {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
}

pub struct Depth {
    pub means: Vec<f64>,
    pub variances: Vec<f64>,
    pub reads: Vec<u32>,
}

pub fn path(directory: &Path, name: &str) -> PathBuf {
    directory.join(format!("{name}{SUFFIX}"))
}

impl Contigs {
    pub fn read(directory: &Path) -> Result<Self> {
        let path = directory.join(CONTIGS);
        let (mut names, mut lengths) = (Vec::new(), Vec::new());
        let file = File::open(&path).with_context(|| format!("opening {}", path.display()))?;
        for (at, line) in BufReader::new(file).lines().enumerate().skip(1) {
            let line = line?;
            let length = line
                .split_once('\t')
                .and_then(|(name, length)| Some((name, length.parse().ok()?)));
            let Some((name, length)) = length else {
                bail!(
                    "{} line {} holds no contig and length",
                    path.display(),
                    at + 1
                );
            };
            names.push(name.to_string());
            lengths.push(length);
        }
        Ok(Self { names, lengths })
    }

    pub fn keep(&self, directory: &Path) -> Result<()> {
        if directory.join(CONTIGS).is_file() {
            if *self != Self::read(directory)? {
                bail!(
                    "{} holds depth for other contigs than these BAMs. Remove it or name another \
                     --depth-directory",
                    directory.display()
                );
            }
            return Ok(());
        }
        let rows = self
            .names
            .iter()
            .zip(&self.lengths)
            .map(|(name, length)| format!("{name}\t{length}\n"))
            .collect::<String>();
        crate::report_sink::write_atomically(&directory.join(CONTIGS), |mut file| {
            Ok(file.write_all(format!("contig\tlength\n{rows}").as_bytes())?)
        })
    }

    pub fn windows(&self) -> usize {
        self.lengths
            .iter()
            .map(|length| length.div_ceil(WINDOW))
            .sum()
    }
}

// The per-contig columns come before the windows, so a table is read without decoding them.
pub fn write(path: &Path, depth: &Depth, windows: &[u8]) -> Result<()> {
    packed(path, |encoder| {
        let columns = depth.means.iter().chain(&depth.variances);
        for value in columns {
            encoder.write_all(&value.to_le_bytes())?;
        }
        for reads in &depth.reads {
            encoder.write_all(&reads.to_le_bytes())?;
        }
        encoder.write_all(windows)?;
        Ok(())
    })
}

pub(super) fn packed(path: &Path, fill: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    crate::report_sink::write_atomically(path, |file| {
        let mut encoder = zstd::Encoder::new(file, LEVEL)?;
        fill(&mut encoder)?;
        encoder.finish()?;
        Ok(())
    })
}

pub fn read(path: &Path, contigs: usize) -> Result<Depth> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut bytes = vec![0; PER_CONTIG * contigs];
    zstd::Decoder::new(file)?
        .read_exact(&mut bytes)
        .with_context(|| format!("{} holds fewer than {contigs} contigs", path.display()))?;
    let (floats, reads) = bytes.split_at(16 * contigs);
    let floats = floats
        .as_chunks::<8>()
        .0
        .iter()
        .map(|value| f64::from_le_bytes(*value))
        .collect::<Vec<_>>();
    let (means, variances) = floats.split_at(contigs);
    Ok(Depth {
        means: means.to_vec(),
        variances: variances.to_vec(),
        reads: reads
            .as_chunks::<4>()
            .0
            .iter()
            .map(|value| u32::from_le_bytes(*value))
            .collect(),
    })
}

pub fn windows(path: &Path, contigs: &Contigs) -> Result<Vec<u8>> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut bytes = Vec::new();
    zstd::Decoder::new(file)?.read_to_end(&mut bytes)?;
    let (head, windows) = (PER_CONTIG * contigs.names.len(), 2 * contigs.windows());
    if bytes.len() != head + windows {
        bail!(
            "{} holds {} bytes where {} contigs and {} windows need {}",
            path.display(),
            bytes.len(),
            contigs.names.len(),
            windows / 2,
            head + windows
        );
    }
    bytes.drain(..head);
    Ok(bytes)
}

pub fn merged(directory: &Path, contigs: &Contigs, names: &[String]) -> Result<CoverageTable> {
    if names.is_empty() {
        bail!("{} holds no sample depth", directory.display());
    }
    let mut seen = std::collections::HashSet::new();
    if let Some(name) = names.iter().find(|name| !seen.insert(*name)) {
        bail!("two samples are both named {name}");
    }
    let rows = contigs.names.len();
    let mut table = Array2::zeros((rows, 2 * names.len()));
    for (sample, name) in names.iter().enumerate() {
        let depth = read(&path(directory, name), rows)?;
        for (row, (mean, variance)) in depth.means.iter().zip(&depth.variances).enumerate() {
            table[[row, 2 * sample]] = *mean;
            table[[row, 2 * sample + 1]] = *variance;
        }
    }
    Ok(CoverageTable::new(
        contigs.names.clone(),
        contigs.lengths.clone(),
        names.to_vec(),
        table,
    ))
}

// Samples are taken in name order, so a directory filled one sample at a time reads the same
// however it was filled.
pub fn kept(directory: &Path) -> Result<CoverageTable> {
    let mut names = std::fs::read_dir(directory)
        .with_context(|| format!("reading {}", directory.display()))?
        .map(|entry| Ok(entry?.file_name()))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .filter_map(|name| name.into_string().ok())
        // macOS leaves a hidden ._ twin beside each file on drives without extended attributes.
        .filter(|name| !name.starts_with('.'))
        .filter_map(|name| name.strip_suffix(SUFFIX).map(str::to_string))
        .collect::<Vec<_>>();
    names.sort();
    merged(directory, &Contigs::read(directory)?, &names)
}
