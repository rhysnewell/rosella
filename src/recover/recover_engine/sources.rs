use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::Result;

use super::RecoverEngine;
use super::offered::PARTITION;
use crate::refine::owners::{heir, top};
use crate::rows::bases;

pub const SOURCES_FILE: &str = "bin_sources.tsv";
pub const ENSEMBLE_FILE: &str = "ensemble_info.tsv";

struct Match {
    bin: usize,
    jaccard: f64,
}

impl RecoverEngine {
    pub(super) fn write_sources(&self, labelled: &[(String, Vec<usize>)]) -> Result<()> {
        let lengths = self.lengths();
        let owners = self.owners(lengths);
        let path = Path::new(&self.output_directory).join(SOURCES_FILE);
        let mut sink = BufWriter::new(std::fs::File::create(path)?);
        let columns = self
            .candidates
            .iter()
            .map(|set| format!("\t{0}_bin\t{0}_jaccard", set.name))
            .collect::<String>();
        writeln!(sink, "bin\tcontigs\tbp\torigin\torigin_jaccard{columns}")?;
        let mut credit = HashMap::<&str, (usize, usize)>::new();
        for (name, contigs) in labelled {
            let bp = bases(lengths, contigs);
            let matches = matches(&owners, contigs, lengths, bp);
            let (origin, jaccard) = self.origin(&matches);
            let entry = credit.entry(origin).or_default();
            entry.0 += 1;
            entry.1 += bp;
            write!(
                sink,
                "{name}\t{}\t{bp}\t{origin}\t{jaccard:.4}",
                contigs.len()
            )?;
            for (set, found) in self.candidates.iter().zip(&matches) {
                match found {
                    Some(found) => {
                        write!(sink, "\t{}\t{:.4}", set.bins[found.bin].0, found.jaccard)?
                    }
                    None => write!(sink, "\t\t0.0000")?,
                }
            }
            writeln!(sink)?;
        }
        sink.flush()?;
        self.write_ensemble(&credit)
    }

    fn owners(&self, lengths: &[usize]) -> Vec<(Vec<u32>, Vec<usize>)> {
        self.candidates
            .iter()
            .map(|set| {
                let mut owner = vec![u32::MAX; lengths.len()];
                for (bin, (_, contigs)) in set.bins.iter().enumerate() {
                    for contig in contigs {
                        owner[*contig] = bin as u32;
                    }
                }
                let bases = set
                    .bins
                    .iter()
                    .map(|(_, contigs)| bases(lengths, contigs))
                    .collect::<Vec<usize>>();
                (owner, bases)
            })
            .collect()
    }

    fn origin(&self, matches: &[Option<Match>]) -> (&str, f64) {
        let best = top(
            matches
                .iter()
                .enumerate()
                .filter_map(|(set, found)| Some((set, found.as_ref()?.jaccard))),
            f64::total_cmp,
        );
        match best {
            Some((set, jaccard)) if jaccard > 0.5 => (self.candidates[set].name.as_str(), jaccard),
            Some((_, jaccard)) => (PARTITION, jaccard),
            None => (PARTITION, 0.0),
        }
    }

    fn write_ensemble(&self, credit: &HashMap<&str, (usize, usize)>) -> Result<()> {
        let lengths = self.lengths();
        let path = Path::new(&self.output_directory).join(ENSEMBLE_FILE);
        let mut sink = BufWriter::new(std::fs::File::create(path)?);
        writeln!(
            sink,
            "set\toffered_bins\toffered_bp\torigin_bins\torigin_bp"
        )?;
        let (bins, bp) = credit.get(PARTITION).copied().unwrap_or_default();
        writeln!(sink, "{PARTITION}\t\t\t{bins}\t{bp}")?;
        for set in &self.candidates {
            let offered = set
                .bins
                .iter()
                .map(|(_, contigs)| bases(lengths, contigs))
                .sum::<usize>();
            let (bins, bp) = credit.get(set.name.as_str()).copied().unwrap_or_default();
            writeln!(
                sink,
                "{}\t{}\t{offered}\t{bins}\t{bp}",
                set.name,
                set.bins.len()
            )?;
        }
        sink.flush()?;
        Ok(())
    }
}

fn matches(
    owners: &[(Vec<u32>, Vec<usize>)],
    contigs: &[usize],
    lengths: &[usize],
    bp: usize,
) -> Vec<Option<Match>> {
    owners
        .iter()
        .map(|(owner, sizes)| {
            let bin_of =
                |contig: usize| (owner[contig] != u32::MAX).then_some(owner[contig] as usize);
            heir(contigs, bin_of, |contig| lengths[contig]).map(|(bin, held)| Match {
                bin,
                jaccard: held as f64 / (bp + sizes[bin] - held) as f64,
            })
        })
        .collect()
}
