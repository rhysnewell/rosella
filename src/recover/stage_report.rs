use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use anyhow::Result;
use log::warn;

use crate::clustering::clusterer::Partitioning;
use crate::recover::ladder::Combined;

pub struct StageReport {
    directory: PathBuf,
    passes: AtomicUsize,
    names: Vec<String>,
}

impl StageReport {
    pub fn create(directory: &Path, names: Vec<String>) -> Result<Self> {
        std::fs::create_dir_all(directory)?;
        Ok(Self {
            directory: directory.to_path_buf(),
            passes: AtomicUsize::new(0),
            names,
        })
    }

    pub fn next_pass(&self) -> usize {
        self.passes.fetch_add(1, Ordering::Relaxed)
    }

    pub fn partitioning(&self, name: &str, held: &Partitioning, contigs: &[usize]) {
        let rows = held
            .cluster_map
            .iter()
            .flat_map(|(bin, members)| members.iter().map(move |at| (*bin, contigs[*at])));
        self.write(name, rows);
    }

    pub fn contest(
        &self,
        name: &str,
        arms: &[Partitioning],
        chosen: &Partitioning,
        contigs: &[usize],
    ) {
        for (at, held) in arms.iter().enumerate() {
            self.partitioning(&format!("{name}_offered{at}"), held, contigs);
        }
        self.partitioning(&format!("{name}_combined"), chosen, contigs);
    }

    pub fn combined(
        &self,
        name: &str,
        arms: &[Partitioning],
        combined: &Combined,
        contigs: &[usize],
    ) {
        self.contest(name, arms, &combined.partitioning, contigs);
        let offers = combined.offers.iter().enumerate().map(|(at, offer)| {
            let arms = offer.arms.iter().map(usize::to_string).collect::<Vec<_>>();
            let first = offer
                .first
                .map_or("", |at| self.names[contigs[at]].as_str());
            format!(
                "{at}\t{}\t{first}\t{}\t{:.2}\t{:.2}\t{:.2}\t{}\t{:?}",
                arms.join(","),
                offer.contigs,
                offer.quality.completeness,
                offer.quality.contamination,
                offer.worth,
                offer.support,
                offer.standing
            )
        });
        self.table(
            &format!("{name}_offers"),
            "candidate\tarms\tfirst\tcontigs\tcompleteness\tcontamination\tworth\tsupport\tstanding",
            offers,
        );
        let picks = combined.picks.iter().enumerate().map(|(bin, pick)| {
            format!(
                "{bin}\t{}\t{}\t{:.2}\t{}",
                pick.popped, pick.taken, pick.worth, pick.contigs
            )
        });
        self.table(
            &format!("{name}_picks"),
            "bin\tpopped\ttaken\tworth\tcontigs",
            picks,
        );
    }

    pub fn bins(&self, name: &str, bins: &BTreeMap<usize, Vec<usize>>) {
        let rows = bins
            .iter()
            .flat_map(|(bin, members)| members.iter().map(move |contig| (*bin, *contig)));
        self.write(name, rows);
    }

    fn write(&self, name: &str, rows: impl Iterator<Item = (usize, usize)>) {
        let lines = rows.map(|(bin, contig)| format!("{}\t{bin}", self.names[contig]));
        self.table(name, "contig\tbin", lines);
    }

    pub fn table(&self, name: &str, header: &str, rows: impl Iterator<Item = String>) {
        let path = self.directory.join(format!("{name}.tsv"));
        let written = File::create(&path)
            .map_err(anyhow::Error::from)
            .and_then(|file| {
                let mut out = BufWriter::new(file);
                writeln!(out, "{header}")?;
                for row in rows {
                    writeln!(out, "{row}")?;
                }
                out.flush()?;
                Ok(())
            });
        if let Err(error) = written {
            warn!("Stage report {}: {error}", path.display());
        }
    }
}
