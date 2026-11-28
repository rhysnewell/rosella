use anyhow::Result;

use crate::clustering::clusterer::Partitioning;
use crate::progress::{self, Stage};
use crate::recover::ladder::combine;
use crate::recover::recover_engine::RecoverEngine;
use crate::recover::recover_engine::weight::Settled;
use crate::refine::splitter::Refined;

pub const PARTITION: &str = "partition";

impl RecoverEngine {
    // Finished bin sets stand in for a partition, so their contest is the first pass. The run's
    // own set comes first and teaches the markers, as given bins do.
    pub(super) fn offered_partition(&self, contigs: &[usize]) -> Result<Settled> {
        let long = self.long_end(contigs);
        let arms = self.candidate_arms(&contigs[..long]);
        let own = || arms[0].cluster_map.values().map(Vec::as_slice);
        self.quality
            .learn_checkm(own(), self.settings.bars.quality());
        self.quality.learn_multicopy(own());
        let voters = (0..arms.len()).collect::<Vec<_>>();
        let partitioning = self.contest("contest", &arms, &voters, contigs);
        let weighed = self.weighed(&partitioning, contigs)?;
        self.learn_multicopy(&partitioning, contigs);
        Ok(self.settled(partitioning, weighed, contigs, long))
    }

    // The refine cycle reads markers alone, which cannot see a genome's own marker-free contigs,
    // so its bins go back to the vote beside every offered set.
    pub(super) fn revote(&self, refined: &mut Refined, contigs: &[usize]) {
        let long = &contigs[..self.long_end(contigs)];
        let mut arms = vec![self.unscored(
            std::mem::take(&mut refined.bins),
            std::mem::take(&mut refined.unbinned),
        )];
        arms.extend(self.candidate_arms(long));
        // The run's own finished set speaks with the bins refined from it, not as one more binner.
        let voters = std::iter::once(0)
            .chain(0..arms.len() - 1)
            .collect::<Vec<_>>();
        let combined = self.contest("revote", &arms, &voters, contigs);
        refined.bins = combined.cluster_map;
        refined.unbinned = combined.outliers;
    }

    fn contest(
        &self,
        name: &str,
        arms: &[Partitioning],
        voters: &[usize],
        contigs: &[usize],
    ) -> Partitioning {
        let bar = progress::spinning(Stage::CombiningBins);
        bar.set_message(match name {
            "revote" => format!("{} sets and the refined bins", self.candidates.len()),
            _ => format!("{} sets", self.candidates.len()),
        });
        let combined = self.with_judge(contigs, |judge| combine(arms, voters, judge));
        progress::done(&bar);
        if let Some(report) = &self.stages {
            report.combined(name, arms, &combined, contigs);
        }
        combined.partitioning
    }
}
