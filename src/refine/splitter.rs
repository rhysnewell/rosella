use std::collections::{BTreeMap, HashMap};

use log::debug;
use rayon::prelude::*;

use crate::{
    clustering::graph_partition::Partition,
    embedding::{features::ContigFeatures, knn::KnnSettings},
    quality::Scorer,
    refine::bar::describe_levels,
    refine::bin_stats::{BinStats, Thresholds, bin_stats},
    refine::bisect,
    refine::gates::{Rejections, TriggerCounts},
    refine::proposal::Proposal,
    seeds::Seeds,
};

mod accept;

#[derive(Debug, Clone, Copy)]
pub struct RefineSettings {
    pub piece: usize,
    pub max_bin_size: usize,
    pub knn: KnnSettings,
    pub refine: bool,
    pub seeds: Seeds,
    pub max_contamination: Option<f64>,
    pub partition: Partition,
}

pub struct Refined {
    pub bins: BTreeMap<usize, Vec<usize>>,
    pub unbinned: Vec<usize>,
    pub splits: usize,
}

struct Judges<'a> {
    assembly: &'a crate::embedding::Graph,
    quality: &'a dyn Scorer,
    contamination: HashMap<usize, f64>,
}

struct Round<'t> {
    stats: &'t BTreeMap<usize, BinStats>,
    thresholds: &'t Thresholds,
    eligible: usize,
}

#[derive(Default)]
struct Tally {
    rejections: Rejections,
    triggers: TriggerCounts,
}

pub struct Refiner<'a> {
    features: ContigFeatures<'a>,
    settings: RefineSettings,
    judges: Judges<'a>,
    refined: Refined,
    next_bin_id: usize,
}

impl<'a> Refiner<'a> {
    pub fn new(
        features: ContigFeatures<'a>,
        settings: RefineSettings,
        bins: BTreeMap<usize, Vec<usize>>,
        unbinned: Vec<usize>,
        assembly: &'a crate::embedding::Graph,
        quality: &'a dyn Scorer,
    ) -> Self {
        let next_bin_id = bins.keys().max().map_or(1, |id| id + 1);
        Self {
            features,
            settings,
            judges: Judges {
                assembly,
                quality,
                contamination: HashMap::new(),
            },
            refined: Refined {
                bins,
                unbinned,
                splits: 0,
            },
            next_bin_id,
        }
    }

    pub fn with_contamination(mut self, contamination: HashMap<usize, f64>) -> Self {
        self.judges.contamination = contamination;
        self
    }

    pub fn run(mut self) -> Refined {
        if !self.settings.refine {
            return self.refined;
        }
        let stats = self.bin_stats();
        let thresholds = Thresholds::from_bins(stats.values());
        let pending = self.refined.bins.keys().copied().collect::<Vec<_>>();
        let eligible = self
            .refined
            .bins
            .values()
            .filter(|bin| bisect::eligible(&self.features, bin, self.settings.piece))
            .count();
        let context = Round {
            stats: &stats,
            thresholds: &thresholds,
            eligible,
        };
        // Proposing is the whole embed pipeline per bin and reads nothing another bin
        // writes, so it fans out. Applying stays in bin order, which is what fixes the ids.
        let progress = crate::progress::hold(crate::progress::counted(
            crate::progress::Stage::RefiningBins,
            pending.len() as u64,
        ));
        let proposals = pending
            .par_iter()
            .map(|bin_id| {
                let proposal = self.propose(*bin_id, &context);
                progress.inc(1);
                proposal
            })
            .collect::<Vec<_>>();
        crate::progress::done(&progress);
        let mut tally = Tally::default();
        for (bin_id, proposal) in pending.into_iter().zip(proposals) {
            if self.apply(bin_id, proposal, &mut tally) {
                self.refined.splits += 1;
            }
        }
        debug!(
            "Refine: {} splits, {} bins, {} unbinned contigs",
            self.refined.splits,
            self.refined.bins.len(),
            self.refined.unbinned.len()
        );
        debug!("Splits refused: {}", tally.rejections);
        debug!("Split levels: {}", describe_levels(&thresholds));
        debug!("Bar reached by: {}", tally.triggers);
        self.refined
    }

    // Every bin, since the levels a bin is judged against are a quantile over all of them.
    fn bin_stats(&self) -> BTreeMap<usize, BinStats> {
        let _timer = crate::timing::scope("bin_stats");
        let seed = self.settings.seeds.seed;
        self.refined
            .bins
            .par_iter()
            .filter_map(|(bin_id, indices)| {
                bin_stats(&self.features, indices, seed).map(|stats| (*bin_id, stats))
            })
            .collect()
    }

    fn apply(&mut self, bin_id: usize, proposal: Proposal, tally: &mut Tally) -> bool {
        let outcome = match proposal {
            Proposal::TooFewContigs => {
                tally.rejections.too_few_contigs += 1;
                return false;
            }
            Proposal::NoTrigger => {
                tally.rejections.no_trigger += 1;
                return false;
            }
            Proposal::NoClustering(trigger) => {
                tally.triggers.record(trigger);
                tally.rejections.no_clustering += 1;
                return false;
            }
            Proposal::Rejected(trigger, rejection) => {
                tally.triggers.record(trigger);
                tally.rejections.record(rejection);
                return false;
            }
            Proposal::Accepted(trigger, outcome) => {
                tally.triggers.record(trigger);
                outcome
            }
        };

        self.refined.bins.remove(&bin_id);
        for sub_bin in outcome.kept {
            self.refined.bins.insert(self.next_bin_id, sub_bin);
            self.next_bin_id += 1;
        }
        self.refined.unbinned.extend(outcome.unbinned);
        true
    }
}
