use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use log::debug;
use rayon::prelude::*;

use crate::clustering::clusterer::Partitioning;
use crate::clustering::graph_partition::Partition;
use crate::embedding::features::ContigFeatures;
use crate::markers::ContigMarkers;
use crate::quality::{Quality, Scorer, edge_spread};
use crate::refine::rung::Bars;

mod contest;

pub use contest::combine;

// Two neighbouring rungs often clear the bar within a few bins of each other, and each keeps whole
// genomes the other cuts, so both go to the arbiter. A third only adds fused candidates.
const KEPT_RUNGS: usize = 2;

pub fn top_rungs_per_arm(ladder: Vec<Partitioning>, judge: &Judge) -> Vec<Partitioning> {
    let mut arms: Vec<((Partition, u64), Vec<Partitioning>)> = Vec::new();
    for held in ladder {
        let key = (held.arm, held.seed);
        match arms.iter_mut().find(|(seen, _)| *seen == key) {
            Some((_, entries)) => entries.push(held),
            None => arms.push((key, vec![held])),
        }
    }
    arms.into_iter()
        .flat_map(|(_, entries)| top_rungs(entries, judge))
        .collect()
}

pub struct Judge<'a> {
    pub quality: &'a dyn Scorer,
    pub contigs: &'a [usize],
    pub lengths: &'a [usize],
    pub bars: Bars,
    pub depth: &'a ContigFeatures<'a>,
    pub markers: &'a ContigMarkers,
}

impl Judge<'_> {
    pub(crate) fn score(&self, positions: &[usize]) -> Quality {
        self.quality.score(&self.mapped(positions))
    }

    pub(crate) fn mapped(&self, positions: &[usize]) -> Vec<usize> {
        positions.iter().map(|at| self.contigs[*at]).collect()
    }

    pub(crate) fn passes(&self, positions: &[usize]) -> bool {
        self.clears(self.score(positions))
    }

    fn clears(&self, quality: Quality) -> bool {
        let floor = self.bars.reported().completeness;
        quality.completeness >= floor
            && quality.contamination <= self.bars.tier()
            && quality.score(self.bars.worth) >= floor
    }

    pub(crate) fn bases(&self, positions: impl IntoIterator<Item = usize>) -> usize {
        positions
            .into_iter()
            .map(|at| self.lengths[self.contigs[at]])
            .sum()
    }

    // The markers cannot see a genome's own marker-free contigs, so a larger candidate that holds
    // most of the winner and reads level with it inside one standard error keeps them.
    fn wider(
        &self,
        taken: &[usize],
        worth: f64,
        offered: &Offered,
        claimed: &HashSet<usize>,
        backed: impl Fn(usize) -> bool,
    ) -> Option<usize> {
        if worth <= 0.0 {
            return None;
        }
        let size = self.bases(taken.iter().copied());
        let held = taken.iter().copied().collect::<HashSet<_>>();
        taken
            .iter()
            .flat_map(|at| offered.holders[at].iter().copied())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .filter(|rival| offered.worth[*rival] > 0.0 && backed(*rival))
            .filter(|rival| offered.found[*rival].iter().all(|at| !claimed.contains(at)))
            .map(|rival| (rival, self.bases(offered.found[rival].iter().copied())))
            .filter(|(rival, bases)| {
                *bases > size
                    && 2 * self.bases(
                        offered.found[*rival]
                            .iter()
                            .copied()
                            .filter(|at| held.contains(at)),
                    ) >= size
            })
            .filter(|(rival, _)| self.level(taken, offered, *rival))
            .max_by_key(|(rival, bases)| (*bases, Reverse(*rival)))
            .map(|(rival, _)| rival)
    }

    fn level(&self, taken: &[usize], offered: &Offered, rival: usize) -> bool {
        let taken = self.mapped(taken);
        let found = self.mapped(&offered.found[rival]);
        let set = self.quality.score(&found).set;
        let worth = self.quality.score_on(&taken, set).score(self.bars.worth);
        let spread = edge_spread([
            (1.0, self.quality.points_on(&found, self.bars.worth, set)),
            (-1.0, self.quality.points_on(&taken, self.bars.worth, set)),
        ]);
        offered.worth[rival].powi(2) - worth.powi(2) >= -spread
    }
}

pub(crate) struct Offered {
    pub(crate) found: Vec<Vec<usize>>,
    worth: Vec<f64>,
    pub(crate) holders: HashMap<usize, Vec<usize>>,
}

// The ladder arrives in codelength order and the sort is stable, so codelength breaks a tie.
pub fn top_rungs(ladder: Vec<Partitioning>, judge: &Judge) -> Vec<Partitioning> {
    let bars = judge.bars.counted();
    let mut scored = ladder
        .into_par_iter()
        .map(|held| {
            let count = held
                .cluster_map
                .par_iter()
                .filter(|(_, members)| judge.score(members).clears(bars))
                .count();
            debug!(
                "Rung: {} communities ({count} over the bar)",
                held.cluster_map.len()
            );
            (count, held)
        })
        .collect::<Vec<_>>();
    scored.sort_by_key(|(count, _)| Reverse(*count));
    scored
        .into_iter()
        .take(KEPT_RUNGS)
        .map(|(_, held)| held)
        .collect()
}

pub(crate) fn candidates(ladder: &[Partitioning]) -> Vec<(Vec<usize>, Vec<usize>)> {
    let mut found = BTreeMap::<Vec<usize>, Vec<usize>>::new();
    for (arm, held) in ladder.iter().enumerate() {
        for members in held.cluster_map.values() {
            let arms = found.entry(members.clone()).or_default();
            if arms.last() != Some(&arm) {
                arms.push(arm);
            }
        }
    }
    found.into_iter().collect()
}
