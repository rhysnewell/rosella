use std::collections::HashSet;

use anyhow::Result;
use log::debug;
use ndarray::s;

use crate::clustering::clusterer::Partitioning;
use crate::embedding::Graph;
use crate::embedding::knn::KnnGraph;
use crate::quality::Scorer;

use crate::recover::recover_engine::RecoverEngine;
use crate::recover::strains::{Depths, split_strains};
use crate::refine::dissolve::{PoolSearcher, PoolView, RoundParams};
use crate::refine::finished::Finished;
use crate::refine::splitter::{RefineSettings, Refined, Refiner};

impl RecoverEngine {
    fn split_bins(&self, partitioning: Partitioning, assembly: &Graph) -> Result<Refined> {
        let settings = &self.settings;
        let refine = RefineSettings {
            piece: settings.bars.piece(),
            max_bin_size: settings.lengths.max_bin,
            knn: settings.knn,
            seed: settings.seed,
            max_contamination: self.given.as_ref().and_then(|given| given.budget),
            partition: settings.partition,
        };
        let contamination = self.given.as_ref().map(|given| given.contamination.clone());
        Refiner::new(
            self.features(),
            refine,
            partitioning.cluster_map,
            partitioning.outliers,
            assembly,
            &self.quality,
        )
        .with_contamination(contamination.unwrap_or_default())
        .run()
    }

    pub(super) fn refine_clusters(
        &self,
        partitioning: Partitioning,
        assembly: &Graph,
        induced: &KnnGraph,
    ) -> Result<Refined> {
        let mut refined = match self.settings.cycle.refine {
            true => self.split_bins(partitioning, assembly)?,
            false => Refined {
                bins: partitioning.cluster_map,
                unbinned: partitioning.outliers,
                splits: 0,
            },
        };
        self.split_strains(&mut refined);

        let finished = self.dissolve_stage(&mut refined, induced)?;
        self.shed_stage(&mut refined, finished);

        for contigs in refined.bins.values_mut() {
            contigs.sort_unstable();
        }
        Ok(refined)
    }

    fn split_strains(&self, refined: &mut Refined) {
        let lengths = &self.tables.coverage.contig_lengths;
        let depths = self.tables.coverage.table.slice(s![.., ..;2]);
        let scored = refined
            .bins
            .values()
            .map(|members| (members.as_slice(), self.quality.score(members)));
        let Some(coherence) = self.host_coherence(scored) else {
            return;
        };
        let depths = Depths {
            depths,
            lengths,
            read_lengths: self.tables.read_lengths.as_deref(),
        };
        let splits = split_strains(
            &mut refined.bins,
            &self.quality,
            |members| self.quality.carriers(members),
            &depths,
            &coherence,
            &self.features(),
        );
        debug!("Strain splits: {splits}");
    }

    fn shed_stage(&self, refined: &mut Refined, finished: Finished) {
        let mut bars = self.settings.bars.quality();
        if finished.mostly() {
            bars.completeness = 0.0;
        }
        let dropped = crate::refine::shed::shed(
            &mut refined.bins,
            &mut refined.unbinned,
            &self.quality,
            bars,
        );
        debug!("Shed: {dropped} contigs (share {:.4})", finished.share());
    }

    fn dissolve_stage(&self, refined: &mut Refined, induced: &KnnGraph) -> Result<Finished> {
        let genomes = self.quality.genomes();
        debug!("Finished share read against {genomes} genomes");
        let settings = crate::refine::dissolve::DissolveSettings {
            bars: self.settings.bars,
            rounds: self.settings.cycle.dissolve_rounds,
            passes: self.settings.cycle.dissolve_passes,
            n_neighbours: self.settings.knn.neighbours,
            max_bin_size: self.settings.lengths.max_bin,
            genomes,
        };
        let fair = crate::markers::Fair(&self.quality);
        let ledger = crate::refine::dissolve::dissolve(
            crate::refine::dissolve::PoolInputs {
                features: &self.features(),
                quality: &fair,
                settings,
            },
            &mut refined.bins,
            &mut refined.unbinned,
            &EngineSearch {
                engine: self,
                induced,
            },
        )?;
        debug!("Dissolve pool: {ledger}");
        Ok(ledger.finished())
    }
}

struct EngineSearch<'a> {
    engine: &'a RecoverEngine,
    induced: &'a KnnGraph,
}

impl PoolSearcher for EngineSearch<'_> {
    fn neighbours(
        &self,
        pool: &HashSet<usize>,
        n_neighbours: usize,
        view: PoolView,
    ) -> (KnnGraph, Vec<usize>) {
        self.engine.pool_neighbours(
            crate::refine::ranking::sorted(pool.iter().copied()),
            n_neighbours,
            view,
            self.induced,
        )
    }

    fn partition(
        &self,
        knn: &KnnGraph,
        order: &[usize],
        round: RoundParams,
    ) -> Result<Vec<Partitioning>> {
        self.engine.evaluate_subset(knn, order, round)
    }
}
