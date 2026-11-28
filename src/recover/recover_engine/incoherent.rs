use std::collections::{BTreeMap, BTreeSet, HashSet};

use anyhow::Result;
use log::debug;
use ndarray::s;

use crate::embedding::knn::KnnGraph;
use crate::markers::viruses::{Call, mobile};
use crate::quality::{Quality, Scorer};
use crate::recover::coherence::Coherence;
use crate::recover::fold::Role;
use crate::recover::recover_engine::RecoverEngine;
use crate::refine::adrift::scattered;
use crate::refine::owners::owners;

impl RecoverEngine {
    pub(super) fn host_coherence<'a>(
        &self,
        scored: impl Iterator<Item = (&'a [usize], Quality)>,
    ) -> Option<Coherence> {
        let hosts = scored
            .filter(|(_, score)| Role::of(*score, false) == Role::Host)
            .map(|(members, _)| members)
            .collect::<Vec<_>>();
        let depths = self.tables.coverage.table.slice(s![.., ..;2]);
        Coherence::of(&hosts, depths, &self.tables.coverage.contig_lengths)
    }

    // A part genome reads clean on markers whatever it mixes, so below a genome's piece a bin
    // under medium quality stays only while its depths agree and its contigs are each other's
    // neighbours, or its genes read phage or plasmid.
    pub(super) fn incoherent(
        &self,
        bins: &BTreeMap<usize, Vec<usize>>,
        whole: &HashSet<usize>,
        knn: &KnnGraph,
    ) -> Result<Vec<usize>> {
        let Some(read_lengths) = self.tables.read_lengths.as_deref() else {
            return Ok(Vec::new());
        };
        let lengths = &self.tables.coverage.contig_lengths;
        let depths = self.tables.coverage.table.slice(s![.., ..;2]);
        let scores = bins
            .values()
            .map(|members| self.quality.score(members))
            .collect::<Vec<_>>();
        let scored = bins.values().map(Vec::as_slice).zip(scores.iter().copied());
        let Some(coherence) = self.host_coherence(scored) else {
            return Ok(Vec::new());
        };
        let piece = self.settings.bars.piece();
        let owner = owners(bins.iter().map(|(bin, members)| (*bin, members)));
        let loose = |members: &[usize]| {
            !coherence.holds_one(members, depths, lengths, read_lengths)
                || scattered(members, &owner, knn)
        };
        let unsure = bins
            .iter()
            .zip(&scores)
            .filter(|((bin, members), score)| {
                Role::partial(**score)
                    && members.len() > 1
                    && !whole.contains(bin)
                    && crate::rows::bases(lengths, members) < piece
                    && loose(members)
            })
            .map(|((bin, _), _)| *bin)
            .collect::<Vec<_>>();
        let wanted = unsure
            .iter()
            .flat_map(|bin| bins[bin].iter().copied())
            .collect::<BTreeSet<_>>();
        let calls = self
            .annotator
            .virus_calls(&self.tables.coverage.contig_names, &wanted)?;
        let element = |bin: &usize| {
            mobile(
                bins[bin]
                    .iter()
                    .filter_map(|contig| calls.get(*contig).copied())
                    .fold(Call::default(), |total, call| total + call),
            )
        };
        let (kept, unbinned): (Vec<_>, Vec<_>) = unsure.into_iter().partition(element);
        debug!(
            "Part-genome bins unbinned on depth or neighbours: {}, kept as phage or plasmid: {}",
            unbinned.len(),
            kept.len()
        );
        Ok(unbinned)
    }
}
