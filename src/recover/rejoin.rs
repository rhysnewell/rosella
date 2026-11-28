use rayon::prelude::*;

use crate::embedding::knn::KnnGraph;
use crate::recover::fold::DepthFit;
use crate::refine::disjoint_set::DisjointSet;
use crate::refine::neighbourhood::neighbour_weight;
use crate::refine::owners::{credit, owners, top};

const MOST: f64 = 0.5;

// A eukaryote barely carries the markers the arbiter weighs, so the partition cuts it freely.
// One round only, since a merged piece's few outside neighbours can pull in another genome.
pub fn rejoins(
    groups: &[&[usize]],
    eukaryotic: &[bool],
    depth: &DepthFit,
    knn: &KnnGraph,
    lengths: &[usize],
    shared: impl Fn(&[usize], &[usize]) -> Option<f64> + Sync,
) -> Vec<(usize, usize)> {
    let owner = owners(groups.iter().copied().enumerate());
    let pairs = (0..groups.len())
        .into_par_iter()
        .filter(|piece| eukaryotic[*piece])
        .filter_map(|piece| {
            let mut outside = Vec::new();
            for contig in groups[piece] {
                for (label, weight) in neighbour_weight(*contig, &owner, knn, lengths) {
                    if label != piece {
                        credit(&mut outside, label, weight);
                    }
                }
            }
            let total = outside.iter().map(|(_, weight)| weight).sum::<f64>();
            let (top, weight) = top(outside, f64::total_cmp)?;
            (eukaryotic[top]
                && weight >= MOST * total
                && depth.fits(piece, top)
                && shared(groups[piece], groups[top]).is_none_or(|share| share <= MOST))
            .then_some((piece, top))
        })
        .collect::<Vec<_>>();
    roots(&pairs, groups, lengths)
}

// Each joined set goes to its largest piece, so no piece is moved into one that also moves.
fn roots(pairs: &[(usize, usize)], groups: &[&[usize]], lengths: &[usize]) -> Vec<(usize, usize)> {
    let mut parent = DisjointSet::new(groups.len());
    let bases = |group: usize| crate::rows::bases(lengths, groups[group]);
    for (piece, top) in pairs {
        let (one, other) = (parent.find(*piece), parent.find(*top));
        if one == other {
            continue;
        }
        let keep = match bases(one).cmp(&bases(other)).then(other.cmp(&one)) {
            std::cmp::Ordering::Less => other,
            _ => one,
        };
        parent.attach(one, keep);
        parent.attach(other, keep);
    }
    let mut moved = (0..groups.len())
        .map(|group| (group, parent.find(group)))
        .filter(|(group, root)| group != root)
        .collect::<Vec<_>>();
    moved.sort_unstable();
    moved
}
