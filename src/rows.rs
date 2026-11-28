use std::collections::HashMap;
use std::hash::Hash;

use rand::Rng;

pub fn positions<K: Hash + Eq>(keys: impl IntoIterator<Item = K>) -> HashMap<K, usize> {
    keys.into_iter()
        .enumerate()
        .map(|(at, key)| (key, at))
        .collect()
}

pub fn draw<'a, T>(rng: &mut impl Rng, items: &'a mut [T], at: usize) -> &'a T {
    let pick = rng.random_range(at..items.len());
    items.swap(at, pick);
    &items[at]
}

pub fn bases(lengths: &[usize], contigs: &[usize]) -> usize {
    contigs.iter().map(|contig| lengths[*contig]).sum()
}

pub fn holders<'a, C: IntoIterator<Item = &'a usize>>(
    bins: impl IntoIterator<Item = C>,
) -> HashMap<usize, Vec<usize>> {
    let mut holders = HashMap::<usize, Vec<usize>>::new();
    for (at, contigs) in bins.into_iter().enumerate() {
        for contig in contigs {
            holders.entry(*contig).or_default().push(at);
        }
    }
    holders
}

pub fn grouped<T: Copy + Default>(
    buckets: usize,
    keys: impl Iterator<Item = usize>,
    pairs: impl Iterator<Item = (usize, T)>,
) -> (Vec<usize>, Vec<T>) {
    let mut starts = vec![0usize; buckets + 1];
    for key in keys {
        starts[key + 1] += 1;
    }
    for at in 0..buckets {
        starts[at + 1] += starts[at];
    }
    let mut next = starts.clone();
    let mut values = vec![T::default(); starts[buckets]];
    for (key, value) in pairs {
        values[next[key]] = value;
        next[key] += 1;
    }
    (starts, values)
}

pub fn reorder<T: Clone>(values: &[T], order: &[usize]) -> Vec<T> {
    order.iter().map(|at| values[*at].clone()).collect()
}
