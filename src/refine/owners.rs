use std::cmp::{Ordering, Reverse};
use std::collections::HashMap;

pub fn owners<'a, B, C>(bins: B) -> HashMap<usize, usize>
where
    B: IntoIterator<Item = (usize, C)>,
    C: IntoIterator<Item = &'a usize>,
{
    bins.into_iter()
        .flat_map(|(label, members)| members.into_iter().map(move |contig| (*contig, label)))
        .collect()
}

pub fn bases_by_owner(
    members: &[usize],
    owner: impl Fn(usize) -> Option<usize>,
    length: impl Fn(usize) -> usize,
) -> HashMap<usize, usize> {
    let mut held = HashMap::<usize, usize>::new();
    for contig in members {
        if let Some(bin) = owner(*contig) {
            *held.entry(bin).or_default() += length(*contig);
        }
    }
    held
}

// The lower label wins a tie, so the heir never depends on the order the bases were counted in.
pub fn heir(
    members: &[usize],
    owner: impl Fn(usize) -> Option<usize>,
    length: impl Fn(usize) -> usize,
) -> Option<(usize, usize)> {
    bases_by_owner(members, owner, length)
        .into_iter()
        .max_by_key(|(bin, bp)| (*bp, Reverse(*bin)))
}

pub fn top<T>(
    tally: impl IntoIterator<Item = (usize, T)>,
    order: impl Fn(&T, &T) -> Ordering,
) -> Option<(usize, T)> {
    tally
        .into_iter()
        .max_by(|a, b| order(&a.1, &b.1).then(b.0.cmp(&a.0)))
}

// A neighbourhood names a handful of bins, so a short list beats a map built per contig.
pub fn credit<T: std::ops::AddAssign>(tally: &mut Vec<(usize, T)>, bin: usize, weight: T) {
    match tally.iter_mut().find(|(held, _)| *held == bin) {
        Some((_, held)) => *held += weight,
        None => tally.push((bin, weight)),
    }
}
