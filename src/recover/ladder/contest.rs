use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet};

use log::debug;
use rayon::prelude::*;

use super::{Judge, Offered, candidates};
use crate::clustering::clusterer::Partitioning;
use crate::clustering::graph_partition::Partition;
use crate::quality::Quality;
use crate::recover::consensus::Ballots;
use crate::refine::ranking::{Ranked, kept, sorted};

// Marker-free contigs leave worth level, so a tie goes to the set more binners offer, then the
// run's own. Under the floor fused fragments outscore each one, so the smaller wins.
struct Entry {
    ranked: Ranked<usize>,
    support: usize,
    below: Option<usize>,
    standing: Standing,
    home: bool,
    version: usize,
}

fn unclaimed(contigs: &[usize], taken: &[bool]) -> Vec<usize> {
    kept(contigs, |at| !taken[*at])
}

// Markers say little about a bin that fails, so among several binners the run's own failing bins
// go ahead of every other binner's, as a run on its own takes them, and then its eukaryotes whole.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Standing {
    Rest,
    HomeEukaryote,
    Home,
    Passing,
}

impl PartialEq for Entry {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == std::cmp::Ordering::Equal
    }
}

impl Eq for Entry {}

impl PartialOrd for Entry {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Entry {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let by_worth = || {
            self.ranked
                .worth
                .total_cmp(&other.ranked.worth)
                .then(self.support.cmp(&other.support))
                .then(self.home.cmp(&other.home))
                .then_with(|| self.ranked.cmp(&other.ranked))
        };
        self.standing
            .cmp(&other.standing)
            .then_with(|| match (self.below, other.below) {
                (Some(mine), Some(theirs)) => theirs.cmp(&mine).then_with(by_worth),
                (None, Some(_)) => std::cmp::Ordering::Greater,
                (Some(_), None) => std::cmp::Ordering::Less,
                (None, None) => by_worth(),
            })
    }
}

// Choosing one rung whole is worth almost nothing against choosing the best of both arms, so the
// bins are arbitrated one at a time instead and a rung contributes only the ones that win.
pub fn combine(ladder: &[Partitioning], voters: &[usize], judge: &Judge) -> Partitioning {
    let _timer = crate::timing::scope("combine");
    let every = ladder
        .iter()
        .flat_map(|held| held.cluster_map.values().flatten().copied())
        .chain(ladder.iter().flat_map(|held| held.outliers.iter().copied()))
        .collect::<HashSet<_>>();
    let contest = Contest::new(ladder, voters, judge);
    let mut claims = contest.claims();
    while let Some(entry) = claims.held.pop() {
        contest.settle(&mut claims, entry);
    }
    let outliers = sorted(every.difference(&claims.claimed).copied());
    debug!(
        "Combined: {} rungs into {} bins ({} contigs unclaimed)",
        ladder.len(),
        claims.cluster_map.len(),
        outliers.len()
    );
    Partitioning {
        cluster_map: claims.cluster_map,
        outliers,
        score: None,
        arm: Partition::Both,
        seed: 0,
    }
}

struct Contest<'a, 'b> {
    judge: &'a Judge<'b>,
    offered: Offered,
    ballots: Ballots,
    several: bool,
    eukaryotic: Vec<bool>,
    scores: Vec<Quality>,
    order: Vec<f64>,
}

struct Claims {
    held: BinaryHeap<Entry>,
    version: Vec<usize>,
    now: Vec<Quality>,
    taken_at: Vec<bool>,
    cluster_map: BTreeMap<usize, Vec<usize>>,
    claimed: HashSet<usize>,
    free: Vec<usize>,
}

impl<'a, 'b> Contest<'a, 'b> {
    fn new(ladder: &[Partitioning], voters: &[usize], judge: &'a Judge<'b>) -> Self {
        let (found, arms): (Vec<_>, Vec<_>) = candidates(ladder).into_iter().unzip();
        let ballots = Ballots::new(&arms, voters);
        let mapped = found
            .iter()
            .map(|contigs| judge.mapped(contigs))
            .collect::<Vec<_>>();
        let eukaryotic = judge
            .markers
            .eukaryotic(mapped.iter().map(Vec::as_slice), judge.bars.quality());
        let holders = crate::rows::holders(&found);
        let scores = found
            .par_iter()
            .map(|contigs| judge.score(contigs))
            .collect::<Vec<_>>();
        let worth = scores
            .iter()
            .map(|quality| quality.score(judge.bars.worth))
            .collect::<Vec<_>>();
        let mut contest = Self {
            judge,
            offered: Offered {
                found,
                worth,
                holders,
            },
            several: ballots.several(),
            ballots,
            eukaryotic,
            scores,
            order: Vec::new(),
        };
        contest.order = contest.places();
        contest
    }

    // Prokaryote markers rank a eukaryote's pieces by chance, so eukaryotic offers keep their
    // places in the order. The run's own go first by size, since binners shred a eukaryote alike.
    fn places(&self) -> Vec<f64> {
        let mut order = self.offered.worth.clone();
        if !self.several {
            return order;
        }
        let mut places = (0..self.offered.found.len())
            .filter(|at| self.eukaryotic[*at])
            .map(|at| {
                let bases = self.judge.bases(self.offered.found[at].iter().copied());
                let home = self.ballots.home(at);
                let binners = match home {
                    true => 0,
                    false => self.ballots.agreement(self.judge, &self.offered, at),
                };
                (home, binners, bases, Reverse(at))
            })
            .collect::<Vec<_>>();
        places.sort_unstable_by_key(|key| Reverse(*key));
        let mut worths = places
            .iter()
            .map(|(.., Reverse(at))| self.offered.worth[*at])
            .collect::<Vec<_>>();
        worths.sort_unstable_by(|one, other| other.total_cmp(one));
        for ((.., Reverse(at)), worth) in places.iter().zip(worths) {
            order[*at] = worth;
        }
        order
    }

    fn claims(&self) -> Claims {
        let found = &self.offered.found;
        let held = found
            .iter()
            .zip(&self.order)
            .zip(&self.scores)
            .enumerate()
            .map(|(at, ((contigs, worth), quality))| {
                self.ranked(
                    *worth,
                    *quality,
                    contigs.clone(),
                    at,
                    self.ballots.support(at),
                )
            })
            .collect::<Vec<_>>();
        Claims {
            held: held.into_iter().collect(),
            version: vec![0; found.len()],
            now: self.scores.clone(),
            taken_at: vec![false; self.judge.contigs.len()],
            cluster_map: BTreeMap::new(),
            claimed: HashSet::new(),
            free: found
                .iter()
                .map(|contigs| self.judge.bases(contigs.iter().copied()))
                .collect(),
        }
    }

    // A eukaryote reads under the reporting floor on prokaryote markers even whole, and another
    // binner's smallest offer under it is a fragment of a bin. The run's own are bins of their own.
    fn ranked(
        &self,
        worth: f64,
        quality: Quality,
        contigs: Vec<usize>,
        at: usize,
        support: usize,
    ) -> Entry {
        let (judge, several) = (self.judge, self.several);
        let home = self.ballots.home(at);
        let standing = match (several, self.eukaryotic[at]) {
            (false, _) => Standing::Passing,
            (true, _) if judge.clears(quality) => Standing::Passing,
            (true, false) if home => Standing::Home,
            (true, true) if home => Standing::HomeEukaryote,
            (true, _) => Standing::Rest,
        };
        // A bag of small genomes reads over the floor on completeness while its contamination
        // sinks its worth, so the floor is read on worth or the bag pops before their own bins.
        let judged = standing == Standing::Home || (!several && !self.eukaryotic[at]);
        let floor = judge.bars.reported().completeness;
        let under = judged && quality.score(judge.bars.worth) < floor;
        Entry {
            below: under.then(|| judge.bases(contigs.iter().copied())),
            ranked: Ranked {
                worth,
                contigs,
                extra: at,
            },
            support,
            standing,
            home: several && home,
            version: 0,
        }
    }

    // A eukaryote's place was not set by its markers, so what is left of one keeps the place.
    fn read(
        &self,
        contigs: Vec<usize>,
        at: usize,
        support: usize,
        place: f64,
        quality: Quality,
    ) -> Entry {
        let worth = match self.several && self.eukaryotic[at] {
            true => place,
            false => quality.score(self.judge.bars.worth),
        };
        self.ranked(worth, quality, contigs, at, support)
    }

    fn settle(&self, claims: &mut Claims, entry: Entry) {
        let Entry {
            ranked: popped,
            support,
            below,
            version: seen,
            ..
        } = entry;
        if seen != claims.version[popped.extra] {
            return;
        }
        let left = unclaimed(&popped.contigs, &claims.taken_at);
        if left.is_empty() {
            return;
        }
        if left.len() < popped.contigs.len() {
            claims.requeue(self.rest(left, &popped, support));
            return;
        }
        let taken = self.choose(claims, left, &popped, below, support);
        let touched = claims.take(self.judge, &self.offered.holders, taken);
        let rest = unclaimed(&popped.contigs, &claims.taken_at);
        if !rest.is_empty() {
            claims.requeue(self.rest(rest, &popped, support));
        }
        self.rescore(claims, touched, popped.extra);
    }

    fn rest(&self, left: Vec<usize>, popped: &Ranked<usize>, support: usize) -> (Quality, Entry) {
        let quality = self.judge.score(&left);
        (
            quality,
            self.read(left, popped.extra, support, popped.worth, quality),
        )
    }

    fn choose(
        &self,
        claims: &Claims,
        left: Vec<usize>,
        popped: &Ranked<usize>,
        below: Option<usize>,
        support: usize,
    ) -> Vec<Vec<usize>> {
        let (judge, offered, ballots) = (self.judge, &self.offered, &self.ballots);
        let widened = match below {
            // Only the run's own bin was cut on this run's depth, so it may widen a winner that
            // more binners offer.
            None => judge.wider(&left, popped.worth, offered, &claims.claimed, |rival| {
                (self.several && ballots.home(rival)) || ballots.support(rival) >= support
            }),
            Some(_) => None,
        };
        let (at, taken) = match widened {
            Some(rival) => (rival, offered.found[rival].clone()),
            None => (popped.extra, left),
        };
        let passes = self.several && judge.passes(&taken);
        let pieces = match self.several && !passes && !self.eukaryotic[at] {
            true => ballots.pieces(
                judge,
                offered,
                &taken,
                &claims.claimed,
                &claims.free,
                |rival| rival != at && !self.eukaryotic[rival],
            ),
            false => Vec::new(),
        };
        match (passes, pieces.is_empty()) {
            (true, _) => vec![
                ballots
                    .resolve(judge, offered, at, &taken, &claims.claimed)
                    .unwrap_or(taken),
            ],
            (false, true) => vec![taken],
            (false, false) => pieces.into_iter().map(|(_, piece)| piece).collect(),
        }
    }

    // A rival that lost another genome's contigs can now read clean over the floor, so it is
    // scored again here. A eukaryote mix that sheds prokaryotes reads clean too. It waits.
    fn rescore(&self, claims: &mut Claims, touched: BTreeMap<usize, Vec<usize>>, popped: usize) {
        let judge = self.judge;
        let seen = &*claims;
        let rescored = touched
            .into_iter()
            .filter(|(rival, _)| *rival != popped && !self.eukaryotic[*rival])
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|(rival, lost)| {
                let left = unclaimed(&self.offered.found[rival], &seen.taken_at);
                let fresh = (!left.is_empty()).then(|| {
                    let now = seen.now[rival];
                    let quality = match judge.markers.reads_without(
                        &judge.mapped(&lost),
                        seen.free[rival],
                        now,
                    ) {
                        true => now,
                        false => judge.score(&left),
                    };
                    let support = self.ballots.support(rival);
                    (
                        quality,
                        self.read(left, rival, support, self.order[rival], quality),
                    )
                });
                (rival, fresh)
            })
            .collect::<Vec<_>>();
        for (rival, fresh) in rescored {
            match fresh {
                None => claims.version[rival] += 1,
                Some(fresh) => claims.requeue(fresh),
            }
        }
    }
}

impl Claims {
    fn requeue(&mut self, (quality, mut fresh): (Quality, Entry)) {
        let at = fresh.ranked.extra;
        self.now[at] = quality;
        self.version[at] += 1;
        fresh.version = self.version[at];
        self.held.push(fresh);
    }

    fn take(
        &mut self,
        judge: &Judge,
        holders: &HashMap<usize, Vec<usize>>,
        taken: Vec<Vec<usize>>,
    ) -> BTreeMap<usize, Vec<usize>> {
        let mut touched = BTreeMap::<usize, Vec<usize>>::new();
        for taken in taken {
            for contig in taken.iter().filter(|contig| self.claimed.insert(**contig)) {
                self.taken_at[*contig] = true;
                let bases = judge.bases([*contig]);
                for holder in &holders[contig] {
                    self.free[*holder] -= bases;
                    touched.entry(*holder).or_default().push(*contig);
                }
            }
            self.cluster_map.insert(self.cluster_map.len(), taken);
        }
        touched
    }
}
