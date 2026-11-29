use std::collections::HashMap;
use std::path::Path;

use anyhow::Result;

use crate::markers::hmm_table::{self, Domain, Hits};

pub const DEFAULT_SPAN: f64 = 0.3;

#[derive(Clone, Copy, Debug)]
pub struct Bar {
    pub sequence: f64,
    pub domain: f64,
}

pub type Bars = HashMap<String, Bar>;

pub(crate) fn cutoffs(rest: &str) -> Option<(f64, f64)> {
    let mut found = rest
        .trim()
        .trim_end_matches(';')
        .split_whitespace()
        .filter_map(|value| value.trim_end_matches(';').parse::<f64>().ok());
    let sequence = found.next()?;
    Some((sequence, found.next().unwrap_or(sequence)))
}

// Gathering is the lowest true positive in the seed and noise the highest false one, so the band
// between is not excluded. Seeds lean bacterial, so discarding it costs archaea most.
fn relaxed(gathering: f64, noise: Option<f64>) -> f64 {
    match noise {
        Some(noise) if noise > 0.0 && noise < gathering => (gathering * noise).sqrt(),
        _ => gathering,
    }
}

#[derive(Default)]
struct Model {
    name: Option<String>,
    gathering: Option<(f64, f64)>,
    noise: Option<(f64, f64)>,
}

impl Model {
    fn flush(&mut self, bars: &mut Bars) {
        let (Some(name), Some((sequence, domain))) = (self.name.take(), self.gathering.take())
        else {
            *self = Self::default();
            return;
        };
        let noise = self.noise.take();
        bars.insert(
            name,
            Bar {
                sequence: relaxed(sequence, noise.map(|found| found.0)),
                domain: relaxed(domain, noise.map(|found| found.1)),
            },
        );
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Cutoffs {
    Gathering,
    RelaxedToNoise,
}

pub fn gathering(hmm: &Path) -> Result<Bars> {
    Ok(bars_in(
        &std::fs::read_to_string(hmm)?,
        Cutoffs::RelaxedToNoise,
    ))
}

pub(crate) fn bars_in(text: &str, cutoffs: Cutoffs) -> Bars {
    let mut bars = Bars::new();
    let mut model = Model::default();
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("NAME") {
            model.flush(&mut bars);
            model.name = Some(rest.trim().to_string());
        } else if let Some(rest) = line.strip_prefix("GA") {
            model.gathering = self::cutoffs(rest);
        } else if let Some(rest) = line
            .strip_prefix("NC")
            .filter(|_| cutoffs == Cutoffs::RelaxedToNoise)
        {
            model.noise = self::cutoffs(rest);
        } else if line.starts_with("//") {
            model.flush(&mut bars);
        }
    }
    model.flush(&mut bars);
    bars
}

// One search serves both readings, so its reporting floor has to sit under the lowest score
// either can accept, which is the smallest gathering cutoff scaled by the span.
pub fn floor(bars: &Bars, min_span: f64) -> f64 {
    hmm_table::floor(
        bars.values().map(|bar| (bar.sequence, bar.domain)),
        min_span,
    )
}

pub(super) fn best(table: &str, bars: &Bars, score: impl Fn(&Domain, &Bar) -> Option<f64>) -> Hits {
    let mut best = Hits::new();
    for domain in hmm_table::domains(table) {
        let Some(score) = bars.get(domain.model).and_then(|bar| score(&domain, bar)) else {
            continue;
        };
        hmm_table::keep_best(&mut best, domain.protein, domain.model, score, domain.reach);
    }
    best
}

// A gene cut by a contig end can only align to the part of the model it still carries, so the
// full length gathering threshold is scaled to the span that could have matched at all.
pub fn accepted(table: &str, bars: &Bars, min_span: f64, keep: impl Fn(usize) -> bool) -> Hits {
    best(table, bars, |domain, bar| {
        let span = domain.span();
        (keep(domain.protein) && span >= min_span && domain.score >= bar.sequence * span)
            .then_some(domain.score)
    })
}

// Decided on the whole protein's score against the sequence cutoff, since a model can be reached by
// domains that each fall short of it.
pub fn complete(table: &str, bars: &Bars) -> Hits {
    best(table, bars, |domain, bar| {
        (domain.sequence_score >= bar.sequence).then_some(domain.sequence_score)
    })
}

// A cut gene is only rescued where no whole-protein hit already holds its protein.
pub fn called(
    table: &str,
    bars: &Bars,
    min_span: f64,
    cut: impl Fn(usize) -> bool,
) -> (Hits, usize) {
    let mut hits = complete(table, bars);
    let rescued = accepted(table, bars, min_span, |protein| {
        cut(protein) && !hits.contains_key(&protein)
    });
    let count = rescued.len();
    hits.extend(rescued);
    (hits, count)
}
