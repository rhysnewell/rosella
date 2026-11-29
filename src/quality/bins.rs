use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Result, bail};
use log::info;
use needletail::parse_fastx_file;
use needletail::parser::{LineEnding, write_fasta};

use crate::cli::ScoreArgs;
use crate::cli::markers::checkm_lineage;
use crate::markers::genome_tree::Lineage;
use crate::markers::{Annotator, ContigMarkers};
use crate::quality::bases::Bases;
use crate::quality::report::{Bin, Scored};

#[derive(Default)]
struct Layout {
    names: Vec<String>,
    lengths: Vec<usize>,
    bases: HashMap<usize, Bases>,
    bins: BTreeMap<String, Vec<usize>>,
}

// A contig named in two bins is called once and counted in both.
fn read_bins(paths: &[PathBuf], contigs: &Path) -> Result<Layout> {
    let mut held = Layout::default();
    let mut index = HashMap::new();
    let mut sink = BufWriter::new(std::fs::File::create(contigs)?);
    for path in paths {
        let mut members = Vec::new();
        let mut reader = parse_fastx_file(path)?;
        while let Some(record) = reader.next() {
            let record = record?;
            let name = crate::contig_id(record.id())?.to_string();
            let at = *index.entry(name.clone()).or_insert(held.names.len());
            if at == held.names.len() {
                let sequence = record.seq();
                write_fasta(name.as_bytes(), &sequence, &mut sink, LineEnding::Unix)?;
                held.names.push(name);
                held.lengths.push(sequence.len());
                held.bases.insert(at, Bases::count(&sequence));
            }
            members.push(at);
        }
        if members.is_empty() {
            continue;
        }
        match held.bins.entry(crate::bins::stem(path)) {
            Entry::Occupied(taken) => {
                bail!(
                    "{} and another bin are both named {}",
                    path.display(),
                    taken.key()
                )
            }
            Entry::Vacant(slot) => {
                slot.insert(members);
            }
        }
    }
    sink.flush()?;
    if held.names.is_empty() {
        bail!("the bins hold no contigs");
    }
    Ok(held)
}

fn annotator(args: &ScoreArgs, contigs: &Path) -> Result<Annotator> {
    let data = args.data.locate()?;
    Ok(Annotator {
        assembly: contigs.to_string_lossy().into_owned(),
        fragment_span: crate::markers::fragments::DEFAULT_SPAN,
        cache: None,
        content: None,
        proteins: args.proteins.as_ref().map(PathBuf::from),
        panel: args.auxiliary.prepare(data.as_ref())?,
        checkm_tree: checkm_lineage(data.as_ref()),
        viruses: None,
    })
}

fn write_tables(
    args: &ScoreArgs,
    held: &Layout,
    scorer: &ContigMarkers,
    strain: Vec<Option<f64>>,
    lineages: Vec<Option<Lineage>>,
) -> Result<()> {
    if let Some(path) = &args.marker.path {
        let placed = held
            .bins
            .iter()
            .flat_map(|(name, contigs)| contigs.iter().map(move |contig| (name.as_str(), *contig)));
        scorer.report(placed, &held.names, path)?;
        info!("Marker hits: {}", path.display());
    }
    let bins = held
        .bins
        .iter()
        .zip(strain)
        .zip(lineages)
        .map(|(((name, contigs), strain), checkm)| Bin {
            name: name.clone(),
            contigs,
            strain,
            checkm,
        })
        .collect::<Vec<_>>();
    Scored {
        markers: scorer,
        names: &held.names,
        lengths: &held.lengths,
        bases: &held.bases,
    }
    .write(&bins, Path::new(&args.output_file))?;
    info!("Quality tables: {}", args.output_file);
    Ok(())
}

pub fn run_score(args: &ScoreArgs) -> Result<()> {
    let paths = args.genomes.discover()?;
    let directory = tempfile::tempdir()?;
    let contigs = directory.path().join("binned.fna");
    let held = read_bins(&paths, &contigs)?;

    let annotator = annotator(args, &contigs)?;
    let mut scorer = annotator
        .annotate(0..usize::MAX)?
        .select(&held.names)?
        .with_lengths(held.lengths.clone());
    scorer.count_sparse_as_presence();
    let members = held.bins.values().map(Vec::as_slice).collect::<Vec<_>>();
    let bars = crate::quality::Bars {
        completeness: crate::refine::rung::DEFAULT_COMPLETENESS,
        contamination: crate::refine::rung::DEFAULT_CONTAMINATION,
    };
    scorer.learn_checkm(members.iter().copied(), bars);
    scorer.learn_multicopy(members.iter().copied());
    let strain = annotator.strain_heterogeneity(&scorer, &members, &held.names)?;
    let lineages = annotator.checkm_lineages(&members, &held.names)?;

    write_tables(args, &held, &scorer, strain, lineages)?;

    let output = Path::new(&args.output_file);
    crate::timing::report(
        output
            .parent()
            .unwrap_or(Path::new("."))
            .join(crate::timing::TIMINGS_FILE),
    )?;
    Ok(())
}
