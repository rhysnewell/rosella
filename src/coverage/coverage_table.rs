use std::{
    fmt::Write as _,
    io::{BufRead, Write},
    path::Path,
};

use anyhow::{Context, Result, anyhow, bail};
use flate2::{Compression, write::GzEncoder};
use ndarray::{Array2, Axis};

use crate::get_file_reader;

// Short contigs are read in later, so table and average_depths can hold only a prefix of the rows
// names and lengths hold. Means and variances interleave in the order the distance reads them.
pub struct CoverageTable {
    pub table: Array2<f64>,
    pub average_depths: Vec<f64>,
    pub contig_names: Vec<String>,
    pub contig_lengths: Vec<usize>,
    pub sample_names: Vec<String>,
}

impl CoverageTable {
    pub fn new(
        contig_names: Vec<String>,
        contig_lengths: Vec<usize>,
        sample_names: Vec<String>,
        table: Array2<f64>,
    ) -> Self {
        Self {
            average_depths: average_depths(&table),
            table,
            contig_names,
            contig_lengths,
            sample_names,
        }
    }

    pub fn filter_by_length(&mut self, min_contig_size: usize) -> usize {
        let kept = (0..self.contig_lengths.len())
            .filter(|row| self.contig_lengths[*row] >= min_contig_size)
            .collect::<Vec<_>>();
        self.keep_rows(&kept)
    }

    pub fn retain_named(&mut self, keep: impl Fn(&str) -> bool) -> usize {
        let kept = (0..self.contig_names.len())
            .filter(|row| keep(&self.contig_names[*row]))
            .collect::<Vec<_>>();
        self.keep_rows(&kept)
    }

    fn keep_rows(&mut self, kept: &[usize]) -> usize {
        let dropped = self.contig_lengths.len() - kept.len();
        if dropped > 0 {
            self.table = self.table.select(Axis(0), kept);
            self.average_depths = crate::rows::reorder(&self.average_depths, kept);
            self.contig_names = crate::rows::reorder(&self.contig_names, kept);
            self.contig_lengths = crate::rows::reorder(&self.contig_lengths, kept);
        }
        dropped
    }

    // The layout is taken from the header, since a table rosella did not write can be either.
    pub fn from_any_file<P: AsRef<Path>>(file_path: P) -> Result<Self> {
        let mut table = Vec::new();
        let mut contig_names = Vec::new();
        let mut contig_lengths = Vec::new();
        let mut average_depths = Vec::new();
        let sample_names = Self::visit(
            file_path.as_ref(),
            |_| true,
            |row| {
                table.extend(row.values);
                contig_names.push(row.name);
                contig_lengths.push(row.length);
                average_depths.push(row.average_depth);
            },
        )?;
        let table = Array2::from_shape_vec((contig_names.len(), sample_names.len() * 2), table)?;
        Ok(Self {
            table,
            average_depths,
            contig_names,
            contig_lengths,
            sample_names,
        })
    }

    fn reader(file_path: &Path) -> Result<csv::Reader<Box<dyn BufRead>>> {
        let source = get_file_reader(file_path)
            .with_context(|| format!("reading the coverage table {}", file_path.display()))?;
        Ok(csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(true)
            .from_reader(source))
    }

    pub fn rows_named<P: AsRef<Path>>(file_path: P, names: &[&str]) -> Result<Array2<f64>> {
        let wanted = crate::rows::positions(names.iter().copied());
        let mut rows = vec![Vec::new(); names.len()];
        Self::visit(
            file_path.as_ref(),
            |name| wanted.contains_key(name),
            |row| rows[wanted[row.name.as_str()]] = row.values,
        )?;
        if let Some(at) = rows.iter().position(Vec::is_empty) {
            bail!("{} is not in {}", names[at], file_path.as_ref().display());
        }
        let width = rows.first().map_or(0, Vec::len);
        Ok(Array2::from_shape_vec((names.len(), width), rows.concat())?)
    }

    // A band reads a few rows of a table that can hold millions, so a row is named before its
    // numbers are parsed.
    fn visit(
        file_path: &Path,
        keep: impl Fn(&str) -> bool,
        mut visit: impl FnMut(Row),
    ) -> Result<Vec<String>> {
        let mut reader = Self::reader(file_path)?;
        let headers = reader.headers()?.clone();
        let layout = Layout::detect(&headers, file_path)?;
        let sample_names = layout.sample_names(&headers);
        let mut record = csv::StringRecord::new();
        while reader.read_record(&mut record)? {
            if record.get(0).is_some_and(|name| !keep(name)) {
                continue;
            }
            let row = layout.parse(&record)?;
            if row.values.len() != sample_names.len() * 2 {
                bail!(
                    "{} has {} samples in its header but {} mean and variance columns on \
                     contig {}",
                    file_path.display(),
                    sample_names.len(),
                    row.values.len(),
                    row.name
                );
            }
            visit(row);
        }
        Ok(sample_names)
    }

    pub fn merge(&mut self, other: Self) -> Result<()> {
        if self.contig_names != other.contig_names {
            bail!("Cannot merge coverage tables with different contig names");
        }
        if let Some(name) = other
            .sample_names
            .iter()
            .find(|name| self.sample_names.contains(name))
        {
            bail!("two coverage tables both hold a sample named {name}");
        }

        self.sample_names.extend(other.sample_names);
        self.table.append(Axis(1), other.table.view())?;
        if !self.table.is_standard_layout() {
            self.table = self.table.as_standard_layout().into_owned();
        }
        self.average_depths = average_depths(&self.table);
        Ok(())
    }

    // CoverM's depth table layout, so a later run reads it back through the same parser. Rows
    // under the cutoff are read back from the file, so the table keeps what it writes.
    pub fn write<P: AsRef<Path>>(&mut self, output_path: P) -> Result<()> {
        self.table.mapv_inplace(written);
        self.average_depths = average_depths(&self.table)
            .into_iter()
            .map(written)
            .collect();
        let path = output_path.as_ref();
        crate::report_sink::write_atomically(path, |file| {
            if path.extension().is_none_or(|extension| extension != "gz") {
                return self.rows_into(file);
            }
            let mut encoder = GzEncoder::new(file, Compression::default());
            self.rows_into(&mut encoder)?;
            encoder.finish()?;
            Ok(())
        })
    }

    fn rows_into(&self, sink: impl Write) -> Result<()> {
        let mut writer = csv::WriterBuilder::new().delimiter(b'\t').from_writer(sink);

        writer.write_field("contigName")?;
        writer.write_field("contigLen")?;
        writer.write_field("totalAvgDepth")?;
        for sample_name in &self.sample_names {
            writer.write_field(sample_name)?;
            writer.write_field(format!("{}-var", sample_name))?;
        }
        writer.write_record(None::<&[u8]>)?;

        let mut field = String::new();
        for (((contig_name, contig_length), average_depth), row) in self
            .contig_names
            .iter()
            .zip(self.contig_lengths.iter())
            .zip(self.average_depths.iter())
            .zip(self.table.axis_iter(Axis(0)))
        {
            writer.write_field(contig_name)?;
            field.clear();
            write!(field, "{contig_length}").expect("a String takes any write");
            writer.write_field(&field)?;
            for value in std::iter::once(average_depth).chain(row) {
                field.clear();
                write!(field, "{value:.PLACES$}").expect("a String takes any write");
                if field.contains('.') {
                    let kept = field.trim_end_matches('0').trim_end_matches('.').len();
                    field.truncate(kept);
                }
                writer.write_field(&field)?;
            }
            writer.write_record(None::<&[u8]>)?;
        }
        writer.flush()?;

        Ok(())
    }
}

// The tie split leaves a contig that lost every shared read at a share that only decays toward
// zero, which plain Display prints as dozens of zeros.
const PLACES: usize = 6;

// Adding zero keeps a variance that rounds up from below zero from writing as -0.
fn written(value: f64) -> f64 {
    let scale = 10f64.powi(PLACES as i32);
    (value * scale).round() / scale + 0.0
}

fn average_depths(table: &Array2<f64>) -> Vec<f64> {
    let samples = table.ncols() / 2;
    table
        .axis_iter(Axis(0))
        .map(|row| row.iter().step_by(2).sum::<f64>() / samples.max(1) as f64)
        .collect()
}

// CoverM writes a different table per `--methods` choice. The long read triple repeats the length
// once per sample, so it cannot share the depth table's stride.
#[derive(Clone, Copy)]
enum Layout {
    SharedLength,
    PerSampleLength,
}

struct Row {
    name: String,
    length: usize,
    average_depth: f64,
    // Per sample mean and variance, interleaved, which is the order the coverage distance
    // reads a row in.
    values: Vec<f64>,
}

impl Layout {
    fn detect(headers: &csv::StringRecord, path: &Path) -> Result<Self> {
        match headers.get(0) {
            Some("contigName") => Ok(Self::SharedLength),
            Some("Contig") if per_sample_triples(headers) => Ok(Self::PerSampleLength),
            Some("Contig") => bail!(
                "{} starts with a Contig column but is not CoverM's length, trimmed_mean and \
                 variance triple per sample, in that order",
                path.display()
            ),
            _ => bail!(
                "{} starts with neither the contigName column of CoverM's depth table nor the \
                 Contig column its length, trimmed_mean and variance methods write",
                path.display()
            ),
        }
    }

    fn sample_names(&self, headers: &csv::StringRecord) -> Vec<String> {
        match self {
            Self::SharedLength => headers
                .iter()
                .skip(3)
                .step_by(2)
                .map(|header| bam_stem(header).to_string())
                .collect(),
            Self::PerSampleLength => headers
                .iter()
                .skip(2)
                .step_by(3)
                .map(|header| bam_stem(header.split_whitespace().next().unwrap_or(header)))
                .map(str::to_string)
                .collect(),
        }
    }

    fn parse(&self, record: &csv::StringRecord) -> Result<Row> {
        let mut fields = record.iter();
        let name = fields
            .next()
            .ok_or_else(|| anyhow!("a coverage row has no contig name"))?
            .to_string();

        match self {
            Self::SharedLength => {
                let length = length(fields.next(), &name)?;
                let average_depth = number(fields.next(), &name)?;
                let values = fields
                    .map(|field| number(Some(field), &name))
                    .collect::<Result<Vec<_>>>()?;
                Ok(Row {
                    name,
                    length,
                    average_depth,
                    values,
                })
            }
            Self::PerSampleLength => {
                let columns = fields.collect::<Vec<_>>();
                let mut length = 0;
                let mut values = Vec::with_capacity(columns.len() / 3 * 2);
                for (sample, triple) in columns.chunks(3).enumerate() {
                    if triple.len() < 3 {
                        bail!(
                            "contig {} has a trailing partial length, trimmed mean and \
                             variance triple",
                            name
                        );
                    }
                    if sample == 0 {
                        length = self::length(Some(triple[0]), &name)?;
                    }
                    values.push(number(Some(triple[1]), &name)?);
                    values.push(number(Some(triple[2]), &name)?);
                }
                if values.is_empty() {
                    bail!("contig {} has no coverage columns", name);
                }
                let means = values.iter().step_by(2);
                let average_depth = means.clone().sum::<f64>() / means.count() as f64;
                Ok(Row {
                    name,
                    length,
                    average_depth,
                    values,
                })
            }
        }
    }
}

// Any other CoverM method list also starts with Contig, and read by position its columns would
// pass for depths.
fn per_sample_triples(headers: &csv::StringRecord) -> bool {
    let columns = headers.iter().skip(1).collect::<Vec<_>>();
    !columns.is_empty()
        && columns.len().is_multiple_of(3)
        && columns.chunks(3).all(|triple| {
            triple
                .iter()
                .zip([" Length", " Mean", " Variance"])
                .all(|(header, role)| header.ends_with(role))
        })
}

// CoverM names a mapped column `{reference}/{sample}.bam` and a BAM column `{sample}`, so
// a read or BAM path names its sample the way a column does only once stemmed the same way.
pub(crate) fn bam_stem(path: &str) -> &str {
    let name = file_name(path);
    name.strip_suffix(".bam").unwrap_or(name)
}

pub(crate) fn file_name(path: &str) -> &str {
    Path::new(path)
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or(path)
}

fn number(field: Option<&str>, contig: &str) -> Result<f64> {
    let field = field.ok_or_else(|| anyhow!("contig {contig} has too few columns"))?;
    field
        .trim()
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite())
        .with_context(|| format!("contig {contig} has `{field}` where a depth belongs"))
}

fn length(field: Option<&str>, contig: &str) -> Result<usize> {
    let field = field.ok_or_else(|| anyhow!("contig {contig} has too few columns"))?;
    field
        .trim()
        .parse::<usize>()
        .with_context(|| format!("contig {contig} has `{field}` where a length belongs"))
}
