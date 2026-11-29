use std::fs::File;
use std::num::NonZero;
use std::path::Path;

use noodles_bam as bam;
use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::{
        io::Write as _,
        record::{
            Flags,
            cigar::{Op, op::Kind},
            data::field::Tag,
        },
        record_buf::{RecordBuf, data::field::Value},
    },
    header::record::value::{Map, map::ReferenceSequence},
};

use rosella::external::split_merge::merge;

fn part(path: &Path, header: &sam::Header, score: Option<i32>) {
    let mut writer = bam::io::Writer::new(File::create(path).unwrap());
    writer.write_header(header).unwrap();
    let data = score
        .map(|score| (Tag::ALIGNMENT_SCORE, Value::from(score)))
        .into_iter()
        .collect();
    let record = RecordBuf::builder()
        .set_name("r7")
        .set_flags(Flags::empty())
        .set_data(data)
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::MIN)
        .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
        .build();
    writer.write_alignment_record(header, &record).unwrap();
    writer.try_finish().unwrap();
}

// A hit with no score cannot be ranked against the other parts' hits, so it is not taken as the
// worst of them.
#[test]
fn a_hit_with_no_alignment_score_fails_the_merge() {
    let home = tempfile::tempdir().unwrap();
    let contig = Map::<ReferenceSequence>::new(NonZero::new(100).unwrap());
    let header = sam::Header::builder()
        .add_reference_sequence("c0", contig)
        .build();
    let (scored, bare) = (home.path().join("scored.bam"), home.path().join("bare.bam"));
    part(&scored, &header, Some(8));
    part(&bare, &header, None);

    let merged = merge(&[&scored, &bare], &home.path().join("merged.bam"), 1, 0);

    assert_eq!(
        merged.unwrap_err().to_string(),
        "read r7 carries no AS score to rank its hits by"
    );
}
