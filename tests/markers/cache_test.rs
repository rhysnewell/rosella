use std::fs;
use std::os::unix::fs::symlink;
use std::path::Path;
use std::thread;
use std::time::Duration;

use rosella::markers::cache::{Rows, find, key, read, upgrade, write, write_path};
use rosella::markers::checkm::{Copies, Panel};
use rosella::markers::hmm_table::Reach;
use rosella::markers::replicon::Shape;
use rosella::markers::{Hit, MarkerSet, Place};
fn entry(directory: &Path, header: &str) {
    fs::write(
        write_path(directory, header),
        format!("rosella-markers-10\t{header}\ncontig_1\t\t9000\t10\t12000\t\n"),
    )
    .unwrap();
}

fn spelled(key: &str, path: &str) -> String {
    let mut fields = key.split('\t').collect::<Vec<_>>();
    fields[3] = path;
    fields.join("\t")
}

#[test]
fn an_entry_written_under_another_spelling_is_still_found() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();
    let link = home.path().join("link.fasta");
    symlink(&assembly, &link).unwrap();

    let cache = home.path().join("cache");
    fs::create_dir(&cache).unwrap();

    let wanted = key(assembly.to_str().unwrap(), None, 1500, 0.3, None).unwrap();
    entry(&cache, &spelled(&wanted, link.to_str().unwrap()));

    assert!(find(&cache, &wanted).is_some());
    let through_link = key(link.to_str().unwrap(), None, 1500, 0.3, None).unwrap();
    assert!(find(&cache, &through_link).is_some());
}

// Every entry cached before the stamp would otherwise be annotated again from cold.
#[test]
fn an_entry_written_before_the_stamp_still_matches() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();
    let cache = home.path().join("cache");
    fs::create_dir(&cache).unwrap();

    let wanted = key(assembly.to_str().unwrap(), None, 1500, 0.3, None).unwrap();
    let unstamped = wanted.split('\t').take(9).collect::<Vec<_>>().join("\t");
    entry(&cache, &unstamped);

    assert!(find(&cache, &wanted).is_some());
}

#[test]
fn an_entry_keyed_on_content_serves_any_copy_and_no_other_contigs() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();
    let copy = home.path().join("copy.fasta.gz");
    fs::write(&copy, "another size and stamp").unwrap();
    let cache = home.path().join("cache");
    fs::create_dir(&cache).unwrap();
    let assembly = assembly.to_str().unwrap();
    entry(&cache, &key(assembly, Some(7), 1500, 0.3, None).unwrap());

    let copy = copy.to_str().unwrap();
    assert!(find(&cache, &key(copy, Some(7), 1500, 0.3, None).unwrap()).is_some());
    assert!(find(&cache, &key(assembly, Some(8), 1500, 0.3, None).unwrap()).is_none());
}

#[test]
fn a_path_keyed_entry_is_rekeyed_at_its_own_floor_so_a_copy_finds_it() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();
    let copy = home.path().join("copy.fasta");
    fs::write(&copy, ">contig_1\nACGT\n").unwrap();
    let cache = home.path().join("cache");
    fs::create_dir(&cache).unwrap();
    let assembly = assembly.to_str().unwrap();
    let held = key(assembly, Some(7), 1500, 0.3, None).unwrap();
    entry(&cache, held.rsplit_once('\t').unwrap().0);

    let set = MarkerSet::joined(None);
    let wanted = key(assembly, Some(7), 2000, 0.3, None).unwrap();
    let (path, floor) = find(&cache, &wanted).unwrap();
    upgrade(
        &cache,
        &wanted,
        &path,
        floor,
        &set,
        &read(&path, &set).unwrap(),
    );

    let from_copy = key(copy.to_str().unwrap(), Some(7), 1000, 0.3, None).unwrap();
    assert_eq!(find(&cache, &from_copy).map(|(_, floor)| floor), Some(1500));
    assert_eq!(fs::read_dir(&cache).unwrap().count(), 1);

    entry(&cache, held.rsplit_once('\t').unwrap().0);
    let (path, floor) = find(&cache, &wanted).unwrap();
    upgrade(
        &cache,
        &wanted,
        &path,
        floor,
        &set,
        &read(&path, &set).unwrap(),
    );
    assert_eq!(fs::read_dir(&cache).unwrap().count(), 2);
}

#[test]
fn an_assembly_rewritten_in_place_at_one_size_misses_its_entry() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();
    let cache = home.path().join("cache");
    fs::create_dir(&cache).unwrap();
    let path = assembly.to_str().unwrap();
    entry(&cache, &key(path, None, 1500, 0.3, None).unwrap());

    fs::write(&assembly, ">contig_1\nTTTT\n").unwrap();
    let later = fs::metadata(&assembly).unwrap().modified().unwrap() + Duration::from_secs(60);
    fs::File::options()
        .write(true)
        .open(&assembly)
        .unwrap()
        .set_modified(later)
        .unwrap();

    assert!(find(&cache, &key(path, None, 1500, 0.3, None).unwrap()).is_none());
}

#[test]
fn an_entry_taken_under_other_settings_is_refused() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();

    let cache = home.path().join("cache");
    fs::create_dir(&cache).unwrap();

    let assembly = assembly.to_str().unwrap();
    entry(&cache, &key(assembly, None, 1500, 0.3, None).unwrap());

    assert!(find(&cache, &key(assembly, None, 1500, 0.5, None).unwrap()).is_none());
}

#[test]
fn the_nearest_floor_under_the_cutoff_wins_and_else_the_nearest_above() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();
    let cache = home.path().join("cache");
    fs::create_dir(&cache).unwrap();
    let assembly = assembly.to_str().unwrap();
    for floor in [2000, 500, 1000, 3000] {
        entry(&cache, &key(assembly, None, floor, 0.3, None).unwrap());
    }

    let floor_for = |cutoff| {
        find(&cache, &key(assembly, None, cutoff, 0.3, None).unwrap())
            .unwrap()
            .1
    };
    assert_eq!(floor_for(1500), 1000);
    assert_eq!(floor_for(3000), 3000);
    assert_eq!(floor_for(250), 500);
}

#[test]
fn a_directory_of_other_files_holds_nothing() {
    let home = tempfile::tempdir().unwrap();
    let assembly = home.path().join("assembly.fasta");
    fs::write(&assembly, ">contig_1\nACGT\n").unwrap();

    let cache = home.path().join("markers");
    fs::create_dir(&cache).unwrap();
    fs::write(cache.join("bacteria.hmm"), "HMMER3/f\n").unwrap();

    let wanted = key(assembly.to_str().unwrap(), None, 1500, 0.3, None).unwrap();
    assert!(find(&cache, &wanted).is_none());
}

#[test]
fn two_writers_on_one_entry_leave_one_whole_file() {
    let home = tempfile::tempdir().unwrap();
    let path = home.path().join("markers.0123456789abcdef.tsv");
    let table = "model_name\tsets\nalpha\tbac\n";
    let contigs = 20_000;

    thread::scope(|scope| {
        for writer in ["a", "b"] {
            let path = &path;
            scope.spawn(move || {
                let set = MarkerSet::parse_with(table, None);
                let names = (0..contigs)
                    .map(|at| format!("{writer}{at}"))
                    .collect::<Vec<_>>();
                let hits = vec![vec![Hit::default()]; contigs];
                let shapes = vec![
                    Shape {
                        coding_bases: 900,
                        genes: 1
                    };
                    contigs
                ];
                let rows = Rows {
                    lengths: vec![2000; contigs],
                    names,
                    hits,
                    shapes,
                    checkm: vec![Vec::new(); contigs],
                };
                for _ in 0..5 {
                    write(path, "key", &set, &rows).unwrap();
                }
            });
        }
    });

    let names = read(&path, &MarkerSet::parse_with(table, None))
        .unwrap()
        .names;
    assert_eq!(names.len(), contigs);
    let writer = &names[0][..1];
    assert!(names.iter().all(|name| name.starts_with(writer)));
    assert_eq!(fs::read_dir(home.path()).unwrap().count(), 1);
}

fn one_hit(path: &Path, set: &MarkerSet) -> Hit {
    let hit = Hit {
        marker: 0,
        partial: true,
        place: Place {
            reach: Reach {
                model_from: 12,
                model_to: 180,
                model_length: 310,
                protein_from: 3,
                protein_to: 171,
            },
            score: 87.25,
            gene_begin: 1,
            gene_end: 516,
            reverse: true,
            cut_left: true,
            cut_right: false,
        },
    };
    let rows = Rows {
        names: vec!["contig_1".to_string()],
        lengths: vec![900],
        hits: vec![vec![hit]],
        shapes: vec![Shape::default()],
        checkm: vec![Vec::new()],
    };
    write(path, "key", set, &rows).unwrap();
    hit
}

#[test]
fn a_hit_comes_back_from_the_cache_with_where_it_sits() {
    let home = tempfile::tempdir().unwrap();
    let path = home.path().join("markers.0123456789abcdef.tsv");
    let set = MarkerSet::parse_with("model_name\tsets\nalpha\tbac\n", None);
    let hit = one_hit(&path, &set);

    assert_eq!(read(&path, &set).unwrap().hits, vec![vec![hit]]);
}

// A dropped hit would read as a less complete bin, so an entry with one is annotated again.
#[test]
fn an_entry_holding_a_marker_the_set_lacks_is_not_read() {
    let home = tempfile::tempdir().unwrap();
    let path = home.path().join("markers.0123456789abcdef.tsv");
    one_hit(
        &path,
        &MarkerSet::parse_with("model_name\tsets\nalpha\tbac\n", None),
    );
    let other = MarkerSet::parse_with("model_name\tsets\nbeta\tbac\n", None);

    assert!(read(&path, &other).is_err());
}

#[test]
fn checkm_copies_come_back_from_the_cache_with_their_scores_and_cuts() {
    let home = tempfile::tempdir().unwrap();
    let path = home.path().join("markers.0123456789abcdef.tsv");
    let set = MarkerSet::joined(None);
    let panel = Panel::embedded(|model| set.id(model));
    let bac = Copies {
        set: panel.lineage("bac").unwrap() as u8,
        model: panel.id("TIGR00967").unwrap(),
        score: 412.37,
        partial: false,
    };
    let copies = vec![
        bac,
        Copies {
            score: 61.875,
            partial: true,
            ..bac
        },
        Copies {
            set: panel.lineage("pat").unwrap() as u8,
            model: panel.id("cpr_TIGR00967").unwrap(),
            score: 0.1,
            partial: false,
        },
    ];
    let rows = Rows {
        names: vec!["contig_1", "contig_2"]
            .into_iter()
            .map(str::to_string)
            .collect(),
        lengths: vec![900; 2],
        hits: vec![Vec::new(); 2],
        shapes: vec![Shape::default(); 2],
        checkm: vec![copies, Vec::new()],
    };
    write(&path, "key", &set, &rows).unwrap();

    assert_eq!(read(&path, &set).unwrap().checkm, rows.checkm);
}

#[test]
fn an_older_entry_is_not_read() {
    let home = tempfile::tempdir().unwrap();
    let path = home.path().join("markers.0123456789abcdef.tsv");
    fs::write(
        &path,
        "rosella-markers-7\tkey\ncontig_1\t\t9000\t10\t12000\tbac:TIGR00967:1\n",
    )
    .unwrap();

    assert!(read(&path, &MarkerSet::joined(None)).is_err());
}

// The cache keys name each model set by a pinned digest, so new model text has to come with a
// new digest or every cache entry made from the old text is read as current.
#[test]
fn the_shipped_models_are_the_ones_the_cache_keys_name() {
    for (models, text) in [
        ("gtdb_markers", 0x1b43_6875_9196_8609),
        ("checkm_markers", 0xc0d1_9a2d_fbc4_f723),
    ] {
        let packed = std::fs::File::open(format!("data/{models}.hmm.zst")).unwrap();
        let held = zstd::decode_all(packed).unwrap();
        assert_eq!(
            rosella::digest::fold(&held),
            text,
            "{models} changed: give its MODELS_DIGEST a new value, then record the new text here"
        );
    }
}
