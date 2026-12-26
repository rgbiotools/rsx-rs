// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `carriage` on a table where the sequencing library goes with the group.
//!
//! 24 males and 24 females were sequenced in two libraries, 18 of the males but only 6 of the
//! females in the first. The second library loses 19 of 20 reads of every third marker. A test
//! that takes the depth at face value then links the lost markers to the sex.

use rsx_core::commands::{carriage, cmh};
use rsx_core::exposure::ExposureOptions;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;

const INDIVIDUALS: usize = 48;
const LINKED: usize = 20;

/// Markers of a table: first those that everybody carries, then those that some carry, and at
/// the end the [`LINKED`] ones that only the males carry.
#[derive(Clone, Copy)]
struct Table {
    common: usize,
    polymorphic: usize,
}

const LARGE: Table = Table {
    common: 2400,
    polymorphic: 1200,
};
const SMALL: Table = Table {
    common: 400,
    polymorphic: 100,
};

struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn poisson(&mut self, mean: f64) -> u32 {
        let limit = rgsafemath_core::exp_certified(-mean);
        let (mut product, mut count) = (self.uniform(), 0);
        while product > limit {
            product *= self.uniform();
            count += 1;
        }
        count
    }

    fn sequence(&mut self) -> String {
        (0..40)
            .map(|_| ['A', 'C', 'G', 'T'][(self.uniform() * 4.0) as usize])
            .collect()
    }
}

fn is_male(i: usize) -> bool {
    i < 24
}

/// The first library holds males 0 to 17 and females 24 to 29.
fn in_second_library(i: usize) -> bool {
    (18..24).contains(&i) || i >= 30
}

/// Whether the second library loses a marker.
fn is_lost(marker: usize) -> bool {
    marker.is_multiple_of(3)
}

fn write_table(table: Table, path: &Path, popmap: &Path) {
    let Table {
        common,
        polymorphic,
    } = table;
    let mut random = Random(11);
    let size: Vec<f64> = (0..INDIVIDUALS)
        .map(|_| 0.6 + 0.8 * random.uniform())
        .collect();
    let mut text = format!("#Number of markers : {}\n", common + polymorphic + LINKED);
    text.push_str("id\tsequence");
    let mut groups = String::new();
    for i in 0..INDIVIDUALS {
        write!(text, "\tfish{i}").unwrap();
        writeln!(groups, "fish{i}\t{}", if is_male(i) { "M" } else { "F" }).unwrap();
    }
    text.push('\n');
    for marker in 0..common + polymorphic + LINKED {
        write!(text, "{marker}\t{}", random.sequence()).unwrap();
        let frequency = 0.2 + 0.6 * random.uniform();
        let depth = 15.0 + 10.0 * random.uniform();
        for (i, size) in size.iter().enumerate() {
            let carries = if marker < common {
                true
            } else if marker < common + polymorphic {
                random.uniform() < frequency
            } else {
                is_male(i)
            };
            let kept = if is_lost(marker) && in_second_library(i) {
                0.05
            } else {
                1.0
            };
            let mean = if carries { depth * size * kept } else { 0.0 };
            write!(text, "\t{}", random.poisson(mean)).unwrap();
        }
        text.push('\n');
    }
    std::fs::write(path, text).unwrap();
    std::fs::write(popmap, groups).unwrap();
}

/// The columns of each row of a result, by the id of the marker, and the first line.
fn read(path: &Path) -> (String, HashMap<usize, HashMap<String, String>>) {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let comment = lines.next().unwrap().to_string();
    let names: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows = lines
        .map(|line| {
            let row: HashMap<String, String> = names
                .iter()
                .map(|name| name.to_string())
                .zip(line.split('\t').map(str::to_string))
                .collect();
            (row["id"].parse().unwrap(), row)
        })
        .collect();
    (comment, rows)
}

fn params(folder: &Path, output: &str) -> carriage::CarriageParams {
    let path = |name: &str| folder.join(name).to_str().unwrap().to_string();
    carriage::CarriageParams {
        markers_table_path: path("markers.tsv"),
        popmap_file_path: path("popmap.tsv"),
        strata_file_path: None,
        output_file_path: path(output),
        carriers_file_path: Some(path("carriers.tsv")),
        exposure_file_path: Some(path("exposure.tsv")),
        min_depth: 5,
        threshold: 0.05,
        screen: 0.1,
        exposure: ExposureOptions::default(),
        tested_only: false,
        emit_all: true,
        group1: "M".into(),
        group2: "F".into(),
    }
}

#[test]
fn count_the_markers_with_enough_reads_before_using_the_labels() {
    let folder = tempfile::tempdir().unwrap();
    let path = folder.path();
    std::fs::write(
        path.join("popmap.tsv"),
        "m1\tM\nm2\tM\nm3\tM\nm4\tM\nf1\tF\nf2\tF\nf3\tF\nf4\tF\n",
    )
    .unwrap();
    std::fs::write(
        path.join("markers.tsv"),
        concat!(
            "#Number of markers : 4\n",
            "id\tsequence\tm1\tm2\tm3\tm4\tf1\tf2\tf3\tf4\n",
            "0\tACAC\t8\t8\t8\t8\t8\t8\t8\t8\n",
            "1\tGTTG\t8\t8\t8\t8\t0\t0\t0\t0\n",
            "2\tAGTC\t9\t0\t0\t0\t0\t0\t0\t0\n",
            "3\tTTGG\t1\t1\t1\t1\t1\t1\t1\t1\n",
        ),
    )
    .unwrap();
    for (screen, eligible, fitted) in [(0.1, 2, 1), (1.0, 3, 3)] {
        let mut p = params(path, "fit.tsv");
        p.screen = screen;
        carriage::run(&p).unwrap();
        let (comment, rows) = read(&path.join("fit.tsv"));
        for field in [
            "n_visible:3".to_owned(),
            "n_tested:3".to_owned(),
            format!("n_eligible:{eligible}"),
            format!("n_fitted:{fitted}"),
            "n_rare:0".to_owned(),
            "excess_eligible:0.00".to_owned(),
        ] {
            assert!(comment.split(';').any(|s| s == field), "{comment}");
        }
        assert_eq!(rows.len(), fitted);
    }
}

#[test]
fn failed_library_and_unequal_depth_do_not_hide_linkage() {
    let folder = tempfile::tempdir().unwrap();
    let path = folder.path();
    let mut random = Random(77);
    let mut names = (0..41).collect::<Vec<_>>();
    let mut expected = None;
    for reverse in [false, true] {
        if reverse {
            names.reverse();
        }
        let mut table = String::from("#Number of markers : 360\nid\tsequence");
        let mut map = String::new();
        for &i in &names {
            write!(table, "\ts{i}").unwrap();
            writeln!(map, "s{i}\t{}", if i < 20 { "M" } else { "F" }).unwrap();
        }
        random.0 = 77;
        for j in 0..360 {
            let counts: Vec<_> = (0..41)
                .map(|i| match (i, j) {
                    (40, _) | (20.., 300..) => 0,
                    (0..20, _) => random.poisson(30.0),
                    _ => random.poisson(6.0),
                })
                .collect();
            write!(table, "\n{j}\t{}", random.sequence()).unwrap();
            for &i in &names {
                write!(table, "\t{}", counts[i]).unwrap();
            }
        }
        table.push('\n');
        std::fs::write(path.join("markers.tsv"), table).unwrap();
        std::fs::write(path.join("popmap.tsv"), map).unwrap();
        let mut options = params(path, "fit.tsv");
        options.min_depth = 1;
        carriage::run(&options).unwrap();
        let (header, rows) = read(&path.join("fit.tsv"));
        assert!(header.contains("n_group1:20;n_group2:20;"), "{header}");
        for j in 300..360 {
            assert_eq!(rows[&j]["Signif"], "True", "{j} {header} {:?}", rows[&j]);
        }
        if let Some(first) = &expected {
            assert_eq!(first, &rows);
        }
        expected = Some(rows);
    }
}

#[test]
fn empty_refinement_panel_falls_back_to_the_common_markers() {
    let folder = tempfile::tempdir().unwrap();
    let path = folder.path();
    let mut table = String::from("#Number of markers : 240\nid\tsequence");
    let mut map = String::new();
    for i in 0..20 {
        write!(table, "\ts{i}").unwrap();
        writeln!(map, "s{i}\t{}", if i < 10 { "M" } else { "F" }).unwrap();
    }
    for j in 0..240 {
        write!(table, "\n{j}\tACGT").unwrap();
        for i in 0..20 {
            let y = if i == j % 20 { 0 } else { 20 };
            write!(table, "\t{y}").unwrap();
        }
    }
    table.push('\n');
    std::fs::write(path.join("markers.tsv"), table).unwrap();
    std::fs::write(path.join("popmap.tsv"), map).unwrap();
    carriage::run(&params(path, "fit.tsv")).unwrap();
    let (header, _) = read(&path.join("fit.tsv"));
    assert!(header.contains("n_panel:240;"), "{header}");
}

#[test]
fn library_that_goes_with_the_sex_makes_no_false_markers() {
    let folder = tempfile::tempdir().unwrap();
    let folder = folder.path();
    let Table {
        common,
        polymorphic,
    } = LARGE;
    write_table(
        LARGE,
        &folder.join("markers.tsv"),
        &folder.join("popmap.tsv"),
    );

    // Presence at a depth of five links lost markers to the sex
    let strata: String = (0..INDIVIDUALS)
        .map(|i| format!("fish{i}\tall\n"))
        .collect();
    std::fs::write(folder.join("strata.tsv"), strata).unwrap();
    let carriage = params(folder, "carriage.tsv");
    cmh::run(&cmh::CmhParams {
        markers_table_path: carriage.markers_table_path.clone(),
        popmap_file_path: carriage.popmap_file_path.clone(),
        strata_file_path: Some(folder.join("strata.tsv").to_str().unwrap().into()),
        output_file_path: folder.join("cmh.tsv").to_str().unwrap().into(),
        min_depth: 5,
        q_threshold: 0.05,
        heterogeneity_threshold: 0.01,
        continuity_correction: true,
        emit_all: true,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    let false_plain = read(&folder.join("cmh.tsv"))
        .1
        .iter()
        .filter(|(id, row)| **id < common && row["CMH_Q"].parse::<f64>().unwrap() < 0.05)
        .count();
    assert!(false_plain > 500, "{false_plain}");

    carriage::run(&carriage).unwrap();
    let (comment, rows) = read(&folder.join("carriage.tsv"));
    assert!(comment.contains("n_tested:3620"), "{comment}");
    // Three quarters of one sex and a quarter of the other: the libraries explain a quarter
    let explained = comment.split("axes_explain:").nth(1).unwrap();
    let explained: f64 = explained.split(';').next().unwrap().parse().unwrap();
    assert!((0.1..0.45).contains(&explained), "{comment}");
    assert!(comment.contains(";excess:"), "{comment}");
    let number = |row: &HashMap<String, String>, name: &str| row[name].parse::<f64>().unwrap();

    // Everybody carries the common markers, and the test finds that out
    let shared: Vec<_> = rows.iter().filter(|(id, _)| **id < common).collect();
    assert!(shared.len() > 500);
    assert!(shared.iter().all(|(_, row)| row["Signif"] == "False"));
    let low = shared.iter().filter(|(_, row)| number(row, "P") < 0.01);
    assert!((low.count() as f64) < 0.02 * common as f64);

    // The polymorphic ones do not go with the sex either
    let others = rows
        .iter()
        .filter(|(id, _)| (common..common + polymorphic).contains(id));
    let low = others.filter(|(_, row)| number(row, "P") < 0.01).count();
    assert!((low as f64) < 0.025 * polymorphic as f64, "{low}");

    // Linked markers pass, also when half a dozen males show too few reads
    for marker in common + polymorphic..common + polymorphic + LINKED {
        let row = &rows[&marker];
        assert_eq!(row["Signif"], "True", "{row:?}");
        assert!(number(row, "M_Carriers") > 22.5, "{row:?}");
        assert!(number(row, "F_Carriers") < 1.0, "{row:?}");
        assert!(number(row, "Complete_P") > 0.05, "{row:?}");
        if is_lost(marker) {
            assert!(number(row, "M_Present") <= 20.0, "{row:?}");
        }
    }

    // One row for each reported marker and each individual
    let carriers = std::fs::read_to_string(folder.join("carriers.tsv")).unwrap();
    assert_eq!(carriers.lines().count(), rows.len() + 1);
    let exposure = std::fs::read_to_string(folder.join("exposure.tsv")).unwrap();
    assert_eq!(exposure.lines().count(), INDIVIDUALS + 1);
    assert!(exposure.starts_with("individual\tsize_factor\taxis_1"));
}

/// Individuals without a group are not tested, but they take part, and the option leaves them out.
#[test]
fn individuals_without_a_group_are_counted_as_others() {
    let folder = tempfile::tempdir().unwrap();
    let folder = folder.path();
    let popmap = folder.join("popmap.tsv");
    write_table(SMALL, &folder.join("markers.tsv"), &popmap);
    // Every fourth individual loses its group, and one more has a third one
    let groups: String = (0..INDIVIDUALS)
        .filter(|i| i % 4 != 3)
        .map(|i| {
            let group = match (i, is_male(i)) {
                (0, _) => "U",
                (_, true) => "M",
                _ => "F",
            };
            format!("fish{i}\t{group}\n")
        })
        .collect();
    std::fs::write(&popmap, groups).unwrap();

    let mut own = params(folder, "all.tsv");
    carriage::run(&own).unwrap();
    let (comment, rows) = read(&folder.join("all.tsv"));
    assert!(
        comment.contains("n_group1:17;n_group2:18;n_others:13;"),
        "{comment}"
    );
    assert!(comment.contains("n_strata:1;"), "{comment}");
    let linked = SMALL.common + SMALL.polymorphic..SMALL.common + SMALL.polymorphic + LINKED;
    for marker in linked {
        let row = &rows[&marker];
        assert_eq!(row["Signif"], "True", "{row:?}");
        assert!(row["M_Carriers"].parse::<f64>().unwrap() <= 17.0, "{row:?}");
        assert!(row["M_Present"].parse::<usize>().unwrap() <= 17, "{row:?}");
    }
    // The carriage of the others is written as well
    let carriers = std::fs::read_to_string(folder.join("carriers.tsv")).unwrap();
    let columns = |text: &str| text.lines().next().unwrap().split('\t').count();
    assert_eq!(columns(&carriers), INDIVIDUALS + 1);

    own.tested_only = true;
    carriage::run(&own).unwrap();
    assert!(read(&folder.join("all.tsv")).0.contains("n_others:0;"));
    let carriers = std::fs::read_to_string(folder.join("carriers.tsv")).unwrap();
    assert_eq!(columns(&carriers), 35 + 1);
}

#[test]
fn selected_rows_match_the_full_fit_with_or_without_individuals() {
    let folder = tempfile::tempdir().unwrap();
    let path = folder.path();
    write_table(SMALL, &path.join("markers.tsv"), &path.join("popmap.tsv"));
    let mut all = params(path, "all.tsv");
    all.screen = 1.0;
    carriage::run(&all).unwrap();
    let (header, rows) = read(&path.join("all.tsv"));
    let carriers = std::fs::read_to_string(path.join("carriers.tsv")).unwrap();
    let saved: Vec<_> = carriers
        .lines()
        .filter(|line| {
            let id = line.split('\t').next().unwrap();
            id == "id"
                || rows[&id.parse::<usize>().unwrap()]["Q"]
                    .parse::<f64>()
                    .unwrap()
                    < all.threshold
        })
        .collect();
    assert!(saved.len() > 1 && saved.len() <= rows.len());
    assert!(
        rows.values()
            .any(|row| row["P"].parse::<f64>().unwrap() > all.threshold)
    );

    let mut filtered = all.clone();
    filtered.emit_all = false;
    filtered.output_file_path = path.join("hits.tsv").to_str().unwrap().to_string();
    carriage::run(&filtered).unwrap();
    let (comment, hits) = read(&path.join("hits.tsv"));
    assert_eq!(header, comment);
    assert_eq!(hits.len() + 1, saved.len());
    for (id, hit) in &hits {
        assert_eq!(*hit, rows[id]);
    }
    let actual = std::fs::read_to_string(path.join("carriers.tsv")).unwrap();
    assert_eq!(actual.lines().collect::<Vec<_>>(), saved);

    filtered.carriers_file_path = None;
    carriage::run(&filtered).unwrap();
    assert_eq!(read(&path.join("hits.tsv")), (header, hits));
}

#[test]
fn result_does_not_depend_on_the_number_of_threads() {
    let folder = tempfile::tempdir().unwrap();
    let folder = folder.path();
    write_table(
        SMALL,
        &folder.join("markers.tsv"),
        &folder.join("popmap.tsv"),
    );
    let mut texts = Vec::new();
    for threads in [1, 4] {
        let output = format!("{threads}.tsv");
        let params = params(folder, &output);
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| carriage::run(&params).map_err(|error| error.to_string()))
            .unwrap();
        texts.push(std::fs::read_to_string(folder.join(output)).unwrap());
    }
    assert_eq!(texts[0], texts[1]);
}
