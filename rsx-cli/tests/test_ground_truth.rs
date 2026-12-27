// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! The commands on a simulated table whose carriers are known.
//!
//! `benchmarks/simulate_ground_truth.py table --fish 20 --scale 0.05 --seed 1` wrote the files under
//! `tests/fixtures/ground_truth`. Its first lines describe their format. The table has 20 males
//! and 20 females in one library, so no library effect can make a false hit.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;
use std::process::Command;

fn fixture(name: &str) -> String {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/ground_truth")
        .join(name);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The rows of a table by the names of their columns.
fn rows(text: &str) -> Vec<HashMap<String, String>> {
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().expect("header").split('\t').collect();
    lines
        .map(|line| {
            let values = line.split('\t').map(str::to_string);
            header
                .iter()
                .map(|name| name.to_string())
                .zip(values)
                .collect()
        })
        .collect()
}

/// What `rsx` writes for the table, with these additional arguments.
fn run(command: &str, args: &[&str]) -> Vec<HashMap<String, String>> {
    let folder = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ground_truth");
    let dir = tempfile::tempdir().expect("folder");
    let out = dir.path().join("out.tsv");
    let done = Command::new(env!("CARGO_BIN_EXE_rsx"))
        .env("RSX_NO_CITE", "1")
        .arg(command)
        .arg("-t")
        .arg(folder.join("markers.tsv"))
        .arg("-p")
        .arg(folder.join("popmap.tsv"))
        .args(["-G", "M,F", "-o"])
        .arg(&out)
        .args(args)
        .output()
        .expect("spawn rsx");
    let error = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "rsx {command} {args:?}: {error}");
    rows(&std::fs::read_to_string(out).expect("result"))
}

fn ids(rows: &[HashMap<String, String>]) -> HashSet<String> {
    rows.iter().map(|row| row["id"].clone()).collect()
}

struct Truth {
    /// Tags that the X and the Y carry alike, and all outside the sex chromosomes.
    unlinked: HashSet<String>,
    /// Tags of every Y and of no X.
    of_every_male: HashSet<String>,
}

fn truth() -> Truth {
    let (mut unlinked, mut of_every_male) = (HashSet::new(), HashSet::new());
    for tag in rows(&fixture("truth.tsv")) {
        if tag["copies_x"] == tag["copies_y"] {
            unlinked.insert(tag["id"].clone());
        }
        if tag["kind"] == "limited" && tag["copies_x"] == "0.000" && tag["copies_y"] == "1.000" {
            of_every_male.insert(tag["id"].clone());
        }
    }
    Truth {
        unlinked,
        of_every_male,
    }
}

#[test]
fn the_truth_table_agrees_with_itself_and_with_the_reads() {
    let fish = rows(&fixture("fish.tsv"));
    let reads: HashMap<String, HashMap<String, String>> = rows(&fixture("markers.tsv"))
        .into_iter()
        .map(|row| (row["id"].clone(), row))
        .collect();
    let tags = rows(&fixture("truth.tsv"));
    let truth = truth();
    let mut stray = 0;
    for tag in &tags {
        let carriers = tag["carriers"].as_bytes();
        assert_eq!(carriers.len(), fish.len());
        for (own, &copies) in fish.iter().zip(carriers) {
            if truth.of_every_male.contains(&tag["id"]) {
                assert_eq!(copies == b'1', own["genetic_sex"] == "XY");
            }
            let seen = reads
                .get(&tag["id"])
                .is_some_and(|row| row[&own["fish"]] != "0");
            stray += usize::from(seen && copies == b'0' && tag["kind"] != "error");
        }
    }
    assert!(truth.of_every_male.len() >= 8);
    // Two stray reads in a thousand fish without the tag
    assert!(stray < tags.len() * fish.len() / 250, "{stray} stray reads");
}

/// The chi-squared test with the correction of Yates is conservative, so the share of p-values
/// below any level stays below that level when nothing goes with the sex.
#[test]
fn p_values_of_unlinked_markers_keep_their_level() {
    let truth = truth();
    for d in ["1", "5"] {
        let tested = run("signif", &["-d", d, "--correction", "none", "-S", "1.1"]);
        let tested = ids(&tested).intersection(&truth.unlinked).count();
        assert!(tested > 1000);
        for level in ["0.05", "0.01"] {
            let hits = run("signif", &["-d", d, "--correction", "none", "-S", level]);
            let wrong = ids(&hits).intersection(&truth.unlinked).count();
            let expected = level.parse::<f64>().expect("level") * tested as f64;
            assert!(
                wrong as f64 <= expected,
                "{wrong} of {tested} below {level} at -d {d}"
            );
        }
    }
}

/// Every command finds the markers that all males and no females carry, and Bonferroni hits
/// among unlinked markers do not occur in a table where 0.05 are expected.
#[test]
fn hits_are_the_markers_of_the_y() {
    let truth = truth();
    let strata =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ground_truth/strata.tsv");
    let strata = strata.to_str().expect("utf-8 path");
    let is = |column: &'static str, value: &'static str| {
        move |row: &HashMap<String, String>| row[column] == value
    };
    for d in ["1", "5"] {
        let signif = run("signif", &["-d", d]);
        let mut triage = run("triage", &["-d", d]);
        let mut cmh = run("cmh", &["-d", d, "--strata", strata]);
        let mut carriage = run("carriage", &["-d", d]);
        let mut strict = triage.clone();
        strict.retain(is("Strict_Call", "true"));
        assert_eq!(ids(&signif), ids(&strict), "one test under two names");
        triage.retain(is("Posterior_Call", "true"));
        cmh.retain(|row| row["CMH_Q"].parse::<f64>().expect("q") < 0.05);
        carriage.retain(is("Signif", "True"));
        for (name, hits, bonferroni) in [
            ("signif", ids(&signif), true),
            ("triage", ids(&triage), false),
            ("cmh", ids(&cmh), false),
            ("carriage", ids(&carriage), true),
        ] {
            let found = truth.of_every_male.intersection(&hits).count();
            let of = truth.of_every_male.len();
            assert!(10 * found >= 7 * of, "{name} -d {d} finds {found} of {of}");
            if bonferroni {
                let wrong = truth.unlinked.intersection(&hits).count();
                assert_eq!(wrong, 0, "{name} -d {d}");
            }
        }
    }
}
