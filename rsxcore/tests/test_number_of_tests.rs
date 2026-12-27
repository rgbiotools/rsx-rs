// GPL-3.0-or-later
//! `signif` and `subset` choose rows of a depth table. Whoever tests these rows again has to allow
//! for all markers of the first table, however often rows were chosen in between.

use rsx_core::commands::{carriage, distrib, signif, subset, triage};
use rsx_core::compute_backend::PValueBackend;
use rsx_core::stats::{self, DirectionalModel};
use rsx_core::test_method::{CorrectionMethod, TestMethod};
use std::fmt::Write as _;
use std::path::PathBuf;

/// Individuals of each sex.
const EACH: usize = 20;
/// Rows of the first table.
const MARKERS: usize = 1000;

/// A folder with the first table and its population map.
///
/// Marker 0 is in 17 males and 4 females, which is a hit among five tests and none among a
/// thousand. Marker 1 is in every male and no female, markers 2 to 4 are in 16 males and 5
/// females, and the others in 10 of each.
struct Panel(tempfile::TempDir);

impl Panel {
    fn new() -> Self {
        let mut table = format!("#Number of markers : {MARKERS}\nid\tsequence");
        let mut popmap = String::new();
        for i in 0..2 * EACH {
            let sex = if i < EACH { 'M' } else { 'F' };
            write!(table, "\t{sex}{i}").unwrap();
            writeln!(popmap, "{sex}{i}\t{sex}").unwrap();
        }
        for marker in 0..MARKERS {
            let carriers = match marker {
                0 => [17, 4],
                1 => [EACH, 0],
                2..=4 => [16, 5],
                _ => [10, 10],
            };
            write!(table, "\n{marker}\tACGTACGT").unwrap();
            for i in 0..2 * EACH {
                let depth = 9 * usize::from(i % EACH < carriers[i / EACH]);
                write!(table, "\t{depth}").unwrap();
            }
        }
        table.push('\n');
        let folder = tempfile::tempdir().unwrap();
        std::fs::write(folder.path().join("markers"), table).unwrap();
        std::fs::write(folder.path().join("popmap"), popmap).unwrap();
        Self(folder)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.path().join(name)
    }

    fn text(&self, name: &str) -> String {
        self.path(name).to_str().unwrap().to_string()
    }

    fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.path(name)).unwrap()
    }

    fn signif(&self, from: &str, to: &str, correction: CorrectionMethod) {
        signif::run(&signif::SignifParams {
            markers_table_path: self.text(from),
            popmap_file_path: self.text("popmap"),
            output_file_path: self.text(to),
            min_depth: 1,
            signif_threshold: 0.05,
            correction,
            test_method: TestMethod::ChiSquared,
            output_fasta: false,
            output_bayes: false,
            bayes_model: DirectionalModel::directional_screening_v1(),
            group1: "M".into(),
            group2: "F".into(),
        })
        .unwrap();
    }

    /// Writes to `distrib`.
    fn distrib(&self, from: &str, correction: CorrectionMethod) {
        distrib::run(&distrib::DistribParams {
            markers_table_path: self.text(from),
            popmap_file_path: self.text("popmap"),
            output_file_path: self.text("distrib"),
            min_depth: 1,
            signif_threshold: 0.05,
            correction,
            test_method: TestMethod::ChiSquared,
            output_bayes: false,
            bayes_model: DirectionalModel::directional_screening_v1(),
            group1: "M".into(),
            group2: "F".into(),
        })
        .unwrap();
    }

    fn subset(&self, from: &str, to: &str, min_males: u32, correction: CorrectionMethod) {
        self.subset_as(from, to, min_males, correction, false);
    }

    fn subset_as(
        &self,
        from: &str,
        to: &str,
        min_males: u32,
        correction: CorrectionMethod,
        output_fasta: bool,
    ) {
        subset::run(&subset::SubsetParams {
            markers_table_path: self.text(from),
            popmap_file_path: self.text("popmap"),
            output_file_path: self.text(to),
            min_depth: 1,
            signif_threshold: 0.05,
            correction,
            test_method: TestMethod::ChiSquared,
            output_bayes: false,
            output_fasta,
            group1: "M".into(),
            group2: "F".into(),
            min_group1: min_males,
            min_group2: 0,
            max_group1: 9999,
            max_group2: 9999,
            min_individuals: 0,
            max_individuals: 9999,
        })
        .unwrap();
    }
}

/// The ids of the rows of a table.
fn ids(table: &str) -> Vec<&str> {
    (table.lines())
        .filter(|line| !line.starts_with(['#', 'i']))
        .filter_map(|line| line.split('\t').next())
        .collect()
}

/// The value of a field of the comment line.
fn field(table: &str, name: &str) -> String {
    let comment = table.lines().next().unwrap();
    (comment.split(';'))
        .find_map(|field| field.strip_prefix(name)?.strip_prefix(':'))
        .unwrap_or_else(|| panic!("no {name} in {comment}"))
        .to_string()
}

#[test]
fn empty_distribution_cells_are_never_hits() {
    let panel = Panel::new();
    for correction in [
        CorrectionMethod::None,
        CorrectionMethod::Bonferroni,
        CorrectionMethod::Fdr,
    ] {
        panel.distrib("markers", correction);
        let output = panel.read("distrib");
        let empty = output
            .lines()
            .find(|line| line.starts_with("0\t20\t0\t"))
            .unwrap();
        assert_eq!(empty.split('\t').nth(5), Some("False"));
        assert_eq!(field(&output, "n_fdr_tests"), MARKERS.to_string());
    }
}

#[test]
fn carriage_keeps_the_denominator_through_two_filters() {
    let panel = Panel::new();
    panel.subset("markers", "once", 15, CorrectionMethod::None);
    panel.subset("once", "twice", 17, CorrectionMethod::None);
    carriage::run(&carriage::CarriageParams {
        markers_table_path: panel.text("twice"),
        popmap_file_path: panel.text("popmap"),
        strata_file_path: None,
        output_file_path: panel.text("fit"),
        exposure_file_path: None,
        carriers_file_path: None,
        min_depth: 1,
        threshold: 0.05,
        screen: 1.0,
        exposure: Default::default(),
        tested_only: false,
        emit_all: true,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    let fit = panel.read("fit");
    assert_eq!(field(&fit, "n_visible"), "2");
    assert_eq!(field(&fit, "n_fitted"), "2");
    assert_eq!(field(&fit, "n_tested"), MARKERS.to_string());
    assert_eq!(field(&fit, "n_markers"), MARKERS.to_string());
    let rows: Vec<Vec<f64>> = fit
        .lines()
        .skip(2)
        .map(|row| {
            row.split('\t')
                .skip(10)
                .take(3)
                .map(|v| v.parse().unwrap())
                .collect()
        })
        .collect();
    let mut raw: Vec<_> = rows.iter().map(|row| row[0]).collect();
    raw.sort_by(f64::total_cmp);
    assert!(raw[0] > 0.0 && raw[0] * (MARKERS as f64) < 1.0);
    for row in rows {
        let adjusted = (row[0] * MARKERS as f64).min(1.0);
        let q = adjusted.min(raw[1] * MARKERS as f64 / 2.0);
        assert!((row[1] - adjusted).abs() <= 2e-5 * adjusted);
        assert!((row[2] - q).abs() <= 2e-5 * q);
    }
}

#[test]
fn a_chosen_table_states_the_markers_of_the_first_table() {
    use CorrectionMethod::{Bonferroni, Fdr, None};
    let panel = Panel::new();
    for correction in [None, Bonferroni] {
        panel.subset("markers", "once", 15, correction);
        panel.subset("once", "twice", 17, correction);
        panel.signif("markers", "tested", None);
        panel.subset("tested", "tested.once", 15, correction);
        for (table, rows) in [("once", 5), ("twice", 2), ("tested", 5), ("tested.once", 5)] {
            let table = panel.read(table);
            assert_eq!(field(&table, "n_markers"), "1000", "{correction:?}");
            assert_eq!(ids(&table).len(), rows, "{correction:?}");
        }
    }
    for correction in [None, Bonferroni, Fdr] {
        panel.signif("once", "once.tested", correction);
        assert_eq!(field(&panel.read("once.tested"), "n_markers"), "1000");
    }
}

#[test]
fn signif_finds_the_same_markers_before_and_after_rows_are_chosen() {
    use CorrectionMethod::{Bonferroni, Fdr, None};
    let panel = Panel::new();
    panel.subset("markers", "chosen", 15, None);
    panel.signif("markers", "tested", None);
    for (correction, expected) in [(Bonferroni, vec!["1"]), (Fdr, vec!["1"])] {
        panel.signif("markers", "all", correction);
        assert_eq!(ids(&panel.read("all")), expected, "{correction:?}");
        for table in ["chosen", "tested"] {
            panel.signif(table, "again", correction);
            assert_eq!(panel.read("again"), panel.read("all"), "{correction:?}");
        }
    }
}

#[test]
fn distrib_and_triage_correct_a_chosen_table_for_all_markers() {
    let panel = Panel::new();
    panel.subset("markers", "chosen", 15, CorrectionMethod::None);
    let model = DirectionalModel::directional_screening_v1();
    let strict_calls = |table: &str| {
        triage::run(&triage::TriageParams {
            markers_table_path: panel.text(table),
            popmap_file_path: panel.text("popmap"),
            output_file_path: panel.text("triage"),
            min_depth: 1,
            signif_threshold: 0.05,
            posterior_threshold: 0.9,
            bayes_factor_threshold: 10.0,
            bayes_model: model,
            group1: "M".into(),
            group2: "F".into(),
            backend: PValueBackend::Cpu,
        })
        .unwrap();
        panel.read("triage")
    };
    let expected = strict_calls("markers");
    assert_eq!(field(&expected, "n_markers"), "1000");
    assert_eq!(strict_calls("chosen"), expected);

    for correction in [CorrectionMethod::Bonferroni, CorrectionMethod::Fdr] {
        let row_of_marker_0 = |table: &str| {
            panel.distrib(table, correction);
            let text = panel.read("distrib");
            assert_eq!(field(&text, "n_tests"), "1000", "{table}");
            let row = text.lines().find(|line| line.starts_with("17\t4\t1\t"));
            row.unwrap().to_string()
        };
        let row = row_of_marker_0("markers");
        assert!(row.contains("\tFalse\t"), "{row}");
        assert_eq!(row_of_marker_0("chosen"), row, "{correction:?}");
    }
}

#[test]
fn distrib_with_fdr_leaves_out_markers_that_neither_group_has() {
    let panel = Panel::new();
    let rows = |table: &str| {
        panel.distrib(table, CorrectionMethod::Fdr);
        let text = panel.read("distrib");
        text.lines().skip(1).map(str::to_string).collect::<Vec<_>>()
    };
    let expected = rows("markers");
    // One more individual, of neither group, and as many markers that only this one has
    let table = panel.read("markers");
    let mut lines = table.lines();
    let header = lines.nth(1).unwrap();
    let mut wider = format!("#Number of markers : {}\n{header}\tother\n", 2 * MARKERS);
    for line in lines {
        writeln!(wider, "{line}\t0").unwrap();
    }
    for marker in MARKERS..2 * MARKERS {
        writeln!(wider, "{marker}\tACGTACGT{}\t9", "\t0".repeat(2 * EACH)).unwrap();
    }
    std::fs::write(panel.path("wider"), wider).unwrap();
    assert_eq!(rows("wider"), expected);
    assert_eq!(field(&panel.read("distrib"), "n_tests"), "2000");
}

#[test]
fn subset_corrects_a_chosen_table_for_all_markers() {
    let panel = Panel::new();
    let bonferroni = CorrectionMethod::Bonferroni;
    panel.subset("markers", "chosen", 15, CorrectionMethod::None);
    panel.subset_as("markers", "from.all", 17, bonferroni, true);
    panel.subset_as("chosen", "from.chosen", 17, bonferroni, true);
    let expected = panel.read("from.all");
    assert_eq!(expected.lines().count(), 4, "{expected}");
    assert_eq!(panel.read("from.chosen"), expected);
}

#[test]
fn p_values_that_were_chosen_keep_their_adjusted_value() {
    let all: Vec<f64> = (1..=40).map(|k| f64::from(k * k) / 1600.0).collect();
    let chosen = &all[..7];
    let expected = stats::benjamini_hochberg(&all);
    let found = stats::benjamini_hochberg_among(chosen, all.len() as u64);
    assert!(found.iter().zip(&expected).all(|(a, b)| a >= b));
    let weighted: Vec<(f64, u64)> = chosen.iter().map(|&p| (p, 1)).collect();
    let again = stats::benjamini_hochberg_weighted_among(&weighted, all.len() as u64);
    assert_eq!(found, again);
    // With all other p-values at 1 the two agree
    let mut padded = chosen.to_vec();
    padded.resize(all.len(), 1.0);
    assert_eq!(found, stats::benjamini_hochberg(&padded)[..chosen.len()]);
    // A number below that of the p-values does not make the correction weaker
    assert_eq!(
        stats::benjamini_hochberg_among(&all, 3),
        stats::benjamini_hochberg(&all)
    );
}
