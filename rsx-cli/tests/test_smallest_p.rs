// GPL-3.0-or-later
// What signif, distrib and triage tell about a panel that is too small to find anything.

use std::path::Path;
use std::process::Command;

const MARKERS: usize = 1000;

/// Write a table of `MARKERS` markers and the population map of its individuals. The first marker
/// is in all males and no female, the others are in every individual.
fn write_panel(dir: &Path, males: usize, females: usize) {
    let names: Vec<String> = (0..males)
        .map(|i| format!("m{i}"))
        .chain((0..females).map(|i| format!("f{i}")))
        .collect();
    let mut table = format!("#Number of markers : {MARKERS}\nid\tsequence");
    let mut popmap = String::new();
    for name in &names {
        table.push_str(&format!("\t{name}"));
        popmap.push_str(&format!("{name}\t{}\n", name[..1].to_uppercase()));
    }
    for id in 0..MARKERS {
        table.push_str(&format!("\n{id}\tACGT"));
        for individual in 0..names.len() {
            let present = id > 0 || individual < males;
            table.push_str(if present { "\t9" } else { "\t0" });
        }
    }
    std::fs::write(dir.join("markers.tsv"), table + "\n").unwrap();
    std::fs::write(dir.join("popmap.tsv"), popmap).unwrap();
}

/// Run `command` on the panel and return the result and what it printed as warnings.
fn run(dir: &Path, command: &str, options: &[&str]) -> (String, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_rsx"))
        .current_dir(dir)
        .args([command, "-t", "markers.tsv", "-p", "popmap.tsv"])
        .args(["-o", "result.tsv", "-G", "M,F", "--no-cite"])
        .args(options)
        .output()
        .expect("spawn rsx");
    let messages = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{command} {options:?}: {messages}");
    let result = std::fs::read_to_string(dir.join("result.tsv")).unwrap();
    (result, messages)
}

#[test]
fn a_small_panel_is_warned_and_a_large_one_is_not() {
    let small = tempfile::tempdir().unwrap();
    write_panel(small.path(), 11, 9);
    let large = tempfile::tempdir().unwrap();
    write_panel(large.path(), 20, 20);

    for command in ["signif", "distrib", "triage"] {
        let (result, messages) = run(small.path(), command, &[]);
        for part in [
            &format!("warning: {command}: 1000 markers were tested in 11 M and 9 F"),
            "reaches p = 5.80982e-05",
            "only below 5e-05 (0.05 divided by 1000 markers)",
            "No marker can pass",
            "at least 11 M and 11 F",
        ] {
            assert!(messages.contains(part), "{command}: {part}: {messages}");
        }
        let settings = result.lines().next().unwrap();
        assert!(
            settings.contains(";n_markers:1000;") && settings.ends_with(";smallest_p:5.80982e-05"),
            "{settings}"
        );

        let (result, messages) = run(large.path(), command, &[]);
        assert!(!messages.contains("warning"), "{command}: {messages}");
        let settings = result.lines().next().unwrap();
        assert!(settings.contains(";smallest_p:"), "{settings}");
    }
}

#[test]
fn the_warning_follows_the_test_and_the_correction() {
    let dir = tempfile::tempdir().unwrap();
    write_panel(dir.path(), 11, 9);
    let signif = |options: &[&str]| {
        let (result, messages) = run(dir.path(), "signif", options);
        let hits = result
            .lines()
            .filter(|line| line.starts_with("0\t"))
            .count();
        (hits, messages)
    };

    assert_eq!(signif(&[]).0, 0);
    // The exact p-value of the same table passes, and the marker is found
    assert_eq!(signif(&["--test", "fisher"]), (1, String::new()));
    assert_eq!(signif(&["--correction", "none"]), (1, String::new()));

    let (hits, messages) = signif(&["--correction", "fdr"]);
    assert_eq!(hits, 0);
    assert!(
        messages.contains("Nothing passes unless 2 markers are as good as that"),
        "{messages}"
    );

    // FASTA has no line for the settings, so the warning is all that tells about them
    let (result, messages) = run(dir.path(), "signif", &["--output-fasta"]);
    assert_eq!(result, "");
    assert!(messages.contains("No marker can pass"), "{messages}");
}
