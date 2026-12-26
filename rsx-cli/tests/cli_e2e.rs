// GPL-3.0-or-later
// End-to-end CLI coverage on the small panel under tests/fixtures.

mod common;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fixture(relative: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(relative)
}

fn output_of(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_rsx"))
        .args(args)
        .output()
        .expect("spawn rsx")
}

#[test]
fn process_rejects_excessive_thread_counts_before_starting_workers() {
    let directory = tempfile::tempdir().unwrap();
    let table = directory.path().join("markers.tsv");
    for requested in ["5000", "100000"] {
        let result = output_of(&[
            "process",
            "-i",
            path_str(&fixture("panel/reads")),
            "-o",
            path_str(&table),
            "-T",
            requested,
        ]);
        let error = String::from_utf8_lossy(&result.stderr);
        assert!(
            result.status.code().is_some_and(|code| code != 0),
            "{result:?}"
        );
        assert!(
            error.contains(requested) && error.contains("maximum"),
            "{error}"
        );
        assert!(!table.exists());
    }
}

fn succeed(args: &[&str]) -> Output {
    let output = output_of(args);
    assert!(
        output.status.success(),
        "rsx {args:?} failed with {}\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn fail(args: &[&str]) {
    let output = output_of(args);
    assert!(
        !output.status.success(),
        "rsx {args:?} should fail\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn sequence_rows(body: &str) -> BTreeMap<String, Vec<u16>> {
    let mut rows = BTreeMap::new();
    for line in body.lines() {
        if line.is_empty() || line.starts_with('#') || line.starts_with("id\t") {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let depths = fields[2..]
            .iter()
            .map(|value| value.parse::<u16>().expect("depth"))
            .collect();
        rows.insert(fields[1].to_string(), depths);
    }
    rows
}

fn assert_marker_count(body: &str, rows: &BTreeMap<String, Vec<u16>>) {
    let count_line = body.lines().next().expect("marker count");
    assert!(count_line.starts_with("#Number of markers"), "{count_line}");
    let claimed: usize = count_line
        .split(':')
        .nth(1)
        .expect("count field")
        .trim()
        .parse()
        .expect("count integer");
    assert_eq!(rows.len(), claimed, "{body}");
}

fn path_str(path: &Path) -> &str {
    path.to_str().expect("utf-8 path")
}

#[test]
fn triage_help_distinguishes_calls_from_the_exploratory_row() {
    let output = succeed(&["triage", "--help"]);
    let help = String::from_utf8(output.stdout).unwrap();
    let words = help.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(words.contains("Calls follow input order"));
    assert!(words.contains("highest posterior as exploratory"));
    assert!(words.contains("must exceed this value for Posterior_Call"));
    assert!(words.contains("must exceed this value for Bayes_Factor_Call"));
}

#[test]
fn help_and_version_succeed() {
    let help = succeed(&["--help"]);
    let help_text = String::from_utf8(help.stdout).unwrap();
    assert!(help_text.contains("process"));
    assert!(help_text.contains("signif"));

    let freq_help = succeed(&["freq", "--help"]);
    let freq_text = String::from_utf8(freq_help.stdout).unwrap();
    assert!(freq_text.contains("markers-table"));

    let version = succeed(&["--version"]);
    assert_eq!(
        String::from_utf8(version.stdout).unwrap(),
        format!("rsx {}\n", env!("CARGO_PKG_VERSION"))
    );
}

#[test]
fn missing_inputs_and_bad_groups_exit_nonzero() {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("out.tsv");
    fail(&[
        "freq",
        "-t",
        path_str(&dir.path().join("missing.tsv")),
        "-o",
        path_str(&output),
    ]);
    fail(&[
        "process",
        "-i",
        path_str(dir.path()),
        "-o",
        path_str(&output),
    ]);
    fail(&[
        "distrib",
        "-t",
        path_str(&fixture("panel/popmap.tsv")),
        "-p",
        path_str(&fixture("panel/popmap.tsv")),
        "-o",
        path_str(&output),
        "-G",
        "M",
    ]);
}

#[test]
fn panel_pipeline_matches_the_small_fixture() {
    let dir = tempfile::tempdir().unwrap();
    let markers = dir.path().join("markers.tsv");
    let freq = dir.path().join("freq.tsv");
    let depth = dir.path().join("depth.tsv");
    let distrib = dir.path().join("distrib.tsv");
    let signif = dir.path().join("signif.tsv");
    let subset = dir.path().join("subset.tsv");
    let triage = dir.path().join("triage.tsv");
    let pca = dir.path().join("pca");
    let merged = dir.path().join("merged.tsv");
    let reads = fixture("panel/reads");
    let popmap = fixture("panel/popmap.tsv");

    succeed(&[
        "process",
        "-i",
        path_str(&reads),
        "-o",
        path_str(&markers),
        "-d",
        "1",
        "-T",
        "1",
    ]);
    let processed = std::fs::read_to_string(&markers).unwrap();
    let header = processed.lines().nth(1).unwrap();
    assert_eq!(header, "id\tsequence\tf1\tf2\tf3\tf4\tm1\tm2\tm3\tm4");
    let rows = sequence_rows(&processed);
    assert_marker_count(&processed, &rows);
    assert_eq!(
        rows.get("ATCGATCGATCG").map(Vec::as_slice),
        Some([1, 1, 1, 1, 1, 1, 1, 1].as_slice())
    );
    assert_eq!(
        rows.get("GGGGCCCC").map(Vec::as_slice),
        Some([0, 0, 0, 0, 1, 1, 1, 1].as_slice())
    );
    assert_eq!(
        rows.get("TTTTAAAA").map(Vec::as_slice),
        Some([1, 1, 1, 1, 0, 0, 0, 0].as_slice())
    );

    succeed(&[
        "freq",
        "-t",
        path_str(&markers),
        "-o",
        path_str(&freq),
        "-d",
        "1",
    ]);
    let freq_body = std::fs::read_to_string(&freq).unwrap();
    assert!(freq_body.starts_with("#source:rsx-freq;min_depth:1\n"));
    let frequencies: BTreeMap<usize, u32> = freq_body
        .lines()
        .skip(2)
        .map(|line| {
            let (frequency, count) = line.split_once('\t').unwrap();
            (frequency.parse().unwrap(), count.parse().unwrap())
        })
        .collect();
    assert_eq!(frequencies.get(&4), Some(&2));
    assert_eq!(frequencies.get(&8), Some(&1));
    assert!(frequencies.iter().all(|(frequency, count)| {
        (*frequency == 4 && *count == 2) || (*frequency == 8 && *count == 1) || *count == 0
    }));

    succeed(&[
        "depth",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&depth),
        "--streaming-mode",
        "memory",
    ]);
    let depth_body = std::fs::read_to_string(&depth).unwrap();
    for name in ["f1", "f2", "f3", "f4"] {
        assert!(
            depth_body.contains(&format!("{name}\tF\t2\t2\t1\t1\t1\t1\t1\n")),
            "{depth_body}"
        );
    }
    for name in ["m1", "m2", "m3", "m4"] {
        assert!(
            depth_body.contains(&format!("{name}\tM\t2\t2\t1\t1\t1\t1\t1\n")),
            "{depth_body}"
        );
    }

    succeed(&[
        "distrib",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&distrib),
        "-G",
        "M,F",
        "--correction",
        "none",
    ]);
    let distrib_body = std::fs::read_to_string(&distrib).unwrap();
    assert!(distrib_body.contains("#source:rsx-distrib"));
    assert!(distrib_body.contains("\n4\t0\t1\t"), "{distrib_body}");
    assert!(distrib_body.contains("\n0\t4\t1\t"), "{distrib_body}");
    assert!(distrib_body.contains("\n4\t4\t1\t"), "{distrib_body}");

    succeed(&[
        "signif",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&signif),
        "-G",
        "M,F",
        "--correction",
        "none",
        "--test",
        "fisher",
    ]);
    let signif_body = std::fs::read_to_string(&signif).unwrap();
    assert!(signif_body.contains("#source:rsx-signif"));
    assert!(signif_body.contains("GGGGCCCC"), "{signif_body}");
    assert!(signif_body.contains("TTTTAAAA"), "{signif_body}");
    assert!(
        !signif_body
            .lines()
            .filter(|line| !line.starts_with('#'))
            .any(|line| line.contains("ATCGATCGATCG")),
        "{signif_body}"
    );

    succeed(&[
        "subset",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&subset),
        "-G",
        "M,F",
        "-m",
        "4",
        "-N",
        "0",
    ]);
    let subset_body = std::fs::read_to_string(&subset).unwrap();
    assert!(subset_body.contains("#source:rsx-subset"), "{subset_body}");
    let subset_rows = sequence_rows(&subset_body);
    assert_eq!(subset_rows.len(), 1);
    assert!(subset_rows.contains_key("GGGGCCCC"));

    succeed(&[
        "triage",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&triage),
        "-G",
        "M,F",
    ]);
    let triage_body = std::fs::read_to_string(&triage).unwrap();
    assert!(triage_body.contains("#source:rsx-triage"));
    assert!(triage_body.contains("Candidate_Class"));

    succeed(&[
        "pca",
        "-t",
        path_str(&markers),
        "-o",
        path_str(&pca),
        "-r",
        "2",
    ]);
    let summary = std::fs::read_to_string(pca.join("summary.txt")).unwrap();
    assert!(summary.contains("Markers: 3"), "{summary}");
    assert!(summary.contains("Individuals: 8"), "{summary}");
    assert!(pca.join("eigenvalues.tsv").is_file());
    assert!(pca.join("loadings.tsv").is_file());
    assert!(pca.join("sample_scores.tsv").is_file());

    succeed(&[
        "merge",
        "-o",
        path_str(&merged),
        path_str(&fixture("merge/left.tsv")),
        path_str(&fixture("merge/right.tsv")),
    ]);
    let merged_body = std::fs::read_to_string(&merged).unwrap();
    let merged_rows = sequence_rows(&merged_body);
    assert_marker_count(&merged_body, &merged_rows);
    assert_eq!(
        merged_rows.get("AAAA").map(Vec::as_slice),
        Some([1, 2, 8].as_slice())
    );
    assert_eq!(
        merged_rows.get("CCCC").map(Vec::as_slice),
        Some([4, 0, 0].as_slice())
    );
    assert_eq!(
        merged_rows.get("GGGG").map(Vec::as_slice),
        Some([0, 0, 3].as_slice())
    );
}

#[test]
fn novel_algorithm_cli_commands_run_end_to_end() {
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let markers = dir.path().join("markers.tsv");
    let popmap = dir.path().join("popmap.tsv");
    let popmap_strata = dir.path().join("popmap_strata.tsv");
    let mapped = dir.path().join("mapped.tsv");

    // 16 samples: 8 males (m0..m7), 8 females (f0..f7) across 2 strata (PopA, PopB).
    let mut pf = std::fs::File::create(&popmap).unwrap();
    let mut psf = std::fs::File::create(&popmap_strata).unwrap();
    for i in 0..8 {
        let st = if i < 4 { "PopA" } else { "PopB" };
        writeln!(pf, "m{i}\tM").unwrap();
        writeln!(psf, "m{i}\tM\t{st}").unwrap();
    }
    for i in 0..8 {
        let st = if i < 4 { "PopA" } else { "PopB" };
        writeln!(pf, "f{i}\tF").unwrap();
        writeln!(psf, "f{i}\tF\t{st}").unwrap();
    }

    let mut tf = std::fs::File::create(&markers).unwrap();
    writeln!(tf, "#Number of markers : 26").unwrap();
    write!(tf, "id\tsequence").unwrap();
    for i in 0..8 {
        write!(tf, "\tm{i}").unwrap();
    }
    for i in 0..8 {
        write!(tf, "\tf{i}").unwrap();
    }
    writeln!(tf).unwrap();

    // 16 autosomal markers (depth ~20 in all)
    for k in 0..16 {
        write!(tf, "auto_{k}\tACGTACGTACGT{:04}", k).unwrap();
        for j in 0..16 {
            let d = 18 + ((k + j) % 5);
            write!(tf, "\t{d}").unwrap();
        }
        writeln!(tf).unwrap();
    }
    // 6 Y-linked markers (male-specific)
    for k in 0..6 {
        write!(tf, "y_{k}\tGGGGTTTTCCCC{:04}", k).unwrap();
        for _ in 0..8 {
            write!(tf, "\t15").unwrap();
        }
        for _ in 0..8 {
            write!(tf, "\t0").unwrap();
        }
        writeln!(tf).unwrap();
    }
    // 2 X-linked 2:1 dosage markers (F ~ 40, M ~ 20)
    for k in 0..2 {
        write!(tf, "x_{k}\tTTTTTTTTCCCC{:04}", k).unwrap();
        for _ in 0..8 {
            write!(tf, "\t20").unwrap();
        }
        for _ in 0..8 {
            write!(tf, "\t40").unwrap();
        }
        writeln!(tf).unwrap();
    }
    // 1 X/Y gametolog SNP pair (Hamming-1 at pos 14: G vs T; males carry both, females only A)
    write!(tf, "gam_x\tACGTACGTACGTACGTACGT").unwrap();
    for _ in 0..16 {
        write!(tf, "\t12").unwrap();
    }
    writeln!(tf).unwrap();
    write!(tf, "gam_y\tACGTACGTACGTACTTACGT").unwrap();
    for _ in 0..8 {
        write!(tf, "\t12").unwrap();
    }
    for _ in 0..8 {
        write!(tf, "\t0").unwrap();
    }
    writeln!(tf).unwrap();

    // Mapped TSV for `windows`
    let mut mf = std::fs::File::create(&mapped).unwrap();
    writeln!(mf, "Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif\tBayes_Factor\tPosterior_SexLinked").unwrap();
    for i in 0..20 {
        let pos = i * 50_000 + 10_000;
        let in_sdr = (400_000..=700_000).contains(&pos);
        let (b, p, bf) = if in_sdr {
            (0.9, 1e-5, 300.0)
        } else {
            (0.01, 0.5, 0.5)
        };
        writeln!(
            mf,
            "chrS\t{pos}\t1200000\tm_{i}\t{b}\t{p}\t0.01\tFalse\t{bf}\t0.9"
        )
        .unwrap();
    }

    // 1. dosage
    let dosage_out = dir.path().join("dosage.tsv");
    succeed(&[
        "dosage",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&dosage_out),
        "-G",
        "F,M",
        "--all",
    ]);
    let dosage_body = std::fs::read_to_string(&dosage_out).unwrap();
    assert!(dosage_body.contains("#source:rsx-dosage"));
    assert!(
        dosage_body.contains("group1-hemizygous_2x"),
        "{dosage_body}"
    );

    // 2. cmh
    let cmh_out = dir.path().join("cmh.tsv");
    succeed(&[
        "cmh",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap_strata),
        "-o",
        path_str(&cmh_out),
        "-G",
        "M,F",
    ]);
    let cmh_body = std::fs::read_to_string(&cmh_out).unwrap();
    assert!(cmh_body.contains("#source:rsx-cmh"));
    assert!(cmh_body.contains("y_0"), "{cmh_body}");

    // 2b. carriage: too few common markers for axes, so it runs on the size factors
    let carriage_out = dir.path().join("carriage.tsv");
    let carriers_out = dir.path().join("carriers.tsv");
    let exposure_out = dir.path().join("exposure.tsv");
    succeed(&[
        "carriage",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap_strata),
        "-o",
        path_str(&carriage_out),
        "--carriers",
        path_str(&carriers_out),
        "--exposure",
        path_str(&exposure_out),
        "-G",
        "M,F",
    ]);
    let carriage_body = std::fs::read_to_string(&carriage_out).unwrap();
    assert!(carriage_body.contains("#source:rsx-carriage"));
    assert!(carriage_body.contains("n_strata:2"), "{carriage_body}");
    let hits: Vec<&str> = carriage_body
        .lines()
        .skip(2)
        .map(|line| line.split('\t').next().unwrap())
        .collect();
    // The male markers, and none that everybody carries
    assert_eq!(hits, ["y_0", "y_1", "y_2", "y_3", "y_4", "y_5", "gam_y"]);
    let carriers_body = std::fs::read_to_string(&carriers_out).unwrap();
    assert_eq!(carriers_body.lines().count(), hits.len() + 1);
    let exposure_body = std::fs::read_to_string(&exposure_out).unwrap();
    assert!(exposure_body.starts_with("individual\tsize_factor\n"));
    assert_eq!(exposure_body.lines().count(), 17);

    // 3. assoc
    let assoc_out = dir.path().join("assoc.tsv");
    succeed(&[
        "assoc",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&assoc_out),
        "-G",
        "M,F",
        "--pcs",
        "1",
        "--all",
    ]);
    let assoc_body = std::fs::read_to_string(&assoc_out).unwrap();
    assert!(assoc_body.contains("#source:rsx-assoc"));
    assert!(assoc_body.contains("Score_Chi2"), "{assoc_body}");

    // 4. sexcheck
    let sexcheck_out = dir.path().join("sexcheck.tsv");
    succeed(&[
        "sexcheck",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&sexcheck_out),
        "-G",
        "M,F",
    ]);
    let sexcheck_body = std::fs::read_to_string(&sexcheck_out).unwrap();
    assert!(sexcheck_body.contains("sex_system:XY"), "{sexcheck_body}");
    assert!(sexcheck_body.contains("concordant"), "{sexcheck_body}");

    // 5. windows
    let windows_out = dir.path().join("windows.tsv");
    succeed(&[
        "windows",
        "-i",
        path_str(&mapped),
        "-o",
        path_str(&windows_out),
        "-w",
        "300000",
        "-s",
        "100000",
    ]);
    let windows_body = std::fs::read_to_string(&windows_out).unwrap();
    assert!(
        windows_body.contains("#sdr_peak:contig=chrS"),
        "{windows_body}"
    );
    assert!(windows_body.contains("ACAT_P"), "{windows_body}");

    // 6. alleles
    let alleles_out = dir.path().join("alleles.tsv");
    succeed(&[
        "alleles",
        "-t",
        path_str(&markers),
        "-p",
        path_str(&popmap),
        "-o",
        path_str(&alleles_out),
        "-G",
        "M,F",
        "--all",
    ]);
    let alleles_body = std::fs::read_to_string(&alleles_out).unwrap();
    assert!(alleles_body.contains("gam_x\tgam_y\t"), "{alleles_body}");
    assert!(
        alleles_body.contains("group1-heterogametic_gametolog"),
        "{alleles_body}"
    );

    // 7. discover (no popmap!)
    let discover_out = dir.path().join("discover.tsv");
    let discover_markers = dir.path().join("discover_markers.tsv");
    succeed(&[
        "discover",
        "-t",
        path_str(&markers),
        "-o",
        path_str(&discover_out),
        "--markers-out",
        path_str(&discover_markers),
    ]);
    let discover_body = std::fs::read_to_string(&discover_out).unwrap();
    assert!(discover_body.contains("#source:rsx-discover"));
    assert!(discover_body.contains("GroupA"), "{discover_body}");
    assert!(discover_body.contains("GroupB"), "{discover_body}");
}

#[test]
fn classify_tells_the_kind_of_every_marker() {
    let dir = tempfile::tempdir().unwrap();
    let (markers, popmap) = common::write_kinds_panel(dir.path());
    let run = |command: &str, name: &str, options: &[&str]| -> (String, String) {
        let path = dir.path().join(name);
        let input = [
            "-t",
            path_str(&markers),
            "-p",
            path_str(&popmap),
            "-G",
            "M,F",
        ];
        let output = succeed(&[&[command, "-o", path_str(&path)], &input[..], options].concat());
        let messages = String::from_utf8(output.stderr).unwrap();
        (std::fs::read_to_string(&path).unwrap(), messages)
    };

    let (kinds, messages) = run("classify", "kinds.tsv", &[]);
    assert!(
        messages.contains(
            "classify: 3 markers, heterogametic group M, 1 YW-only, 1 YW-version, \
             0 YW-repeat, 1 XZ-shared, 0 XZ-linked, 0 unlinked, 0 unresolved"
        ),
        "{messages}"
    );
    assert!(kinds.starts_with("#source:rsx-classify;min_depth:1;"));
    let rows: Vec<Vec<&str>> = (kinds.lines().skip(1))
        .map(|line| line.split('\t').collect())
        .collect();
    let column = |name: &str| {
        let position = rows[0].iter().position(|&column| column == name).unwrap();
        rows[1..]
            .iter()
            .map(|row| row[position])
            .collect::<Vec<_>>()
    };
    assert_eq!(column("id"), ["only", "version", "shared"]);
    assert_eq!(column("Kind"), ["YW-only", "YW-version", "XZ-shared"]);
    assert_eq!(column("Nearest_Version"), ["NA", "version_x", "shared_x"]);
    assert_eq!(column("M_Present"), ["16", "16", "16"]);
    assert_eq!(column("F_Present"), ["0", "0", "2"]);

    // The table of `signif` names the same markers.
    run("signif", "signif.tsv", &[]);
    let list = dir.path().join("signif.tsv");
    let (listed, _) = run("classify", "listed.tsv", &["--markers", path_str(&list)]);
    assert_eq!(listed, kinds);

    // The other values of the options reach the settings of the output.
    let checked = common::write_checked_sexes(dir.path());
    let (changed, messages) = run(
        "classify",
        "changed.tsv",
        &[
            "--sexcheck",
            path_str(&checked),
            "--sexcheck-error",
            "0.004",
            "-d",
            "3",
            "-S",
            "0.01",
            "--correction",
            "none",
            "--test",
            "fisher",
            "--heterogametic",
            "M",
            "--max-differences",
            "2",
            "--max-gap",
            "4",
            "--label-error",
            "0.02",
            "--prior-probability",
            "0.1",
            "--min-posterior",
            "0.9",
        ],
    );
    assert!(
        messages.contains("no result of sexcheck, reported group used: F31"),
        "{messages}"
    );
    let settings = changed.lines().next().unwrap();
    for setting in [
        "min_depth:3",
        "sexcheck_error:0.004",
        "signif_threshold:0.01",
        "correction:none",
        "test:fisher",
        "heterogametic:M",
        "max_differences:2",
        "max_differences_with_gap:2",
        "max_gap:4",
        "label_error:0.02",
        "linkage_prior:0.1",
        "min_posterior:0.9",
    ] {
        assert!(settings.split(';').any(|s| s == setting), "{settings}");
    }

    let output = dir.path().join("refused.tsv");
    for refused in [["--correction", "fdr"], ["--sexcheck-error", "0.004"]] {
        let input = [
            "classify",
            "-t",
            path_str(&markers),
            "-p",
            path_str(&popmap),
            "-o",
            path_str(&output),
        ];
        fail(&[&input[..], &refused].concat());
        assert!(!output.exists(), "{refused:?}");
    }
}

#[cfg(feature = "map")]
#[test]
fn map_appends_the_differences_on_request() {
    let dir = tempfile::tempdir().unwrap();
    let panel = Path::new(env!("CARGO_MANIFEST_DIR")).join("../benchmarks/data/small");
    let markers = dir.path().join("markers.tsv");
    succeed(&[
        "process",
        "-i",
        path_str(&panel.join("reads")),
        "-o",
        path_str(&markers),
        "-d",
        "5",
    ]);
    let map = |options: &[&str]| {
        let path = dir.path().join("mapped.tsv");
        let (popmap, genome) = (panel.join("popmap.tsv"), panel.join("genome.fa"));
        let input = [
            "map",
            "-t",
            path_str(&markers),
            "-p",
            path_str(&popmap),
            "-g",
            path_str(&genome),
            "-o",
            path_str(&path),
            "-G",
            "M,F",
        ];
        succeed(&[&input[..], options].concat());
        std::fs::read_to_string(&path).unwrap()
    };
    let (plain, extended) = (map(&[]), map(&["--differences"]));
    assert_eq!(plain.lines().next(), extended.lines().next());
    assert_eq!(plain.lines().count(), extended.lines().count());

    // The option adds one column and changes nothing else.
    let mut columns = Vec::new();
    for (plain, extended) in plain.lines().zip(extended.lines()).skip(1) {
        let (rest, last) = extended.rsplit_once('\t').unwrap();
        assert_eq!(rest, plain);
        columns.push(last);
    }
    assert_eq!(columns[0], "Differences");
    let identical = columns[1..].iter().filter(|&&last| last == "0").count();
    assert!(identical > 0, "{extended}");
    let counts = plain.lines().next().unwrap();
    assert!(
        counts
            .split(';')
            .any(|c| c == format!("n_identical:{identical}")),
        "{counts}"
    );
}

#[test]
fn classify_warns_when_a_sexcheck_call_reverses_at_another_depth() {
    let dir = tempfile::tempdir().unwrap();
    let (markers, popmap) = common::write_kinds_panel(dir.path());
    let checked = common::write_checked_sexes(dir.path());
    let body = std::fs::read_to_string(&checked).unwrap();
    let classified = dir.path().join("classified.tsv");
    for depths in ["5,10", "NA", "none"] {
        let file = format!("#source:rsx-sexcheck;opposite_depths:{depths}\n{body}");
        std::fs::write(&checked, file).unwrap();
        let output = succeed(&[
            "classify",
            "-t",
            path_str(&markers),
            "-p",
            path_str(&popmap),
            "-G",
            "M,F",
            "-o",
            path_str(&classified),
            "--sexcheck",
            path_str(&checked),
        ]);
        let messages = String::from_utf8(output.stderr).unwrap();
        assert_eq!(
            messages.contains("opposite group at read depths"),
            depths == "5,10",
            "{messages}"
        );
    }
}
