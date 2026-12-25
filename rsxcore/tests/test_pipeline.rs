// GPL-3.0-or-later
// Integration tests: end-to-end pipeline validation

use std::io::Write;
use std::path::PathBuf;

fn test_dir() -> PathBuf {
    // Unique per test process/thread so nextest can run in parallel.
    tempfile::tempdir().expect("tempdir").keep()
}

fn create_test_markers_table(dir: &std::path::Path) -> PathBuf {
    let path = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&path).unwrap();
    // 5 individuals, 4 markers
    writeln!(f, "#Number of markers : 4").unwrap();
    writeln!(f, "id\tsequence\tind1\tind2\tind3\tind4\tind5").unwrap();
    // Marker 0: present in all (depths 10, 5, 8, 12, 7)
    writeln!(f, "0\tATCGATCG\t10\t5\t8\t12\t7").unwrap();
    // Marker 1: present in M only (ind1, ind2, ind3 are M)
    writeln!(f, "1\tGGGGAAAA\t15\t20\t10\t0\t0").unwrap();
    // Marker 2: present in F only (ind4, ind5 are F)
    writeln!(f, "2\tCCCCTTTT\t0\t0\t0\t25\t30").unwrap();
    // Marker 3: present in most
    writeln!(f, "3\tAAAATTTT\t5\t0\t3\t8\t6").unwrap();
    path
}

fn create_test_popmap(dir: &std::path::Path) -> PathBuf {
    let path = dir.join("popmap.tsv");
    let mut f = std::fs::File::create(&path).unwrap();
    writeln!(f, "ind1\tM").unwrap();
    writeln!(f, "ind2\tM").unwrap();
    writeln!(f, "ind3\tM").unwrap();
    writeln!(f, "ind4\tF").unwrap();
    writeln!(f, "ind5\tF").unwrap();
    path
}

fn create_test_fastq_dir(dir: &std::path::Path) -> PathBuf {
    let input_dir = dir.join("reads");
    std::fs::create_dir_all(&input_dir).unwrap();

    // Create a small FASTQ file for each individual
    for name in &["ind1", "ind2", "ind3", "ind4", "ind5"] {
        let path = input_dir.join(format!("{name}.fq"));
        let mut f = std::fs::File::create(&path).unwrap();
        // Each individual gets 2 reads of the same sequence (depth 2)
        writeln!(f, "@read1").unwrap();
        writeln!(f, "ATCGATCGATCG").unwrap();
        writeln!(f, "+").unwrap();
        writeln!(f, "IIIIIIIIIIII").unwrap();
        writeln!(f, "@read2").unwrap();
        writeln!(f, "ATCGATCGATCG").unwrap();
        writeln!(f, "+").unwrap();
        writeln!(f, "IIIIIIIIIIII").unwrap();
        // ind1 and ind2 get an extra unique sequence
        if *name == "ind1" || *name == "ind2" {
            writeln!(f, "@read3").unwrap();
            writeln!(f, "GGGGAAAA").unwrap();
            writeln!(f, "+").unwrap();
            writeln!(f, "IIIIIIII").unwrap();
        }
    }

    input_dir
}

#[cfg(feature = "map")]
fn create_test_genome(dir: &std::path::Path) -> PathBuf {
    let path = dir.join("genome.fa");
    let mut f = std::fs::File::create(&path).unwrap();
    writeln!(f, ">chr1").unwrap();
    writeln!(f, "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG").unwrap();
    writeln!(f, "GGGGAAAACCCCTTTTAAAATTTTCCCCGGGGTTTTAAAA").unwrap();
    writeln!(f, ">chr2").unwrap();
    writeln!(f, "TTTTCCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCC").unwrap();
    path
}

#[test]
fn test_freq_command() {
    let dir = test_dir().join("freq");
    std::fs::create_dir_all(&dir).unwrap();
    let table = create_test_markers_table(&dir);
    let output = dir.join("freq_output.tsv");

    rsx_core::commands::freq::run(&rsx_core::commands::freq::FreqParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("#source:rsx-freq"));
    assert!(content.contains("Frequency\tCount"));
    // Marker 1 is present in 3 individuals, marker 2 in 2, marker 3 in 4, marker 0 in 5
    let lines: Vec<&str> = content.lines().collect();
    assert!(lines.len() > 2); // header + comment + data lines
}

#[test]
fn test_depth_command() {
    let dir = test_dir().join("depth");
    std::fs::create_dir_all(&dir).unwrap();
    let table = create_test_markers_table(&dir);
    let popmap = create_test_popmap(&dir);
    let output = dir.join("depth_output.tsv");

    rsx_core::commands::depth::run(&rsx_core::commands::depth::DepthParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_frequency: 0.5,
        streaming: false,
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("Sample\tGroup\tReads\tMarkers"));
    // Check that all 5 individuals appear
    assert!(content.contains("ind1\tM"));
    assert!(content.contains("ind5\tF"));

    let ind1 = content
        .lines()
        .find(|line| line.starts_with("ind1\t"))
        .expect("ind1 depth row present");
    let fields: Vec<&str> = ind1.split('\t').collect();
    assert_eq!(fields[2], "30", "ind1 retained read count");
    assert_eq!(fields[3], "3", "ind1 marker count");
    assert_eq!(fields[4], "4", "ind1 retained marker count");
    assert_eq!(fields[5], "0", "ind1 minimum retained depth");
    assert_eq!(fields[6], "15", "ind1 maximum retained depth");
    assert_eq!(fields[8], "7", "ind1 average retained depth");
}

#[test]
fn test_distrib_command() {
    let dir = test_dir().join("distrib");
    std::fs::create_dir_all(&dir).unwrap();
    let table = create_test_markers_table(&dir);
    let popmap = create_test_popmap(&dir);
    let output = dir.join("distrib_output.tsv");

    rsx_core::commands::distrib::run(&rsx_core::commands::distrib::DistribParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::Bonferroni,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        bayes_model: rsx_core::stats::DirectionalModel::directional_screening_v1(),
        group1: String::new(),
        group2: String::new(),
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("#source:rsx-distrib"));
    assert!(content.contains("Markers\tP\tCorrectedP\tSignif\tBias"));
    // The sex-specific markers should show up in the distribution
    let lines: Vec<&str> = content.lines().collect();
    assert!(lines.len() > 2);
}

fn write_sex_linked_panel(dir: &std::path::Path) -> (PathBuf, PathBuf) {
    use std::io::Write;
    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : 2").unwrap();
    write!(f, "id\tsequence").unwrap();
    for i in 0..8 {
        write!(f, "\tm{i}").unwrap();
    }
    for i in 0..8 {
        write!(f, "\tf{i}").unwrap();
    }
    writeln!(f).unwrap();
    write!(f, "0\tMONLYSEQ").unwrap();
    for _ in 0..8 {
        write!(f, "\t10").unwrap();
    }
    for _ in 0..8 {
        write!(f, "\t0").unwrap();
    }
    writeln!(f).unwrap();
    write!(f, "1\tFONLYSEQ").unwrap();
    for _ in 0..8 {
        write!(f, "\t0").unwrap();
    }
    for _ in 0..8 {
        write!(f, "\t10").unwrap();
    }
    writeln!(f).unwrap();
    let popmap = dir.join("popmap.tsv");
    let mut p = std::fs::File::create(&popmap).unwrap();
    for i in 0..8 {
        writeln!(p, "m{i}\tM").unwrap();
    }
    for i in 0..8 {
        writeln!(p, "f{i}\tF").unwrap();
    }
    (table, popmap)
}

#[test]
fn distrib_posterior_uses_the_configured_direction_weight() {
    use rsx_core::stats::DirectionalModel;

    let dir = test_dir().join("distrib_directional_model");
    std::fs::create_dir_all(&dir).unwrap();
    let (table, popmap) = write_sex_linked_panel(&dir);
    let run = |name: &str, group1_linked_weight: f64| {
        let output = dir.join(name);
        rsx_core::commands::distrib::run(&rsx_core::commands::distrib::DistribParams {
            markers_table_path: table.to_string_lossy().into_owned(),
            popmap_file_path: popmap.to_string_lossy().into_owned(),
            output_file_path: output.to_string_lossy().into_owned(),
            min_depth: 1,
            signif_threshold: 0.05,
            correction: rsx_core::test_method::CorrectionMethod::None,
            test_method: rsx_core::test_method::TestMethod::ChiSquared,
            output_bayes: true,
            bayes_model: DirectionalModel {
                linkage_prior: 0.5,
                linked_prevalence: 0.9,
                null_prevalence: 0.3,
                group1_linked_weight,
                ..DirectionalModel::directional_screening_v1()
            },
            group1: "M".into(),
            group2: "F".into(),
        })
        .unwrap();
        let content = std::fs::read_to_string(output).unwrap();
        content
            .lines()
            .find(|line| line.starts_with("8\t0\t"))
            .unwrap()
            .split('\t')
            .nth(8)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };

    let group1_weighted = run("group1.tsv", 0.99);
    let group2_weighted = run("group2.tsv", 0.01);
    assert!(group1_weighted > group2_weighted);
}

#[test]
fn test_signif_command() {
    let dir = test_dir().join("signif");
    std::fs::create_dir_all(&dir).unwrap();
    let (table, popmap) = write_sex_linked_panel(&dir);
    let output = dir.join("signif_output.tsv");

    rsx_core::commands::signif::run(&rsx_core::commands::signif::SignifParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::None,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        output_fasta: false,
        bayes_model: rsx_core::stats::DirectionalModel::directional_screening_v1(),
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("#source:rsx-signif"));
    assert!(
        content.contains("MONLYSEQ"),
        "male-biased marker must pass uncorrected signif: {content}"
    );
    assert!(
        content.contains("FONLYSEQ"),
        "female-biased marker must pass uncorrected signif: {content}"
    );
}

#[test]
fn test_signif_fasta_output() {
    let dir = test_dir().join("signif_fasta");
    std::fs::create_dir_all(&dir).unwrap();
    let (table, popmap) = write_sex_linked_panel(&dir);
    let output = dir.join("signif_output.fa");

    rsx_core::commands::signif::run(&rsx_core::commands::signif::SignifParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::None,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        output_fasta: true,
        bayes_model: rsx_core::stats::DirectionalModel::directional_screening_v1(),
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();

    let fa = std::fs::read_to_string(&output).unwrap();
    assert!(output.exists());
    assert!(
        fa.contains("MONLYSEQ") || fa.contains("FONLYSEQ"),
        "FASTA must include at least one sex-linked sequence: {fa}"
    );
}

#[test]
fn test_triage_command_outputs_biological_candidate_classes() {
    let dir = test_dir().join("triage");
    std::fs::create_dir_all(&dir).unwrap();

    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : 3").unwrap();
    write!(f, "id\tsequence").unwrap();
    for i in 1..=10 {
        write!(f, "\tm{i}").unwrap();
    }
    for i in 1..=10 {
        write!(f, "\tf{i}").unwrap();
    }
    writeln!(f).unwrap();
    write!(f, "0\tALL").unwrap();
    for _ in 1..=20 {
        write!(f, "\t10").unwrap();
    }
    writeln!(f).unwrap();
    write!(f, "1\tMONLY").unwrap();
    for _ in 1..=10 {
        write!(f, "\t10").unwrap();
    }
    for _ in 1..=10 {
        write!(f, "\t0").unwrap();
    }
    writeln!(f).unwrap();
    write!(f, "2\tFONLY").unwrap();
    for _ in 1..=10 {
        write!(f, "\t0").unwrap();
    }
    for _ in 1..=10 {
        write!(f, "\t10").unwrap();
    }
    writeln!(f).unwrap();

    let popmap = dir.join("popmap.tsv");
    let mut f = std::fs::File::create(&popmap).unwrap();
    for i in 1..=10 {
        writeln!(f, "m{i}\tM").unwrap();
    }
    for i in 1..=10 {
        writeln!(f, "f{i}\tF").unwrap();
    }

    let output = dir.join("triage.tsv");
    rsx_core::commands::triage::run(&rsx_core::commands::triage::TriageParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        posterior_threshold: 0.9,
        bayes_factor_threshold: 10.0,
        bayes_model: rsx_core::stats::DirectionalModel::directional_screening_v1(),
        group1: "M".to_string(),
        group2: "F".to_string(),
        backend: rsx_core::compute_backend::PValueBackend::Cpu,
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("#source:rsx-triage"));
    assert!(content.contains("Candidate_Class"));
    assert!(content.contains("strict+posterior"));
    assert!(content.contains("M-biased"));
    assert!(content.contains("F-biased"));
    assert!(!content.contains("0\tALL"));
}

#[test]
fn test_subset_command() {
    let dir = test_dir().join("subset");
    std::fs::create_dir_all(&dir).unwrap();
    let table = create_test_markers_table(&dir);
    let popmap = create_test_popmap(&dir);
    let output = dir.join("subset_output.tsv");

    rsx_core::commands::subset::run(&rsx_core::commands::subset::SubsetParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::None,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        output_fasta: false,
        group1: String::new(),
        group2: String::new(),
        min_group1: 2,
        min_group2: 0,
        max_group1: 3,
        max_group2: 0,
        min_individuals: 2,
        max_individuals: 5,
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("#source:rsx-subset"));
}

#[test]
fn test_process_command() {
    let dir = test_dir().join("process");
    std::fs::create_dir_all(&dir).unwrap();
    let input_dir = create_test_fastq_dir(&dir);
    let output = dir.join("markers_table.tsv");

    rsx_core::commands::process::run(&rsx_core::commands::process::ProcessParams {
        input_dir_path: input_dir.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        n_threads: 2,
        min_depth: 1,
        kmer_dedup: None,
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("#Number of markers"));
    assert!(content.contains("id\tsequence"));
    // Should have the common sequence ATCGATCGATCG in all 5 individuals
    assert!(content.contains("ATCGATCGATCG"));
    // Should have the M-only sequence GGGGAAAA
    assert!(content.contains("GGGGAAAA"));
}

#[test]
#[cfg(feature = "map")]
fn test_map_command() {
    let dir = test_dir().join("map");
    std::fs::create_dir_all(&dir).unwrap();
    let table = create_test_markers_table(&dir);
    let popmap = create_test_popmap(&dir);
    let genome = create_test_genome(&dir);
    let output = dir.join("map_output.tsv");

    rsx_core::commands::map::run(&rsx_core::commands::map::MapParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        genome_file_path: genome.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
        min_quality: 0, // low quality for test data (short sequences)
        min_frequency: 0.1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::Bonferroni,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        output_differences: false,
        group1: String::new(),
        group2: String::new(),
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    assert!(content.contains("#source:rsx-map"));
    assert!(content.contains("Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif"));
}

#[test]
fn test_pca_command_uses_depth_values() {
    let dir = test_dir().join("pca");
    std::fs::create_dir_all(&dir).unwrap();
    let table = create_test_markers_table(&dir);
    let output_dir = dir.join("pca_output");

    rsx_core::commands::pca::run(&rsx_core::commands::pca::PcaParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        output_dir: output_dir.to_str().unwrap().to_string(),
        min_depth: 1,
        n_components: Some(2),
        backend: rsx_core::compute_backend::PValueBackend::Cpu,
    })
    .unwrap();

    let summary = std::fs::read_to_string(output_dir.join("summary.txt")).unwrap();
    let total_variance = summary
        .lines()
        .find_map(|line| line.strip_prefix("Total variance: "))
        .expect("PCA summary contains total variance")
        .parse::<f64>()
        .unwrap();
    assert!(
        total_variance > 0.0,
        "PCA total variance must reflect non-zero depth values"
    );
}

#[test]
fn test_full_pipeline() {
    // End-to-end: process -> freq -> distrib -> signif
    let dir = test_dir().join("full_pipeline");
    std::fs::create_dir_all(&dir).unwrap();

    // Step 1: Process reads into markers table
    let input_dir = create_test_fastq_dir(&dir);
    let markers_table = dir.join("markers.tsv");

    rsx_core::commands::process::run(&rsx_core::commands::process::ProcessParams {
        input_dir_path: input_dir.to_str().unwrap().to_string(),
        output_file_path: markers_table.to_str().unwrap().to_string(),
        n_threads: 2,
        min_depth: 1,
        kmer_dedup: None,
    })
    .unwrap();
    assert!(markers_table.exists());

    // Create popmap for our test individuals
    let popmap = create_test_popmap(&dir);

    // Step 2: Freq
    let freq_out = dir.join("freq.tsv");
    rsx_core::commands::freq::run(&rsx_core::commands::freq::FreqParams {
        markers_table_path: markers_table.to_str().unwrap().to_string(),
        output_file_path: freq_out.to_str().unwrap().to_string(),
        min_depth: 1,
    })
    .unwrap();
    assert!(freq_out.exists());

    // Step 3: Distrib
    let distrib_out = dir.join("distrib.tsv");
    rsx_core::commands::distrib::run(&rsx_core::commands::distrib::DistribParams {
        markers_table_path: markers_table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: distrib_out.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::Bonferroni,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        bayes_model: rsx_core::stats::DirectionalModel::directional_screening_v1(),
        group1: String::new(),
        group2: String::new(),
    })
    .unwrap();
    assert!(distrib_out.exists());

    // Step 4: Signif
    let signif_out = dir.join("signif.tsv");
    rsx_core::commands::signif::run(&rsx_core::commands::signif::SignifParams {
        markers_table_path: markers_table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: signif_out.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::None,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        output_fasta: false,
        bayes_model: rsx_core::stats::DirectionalModel::directional_screening_v1(),
        group1: String::new(),
        group2: String::new(),
    })
    .unwrap();
    assert!(signif_out.exists());

    // Verify the processed markers table can be read back
    let content = std::fs::read_to_string(&markers_table).unwrap();
    let lines: Vec<&str> = content.lines().collect();
    assert!(lines.len() >= 3); // comment + header + at least 1 marker
}
