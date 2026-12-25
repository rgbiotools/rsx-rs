// GPL-3.0-or-later
// Strict numerical precision tests: verify rsx-rs matches C++ radsex exactly.

use std::io::Write;
use std::path::PathBuf;

fn test_dir() -> PathBuf {
    tempfile::tempdir().expect("tempdir").keep()
}

/// Tables with more than 4 MiB of rows are parsed in chunks. A smaller one would
/// only compare the serial path with itself.
#[cfg(feature = "parallel")]
fn assert_parsed_in_parallel(table: &std::path::Path) {
    let bytes = std::fs::metadata(table).unwrap().len();
    assert!(bytes > (4 << 20) + 1_024, "{bytes} bytes");
}

fn create_precision_markers(dir: &std::path::Path, n_ind: u16) -> PathBuf {
    let path = dir.join("precision_markers.tsv");
    let mut f = std::fs::File::create(&path).unwrap();
    let n_markers = 100;
    writeln!(f, "#Number of markers : {n_markers}").unwrap();
    write!(f, "id\tsequence").unwrap();
    for i in 0..n_ind {
        write!(f, "\tind{i}").unwrap();
    }
    writeln!(f).unwrap();

    let half = n_ind / 2;
    for m in 0..n_markers {
        let seq: String = (0..16)
            .map(|i| ["A", "T", "C", "G"][(m * 7 + i) % 4])
            .collect();
        write!(f, "{m}\t{seq}").unwrap();
        for j in 0..n_ind {
            let d = match m {
                // All present (should give p=1)
                0..=9 => 10,
                // Male-only (j < half)
                10..=19 => {
                    if j < half {
                        15
                    } else {
                        0
                    }
                }
                // Female-only (j >= half)
                20..=29 => {
                    if j >= half {
                        20
                    } else {
                        0
                    }
                }
                // Gradient: increasing male presence
                30..=49 => {
                    if j < half && (j as u32) < (m as u32).saturating_sub(30) {
                        8
                    } else {
                        0
                    }
                }
                // Gradient: decreasing female presence
                50..=69 => {
                    if j >= half
                        && (j as u32).saturating_sub(half as u32) < (m as u32).saturating_sub(50)
                    {
                        12
                    } else {
                        0
                    }
                }
                // Mixed presence at various thresholds
                _ => {
                    if (m as u32 + j as u32).is_multiple_of(3) {
                        5
                    } else {
                        0
                    }
                }
            };
            write!(f, "\t{d}").unwrap();
        }
        writeln!(f).unwrap();
    }
    path
}

fn create_precision_popmap(dir: &std::path::Path, n_ind: u16) -> PathBuf {
    let path = dir.join("precision_popmap.tsv");
    let mut f = std::fs::File::create(&path).unwrap();
    let half = n_ind / 2;
    for i in 0..n_ind {
        let group = if i < half { "M" } else { "F" };
        writeln!(f, "ind{i}\t{group}").unwrap();
    }
    path
}

// === Chi-squared precision tests ===

#[test]
fn test_chi_squared_exact_values() {
    use rsx_core::stats;

    // Known values computed independently (Wolfram Alpha / scipy)
    // chi2 with Yates for 2x2 table: N*(|ad-bc| - N/2)^2 / (a+b)(c+d)(a+c)(b+d)

    // Case 1: 10 males present, 0 females, 10M 10F total
    let chi = stats::chi_squared_yates(10, 0, 10, 10);
    // N=20, |10*10 - 0*10| = 100, Yates = (100-10)^2 = 8100
    // chi = 20 * 8100 / (10*10*10*10) = 16.2
    assert!((chi - 16.2).abs() < 1e-10, "chi={chi}, expected 16.2");

    // Case 2: 5 males, 5 females, 10M 10F -- no association
    let chi = stats::chi_squared_yates(5, 5, 10, 10);
    // N=20, |5*10 - 5*10| = 0, Yates = max(0, 0-10) = 0
    // chi = 0
    assert!(chi == 0.0, "chi={chi}, expected 0.0");

    // Case 3: 3 males, 7 females, 10M 10F
    let chi = stats::chi_squared_yates(3, 7, 10, 10);
    // N=20, |3*10 - 7*10| = 40, Yates = (40-10)^2 = 900
    // chi = 20 * 900 / (10*10*10*10) = 1.8
    assert!((chi - 1.8).abs() < 1e-10, "chi={chi}, expected 1.8");
}

#[test]
fn test_p_value_monotonicity() {
    use rsx_core::stats;

    // P-values must decrease as the imbalance |g1 - expected| increases.
    // With total_g1=total_g2=10, the expected count under H0 is n/2.
    // As g1 increases from 5 to 10 (holding g1+g2=10 fixed), p should decrease.
    let mut prev_p = 1.0;
    for g1 in 5..=10 {
        let g2 = 10 - g1;
        let p = stats::p_association(g1, g2, 10, 10);
        assert!(
            p <= prev_p + 1e-12,
            "p={p} > prev_p={prev_p} at g1={g1}, g2={g2}"
        );
        prev_p = p;
    }
}

#[test]
fn test_p_value_floor() {
    use rsx_core::stats;

    // Extreme case: all males present, no females
    let p = stats::p_association(100, 0, 100, 100);
    assert!(p >= 1e-16, "p={p} below floor 1e-16");
    assert!(p < 0.05, "p={p} should be significant");
}

#[test]
fn test_p_value_symmetry() {
    use rsx_core::stats;

    // p(g1=10, g2=0) should equal p(g1=0, g2=10) with same totals
    let p1 = stats::p_association(10, 0, 20, 20);
    let p2 = stats::p_association(0, 10, 20, 20);
    assert!((p1 - p2).abs() < 1e-15, "asymmetry: p1={p1}, p2={p2}");
}

#[test]
fn test_bonferroni_identity() {
    use rsx_core::stats;

    // With 1 marker, corrected p = original p
    let p = 0.03;
    assert_eq!(stats::bonferroni_correct(p, 1), p);

    // With many markers, corrected p is capped at 1.0
    assert_eq!(stats::bonferroni_correct(0.5, 10), 1.0);
}

// === Bitset correctness tests ===

#[test]
fn test_bitset_group_counts_consistent() {
    use rsx_core::bitset::GroupMask;
    use rsx_core::markers_table::{MarkersTableStream, ParserConfig};
    use rsx_core::popmap::Popmap;

    let dir = test_dir().join("bitset_consistency");
    std::fs::create_dir_all(&dir).unwrap();

    for n_ind in [10u16, 20, 40, 100, 200] {
        let table = create_precision_markers(&dir, n_ind);
        let popmap_path = create_precision_popmap(&dir, n_ind);
        let popmap = Popmap::from_file(&popmap_path).unwrap();

        let config = ParserConfig {
            store_sequence: false,
            store_depths: false,
            compute_groups: true,
            min_depth: 5,
        };

        let stream = MarkersTableStream::open(&table, Some(&popmap), config).unwrap();
        let mask_m = GroupMask::from_columns(&stream.groups, "M", stream.header.n_individuals);
        let mask_f = GroupMask::from_columns(&stream.groups, "F", stream.header.n_individuals);

        let expected_m = mask_m.count();
        let expected_f = mask_f.count();
        let half = n_ind / 2;

        // Verify masks have the right number of bits
        assert_eq!(
            expected_m, half as u32,
            "n_ind={n_ind}: mask_m count {expected_m} != expected {half}"
        );
        assert_eq!(
            expected_f,
            (n_ind - half) as u32,
            "n_ind={n_ind}: mask_f count {expected_f} != expected {}",
            n_ind - half
        );

        let mut marker_idx = 0u32;
        stream
            .for_each(|marker| {
                let g1 = marker.presence.count_masked(&mask_m);
                let g2 = marker.presence.count_masked(&mask_f);
                let total = marker.presence.count_total();

                // Group counts must sum to total (no individual in both groups)
                assert_eq!(
                    g1 + g2,
                    total,
                    "n_ind={n_ind} marker={marker_idx}: g1={g1} + g2={g2} != total={total}"
                );

                // n_individuals must equal bitset total
                assert_eq!(
                    total, marker.n_individuals,
                    "n_ind={n_ind} marker={marker_idx}: bitset total={total} != n_individuals={}",
                    marker.n_individuals
                );

                // Group counts must not exceed group size
                assert!(
                    g1 <= expected_m,
                    "n_ind={n_ind} marker={marker_idx}: g1={g1} > group_size={expected_m}"
                );
                assert!(
                    g2 <= expected_f,
                    "n_ind={n_ind} marker={marker_idx}: g2={g2} > group_size={expected_f}"
                );

                marker_idx += 1;
            })
            .unwrap();

        assert!(marker_idx > 0, "no markers processed for n_ind={n_ind}");
    }
}

#[test]
fn test_markers_table_crlf_depth_fields() {
    use rsx_core::markers_table::{MarkersTableStream, ParserConfig};

    let dir = test_dir().join("markers_crlf");
    std::fs::create_dir_all(&dir).unwrap();

    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    f.write_all(
        b"#Number of markers : 2\r\nid\tsequence\tind1\tind2\r\n0\tAAAA\t1\t0\r\n1\tCCCC\t5\t0\r\n",
    )
    .unwrap();

    let fast_config = ParserConfig {
        store_sequence: false,
        store_depths: false,
        compute_groups: false,
        min_depth: 1,
    };
    let fast_stream = MarkersTableStream::open(&table, None, fast_config).unwrap();
    let fast_markers = fast_stream.collect().unwrap();
    assert_eq!(fast_markers[0].n_individuals, 1);
    assert_eq!(fast_markers[1].n_individuals, 1);

    let depth_config = ParserConfig {
        store_sequence: false,
        store_depths: true,
        compute_groups: false,
        min_depth: 5,
    };
    let depth_stream = MarkersTableStream::open(&table, None, depth_config).unwrap();
    let depth_markers = depth_stream.collect().unwrap();
    assert_eq!(depth_markers[1].individual_depths.as_slice(), &[5, 0]);
    assert_eq!(depth_markers[1].n_individuals, 1);

    let full_config = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: false,
        min_depth: 5,
    };
    let full_stream = MarkersTableStream::open(&table, None, full_config).unwrap();
    let full_markers = full_stream.collect().unwrap();
    assert_eq!(full_markers[1].id, "1");
    assert_eq!(full_markers[1].sequence, "CCCC");
    assert_eq!(full_markers[1].individual_depths.as_slice(), &[5, 0]);
    assert_eq!(full_markers[1].n_individuals, 1);
}

#[cfg(feature = "parallel")]
#[test]
fn test_marker_table_parallel_fold_matches_serial_frequency() {
    use rsx_core::markers_table::{MarkersTableStream, ParserConfig};

    let dir = test_dir().join("parallel_fold_frequency");
    std::fs::create_dir_all(&dir).unwrap();

    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    let n_markers = 180_000usize;
    writeln!(f, "#Number of markers : {n_markers}").unwrap();
    writeln!(f, "id\tsequence\tind1\tind2\tind3\tind4\tind5\tind6").unwrap();
    for marker in 0..n_markers {
        write!(f, "{marker}\tACGTACGT").unwrap();
        for ind in 0..6usize {
            let depth = if (marker + ind) % 3 == 0 { 7 } else { 0 };
            write!(f, "\t{depth}").unwrap();
        }
        writeln!(f).unwrap();
    }
    assert_parsed_in_parallel(&table);

    let serial_config = ParserConfig {
        store_sequence: false,
        store_depths: false,
        compute_groups: false,
        min_depth: 1,
    };
    let serial_stream = MarkersTableStream::open(&table, None, serial_config).unwrap();
    let mut serial = vec![0u32; 7];
    serial_stream
        .for_each(|marker| {
            serial[marker.n_individuals as usize] += 1;
        })
        .unwrap();

    let parallel_config = ParserConfig {
        store_sequence: false,
        store_depths: false,
        compute_groups: false,
        min_depth: 1,
    };
    let parallel_stream = MarkersTableStream::open(&table, None, parallel_config).unwrap();
    let parallel = parallel_stream
        .par_fold_reduce(
            vec![0u32; 7],
            |frequency, marker| {
                frequency[marker.n_individuals as usize] += 1;
            },
            |mut left, right| {
                for (dst, src) in left.iter_mut().zip(right) {
                    *dst += src;
                }
                left
            },
        )
        .unwrap();

    assert_eq!(parallel, serial);
}

#[cfg(feature = "parallel")]
#[test]
fn test_marker_table_parallel_filter_map_collect_preserves_serial_order() {
    use rsx_core::markers_table::{MarkersTableStream, ParserConfig};

    let dir = test_dir().join("parallel_filter_map_collect_order");
    std::fs::create_dir_all(&dir).unwrap();

    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    let n_markers = 180_000usize;
    writeln!(f, "#Number of markers : {n_markers}").unwrap();
    writeln!(f, "id\tsequence\tind1\tind2\tind3\tind4").unwrap();
    for marker in 0..n_markers {
        write!(f, "{marker}\tACGTACGT").unwrap();
        for ind in 0..4usize {
            let depth = if (marker + ind) % 2 == 0 { 6 } else { 0 };
            write!(f, "\t{depth}").unwrap();
        }
        writeln!(f).unwrap();
    }
    assert_parsed_in_parallel(&table);

    let serial_config = ParserConfig {
        store_sequence: true,
        store_depths: false,
        compute_groups: false,
        min_depth: 1,
    };
    let serial_stream = MarkersTableStream::open(&table, None, serial_config).unwrap();
    let serial: Vec<String> = serial_stream
        .collect()
        .unwrap()
        .into_iter()
        .filter(|marker| marker.n_individuals >= 2)
        .map(|marker| marker.id)
        .collect();

    let parallel_config = ParserConfig {
        store_sequence: true,
        store_depths: false,
        compute_groups: false,
        min_depth: 1,
    };
    let parallel_stream = MarkersTableStream::open(&table, None, parallel_config).unwrap();
    let parallel = parallel_stream
        .par_filter_map_collect(|marker| {
            if marker.n_individuals >= 2 {
                Some(marker.id.clone())
            } else {
                None
            }
        })
        .unwrap();

    assert_eq!(parallel, serial);
}

#[test]
fn test_depth_exact_and_streaming_report_mathematical_medians() {
    let dir = test_dir().join("depth_mathematical_median");
    std::fs::create_dir_all(&dir).unwrap();

    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : 4").unwrap();
    writeln!(f, "id\tsequence\tind0\tind1\tind2").unwrap();
    writeln!(f, "m0\tACGT\t1\t0\t0").unwrap();
    writeln!(f, "m1\tCGTA\t2\t0\t0").unwrap();
    writeln!(f, "m2\tGTAC\t3\t1\t0").unwrap();
    writeln!(f, "m3\tTACG\t4\t2\t1").unwrap();

    let popmap = create_precision_popmap(&dir, 3);
    let exact_output = dir.join("depth_exact.tsv");
    let streaming_output = dir.join("depth_streaming.tsv");

    for (output, streaming) in [(&exact_output, false), (&streaming_output, true)] {
        rsx_core::commands::depth::run(&rsx_core::commands::depth::DepthParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: popmap.to_str().unwrap().to_string(),
            output_file_path: output.to_str().unwrap().to_string(),
            min_frequency: 0.0,
            streaming,
        })
        .unwrap();
    }

    let expected = concat!(
        "Sample\tGroup\tReads\tMarkers\tRetained\tMin_depth\tMax_depth\tMedian_depth\tAverage_depth\n",
        "ind0\tM\t10\t4\t4\t1\t4\t2.5\t2\n",
        "ind1\tF\t3\t2\t4\t0\t2\t0.5\t0\n",
        "ind2\tF\t1\t1\t4\t0\t1\t0\t0\n",
    );
    assert_eq!(std::fs::read_to_string(&exact_output).unwrap(), expected);
    assert_eq!(
        std::fs::read_to_string(&streaming_output).unwrap(),
        expected
    );
}

#[cfg(feature = "parallel")]
#[test]
fn test_depth_exact_parallel_matches_streaming_large_table() {
    let dir = test_dir().join("depth_parallel_exact");
    std::fs::create_dir_all(&dir).unwrap();

    let n_ind = 8u16;
    let n_markers = 170_000usize;
    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : {n_markers}").unwrap();
    write!(f, "id\tsequence").unwrap();
    for ind in 0..n_ind {
        write!(f, "\tind{ind}").unwrap();
    }
    writeln!(f).unwrap();
    for marker in 0..n_markers {
        write!(f, "{marker}\tACGTACGT").unwrap();
        for ind in 0..n_ind as usize {
            let depth = ((marker + ind * 7) % 23) as u16;
            write!(f, "\t{depth}").unwrap();
        }
        writeln!(f).unwrap();
    }
    assert_parsed_in_parallel(&table);

    let popmap = create_precision_popmap(&dir, n_ind);
    let exact_output = dir.join("depth_exact.tsv");
    let streaming_output = dir.join("depth_streaming.tsv");

    rsx_core::commands::depth::run(&rsx_core::commands::depth::DepthParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: exact_output.to_str().unwrap().to_string(),
        min_frequency: 0.5,
        streaming: false,
    })
    .unwrap();

    rsx_core::commands::depth::run(&rsx_core::commands::depth::DepthParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: streaming_output.to_str().unwrap().to_string(),
        min_frequency: 0.5,
        streaming: true,
    })
    .unwrap();

    // The same numbers from the depths themselves, without the histogram and
    // without the parser. Every marker is in at least half of the individuals.
    let mut expected = String::from(
        "Sample\tGroup\tReads\tMarkers\tRetained\tMin_depth\tMax_depth\tMedian_depth\tAverage_depth\n",
    );
    let groups = std::fs::read_to_string(&popmap).unwrap();
    for (ind, line) in groups.lines().enumerate() {
        let mut depths: Vec<u16> = (0..n_markers)
            .map(|marker| ((marker + ind * 7) % 23) as u16)
            .collect();
        let reads: u64 = depths.iter().map(|&depth| u64::from(depth)).sum();
        let carried = depths.iter().filter(|&&depth| depth > 0).count();
        let median = rsx_core::stats::find_median(&mut depths);
        let average = reads / n_markers as u64;
        expected.push_str(&format!(
            "{line}\t{reads}\t{carried}\t{n_markers}\t0\t22\t{median}\t{average}\n"
        ));
    }
    assert_eq!(std::fs::read_to_string(exact_output).unwrap(), expected);
    assert_eq!(std::fs::read_to_string(streaming_output).unwrap(), expected);
}

// === End-to-end golden tests with known outputs ===

#[test]
fn test_distrib_exact_output() {
    // Known input -> known output, verified by hand calculation
    let dir = test_dir().join("distrib_exact");
    std::fs::create_dir_all(&dir).unwrap();

    // 4 individuals: 2M, 2F. 3 markers.
    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : 3").unwrap();
    writeln!(f, "id\tsequence\tind1\tind2\tind3\tind4").unwrap();
    writeln!(f, "0\tAAAA\t10\t10\t10\t10").unwrap(); // all present
    writeln!(f, "1\tBBBB\t10\t10\t0\t0").unwrap(); // M only
    writeln!(f, "2\tCCCC\t0\t0\t10\t10").unwrap(); // F only

    let popmap = dir.join("popmap.tsv");
    let mut f = std::fs::File::create(&popmap).unwrap();
    writeln!(f, "ind1\tM\nind2\tM\nind3\tF\nind4\tF").unwrap();

    let output = dir.join("distrib.tsv");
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
        group1: "M".to_string(),
        group2: "F".to_string(),
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    let lines: Vec<&str> = content.lines().collect();

    // Line for (M=2, F=2) should have 1 marker, p=1 (chi2=0)
    let line_2_2 = lines
        .iter()
        .find(|l| l.starts_with("2\t2\t"))
        .expect("missing line for M=2 F=2");
    let fields: Vec<&str> = line_2_2.split('\t').collect();
    assert_eq!(fields[2], "1", "marker count for (2,2)");
    assert_eq!(fields[3], "1", "p-value for equal distribution");

    // Line for (M=2, F=0) should have 1 marker, significant
    let line_2_0 = lines
        .iter()
        .find(|l| l.starts_with("2\t0\t"))
        .expect("missing line for M=2 F=0");
    let fields: Vec<&str> = line_2_0.split('\t').collect();
    assert_eq!(fields[2], "1", "marker count for (2,0)");

    // Line for (M=0, F=2) should have 1 marker
    let line_0_2 = lines
        .iter()
        .find(|l| l.starts_with("0\t2\t"))
        .expect("missing line for M=0 F=2");
    let fields: Vec<&str> = line_0_2.split('\t').collect();
    assert_eq!(fields[2], "1", "marker count for (0,2)");
}

#[test]
fn test_distrib_fdr_uses_marker_multiplicity() {
    let dir = test_dir().join("distrib_fdr_marker_multiplicity");
    std::fs::create_dir_all(&dir).unwrap();

    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : 9").unwrap();
    writeln!(f, "id\tsequence\tm1\tm2\tm3\tm4\tf1\tf2\tf3\tf4").unwrap();
    for marker in 0..6 {
        writeln!(f, "{marker}\tACGTACGT\t10\t10\t10\t10\t10\t10\t10\t10").unwrap();
    }
    writeln!(f, "6\tAAAACCCC\t10\t10\t10\t10\t0\t0\t0\t0").unwrap();
    writeln!(f, "7\tCCCCAAAA\t10\t10\t10\t10\t0\t0\t0\t0").unwrap();
    writeln!(f, "8\tGGGGTTTT\t10\t10\t10\t0\t0\t0\t0\t0").unwrap();

    let popmap = dir.join("popmap.tsv");
    let mut f = std::fs::File::create(&popmap).unwrap();
    for sample in ["m1", "m2", "m3", "m4"] {
        writeln!(f, "{sample}\tM").unwrap();
    }
    for sample in ["f1", "f2", "f3", "f4"] {
        writeln!(f, "{sample}\tF").unwrap();
    }

    let output = dir.join("distrib.tsv");
    rsx_core::commands::distrib::run(&rsx_core::commands::distrib::DistribParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        popmap_file_path: popmap.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
        signif_threshold: 0.05,
        correction: rsx_core::test_method::CorrectionMethod::Fdr,
        test_method: rsx_core::test_method::TestMethod::ChiSquared,
        output_bayes: false,
        bayes_model: rsx_core::stats::DirectionalModel::directional_screening_v1(),
        group1: "M".to_string(),
        group2: "F".to_string(),
    })
    .unwrap();

    let p_balanced = rsx_core::stats::p_association(4, 4, 4, 4);
    let p_male_only = rsx_core::stats::p_association(4, 0, 4, 4);
    let p_three_males = rsx_core::stats::p_association(3, 0, 4, 4);
    let mut marker_p_values = vec![p_balanced; 6];
    marker_p_values.extend([p_male_only; 2]);
    marker_p_values.push(p_three_males);
    let marker_q_values = rsx_core::stats::benjamini_hochberg(&marker_p_values);
    let expected = marker_q_values[6];

    let content = std::fs::read_to_string(output).unwrap();
    let metadata = content.lines().next().expect("missing distrib metadata");
    assert!(
        metadata.contains(";n_markers:9;n_tests:9"),
        "distrib FDR must report the nine marker-level tests: {metadata}"
    );
    let male_only = content
        .lines()
        .find(|line| line.starts_with("4\t0\t2\t"))
        .expect("missing two-marker male-only distribution cell");
    let observed = male_only
        .split('\t')
        .nth(4)
        .expect("missing corrected p-value");
    let expected = format!("{}", rsx_core::stats::Cg(expected));

    assert_eq!(
        observed, expected,
        "distrib FDR must match BH over all nine marker tests"
    );
}

#[test]
fn test_freq_exact_output() {
    let dir = test_dir().join("freq_exact");
    std::fs::create_dir_all(&dir).unwrap();

    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : 5").unwrap();
    writeln!(f, "id\tsequence\tind1\tind2\tind3\tind4").unwrap();
    writeln!(f, "0\tAAAA\t10\t10\t10\t10").unwrap(); // freq 4
    writeln!(f, "1\tBBBB\t10\t10\t0\t0").unwrap(); // freq 2
    writeln!(f, "2\tCCCC\t0\t0\t10\t10").unwrap(); // freq 2
    writeln!(f, "3\tDDDD\t10\t0\t0\t0").unwrap(); // freq 1
    writeln!(f, "4\tEEEE\t0\t0\t0\t0").unwrap(); // freq 0 (not counted)

    let output = dir.join("freq.tsv");
    rsx_core::commands::freq::run(&rsx_core::commands::freq::FreqParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        output_file_path: output.to_str().unwrap().to_string(),
        min_depth: 1,
    })
    .unwrap();

    let content = std::fs::read_to_string(&output).unwrap();
    let lines: Vec<&str> = content.lines().collect();
    // Skip comment + header
    assert_eq!(lines[2], "1\t1"); // 1 marker at freq 1
    assert_eq!(lines[3], "2\t2"); // 2 markers at freq 2
    assert_eq!(lines[4], "3\t0"); // 0 markers at freq 3
    assert_eq!(lines[5], "4\t1"); // 1 marker at freq 4
}

// === Cg float formatter precision tests ===

#[test]
fn test_cg_format_matches_cpp_g() {
    use rsx_core::stats::Cg;

    // These are exact values from the C++ radsex output
    assert_eq!(format!("{}", Cg(0.456056540250256)), "0.456057");
    assert_eq!(format!("{}", Cg(0.0000569941162332776)), "5.69941e-05");
    assert_eq!(format!("{}", Cg(1.0)), "1");
    assert_eq!(format!("{}", Cg(0.0)), "0");
    assert_eq!(format!("{}", Cg(-0.2)), "-0.2");
    assert_eq!(format!("{}", Cg(-1.0)), "-1");
    assert_eq!(format!("{}", Cg(0.0113988)), "0.0113988");
}

/// The predecessor of `erfc_panelled` was a single degree-40 fit across the
/// whole of [0, 6] in the raw variable. It was accurate as a polynomial and
/// useless as a routine: Horner intermediates reached 6^40, so it left its own
/// 8.22e-17 bound at t ~ 0.36 and returned negative values from t ~ 4. Panels
/// in a centred variable are what fixed that, and this measures the result.
#[test]
fn panelled_erfc_matches_libm_across_the_reported_range() {
    // rsx floors reported p-values here, so this is the value below which a
    // difference cannot reach a marker call.
    const FLOOR: f64 = 1e-16;

    let samples = 120_001;
    let (mut worst_rel, mut worst_at) = (0.0f64, 0.0f64);
    for i in 0..samples {
        let t = 6.0 * (i as f64) / ((samples - 1) as f64);
        let reference = libm::erfc(t);
        let panelled = rsx_core::stats::erfc_panelled(t);
        assert!(
            panelled >= 0.0,
            "erfc must not go negative: t={t}, got {panelled}"
        );
        assert!(
            panelled <= 1.0,
            "erfc must not exceed 1: t={t}, got {panelled}"
        );
        if reference >= FLOOR {
            let rel = (panelled - reference).abs() / reference;
            if rel > worst_rel {
                worst_rel = rel;
                worst_at = t;
            }
        } else {
            // Past the cut-off the table returns 0. That is only sound because
            // what it drops is smaller than the floor.
            assert!(
                (panelled - reference).abs() < FLOOR,
                "absolute error {:.3e} at t={t} exceeds the reporting floor",
                (panelled - reference).abs()
            );
        }
    }
    assert!(
        worst_rel < 5e-15,
        "worst relative error {worst_rel:.3e} at t={worst_at:.4}"
    );

    // Where a marker call is actually decided, the agreement is tighter: a
    // Bonferroni threshold on these panels sits near 1e-7, which is t ~ 3.8.
    let mut worst_decisive = 0.0f64;
    for i in 0..=47_500 {
        let t = 4.75 * (i as f64) / 47_500.0;
        let reference = libm::erfc(t);
        if reference > 0.0 {
            let rel = (rsx_core::stats::erfc_panelled(t) - reference).abs() / reference;
            worst_decisive = worst_decisive.max(rel);
        }
    }
    // fpminimax reports at most 1.1e-16 for these panels, but that bounds the
    // polynomial; evaluating a degree-14 Horner adds a few ulp on top. The
    // measured figure is 4.4e-16, and the gap between fitted and evaluated
    // error is the whole reason the single wide fit failed.
    assert!(
        worst_decisive < 1e-15,
        "worst relative error below t=4.75 was {worst_decisive:.3e}"
    );

    assert_eq!(rsx_core::stats::erfc_panelled(0.0), 1.0);
    assert_eq!(rsx_core::stats::erfc_panelled(6.0), 0.0);
    assert_eq!(rsx_core::stats::erfc_panelled(-1.0), 1.0);
    assert!(rsx_core::stats::erfc_panelled(f64::NAN).is_nan());
}

/// The path that produces every reported p-value.
#[test]
fn reported_p_values_track_erfc_and_stay_in_range() {
    let samples = 60_001;
    for i in 0..samples {
        let t = 6.0 * (i as f64) / ((samples - 1) as f64);
        let chi_squared = 2.0 * t * t;
        let reported = rsx_core::stats::chi_squared_p(chi_squared);
        assert!(
            (reported - libm::erfc(t)).abs() <= 1e-15,
            "p-value drifted from erfc at chi2={chi_squared}"
        );
        assert!(
            (0.0..=1.0).contains(&reported),
            "p-value outside [0, 1] at chi2={chi_squared}: {reported}"
        );
    }
}
