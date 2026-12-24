// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `map` command: align markers to a reference genome and compute metrics.
//!
//! Pass 1: count markers for Bonferroni (fast, no alignment). A table that
//! `signif` or `subset` wrote states how many markers were tested before.
//! Pass 2: align each candidate marker, compute stats, and write in table order.

use crate::bitset::GroupMask;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::stats;
use crate::stats::Cg;
use minimap2::Aligner;
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::Path;

/// Arguments for `map`.
pub struct MapParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the reference FASTA.
    pub genome_file_path: String,
    /// Path of the file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// Minimum mapping quality retained.
    pub min_quality: u32,
    /// Fraction of individuals that must carry a marker before it is retained.
    pub min_frequency: f32,
    /// P-value cutoff before multiple-testing correction.
    pub signif_threshold: f32,
    /// Multiple-testing correction: `bonferroni`, `fdr`, or `none`.
    pub correction: crate::test_method::CorrectionMethod,
    /// Association test: `chisq`, `fisher`, or `gtest`.
    pub test_method: crate::test_method::TestMethod,
    /// When true, append the Bayes factor and the posterior probability.
    pub output_bayes: bool,
    /// When true, append the number of differences from the reference.
    pub output_differences: bool,
    /// First group name. Empty means the caller has not chosen one yet.
    pub group1: String,
    /// Second group name. Empty means the caller has not chosen one yet.
    pub group2: String,
}

fn load_contig_lengths(genome_path: &Path) -> std::io::Result<HashMap<String, u64>> {
    let file = std::fs::File::open(genome_path)?;
    let reader = std::io::BufReader::new(file);
    let mut lengths: HashMap<String, u64> = HashMap::new();
    let mut current_contig = String::new();
    let mut current_length: u64 = 0;

    for line in reader.lines() {
        let line = line?;
        if let Some(stripped) = line.strip_prefix('>') {
            if !current_contig.is_empty() {
                lengths.insert(current_contig.clone(), current_length);
            }
            current_contig = stripped.split_whitespace().next().unwrap_or("").to_string();
            current_length = 0;
        } else {
            current_length += line.len() as u64;
        }
    }
    if !current_contig.is_empty() {
        lengths.insert(current_contig, current_length);
    }
    Ok(lengths)
}

/// Number of markers tested before `signif` or `subset` chose the rows of a table.
///
/// Both write it into the comment line of their table. The rows that are left
/// were chosen for their p-values, so a correction for their number alone would
/// be too lenient.
fn tested_before(table_path: &Path) -> std::io::Result<Option<u64>> {
    let reader = std::io::BufReader::new(std::fs::File::open(table_path)?);
    for line in reader.lines() {
        let line = line?;
        if !line.starts_with('#') {
            break;
        }
        if line.starts_with("#source:rsx-signif;") || line.starts_with("#source:rsx-subset;") {
            return Ok(line
                .split(';')
                .find_map(|field| field.strip_prefix("n_markers:"))
                .and_then(|value| value.trim().parse().ok()));
        }
    }
    Ok(None)
}

/// Why an aligned marker gets no row in the output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Unplaced {
    /// The reference holds no alignment.
    NoHit,
    /// Several alignments share the highest score.
    Tied,
    /// The mapping quality of the best alignment is below the limit.
    LowQuality,
}

/// A marker with a place on the reference.
#[derive(Debug, PartialEq, Eq)]
struct Placed {
    /// Line of the output.
    row: String,
    /// Differences from the reference at this place.
    differences: u32,
}

/// Number of differences between a marker of `length` bases and the reference:
/// substituted, inserted and deleted bases, and bases at the ends of the marker
/// that the alignment leaves out.
fn differences(mapping: &minimap2::Mapping, length: usize) -> u32 {
    let edits = match &mapping.alignment {
        Some(alignment) => alignment.nm,
        None => mapping.block_len - mapping.match_len,
    };
    let aligned = mapping.query_end - mapping.query_start;
    (edits.max(0) as u32) + (length as u32).saturating_sub(aligned.max(0) as u32)
}

/// Select the unique highest-scoring alignment meeting `min_quality`.
///
/// Uses Smith–Waterman DP `alignment_score` (populated when `.with_cigar()` is
/// enabled on the minimap2 aligner), falling back to `match_len` if an
/// alignment score is absent. Exact ties at the top score (`best_count != 1`)
/// are rejected even when `min_quality == 0`, while uniquely-mapping primary
/// hits with lower-scoring secondary alignments (e.g., paralogs or WGD
/// homeologs) are retained.
fn select_best_mapping(
    mappings: &[minimap2::Mapping],
    min_quality: u32,
) -> Result<&minimap2::Mapping, Unplaced> {
    if mappings.is_empty() {
        return Err(Unplaced::NoHit);
    }

    let mut best_idx = 0usize;
    let mut best_score = i32::MIN;
    let mut best_count = 0u32;

    for (j, mapping) in mappings.iter().enumerate() {
        let score = mapping
            .alignment
            .as_ref()
            .and_then(|a| a.alignment_score)
            .unwrap_or(mapping.match_len);
        match score.cmp(&best_score) {
            std::cmp::Ordering::Greater => {
                best_idx = j;
                best_score = score;
                best_count = 1;
            }
            std::cmp::Ordering::Equal => best_count += 1,
            std::cmp::Ordering::Less => {}
        }
    }

    let best = &mappings[best_idx];
    if best_count != 1 {
        return Err(Unplaced::Tied);
    }
    if best.mapq < min_quality {
        return Err(Unplaced::LowQuality);
    }
    Ok(best)
}

/// Run the command from the paths in `params`.
pub fn run(params: &MapParams) -> Result<(), Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;

    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;

    let total_g1 = popmap.get_count(&groups.group1);
    let total_g2 = popmap.get_count(&groups.group2);

    let min_individuals = std::cmp::max(
        1,
        (params.min_frequency * popmap.n_individuals as f32) as u32,
    );

    let contig_lengths = load_contig_lengths(Path::new(&params.genome_file_path))?;

    // Pass 1: count markers for Bonferroni (no alignment, no sequence, fast)
    log::info!("map pass 1: counting markers");
    let config1 = ParserConfig {
        store_sequence: false,
        store_depths: false,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream1 = MarkersTableStream::open(table_path, Some(&popmap), config1)?;
    let n_rows = stream1.count_markers()?;
    let n_markers = tested_before(table_path)?.map_or(n_rows, |tested| tested.max(n_rows));
    log::info!("map pass 1: {n_rows} markers in the table, {n_markers} tested");

    let effective_n_markers = if matches!(
        params.correction,
        crate::test_method::CorrectionMethod::None
    ) {
        1u64
    } else {
        n_markers
    };
    let signif_threshold = if matches!(
        params.correction,
        crate::test_method::CorrectionMethod::None
    ) {
        params.signif_threshold as f64
    } else {
        params.signif_threshold as f64 / n_markers as f64
    };

    // Build minimap2 index with base-level DP alignment (`with_cigar`) so every
    // mapping carries its Smith–Waterman `alignment_score` (and accurate short-read
    // MAPQ). Without `with_cigar()`, `mapping.alignment` is `None` for all hits,
    // collapsing every primary and secondary score to 0 and causing `best_count != 1`
    // to silently discard uniquely-mapping markers that also have a weaker paralog
    // or homeolog hit.
    log::info!("Building minimap2 index for {}", params.genome_file_path);
    let aligner = Aligner::builder()
        .sr()
        .with_cigar()
        .with_index(&params.genome_file_path, None)
        .map_err(|e| format!("Failed to build minimap2 index: {e}"))?;
    log::info!("Minimap2 index built");

    // Pass 2: align + write in table order
    log::info!("map pass 2: aligning and writing");
    let config2 = ParserConfig {
        store_sequence: true,
        store_depths: false,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream2 = MarkersTableStream::open(table_path, Some(&popmap), config2)?;

    let mask_g1 = GroupMask::from_columns(
        &stream2.groups,
        &groups.group1,
        stream2.header.n_individuals,
    );
    let mask_g2 = GroupMask::from_columns(
        &stream2.groups,
        &groups.group2,
        stream2.header.n_individuals,
    );
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );

    let bayes_model = stats::DirectionalModel::directional_screening_v1();
    let lattice =
        crate::test_method::AssociationLattice::build(params.test_method, total_g1, total_g2);

    let align_and_format = |id: &str,
                            sequence: &str,
                            g1: u32,
                            g2: u32|
     -> Result<Placed, Unplaced> {
        let mappings = aligner
            .map(sequence.as_bytes(), false, false, None, None, None)
            .unwrap_or_default();

        let best = select_best_mapping(&mappings, params.min_quality)?;

        let contig = best
            .target_name
            .as_deref()
            .map_or(String::new(), |v| v.to_string());
        let position = best.target_start;

        let bias = stats::group_bias(g1, total_g1, g2, total_g2);
        let p = lattice.p(g1, g2);
        let p_corrected = stats::bonferroni_correct(p, effective_n_markers);
        let signif = p < signif_threshold;
        let contig_len = contig_lengths.get(&contig).copied().unwrap_or(0);
        let bayes_suffix = if params.output_bayes {
            let factor = stats::bayes_factor_2x2_with_validated_model(
                g1,
                g2,
                total_g1,
                total_g2,
                &bayes_model.bayes_factor,
            );
            let posterior =
                stats::posterior_sex_linked_with_model(g1, g2, total_g1, total_g2, &bayes_model);
            format!("\t{factor:.4}\t{posterior:.4}")
        } else {
            String::new()
        };

        let differences = differences(best, sequence.len());
        let differences_suffix = if params.output_differences {
            format!("\t{differences}")
        } else {
            String::new()
        };

        let row = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{bayes_suffix}{differences_suffix}",
            contig,
            position,
            contig_len,
            id,
            Cg(bias),
            Cg(p),
            Cg(p_corrected),
            if signif { "True" } else { "False" }
        );
        Ok(Placed { row, differences })
    };

    #[cfg(feature = "parallel")]
    let rows: Vec<Result<Placed, Unplaced>> = {
        use rayon::prelude::*;
        let candidates = stream2.par_filter_map_presence(
            |presence, n_ind| {
                if n_ind >= min_individuals {
                    Some((
                        presence.count_masked(&mask_g1),
                        presence.count_masked(&mask_g2),
                    ))
                } else {
                    None
                }
            },
            |(g1, g2), marker| (marker.id.clone(), marker.sequence.clone(), g1, g2),
        )?;

        candidates
            .par_iter()
            .map(|(id, seq, g1, g2)| align_and_format(id, seq, *g1, *g2))
            .collect()
    };

    #[cfg(not(feature = "parallel"))]
    let rows: Vec<Result<Placed, Unplaced>> = {
        let mut rows = Vec::new();
        stream2.for_each(|marker| {
            if marker.n_individuals < min_individuals {
                return;
            }
            let g1 = marker.presence.count_masked(&mask_g1);
            let g2 = marker.presence.count_masked(&mask_g2);
            rows.push(align_and_format(&marker.id, &marker.sequence, g1, g2));
        })?;
        rows
    };

    let left_out = |reason: Unplaced| rows.iter().filter(|row| **row == Err(reason)).count();
    let placed = || rows.iter().flatten();
    let n_placed = placed().count();
    let n_identical = placed().filter(|marker| marker.differences == 0).count();
    writeln!(
        output,
        "#source:rsx-map;min_depth:{};min_qual:{};min_freq:{};signif_threshold:{};bonferroni:{};n_markers:{};n_placed:{};n_identical:{};n_below_min_freq:{};n_no_hit:{};n_tied:{};n_below_min_qual:{}",
        params.min_depth,
        params.min_quality,
        params.min_frequency,
        Cg(signif_threshold),
        !matches!(
            params.correction,
            crate::test_method::CorrectionMethod::None
        ),
        effective_n_markers,
        n_placed,
        n_identical,
        n_rows.saturating_sub(rows.len() as u64),
        left_out(Unplaced::NoHit),
        left_out(Unplaced::Tied),
        left_out(Unplaced::LowQuality),
    )?;
    let mut columns =
        "Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif".to_string();
    if params.output_bayes {
        columns.push_str("\tBayes_Factor\tPosterior_SexLinked");
    }
    if params.output_differences {
        columns.push_str("\tDifferences");
    }
    writeln!(output, "{columns}")?;
    for marker in placed() {
        writeln!(output, "{}", marker.row)?;
    }
    output.flush()?;
    log::info!(
        "Placed {n_placed} of {n_rows} markers on the reference genome, {n_identical} of them without a difference"
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use minimap2::{Alignment, Mapping};
    use std::sync::Arc;

    fn fake_mapping(contig: &str, mapq: u32, match_len: i32, score: Option<i32>) -> Mapping {
        Mapping {
            target_name: Some(Arc::new(contig.to_string())),
            mapq,
            match_len,
            alignment: score.map(|s| Alignment {
                nm: 0,
                cigar: None,
                cigar_str: None,
                md: None,
                cs: None,
                alignment_score: Some(s),
            }),
            ..Mapping::default()
        }
    }

    #[test]
    fn select_best_mapping_retains_primary_with_weaker_secondary() {
        let mappings = vec![
            fake_mapping("LG28", 60, 100, Some(200)),
            fake_mapping("LG09_homeolog", 0, 92, Some(136)),
        ];
        let best = select_best_mapping(&mappings, 20).expect("should retain unique best hit");
        assert_eq!(
            best.target_name.as_deref().map(String::as_str),
            Some("LG28")
        );
    }

    #[test]
    fn select_best_mapping_rejects_exact_score_ties_even_at_zero_mapq_threshold() {
        let mappings = vec![
            fake_mapping("chr1", 0, 100, Some(200)),
            fake_mapping("chr2", 0, 100, Some(200)),
        ];
        assert_eq!(
            select_best_mapping(&mappings, 0).unwrap_err(),
            Unplaced::Tied
        );
    }

    #[test]
    fn select_best_mapping_respects_min_quality_threshold() {
        let mappings = vec![fake_mapping("LG28", 15, 100, Some(180))];
        assert_eq!(
            select_best_mapping(&mappings, 20).unwrap_err(),
            Unplaced::LowQuality
        );
        assert!(select_best_mapping(&mappings, 15).is_ok());
    }

    #[test]
    fn select_best_mapping_names_a_marker_without_a_hit() {
        assert_eq!(select_best_mapping(&[], 0).unwrap_err(), Unplaced::NoHit);
    }

    #[test]
    fn tested_before_reads_the_comment_of_signif_and_subset_only() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let header = "id\tsequence\tm1\tf1\n0\tACGT\t5\t0\n";
        for (comment, expected) in [
            ("", None),
            ("#Number of markers : 7\n", None),
            ("#source:rsx-triage;min_depth:5;n_markers:7\n", None),
            (
                "#source:rsx-signif;min_depth:5;signif_threshold:0.05;correction:bonferroni;test:chisq;n_markers:421169\n",
                Some(421_169),
            ),
            (
                "#source:rsx-subset;min_depth:5;filters:M=[1,9],F=[0,4],individuals=[1,9];signif_threshold:0.05;bonferroni:true;n_markers:300\n",
                Some(300),
            ),
            ("#source:rsx-signif;min_depth:5;n_markers:none\n", None),
        ] {
            std::fs::write(&table, format!("{comment}{header}")).unwrap();
            assert_eq!(tested_before(&table).unwrap(), expected, "{comment}");
        }
    }

    #[test]
    fn map_corrects_for_the_markers_tested_before_the_table_was_filtered() {
        let sequence = "ACGTCTGAACCGTATGCGATCGTTAGGCCTAATCGATCGGCATGCTAGTCAGGCTACGTTAGCAATCGATGCGTTACGTAGCTAGCGATCGTTACGAATG";
        let flank = "CAGTACGTAGCTAGTCGTACGATCGTAGCTGACTGATCGTAGCTGACTGATCGTAGCTAGTCGTACGATC";
        let dir = tempfile::tempdir().unwrap();
        let genome = dir.path().join("genome.fa");
        let table = dir.path().join("markers.tsv");
        let popmap = dir.path().join("popmap.tsv");
        let output = dir.path().join("map.tsv");
        std::fs::write(&genome, format!(">chr_sex\n{flank}{sequence}{flank}\n")).unwrap();

        // Six males with the marker and six females without: P = 0.0039
        let names: Vec<String> = ["m", "f"]
            .iter()
            .flat_map(|sex| (1..=6).map(move |number| format!("{sex}{number}")))
            .collect();
        let groups: String = names
            .iter()
            .map(|name| format!("{name}\t{}\n", name[..1].to_uppercase()))
            .collect();
        std::fs::write(&popmap, groups).unwrap();
        let depths = [["9"; 6], ["0"; 6]].concat().join("\t");

        for (comment, tested, significant) in [
            ("#Number of markers : 1", 1, "True"),
            (
                "#source:rsx-signif;min_depth:1;signif_threshold:0.05;correction:bonferroni;test:chisq;n_markers:1000",
                1000,
                "False",
            ),
        ] {
            std::fs::write(
                &table,
                format!(
                    "{comment}\nid\tsequence\t{}\n0\t{sequence}\t{depths}\n",
                    names.join("\t")
                ),
            )
            .unwrap();
            run(&MapParams {
                markers_table_path: table.to_str().unwrap().to_string(),
                popmap_file_path: popmap.to_str().unwrap().to_string(),
                genome_file_path: genome.to_str().unwrap().to_string(),
                output_file_path: output.to_str().unwrap().to_string(),
                min_depth: 1,
                min_quality: 20,
                min_frequency: 0.1,
                signif_threshold: 0.05,
                correction: crate::test_method::CorrectionMethod::Bonferroni,
                test_method: crate::test_method::TestMethod::ChiSquared,
                output_bayes: false,
                output_differences: false,
                group1: "M".into(),
                group2: "F".into(),
            })
            .unwrap();
            let text = std::fs::read_to_string(&output).unwrap();
            assert!(
                text.contains(&format!(";n_markers:{tested};n_placed:1;n_identical:1;")),
                "{text}"
            );
            let row = text.lines().last().unwrap();
            assert!(row.starts_with("chr_sex\t"), "{text}");
            assert!(row.ends_with(significant), "{text}");
        }
    }

    #[test]
    fn map_counts_the_differences_from_the_reference() {
        let place = "ACGTCTGAACCGTATGCGATCGTTAGGCCTAATCGATCGGCATGCTAGTCAGGCTACGTTAGCAATCGATGCGTTACGTAGCTAGCGATCGTTACGAATG";
        let flank = "CAGTACGTAGCTAGTCGTACGATCGTAGCTGACTGATCGTAGCTGACTGATCGTAGCTAGTCGTACGATC";
        let changed = |at: usize, base: &str| [&place[..at], base, &place[at + 1..]].concat();
        let markers = [
            ("identical", place.to_string(), "0"),
            ("substitution", changed(50, "T"), "1"),
            // The alignment ends before the changed bases at the start.
            ("start", ["TT", &place[2..]].concat(), "2"),
            ("deletion", [&place[..40], &place[43..]].concat(), "3"),
        ];
        let dir = tempfile::tempdir().unwrap();
        let file = |name: &str, text: String| {
            let path = dir.path().join(name);
            std::fs::write(&path, text).unwrap();
            path.to_str().unwrap().to_string()
        };
        let rows = markers
            .iter()
            .map(|(name, sequence, _)| format!("{name}\t{sequence}\t9\t0\n"));
        let mut params = MapParams {
            markers_table_path: file(
                "markers.tsv",
                format!("id\tsequence\tm1\tf1\n{}", rows.collect::<String>()),
            ),
            popmap_file_path: file("popmap.tsv", "m1\tM\nf1\tF\n".to_string()),
            genome_file_path: file("genome.fa", format!(">chr\n{flank}{place}{flank}\n")),
            output_file_path: file("map.tsv", String::new()),
            min_depth: 1,
            min_quality: 0,
            min_frequency: 0.1,
            signif_threshold: 0.05,
            correction: crate::test_method::CorrectionMethod::Bonferroni,
            test_method: crate::test_method::TestMethod::ChiSquared,
            output_bayes: true,
            output_differences: true,
            group1: "M".into(),
            group2: "F".into(),
        };
        let run_and_read = |params: &MapParams| {
            run(params).unwrap();
            std::fs::read_to_string(&params.output_file_path).unwrap()
        };
        let text = run_and_read(&params);
        assert!(text.contains(";n_placed:4;n_identical:1;"), "{text}");
        assert!(
            text.contains("\tPosterior_SexLinked\tDifferences\n"),
            "{text}"
        );
        for (name, _, expected) in &markers {
            let row = text
                .lines()
                .find(|row| row.contains(&format!("\t{name}\t")));
            assert_eq!(
                row.unwrap().rsplit('\t').next(),
                Some(*expected),
                "{name}: {text}"
            );
        }

        params.output_differences = false;
        let text = run_and_read(&params);
        assert!(text.contains(";n_placed:4;n_identical:1;"), "{text}");
        assert!(text.contains("\tPosterior_SexLinked\n"), "{text}");
    }

    #[test]
    fn select_best_mapping_falls_back_to_match_len_when_alignment_absent() {
        let mappings = vec![
            fake_mapping("LG28", 60, 100, None),
            fake_mapping("LG09", 0, 82, None),
        ];
        let best = select_best_mapping(&mappings, 20).expect("match_len breaks tie");
        assert_eq!(
            best.target_name.as_deref().map(String::as_str),
            Some("LG28")
        );
    }

    #[test]
    fn map_retains_unique_primary_hit_with_diverged_homeolog_and_drops_exact_repeat() {
        // High-complexity 100 bp marker sequences (distinct 21-mers, no homopolymers).
        let unique_seq = "ACGTCTGAACCGTATGCGATCGTTAGGCCTAATCGATCGGCATGCTAGTCAGGCTACGTTAGCAATCGATGCGTTACGTAGCTAGCGATCGTTACGAATG";
        let homeolog_primary = "GCTAGTCATGCAATCGGTAGCCTAGTCAGTCGAATCGTAGCGATCGTACGTTAGCGATCGATGCGTTACGCTAGTCAGTCAATCGTAGCGATCGTTAGCA";
        // Diverged paralog/homeolog copy: 6 substitutions placed away from the
        // middle 21-mer seed block so minimap2 emits BOTH primary and secondary hits.
        let mut paralog_bytes = homeolog_primary.as_bytes().to_vec();
        for &pos in &[4usize, 12, 18, 82, 89, 95] {
            paralog_bytes[pos] = match paralog_bytes[pos] {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                _ => b'C',
            };
        }
        let homeolog_secondary = String::from_utf8(paralog_bytes).unwrap();
        let exact_repeat = "TGCATGCGTACGTTAGCGATCGAATCGGCTAGTCAGTCAATCGTAGCGATCGTACGTTAGCGAATCGTACGCTAGTCAGTCAGTCGAATCGTAGCGATCG";

        // Padding flanks so markers sit well inside contigs.
        let flank_a = "CAGTACGTAGCTAGTCGTACGATCGTAGCTGACTGATCGTAGCTGACTGATCGTAGCTAGTCGTACGATC";
        let flank_b = "TGACTGATCGTAGCTGATCGTAGCTAGTCGTACGATCGTAGCTGACTGATCGTAGCTGACTGATCGTAGC";

        let dir = tempfile::tempdir().unwrap();
        let genome = dir.path().join("genome.fa");
        let table = dir.path().join("markers.tsv");
        let popmap = dir.path().join("popmap.tsv");
        let output = dir.path().join("map.tsv");

        std::fs::write(
            &genome,
            format!(
                ">chr_sex\n{flank_a}{unique_seq}{flank_b}{homeolog_primary}{flank_a}\n\
                 >chr_homeolog\n{flank_b}{homeolog_secondary}{flank_a}\n\
                 >chr_rep1\n{flank_a}{exact_repeat}{flank_b}\n\
                 >chr_rep2\n{flank_b}{exact_repeat}{flank_a}\n"
            ),
        )
        .unwrap();

        // Confirm directly that minimap2 with `.sr().with_cigar()` produces >=2 hits
        // with distinct DP alignment scores for `homeolog_primary` (exercising the exact
        // bug path where missing `.with_cigar()` collapsed all scores to 0).
        let probe_aligner = Aligner::builder()
            .sr()
            .with_cigar()
            .with_index(&genome, None)
            .unwrap();
        let probe_hits = probe_aligner
            .map(homeolog_primary.as_bytes(), false, false, None, None, None)
            .unwrap();
        assert!(
            probe_hits.len() >= 2,
            "expected primary + secondary paralog hits, got {}",
            probe_hits.len()
        );
        let probe_scores: Vec<i32> = probe_hits
            .iter()
            .map(|m| {
                m.alignment
                    .as_ref()
                    .and_then(|a| a.alignment_score)
                    .expect("with_cigar must populate alignment_score")
            })
            .collect();
        assert!(
            probe_scores[0] > probe_scores[1],
            "expected strictly higher primary alignment_score, got {probe_scores:?}"
        );

        std::fs::write(
            &table,
            format!(
                "#Number of markers : 3\n\
                 id\tsequence\tm1\tm2\tf1\tf2\n\
                 0\t{unique_seq}\t10\t10\t0\t0\n\
                 1\t{homeolog_primary}\t10\t10\t0\t0\n\
                 2\t{exact_repeat}\t10\t10\t0\t0\n"
            ),
        )
        .unwrap();
        std::fs::write(&popmap, "m1\tM\nm2\tM\nf1\tF\nf2\tF\n").unwrap();

        run(&MapParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: popmap.to_str().unwrap().to_string(),
            genome_file_path: genome.to_str().unwrap().to_string(),
            output_file_path: output.to_str().unwrap().to_string(),
            min_depth: 1,
            min_quality: 20,
            min_frequency: 0.1,
            signif_threshold: 0.05,
            correction: crate::test_method::CorrectionMethod::Bonferroni,
            test_method: crate::test_method::TestMethod::ChiSquared,
            output_bayes: false,
            output_differences: false,
            group1: "M".into(),
            group2: "F".into(),
        })
        .unwrap();

        let text = std::fs::read_to_string(&output).unwrap();
        let comment = text.lines().next().unwrap();
        assert!(
            comment.ends_with(
                ";n_markers:3;n_placed:2;n_identical:2;n_below_min_freq:0;n_no_hit:0;n_tied:1;n_below_min_qual:0"
            ),
            "{comment}"
        );
        let data_rows: Vec<&str> = text
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("Contig\t"))
            .collect();
        assert_eq!(
            data_rows.len(),
            2,
            "expected unique + primary-with-homeolog to map and exact repeat to be dropped:\n{text}"
        );
        assert!(
            data_rows
                .iter()
                .any(|r| r.starts_with("chr_sex\t") && r.contains("\t0\t")),
            "marker 0 (unique) missing:\n{text}"
        );
        assert!(
            data_rows
                .iter()
                .any(|r| r.starts_with("chr_sex\t") && r.contains("\t1\t")),
            "marker 1 (primary + weaker homeolog) was wrongly dropped:\n{text}"
        );
        assert!(
            !data_rows.iter().any(|r| r.contains("\t2\t")),
            "marker 2 (exact repeat) should be rejected:\n{text}"
        );
    }
}
