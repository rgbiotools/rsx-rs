// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `map` command: align markers to a reference genome and compute metrics.
//!
//! Pass 1: count markers for Bonferroni (fast, no alignment).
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
    let n_markers = stream1.count_markers()?;
    log::info!("map pass 1: {} markers", n_markers);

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

    // Build minimap2 index
    log::info!("Building minimap2 index for {}", params.genome_file_path);
    let aligner = Aligner::builder()
        .sr()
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
    writeln!(
        output,
        "#source:rsx-map;min_depth:{};min_qual:{};min_freq:{};signif_threshold:{};bonferroni:{};n_markers:{}",
        params.min_depth,
        params.min_quality,
        params.min_frequency,
        Cg(signif_threshold),
        !matches!(
            params.correction,
            crate::test_method::CorrectionMethod::None
        ),
        effective_n_markers
    )?;
    if params.output_bayes {
        writeln!(
            output,
            "Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif\tBayes_Factor\tPosterior_SexLinked"
        )?;
    } else {
        writeln!(
            output,
            "Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif"
        )?;
    }

    let bayes_model = stats::DirectionalModel::directional_screening_v1();
    let lattice =
        crate::test_method::AssociationLattice::build(params.test_method, total_g1, total_g2);

    let align_and_format = |id: &str, sequence: &str, g1: u32, g2: u32| -> Option<String> {
        let mappings = aligner
            .map(sequence.as_bytes(), false, false, None, None, None)
            .unwrap_or_default();

        if mappings.is_empty() {
            return None;
        }

        let mut best_idx = 0usize;
        let mut best_score = 0i32;
        let mut best_count = 0u32;

        for (j, mapping) in mappings.iter().enumerate() {
            let score = mapping
                .alignment
                .as_ref()
                .map_or(0, |a| a.alignment_score.unwrap_or(0));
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
        if best_count != 1 || best.mapq < params.min_quality {
            return None;
        }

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

        Some(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{bayes_suffix}",
            contig,
            position,
            contig_len,
            id,
            Cg(bias),
            Cg(p),
            Cg(p_corrected),
            if signif { "True" } else { "False" }
        ))
    };

    let mut n_aligned = 0u64;

    #[cfg(feature = "parallel")]
    {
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

        let aligned_rows: Vec<Option<String>> = candidates
            .par_iter()
            .map(|(id, seq, g1, g2)| align_and_format(id, seq, *g1, *g2))
            .collect();

        for row in aligned_rows.into_iter().flatten() {
            writeln!(output, "{row}")?;
            n_aligned += 1;
        }
    }

    #[cfg(not(feature = "parallel"))]
    {
        let mut write_err: Option<std::io::Error> = None;
        stream2.for_each(|marker| {
            if write_err.is_some() || marker.n_individuals < min_individuals {
                return;
            }
            let g1 = marker.presence.count_masked(&mask_g1);
            let g2 = marker.presence.count_masked(&mask_g2);
            if let Some(row) = align_and_format(&marker.id, &marker.sequence, g1, g2) {
                if let Err(e) = writeln!(output, "{row}") {
                    write_err = Some(e);
                } else {
                    n_aligned += 1;
                }
            }
        })?;
        if let Some(e) = write_err {
            return Err(e.into());
        }
    }
    log::info!("Aligned {} markers to the reference genome", n_aligned);
    Ok(())
}
