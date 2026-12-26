// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `subset` command: extract a filtered subset of markers.
//!
//! Two-pass filtering with table-order output. The comment line states how many markers were
//! tested before the rows were chosen, with and without a correction.

use crate::bitset::GroupMask;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::stats;
use crate::test_method::AssociationLattice;
use std::io::Write;
use std::path::Path;

/// Arguments for `subset`.
pub struct SubsetParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// P-value cutoff before multiple-testing correction.
    pub signif_threshold: f32,
    /// Multiple-testing correction: `bonferroni`, `fdr`, or `none`.
    pub correction: crate::test_method::CorrectionMethod,
    /// Association test: `chisq`, `fisher`, or `gtest`.
    pub test_method: crate::test_method::TestMethod,
    /// When true, append the Bayes factor and the posterior probability.
    pub output_bayes: bool,
    /// When true, write FASTA instead of a table.
    pub output_fasta: bool,
    /// First group name. Empty means the caller has not chosen one yet.
    pub group1: String,
    /// Second group name. Empty means the caller has not chosen one yet.
    pub group2: String,
    /// Minimum number of group1 individuals that must carry the marker.
    pub min_group1: u32,
    /// Minimum number of group2 individuals that must carry the marker.
    pub min_group2: u32,
    /// Maximum number of group1 individuals that may carry the marker.
    pub max_group1: u32,
    /// Maximum number of group2 individuals that may carry the marker.
    pub max_group2: u32,
    /// Minimum number of individuals, from either group, that must carry the marker.
    pub min_individuals: u32,
    /// Maximum number of individuals, from either group, that may carry the marker.
    pub max_individuals: u32,
}

/// Run the command from the paths in `params`.
pub fn run(params: &SubsetParams) -> Result<(), Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;

    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;

    let total_g1 = popmap.get_count(&groups.group1);
    let total_g2 = popmap.get_count(&groups.group2);

    // Pass 1: count markers for Bonferroni
    log::info!("subset pass 1: counting markers");
    let config1 = ParserConfig {
        store_sequence: false,
        store_depths: false,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream1 = MarkersTableStream::open(table_path, Some(&popmap), config1)?;
    popmap.check_compared_samples(&groups, &stream1.header.columns[2..])?;
    let n_tests = stream1.n_tests(stream1.count_markers()?);

    let correct_for = if matches!(
        params.correction,
        crate::test_method::CorrectionMethod::None
    ) {
        1u64
    } else {
        n_tests
    };

    // Pass 2: filter and write in table order
    log::info!("subset pass 2: filtering and writing");
    let config2 = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream2 = MarkersTableStream::open(table_path, Some(&popmap), config2)?;
    let header_columns = stream2.header.columns.clone();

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

    if !params.output_fasta {
        writeln!(
            output,
            "#source:rsx-subset;min_depth:{};filters:{}=[{},{}],{}=[{},{}],individuals=[{},{}];signif_threshold:{};bonferroni:{};n_markers:{}",
            params.min_depth,
            groups.group1,
            params.min_group1,
            params.max_group1,
            groups.group2,
            params.min_group2,
            params.max_group2,
            params.min_individuals,
            params.max_individuals,
            params.signif_threshold,
            !matches!(
                params.correction,
                crate::test_method::CorrectionMethod::None
            ),
            n_tests
        )?;
        if params.output_bayes {
            writeln!(
                output,
                "{}\tBayes_Factor\tPosterior_SexLinked",
                header_columns.join("\t")
            )?;
        } else {
            writeln!(output, "{}", header_columns.join("\t"))?;
        }
    }

    // Table-only columns. FASTA keeps the sequence header and does not grow a
    // Bayes field the writer cannot place.
    let bayes_model = stats::DirectionalModel::directional_screening_v1();

    let fasta_groups = vec![
        (groups.group1.clone(), &mask_g1),
        (groups.group2.clone(), &mask_g2),
    ];
    let lattice = AssociationLattice::build(params.test_method, total_g1, total_g2);

    #[cfg(not(feature = "parallel"))]
    let filter_marker = |marker: &crate::marker::Marker| {
        if marker.n_individuals > 0 {
            let g1 = marker.presence.count_masked(&mask_g1);
            let g2 = marker.presence.count_masked(&mask_g2);

            if g1 >= params.min_group1
                && g1 <= params.max_group1
                && g2 >= params.min_group2
                && g2 <= params.max_group2
                && marker.n_individuals >= params.min_individuals
                && marker.n_individuals <= params.max_individuals
            {
                let p = lattice.p(g1, g2);
                let p_corr = stats::bonferroni_correct(p, correct_for);

                let mut m = marker.clone();
                m.p = p;
                m.p_corrected = p_corr;
                return Some(m);
            }
        }
        None
    };

    let mut write_marker = |marker: &crate::marker::Marker| -> std::io::Result<()> {
        if params.output_fasta {
            marker.write_as_fasta_bitset(&mut output, params.min_depth as u32, &fasta_groups)
        } else if params.output_bayes {
            let g1 = marker.presence.count_masked(&mask_g1);
            let g2 = marker.presence.count_masked(&mask_g2);
            write_subset_bayes_row(
                &mut output,
                marker,
                stats::bayes_factor_2x2_with_validated_model(
                    g1,
                    g2,
                    total_g1,
                    total_g2,
                    &bayes_model.bayes_factor,
                ),
                stats::posterior_sex_linked_with_model(g1, g2, total_g1, total_g2, &bayes_model),
            )
        } else {
            marker.write_as_table(&mut output)
        }
    };

    #[cfg(feature = "parallel")]
    {
        let markers = stream2.par_filter_map_presence(
            |presence, n_ind| {
                if n_ind == 0 {
                    return None;
                }
                let g1 = presence.count_masked(&mask_g1);
                let g2 = presence.count_masked(&mask_g2);
                if g1 >= params.min_group1
                    && g1 <= params.max_group1
                    && g2 >= params.min_group2
                    && g2 <= params.max_group2
                    && n_ind >= params.min_individuals
                    && n_ind <= params.max_individuals
                {
                    let p = lattice.p(g1, g2);
                    let p_corr = stats::bonferroni_correct(p, correct_for);
                    Some((p, p_corr))
                } else {
                    None
                }
            },
            |(p, p_corr), marker| {
                let mut m = marker.clone();
                m.p = p;
                m.p_corrected = p_corr;
                m
            },
        )?;
        for marker in markers {
            write_marker(&marker)?;
        }
    }

    #[cfg(not(feature = "parallel"))]
    {
        let mut write_err: Option<std::io::Error> = None;
        stream2.for_each(|marker| {
            if write_err.is_some() {
                return;
            }
            if let Some(marker) = filter_marker(marker)
                && let Err(e) = write_marker(&marker)
            {
                write_err = Some(e);
            }
        })?;
        if let Some(e) = write_err {
            return Err(e.into());
        }
    }

    Ok(())
}

fn write_subset_bayes_row<W: Write>(
    output: &mut W,
    marker: &crate::marker::Marker,
    bayes_factor: f64,
    posterior: f64,
) -> std::io::Result<()> {
    write!(output, "{}\t{}", marker.id, marker.sequence)?;
    for &depth in &marker.individual_depths {
        write!(output, "\t{depth}")?;
    }
    writeln!(output, "\t{bayes_factor:.4}\t{posterior:.4}")
}
