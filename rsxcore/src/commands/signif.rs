// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `signif` command: extract markers significantly associated with a group.
//!
//! The comment line states how many markers were tested. A table that `signif` or `subset` wrote
//! states how many were tested before, and the correction and the comment line keep that number.

use crate::bitset::GroupMask;
use crate::compute_backend::{AssociationCounts, PValueBackend};
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::smallest_p::Comparison;
use crate::source::MarkerStream;
use crate::stats;
use crate::test_method::{CorrectionMethod, TestMethod};
use std::io::Write;
use std::path::Path;

/// Arguments for `signif`.
pub struct SignifParams {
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
    pub correction: CorrectionMethod,
    /// Association test: `chisq`, `fisher`, or `gtest`.
    pub test_method: TestMethod,
    /// When true, write FASTA instead of a table.
    pub output_fasta: bool,
    /// When true, append the Bayes factor and the posterior probability.
    pub output_bayes: bool,
    /// Priors used for the Bayes factor and the posterior.
    pub bayes_model: stats::DirectionalModel,
    /// First group name. Empty means the caller has not chosen one yet.
    pub group1: String,
    /// Second group name. Empty means the caller has not chosen one yet.
    pub group2: String,
}

/// Run the command from the paths in `params`.
pub fn run(params: &SignifParams) -> Result<(), Box<dyn std::error::Error>> {
    run_with_backend(params, PValueBackend::Cpu)
}

/// Run the command on `backend`.
pub fn run_with_backend(
    params: &SignifParams,
    backend: PValueBackend,
) -> Result<(), Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;

    // Fast path for CPU FDR on disk tables: Pass 1 only needs presence counts
    // to build the O(n_ind^2) contingency histogram, skipping all id/sequence/
    // depth parsing before Pass 2 writes only surviving rows.
    if matches!(params.correction, CorrectionMethod::Fdr) && matches!(backend, PValueBackend::Cpu) {
        let pass1_config = ParserConfig {
            store_sequence: false,
            store_depths: false,
            compute_groups: true,
            min_depth: params.min_depth,
        };
        let pass2_config = ParserConfig {
            store_sequence: true,
            store_depths: true,
            compute_groups: true,
            min_depth: params.min_depth,
        };
        let pass1 = MarkersTableStream::open(table_path, Some(&popmap), pass1_config)?;
        let pass2 = MarkersTableStream::open(table_path, Some(&popmap), pass2_config)?;
        return run_fdr_cpu_with_streams(&pass1, &pass2, &popmap, params);
    }

    let config = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream = MarkersTableStream::open(table_path, Some(&popmap), config)?;
    run_with_source_and_backend(&stream, &popmap, params, backend)
}

/// Run the command against an open marker stream.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    params: &SignifParams,
) -> Result<(), Box<dyn std::error::Error>> {
    run_with_source_and_backend(source, popmap, params, PValueBackend::Cpu)
}

/// Run the command against an open marker stream on `backend`.
pub fn run_with_source_and_backend<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    params: &SignifParams,
    backend: PValueBackend,
) -> Result<(), Box<dyn std::error::Error>> {
    params.bayes_model.validate()?;
    // Reject invalid flag combinations *before* creating/truncating the output file.
    if matches!(params.correction, CorrectionMethod::Fdr) && params.output_fasta {
        return Err(
            "signif: --output-fasta is not supported with --correction fdr \
             (FDR needs a full p-value pass then a re-stream table write; \
             use table output or correction=bonferroni/none for FASTA)"
                .into(),
        );
    }

    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &source.header().columns[2..])?;

    let total_g1 = popmap.get_count(&groups.group1);
    let total_g2 = popmap.get_count(&groups.group2);

    let header_columns = source.header().columns.clone();
    let n_individuals = source.header().n_individuals;
    let mask_g1 = GroupMask::from_columns(source.groups(), &groups.group1, n_individuals);
    let mask_g2 = GroupMask::from_columns(source.groups(), &groups.group2, n_individuals);
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    let threshold = params.signif_threshold as f64;

    let fasta_groups = vec![
        (groups.group1.clone(), &mask_g1),
        (groups.group2.clone(), &mask_g2),
    ];

    if matches!(backend, PValueBackend::Cuda) {
        return run_cuda(
            source,
            params,
            &header_columns,
            &mask_g1,
            &mask_g2,
            total_g1,
            total_g2,
            threshold,
            &fasta_groups,
        );
    }

    let lattice = crate::test_method::AssociationLattice::for_correction(
        params.test_method,
        total_g1,
        total_g2,
        params.correction,
    );

    // FDR: when the contingency lattice fits in memory ((total_g1+1)*(total_g2+1) <= 250k),
    // Pass 1 accumulates a 2D (g1, g2) count histogram in O(n_ind^2) RAM and computes exact
    // Benjamini-Hochberg q-values via weighted BH (zero O(n_markers) allocation or sort).
    // Larger cohorts fall back cleanly to the O(n_markers) p-value vector path.
    if matches!(params.correction, CorrectionMethod::Fdr) {
        return run_fdr_cpu_with_streams(source, source, popmap, params);
    }

    // Bonferroni / none: count then single filter/write pass.
    log::info!("signif pass 1: counting markers");
    let n_rows = source.count_markers()?;
    let n_markers = source.n_tests(n_rows);
    log::info!("signif pass 1: {n_rows} markers in the table, {n_markers} tested");
    let names = [groups.group1.as_str(), groups.group2.as_str()];
    let comparison = compare(params, names, [total_g1, total_g2], n_markers);

    let corrected_threshold = match params.correction {
        CorrectionMethod::Bonferroni => {
            if n_markers == 0 {
                threshold
            } else {
                threshold / n_markers as f64
            }
        }
        CorrectionMethod::None => threshold,
        CorrectionMethod::Fdr => unreachable!("FDR handled above"),
    };
    let effective_n_markers = match params.correction {
        CorrectionMethod::Bonferroni => n_markers.max(1),
        CorrectionMethod::None => 1,
        CorrectionMethod::Fdr => unreachable!("FDR handled above"),
    };

    log::info!("signif pass 2: filtering and writing");
    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );

    if !params.output_fasta {
        write_header(&mut output, params, &header_columns, &comparison)?;
    }

    #[cfg(feature = "parallel")]
    let hits = source.par_filter_map_presence(
        |presence, n_ind| {
            if n_ind == 0 {
                return None;
            }
            let g1 = presence.count_masked(&mask_g1);
            let g2 = presence.count_masked(&mask_g2);
            let p = lattice.p(g1, g2);
            // Full f64 compare (do not cast to f32 — lossy near thresholds).
            if p >= corrected_threshold {
                return None;
            }
            Some((g1, g2, p))
        },
        |(g1, g2, p), marker| {
            let mut kept = marker.clone();
            kept.p = p;
            kept.p_corrected = stats::bonferroni_correct(p, effective_n_markers);
            (kept, g1, g2)
        },
    )?;
    #[cfg(feature = "parallel")]
    {
        for (marker, g1, g2) in &hits {
            let result = if params.output_fasta {
                marker.write_as_fasta_bitset(&mut output, params.min_depth as u32, &fasta_groups)
            } else if params.output_bayes {
                write_marker_bayes_row(
                    &mut output,
                    marker,
                    stats::bayes_factor_2x2_with_validated_model(
                        *g1,
                        *g2,
                        total_g1,
                        total_g2,
                        &params.bayes_model.bayes_factor,
                    ),
                    stats::posterior_sex_linked_with_model(
                        *g1,
                        *g2,
                        total_g1,
                        total_g2,
                        &params.bayes_model,
                    ),
                )
            } else {
                marker.write_as_table(&mut output)
            };
            result?;
        }
    }

    #[cfg(not(feature = "parallel"))]
    {
        let mut write_err: Option<std::io::Error> = None;
        source.for_each(|marker| {
            if write_err.is_some() || marker.n_individuals == 0 {
                return;
            }
            let g1 = marker.presence.count_masked(&mask_g1);
            let g2 = marker.presence.count_masked(&mask_g2);
            let p = lattice.p(g1, g2);
            if p >= corrected_threshold {
                return;
            }
            let p_corr = stats::bonferroni_correct(p, effective_n_markers);
            let result = if params.output_fasta {
                let mut m = marker.clone();
                m.p = p;
                m.p_corrected = p_corr;
                m.write_as_fasta_bitset(&mut output, params.min_depth as u32, &fasta_groups)
            } else if params.output_bayes {
                write_marker_bayes_row(
                    &mut output,
                    marker,
                    stats::bayes_factor_2x2_with_validated_model(
                        g1,
                        g2,
                        total_g1,
                        total_g2,
                        &params.bayes_model.bayes_factor,
                    ),
                    stats::posterior_sex_linked_with_model(
                        g1,
                        g2,
                        total_g1,
                        total_g2,
                        &params.bayes_model,
                    ),
                )
            } else {
                marker.write_as_table(&mut output)
            };
            if let Err(e) = result {
                write_err = Some(e);
            }
        })?;
        if let Some(e) = write_err {
            return Err(e.into());
        }
    }

    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn run_cuda<S: MarkerStream>(
    source: &S,
    params: &SignifParams,
    header_columns: &[String],
    mask_g1: &GroupMask,
    mask_g2: &GroupMask,
    total_g1: u32,
    total_g2: u32,
    threshold: f64,
    fasta_groups: &[(String, &GroupMask)],
) -> Result<(), Box<dyn std::error::Error>> {
    log::info!("signif CUDA pass 1: collecting marker counts");
    let mut counts = Vec::new();
    source.for_each(|marker| {
        if marker.n_individuals > 0 {
            counts.push(AssociationCounts {
                group1: marker.presence.count_masked(mask_g1),
                group2: marker.presence.count_masked(mask_g2),
            });
        }
    })?;
    let n_markers = source.n_tests(counts.len() as u64);
    let names = [fasta_groups[0].0.as_str(), fasta_groups[1].0.as_str()];
    let comparison = compare(params, names, [total_g1, total_g2], n_markers);
    let cuda_result = crate::compute_backend::compute_p_batch_with_metrics(
        PValueBackend::Cuda,
        params.test_method,
        &counts,
        total_g1,
        total_g2,
    )?;
    let p_values = cuda_result.p_values.try_as_slice()?;

    // The Bayesian columns are functions of the same counts, so the device
    // evaluates them in the same pass rather than falling back per surviving row.
    let bayes_evidence = if params.output_bayes {
        Some(crate::compute_backend::compute_bayes_evidence_batch(
            PValueBackend::Cuda,
            &counts,
            total_g1,
            total_g2,
            &params.bayes_model,
        )?)
    } else {
        None
    };

    let corrected: Option<Vec<f64>> = match params.correction {
        CorrectionMethod::Fdr => Some(stats::benjamini_hochberg_among(p_values, n_markers)),
        CorrectionMethod::Bonferroni | CorrectionMethod::None => None,
    };
    let corrected_threshold = match params.correction {
        CorrectionMethod::Bonferroni if n_markers > 0 => threshold / n_markers as f64,
        CorrectionMethod::Bonferroni | CorrectionMethod::None | CorrectionMethod::Fdr => threshold,
    };
    let effective_n_markers = if matches!(params.correction, CorrectionMethod::Bonferroni) {
        n_markers.max(1)
    } else {
        1
    };

    log::info!("signif CUDA pass 2: filtering and writing");
    let mut output = std::io::BufWriter::new(std::fs::File::create(&params.output_file_path)?);
    if !params.output_fasta {
        write_header(&mut output, params, header_columns, &comparison)?;
    }

    let mut index = 0usize;
    let mut write_err: Option<std::io::Error> = None;
    source.for_each(|marker| {
        if write_err.is_some() || marker.n_individuals == 0 {
            return;
        }
        let mut p = p_values[index];
        // The device supplies probabilities with the multiple-test floor.
        // Only a clipped, uncorrected value needs an extended tail.
        if matches!(params.correction, CorrectionMethod::None) && p <= 1e-16 {
            p = params.correction.probability(
                params.test_method,
                counts[index].group1,
                counts[index].group2,
                total_g1,
                total_g2,
            );
        }
        let passes = match &corrected {
            Some(q_values) => q_values[index] < threshold,
            None => p < corrected_threshold,
        };
        index += 1;
        if !passes {
            return;
        }

        let p_corrected = match &corrected {
            Some(q_values) => q_values[index - 1],
            None => stats::bonferroni_correct(p, effective_n_markers),
        };
        let result = if params.output_fasta {
            let mut marker = marker.clone();
            marker.p = p;
            marker.p_corrected = p_corrected;
            marker.write_as_fasta_bitset(&mut output, params.min_depth as u32, fasta_groups)
        } else if let Some((factors, posteriors)) = &bayes_evidence {
            write_marker_bayes_row(
                &mut output,
                marker,
                factors[index - 1],
                posteriors[index - 1],
            )
        } else {
            marker.write_as_table(&mut output)
        };
        if let Err(error) = result {
            write_err = Some(error);
        }
    })?;
    if let Some(error) = write_err {
        return Err(error.into());
    }
    Ok(())
}

/// Collect what the first line of the result tells, and warn when no marker can pass.
fn compare<'a>(
    params: &SignifParams,
    groups: [&'a str; 2],
    totals: [u32; 2],
    n_markers: u64,
) -> Comparison<'a> {
    let comparison = Comparison {
        groups,
        totals,
        method: params.test_method,
        correction: params.correction,
        level: f64::from(params.signif_threshold),
        n_markers,
    };
    comparison.warn("signif");
    comparison
}

/// Write the line with the settings and the line with the column names.
fn write_header<W: Write>(
    output: &mut W,
    params: &SignifParams,
    columns: &[String],
    comparison: &Comparison,
) -> std::io::Result<()> {
    let correction = match params.correction {
        CorrectionMethod::Bonferroni => "bonferroni",
        CorrectionMethod::Fdr => "fdr",
        CorrectionMethod::None => "none",
    };
    let test = match params.test_method {
        TestMethod::ChiSquared => "chisq",
        TestMethod::Fisher => "fisher",
        TestMethod::GTest => "gtest",
    };
    writeln!(
        output,
        "#source:rsx-signif;min_depth:{};signif_threshold:{};correction:{correction};test:{test};n_markers:{};smallest_p:{}",
        params.min_depth,
        params.signif_threshold,
        comparison.n_markers,
        comparison.smallest_p()
    )?;
    let bayes = if params.output_bayes {
        "\tBayes_Factor\tPosterior_SexLinked"
    } else {
        ""
    };
    writeln!(output, "{}{bayes}", columns.join("\t"))
}

/// Write one row with evidence the caller already evaluated.
///
/// Taking the values keeps the device batch and the scalar path on the same
/// writer instead of duplicating the model arithmetic per backend.
fn write_marker_bayes_row<W: Write>(
    output: &mut W,
    marker: &crate::marker::Marker,
    bayes_factor: f64,
    posterior: f64,
) -> std::io::Result<()> {
    let (bf, post) = (bayes_factor, posterior);
    write!(output, "{}\t{}", marker.id, marker.sequence)?;
    for &d in &marker.individual_depths {
        write!(output, "\t{d}")?;
    }
    writeln!(output, "\t{:.4}\t{:.4}", bf, post)
}

/// CPU FDR execution using separate Pass 1 (presence-only) and Pass 2 (full) streams.
///
/// When the `(total_g1 + 1) * (total_g2 + 1)` contingency lattice fits in memory,
/// Pass 1 accumulates a 2D count histogram in `O(n_ind^2)` RAM and evaluates exact
/// Benjamini-Hochberg q-values via [`stats::benjamini_hochberg_weighted`],
/// avoiding `O(n_markers)` memory and `O(n_markers log n_markers)` sorting.
fn run_fdr_cpu_with_streams<S1: MarkerStream, S2: MarkerStream>(
    pass1_source: &S1,
    pass2_source: &S2,
    popmap: &Popmap,
    params: &SignifParams,
) -> Result<(), Box<dyn std::error::Error>> {
    params.bayes_model.validate()?;
    if params.output_fasta {
        return Err(
            "signif: --output-fasta is not supported with --correction fdr \
             (FDR needs a full p-value pass then a re-stream table write; \
             use table output or correction=bonferroni/none for FASTA)"
                .into(),
        );
    }

    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &pass1_source.header().columns[2..])?;

    let total_g1 = popmap.get_count(&groups.group1);
    let total_g2 = popmap.get_count(&groups.group2);

    let header_columns = pass2_source.header().columns.clone();
    let n_individuals = pass2_source.header().n_individuals;
    let mask_g1 = GroupMask::from_columns(pass1_source.groups(), &groups.group1, n_individuals);
    let mask_g2 = GroupMask::from_columns(pass1_source.groups(), &groups.group2, n_individuals);
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    let threshold = params.signif_threshold as f64;
    let lattice =
        crate::test_method::AssociationLattice::build(params.test_method, total_g1, total_g2);

    if lattice.is_cached() {
        let stride = lattice.stride();
        let cells = lattice.values().len();
        log::info!(
            "signif FDR pass 1: accumulating {cells}-cell contingency histogram (O(n_ind^2) RAM)"
        );

        #[cfg(feature = "parallel")]
        let cell_counts = pass1_source.par_fold_reduce(
            vec![0u64; cells],
            |counts, marker| {
                if marker.n_individuals == 0 {
                    return;
                }
                let g1 = marker.presence.count_masked(&mask_g1) as usize;
                let g2 = marker.presence.count_masked(&mask_g2) as usize;
                let idx = g1 * stride + g2;
                if idx < counts.len() {
                    counts[idx] += 1;
                }
            },
            |mut left, right| {
                for (dst, src) in left.iter_mut().zip(right) {
                    *dst += src;
                }
                left
            },
        )?;

        #[cfg(not(feature = "parallel"))]
        let cell_counts = {
            let mut counts = vec![0u64; cells];
            pass1_source.for_each(|marker| {
                if marker.n_individuals == 0 {
                    return;
                }
                let g1 = marker.presence.count_masked(&mask_g1) as usize;
                let g2 = marker.presence.count_masked(&mask_g2) as usize;
                let idx = g1 * stride + g2;
                if idx < counts.len() {
                    counts[idx] += 1;
                }
            })?;
            counts
        };

        let n_rows: u64 = cell_counts.iter().sum();
        let n_markers = pass1_source.n_tests(n_rows);
        log::info!("signif FDR pass 1: {n_rows} markers in the table, {n_markers} tested");
        let names = [groups.group1.as_str(), groups.group2.as_str()];
        let comparison = compare(params, names, [total_g1, total_g2], n_markers);

        let weighted: Vec<(f64, u64)> = lattice
            .values()
            .iter()
            .zip(cell_counts.iter())
            .map(|(&p, &w)| (p, w))
            .collect();
        let q_lattice = stats::benjamini_hochberg_weighted_among(&weighted, n_markers);

        log::info!("signif FDR pass 2: filtering and writing");
        let mut output = std::io::BufWriter::with_capacity(
            1 << 20,
            std::fs::File::create(&params.output_file_path)?,
        );
        write_header(&mut output, params, &header_columns, &comparison)?;

        #[cfg(feature = "parallel")]
        let hits = pass2_source.par_filter_map_presence(
            |presence, n_ind| {
                if n_ind == 0 {
                    return None;
                }
                let g1 = presence.count_masked(&mask_g1);
                let g2 = presence.count_masked(&mask_g2);
                let idx = g1 as usize * stride + g2 as usize;
                let q = q_lattice.get(idx).copied().unwrap_or(1.0);
                if q >= threshold {
                    return None;
                }
                Some((g1, g2))
            },
            |(g1, g2), marker| (marker.clone(), g1, g2),
        )?;
        #[cfg(feature = "parallel")]
        {
            for (marker, g1, g2) in &hits {
                let result = if params.output_bayes {
                    write_marker_bayes_row(
                        &mut output,
                        marker,
                        stats::bayes_factor_2x2_with_validated_model(
                            *g1,
                            *g2,
                            total_g1,
                            total_g2,
                            &params.bayes_model.bayes_factor,
                        ),
                        stats::posterior_sex_linked_with_model(
                            *g1,
                            *g2,
                            total_g1,
                            total_g2,
                            &params.bayes_model,
                        ),
                    )
                } else {
                    marker.write_as_table(&mut output)
                };
                result?;
            }
        }

        #[cfg(not(feature = "parallel"))]
        {
            let mut write_err: Option<std::io::Error> = None;
            pass2_source.for_each(|marker| {
                if write_err.is_some() || marker.n_individuals == 0 {
                    return;
                }
                let g1 = marker.presence.count_masked(&mask_g1);
                let g2 = marker.presence.count_masked(&mask_g2);
                let idx = g1 as usize * stride + g2 as usize;
                let q = q_lattice.get(idx).copied().unwrap_or(1.0);
                if q >= threshold {
                    return;
                }
                let result = if params.output_bayes {
                    write_marker_bayes_row(
                        &mut output,
                        marker,
                        stats::bayes_factor_2x2_with_validated_model(
                            g1,
                            g2,
                            total_g1,
                            total_g2,
                            &params.bayes_model.bayes_factor,
                        ),
                        stats::posterior_sex_linked_with_model(
                            g1,
                            g2,
                            total_g1,
                            total_g2,
                            &params.bayes_model,
                        ),
                    )
                } else {
                    marker.write_as_table(&mut output)
                };
                if let Err(e) = result {
                    write_err = Some(e);
                }
            })?;
            if let Some(e) = write_err {
                return Err(e.into());
            }
        }
        return Ok(());
    }

    // Fallback for huge cohorts where (total_g1 + 1) * (total_g2 + 1) > 250_000.
    log::info!("signif FDR pass 1: collecting p-values");
    #[cfg(feature = "parallel")]
    let p_values = pass1_source.par_filter_map_collect(|marker| {
        if marker.n_individuals == 0 {
            return None;
        }
        let g1 = marker.presence.count_masked(&mask_g1);
        let g2 = marker.presence.count_masked(&mask_g2);
        Some(lattice.p(g1, g2))
    })?;
    #[cfg(not(feature = "parallel"))]
    let p_values = {
        let mut p_values: Vec<f64> = Vec::new();
        pass1_source.for_each(|marker| {
            if marker.n_individuals > 0 {
                let g1 = marker.presence.count_masked(&mask_g1);
                let g2 = marker.presence.count_masked(&mask_g2);
                p_values.push(lattice.p(g1, g2));
            }
        })?;
        p_values
    };
    let n_rows = p_values.len();
    let n_markers = pass1_source.n_tests(n_rows as u64);
    log::info!("signif FDR pass 1: {n_rows} markers in the table, {n_markers} tested");
    let names = [groups.group1.as_str(), groups.group2.as_str()];
    let comparison = compare(params, names, [total_g1, total_g2], n_markers);

    let q_values = stats::benjamini_hochberg_among(&p_values, n_markers);

    log::info!("signif FDR pass 2: filtering and writing");
    let mut output = std::io::BufWriter::new(std::fs::File::create(&params.output_file_path)?);
    write_header(&mut output, params, &header_columns, &comparison)?;

    let mut idx = 0usize;
    let mut write_err: Option<std::io::Error> = None;
    pass2_source.for_each(|marker| {
        if write_err.is_some() || marker.n_individuals == 0 {
            return;
        }
        let q = q_values[idx];
        idx += 1;
        if q >= threshold {
            return;
        }
        let g1 = marker.presence.count_masked(&mask_g1);
        let g2 = marker.presence.count_masked(&mask_g2);
        let result = if params.output_bayes {
            write_marker_bayes_row(
                &mut output,
                marker,
                stats::bayes_factor_2x2_with_validated_model(
                    g1,
                    g2,
                    total_g1,
                    total_g2,
                    &params.bayes_model.bayes_factor,
                ),
                stats::posterior_sex_linked_with_model(
                    g1,
                    g2,
                    total_g1,
                    total_g2,
                    &params.bayes_model,
                ),
            )
        } else {
            marker.write_as_table(&mut output)
        };
        if let Err(e) = result {
            write_err = Some(e);
        }
    })?;
    if let Some(e) = write_err {
        return Err(e.into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_method::{CorrectionMethod, TestMethod};
    use std::io::Write;

    fn write_fixture(dir: &std::path::Path) -> (std::path::PathBuf, std::path::PathBuf) {
        let table = dir.join("markers.tsv");
        let mut f = std::fs::File::create(&table).unwrap();
        // 8M + 8F so Yates χ² has power after Bonferroni (n_markers small).
        writeln!(f, "#Number of markers : 2").unwrap();
        write!(f, "id\tsequence").unwrap();
        for i in 0..8 {
            write!(f, "\tm{i}").unwrap();
        }
        for i in 0..8 {
            write!(f, "\tf{i}").unwrap();
        }
        writeln!(f).unwrap();
        // Strong male-only marker (present in all males, absent in females)
        write!(f, "0\tAAAAAAAA").unwrap();
        for _ in 0..8 {
            write!(f, "\t10").unwrap();
        }
        for _ in 0..8 {
            write!(f, "\t0").unwrap();
        }
        writeln!(f).unwrap();
        // Balanced
        write!(f, "1\tCCCCCCCC").unwrap();
        for _ in 0..16 {
            write!(f, "\t5").unwrap();
        }
        writeln!(f).unwrap();
        let pop = dir.join("popmap.tsv");
        let mut p = std::fs::File::create(&pop).unwrap();
        for i in 0..8 {
            writeln!(p, "m{i}\tM").unwrap();
        }
        for i in 0..8 {
            writeln!(p, "f{i}\tF").unwrap();
        }
        (table, pop)
    }

    #[test]
    fn signif_f64_threshold_emits_strong_marker() {
        let dir = tempfile::tempdir().unwrap();
        let (table, pop) = write_fixture(dir.path());
        let out = dir.path().join("signif.tsv");
        run(&SignifParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            min_depth: 1,
            signif_threshold: 0.05,
            correction: CorrectionMethod::Bonferroni,
            test_method: TestMethod::ChiSquared,
            output_fasta: false,
            output_bayes: false,
            bayes_model: stats::DirectionalModel::directional_screening_v1(),
            group1: "M".into(),
            group2: "F".into(),
        })
        .unwrap();
        let body = std::fs::read_to_string(&out).unwrap();
        assert!(
            body.contains("AAAAAAAA"),
            "strong association must pass f64 gate: {body}"
        );
        assert!(
            !body
                .lines()
                .any(|l| l.contains("CCCCCCCC") && !l.starts_with('#')),
            "balanced marker must not be emitted: {body}"
        );
    }

    #[test]
    fn signif_fdr_plus_fasta_is_rejected_without_truncating_output() {
        let dir = tempfile::tempdir().unwrap();
        let (table, pop) = write_fixture(dir.path());
        let out = dir.path().join("preexisting.fa");
        std::fs::write(&out, b">keep_me\nACGT\n").unwrap();
        let err = run(&SignifParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            min_depth: 1,
            signif_threshold: 0.05,
            correction: CorrectionMethod::Fdr,
            test_method: TestMethod::ChiSquared,
            output_fasta: true,
            output_bayes: false,
            bayes_model: stats::DirectionalModel::directional_screening_v1(),
            group1: "M".into(),
            group2: "F".into(),
        });
        assert!(err.is_err(), "FASTA+FDR must error");
        let msg = format!("{}", err.unwrap_err());
        assert!(
            msg.contains("fdr") || msg.contains("FASTA") || msg.contains("fasta"),
            "error should mention fdr/fasta: {msg}"
        );
        // Must not truncate an existing path on the rejected invocation.
        let preserved = std::fs::read_to_string(&out).unwrap();
        assert_eq!(
            preserved, ">keep_me\nACGT\n",
            "rejected FASTA+FDR must not wipe an existing output file"
        );
    }

    #[test]
    fn signif_fdr_two_pass_writes_table() {
        let dir = tempfile::tempdir().unwrap();
        let (table, pop) = write_fixture(dir.path());
        let out = dir.path().join("signif_fdr.tsv");
        run(&SignifParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            min_depth: 1,
            signif_threshold: 0.05,
            correction: CorrectionMethod::Fdr,
            test_method: TestMethod::ChiSquared,
            output_fasta: false,
            output_bayes: false,
            bayes_model: stats::DirectionalModel::directional_screening_v1(),
            group1: "M".into(),
            group2: "F".into(),
        })
        .unwrap();
        let body = std::fs::read_to_string(&out).unwrap();
        assert!(
            body.contains("#source:rsx-signif"),
            "header present: {body}"
        );
        assert!(
            body.contains("AAAAAAAA"),
            "FDR should keep strong marker: {body}"
        );
    }

    #[test]
    fn signif_fdr_lattice_matches_expanded_bh_across_tests_and_bayes() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers_multi.tsv");
        let pop = dir.path().join("popmap.tsv");
        let mut f = std::fs::File::create(&table).unwrap();
        writeln!(f, "#Number of markers : 6").unwrap();
        write!(f, "id\tsequence").unwrap();
        for i in 0..8 {
            write!(f, "\tm{i}").unwrap();
        }
        for i in 0..8 {
            write!(f, "\tf{i}").unwrap();
        }
        writeln!(f).unwrap();
        // Mix of strong, moderate, tied, and all-zero markers
        let rows = [
            ("0", "AAAAAAAA", 8, 0),
            ("1", "AACCCCCC", 8, 0),
            ("2", "GGGGGGGG", 7, 1),
            ("3", "TTTTTTTT", 4, 4),
            ("4", "CCCCCCCC", 4, 4),
            ("5", "ATATATAT", 0, 0),
        ];
        for (id, seq, g1, g2) in rows {
            write!(f, "{id}\t{seq}").unwrap();
            for i in 0..8 {
                write!(f, "\t{}", if i < g1 { 10 } else { 0 }).unwrap();
            }
            for i in 0..8 {
                write!(f, "\t{}", if i < g2 { 10 } else { 0 }).unwrap();
            }
            writeln!(f).unwrap();
        }
        let mut p = std::fs::File::create(&pop).unwrap();
        for i in 0..8 {
            writeln!(p, "m{i}\tM").unwrap();
        }
        for i in 0..8 {
            writeln!(p, "f{i}\tF").unwrap();
        }

        for method in [
            TestMethod::ChiSquared,
            TestMethod::Fisher,
            TestMethod::GTest,
        ] {
            let out = dir.path().join(format!("fdr_{method:?}.tsv"));
            run(&SignifParams {
                markers_table_path: table.to_str().unwrap().to_string(),
                popmap_file_path: pop.to_str().unwrap().to_string(),
                output_file_path: out.to_str().unwrap().to_string(),
                min_depth: 1,
                signif_threshold: 0.05,
                correction: CorrectionMethod::Fdr,
                test_method: method,
                output_fasta: false,
                output_bayes: true,
                bayes_model: stats::DirectionalModel::directional_screening_v1(),
                group1: "M".into(),
                group2: "F".into(),
            })
            .unwrap();
            let body = std::fs::read_to_string(&out).unwrap();
            assert!(body.contains("n_markers:5"), "skip all-zero row: {body}");
            assert!(body.contains("Bayes_Factor\tPosterior_SexLinked"));

            // Reference expanded BH on the 5 non-empty rows
            let raw_p: Vec<f64> = [(8, 0), (8, 0), (7, 1), (4, 4), (4, 4)]
                .iter()
                .map(|&(g1, g2)| crate::test_method::compute_p(method, g1, g2, 8, 8))
                .collect();
            let q = stats::benjamini_hochberg(&raw_p);
            let expected_ids: Vec<&str> = ["0", "1", "2", "3", "4"]
                .iter()
                .zip(q.iter())
                .filter(|(_, qv)| **qv < 0.05)
                .map(|(&id, _)| id)
                .collect();
            let actual_ids: Vec<&str> = body
                .lines()
                .filter(|l| !l.starts_with('#') && !l.starts_with("id\t"))
                .map(|l| l.split('\t').next().unwrap())
                .collect();
            assert_eq!(actual_ids, expected_ids, "method={method:?}");
        }
    }

    #[cfg(feature = "cuda")]
    #[test]
    fn signif_cuda_matches_cpu_bayes_columns() {
        let dir = tempfile::tempdir().unwrap();
        let (table, pop) = write_fixture(dir.path());
        let cpu_out = dir.path().join("signif_bayes_cpu.tsv");
        let cuda_out = dir.path().join("signif_bayes_cuda.tsv");
        let params = |output: &std::path::Path| SignifParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: output.to_str().unwrap().to_string(),
            min_depth: 1,
            signif_threshold: 1.0,
            correction: CorrectionMethod::None,
            test_method: TestMethod::ChiSquared,
            output_fasta: false,
            output_bayes: true,
            bayes_model: stats::DirectionalModel::directional_screening_v1(),
            group1: "M".into(),
            group2: "F".into(),
        };

        run_with_backend(
            &params(&cpu_out),
            crate::compute_backend::PValueBackend::Cpu,
        )
        .unwrap();
        run_with_backend(
            &params(&cuda_out),
            crate::compute_backend::PValueBackend::Cuda,
        )
        .unwrap();

        let cpu = std::fs::read_to_string(&cpu_out).unwrap();
        assert!(
            cpu.lines().filter(|line| !line.starts_with('#')).count() > 1,
            "a permissive threshold must emit rows carrying the Bayes columns"
        );
        assert_eq!(cpu, std::fs::read_to_string(&cuda_out).unwrap());
    }

    #[cfg(feature = "cuda")]
    #[test]
    fn signif_cuda_matches_cpu_output() {
        let dir = tempfile::tempdir().unwrap();
        let (table, pop) = write_fixture(dir.path());
        let cpu_out = dir.path().join("signif_cpu.tsv");
        let cuda_out = dir.path().join("signif_cuda.tsv");
        let params = |output: &std::path::Path| SignifParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: output.to_str().unwrap().to_string(),
            min_depth: 1,
            signif_threshold: 0.05,
            correction: CorrectionMethod::Fdr,
            test_method: TestMethod::ChiSquared,
            output_fasta: false,
            output_bayes: false,
            bayes_model: stats::DirectionalModel::directional_screening_v1(),
            group1: "M".into(),
            group2: "F".into(),
        };

        run_with_backend(
            &params(&cpu_out),
            crate::compute_backend::PValueBackend::Cpu,
        )
        .unwrap();
        run_with_backend(
            &params(&cuda_out),
            crate::compute_backend::PValueBackend::Cuda,
        )
        .unwrap();

        assert_eq!(
            std::fs::read_to_string(cpu_out).unwrap(),
            std::fs::read_to_string(cuda_out).unwrap()
        );
    }
}
