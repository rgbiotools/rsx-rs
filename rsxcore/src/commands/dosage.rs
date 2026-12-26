// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `dosage` command: X/Z 2:1 depth-ratio and hemizygosity detector.
//!
//! Presence/absence tests (`signif`, `distrib`, `triage`) detect Y/W-specific
//! markers (`1:0` presence), but are blind to X-linked (XY species: XX females
//! carry 2 copies, XY males carry 1 copy) and Z-linked (ZW species: ZZ males
//! carry 2 copies, ZW females carry 1 copy) markers because those loci are
//! present in both sexes.
//!
//! `dosage` performs a two-pass streaming analysis:
//! 1. **Pass 1 (parallel fold/reduce)**: computes per-individual total retained
//!    depth across autosomal-like markers (present in `>= norm_min_frequency` of
//!    individuals) and derives median-scaled library-size normalization factors.
//! 2. **Pass 2 (parallel streaming scan)**: evaluates every candidate marker for
//!    library-size-normalized depth fold-change (`log2FC`), Welch's *t*-test,
//!    tie-corrected Mann–Whitney *U* rank-sum test, and an overdispersion-adjusted
//!    2:1 vs 1:1 dosage log-Bayes factor, followed by Benjamini–Hochberg FDR
//!    control and biological classification (`group1-hemizygous_2x`,
//!    `group2-hemizygous_2x`, `group1-specific`, `group2-specific`, `autosomal`).

use crate::bitset::GroupMask;
use crate::eft::{Sum2, sum_of, sum2};
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::source::MarkerStream;
use crate::stats::{self, Cg};
use rgsafemath_core::{ln_certified, log2_certified};
use std::io::Write;
use std::path::Path;

/// Arguments for `dosage`.
#[derive(Clone, Debug)]
pub struct DosageParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the TSV output file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// Minimum fraction of individuals carrying a marker to test it for dosage
    /// (default: [`MIN_FREQUENCY`](crate::defaults::dosage::MIN_FREQUENCY)).
    pub min_frequency: f32,
    /// BH FDR q-value threshold for calling significant dosage differences.
    pub q_threshold: f64,
    /// Minimum `|log2FC|` required to classify a shared marker as 2:1 hemizygous
    /// (theoretical 2:1 ratio is `log2(2) = 1.0`; the lower default
    /// [`MIN_ABS_LOG2FC`](crate::defaults::dosage::MIN_ABS_LOG2FC) accounts for RAD-seq depth noise and
    /// sequencing dropout).
    pub min_abs_log2fc: f64,
    /// When true, emit every tested marker; when false, emit only significant
    /// or non-autosomal candidate markers.
    pub emit_all: bool,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

/// Summary record for one tested marker.
#[derive(Clone, Debug)]
struct DosageRow {
    id: String,
    sequence: String,
    g1_present: u32,
    g2_present: u32,
    mean_g1: f64,
    mean_g2: f64,
    log2_fc: f64,
    welch_t: f64,
    welch_p: f64,
    mwu_p: f64,
    log_bf_2to1: f64,
    presence_only_class: Option<&'static str>,
}

/// Run `dosage` from file paths in `params`.
pub fn run(params: &DosageParams) -> Result<(), Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;

    // Pass 1: library-size normalization factors (sequence not needed).
    let config1 = ParserConfig {
        store_sequence: false,
        store_depths: true,
        compute_groups: false,
        min_depth: params.min_depth.max(1),
    };
    let stream1 = MarkersTableStream::open(table_path, Some(&popmap), config1)?;

    // Pass 2: dosage scoring with sequence retained.
    let config2 = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: true,
        min_depth: params.min_depth.max(1),
    };
    let stream2 = MarkersTableStream::open(table_path, Some(&popmap), config2)?;
    run_with_sources(&stream1, &stream2, &popmap, params)
}

/// Run `dosage` against open marker streams (useful for unit tests & Arrow pipelines).
pub fn run_with_sources<S1: MarkerStream, S2: MarkerStream>(
    norm_source: &S1,
    score_source: &S2,
    popmap: &Popmap,
    params: &DosageParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &score_source.header().columns[2..])?;

    let n_ind = score_source.header().n_individuals as usize;
    let mask_g1 = GroupMask::from_columns(score_source.groups(), &groups.group1, n_ind as u16);
    let mask_g2 = GroupMask::from_columns(score_source.groups(), &groups.group2, n_ind as u16);
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    let g1_indices: Vec<usize> = (0..n_ind)
        .filter(|&i| {
            score_source
                .groups()
                .get(i + 2)
                .is_some_and(|g| g == &groups.group1)
        })
        .collect();
    let g2_indices: Vec<usize> = (0..n_ind)
        .filter(|&i| {
            score_source
                .groups()
                .get(i + 2)
                .is_some_and(|g| g == &groups.group2)
        })
        .collect();
    if g1_indices.len() < 2 || g2_indices.len() < 2 {
        return Err(format!(
            "dosage requires at least 2 individuals per compared group (got {}: {}, {}: {})",
            groups.group1,
            g1_indices.len(),
            groups.group2,
            g2_indices.len()
        )
        .into());
    }

    // Pass 1: library-size totals across markers present in >= 50% of individuals
    // (fallback to all markers if fewer than 10 markers meet the 50% bar).
    let norm_min_ind = ((0.5 * n_ind as f64).ceil() as u32).max(1);
    let init_norm = (vec![0u64; n_ind], vec![0u64; n_ind], 0u64);

    #[cfg(feature = "parallel")]
    let (shared_totals, all_totals, n_shared) = norm_source.par_fold_reduce(
        init_norm,
        |(shared, all, count), marker| {
            let len = n_ind.min(marker.individual_depths.len());
            for (dst, &d) in all.iter_mut().zip(&marker.individual_depths[..len]) {
                *dst += u64::from(d);
            }
            if marker.n_individuals >= norm_min_ind {
                *count += 1;
                for (dst, &d) in shared.iter_mut().zip(&marker.individual_depths[..len]) {
                    *dst += u64::from(d);
                }
            }
        },
        |(mut s1, mut a1, c1), (s2, a2, c2)| {
            for (dst, src) in s1.iter_mut().zip(s2) {
                *dst += src;
            }
            for (dst, src) in a1.iter_mut().zip(a2) {
                *dst += src;
            }
            (s1, a1, c1 + c2)
        },
    )?;

    #[cfg(not(feature = "parallel"))]
    let (shared_totals, all_totals, n_shared) = {
        let mut acc = init_norm;
        norm_source.for_each(|marker| {
            let len = n_ind.min(marker.individual_depths.len());
            for i in 0..len {
                acc.1[i] += u64::from(marker.individual_depths[i]);
            }
            if marker.n_individuals >= norm_min_ind {
                acc.2 += 1;
                for i in 0..len {
                    acc.0[i] += u64::from(marker.individual_depths[i]);
                }
            }
        })?;
        acc
    };

    let totals = if n_shared >= 10 {
        shared_totals
    } else {
        all_totals
    };
    let scales = compute_library_scales(&totals);

    // Pass 2: score markers in parallel.
    let min_ind_test = ((params.min_frequency as f64 * n_ind as f64).floor() as u32).max(2);
    let score_marker = |marker: &crate::marker::Marker| -> Option<DosageRow> {
        if marker.n_individuals < min_ind_test {
            return None;
        }
        let depths = &marker.individual_depths;
        let g1_present = marker.presence.count_masked(&mask_g1);
        let g2_present = marker.presence.count_masked(&mask_g2);

        let mut g1_vals = Vec::with_capacity(g1_indices.len());
        let mut g2_vals = Vec::with_capacity(g2_indices.len());
        for &idx in &g1_indices {
            let d = depths.get(idx).copied().unwrap_or(0);
            g1_vals.push(f64::from(d) * scales[idx]);
        }
        for &idx in &g2_indices {
            let d = depths.get(idx).copied().unwrap_or(0);
            g2_vals.push(f64::from(d) * scales[idx]);
        }

        let mean_g1 = sum2(&g1_vals) / g1_vals.len() as f64;
        let mean_g2 = sum2(&g2_vals) / g2_vals.len() as f64;
        let eps = 0.05_f64;
        let log2_fc = log2_certified((mean_g1 + eps) / (mean_g2 + eps));
        let (welch_t, _df, welch_p) = stats::welch_t_test(&g1_vals, &g2_vals);
        let (_u, mwu_p) = stats::mann_whitney_u_test(&g1_vals, &g2_vals);
        let log_bf_2to1 = dosage_log_bf_2to1(&g1_vals, &g2_vals);

        let g1_frac = g1_present as f64 / g1_indices.len() as f64;
        let g2_frac = g2_present as f64 / g2_indices.len() as f64;
        let presence_only_class = if g1_frac >= 0.7 && g2_frac <= 0.15 {
            Some("group1-specific")
        } else if g2_frac >= 0.7 && g1_frac <= 0.15 {
            Some("group2-specific")
        } else {
            None
        };

        Some(DosageRow {
            id: marker.id.clone(),
            sequence: marker.sequence.clone(),
            g1_present,
            g2_present,
            mean_g1,
            mean_g2,
            log2_fc,
            welch_t,
            welch_p,
            mwu_p,
            log_bf_2to1,
            presence_only_class,
        })
    };

    #[cfg(feature = "parallel")]
    let rows = score_source.par_filter_map_collect(score_marker)?;
    #[cfg(not(feature = "parallel"))]
    let rows = {
        let mut out = Vec::new();
        score_source.for_each(|marker| {
            if let Some(row) = score_marker(marker) {
                out.push(row);
            }
        })?;
        out
    };

    let p_vals: Vec<f64> = rows.iter().map(|r| r.welch_p).collect();
    let q_vals = stats::benjamini_hochberg(&p_vals);

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-dosage;min_depth:{};min_frequency:{};q_threshold:{};min_abs_log2fc:{};group1:{};group2:{};n_tested:{}",
        params.min_depth,
        params.min_frequency,
        Cg(params.q_threshold),
        Cg(params.min_abs_log2fc),
        groups.group1,
        groups.group2,
        rows.len()
    )?;
    writeln!(
        output,
        "id\tsequence\t{}_Present\t{}_Present\t{}_MeanNormDepth\t{}_MeanNormDepth\tLog2FC\tWelch_T\tWelch_P\tWelch_Q\tMWU_P\tLogBF_2to1\tDosage_Class",
        groups.group1, groups.group2, groups.group1, groups.group2
    )?;

    for (row, &q) in rows.iter().zip(q_vals.iter()) {
        let signif = q < params.q_threshold;
        let class_label = if let Some(spec) = row.presence_only_class {
            if signif { spec } else { "autosomal" }
        } else if signif && row.log2_fc >= params.min_abs_log2fc && row.log_bf_2to1 > 0.0 {
            "group1-hemizygous_2x"
        } else if signif && row.log2_fc <= -params.min_abs_log2fc && row.log_bf_2to1 > 0.0 {
            "group2-hemizygous_2x"
        } else {
            "autosomal"
        };

        if !params.emit_all && class_label == "autosomal" && !signif {
            continue;
        }

        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.id,
            row.sequence,
            row.g1_present,
            row.g2_present,
            Cg(row.mean_g1),
            Cg(row.mean_g2),
            Cg(row.log2_fc),
            Cg(row.welch_t),
            Cg(row.welch_p),
            Cg(q),
            Cg(row.mwu_p),
            Cg(row.log_bf_2to1),
            class_label
        )?;
    }
    output.flush()?;
    Ok(())
}

/// Compute median-scaled library-size normalization factors (`median / total_i`).
fn compute_library_scales(totals: &[u64]) -> Vec<f64> {
    let mut nonzero: Vec<f64> = totals
        .iter()
        .filter(|&&t| t > 0)
        .map(|&t| t as f64)
        .collect();
    if nonzero.is_empty() {
        return vec![1.0; totals.len()];
    }
    nonzero.sort_by(|a, b| a.total_cmp(b));
    let mid = nonzero.len() / 2;
    let median = if nonzero.len() % 2 == 1 {
        nonzero[mid]
    } else {
        0.5 * (nonzero[mid - 1] + nonzero[mid])
    };
    totals
        .iter()
        .map(|&t| if t > 0 { median / t as f64 } else { 1.0 })
        .collect()
}

/// Overdispersion-adjusted quasi-Poisson log-likelihood ratio comparing a 2:1
/// (or 1:2) dosage model against an equal 1:1 autosomal dosage model.
///
/// Positive values favor 2:1 hemizygous dosage over 1:1 autosomal dosage.
fn dosage_log_bf_2to1(g1: &[f64], g2: &[f64]) -> f64 {
    let n1 = g1.len() as f64;
    let n2 = g2.len() as f64;
    let s1 = sum2(g1);
    let s2 = sum2(g2);
    let total = s1 + s2;
    if total <= 1e-9 || n1 < 1.0 || n2 < 1.0 {
        return 0.0;
    }

    let ll = |mu1: f64, mu2: f64| -> f64 {
        let mut sum = Sum2::new();
        for (depth, n, mu) in [(s1, n1, mu1), (s2, n2, mu2)] {
            if depth > 0.0 {
                sum.add_prod(depth, ln_certified(mu.max(1e-12)));
            }
            sum.add_prod(-n, mu);
        }
        sum.value()
    };

    let lam_11 = total / (n1 + n2);
    let ll_11 = ll(lam_11, lam_11);

    let lam_21 = total / (2.0 * n1 + n2);
    let ll_21 = ll(2.0 * lam_21, lam_21);

    let lam_12 = total / (n1 + 2.0 * n2);
    let ll_12 = ll(lam_12, 2.0 * lam_12);

    // Estimate within-group quasi-Poisson overdispersion phi = max(1, var / mean).
    let m1 = s1 / n1;
    let m2 = s2 / n2;
    let ss1 = sum_of(g1.iter().map(|&v| (v - m1) * (v - m1)));
    let ss2 = sum_of(g2.iter().map(|&v| (v - m2) * (v - m2)));
    let df = (n1 + n2 - 2.0).max(1.0);
    let pooled_var = (ss1 + ss2) / df;
    let pooled_mean = (total / (n1 + n2)).max(1.0);
    let phi = (pooled_var / pooled_mean).max(1.0);

    (ll_21.max(ll_12) - ll_11) / phi
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dosage_detects_x_linked_2to1_and_ignores_library_size_bias() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let pop = dir.path().join("popmap.tsv");
        let out = dir.path().join("dosage.tsv");

        // 8 females (XX), 8 males (XY); deliberately give males 2x sequencing
        // library size overall so naive unnormalized depth would fail!
        let mut f = std::fs::File::create(&table).unwrap();
        writeln!(f, "#Number of markers : 32").unwrap();
        write!(f, "id\tsequence").unwrap();
        for i in 0..8 {
            write!(f, "\tf{i}").unwrap();
        }
        for i in 0..8 {
            write!(f, "\tm{i}").unwrap();
        }
        writeln!(f).unwrap();

        // 30 autosomal markers: F ~ 20x, M ~ 40x (pure 2x library-size artifact!)
        for id in 0..30 {
            write!(f, "{id}\tACGTACGTACGT{:04}", id).unwrap();
            for i in 0..8 {
                write!(f, "\t{}", 19 + (i % 3)).unwrap();
            }
            for i in 0..8 {
                write!(f, "\t{}", 38 + (i % 5)).unwrap();
            }
            writeln!(f).unwrap();
        }
        // Marker 30: X-linked (true 2:1 F:M after library normalization -> F ~ 20x, M ~ 20x raw!)
        write!(f, "30\tTTTTTTTTCCCCCCCC").unwrap();
        for i in 0..8 {
            write!(f, "\t{}", 19 + (i % 3)).unwrap();
        }
        for i in 0..8 {
            write!(f, "\t{}", 19 + (i % 3)).unwrap();
        }
        writeln!(f).unwrap();

        // Marker 31: Y-specific (present only in males)
        write!(f, "31\tGGGGGGGGAAAAAAAA").unwrap();
        for _ in 0..8 {
            write!(f, "\t0").unwrap();
        }
        for i in 0..8 {
            write!(f, "\t{}", 18 + (i % 4)).unwrap();
        }
        writeln!(f).unwrap();

        let mut pf = std::fs::File::create(&pop).unwrap();
        for i in 0..8 {
            writeln!(pf, "f{i}\tF").unwrap();
        }
        for i in 0..8 {
            writeln!(pf, "m{i}\tM").unwrap();
        }

        run(&DosageParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            min_depth: 1,
            min_frequency: 0.4,
            q_threshold: 0.05,
            min_abs_log2fc: 0.65,
            emit_all: true,
            group1: "F".to_string(),
            group2: "M".to_string(),
        })
        .expect("dosage must succeed");

        let body = std::fs::read_to_string(&out).unwrap();
        let mut x_class = String::new();
        let mut y_class = String::new();
        let mut auto_called = 0usize;
        for line in body.lines().filter(|l| !l.starts_with('#')).skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            let id = cols[0];
            let cls = cols[12];
            if id == "30" {
                x_class = cls.to_string();
                let lfc: f64 = cols[6].parse().unwrap();
                assert!(
                    (lfc - 1.0).abs() < 0.15,
                    "normalized X-linked log2FC should be ~+1.0, got {lfc}"
                );
            } else if id == "31" {
                y_class = cls.to_string();
            } else if cls != "autosomal" {
                auto_called += 1;
            }
        }
        assert_eq!(x_class, "group1-hemizygous_2x", "body:\n{body}");
        assert_eq!(y_class, "group2-specific", "body:\n{body}");
        assert_eq!(
            auto_called, 0,
            "library-size normalization must prevent false autosomal calls:\n{body}"
        );
    }
}
