// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `assoc` command: population-structure-adjusted **Rao Score Test** using
//! leading principal components (or user-supplied covariates).
//!
//! Fits the null logistic regression model `sex ~ 1 + PC1 + ... + PCk` **once**
//! via IRLS, precomputes the projected score operators, and tests every marker
//! in parallel in `O(nnz * p)` time by iterating only set bits of `BitsetRow`
//! (or `O(n * p)` when using continuous `log1p(depth)` predictors).
//!
//! Eliminates continuous population-structure confounding (isolation-by-distance,
//! admixture gradients, cryptic family structure) without requiring discrete
//! stratum labels and at 100-1000x the speed of per-marker IRLS logistic regression.

use crate::bitset::GroupMask;
use crate::commands::pca;
use crate::compute_backend::PValueBackend;
use crate::eft::{sum_of, sum2};
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::source::MarkerStream;
use crate::stats::{self, Cg, RaoScoreNullModel};
use crate::test_method::{AssociationLattice, TestMethod};
use rgsafemath_core::ln1p_certified;
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::Path;

/// Arguments for `assoc`.
#[derive(Clone, Debug)]
pub struct AssocParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the TSV output file to write.
    pub output_file_path: String,
    /// Optional external numeric covariates TSV (`individual<TAB>cov1<TAB>...`).
    /// When `None`, top `n_pcs` principal components are computed via streaming PCA.
    pub covariates_file_path: Option<String>,
    /// Number of leading principal components to adjust for when computing PCA
    /// internally (default: [`N_PCS`](crate::defaults::assoc::N_PCS); `0` gives an unadjusted intercept-only score test).
    pub n_pcs: usize,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// When true, test continuous `log1p(depth)` instead of binary presence/absence.
    pub use_depth: bool,
    /// BH FDR q-value threshold for calling significant markers.
    pub q_threshold: f64,
    /// When true, emit all tested markers; when false, emit only `q < q_threshold`.
    pub emit_all: bool,
    /// First group name (coded `y = 1`). Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name (coded `y = 0`). Empty means auto-resolve from popmap.
    pub group2: String,
}

struct AssocRow {
    id: String,
    sequence: String,
    g1_present: u32,
    g2_present: u32,
    bias: f64,
    score_u: f64,
    score_var: f64,
    score_chi2: f64,
    score_p: f64,
    unadjusted_p: f64,
}

/// Run `assoc` from file paths in `params`.
pub fn run(params: &AssocParams) -> Result<(), Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;

    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;

    // Build covariate vectors aligned to table columns.
    let pca_stream_cfg = ParserConfig {
        store_sequence: false,
        store_depths: true,
        compute_groups: false,
        min_depth: params.min_depth.max(1),
    };
    let pca_stream = MarkersTableStream::open(table_path, Some(&popmap), pca_stream_cfg)?;
    let cov_matrix = if let Some(ref cov_path) = params.covariates_file_path {
        load_covariates_tsv(Path::new(cov_path), &pca_stream.header.columns)?
    } else if params.n_pcs > 0 {
        let computed =
            pca::compute_pca_with_source(&pca_stream, Some(params.n_pcs), PValueBackend::Cpu)?;
        extract_pca_covariates(&computed)
    } else {
        vec![Vec::new(); pca_stream.header.n_individuals as usize]
    };

    let test_cfg = ParserConfig {
        store_sequence: true,
        store_depths: params.use_depth,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let test_stream = MarkersTableStream::open(table_path, Some(&popmap), test_cfg)?;
    run_with_covariates(&test_stream, &popmap, &groups, &cov_matrix, params)
}

fn extract_pca_covariates(computed: &pca::ComputedPca) -> Vec<Vec<f64>> {
    let n = computed.n_individuals;
    let k = computed.n_components;
    let mut covs = vec![Vec::with_capacity(k); n];
    for (i, row) in covs.iter_mut().enumerate() {
        for &idx in computed.sorted_indices.iter().take(k) {
            row.push(computed.eigenvectors[i * n + idx]);
        }
    }
    covs
}

fn load_covariates_tsv(
    path: &Path,
    header_columns: &[String],
) -> Result<Vec<Vec<f64>>, Box<dyn std::error::Error>> {
    let file = std::fs::File::open(path)?;
    let reader = std::io::BufReader::new(file);
    let mut by_sample: HashMap<String, Vec<f64>> = HashMap::new();
    let mut expected_cols: Option<usize> = None;

    let mut seen_non_comment = false;
    for (line_num, line) in reader.lines().enumerate() {
        let line = line?;
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 2 {
            continue;
        }
        // Skip header line if the first non-comment row has a non-numeric 2nd column.
        if !seen_non_comment {
            seen_non_comment = true;
            if parts[1].parse::<f64>().is_err() {
                continue;
            }
        }
        let mut vals = Vec::with_capacity(parts.len() - 1);
        for &tok in &parts[1..] {
            let v: f64 = tok.parse().map_err(|_| {
                format!(
                    "covariates file {} line {}: non-numeric value {tok:?}",
                    path.display(),
                    line_num + 1
                )
            })?;
            if !v.is_finite() {
                return Err(format!(
                    "covariates file {} line {}: non-finite value {tok:?}",
                    path.display(),
                    line_num + 1
                )
                .into());
            }
            vals.push(v);
        }
        if let Some(exp) = expected_cols {
            if vals.len() != exp {
                return Err(format!(
                    "covariates file {} line {}: expected {exp} covariate columns, got {}",
                    path.display(),
                    line_num + 1,
                    vals.len()
                )
                .into());
            }
        } else {
            expected_cols = Some(vals.len());
        }
        by_sample.insert(parts[0].to_string(), vals);
    }

    let k = expected_cols.unwrap_or(0);
    let n_ind = header_columns.len().saturating_sub(2);
    let mut out = Vec::with_capacity(n_ind);
    for col_name in header_columns.iter().skip(2) {
        if let Some(v) = by_sample.get(col_name) {
            out.push(v.clone());
        } else {
            out.push(vec![0.0; k]);
        }
    }
    Ok(out)
}

/// Core PC/covariate-adjusted Rao score test on an open `MarkerStream`.
pub fn run_with_covariates<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    groups: &GroupConfig,
    covariates: &[Vec<f64>],
    params: &AssocParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let n_ind = source.header().n_individuals as usize;
    popmap.check_compared_samples(groups, &source.header().columns[2..])?;
    let mask_g1 = GroupMask::from_columns(source.groups(), &groups.group1, n_ind as u16);
    let mask_g2 = GroupMask::from_columns(source.groups(), &groups.group2, n_ind as u16);
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    // Restrict model to individuals belonging to group1 (y=1) or group2 (y=0).
    // Map table column index -> compact model row index.
    let mut col_to_model: Vec<Option<usize>> = vec![None; n_ind];
    let mut model_cols: Vec<usize> = Vec::new();
    let mut y: Vec<f64> = Vec::new();

    for (i, slot) in col_to_model.iter_mut().enumerate() {
        let Some(grp) = source.groups().get(i + 2) else {
            continue;
        };
        if grp == &groups.group1 {
            *slot = Some(model_cols.len());
            model_cols.push(i);
            y.push(1.0);
        } else if grp == &groups.group2 {
            *slot = Some(model_cols.len());
            model_cols.push(i);
            y.push(0.0);
        }
    }
    let n_model = model_cols.len();
    if n_model < 4 {
        return Err("assoc requires at least 4 individuals across the two compared groups".into());
    }

    let n_cov = covariates
        .first()
        .map_or(0, Vec::len)
        .min(n_model.saturating_sub(2));
    let p_dim = 1 + n_cov;

    // Standardize each covariate column to zero mean, unit variance for numerical stability.
    let mut cov_cols = vec![vec![0.0_f64; n_model]; n_cov];
    for (row_idx, &col_idx) in model_cols.iter().enumerate() {
        if let Some(cvec) = covariates.get(col_idx) {
            for (j, col) in cov_cols.iter_mut().enumerate() {
                col[row_idx] = cvec.get(j).copied().unwrap_or(0.0);
            }
        }
    }
    for col in &mut cov_cols {
        let mean = sum2(col) / n_model as f64;
        let var = sum_of(col.iter().map(|&v| (v - mean) * (v - mean))) / n_model as f64;
        let sd = var.sqrt();
        if sd > 1e-12 {
            for v in col.iter_mut() {
                *v = (*v - mean) / sd;
            }
        } else {
            col.fill(0.0);
        }
    }

    let mut x = Vec::with_capacity(n_model * p_dim);
    for row_idx in 0..n_model {
        x.push(1.0);
        for col in &cov_cols {
            x.push(col[row_idx]);
        }
    }

    let null_model = RaoScoreNullModel::fit(&x, &y, n_model, p_dim, 50)?;
    let total_g1 = mask_g1.count();
    let total_g2 = mask_g2.count();
    let unadj_lattice = AssociationLattice::build(TestMethod::ChiSquared, total_g1, total_g2);

    let rows: Vec<AssocRow> = if params.use_depth {
        let eval_depth = |marker: &crate::marker::Marker| -> Option<AssocRow> {
            if marker.n_individuals == 0 {
                return None;
            }
            let mut g = Vec::with_capacity(n_model);
            for &col_idx in &model_cols {
                let d = marker.individual_depths.get(col_idx).copied().unwrap_or(0);
                g.push(ln1p_certified(f64::from(d)));
            }
            let (u, v, chi2, p) = null_model.score_test_dense(&g);
            let g1 = marker.presence.count_masked(&mask_g1);
            let g2 = marker.presence.count_masked(&mask_g2);
            Some(AssocRow {
                id: marker.id.clone(),
                sequence: marker.sequence.clone(),
                g1_present: g1,
                g2_present: g2,
                bias: stats::group_bias(g1, total_g1, g2, total_g2),
                score_u: u,
                score_var: v,
                score_chi2: chi2,
                score_p: p,
                unadjusted_p: unadj_lattice.p(g1, g2),
            })
        };
        #[cfg(feature = "parallel")]
        {
            source.par_filter_map_collect(eval_depth)?
        }
        #[cfg(not(feature = "parallel"))]
        {
            let mut out = Vec::new();
            source.for_each(|marker| {
                if let Some(r) = eval_depth(marker) {
                    out.push(r);
                }
            })?;
            out
        }
    } else {
        // Ultra-fast binary presence Rao score path: iterate only set bits of BitsetRow!
        let score_presence = |presence: &crate::bitset::BitsetRow| {
            let mut active = Vec::with_capacity(n_model / 2 + 1);
            for (word_idx, &word) in presence.words().iter().enumerate() {
                let mut w = word;
                let base = word_idx * 64;
                while w != 0 {
                    let tz = w.trailing_zeros() as usize;
                    w &= w - 1;
                    let col_idx = base + tz;
                    if let Some(&Some(m_idx)) = col_to_model.get(col_idx) {
                        active.push(m_idx);
                    }
                }
            }
            let (u, v, chi2, p) = null_model.score_test_binary_indices(&active);
            let g1 = presence.count_masked(&mask_g1);
            let g2 = presence.count_masked(&mask_g2);
            (g1, g2, u, v, chi2, p)
        };

        #[cfg(feature = "parallel")]
        {
            source.par_filter_map_presence(
                |presence, n_present| {
                    if n_present == 0 {
                        return None;
                    }
                    Some(score_presence(presence))
                },
                |(g1, g2, u, v, chi2, p), marker| AssocRow {
                    id: marker.id.clone(),
                    sequence: marker.sequence.clone(),
                    g1_present: g1,
                    g2_present: g2,
                    bias: stats::group_bias(g1, total_g1, g2, total_g2),
                    score_u: u,
                    score_var: v,
                    score_chi2: chi2,
                    score_p: p,
                    unadjusted_p: unadj_lattice.p(g1, g2),
                },
            )?
        }
        #[cfg(not(feature = "parallel"))]
        {
            let mut out = Vec::new();
            source.for_each(|marker| {
                if marker.n_individuals == 0 {
                    return;
                }
                let (g1, g2, u, v, chi2, p) = score_presence(&marker.presence);
                out.push(AssocRow {
                    id: marker.id.clone(),
                    sequence: marker.sequence.clone(),
                    g1_present: g1,
                    g2_present: g2,
                    bias: stats::group_bias(g1, total_g1, g2, total_g2),
                    score_u: u,
                    score_var: v,
                    score_chi2: chi2,
                    score_p: p,
                    unadjusted_p: unadj_lattice.p(g1, g2),
                });
            })?;
            out
        }
    };

    let p_vals: Vec<f64> = rows.iter().map(|r| r.score_p).collect();
    let q_vals = stats::benjamini_hochberg(&p_vals);

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-assoc;min_depth:{};n_covariates:{};use_depth:{};q_threshold:{};group1:{};group2:{};n_tested:{}",
        params.min_depth,
        n_cov,
        params.use_depth,
        Cg(params.q_threshold),
        groups.group1,
        groups.group2,
        rows.len()
    )?;
    writeln!(
        output,
        "id\tsequence\t{}_Present\t{}_Present\tBias\tScore_U\tScore_Var\tScore_Chi2\tScore_P\tScore_Q\tUnadjusted_P\tLog10P_Delta",
        groups.group1, groups.group2
    )?;

    for (row, &q) in rows.iter().zip(q_vals.iter()) {
        if !params.emit_all && q >= params.q_threshold {
            continue;
        }
        let delta_log10p = rgsafemath_core::log10_certified(row.score_p.max(1e-16))
            - rgsafemath_core::log10_certified(row.unadjusted_p.max(1e-16));
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.id,
            row.sequence,
            row.g1_present,
            row.g2_present,
            Cg(row.bias),
            Cg(row.score_u),
            Cg(row.score_var),
            Cg(row.score_chi2),
            Cg(row.score_p),
            Cg(q),
            Cg(row.unadjusted_p),
            Cg(delta_log10p)
        )?;
    }
    output.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pc_adjusted_assoc_suppresses_population_confounding_and_retains_true_sex_marker() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let pop = dir.path().join("popmap.tsv");
        let out = dir.path().join("assoc.tsv");

        // 32 individuals in 2 strongly differentiated subpopulations (16 PopA, 16 PopB)
        // with imbalanced sex ratios: PopA = 13 M + 3 F, PopB = 3 M + 13 F.
        let mut pf = std::fs::File::create(&pop).unwrap();
        let mut samples = Vec::new();
        for i in 0..13 {
            let s = format!("a_m{i}");
            writeln!(pf, "{s}\tM").unwrap();
            samples.push((s, true, true));
        }
        for i in 0..3 {
            let s = format!("a_f{i}");
            writeln!(pf, "{s}\tF").unwrap();
            samples.push((s, false, true));
        }
        for i in 0..3 {
            let s = format!("b_m{i}");
            writeln!(pf, "{s}\tM").unwrap();
            samples.push((s, true, false));
        }
        for i in 0..13 {
            let s = format!("b_f{i}");
            writeln!(pf, "{s}\tF").unwrap();
            samples.push((s, false, false));
        }

        let mut tf = std::fs::File::create(&table).unwrap();
        writeln!(tf, "#Number of markers : 61").unwrap();
        write!(tf, "id\tsequence").unwrap();
        for (s, _, _) in &samples {
            write!(tf, "\t{s}").unwrap();
        }
        writeln!(tf).unwrap();

        // 60 population-structure markers (defining PC1 = PopA vs PopB!).
        for m in 0..60 {
            write!(tf, "{m}\tACGTACGT{:04}", m).unwrap();
            for &(_, _, in_a) in &samples {
                let d = if (m % 2 == 0) == in_a { 15 } else { 0 };
                write!(tf, "\t{d}").unwrap();
            }
            writeln!(tf).unwrap();
        }
        // Marker 60: True Y-linked marker (present in all 16 males across both pops, 0 females).
        write!(tf, "60\tTTTTTTTTAAAA").unwrap();
        for &(_, is_m, _) in &samples {
            write!(tf, "\t{}", if is_m { 15 } else { 0 }).unwrap();
        }
        writeln!(tf).unwrap();

        run(&AssocParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            covariates_file_path: None,
            n_pcs: 1,
            min_depth: 1,
            use_depth: false,
            q_threshold: 0.05,
            emit_all: true,
            group1: "M".to_string(),
            group2: "F".to_string(),
        })
        .expect("assoc must succeed");

        let body = std::fs::read_to_string(&out).unwrap();
        let mut pop_min_score_p = 1.0_f64;
        let mut true_score_p = 1.0_f64;
        let mut pop_unadj_p = 1.0_f64;
        for line in body.lines().filter(|l| !l.starts_with('#')).skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            let id: usize = cols[0].parse().unwrap();
            let sp: f64 = cols[8].parse().unwrap();
            let up: f64 = cols[10].parse().unwrap();
            if id < 60 {
                pop_min_score_p = pop_min_score_p.min(sp);
                pop_unadj_p = pop_unadj_p.min(up);
            } else {
                true_score_p = sp;
            }
        }
        assert!(
            pop_unadj_p < 0.01,
            "unadjusted test should be fooled by population structure: {pop_unadj_p}"
        );
        assert!(
            pop_min_score_p > 0.5,
            "PC1-adjusted Rao score must neutralize population-structure markers: {pop_min_score_p}\n{body}"
        );
        assert!(
            true_score_p < 1e-4,
            "PC1-adjusted Rao score must detect true sex marker: {true_score_p}\n{body}"
        );
    }
}
