// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `sexcheck` command: Empirical Bayes EM sex-determination system inference
//! (`XY`, `ZW` or `undifferentiated`) and per-individual mislabelled /
//! sex-reversed sample detector. `undifferentiated` means that too few markers follow the
//! groups. It is not evidence of environmental sex determination.
//!
//! Operates in two bounded-memory streaming passes:
//! 1. **Pass 1 (parallel fold/reduce)**: accumulates the compressed `(g1, g2)`
//!    presence count histogram across all markers and fits a 3-component
//!    Directional Empirical Bayes EM mixture (`autosomal`, `group1-specific`,
//!    `group2-specific`) to estimate `pi_g1`, `pi_g2`, and identify the
//!    sex-determination system (`XY`, `ZW`, `<g1>-heterogametic`,
//!    `<g2>-heterogametic`, `bidirectional_sex_linked` or `undifferentiated`).
//! 2. **Pass 2 (parallel fold/reduce)**: scores every individual using the
//!    exact log-likelihood ratio summed across all high-posterior sex-linked
//!    markers, inferring genetic sex and flagging discordant / sex-reversed
//!    samples (`XX male`, `XY female`, `ZZ female`, `ZW male`, or sample swaps).

use crate::bitset::GroupMask;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::source::MarkerStream;
use crate::stats::Cg;
use std::io::Write;
use std::path::Path;

/// Arguments for `sexcheck`.
#[derive(Clone, Debug)]
pub struct SexCheckParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the per-individual TSV output file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// Posterior probability cutoff for selecting informative sex-linked markers
    /// (default: `0.9`).
    pub posterior_threshold: f64,
    /// Expected presence probability of a sex-linked marker in the heterogametic
    /// group during EM fitting (default: `0.9`).
    pub linked_prevalence: f64,
    /// Minimum number of informative markers required to make confident sex calls
    /// (default: `3`).
    pub min_informative_markers: u64,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

/// Summary of the inferred sex-determination system from Directional EM.
#[derive(Clone, Debug)]
pub struct SexSystemSummary {
    /// Inferred system label (`XY`, `ZW`, `<g1>-heterogametic`, `<g2>-heterogametic`, `undifferentiated`).
    pub system: String,
    /// Estimated proportion of `group1`-specific markers.
    pub pi_g1: f64,
    /// Estimated proportion of `group2`-specific markers.
    pub pi_g2: f64,
    /// Number of high-posterior `group1`-specific markers.
    pub n_g1_markers: u64,
    /// Number of high-posterior `group2`-specific markers.
    pub n_g2_markers: u64,
    /// Total non-empty markers analyzed.
    pub n_markers: u64,
}

#[derive(Clone, Copy)]
struct CellInfo {
    /// `0` = null, `1` = g1-specific, `2` = g2-specific
    direction: u8,
    /// Log-likelihood contribution when an individual carries the marker:
    /// `ln(p1 / p2)` where `p1 = (g1+1)/(n1+2)`, `p2 = (g2+1)/(n2+2)`.
    llr_present: f64,
    /// Log-likelihood contribution when an individual lacks the marker:
    /// `ln((1-p1) / (1-p2))`.
    llr_absent: f64,
}

/// Run `sexcheck` from file paths in `params`.
pub fn run(params: &SexCheckParams) -> Result<SexSystemSummary, Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;

    let config = ParserConfig {
        store_sequence: false,
        store_depths: false,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream = MarkersTableStream::open(table_path, Some(&popmap), config)?;
    run_with_source(&stream, &popmap, params)
}

/// Run `sexcheck` against an open `MarkerStream`.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    params: &SexCheckParams,
) -> Result<SexSystemSummary, Box<dyn std::error::Error>> {
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;

    let total_g1 = popmap.get_count(&groups.group1);
    let total_g2 = popmap.get_count(&groups.group2);
    let n_ind = source.header().n_individuals as usize;

    let mask_g1 = GroupMask::from_columns(source.groups(), &groups.group1, n_ind as u16);
    let mask_g2 = GroupMask::from_columns(source.groups(), &groups.group2, n_ind as u16);
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    let rows = (total_g1 + 1) as usize;
    let cols = (total_g2 + 1) as usize;

    // Pass 1: flat contiguous (g1, g2) histogram.
    #[cfg(feature = "parallel")]
    let (dist, n_markers) = source.par_fold_reduce(
        (vec![0u64; rows * cols], 0u64),
        |(d, n), marker| {
            if marker.n_individuals > 0 {
                let g1 = marker.presence.count_masked(&mask_g1) as usize;
                let g2 = marker.presence.count_masked(&mask_g2) as usize;
                d[g1 * cols + g2] += 1;
                *n += 1;
            }
        },
        |(mut a, na), (b, nb)| {
            for (dst, src) in a.iter_mut().zip(b) {
                *dst += src;
            }
            (a, na + nb)
        },
    )?;

    #[cfg(not(feature = "parallel"))]
    let (dist, n_markers) = {
        let mut d = vec![0u64; rows * cols];
        let mut n = 0u64;
        source.for_each(|marker| {
            if marker.n_individuals > 0 {
                let g1 = marker.presence.count_masked(&mask_g1) as usize;
                let g2 = marker.presence.count_masked(&mask_g2) as usize;
                d[g1 * cols + g2] += 1;
                n += 1;
            }
        })?;
        (d, n)
    };

    // Fit 3-component Directional Empirical Bayes EM over compressed cells.
    let p_linked = params.linked_prevalence.clamp(0.55, 0.999);
    let (pi_g1, pi_g2, cell_table, n_g1_markers, n_g2_markers) = fit_directional_em(
        &dist,
        total_g1,
        total_g2,
        n_markers,
        p_linked,
        params.posterior_threshold,
    );

    let total_informative = n_g1_markers + n_g2_markers;
    let system = infer_sex_system(
        &groups.group1,
        &groups.group2,
        n_g1_markers,
        n_g2_markers,
        params.min_informative_markers,
    );

    // Pass 2: accumulate per-individual marker hits and exact log-likelihood ratios
    // using compensated Sum2 accumulators (associative under parallel fold-reduce).
    // Note: for each informative marker `m`, we start from a baseline of
    // `sum_m llr_absent[m]` and add `delta = llr_present[m] - llr_absent[m]`
    // ONLY for individuals with bit set in `marker.presence` (`O(nnz)` per marker!).
    let init_acc = (
        vec![0u64; n_ind],
        vec![0u64; n_ind],
        vec![crate::eft::Sum2::new(); n_ind],
        crate::eft::Sum2::new(),
    );

    let fold_fn = |(g1_hits, g2_hits, llr_delta, base_absent): &mut (
        Vec<u64>,
        Vec<u64>,
        Vec<crate::eft::Sum2>,
        crate::eft::Sum2,
    ),
                   marker: &crate::marker::Marker| {
        if marker.n_individuals == 0 {
            return;
        }
        let g1 = marker.presence.count_masked(&mask_g1) as usize;
        let g2 = marker.presence.count_masked(&mask_g2) as usize;
        let info = cell_table[g1 * cols + g2];
        if info.direction == 0 {
            return;
        }
        base_absent.add(info.llr_absent);
        let delta = info.llr_present - info.llr_absent;
        let hits_vec = if info.direction == 1 {
            g1_hits
        } else {
            g2_hits
        };

        for (w_idx, &word) in marker.presence.words().iter().enumerate() {
            let mut w = word;
            let base = w_idx * 64;
            while w != 0 {
                let tz = w.trailing_zeros() as usize;
                w &= w - 1;
                let ind = base + tz;
                if ind < n_ind {
                    hits_vec[ind] += 1;
                    llr_delta[ind].add(delta);
                }
            }
        }
    };

    #[cfg(feature = "parallel")]
    let (g1_hits, g2_hits, llr_delta, base_absent) = source.par_fold_reduce(
        init_acc,
        fold_fn,
        |(mut h1a, mut h2a, mut la, mut ba), (h1b, h2b, lb, bb)| {
            for (d, s) in h1a.iter_mut().zip(h1b) {
                *d += s;
            }
            for (d, s) in h2a.iter_mut().zip(h2b) {
                *d += s;
            }
            for (d, s) in la.iter_mut().zip(lb) {
                d.merge(s);
            }
            ba.merge(bb);
            (h1a, h2a, la, ba)
        },
    )?;

    #[cfg(not(feature = "parallel"))]
    let (g1_hits, g2_hits, llr_delta, base_absent) = {
        let mut acc = init_acc;
        source.for_each(|marker| fold_fn(&mut acc, marker))?;
        acc
    };

    let prior_log_odds = ((total_g1 as f64).max(1.0) / (total_g2 as f64).max(1.0)).ln();
    let header_cols = &source.header().columns;

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-sexcheck;sex_system:{};group1:{};group2:{};pi_g1:{};pi_g2:{};n_g1_markers:{};n_g2_markers:{};n_markers:{}",
        system,
        groups.group1,
        groups.group2,
        Cg(pi_g1),
        Cg(pi_g2),
        n_g1_markers,
        n_g2_markers,
        n_markers
    )?;
    writeln!(
        output,
        "Sample\tReported_Group\tInferred_Group\tStatus\t{}_Markers_Present\t{}_Markers_Present\tLogLR_{}_vs_{}\tPosterior_{}",
        groups.group1, groups.group2, groups.group1, groups.group2, groups.group1
    )?;

    for i in 0..n_ind {
        let sample = header_cols.get(i + 2).map_or("", String::as_str);
        let reported = popmap.get_group(sample).unwrap_or("unassigned");
        let mut llr_acc = base_absent;
        llr_acc.merge(llr_delta[i]);
        let llr = llr_acc.value();
        let log_post_odds = llr + prior_log_odds;
        let post_g1 = if total_informative < params.min_informative_markers {
            0.5
        } else if log_post_odds > 35.0 {
            1.0
        } else if log_post_odds < -35.0 {
            0.0
        } else {
            1.0 / (1.0 + (-log_post_odds).exp())
        };

        let (inferred, status) = if total_informative < params.min_informative_markers {
            ("undetermined", "undetermined")
        } else if post_g1 >= 0.95 {
            let st = if reported == groups.group1 {
                "concordant"
            } else if reported == groups.group2 {
                "discordant_swap"
            } else {
                "unassigned"
            };
            (groups.group1.as_str(), st)
        } else if post_g1 <= 0.05 {
            let st = if reported == groups.group2 {
                "concordant"
            } else if reported == groups.group1 {
                "discordant_swap"
            } else {
                "unassigned"
            };
            (groups.group2.as_str(), st)
        } else {
            ("ambiguous", "ambiguous")
        };

        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            sample,
            reported,
            inferred,
            status,
            g1_hits[i],
            g2_hits[i],
            Cg(llr),
            Cg(post_g1)
        )?;
    }
    output.flush()?;

    Ok(SexSystemSummary {
        system,
        pi_g1,
        pi_g2,
        n_g1_markers,
        n_g2_markers,
        n_markers,
    })
}

/// 3-component Directional Empirical Bayes EM over the `(total_g1+1) x (total_g2+1)`
/// presence count table.
fn fit_directional_em(
    dist: &[u64],
    total_g1: u32,
    total_g2: u32,
    n_markers: u64,
    p_linked: f64,
    posterior_threshold: f64,
) -> (f64, f64, Vec<CellInfo>, u64, u64) {
    let rows = (total_g1 + 1) as usize;
    let cols = (total_g2 + 1) as usize;
    let mut cell_table = vec![
        CellInfo {
            direction: 0,
            llr_present: 0.0,
            llr_absent: 0.0,
        };
        rows * cols
    ];
    if n_markers == 0 {
        return (0.0, 0.0, cell_table, 0, 0);
    }

    let n1 = total_g1 as f64;
    let n2 = total_g2 as f64;
    let ln_p = p_linked.ln();
    let ln_1mp = (-p_linked).ln_1p();

    // Precompute component log-likelihoods for every occupied cell:
    // - Null: empirical pooled prevalence p0 = (g1 + g2) / (n1 + n2) (Beta-Binomial(1,1) marginal)
    // - G1-linked: p_g1 = p_linked, p_g2 = 1 - p_linked
    // - G2-linked: p_g1 = 1 - p_linked, p_g2 = p_linked
    let mut occupied: Vec<(usize, u32, u32, u64, f64, f64, f64)> = Vec::new();
    for g1 in 0..=total_g1 {
        for g2 in 0..=total_g2 {
            let idx = g1 as usize * cols + g2 as usize;
            let count = dist[idx];
            if count == 0 || (g1 == 0 && g2 == 0) {
                continue;
            }
            let k1 = g1 as f64;
            let k2 = g2 as f64;
            let a1 = (total_g1 - g1) as f64;
            let a2 = (total_g2 - g2) as f64;

            // Uniform Beta(1,1) marginal under H0 (allows autosomal markers at any MAF!).
            let k_tot = k1 + k2;
            let n_tot = n1 + n2;
            let ll_0 = libm::lgamma(k_tot + 1.0) + libm::lgamma(n_tot - k_tot + 1.0)
                - libm::lgamma(n_tot + 2.0);
            let ll_1 = (k1 + a2) * ln_p + (a1 + k2) * ln_1mp;
            let ll_2 = (a1 + k2) * ln_p + (k1 + a2) * ln_1mp;
            occupied.push((idx, g1, g2, count, ll_0, ll_1, ll_2));
        }
    }

    let mut pi_1 = 0.005_f64;
    let mut pi_2 = 0.005_f64;
    let mut pi_0 = 0.99_f64;
    let inv_m = 1.0 / n_markers as f64;

    for _iter in 0..100 {
        let lp0 = pi_0.max(1e-12).ln();
        let lp1 = pi_1.max(1e-12).ln();
        let lp2 = pi_2.max(1e-12).ln();
        let mut s0 = crate::eft::Sum2::new();
        let mut s1 = crate::eft::Sum2::new();
        let mut s2 = crate::eft::Sum2::new();
        for &(_, _, _, count, ll0, ll1, ll2) in &occupied {
            let a0 = lp0 + ll0;
            let a1 = lp1 + ll1;
            let a2 = lp2 + ll2;
            let m = a0.max(a1).max(a2);
            let e0 = (a0 - m).exp();
            let e1 = (a1 - m).exp();
            let e2 = (a2 - m).exp();
            let z = e0 + e1 + e2;
            let c = count as f64;
            s0.add_prod(c, e0 / z);
            s1.add_prod(c, e1 / z);
            s2.add_prod(c, e2 / z);
        }
        let n_pi0 = (s0.value() * inv_m).clamp(1e-9, 1.0 - 2e-9);
        let n_pi1 = (s1.value() * inv_m).clamp(1e-9, 1.0 - 2e-9);
        let n_pi2 = (s2.value() * inv_m).clamp(1e-9, 1.0 - 2e-9);
        let norm = n_pi0 + n_pi1 + n_pi2;
        let d = (n_pi1 / norm - pi_1).abs() + (n_pi2 / norm - pi_2).abs();
        pi_0 = n_pi0 / norm;
        pi_1 = n_pi1 / norm;
        pi_2 = n_pi2 / norm;
        if d < 1e-8 {
            break;
        }
    }

    let lp0 = pi_0.max(1e-12).ln();
    let lp1 = pi_1.max(1e-12).ln();
    let lp2 = pi_2.max(1e-12).ln();
    let mut n_g1_markers = 0u64;
    let mut n_g2_markers = 0u64;

    for &(idx, g1, g2, count, ll0, ll1, ll2) in &occupied {
        let a0 = lp0 + ll0;
        let a1 = lp1 + ll1;
        let a2 = lp2 + ll2;
        let m = a0.max(a1).max(a2);
        let e0 = (a0 - m).exp();
        let e1 = (a1 - m).exp();
        let e2 = (a2 - m).exp();
        let z = e0 + e1 + e2;
        let post1 = e1 / z;
        let post2 = e2 / z;

        if post1 >= posterior_threshold && g1 as f64 / n1.max(1.0) > g2 as f64 / n2.max(1.0) {
            // Laplace-smoothed prevalence estimates (robust against 1-2 swapped samples!),
            // using exact absent counts `a = total - g` for 1 - p without subtraction cancellation.
            let p1 = (g1 as f64 + 1.0) / (n1 + 2.0);
            let p2 = (g2 as f64 + 1.0) / (n2 + 2.0);
            let q1 = ((total_g1 - g1) as f64 + 1.0) / (n1 + 2.0);
            let q2 = ((total_g2 - g2) as f64 + 1.0) / (n2 + 2.0);
            cell_table[idx] = CellInfo {
                direction: 1,
                llr_present: (p1 / p2).ln(),
                llr_absent: (q1 / q2).ln(),
            };
            n_g1_markers += count;
        } else if post2 >= posterior_threshold && g2 as f64 / n2.max(1.0) > g1 as f64 / n1.max(1.0)
        {
            let p1 = (g1 as f64 + 1.0) / (n1 + 2.0);
            let p2 = (g2 as f64 + 1.0) / (n2 + 2.0);
            let q1 = ((total_g1 - g1) as f64 + 1.0) / (n1 + 2.0);
            let q2 = ((total_g2 - g2) as f64 + 1.0) / (n2 + 2.0);
            cell_table[idx] = CellInfo {
                direction: 2,
                llr_present: (p1 / p2).ln(),
                llr_absent: (q1 / q2).ln(),
            };
            n_g2_markers += count;
        }
    }

    (pi_1, pi_2, cell_table, n_g1_markers, n_g2_markers)
}

fn infer_sex_system(
    group1: &str,
    group2: &str,
    n_g1_markers: u64,
    n_g2_markers: u64,
    min_markers: u64,
) -> String {
    let total = n_g1_markers + n_g2_markers;
    if total < min_markers {
        return "undifferentiated".to_string();
    }
    let is_male = |g: &str| {
        let u = g.to_ascii_uppercase();
        u == "M" || u == "MALE" || u == "MALES"
    };
    let is_female = |g: &str| {
        let u = g.to_ascii_uppercase();
        u == "F" || u == "FEMALE" || u == "FEMALES"
    };

    if n_g1_markers >= 3 * n_g2_markers.max(1) || (n_g1_markers >= min_markers && n_g2_markers == 0)
    {
        if is_male(group1) {
            "XY".to_string()
        } else if is_female(group1) {
            "ZW".to_string()
        } else {
            format!("{group1}-heterogametic")
        }
    } else if n_g2_markers >= 3 * n_g1_markers.max(1)
        || (n_g2_markers >= min_markers && n_g1_markers == 0)
    {
        if is_male(group2) {
            "XY".to_string()
        } else if is_female(group2) {
            "ZW".to_string()
        } else {
            format!("{group2}-heterogametic")
        }
    } else {
        "bidirectional_sex_linked".to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sexcheck_infers_xy_system_and_flags_sex_reversed_individual() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let pop = dir.path().join("popmap.tsv");
        let out = dir.path().join("sexcheck.tsv");

        // 10 males (m0..m9), 10 females (f0..f9).
        // m9 is actually an XX male (sex-reversed / mislabelled: lacks all Y markers!).
        // f9 is actually an XY female (carries all Y markers!).
        let mut pf = std::fs::File::create(&pop).unwrap();
        for i in 0..10 {
            writeln!(pf, "m{i}\tM").unwrap();
        }
        for i in 0..10 {
            writeln!(pf, "f{i}\tF").unwrap();
        }

        let mut tf = std::fs::File::create(&table).unwrap();
        writeln!(tf, "#Number of markers : 115").unwrap();
        write!(tf, "id\tsequence").unwrap();
        for i in 0..10 {
            write!(tf, "\tm{i}").unwrap();
        }
        for i in 0..10 {
            write!(tf, "\tf{i}").unwrap();
        }
        writeln!(tf).unwrap();

        // 100 autosomal markers (present equally in both sexes).
        for m in 0..100 {
            write!(tf, "{m}\tACGTACGT{:04}", m).unwrap();
            for j in 0..20 {
                let d = if (m + j) % 2 == 0 { 10 } else { 0 };
                write!(tf, "\t{d}").unwrap();
            }
            writeln!(tf).unwrap();
        }
        // 15 Y-linked markers: present in m0..m8 AND f9, absent in m9 AND f0..f8!
        for m in 100..115 {
            write!(tf, "{m}\tGGGGTTTT{:04}", m).unwrap();
            for i in 0..10 {
                let d = if i < 9 { 12 } else { 0 }; // m9 is XX!
                write!(tf, "\t{d}").unwrap();
            }
            for i in 0..10 {
                let d = if i == 9 { 12 } else { 0 }; // f9 is XY!
                write!(tf, "\t{d}").unwrap();
            }
            writeln!(tf).unwrap();
        }

        let summary = run(&SexCheckParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            min_depth: 1,
            posterior_threshold: 0.9,
            linked_prevalence: 0.9,
            min_informative_markers: 3,
            group1: "M".to_string(),
            group2: "F".to_string(),
        })
        .expect("sexcheck must succeed");

        assert_eq!(summary.system, "XY");
        assert_eq!(summary.n_g1_markers, 15);
        assert_eq!(summary.n_g2_markers, 0);

        let body = std::fs::read_to_string(&out).unwrap();
        let mut swaps: Vec<String> = Vec::new();
        for line in body.lines().filter(|l| !l.starts_with('#')).skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols[3] == "discordant_swap" {
                swaps.push(format!("{}->{}", cols[0], cols[2]));
            }
        }
        assert_eq!(swaps, vec!["m9->F", "f9->M"], "body:\n{body}");
    }
}
