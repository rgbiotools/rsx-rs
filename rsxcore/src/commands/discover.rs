// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `discover` command: **unsupervised, popmap-free sex-cluster discovery** via
//! parallel bitset linkage disequilibrium (`popcount(row_i & row_j)`).
//!
//! When phenotypic sex labels are unavailable (juveniles, cryptic species,
//! museum samples, or corrupted sample sheets), sex-linked markers on a
//! non-recombining Y or W haplotype still co-segregate in ~50% of individuals
//! with extreme pairwise linkage disequilibrium (`|phi| -> 1.0`).
//!
//! **HPC Algorithm**:
//! 1. Stream `MarkersTableStream` with **no popmap**, filtering to intermediate-
//!    frequency markers present in `[min_frequency, max_frequency]` of
//!    individuals (default `[0.25, 0.75]`).
//! 2. Retain up to `max_candidates` markers closest to 50% prevalence (bounded
//!    memory & runtime even on 50 GB tables).
//! 3. Build the signed bitset LD graph in parallel using `BitsetRow::count_and`
//!    (2 CPU instructions per 128 individuals!) connecting pairs with
//!    `|phi(i, j)| >= min_phi`.
//! 4. Extract the dominant co-segregating connected component, orient every
//!    marker against the highest-degree hub via signed LD correlation, and
//!    partition all individuals de novo into `GroupA` (putative heterogametic
//!    carriers) and `GroupB` (putative homogametic non-carriers) with per-sample
//!    confidence scores.
//! 5. Write an inferred popmap TSV (`Sample\tInferred_Group\tScore\tConfidence\tCluster_Markers_Present`)
//!    and optionally the discovered sex-linked marker cluster (`--markers-out`).

use crate::bitset::BitsetRow;
use crate::eft::Sum2;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::source::MarkerStream;
use crate::stats::Cg;
use std::collections::VecDeque;
use std::io::Write;
use std::path::Path;

/// Arguments for `discover`.
#[derive(Clone, Debug)]
pub struct DiscoverParams {
    /// Path of the marker depth table (no popmap required!).
    pub markers_table_path: String,
    /// Path of the output TSV containing de novo per-individual group assignments.
    pub output_file_path: String,
    /// Optional path to write the discovered co-segregating sex-linked markers.
    pub markers_output_path: Option<String>,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// Minimum individual presence fraction for candidate markers (default: [`MIN_FREQUENCY`](crate::defaults::discover::MIN_FREQUENCY)).
    pub min_frequency: f32,
    /// Maximum individual presence fraction for candidate markers (default: [`MAX_FREQUENCY`](crate::defaults::discover::MAX_FREQUENCY)).
    pub max_frequency: f32,
    /// Minimum absolute pairwise Phi correlation `|phi|` to link two markers
    /// into the same co-segregation module (default: [`MIN_PHI`](crate::defaults::discover::MIN_PHI)).
    pub min_phi: f64,
    /// Minimum markers required in the dominant module to call a sex partition
    /// (default: [`MIN_CLUSTER_SIZE`](crate::defaults::discover::MIN_CLUSTER_SIZE)).
    pub min_cluster_size: usize,
    /// Maximum candidate markers retained for pairwise bitset LD (default: [`MAX_CANDIDATES`](crate::defaults::discover::MAX_CANDIDATES)).
    pub max_candidates: usize,
}

/// Summary of the discovered de novo sex cluster.
#[derive(Clone, Debug)]
pub struct DiscoverSummary {
    /// Number of candidate intermediate-frequency markers evaluated.
    pub n_candidates: usize,
    /// Number of markers in the dominant co-segregating LD module.
    pub cluster_size: usize,
    /// Mean pairwise `|phi|` among edges inside the dominant module.
    pub mean_abs_phi: f64,
    /// Individuals assigned to `GroupA`.
    pub n_group_a: usize,
    /// Individuals assigned to `GroupB`.
    pub n_group_b: usize,
    /// Mean sample assignment confidence (`|score|`, in `[0, 1]`).
    pub mean_confidence: f64,
}

struct CandidateMarker {
    id: String,
    sequence: String,
    count: u32,
    presence: BitsetRow,
}

/// Run `discover` from file paths in `params`.
pub fn run(params: &DiscoverParams) -> Result<DiscoverSummary, Box<dyn std::error::Error>> {
    let config = ParserConfig {
        store_sequence: true,
        store_depths: false,
        compute_groups: false,
        min_depth: params.min_depth,
    };
    let stream = MarkersTableStream::open(Path::new(&params.markers_table_path), None, config)?;
    run_with_source(&stream, params)
}

/// Run `discover` against an open `MarkerStream`.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    params: &DiscoverParams,
) -> Result<DiscoverSummary, Box<dyn std::error::Error>> {
    let n_ind = source.header().n_individuals as usize;
    if n_ind < 4 {
        return Err("discover requires at least 4 individuals".into());
    }
    let min_c = ((params.min_frequency as f64 * n_ind as f64).ceil() as u32).max(2);
    let max_c = ((params.max_frequency as f64 * n_ind as f64).floor() as u32)
        .min((n_ind as u32).saturating_sub(2));
    if min_c > max_c {
        return Err(
            "discover: min_frequency..max_frequency interval is empty for this cohort size".into(),
        );
    }

    #[cfg(feature = "parallel")]
    let mut candidates: Vec<CandidateMarker> = source.par_filter_map_presence(
        |_presence, n_present| (n_present >= min_c && n_present <= max_c).then_some(n_present),
        |count, marker| CandidateMarker {
            id: marker.id.clone(),
            sequence: marker.sequence.clone(),
            count,
            presence: marker.presence.clone(),
        },
    )?;

    #[cfg(not(feature = "parallel"))]
    let mut candidates: Vec<CandidateMarker> = {
        let mut out = Vec::new();
        source.for_each(|marker| {
            let c = marker.n_individuals;
            if c >= min_c && c <= max_c {
                out.push(CandidateMarker {
                    id: marker.id.clone(),
                    sequence: marker.sequence.clone(),
                    count: c,
                    presence: marker.presence.clone(),
                });
            }
        })?;
        out
    };

    // If more candidates than `max_candidates`, keep those closest to 50% prevalence
    // (tie-broken deterministically by id) so pairwise LD stays fast and bounded.
    let half = n_ind as f64 * 0.5;
    if candidates.len() > params.max_candidates && params.max_candidates > 0 {
        candidates.sort_by(|a, b| {
            let da = (a.count as f64 - half).abs();
            let db = (b.count as f64 - half).abs();
            da.total_cmp(&db).then_with(|| a.id.cmp(&b.id))
        });
        candidates.truncate(params.max_candidates);
    }

    let m = candidates.len();
    let nf = n_ind as f64;
    let min_phi = params.min_phi.clamp(0.1, 0.9999);

    // Precompute denominator factors sqrt(c_i * (n - c_i)) per candidate.
    let denoms: Vec<f64> = candidates
        .iter()
        .map(|c| {
            let cf = c.count as f64;
            (cf * (nf - cf)).sqrt()
        })
        .collect();

    // Parallel bitset pairwise LD graph construction: each marker `i` scans `j > i`.
    let compute_edges_from = |i: usize| -> Vec<(usize, usize, f64)> {
        let mut local = Vec::new();
        let row_i = &candidates[i].presence;
        let ci = candidates[i].count as f64;
        let di = denoms[i];
        if di <= 0.0 {
            return local;
        }
        for j in (i + 1)..m {
            let dj = denoms[j];
            if dj <= 0.0 {
                continue;
            }
            let n11 = row_i.count_and(&candidates[j].presence) as f64;
            let cj = candidates[j].count as f64;
            let phi = (nf * n11 - ci * cj) / (di * dj);
            if phi.abs() >= min_phi {
                local.push((i, j, phi));
            }
        }
        local
    };

    #[cfg(feature = "parallel")]
    let edges: Vec<(usize, usize, f64)> = {
        use rayon::prelude::*;
        (0..m)
            .into_par_iter()
            .flat_map(compute_edges_from)
            .collect()
    };
    #[cfg(not(feature = "parallel"))]
    let edges: Vec<(usize, usize, f64)> = (0..m).flat_map(compute_edges_from).collect();

    // Build adjacency list and extract the largest connected component.
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    for &(u, v, phi) in &edges {
        adj[u].push((v, phi));
        adj[v].push((u, phi));
    }

    let mut visited = vec![false; m];
    let mut best_comp: Vec<usize> = Vec::new();
    let mut queue = VecDeque::new();

    for start in 0..m {
        if visited[start] || adj[start].is_empty() {
            continue;
        }
        visited[start] = true;
        queue.push_back(start);
        let mut comp = Vec::new();
        while let Some(u) = queue.pop_front() {
            comp.push(u);
            for &(v, _) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    queue.push_back(v);
                }
            }
        }
        if comp.len() > best_comp.len() {
            best_comp = comp;
        }
    }

    // Orient markers in the dominant module relative to the highest-degree hub
    // via BFS over signed LD edges (`sign[v] = sign[u] * sign(phi(u, v))`).
    let mut marker_signs: Vec<(usize, i8, f64)> = Vec::new();
    let mut mean_abs_phi = 0.0_f64;

    if best_comp.len() >= params.min_cluster_size
        && let Some(&hub) = best_comp
            .iter()
            .max_by_key(|&&u| (adj[u].len(), std::cmp::Reverse(u)))
    {
        let mut sign_map = vec![0i8; m];
        sign_map[hub] = 1;
        let mut bfs = VecDeque::new();
        bfs.push_back(hub);
        while let Some(u) = bfs.pop_front() {
            let su = sign_map[u];
            for &(v, phi) in &adj[u] {
                if sign_map[v] == 0 {
                    sign_map[v] = if phi >= 0.0 { su } else { -su };
                    bfs.push_back(v);
                }
            }
        }

        // Compute mean |phi| across edges within best_comp.
        let mut in_comp = vec![false; m];
        for &u in &best_comp {
            in_comp[u] = true;
        }
        let mut phi_sum = Sum2::new();
        let mut phi_cnt = 0u64;
        for &(u, v, phi) in &edges {
            if in_comp[u] && in_comp[v] {
                phi_sum.add(phi.abs());
                phi_cnt += 1;
            }
        }
        if phi_cnt > 0 {
            mean_abs_phi = phi_sum.value() / phi_cnt as f64;
        }

        // Compute signed phi of each cluster marker against hub for reporting.
        let hub_row = &candidates[hub].presence;
        let ch = candidates[hub].count as f64;
        let dh = denoms[hub];
        for &u in &best_comp {
            let n11 = hub_row.count_and(&candidates[u].presence) as f64;
            let cu = candidates[u].count as f64;
            let du = denoms[u];
            let phi_hub = if dh > 0.0 && du > 0.0 {
                (nf * n11 - ch * cu) / (dh * du)
            } else {
                0.0
            };
            marker_signs.push((u, sign_map[u], phi_hub));
        }
        marker_signs.sort_unstable_by_key(|&(u, _, _)| u);
    }

    // Score each individual across the oriented sex-cluster markers.
    let k = marker_signs.len();
    let mut scores = vec![0.0_f64; n_ind];
    let mut pos_hits = vec![0u64; n_ind];
    if k > 0 {
        for &(u, sgn, _) in &marker_signs {
            let row = &candidates[u].presence;
            let s = f64::from(sgn);
            for ind in 0..n_ind {
                let present = row.is_set(ind);
                if present && sgn > 0 {
                    pos_hits[ind] += 1;
                }
                scores[ind] += if present { s } else { -s };
            }
        }
        let inv_k = 1.0 / k as f64;
        for sc in &mut scores {
            *sc *= inv_k;
        }
    }

    let mut n_group_a = 0usize;
    let mut n_group_b = 0usize;
    let mut conf_sum = Sum2::new();

    let header_cols = &source.header().columns;
    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-discover;min_depth:{};min_phi:{};n_candidates:{};cluster_size:{};mean_abs_phi:{}",
        params.min_depth,
        Cg(min_phi),
        m,
        k,
        Cg(mean_abs_phi)
    )?;
    writeln!(
        output,
        "Sample\tInferred_Group\tScore\tConfidence\tCluster_Markers_Present"
    )?;

    for i in 0..n_ind {
        let sample = header_cols.get(i + 2).map_or("", String::as_str);
        let sc = scores[i];
        let conf = sc.abs();
        conf_sum.add(conf);
        let grp = if k == 0 {
            "undetermined"
        } else if sc >= 0.0 {
            n_group_a += 1;
            "GroupA"
        } else {
            n_group_b += 1;
            "GroupB"
        };
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}",
            sample,
            grp,
            Cg(sc),
            Cg(conf),
            pos_hits[i]
        )?;
    }
    output.flush()?;

    // Optional marker cluster TSV.
    if let Some(ref markers_out) = params.markers_output_path {
        let mut mf =
            std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(markers_out)?);
        writeln!(
            mf,
            "#source:rsx-discover-markers;cluster_size:{};mean_abs_phi:{}",
            k,
            Cg(mean_abs_phi)
        )?;
        writeln!(mf, "id\tsequence\tN_Present\tSign\tPhi_To_Hub")?;
        for &(u, sgn, phi_hub) in &marker_signs {
            let c = &candidates[u];
            writeln!(
                mf,
                "{}\t{}\t{}\t{}\t{}",
                c.id,
                c.sequence,
                c.count,
                if sgn > 0 { "+" } else { "-" },
                Cg(phi_hub)
            )?;
        }
        mf.flush()?;
    }

    Ok(DiscoverSummary {
        n_candidates: m,
        cluster_size: k,
        mean_abs_phi,
        n_group_a,
        n_group_b,
        mean_confidence: if n_ind > 0 {
            conf_sum.value() / n_ind as f64
        } else {
            0.0
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn discover_recovers_hidden_sex_partition_without_any_popmap() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let out = dir.path().join("discovered_popmap.tsv");
        let mout = dir.path().join("discovered_markers.tsv");

        // 24 unlabelled individuals: true hidden sex = even indices are males (12),
        // odd indices are females (12).
        let mut tf = std::fs::File::create(&table).unwrap();
        writeln!(tf, "#Number of markers : 120").unwrap();
        write!(tf, "id\tsequence").unwrap();
        for i in 0..24 {
            write!(tf, "\tsample_{i:02}").unwrap();
        }
        writeln!(tf).unwrap();

        // 100 independent autosomal markers (pseudo-random 50% presence, low LD).
        let mut rng: u64 = 0xdead_beef_cafe_babe;
        for m in 0..100 {
            write!(tf, "auto_{m}\tACGTACGT{:04}", m).unwrap();
            for _ in 0..24 {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let d = if (rng >> 63) == 1 { 10 } else { 0 };
                write!(tf, "\t{d}").unwrap();
            }
            writeln!(tf).unwrap();
        }

        // 20 co-segregating Y-linked markers (present in even samples, absent in odd,
        // with occasional 1-sample dropout noise so it's realistic!).
        for m in 0..20 {
            write!(tf, "sex_{m}\tTTTTGGGG{:04}", m).unwrap();
            for i in 0..24 {
                let true_y = i % 2 == 0;
                // Add occasional dropout on 1 sample for realism
                let present = if m == i { !true_y } else { true_y };
                write!(tf, "\t{}", if present { 12 } else { 0 }).unwrap();
            }
            writeln!(tf).unwrap();
        }

        let summary = run(&DiscoverParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            markers_output_path: Some(mout.to_str().unwrap().to_string()),
            min_depth: 1,
            min_frequency: 0.25,
            max_frequency: 0.75,
            min_phi: 0.70,
            min_cluster_size: 3,
            max_candidates: 5_000,
        })
        .expect("discover must succeed");

        assert_eq!(summary.cluster_size, 20);
        assert!(
            summary.mean_abs_phi > 0.80,
            "mean_abs_phi={}",
            summary.mean_abs_phi
        );
        assert_eq!(summary.n_group_a, 12);
        assert_eq!(summary.n_group_b, 12);
        assert!(summary.mean_confidence > 0.85);

        // Verify all even samples received the same group label and all odd received the opposite!
        let body = std::fs::read_to_string(&out).unwrap();
        let groups: Vec<&str> = body
            .lines()
            .filter(|l| !l.starts_with('#'))
            .skip(1)
            .map(|l| l.split('\t').nth(1).unwrap())
            .collect();
        assert_eq!(groups.len(), 24);
        let even_grp = groups[0];
        let odd_grp = groups[1];
        assert_ne!(even_grp, odd_grp);
        for (i, &g) in groups.iter().enumerate() {
            let expected = if i % 2 == 0 { even_grp } else { odd_grp };
            assert_eq!(g, expected, "sample {i} misclassified:\n{body}");
        }

        // Verify markers output contains all 20 sex_* markers!
        let mbody = std::fs::read_to_string(&mout).unwrap();
        let n_sex_out = mbody.lines().filter(|l| l.starts_with("sex_")).count();
        assert_eq!(n_sex_out, 20, "markers out:\n{mbody}");
    }
}
