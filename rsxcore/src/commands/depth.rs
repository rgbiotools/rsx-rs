// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `depth` command: compute retained read statistics per individual.
//!
//! Computes exact per-individual read, marker, min, max, average, and
//! mathematical median depths in a single bounded-memory pass using a
//! two-tier exact `u16` histogram (`O(n_individuals)` RAM, zero temp files).
//!
//! The `streaming` flag is retained for CLI and run-profile compatibility;
//! both paths use the same exact single-pass bounded-memory histogram.

use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::Popmap;
use crate::source::MarkerStream;
use std::collections::BTreeMap;
use std::io::Write;
use std::path::Path;

/// Dense bin cutoff for the two-tier exact depth histogram.
///
/// Almost all RAD-seq marker depths fall in `0..512`, keeping per-individual
/// hot histogram state at 4 KiB (L1/L2-resident for typical cohorts), while
/// any depth `>= 512` is recorded losslessly in `overflow`.
const DENSE_DEPTH_BUCKETS: usize = 512;

/// Arguments for `depth`.
pub struct DepthParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the file to write.
    pub output_file_path: String,
    /// Fraction of individuals that must carry a marker before it is retained.
    pub min_frequency: f32,
    /// Retained for CLI/profile compatibility; exact O(n_individuals) streaming
    /// histogram accumulation is always used.
    pub streaming: bool,
}

/// Flat contiguous multi-individual depth accumulator.
///
/// Stores all `n_individuals * DENSE_DEPTH_BUCKETS` dense histogram bins in a
/// single contiguous allocation (zero per-individual heap indirection).
#[derive(Clone)]
struct FlatDepthAccumulator {
    n_individuals: usize,
    reads: Vec<u64>,
    markers: Vec<u64>,
    retained: Vec<u64>,
    retained_sum: Vec<u64>,
    dense: Vec<u64>,
    overflow: Vec<BTreeMap<u16, u64>>,
}

impl FlatDepthAccumulator {
    fn new(n_individuals: usize) -> Self {
        Self {
            n_individuals,
            reads: vec![0; n_individuals],
            markers: vec![0; n_individuals],
            retained: vec![0; n_individuals],
            retained_sum: vec![0; n_individuals],
            dense: vec![0; n_individuals * DENSE_DEPTH_BUCKETS],
            overflow: vec![BTreeMap::new(); n_individuals],
        }
    }

    #[inline]
    fn record_row(&mut self, depths: &[u16], is_retained: bool) {
        let n = self.n_individuals.min(depths.len());
        let reads = &mut self.reads[..n];
        let markers = &mut self.markers[..n];
        if is_retained {
            let retained = &mut self.retained[..n];
            let retained_sum = &mut self.retained_sum[..n];
            for i in 0..n {
                let d = depths[i];
                if d > 0 {
                    markers[i] += 1;
                    reads[i] += u64::from(d);
                }
                retained[i] += 1;
                retained_sum[i] += u64::from(d);
                let idx = d as usize;
                if idx < DENSE_DEPTH_BUCKETS {
                    self.dense[i * DENSE_DEPTH_BUCKETS + idx] += 1;
                } else {
                    *self.overflow[i].entry(d).or_insert(0) += 1;
                }
            }
        } else {
            for i in 0..n {
                let d = depths[i];
                if d > 0 {
                    markers[i] += 1;
                    reads[i] += u64::from(d);
                }
            }
        }
    }

    #[cfg(feature = "parallel")]
    fn merge_from(&mut self, other: &Self) {
        for (a, &b) in self.reads.iter_mut().zip(other.reads.iter()) {
            *a += b;
        }
        for (a, &b) in self.markers.iter_mut().zip(other.markers.iter()) {
            *a += b;
        }
        for (a, &b) in self.retained.iter_mut().zip(other.retained.iter()) {
            *a += b;
        }
        for (a, &b) in self.retained_sum.iter_mut().zip(other.retained_sum.iter()) {
            *a += b;
        }
        for (a, &b) in self.dense.iter_mut().zip(other.dense.iter()) {
            *a += b;
        }
        for (dst, src) in self.overflow.iter_mut().zip(other.overflow.iter()) {
            for (&d, &count) in src {
                *dst.entry(d).or_insert(0) += count;
            }
        }
    }

    #[inline]
    fn dense_slice(&self, i: usize) -> &[u64] {
        let base = i * DENSE_DEPTH_BUCKETS;
        &self.dense[base..base + DENSE_DEPTH_BUCKETS]
    }

    fn min_depth(&self, i: usize) -> u16 {
        if let Some(d) = self.dense_slice(i).iter().position(|&c| c > 0) {
            return d as u16;
        }
        self.overflow[i].keys().next().copied().unwrap_or(0)
    }

    fn max_depth(&self, i: usize) -> u16 {
        if let Some(&d) = self.overflow[i].keys().next_back() {
            return d;
        }
        self.dense_slice(i)
            .iter()
            .rposition(|&c| c > 0)
            .map(|d| d as u16)
            .unwrap_or(0)
    }

    /// Exact mathematical median of retained depths for individual `i`.
    ///
    /// Matches `stats::find_median` bit-for-bit on both odd and even counts:
    /// ranks `r0 = (n - 1) / 2` and `r1 = n / 2`, returning `(v0 + v1) / 2.0`.
    fn exact_median(&self, i: usize) -> f64 {
        let n = self.retained[i];
        if n == 0 {
            return 0.0;
        }
        let rank0 = (n - 1) / 2;
        let rank1 = n / 2;
        let mut v0 = 0u16;
        let mut v1 = 0u16;
        let mut found0 = false;
        let mut cumulative = 0u64;

        for (d, &count) in self.dense_slice(i).iter().enumerate() {
            if count == 0 {
                continue;
            }
            cumulative += count;
            if !found0 && cumulative > rank0 {
                v0 = d as u16;
                found0 = true;
            }
            if cumulative > rank1 {
                v1 = d as u16;
                return (f64::from(v0) + f64::from(v1)) / 2.0;
            }
        }

        for (&d, &count) in &self.overflow[i] {
            if count == 0 {
                continue;
            }
            cumulative += count;
            if !found0 && cumulative > rank0 {
                v0 = d;
                found0 = true;
            }
            if cumulative > rank1 {
                v1 = d;
                return (f64::from(v0) + f64::from(v1)) / 2.0;
            }
        }

        (f64::from(v0) + f64::from(v1)) / 2.0
    }
}

/// Run the command from the paths in `params`.
pub fn run(params: &DepthParams) -> Result<(), Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;
    let config = ParserConfig {
        store_sequence: false,
        store_depths: true,
        compute_groups: false,
        min_depth: 1,
    };
    let stream = MarkersTableStream::open(table_path, Some(&popmap), config)?;
    run_with_source(&stream, &popmap, params)
}

/// Run the command against an open marker stream.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    params: &DepthParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let n_individuals = source.header().n_individuals as usize;
    let min_individuals = (params.min_frequency * source.header().n_individuals as f32) as u32;

    let init = FlatDepthAccumulator::new(n_individuals);

    #[cfg(feature = "parallel")]
    let stats_per_ind = source.par_fold_reduce(
        init,
        |acc, marker| {
            let retained = marker.n_individuals >= min_individuals;
            acc.record_row(&marker.individual_depths, retained);
        },
        |mut left, right| {
            left.merge_from(&right);
            left
        },
    )?;

    #[cfg(not(feature = "parallel"))]
    let stats_per_ind = {
        let mut acc = init;
        source.for_each(|marker| {
            let retained = marker.n_individuals >= min_individuals;
            acc.record_row(&marker.individual_depths, retained);
        })?;
        acc
    };

    if stats_per_ind.retained.contains(&0) {
        return Err(format!(
            "No markers were present in at least {}% of all individuals ({}/{} individuals)",
            (params.min_frequency * 100.0) as u32,
            min_individuals,
            n_individuals
        )
        .into());
    }

    let header_cols = &source.header().columns;
    let mut output = std::io::BufWriter::new(std::fs::File::create(&params.output_file_path)?);
    writeln!(
        output,
        "Sample\tGroup\tReads\tMarkers\tRetained\tMin_depth\tMax_depth\tMedian_depth\tAverage_depth"
    )?;

    for i in 0..n_individuals {
        let individual_name = &header_cols[i + 2];
        let group = popmap.get_group(individual_name).unwrap_or("");
        let min_d = stats_per_ind.min_depth(i);
        let max_d = stats_per_ind.max_depth(i);
        let median_d = stats_per_ind.exact_median(i);
        let retained = stats_per_ind.retained[i];
        let avg_d = stats_per_ind.retained_sum[i]
            .checked_div(retained)
            .unwrap_or(0);
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            individual_name,
            group,
            stats_per_ind.reads[i],
            stats_per_ind.markers[i],
            retained,
            min_d,
            max_d,
            median_d,
            avg_d
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats;

    #[test]
    fn two_tier_histogram_matches_find_median_including_overflow_depths() {
        let samples: Vec<Vec<u16>> = vec![
            vec![0, 0, 0, 5, 10],
            vec![0, 511, 512, 65535],
            vec![1000, 2000, 3000, 4000, 5000],
            vec![0, 1, 2, 512, 512, 65535],
            vec![42],
        ];
        for mut data in samples {
            let mut hist = FlatDepthAccumulator::new(1);
            for &d in &data {
                hist.record_row(&[d], true);
            }
            assert_eq!(hist.min_depth(0), *data.iter().min().unwrap());
            assert_eq!(hist.max_depth(0), *data.iter().max().unwrap());
            assert_eq!(
                hist.exact_median(0).to_bits(),
                stats::find_median(&mut data).to_bits()
            );
        }
    }
}
