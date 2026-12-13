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

/// Exact per-individual summary + lossless `u16` depth distribution.
#[derive(Clone)]
struct IndividualDepthStats {
    reads: u64,
    markers: u64,
    retained: u64,
    retained_sum: u64,
    dense: Vec<u64>,
    overflow: BTreeMap<u16, u64>,
}

impl IndividualDepthStats {
    fn new() -> Self {
        Self {
            reads: 0,
            markers: 0,
            retained: 0,
            retained_sum: 0,
            dense: vec![0; DENSE_DEPTH_BUCKETS],
            overflow: BTreeMap::new(),
        }
    }

    #[inline]
    fn record(&mut self, depth: u16, is_retained: bool) {
        if depth > 0 {
            self.markers += 1;
            self.reads += u64::from(depth);
        }
        if is_retained {
            self.retained += 1;
            self.retained_sum += u64::from(depth);
            let idx = depth as usize;
            if idx < DENSE_DEPTH_BUCKETS {
                self.dense[idx] += 1;
            } else {
                *self.overflow.entry(depth).or_insert(0) += 1;
            }
        }
    }

    fn merge_from(&mut self, other: &Self) {
        self.reads += other.reads;
        self.markers += other.markers;
        self.retained += other.retained;
        self.retained_sum += other.retained_sum;
        for (dst, &src) in self.dense.iter_mut().zip(other.dense.iter()) {
            *dst += src;
        }
        for (&depth, &count) in &other.overflow {
            *self.overflow.entry(depth).or_insert(0) += count;
        }
    }

    fn min_depth(&self) -> u16 {
        if let Some(d) = self.dense.iter().position(|&c| c > 0) {
            return d as u16;
        }
        self.overflow.keys().next().copied().unwrap_or(0)
    }

    fn max_depth(&self) -> u16 {
        if let Some(&d) = self.overflow.keys().next_back() {
            return d;
        }
        self.dense
            .iter()
            .rposition(|&c| c > 0)
            .map(|d| d as u16)
            .unwrap_or(0)
    }

    /// Exact mathematical median of the retained depths.
    ///
    /// Matches `stats::find_median` bit-for-bit on both odd and even counts:
    /// ranks `r0 = (n - 1) / 2` and `r1 = n / 2`, returning `(v0 + v1) / 2.0`.
    fn exact_median(&self) -> f64 {
        let n = self.retained;
        if n == 0 {
            return 0.0;
        }
        let rank0 = (n - 1) / 2;
        let rank1 = n / 2;
        let mut v0 = 0u16;
        let mut v1 = 0u16;
        let mut found0 = false;
        let mut cumulative = 0u64;

        for (d, &count) in self.dense.iter().enumerate() {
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

        for (&d, &count) in &self.overflow {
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

    let init = vec![IndividualDepthStats::new(); n_individuals];

    #[cfg(feature = "parallel")]
    let stats_per_ind = source.par_fold_reduce(
        init,
        |acc, marker| {
            let retained = marker.n_individuals >= min_individuals;
            let depths = &marker.individual_depths;
            for (slot, &d) in acc.iter_mut().zip(depths.iter().take(n_individuals)) {
                slot.record(d, retained);
            }
        },
        |mut left, right| {
            for (dst, src) in left.iter_mut().zip(right.iter()) {
                dst.merge_from(src);
            }
            left
        },
    )?;

    #[cfg(not(feature = "parallel"))]
    let stats_per_ind = {
        let mut acc = init;
        source.for_each(|marker| {
            let retained = marker.n_individuals >= min_individuals;
            let depths = &marker.individual_depths;
            for (slot, &d) in acc.iter_mut().zip(depths.iter().take(n_individuals)) {
                slot.record(d, retained);
            }
        })?;
        acc
    };

    if stats_per_ind.iter().any(|s| s.retained == 0) {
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

    for (i, s) in stats_per_ind.iter().enumerate() {
        let individual_name = &header_cols[i + 2];
        let group = popmap.get_group(individual_name).unwrap_or("");
        let min_d = s.min_depth();
        let max_d = s.max_depth();
        let median_d = s.exact_median();
        let avg_d = s.retained_sum.checked_div(s.retained).unwrap_or(0);
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            individual_name, group, s.reads, s.markers, s.retained, min_d, max_d, median_d, avg_d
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
            let mut hist = IndividualDepthStats::new();
            for &d in &data {
                hist.record(d, true);
            }
            assert_eq!(hist.min_depth(), *data.iter().min().unwrap());
            assert_eq!(hist.max_depth(), *data.iter().max().unwrap());
            assert_eq!(
                hist.exact_median().to_bits(),
                stats::find_median(&mut data).to_bits()
            );
        }
    }
}
