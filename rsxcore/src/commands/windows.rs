// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `windows` command: genomic sliding-window sex-determining region (SDR)
//! scanner with **Cauchy Combination Test (ACAT)**, Fisher's combined p-value,
//! summed `log10(Bayes_Factor)`, and **Kadane's maximum-subarray** peak SDR
//! boundary detector.
//!
//! Consumes mapped marker tables produced by `rsx map` (columns `Contig`,
//! `Position`, `Length`, `Marker_id`, `Bias`, `P`, optional `Bayes_Factor`).
//! Uses a two-pointer `O(M)` sliding window per contig (parallelized across
//! contigs via Rayon) and applies Benjamini–Hochberg FDR across all windows.

use crate::stats::{self, Cg};
use indexmap::IndexMap;
use rgsafemath_core::log10_certified;
use std::io::{BufRead, Write};
use std::path::Path;

/// Arguments for `windows`.
#[derive(Clone, Debug)]
pub struct WindowsParams {
    /// Path of the mapped markers TSV (output of `rsx map`).
    pub mapped_table_path: String,
    /// Path of the sliding-window TSV output file to write.
    pub output_file_path: String,
    /// Sliding window width in base pairs (default: [`WINDOW_SIZE`](crate::defaults::windows::WINDOW_SIZE)).
    pub window_size: u64,
    /// Sliding window step size in base pairs (default: [`STEP_SIZE`](crate::defaults::windows::STEP_SIZE)).
    pub step_size: u64,
    /// Minimum markers required inside a window to emit/test it (default: [`MIN_MARKERS`](crate::defaults::windows::MIN_MARKERS)).
    pub min_markers: usize,
    /// Baseline `-log10(p)` subtracted per marker during Kadane peak SDR
    /// boundary detection (default: [`KADANE_BASELINE`](crate::defaults::windows::KADANE_BASELINE)).
    pub kadane_baseline: f64,
    /// BH FDR q-value threshold on ACAT p-values for marking windows `Signif=True`.
    pub q_threshold: f64,
}

#[derive(Clone, Debug)]
struct MappedMarker {
    pos: u64,
    bias: f64,
    p: f64,
    log10_bf: f64,
}

/// Peak SDR interval detected on a contig by Kadane's algorithm.
#[derive(Clone, Debug)]
pub struct SdrPeak {
    /// Contig name.
    pub contig: String,
    /// Start bp coordinate of the peak SDR interval.
    pub start_bp: u64,
    /// End bp coordinate of the peak SDR interval.
    pub end_bp: u64,
    /// Number of markers spanning `[start_bp, end_bp]`.
    pub n_markers: usize,
    /// Peak Kadane cumulative excess score.
    pub kadane_score: f64,
    /// Minimum single-marker p-value inside the peak.
    pub min_p: f64,
    /// ACAT combined p-value across all markers inside the peak.
    pub acat_p: f64,
}

struct WindowRow {
    contig: String,
    start: u64,
    end: u64,
    n_markers: usize,
    mean_abs_bias: f64,
    max_abs_bias: f64,
    min_p: f64,
    acat_p: f64,
    fisher_stat: f64,
    fisher_p: f64,
    sum_log10_bf: f64,
}

/// Run `windows` from file paths in `params`.
pub fn run(params: &WindowsParams) -> Result<Vec<SdrPeak>, Box<dyn std::error::Error>> {
    if params.window_size == 0 || params.step_size == 0 {
        return Err("windows: window_size and step_size must be > 0".into());
    }

    let file = std::fs::File::open(Path::new(&params.mapped_table_path))?;
    let reader = std::io::BufReader::with_capacity(1 << 20, file);

    let mut header_seen = false;
    let mut idx_contig = 0usize;
    let mut idx_pos = 1usize;
    let mut idx_len: Option<usize> = Some(2);
    let mut idx_bias: Option<usize> = Some(4);
    let mut idx_p = 5usize;
    let mut idx_bf: Option<usize> = None;

    let mut contig_markers: IndexMap<String, (u64, Vec<MappedMarker>)> = IndexMap::new();

    for line in reader.lines() {
        let line = line?;
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if !header_seen {
            header_seen = true;
            idx_contig = cols
                .iter()
                .position(|&c| c.eq_ignore_ascii_case("contig"))
                .ok_or("windows: input TSV missing 'Contig' column")?;
            idx_pos = cols
                .iter()
                .position(|&c| c.eq_ignore_ascii_case("position") || c.eq_ignore_ascii_case("pos"))
                .ok_or("windows: input TSV missing 'Position' column")?;
            idx_p = cols
                .iter()
                .position(|&c| c.eq_ignore_ascii_case("p") || c.eq_ignore_ascii_case("p_value"))
                .ok_or("windows: input TSV missing 'P' column")?;
            idx_len = cols.iter().position(|&c| c.eq_ignore_ascii_case("length"));
            idx_bias = cols.iter().position(|&c| c.eq_ignore_ascii_case("bias"));
            idx_bf = cols
                .iter()
                .position(|&c| c.eq_ignore_ascii_case("bayes_factor"));
            continue;
        }

        let Some(&contig) = cols.get(idx_contig) else {
            continue;
        };
        let pos: u64 = match cols.get(idx_pos).and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let p: f64 = match cols.get(idx_p).and_then(|s| s.parse::<f64>().ok()) {
            Some(v) if v.is_finite() && (0.0..=1.0).contains(&v) => v,
            _ => continue,
        };
        let length: u64 = idx_len
            .and_then(|i| cols.get(i))
            .and_then(|s| s.parse().ok())
            .unwrap_or(0);
        let bias: f64 = idx_bias
            .and_then(|i| cols.get(i))
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|v| v.is_finite())
            .unwrap_or(0.0);
        let log10_bf: f64 = idx_bf
            .and_then(|i| cols.get(i))
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v > 0.0)
            .map_or(0.0, log10_certified);

        let entry = contig_markers
            .entry(contig.to_string())
            .or_insert_with(|| (length, Vec::new()));
        if length > entry.0 {
            entry.0 = length;
        }
        entry.1.push(MappedMarker {
            pos,
            bias,
            p,
            log10_bf,
        });
    }

    let contig_vec: Vec<(String, u64, Vec<MappedMarker>)> = contig_markers
        .into_iter()
        .map(|(name, (len, mut ms))| {
            ms.sort_unstable_by_key(|m| m.pos);
            let max_pos = ms.last().map_or(0, |m| m.pos);
            (name, len.max(max_pos + 1), ms)
        })
        .collect();

    let scan_contig = |(contig, contig_len, markers): &(String, u64, Vec<MappedMarker>)| -> (Vec<WindowRow>, Option<SdrPeak>) {
        let mut win_rows = Vec::new();
        if markers.is_empty() {
            return (win_rows, None);
        }

        // Two-pointer O(M + W) sliding window across sorted marker coordinates.
        let mut left = 0usize;
        let mut right = 0usize;
        let mut start = 0u64;
        let mut p_buf: Vec<f64> = Vec::with_capacity(64);

        while start < *contig_len {
            let end = start.saturating_add(params.window_size).min(*contig_len);
            while left < markers.len() && markers[left].pos < start {
                left += 1;
            }
            if right < left {
                right = left;
            }
            while right < markers.len() && markers[right].pos < end {
                right += 1;
            }
            let count = right - left;
            if count >= params.min_markers {
                p_buf.clear();
                let mut sum_abs_bias = crate::eft::Sum2::new();
                let mut max_abs_bias = 0.0_f64;
                let mut min_p = 1.0_f64;
                let mut sum_log10_bf = crate::eft::Sum2::new();
                for m in &markers[left..right] {
                    p_buf.push(m.p);
                    let ab = m.bias.abs();
                    sum_abs_bias.add(ab);
                    if ab > max_abs_bias {
                        max_abs_bias = ab;
                    }
                    if m.p < min_p {
                        min_p = m.p;
                    }
                    sum_log10_bf.add(m.log10_bf);
                }
                let acat_p = stats::cauchy_combination_p(&p_buf, None);
                let (fisher_stat, fisher_p) = stats::fisher_combined_p(&p_buf);
                win_rows.push(WindowRow {
                    contig: contig.clone(),
                    start,
                    end,
                    n_markers: count,
                    mean_abs_bias: sum_abs_bias.value() / count as f64,
                    max_abs_bias,
                    min_p,
                    acat_p,
                    fisher_stat,
                    fisher_p,
                    sum_log10_bf: sum_log10_bf.value(),
                });
            }
            if end >= *contig_len {
                break;
            }
            start = start.saturating_add(params.step_size);
        }

        // Kadane's O(M) maximum-subarray peak SDR interval detector.
        let peak = kadane_peak_sdr(contig, markers, params.kadane_baseline);
        (win_rows, peak)
    };

    #[cfg(feature = "parallel")]
    let per_contig: Vec<(Vec<WindowRow>, Option<SdrPeak>)> = {
        use rayon::prelude::*;
        contig_vec.par_iter().map(scan_contig).collect()
    };
    #[cfg(not(feature = "parallel"))]
    let per_contig: Vec<(Vec<WindowRow>, Option<SdrPeak>)> =
        contig_vec.iter().map(scan_contig).collect();

    let mut all_windows: Vec<WindowRow> = Vec::new();
    let mut peaks: Vec<SdrPeak> = Vec::new();
    for (mut ws, pk) in per_contig {
        all_windows.append(&mut ws);
        if let Some(p) = pk {
            peaks.push(p);
        }
    }
    peaks.sort_by(|a, b| b.kadane_score.total_cmp(&a.kadane_score));

    let acat_ps: Vec<f64> = all_windows.iter().map(|w| w.acat_p).collect();
    let fisher_ps: Vec<f64> = all_windows.iter().map(|w| w.fisher_p).collect();
    let acat_qs = stats::benjamini_hochberg(&acat_ps);
    let fisher_qs = stats::benjamini_hochberg(&fisher_ps);

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-windows;window_size:{};step_size:{};min_markers:{};kadane_baseline:{};q_threshold:{};n_windows:{}",
        params.window_size,
        params.step_size,
        params.min_markers,
        Cg(params.kadane_baseline),
        Cg(params.q_threshold),
        all_windows.len()
    )?;
    for pk in peaks.iter().take(10) {
        writeln!(
            output,
            "#sdr_peak:contig={};start={};end={};n_markers={};kadane_score={};min_p={};acat_p={}",
            pk.contig,
            pk.start_bp,
            pk.end_bp,
            pk.n_markers,
            Cg(pk.kadane_score),
            Cg(pk.min_p),
            Cg(pk.acat_p)
        )?;
    }
    writeln!(
        output,
        "Contig\tStart\tEnd\tN_Markers\tMean_Abs_Bias\tMax_Abs_Bias\tMin_P\tACAT_P\tACAT_Q\tFisher_Stat\tFisher_P\tFisher_Q\tSum_Log10BF\tSignif"
    )?;

    for ((w, &aq), &fq) in all_windows.iter().zip(acat_qs.iter()).zip(fisher_qs.iter()) {
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            w.contig,
            w.start,
            w.end,
            w.n_markers,
            Cg(w.mean_abs_bias),
            Cg(w.max_abs_bias),
            Cg(w.min_p),
            Cg(w.acat_p),
            Cg(aq),
            Cg(w.fisher_stat),
            Cg(w.fisher_p),
            Cg(fq),
            Cg(w.sum_log10_bf),
            if aq < params.q_threshold {
                "True"
            } else {
                "False"
            }
        )?;
    }
    output.flush()?;
    Ok(peaks)
}

/// Kadane's `O(M)` maximum-subarray detector on excess marker evidence
/// `score_i = -log10(p_i) - baseline`.
fn kadane_peak_sdr(contig: &str, markers: &[MappedMarker], baseline: f64) -> Option<SdrPeak> {
    let mut best_sum = 0.0_f64;
    let mut best_l = 0usize;
    let mut best_r = 0usize;
    let mut cur_sum = crate::eft::Sum2::new();
    let mut cur_l = 0usize;

    for (i, m) in markers.iter().enumerate() {
        let s = -log10_certified(m.p.clamp(1e-300, 1.0)) - baseline;
        if cur_sum.value() > 0.0 {
            cur_sum.add(s);
        } else {
            cur_sum = crate::eft::Sum2::from_value(s);
            cur_l = i;
        }
        let cur_val = cur_sum.value();
        if cur_val > best_sum {
            best_sum = cur_val;
            best_l = cur_l;
            best_r = i;
        }
    }

    if best_sum <= 0.0 {
        return None;
    }
    let slice = &markers[best_l..=best_r];
    let ps: Vec<f64> = slice.iter().map(|m| m.p).collect();
    let min_p = ps.iter().copied().fold(1.0_f64, f64::min);
    let acat_p = stats::cauchy_combination_p(&ps, None);
    Some(SdrPeak {
        contig: contig.to_string(),
        start_bp: slice[0].pos,
        end_bp: slice[slice.len() - 1].pos,
        n_markers: slice.len(),
        kadane_score: best_sum,
        min_p,
        acat_p,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn windows_pinpoints_sdr_with_acat_and_kadane() {
        let dir = tempfile::tempdir().unwrap();
        let mapped = dir.path().join("mapped.tsv");
        let out = dir.path().join("windows.tsv");

        let mut f = std::fs::File::create(&mapped).unwrap();
        writeln!(
            f,
            "Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif\tBayes_Factor\tPosterior_SexLinked"
        )
        .unwrap();

        // chr1: 2 Mb autosome, all noise p ~ 0.5
        for i in 0..40 {
            let pos = i * 50_000 + 10_000;
            writeln!(
                f,
                "chr1\t{pos}\t2000000\tm1_{i}\t0.02\t0.5\t1.0\tFalse\t0.5\t0.001"
            )
            .unwrap();
        }
        // chrX: 2 Mb sex chromosome with a localized SDR from 800,000 to 1,100,000 bp
        // containing 12 moderately significant markers (each p = 1e-4, BF = 500).
        for i in 0..40 {
            let pos = i * 50_000 + 10_000;
            let in_sdr = (800_000..=1_100_000).contains(&pos);
            let (bias, p, bf) = if in_sdr {
                (0.85, 1e-5, 500.0)
            } else {
                (0.03, 0.45, 0.6)
            };
            writeln!(
                f,
                "chrX\t{pos}\t2000000\tmx_{i}\t{bias}\t{p}\t0.01\tFalse\t{bf}\t0.95"
            )
            .unwrap();
        }

        let peaks = run(&WindowsParams {
            mapped_table_path: mapped.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            window_size: 400_000,
            step_size: 100_000,
            min_markers: 3,
            kadane_baseline: 2.0,
            q_threshold: 0.01,
        })
        .expect("windows must succeed");

        assert_eq!(
            peaks.len(),
            1,
            "only chrX should have a positive Kadane SDR peak"
        );
        assert_eq!(peaks[0].contig, "chrX");
        assert_eq!(peaks[0].start_bp, 810_000);
        assert_eq!(peaks[0].end_bp, 1_060_000);
        assert!(peaks[0].acat_p < 1e-4);

        let body = std::fs::read_to_string(&out).unwrap();
        let signif_chr1 = body
            .lines()
            .filter(|l| l.starts_with("chr1\t") && l.ends_with("\tTrue"))
            .count();
        let signif_chrx = body
            .lines()
            .filter(|l| l.starts_with("chrX\t") && l.ends_with("\tTrue"))
            .count();
        assert_eq!(
            signif_chr1, 0,
            "autosome must have 0 significant windows:\n{body}"
        );
        assert!(
            signif_chrx >= 1,
            "chrX SDR windows must be significant:\n{body}"
        );
    }
}
