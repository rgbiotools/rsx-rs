// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `pca` command: streaming PCA of the depth matrix.

use crate::compute_backend::GramTotals;
use crate::eft::{Sum2, sum_of};
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::source::MarkerStream;
use std::io::Write;
use std::path::Path;

/// Arguments for `pca`.
pub struct PcaParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Directory created for the PCA tables.
    pub output_dir: String,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// How many components to return. `None` means all of them.
    pub n_components: Option<usize>,
    /// Where the Gram accumulation runs.
    pub backend: crate::compute_backend::PValueBackend,
}

/// Internal result of the core PCA computation. Shared by the file-based
/// writer, the in-memory Arrow path, and downstream covariate-adjusted commands
/// such as `assoc`.
pub(crate) struct ComputedPca {
    pub(crate) eigenvalues: Vec<f64>,
    pub(crate) eigenvectors: Vec<f64>,
    pub(crate) sorted_indices: Vec<usize>,
    pub(crate) n_markers: u64,
    pub(crate) n_individuals: usize,
    pub(crate) n_components: usize,
    pub(crate) total_variance: f64,
    pub(crate) individual_names: Vec<String>,
}

/// Core streaming PCA against the on-disk TSV.
fn compute_pca(
    markers_table_path: &str,
    min_depth: u16,
    n_components: Option<usize>,
    backend: crate::compute_backend::PValueBackend,
) -> Result<ComputedPca, Box<dyn std::error::Error>> {
    let table_path = Path::new(markers_table_path);
    let config = ParserConfig {
        store_sequence: false,
        store_depths: true,
        compute_groups: false,
        min_depth,
    };
    let stream = MarkersTableStream::open(table_path, None, config)?;
    compute_pca_with_source(&stream, n_components, backend)
}

/// Core streaming PCA against any `MarkerStream`.
///
/// Builds the centered Gram as a **streaming contraction** \(G = X_c^\mathrm{T} X_c\):
/// one pass accumulates uncentered \(X^\mathrm{T} X\) (upper triangle) and the
/// column sums \(s\) of the \(m\) markers, then applies
/// \(G \leftarrow X^\mathrm{T} X - s s^\mathrm{T} / m\).
pub(crate) fn compute_pca_with_source<S: MarkerStream>(
    source: &S,
    n_components: Option<usize>,
    backend: crate::compute_backend::PValueBackend,
) -> Result<ComputedPca, Box<dyn std::error::Error>> {
    let n = source.header().n_individuals as usize;

    log::info!(
        "PCA: streaming {} individuals, building {}x{} Gram (streaming contraction)",
        n,
        n,
        n
    );

    let (mut gram, sums, n_markers) = accumulate_gram_streaming(source, n, backend)?;

    if n_markers == 0 {
        return Err("No markers found".into());
    }

    log::info!("PCA: {} markers streamed, centering Gram matrix", n_markers);

    // The products of depths and the column sums are whole numbers, and the
    // difference of the two products is formed without loss before it is rounded.
    let markers = n_markers as f64;
    for i in 0..n {
        for j in i..n {
            let mut centered = Sum2::new();
            centered.add_prod(markers, gram[i * n + j]);
            centered.add_prod(-sums[i], sums[j]);
            let value = centered.value() / markers;
            gram[i * n + j] = value;
            gram[j * n + i] = value;
        }
    }

    log::info!("PCA: eigendecomposing {}x{} matrix", n, n);
    let (eigenvalues, eigenvectors) = jacobi_eigen(&mut gram, n);

    let mut indices: Vec<usize> = (0..n).collect();
    indices.sort_by(|&a, &b| eigenvalues[b].total_cmp(&eigenvalues[a]));

    let r = n_components.unwrap_or(n).min(n);
    let total_var = sum_of(eigenvalues.iter().copied().filter(|&v| v > 0.0));

    let header_cols = &source.header().columns;
    let individual_names: Vec<String> = (0..n)
        .map(|i| {
            if i + 2 < header_cols.len() {
                header_cols[i + 2].clone()
            } else {
                format!("ind{}", i + 1)
            }
        })
        .collect();

    Ok(ComputedPca {
        eigenvalues,
        eigenvectors,
        sorted_indices: indices,
        n_markers,
        n_individuals: n,
        n_components: r,
        total_variance: total_var,
        individual_names,
    })
}

/// Streaming contraction pass: uncentered Gram upper triangle + column sums.
///
/// This is the pass over the markers that [`run`] makes for `n` individuals. On the CPU it
/// adds integers, skips the zeros of sparse rows and shares the markers among the threads.
pub fn accumulate_gram_streaming<S: MarkerStream>(
    source: &S,
    n: usize,
    backend: crate::compute_backend::PValueBackend,
) -> Result<GramTotals, Box<dyn std::error::Error>> {
    if backend == crate::compute_backend::PValueBackend::Cpu
        && let Some(exact) = accumulate_gram_cpu_exact(source, n)?
    {
        return Ok(exact);
    }
    let mut accumulator = crate::compute_backend::GramAccumulator::new(backend, n)?;
    let mut push_err: Option<Box<dyn std::error::Error>> = None;
    source.for_each(|marker| {
        if marker.n_individuals == 0 || push_err.is_some() {
            return;
        }
        if let Err(error) = accumulator.push(&marker.individual_depths) {
            push_err = Some(error);
        }
    })?;
    if let Some(error) = push_err {
        return Err(error);
    }
    accumulator.finish()
}

/// Parallel `u64` Gram. Returns `None` when a sum would overflow `u64` or would
/// not be an exact `f64`, so the caller repeats the scan with incremental f64
/// and the formatted PCA files stay byte-identical.
fn accumulate_gram_cpu_exact<S: MarkerStream>(
    source: &S,
    n: usize,
) -> Result<Option<GramTotals>, Box<dyn std::error::Error>> {
    let acc = ExactGram::zeros(n);
    #[cfg(feature = "parallel")]
    let mut acc = source.par_fold_reduce(acc, ExactGram::fold, ExactGram::reduce)?;
    #[cfg(not(feature = "parallel"))]
    let mut acc = {
        let mut acc = acc;
        source.for_each(|marker| ExactGram::fold(&mut acc, marker))?;
        acc
    };
    acc.flush_tile();
    if !acc.exact_as_f64() {
        return Ok(None);
    }
    Ok(Some((
        acc.gram.iter().map(|&value| value as f64).collect(),
        acc.mean.iter().map(|&value| value as f64).collect(),
        acc.markers,
    )))
}

/// Upper marker bound where `markers * (u16::MAX as u64)^2 < u64::MAX`,
/// proving no `u64` Gram or mean addition can overflow without per-element checks.
const MAX_SAFE_EXACT_MARKERS: u64 = 4_000_000_000;

/// Dense-row tile height for L1-resident blocked symmetric rank-k (`u64` SYRK).
const GRAM_TILE_ROWS: usize = 32;

#[derive(Clone)]
struct ExactGram {
    gram: Vec<u64>,
    mean: Vec<u64>,
    nz: Vec<(usize, u64)>,
    tile: Vec<u16>,
    tile_len: usize,
    markers: u64,
    overflowed: bool,
    individuals: usize,
}

impl ExactGram {
    fn zeros(individuals: usize) -> Self {
        Self {
            gram: vec![0; individuals * individuals],
            mean: vec![0; individuals],
            nz: Vec::with_capacity(individuals),
            tile: vec![0; GRAM_TILE_ROWS * individuals],
            tile_len: 0,
            markers: 0,
            overflowed: false,
            individuals,
        }
    }

    /// Flush buffered dense rows into `self.gram` using a 4-row unrolled
    /// L1-resident symmetric rank-k (`u64` SYRK) kernel.
    ///
    /// Reduces Gram read-modify-write traffic by 4x compared to per-row rank-1
    /// updates while preserving exact integer arithmetic.
    fn flush_tile(&mut self) {
        let rows = self.tile_len;
        if rows == 0 {
            return;
        }
        let n = self.individuals;
        let mut r = 0usize;
        while r + 4 <= rows {
            let r0 = &self.tile[r * n..(r + 1) * n];
            let r1 = &self.tile[(r + 1) * n..(r + 2) * n];
            let r2 = &self.tile[(r + 2) * n..(r + 3) * n];
            let r3 = &self.tile[(r + 3) * n..(r + 4) * n];
            for i in 0..n {
                let x0 = u64::from(r0[i]);
                let x1 = u64::from(r1[i]);
                let x2 = u64::from(r2[i]);
                let x3 = u64::from(r3[i]);
                if (x0 | x1 | x2 | x3) == 0 {
                    continue;
                }
                let base = i * n;
                let gram_row = &mut self.gram[base + i..base + n];
                let s0 = &r0[i..n];
                let s1 = &r1[i..n];
                let s2 = &r2[i..n];
                let s3 = &r3[i..n];
                for j in 0..(n - i) {
                    gram_row[j] += x0 * u64::from(s0[j])
                        + x1 * u64::from(s1[j])
                        + x2 * u64::from(s2[j])
                        + x3 * u64::from(s3[j]);
                }
            }
            r += 4;
        }
        while r < rows {
            let rr = &self.tile[r * n..(r + 1) * n];
            for i in 0..n {
                let xi = u64::from(rr[i]);
                if xi == 0 {
                    continue;
                }
                let base = i * n;
                let gram_row = &mut self.gram[base + i..base + n];
                let tail = &rr[i..n];
                for (dst, &dj) in gram_row.iter_mut().zip(tail.iter()) {
                    *dst += xi * u64::from(dj);
                }
            }
            r += 1;
        }
        self.tile_len = 0;
    }

    /// Sparse-adaptive + L1-tiled exact `u64` Gram accumulation.
    ///
    /// Sparse rows (`nnz < n / 2`) update `gram` directly in `O(nnz^2)`;
    /// dense rows batch into `self.tile` and flush 4 rows at a time via SYRK.
    fn fold(acc: &mut Self, marker: &crate::marker::Marker) {
        if marker.n_individuals == 0 || acc.overflowed {
            return;
        }
        if acc.markers >= MAX_SAFE_EXACT_MARKERS {
            acc.overflowed = true;
            return;
        }
        acc.markers += 1;
        let n = acc.individuals;
        let depths = &marker.individual_depths;
        let len = n.min(depths.len());
        let slice = &depths[..len];

        // Fast count of non-zeros while updating column means.
        acc.nz.clear();
        for (i, &di) in slice.iter().enumerate() {
            if di != 0 {
                let xi = u64::from(di);
                acc.mean[i] += xi;
                acc.nz.push((i, xi));
            }
        }

        let nnz = acc.nz.len();
        if nnz == 0 {
            return;
        }

        if nnz * 2 < n {
            // Sparse row (< 50% non-zero): O(nnz^2) upper-triangle update.
            for a in 0..nnz {
                let (i, xi) = acc.nz[a];
                let base = i * n;
                for b in a..nnz {
                    let (j, xj) = acc.nz[b];
                    acc.gram[base + j] += xi * xj;
                }
            }
        } else {
            // Dense row: stage into L1 tile for 4-row unrolled SYRK.
            let dst_base = acc.tile_len * n;
            acc.tile[dst_base..dst_base + len].copy_from_slice(slice);
            if len < n {
                acc.tile[dst_base + len..dst_base + n].fill(0);
            }
            acc.tile_len += 1;
            if acc.tile_len == GRAM_TILE_ROWS {
                acc.flush_tile();
            }
        }
    }

    #[cfg(feature = "parallel")]
    fn reduce(mut left: Self, mut right: Self) -> Self {
        left.flush_tile();
        right.flush_tile();
        let (markers, m_over) = left.markers.overflowing_add(right.markers);
        left.markers = markers;
        left.overflowed |= right.overflowed || m_over;
        for (dst, src) in left.mean.iter_mut().zip(right.mean) {
            let (sum, overflow) = dst.overflowing_add(src);
            *dst = sum;
            left.overflowed |= overflow;
        }
        for (dst, src) in left.gram.iter_mut().zip(right.gram) {
            let (sum, overflow) = dst.overflowing_add(src);
            *dst = sum;
            left.overflowed |= overflow;
        }
        left
    }

    fn exact_as_f64(&self) -> bool {
        !self.overflowed
            && crate::ozaki_ii::u64_values_fit_f64(&self.gram)
            && crate::ozaki_ii::u64_values_fit_f64(&self.mean)
    }
}

/// Sparse rank-1 outer product for highly zero depth rows (exact). Exposed for
/// microbenchmarks; production PCA uses the dense inlined loop above.
#[inline]
pub fn rank1_upper_update_sparse(gram: &mut [f64], mean: &mut [f64], depths: &[u16], n: usize) {
    debug_assert_eq!(depths.len(), n);
    for i in 0..n {
        let di = depths[i];
        if di == 0 {
            continue;
        }
        let xi = di as f64;
        mean[i] += xi;
        let base = i * n;
        for j in i..n {
            let dj = depths[j];
            if dj != 0 {
                gram[base + j] += xi * (dj as f64);
            }
        }
    }
}

/// Run the command from the paths in `params`.
pub fn run(params: &PcaParams) -> Result<(), Box<dyn std::error::Error>> {
    let c = compute_pca(
        &params.markers_table_path,
        params.min_depth,
        params.n_components,
        params.backend,
    )?;
    write_pca_outputs(&c, &params.output_dir)
}

/// Run the command against an open marker stream.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    params: &PcaParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let c = compute_pca_with_source(source, params.n_components, params.backend)?;
    write_pca_outputs(&c, &params.output_dir)
}

fn write_pca_outputs(c: &ComputedPca, output_dir: &str) -> Result<(), Box<dyn std::error::Error>> {
    std::fs::create_dir_all(output_dir)?;

    let eigenval_path = Path::new(output_dir).join("eigenvalues.tsv");
    let mut f = std::fs::File::create(&eigenval_path)?;
    writeln!(f, "component\teigenvalue\tvariance_fraction\tcumulative")?;
    let mut cumulative = Sum2::new();
    for (k, &idx) in c.sorted_indices.iter().take(c.n_components).enumerate() {
        let ev = c.eigenvalues[idx].max(0.0);
        let frac = if c.total_variance > 0.0 {
            ev / c.total_variance
        } else {
            0.0
        };
        cumulative.add(frac);
        writeln!(
            f,
            "PC{}\t{:.6}\t{:.6}\t{:.6}",
            k + 1,
            ev,
            frac,
            cumulative.value()
        )?;
    }

    // Sample-space principal axes (right singular vectors of the marker×ind
    // depth matrix / eigenvectors of the n_ind×n_ind Gram). Historically named
    // loadings.tsv for RADSex-adjacent tooling; content is per-individual scores.
    let loadings_path = Path::new(output_dir).join("loadings.tsv");
    let scores_path = Path::new(output_dir).join("sample_scores.tsv");
    let mut f = std::fs::File::create(&loadings_path)?;
    let mut scores_f = std::fs::File::create(&scores_path)?;
    write!(f, "individual")?;
    write!(scores_f, "individual")?;
    for k in 0..c.n_components {
        write!(f, "\tPC{}", k + 1)?;
        write!(scores_f, "\tPC{}", k + 1)?;
    }
    writeln!(f)?;
    writeln!(scores_f)?;

    for (i, name) in c.individual_names.iter().enumerate() {
        write!(f, "{}", name)?;
        write!(scores_f, "{}", name)?;
        for &idx in c.sorted_indices.iter().take(c.n_components) {
            let v = c.eigenvectors[i * c.n_individuals + idx];
            write!(f, "\t{:.6}", v)?;
            write!(scores_f, "\t{:.6}", v)?;
        }
        writeln!(f)?;
        writeln!(scores_f)?;
    }

    let sorted_eigenvalues: Vec<f64> = c
        .sorted_indices
        .iter()
        .map(|&idx| c.eigenvalues[idx].max(0.0))
        .collect();
    let broken_stick = crate::stats::broken_stick_expectations(sorted_eigenvalues.len());
    let significant_pcs = crate::stats::broken_stick_significant_pcs(&sorted_eigenvalues);

    let summary_path = Path::new(output_dir).join("summary.txt");
    let mut f = std::fs::File::create(&summary_path)?;
    writeln!(f, "Streaming PCA of depth matrix")?;
    writeln!(f, "Markers: {}", c.n_markers)?;
    writeln!(f, "Individuals: {}", c.n_individuals)?;
    writeln!(f, "Components: {}", c.n_components)?;
    writeln!(f, "Total variance: {:.2}", c.total_variance)?;
    writeln!(f, "Significant PCs (broken-stick): {}", significant_pcs)?;
    writeln!(f)?;
    writeln!(f, "Top components:")?;
    cumulative = Sum2::new();
    for (k, &idx) in c
        .sorted_indices
        .iter()
        .take(c.n_components.min(10))
        .enumerate()
    {
        let ev = c.eigenvalues[idx].max(0.0);
        let frac = if c.total_variance > 0.0 {
            ev / c.total_variance
        } else {
            0.0
        };
        cumulative.add(frac);
        let bs = broken_stick.get(k).copied().unwrap_or(0.0);
        writeln!(
            f,
            "  PC{}: {:.4} variance ({:.1}% cumulative, broken-stick null {:.4})",
            k + 1,
            frac,
            cumulative.value() * 100.0,
            bs
        )?;
    }

    log::info!(
        "PCA done: {} markers, {} individuals, {} components -> {}",
        c.n_markers,
        c.n_individuals,
        c.n_components,
        output_dir
    );

    Ok(())
}

/// Drmac & Veselic overflow-safe Jacobi tangent (`rgmin::hvp::jacobi_tangent`).
/// Above `JACOBI_BIG_THETA`, `theta^2` would overflow binary64; `0.5 / theta`
/// matches the exact limit to full machine precision.
#[inline]
fn jacobi_tangent(theta: f64) -> f64 {
    const JACOBI_BIG_THETA: f64 = 1e150;
    if theta.abs() > JACOBI_BIG_THETA {
        return 0.5 / theta;
    }
    let sign = if theta >= 0.0 { 1.0 } else { -1.0 };
    sign / (theta.abs() + (1.0 + theta * theta).sqrt())
}

/// Jacobi eigendecomposition for a symmetric matrix.
///
/// Uses Drmac–Veselic overflow-safe tangent computation and a scale-relative
/// off-diagonal stopping tolerance (`1e-15 * scale`) so both large-norm Gram
/// matrices (`||A|| ~ 1e10`) and tiny-coupling matrices converge accurately
/// without wasting sweeps or skipping rotations.
///
/// Stores eigenvectors transposed (`vt[i * n + k] = V[k, i]`) so both the
/// matrix-row and eigenvector rotations stream through contiguous cache lines
/// and auto-vectorize cleanly, then transposes `vt` back to column-major `V`.
pub(crate) fn jacobi_eigen(a: &mut [f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut vt = vec![0.0f64; n * n];
    for i in 0..n {
        vt[i * n + i] = 1.0;
    }

    let max_sweeps = 100;
    let rel_tol = 1e-15;

    for _sweep in 0..max_sweeps {
        let mut max_off = 0.0f64;
        let mut max_diag = 0.0f64;
        for i in 0..n {
            let row = &a[i * n..i * n + n];
            max_diag = max_diag.max(row[i].abs());
            for &val in &row[(i + 1)..] {
                max_off = max_off.max(val.abs());
            }
        }
        let scale = max_diag.max(max_off);
        if scale == 0.0 || max_off <= rel_tol * scale {
            break;
        }
        let pivot_floor = (rel_tol * 0.01 * scale).max(1e-300);

        for i in 0..n {
            for j in (i + 1)..n {
                let aij = a[i * n + j];
                if aij.abs() <= pivot_floor {
                    continue;
                }

                let aii = a[i * n + i];
                let ajj = a[j * n + j];
                let tau = (ajj - aii) / (2.0 * aij);
                let t = jacobi_tangent(tau);
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[i * n + i] = aii - t * aij;
                a[j * n + j] = ajj + t * aij;
                a[i * n + j] = 0.0;
                a[j * n + i] = 0.0;

                // Contiguous row-pair update on `a` (row i and row j), then
                // mirror to columns i and j.
                let (lo, hi) = a.split_at_mut(j * n);
                let row_i = &mut lo[i * n..(i + 1) * n];
                let row_j = &mut hi[0..n];
                for k in 0..n {
                    if k == i || k == j {
                        continue;
                    }
                    let aik = row_i[k];
                    let ajk = row_j[k];
                    row_i[k] = c * aik - s * ajk;
                    row_j[k] = s * aik + c * ajk;
                }
                for k in 0..n {
                    if k == i || k == j {
                        continue;
                    }
                    a[k * n + i] = a[i * n + k];
                    a[k * n + j] = a[j * n + k];
                }

                // Contiguous SIMD-friendly eigenvector rotation on transposed `vt`.
                let (vlo, vhi) = vt.split_at_mut(j * n);
                let vi = &mut vlo[i * n..(i + 1) * n];
                let vj = &mut vhi[0..n];
                for k in 0..n {
                    let vki = vi[k];
                    let vkj = vj[k];
                    vi[k] = c * vki - s * vkj;
                    vj[k] = s * vki + c * vkj;
                }
            }
        }
    }

    let eigenvalues: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    let mut v = vec![0.0f64; n * n];
    for i in 0..n {
        let vi = &vt[i * n..(i + 1) * n];
        for k in 0..n {
            v[k * n + i] = vi[k];
        }
    }
    (eigenvalues, v)
}

#[cfg(feature = "arrow-output")]
use arrow::array::builder::{Float64Builder, StringBuilder};
#[cfg(feature = "arrow-output")]
use arrow::datatypes::{DataType, Field, Schema};
#[cfg(feature = "arrow-output")]
use arrow::record_batch::RecordBatch;

/// PCA eigenvalues and sample scores as Arrow record batches.
#[cfg(feature = "arrow-output")]
pub struct PcaArrowResult {
    /// Eigenvalue record batch, one row per component.
    pub eigenvalues: RecordBatch,
    /// Sample-score record batch, one row per individual.
    pub loadings: RecordBatch,
    /// Number of markers that entered the calculation.
    pub n_markers: u64,
    /// N individuals.
    pub n_individuals: usize,
    /// How many components to return. `None` means all of them.
    pub n_components: usize,
    /// Sum of the eigenvalues.
    pub total_variance: f64,
}

/// Run the command and return Arrow record batches instead of a file.
#[cfg(feature = "arrow-output")]
pub fn run_to_arrow(params: &PcaParams) -> Result<PcaArrowResult, Box<dyn std::error::Error>> {
    let c = compute_pca(
        &params.markers_table_path,
        params.min_depth,
        params.n_components,
        params.backend,
    )?;
    pca_to_arrow_batches(c)
}

/// Run the command against a marker stream and return Arrow record batches.
#[cfg(feature = "arrow-output")]
pub fn run_to_arrow_with_source<S: MarkerStream>(
    source: &S,
    params: &PcaParams,
) -> Result<PcaArrowResult, Box<dyn std::error::Error>> {
    let c = compute_pca_with_source(source, params.n_components, params.backend)?;
    pca_to_arrow_batches(c)
}

#[cfg(feature = "arrow-output")]
fn pca_to_arrow_batches(c: ComputedPca) -> Result<PcaArrowResult, Box<dyn std::error::Error>> {
    let eigen_schema = Schema::new(vec![
        Field::new("component", DataType::Utf8, false),
        Field::new("eigenvalue", DataType::Float64, false),
        Field::new("variance_fraction", DataType::Float64, false),
        Field::new("cumulative", DataType::Float64, false),
    ]);

    let n_rows = c.n_components;
    let mut comp_b = StringBuilder::with_capacity(n_rows, n_rows * 4);
    let mut ev_b = Float64Builder::with_capacity(n_rows);
    let mut frac_b = Float64Builder::with_capacity(n_rows);
    let mut cum_b = Float64Builder::with_capacity(n_rows);

    let mut cumulative = Sum2::new();
    for (k, &idx) in c.sorted_indices.iter().take(c.n_components).enumerate() {
        let ev = c.eigenvalues[idx].max(0.0);
        let frac = if c.total_variance > 0.0 {
            ev / c.total_variance
        } else {
            0.0
        };
        cumulative.add(frac);

        comp_b.append_value(format!("PC{}", k + 1));
        ev_b.append_value(ev);
        frac_b.append_value(frac);
        cum_b.append_value(cumulative.value());
    }

    let eigen_batch = RecordBatch::try_new(
        std::sync::Arc::new(eigen_schema),
        vec![
            std::sync::Arc::new(comp_b.finish()),
            std::sync::Arc::new(ev_b.finish()),
            std::sync::Arc::new(frac_b.finish()),
            std::sync::Arc::new(cum_b.finish()),
        ],
    )?;

    let mut loading_fields = vec![Field::new("individual", DataType::Utf8, false)];
    for k in 0..c.n_components {
        loading_fields.push(Field::new(format!("PC{}", k + 1), DataType::Float64, false));
    }
    let loadings_schema = Schema::new(loading_fields);

    let n_ind = c.n_individuals;
    let n_pc = c.n_components;
    let mut ind_b = StringBuilder::with_capacity(n_ind, n_ind * 16);
    let mut pc_builders: Vec<Float64Builder> = (0..n_pc)
        .map(|_| Float64Builder::with_capacity(n_ind))
        .collect();

    for (i, name) in c.individual_names.iter().enumerate() {
        ind_b.append_value(name);
        for (k, &idx) in c.sorted_indices.iter().take(c.n_components).enumerate() {
            pc_builders[k].append_value(c.eigenvectors[i * c.n_individuals + idx]);
        }
    }

    let mut loading_columns: Vec<std::sync::Arc<dyn arrow::array::Array>> =
        vec![std::sync::Arc::new(ind_b.finish())];
    for mut b in pc_builders {
        loading_columns.push(std::sync::Arc::new(b.finish()));
    }

    let loadings_batch =
        RecordBatch::try_new(std::sync::Arc::new(loadings_schema), loading_columns)?;

    Ok(PcaArrowResult {
        eigenvalues: eigen_batch,
        loadings: loadings_batch,
        n_markers: c.n_markers,
        n_individuals: c.n_individuals,
        n_components: c.n_components,
        total_variance: c.total_variance,
    })
}

#[cfg(all(test, feature = "arrow-output"))]
mod tests {
    use super::*;

    fn make_pca_test_data(dir: &std::path::Path) -> std::path::PathBuf {
        let path = dir.join("markers.tsv");
        let mut f = std::fs::File::create(&path).unwrap();
        writeln!(f, "#Number of markers : 4").unwrap();
        writeln!(f, "id\tsequence\tind1\tind2\tind3\tind4\tind5").unwrap();
        writeln!(f, "0\tATCGATCG\t10\t5\t8\t12\t7").unwrap();
        writeln!(f, "1\tGGGGAAAA\t15\t20\t10\t0\t0").unwrap();
        writeln!(f, "2\tCCCCTTTT\t0\t0\t0\t25\t30").unwrap();
        writeln!(f, "3\tAAAATTTT\t5\t0\t3\t8\t6").unwrap();
        path
    }

    #[test]
    fn run_to_arrow_matches_file_based_pca() {
        let dir = tempfile::tempdir().unwrap().keep();
        std::fs::create_dir_all(&dir).unwrap();

        let table = make_pca_test_data(&dir);
        let out_dir = dir.join("pca_file");
        std::fs::create_dir_all(&out_dir).unwrap();

        let params = PcaParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            output_dir: out_dir.to_str().unwrap().to_string(),
            min_depth: 1,
            n_components: Some(3),
            backend: crate::compute_backend::PValueBackend::Cpu,
        };

        run(&params).unwrap();

        let eigen_file = std::fs::read_to_string(out_dir.join("eigenvalues.tsv")).unwrap();
        let eigen_lines: Vec<&str> = eigen_file
            .lines()
            .filter(|l| !l.starts_with("component"))
            .collect();
        let n_file_rows = eigen_lines.len();

        let arrow = run_to_arrow(&params).expect("pca run_to_arrow must succeed");

        assert_eq!(arrow.eigenvalues.num_rows(), n_file_rows);
        assert_eq!(arrow.loadings.num_rows(), 5);
        assert!(arrow.total_variance > 0.0);
        assert_eq!(arrow.n_components, 3);
    }
}

#[cfg(test)]
mod gram_tests {
    use super::rank1_upper_update_sparse;

    #[test]
    fn sparse_rank1_matches_naive_and_beats_dense_on_sparse_rows() {
        let n = 64;
        let mut depths = vec![0u16; n];
        depths[1] = 3;
        depths[17] = 5;
        depths[40] = 2;
        depths[63] = 9;
        let mut g_s = vec![0.0; n * n];
        let mut m_s = vec![0.0; n];
        rank1_upper_update_sparse(&mut g_s, &mut m_s, &depths, n);
        let mut g_ref = vec![0.0; n * n];
        let mut m_ref = vec![0.0; n];
        for i in 0..n {
            let xi = depths[i] as f64;
            m_ref[i] += xi;
            for j in i..n {
                g_ref[i * n + j] += xi * (depths[j] as f64);
            }
        }
        for i in 0..n * n {
            assert!((g_s[i] - g_ref[i]).abs() < 1e-12);
        }
        let t0 = std::time::Instant::now();
        for _ in 0..30_000 {
            rank1_upper_update_sparse(&mut g_s, &mut m_s, &depths, n);
        }
        let sparse_ns = t0.elapsed().as_nanos();
        let mut g_d = vec![0.0; n * n];
        let mut m_d = vec![0.0; n];
        let t1 = std::time::Instant::now();
        for _ in 0..30_000 {
            for i in 0..n {
                let xi = depths[i] as f64;
                m_d[i] += xi;
                for j in i..n {
                    g_d[i * n + j] += xi * (depths[j] as f64);
                }
            }
        }
        let dense_ns = t1.elapsed().as_nanos();
        eprintln!("sparse_ns={sparse_ns} dense_ns={dense_ns}");
        assert!(sparse_ns < dense_ns, "sparse={sparse_ns} dense={dense_ns}");
    }

    #[test]
    fn exact_gram_sparse_and_dense_rows_match_reference() {
        let n = 32;
        let mut acc = super::ExactGram::zeros(n);
        let mut ref_gram = vec![0u64; n * n];
        let mut ref_mean = vec![0u64; n];

        let rows: Vec<Vec<u16>> = vec![
            // Sparse row (3/32 non-zero)
            (0..n)
                .map(|i| match i {
                    2 => 7,
                    11 => 15,
                    29 => 4,
                    _ => 0,
                })
                .collect(),
            // Dense row (24/32 non-zero)
            (0..n)
                .map(|i| if i % 4 == 0 { 0 } else { (i as u16) + 1 })
                .collect(),
            // Single non-zero row
            (0..n).map(|i| if i == 17 { 100 } else { 0 }).collect(),
        ];

        for row in &rows {
            let mut m = crate::marker::Marker::new(n as u16);
            m.individual_depths = row.clone();
            m.n_individuals = row.iter().filter(|&&d| d > 0).count() as u32;
            super::ExactGram::fold(&mut acc, &m);
            for i in 0..n {
                ref_mean[i] += u64::from(row[i]);
                for j in i..n {
                    ref_gram[i * n + j] += u64::from(row[i]) * u64::from(row[j]);
                }
            }
        }
        acc.flush_tile();
        assert_eq!(acc.markers, 3);
        assert_eq!(acc.mean, ref_mean);
        assert_eq!(acc.gram, ref_gram);
    }

    #[test]
    fn jacobi_eigen_handles_large_and_tiny_scales_without_overflow() {
        // Large-scale 2x2 symmetric matrix: [[3e10, 1e10], [1e10, 3e10]] -> evals 4e10, 2e10.
        let mut big = vec![3e10, 1e10, 1e10, 3e10];
        let (mut evals, _v) = super::jacobi_eigen(&mut big, 2);
        evals.sort_by(f64::total_cmp);
        assert!((evals[0] - 2e10).abs() < 1e-4, "got {:?}", evals);
        assert!((evals[1] - 4e10).abs() < 1e-4, "got {:?}", evals);

        // Tiny-scale 2x2 symmetric matrix: [[3e-20, 1e-20], [1e-20, 3e-20]] -> evals 2e-20, 4e-20.
        // Previously exited immediately without rotating because 1e-20 < absolute tol 1e-15.
        let mut tiny = vec![3e-20, 1e-20, 1e-20, 3e-20];
        let (mut evals_tiny, _vt) = super::jacobi_eigen(&mut tiny, 2);
        evals_tiny.sort_by(f64::total_cmp);
        assert!(
            (evals_tiny[0] - 2e-20).abs() < 1e-34,
            "tiny-scale matrix was not diagonalized: {:?}",
            evals_tiny
        );
        assert!(
            (evals_tiny[1] - 4e-20).abs() < 1e-34,
            "tiny-scale matrix was not diagonalized: {:?}",
            evals_tiny
        );

        // Extreme tau overflow guard: jacobi_tangent(1e200) must equal 0.5e-200, not 0.0 / NaN.
        let t = super::jacobi_tangent(1e200);
        assert_eq!(t, 0.5e-200);
    }
}
