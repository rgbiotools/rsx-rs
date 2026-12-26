// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Exposure of every individual to every marker, learned from the depth table.
//!
//! A marker without reads is absent from an individual, or the individual was not sequenced
//! deeply enough, or its library lost the fragment. RAD libraries keep fragments of different
//! lengths, so whole classes of markers can be missing from one library. This module learns
//! how many reads a carrier should show:
//!
//! ```text
//! log mu_im = log s_i + a_m + v_i . w_m
//! ```
//!
//! with the size factor `s_i` and the axes `v_i` of an individual, and the depth
//! `a_m` and the loads `w_m` of a marker. The size factors and axes come from a panel of
//! markers that nearly everybody carries. No library names and no fragment lengths go in.
//!
//! Markers that a library loses are what the axes have to learn, but they do not look common.
//! The panel therefore also takes markers that nearly all individuals at one end of an axis
//! carry with many reads. A marker stays when the axes explain its missing reads, and is left
//! out as polymorphic when they do not. The loads of the panel give the prior of `w_m`, a
//! mixture of three normal distributions.
//!
//! Logarithms, exponentials and gamma functions come from [`rgsafemath_core`]. Sums over
//! individuals and over markers that end up in a result are compensated. The derivatives in a
//! step of Newton's method are plain sums, because the next step corrects their rounding.

use crate::commands::pca::jacobi_eigen;
use crate::defaults::carriage as defaults;
use crate::eft::{Sum2, dot2, sum_of, sum2};
use crate::source::MarkerStream;
use rgsafemath_core::{
    SpdFactor, StorageOrder, exp_certified, exp_certified_slice, ln_certified, ln_gamma_certified,
    ln1p_certified, log_sum_exp_certified, mgs2_reorthogonalize,
};
use std::io;

/// Share of the individuals that carry a common marker.
const COMMON_SHARE: f64 = 0.95;
/// Mean depth of a panel marker in the individuals that select it.
const PANEL_DEPTH: f64 = 8.0;
/// Share of the individuals at one end of an axis that carry a panel marker.
const END_SHARE: f64 = 0.97;
/// Negative binomial size while the axes are learned.
const PANEL_SIZE: f64 = 20.0;
/// Negative binomial sizes over which the test averages.
///
/// cbindgen:ignore
pub const SIZES: [f64; 3] = [3.0, 10.0, 40.0];
/// An axis has to be this many times as strong as the strongest one of shuffled data.
const ABOVE_CHANCE: f64 = 1.1;
/// Fewer common markers than this give size factors but no axes.
const LEAST_PANEL: usize = 200;
/// An individual with fewer reads than this share of the median does not select markers.
const SHALLOW: f64 = 0.1;
/// Rounds in which the panel grows and axes are added.
const ROUNDS: usize = 3;

/// One normal component in the prior of the loads.
#[derive(Clone, Debug)]
pub struct LoadPrior {
    /// Inverse covariance, `r * r`.
    pub precision: Vec<f64>,
    /// Logarithm of its determinant.
    pub log_det: f64,
    /// Share of the panel markers.
    pub share: f64,
}

impl LoadPrior {
    /// Half the squared distance of `loads` from zero, in units of the prior.
    pub fn penalty(&self, loads: &[f64]) -> f64 {
        0.5 * quadratic(&self.precision, loads)
    }
}

/// Size factors, axes and priors.
#[derive(Clone, Debug)]
pub struct Exposure {
    /// Size factor of each individual, with a geometric mean of one.
    pub size: Vec<f64>,
    /// Number of axes.
    pub n_axes: usize,
    /// Axes, `n_individuals * n_axes`, one row for each individual.
    pub axes: Vec<f64>,
    /// Mixture prior of the loads.
    pub priors: Vec<LoadPrior>,
    /// Share of the panel markers with each of [`SIZES`].
    pub size_weights: [f64; 3],
    /// Number of markers in the last panel.
    pub n_panel: usize,
}

/// Settings of [`Exposure::learn`].
#[derive(Clone, Debug)]
pub struct ExposureOptions {
    /// Most axes to learn. Zero leaves the size factors alone.
    pub max_axes: usize,
    /// Most markers in the panel.
    pub panel_size: usize,
}

impl Default for ExposureOptions {
    fn default() -> Self {
        Self {
            max_axes: defaults::MAX_AXES,
            panel_size: defaults::PANEL_SIZE,
        }
    }
}

/// Order markers by their sequence, in the same way on every machine and with any number of
/// threads. The result serves as a random choice of markers.
fn sequence_key(sequence: &str) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    for byte in sequence.bytes() {
        hash = (hash ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3);
    }
    mix(hash)
}

fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Deterministic generator for the shuffled data (SplitMix64).
struct Shuffler(u64);

impl Shuffler {
    fn below(&mut self, bound: usize) -> usize {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        ((u128::from(mix(self.0)) * bound as u128) >> 64) as usize
    }

    fn flip_signs(&mut self, values: &mut [f64]) {
        // A shallow library must keep its own variance in the null comparison.
        for value in values {
            if self.below(2) == 0 {
                *value = -*value;
            }
        }
    }
}

/// The markers with the smallest keys, in bounded memory.
#[derive(Clone)]
struct Sample {
    most: usize,
    rows: Vec<(u64, Vec<u16>)>,
}

impl Sample {
    fn push(&mut self, key: u64, depths: &[u16]) {
        self.rows.push((key, depths.to_vec()));
        if self.rows.len() >= 2 * self.most.max(1) {
            self.trim();
        }
    }

    fn trim(&mut self) {
        if self.rows.len() > self.most {
            self.rows.sort_unstable();
            self.rows.truncate(self.most);
        }
    }
}

/// Up to `most` markers that `accept` takes, in the order of their keys.
fn sample<S, F>(source: &S, most: usize, columns: &[usize], accept: F) -> io::Result<Vec<Vec<u16>>>
where
    S: MarkerStream,
    F: Fn(&[u16]) -> bool + Send + Sync + Clone,
{
    let empty = Sample {
        most,
        rows: Vec::new(),
    };
    let mut found = crate::source::fold_markers(
        source,
        empty,
        move |acc, marker| {
            let depths = &marker.individual_depths;
            if accept(depths) {
                let row: Vec<_> = columns.iter().map(|&i| depths[i]).collect();
                acc.push(sequence_key(&marker.sequence), &row);
            }
        },
        |mut left, right| {
            left.rows.extend(right.rows);
            left.trim();
            left
        },
    )?;
    found.rows.sort_unstable();
    found.rows.truncate(most);
    Ok(found.rows.into_iter().map(|(_, depths)| depths).collect())
}

/// Reads of each individual over the whole table.
fn total_reads<S: MarkerStream>(source: &S, n: usize) -> io::Result<Vec<u64>> {
    let add = |acc: &mut Vec<u64>, depths: &[u16]| {
        for (total, &depth) in acc.iter_mut().zip(depths) {
            *total += u64::from(depth);
        }
    };
    #[cfg(feature = "parallel")]
    {
        source.par_fold_reduce(
            vec![0u64; n],
            move |acc, marker| add(acc, &marker.individual_depths),
            |mut left, right| {
                for (l, r) in left.iter_mut().zip(right) {
                    *l += r;
                }
                left
            },
        )
    }
    #[cfg(not(feature = "parallel"))]
    {
        let mut acc = vec![0u64; n];
        source.for_each(|marker| add(&mut acc, &marker.individual_depths))?;
        Ok(acc)
    }
}

/// Call `f` with the index of each chunk of `width` values, in parallel where possible.
fn each_row<F>(values: &mut [f64], width: usize, f: F)
where
    F: Fn(usize, &mut [f64]) + Send + Sync,
{
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        values
            .par_chunks_mut(width)
            .enumerate()
            .for_each(|(i, row)| f(i, row));
    }
    #[cfg(not(feature = "parallel"))]
    values
        .chunks_mut(width)
        .enumerate()
        .for_each(|(i, row)| f(i, row));
}

/// Exponential of every value.
pub(crate) fn exp_of(values: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; values.len()];
    exp_certified_slice(values, &mut out);
    out
}

/// Cholesky factor of a symmetric positive matrix in its lower triangle.
/// Returns the logarithm of the determinant, or `None` when a pivot is not positive.
///
/// Newton's method needs millions of factors of small matrices. At ten rows this plain loop takes
/// a third of the time of [`SpdFactor`], and an error in the last bits of a step does not move
/// the peak that the steps lead to.
pub(crate) fn cholesky(a: &mut [f64], q: usize) -> Option<f64> {
    let mut log_det = 0.0;
    for j in 0..q {
        let mut pivot = a[j * q + j];
        for k in 0..j {
            pivot -= a[j * q + k] * a[j * q + k];
        }
        if pivot.is_nan() || pivot <= 0.0 {
            return None;
        }
        let root = pivot.sqrt();
        log_det += ln_certified(pivot);
        a[j * q + j] = root;
        for i in j + 1..q {
            let mut value = a[i * q + j];
            for k in 0..j {
                value -= a[i * q + k] * a[j * q + k];
            }
            a[i * q + j] = value / root;
        }
    }
    Some(log_det)
}

/// Solve `L L^T x = b` in place.
pub(crate) fn cholesky_solve(l: &[f64], b: &mut [f64], q: usize) {
    for i in 0..q {
        let mut value = b[i];
        for k in 0..i {
            value -= l[i * q + k] * b[k];
        }
        b[i] = value / l[i * q + i];
    }
    for i in (0..q).rev() {
        let mut value = b[i];
        for k in i + 1..q {
            value -= l[k * q + i] * b[k];
        }
        b[i] = value / l[i * q + i];
    }
}

/// Inverse of a symmetric positive matrix and the logarithm of the determinant of the inverse.
fn invert(matrix: &[f64], r: usize) -> Option<(Vec<f64>, f64)> {
    let factor = SpdFactor::factor(matrix, r, StorageOrder::RowMajor).ok()?;
    Some((factor.inverse().ok()?, -factor.log_det()))
}

/// `x^T A x`
fn quadratic(matrix: &[f64], x: &[f64]) -> f64 {
    let rows = matrix.chunks(x.len().max(1));
    sum_of(rows.zip(x).map(|(row, value)| value * dot2(row, x)))
}

/// Gram matrix over individuals of a matrix with one row for each marker.
fn gram(rows: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    let columns: Vec<Vec<f64>> = (0..n)
        .map(|i| rows.iter().skip(i).step_by(n).copied().collect())
        .collect();
    each_row(&mut out, n, |i, line| {
        for (j, cell) in line.iter_mut().enumerate() {
            *cell = dot2(&columns[i], &columns[j]);
        }
    });
    out
}

/// The `k` largest eigenvalues of a symmetric positive matrix and their vectors (`n * k`), by
/// subspace iteration. The start does not depend on a random number.
fn leading_eigen(matrix: &[f64], n: usize, k: usize) -> (Vec<f64>, Vec<f64>) {
    let width = (k + 4).min(n);
    let mut basis = vec![0.0; n * width];
    for (index, value) in basis.iter_mut().enumerate() {
        *value = mix(index as u64 + 1) as f64 / u64::MAX as f64 - 0.5;
    }
    orthonormalise(&mut basis, n, width);
    let mut last = f64::INFINITY;
    let mut image = vec![0.0; n * width];
    let mut values = vec![0.0; width];
    for _ in 0..500 {
        each_row(&mut image, width, |i, line| {
            line.fill(0.0);
            for (j, &weight) in matrix[i * n..(i + 1) * n].iter().enumerate() {
                for (cell, &b) in line.iter_mut().zip(&basis[j * width..(j + 1) * width]) {
                    *cell += weight * b;
                }
            }
        });
        // Rayleigh-Ritz step in the subspace
        let mut small = vec![0.0; width * width];
        for i in 0..n {
            for a in 0..width {
                for b in 0..width {
                    small[a * width + b] += basis[i * width + a] * image[i * width + b];
                }
            }
        }
        for a in 0..width {
            for b in 0..a {
                let mean = 0.5 * (small[a * width + b] + small[b * width + a]);
                small[a * width + b] = mean;
                small[b * width + a] = mean;
            }
        }
        let (found, turn) = jacobi_eigen(&mut small, width);
        let mut order: Vec<usize> = (0..width).collect();
        order.sort_by(|&a, &b| found[b].total_cmp(&found[a]));
        for i in 0..n {
            for (new, &old) in order.iter().enumerate() {
                basis[i * width + new] = (0..width)
                    .map(|a| image[i * width + a] * turn[a * width + old])
                    .sum();
            }
        }
        for (new, &old) in order.iter().enumerate() {
            values[new] = found[old].max(0.0);
        }
        orthonormalise(&mut basis, n, width);
        let sum: f64 = values[..k.min(width)].iter().sum();
        if (sum - last).abs() <= 1e-10 * sum.abs() {
            break;
        }
        last = sum;
    }
    let k = k.min(width);
    let mut vectors = vec![0.0; n * k];
    for i in 0..n {
        vectors[i * k..(i + 1) * k].copy_from_slice(&basis[i * width..i * width + k]);
    }
    values.truncate(k);
    (values, vectors)
}

/// Modified Gram-Schmidt on the columns of an `n * k` matrix.
fn orthonormalise(basis: &mut [f64], n: usize, k: usize) {
    let mut columns = vec![0.0; n * k];
    for (i, row) in basis.chunks(k).enumerate() {
        for (a, &value) in row.iter().enumerate() {
            columns[a * n + i] = value;
        }
    }
    mgs2_reorthogonalize(&mut columns, n, k);
    for (i, row) in basis.chunks_mut(k).enumerate() {
        for (a, value) in row.iter_mut().enumerate() {
            *value = columns[a * n + i];
        }
    }
}

/// Test an axis against the strongest sign-flipped residuals. A local difference
/// in copy number can give a few markers very large projections on the same
/// direction. Require the axis to clear the same threshold with the largest
/// five percent of squared projections capped at the panel's 95th percentile.
/// The fit uses the full depths and the original unit vector.
fn axes_above_chance(residuals: &[f64], n: usize, most: usize) -> (usize, Vec<f64>) {
    panel_axes(residuals, n, most, true)
}

/// A provisional axis lets the panel admit fragments lost from one
/// library. Those fragments cannot pass the initial common-marker test.
fn panel_axes(
    residuals: &[f64],
    n: usize,
    most: usize,
    require_support: bool,
) -> (usize, Vec<f64>) {
    if most == 0 || residuals.is_empty() {
        return (0, Vec::new());
    }
    let mut shuffler = Shuffler(0x5eed);
    let mut chance = 0.0f64;
    for _ in 0..3 {
        let mut mixed = residuals.to_vec();
        for row in mixed.chunks_mut(n) {
            shuffler.flip_signs(row);
        }
        chance = chance.max(leading_eigen(&gram(&mixed, n), n, 1).0[0]);
    }
    let (values, vectors) = leading_eigen(&gram(residuals, n), n, most);
    let limit = ABOVE_CHANCE * ABOVE_CHANCE * chance;
    let k = values.len();
    let scale = (n as f64).sqrt();
    let mut selected = Vec::new();
    for (j, &value) in values.iter().enumerate() {
        if value <= limit {
            continue;
        }
        let direction: Vec<_> = (0..n).map(|i| vectors[i * k + j]).collect();
        if !require_support {
            selected.push(direction);
            continue;
        }
        let mut energy: Vec<_> = residuals
            .chunks_exact(n)
            .map(|row| {
                let projection = dot2(row, &direction);
                projection * projection
            })
            .collect();
        let last = energy.len() - 1 - energy.len() / 20;
        let cap = *energy.select_nth_unstable_by(last, f64::total_cmp).1;
        if sum_of(energy.iter().map(|x| x.min(cap))) > limit {
            selected.push(direction);
        }
    }
    let mut axes = Vec::with_capacity(n * selected.len());
    for i in 0..n {
        axes.extend(selected.iter().map(|direction| direction[i] * scale));
    }
    (selected.len(), axes)
}

fn median(values: &mut [f64]) -> f64 {
    let middle = values.len() / 2;
    *values
        .select_nth_unstable_by(middle, |a, b| a.total_cmp(b))
        .1
}

/// The model of the panel while it is learned.
struct Factors {
    n: usize,
    r: usize,
    /// Logarithm of the size factors
    offset: Vec<f64>,
    /// `n * r`
    axes: Vec<f64>,
}

impl Factors {
    /// Expected depth in every individual of a marker with the depth and the loads `u`.
    fn means(&self, u: &[f64]) -> Vec<f64> {
        let eta = |(i, offset): (usize, &f64)| {
            let mut eta = offset + u[0];
            for (load, axis) in u[1..].iter().zip(&self.axes[i * self.r..(i + 1) * self.r]) {
                eta += load * axis;
            }
            eta.clamp(-12.0, 12.0)
        };
        let logs: Vec<f64> = self.offset.iter().enumerate().map(eta).collect();
        exp_of(&logs)
    }

    /// Newton steps for the depth and the loads `u` of a marker that everybody carries.
    fn fit_marker(&self, y: &[f64], u: &mut [f64], ridge: f64, steps: usize) {
        let q = self.r + 1;
        let mut hess = vec![0.0; q * q];
        let mut step = vec![0.0; q];
        let mut x = vec![1.0; q];
        for _ in 0..steps {
            hess.fill(0.0);
            step.fill(0.0);
            for (i, &mean) in self.means(u).iter().enumerate() {
                let ratio = 1.0 / (1.0 + mean / PANEL_SIZE);
                x[1..].copy_from_slice(&self.axes[i * self.r..(i + 1) * self.r]);
                accumulate(
                    &mut hess,
                    &mut step,
                    &x,
                    ratio * mean,
                    ratio * (y[i] - mean),
                );
            }
            hess[0] += 1e-6;
            step[0] -= 1e-6 * u[0];
            for a in 1..q {
                hess[a * q + a] += ridge;
                step[a] -= ridge * u[a];
            }
            if cholesky(&mut hess, q).is_none() {
                return;
            }
            cholesky_solve(&hess, &mut step, q);
            for (value, delta) in u.iter_mut().zip(&step) {
                *value += delta.clamp(-1.0, 1.0);
            }
        }
    }

    fn start(&self, y: &[f64]) -> f64 {
        let reads = y.iter().zip(&self.offset);
        let sum = sum_of(reads.map(|(depth, offset)| depth * exp_certified(-offset)));
        ln_certified((sum / self.n as f64).max(0.05))
    }

    /// Whether the axes explain the missing reads of a marker that everybody carries.
    fn explains_zeros(&self, y: &[f64], u: &[f64]) -> bool {
        let (mut found, mut expected) = (0.0, 0.0);
        for (&depth, mean) in y.iter().zip(self.means(u)) {
            let cost = (PANEL_SIZE * ln1p_certified(mean / PANEL_SIZE)).min(27.6);
            expected += exp_certified(-cost) * cost;
            if depth == 0.0 {
                found += cost;
            }
        }
        found <= (2.5 * expected).max(4.0)
    }

    /// Markers and individuals by turns.
    fn alternate(&mut self, y: &[f64], u: &mut [f64], ridge: f64, rounds: usize) {
        let (n, r, q) = (self.n, self.r, self.r + 1);
        for round in 0..rounds {
            let steps = if round == 0 { 4 } else { 2 };
            each_row(u, q, |t, own| {
                self.fit_marker(&y[t * n..(t + 1) * n], own, ridge, steps)
            });
            let mut fish = vec![0.0; n * q];
            each_row(&mut fish, q, |i, own| {
                own[0] = self.offset[i];
                own[1..].copy_from_slice(&self.axes[i * r..(i + 1) * r]);
                let mut hess = vec![0.0; q * q];
                let mut step = vec![0.0; q];
                let mut x = vec![1.0; q];
                for _ in 0..2 {
                    hess.fill(0.0);
                    step.fill(0.0);
                    let logs: Vec<f64> = (u.chunks(q))
                        .map(|load| {
                            x[1..].copy_from_slice(&load[1..]);
                            let sum: f64 = own.iter().zip(&x).map(|(value, x)| value * x).sum();
                            (load[0] + sum).clamp(-12.0, 12.0)
                        })
                        .collect();
                    for ((t, load), &mean) in u.chunks(q).enumerate().zip(&exp_of(&logs)) {
                        x[1..].copy_from_slice(&load[1..]);
                        let ratio = 1.0 / (1.0 + mean / PANEL_SIZE);
                        let rest = ratio * (y[t * n + i] - mean);
                        accumulate(&mut hess, &mut step, &x, ratio * mean, rest);
                    }
                    for a in 0..q {
                        hess[a * q + a] += 1e-3;
                    }
                    if cholesky(&mut hess, q).is_none() {
                        return;
                    }
                    cholesky_solve(&hess, &mut step, q);
                    for (value, delta) in own.iter_mut().zip(&step) {
                        *value += delta.clamp(-0.5, 0.5);
                    }
                }
            });
            for (i, own) in fish.chunks(q).enumerate() {
                self.offset[i] = own[0];
                self.axes[i * r..(i + 1) * r].copy_from_slice(&own[1..]);
            }
            self.standardise(u);
        }
        let mean = sum2(&self.offset) / n as f64;
        self.offset.iter_mut().for_each(|value| *value -= mean);
        each_row(u, q, |t, own| {
            own[0] += mean;
            self.fit_marker(&y[t * n..(t + 1) * n], own, ridge, 6)
        });
    }

    /// Centre the axes, make them orthogonal with a mean square of one, and turn the loads.
    ///
    /// The model leaves open how the axes lie in the space that they span, but [`Self::ends`]
    /// looks at one axis at a time. So the axes first keep their directions as far as those
    /// before them allow, and with loads they then turn to the principal directions of the loads,
    /// the strongest first. The eigenvectors of the products of the axes would do as well for the
    /// model, but these products are nearly a unit matrix, and its eigenvectors are up to rounding.
    fn standardise(&mut self, u: &mut [f64]) {
        let (n, r) = (self.n, self.r);
        if r == 0 {
            return;
        }
        let mut centre = vec![0.0; r];
        for row in self.axes.chunks(r) {
            for (sum, value) in centre.iter_mut().zip(row) {
                *sum += value / n as f64;
            }
        }
        for row in self.axes.chunks_mut(r) {
            for (value, mean) in row.iter_mut().zip(&centre) {
                *value -= mean;
            }
        }
        for load in u.chunks_mut(r + 1) {
            let shift: f64 = load[1..].iter().zip(&centre).map(|(w, m)| w * m).sum();
            load[0] += shift;
        }
        let mut root = vec![0.0; r * r];
        for row in self.axes.chunks(r) {
            for a in 0..r {
                for b in 0..=a {
                    root[a * r + b] += row[a] * row[b] / n as f64;
                }
            }
        }
        (0..r).for_each(|a| root[a * r + a] += 1e-12);
        if cholesky(&mut root, r).is_none() {
            return;
        }
        // With the products `L L^T`, the axes `v` become `L^-1 v` and the loads `w` become `L^T w`
        for row in self.axes.chunks_mut(r) {
            for a in 0..r {
                let before: f64 = (0..a).map(|b| root[a * r + b] * row[b]).sum();
                row[a] = (row[a] - before) / root[a * r + a];
            }
        }
        let mut old = vec![0.0; r];
        for load in u.chunks_mut(r + 1) {
            old.copy_from_slice(&load[1..]);
            for b in 0..r {
                load[b + 1] = (b..r).map(|a| root[a * r + b] * old[a]).sum();
            }
        }
        if !u.is_empty() {
            self.turn_to_loads(u);
        }
    }

    /// Turn axes and loads to the principal directions of the loads.
    fn turn_to_loads(&mut self, u: &mut [f64]) {
        let r = self.r;
        let mut strength = vec![0.0; r * r];
        for load in u.chunks(r + 1) {
            for a in 0..r {
                for b in 0..r {
                    strength[a * r + b] += load[a + 1] * load[b + 1];
                }
            }
        }
        let (values, turn) = jacobi_eigen(&mut strength, r);
        let mut order: Vec<usize> = (0..r).collect();
        order.sort_by(|&a, &b| values[b].total_cmp(&values[a]));
        let mut old = vec![0.0; r];
        let mut turned = |row: &mut [f64]| {
            old.copy_from_slice(row);
            for (value, &b) in row.iter_mut().zip(&order) {
                *value = (0..r).map(|a| old[a] * turn[a * r + b]).sum();
            }
        };
        self.axes.chunks_mut(r).for_each(&mut turned);
        u.chunks_mut(r + 1).for_each(|load| turned(&mut load[1..]));
    }
}

/// Add `weight * x x^T` to the lower triangle of `hess` and `rest * x` to `grad`.
#[inline]
fn accumulate(hess: &mut [f64], grad: &mut [f64], x: &[f64], weight: f64, rest: f64) {
    let q = x.len();
    for a in 0..q {
        grad[a] += rest * x[a];
        let left = weight * x[a];
        for (cell, &right) in hess[a * q..=a * q + a].iter_mut().zip(x) {
            *cell += left * right;
        }
    }
}

fn as_rows(sample: &[Vec<u16>]) -> Vec<f64> {
    sample
        .iter()
        .flat_map(|row| row.iter().map(|&depth| f64::from(depth)))
        .collect()
}

impl Exposure {
    /// Learn the exposure of every individual in `source`, which has to store the depths and
    /// the sequences.
    pub fn learn<S: MarkerStream>(source: &S, options: &ExposureOptions) -> io::Result<Self> {
        Self::learn_for(source, options, &[])
    }

    /// Fit in sample-name order, leaving failed libraries out of the axes and the
    /// reference depth. The caller needs the factors in the order of the table.
    pub(crate) fn learn_for<S: MarkerStream>(
        source: &S,
        options: &ExposureOptions,
        groups: &[Vec<usize>],
    ) -> io::Result<Self> {
        let names = &source.header().columns[2..];
        let totals = total_reads(source, names.len())?;
        let mut columns: Vec<usize> = (0..names.len()).filter(|&i| totals[i] > 0).collect();
        if columns.is_empty() {
            return Ok(Self::flat(vec![0.0; names.len()]));
        }
        columns.sort_unstable_by_key(|&i| &names[i]);
        let reads: Vec<_> = columns.iter().map(|&i| totals[i]).collect();
        let mut fit = Self::panel(source, options, &columns, &reads, groups)?;
        let r = fit.n_axes;
        let mut size = vec![0.0; names.len()];
        let mut axes = vec![0.0; names.len() * r];
        for (i, &column) in columns.iter().enumerate() {
            size[column] = fit.size[i];
            axes[column * r..(column + 1) * r].copy_from_slice(&fit.axes[i * r..(i + 1) * r]);
        }
        fit.size = size;
        fit.axes = axes;
        Ok(fit)
    }

    fn panel<S: MarkerStream>(
        source: &S,
        options: &ExposureOptions,
        columns: &[usize],
        totals: &[u64],
        groups: &[Vec<usize>],
    ) -> io::Result<Self> {
        let n = columns.len();
        let mut sorted: Vec<f64> = totals.iter().map(|&reads| reads as f64).collect();
        let typical = median(&mut sorted);
        let deep: Vec<usize> = (0..n)
            .filter(|&i| totals[i] as f64 >= SHALLOW * typical && totals[i] > 0)
            .collect();

        // A tag absent from a whole group can be the signal under test. An
        // extreme of a depth axis may consist entirely of the other group.
        let shared = |depths: &[u16]| {
            groups
                .iter()
                .all(|group| group.iter().any(|&i| depths[i] > 0))
        };
        let common = {
            let deep: Vec<_> = deep.iter().map(|&i| columns[i]).collect();
            sample(source, options.panel_size, columns, move |depths| {
                selects(depths, &deep, COMMON_SHARE) && shared(depths)
            })?
        };
        if common.is_empty() {
            let logs: Vec<f64> = totals
                .iter()
                .map(|&reads| ln_certified(reads as f64 + 1.0))
                .collect();
            let mean = sum2(&logs) / n.max(1) as f64;
            return Ok(Self::flat(
                logs.iter()
                    .map(|value| exp_certified(value - mean))
                    .collect(),
            ));
        }
        let y = as_rows(&common);
        let (size, logs) = size_factors(&y, n);
        let mut factors = Factors {
            n,
            r: 0,
            offset: size.iter().map(|&value| ln_certified(value)).collect(),
            axes: Vec::new(),
        };
        let size_only = || {
            let factors = Factors {
                n,
                r: 0,
                offset: size.iter().map(|&value| ln_certified(value)).collect(),
                axes: Vec::new(),
            };
            let y = as_rows(&common);
            let u = factors.fit_all(&y, 0.0);
            let mut flat = Self::flat(size.clone());
            flat.size_weights = size_weights(&y, &u, &factors);
            flat.n_panel = common.len();
            flat
        };
        if common.len() < LEAST_PANEL || options.max_axes == 0 {
            return Ok(size_only());
        }
        (factors.r, factors.axes) = panel_axes(&logs, n, options.max_axes.min(6), false);

        let (mut y, mut u) = (y, Vec::new());
        for round in 0..ROUNDS {
            let mut ends = factors.ends(&deep);
            for i in ends.iter_mut().flatten() {
                *i = columns[*i];
            }
            let candidates = sample(source, options.panel_size, columns, move |depths| {
                ends.iter().any(|end| selects(depths, end, END_SHARE)) && shared(depths)
            })?;
            let rows = as_rows(&candidates);
            let loads = factors.fit_all(&rows, 0.02);
            y.clear();
            u.clear();
            for (row, load) in rows.chunks(n).zip(loads.chunks(factors.r + 1)) {
                if factors.explains_zeros(row, load) {
                    y.extend_from_slice(row);
                    u.extend_from_slice(load);
                }
            }
            if y.is_empty() {
                return Ok(size_only());
            }
            // Only a few affected markers can survive in every library. Check
            // for broad support once the other ends of the axes have had a
            // chance to contribute their markers. Retain the provisional
            // directions when the expanded panel confirms their full rank.
            if round == 0 && factors.r > 0 {
                let (_, residuals) = size_factors(&y, n);
                let (rank, axes) = axes_above_chance(&residuals, n, factors.r);
                if rank == 0 {
                    return Ok(size_only());
                }
                if rank < factors.r {
                    factors.r = rank;
                    factors.axes = axes;
                    u = factors.fit_all(&y, 0.02);
                }
            }
            factors.alternate(&y, &mut u, 0.05, 8);
            log::info!(
                "exposure: round {}, {} of {} candidates in the panel, {} axes",
                round + 1,
                y.len() / n,
                candidates.len(),
                factors.r
            );
            if round + 1 < ROUNDS {
                factors.grow(&y, &u, options.max_axes);
            }
        }
        let priors = load_priors(&u, factors.r);
        Ok(Self {
            size_weights: size_weights(&y, &u, &factors),
            n_panel: y.len() / n,
            size: factors
                .offset
                .iter()
                .map(|&value| exp_certified(value))
                .collect(),
            n_axes: factors.r,
            axes: factors.axes,
            priors,
        })
    }

    /// Size factors alone.
    pub fn flat(size: Vec<f64>) -> Self {
        Self {
            size,
            n_axes: 0,
            axes: Vec::new(),
            priors: vec![LoadPrior {
                precision: Vec::new(),
                log_det: 0.0,
                share: 1.0,
            }],
            size_weights: [1.0 / 3.0; 3],
            n_panel: 0,
        }
    }
}

/// Whether nearly all of `individuals` carry a marker with many reads.
fn selects(depths: &[u16], individuals: &[usize], share: f64) -> bool {
    let (mut present, mut sum) = (0usize, 0u64);
    for &i in individuals {
        present += usize::from(depths[i] > 0);
        sum += u64::from(depths[i]);
    }
    let n = individuals.len() as f64;
    n > 0.0 && present as f64 >= share * n && sum as f64 >= PANEL_DEPTH * n
}

/// Size factors by the median of ratios, and clipped Pearson residuals.
fn size_factors(y: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let rows = y.len() / n;
    let mut size = vec![0.0; n];
    for row in y.chunks(n) {
        for (sum, depth) in size.iter_mut().zip(row) {
            *sum += depth;
        }
    }
    let mean = sum2(&size) / n as f64;
    size.iter_mut()
        .for_each(|value| *value = (*value / mean).max(1e-3));
    let mut centre = vec![0.0; rows];
    for _ in 0..3 {
        each_row(&mut centre, 1, |t, out| {
            let row = y[t * n..(t + 1) * n].iter().zip(&size);
            let sum = sum_of(row.map(|(depth, s)| ln_certified(depth / s + 0.5)));
            out[0] = exp_certified(sum / n as f64);
        });
        let old = size.clone();
        each_row(&mut size, 1, |i, out| {
            let mut ratios: Vec<f64> = (0..rows)
                .map(|t| (y[t * n + i] + 0.5) / (old[i] * centre[t]))
                .collect();
            out[0] = (old[i] * median(&mut ratios)).max(1e-3);
        });
        let shift = sum_of(size.iter().map(|&value| ln_certified(value))) / n as f64;
        let shift = exp_certified(shift);
        size.iter_mut().for_each(|value| *value /= shift);
    }
    let mut logs = vec![0.0; y.len()];
    each_row(&mut logs, n, |t, out| {
        for (i, cell) in out.iter_mut().enumerate() {
            let fitted = centre[t] * size[i];
            let spread = (fitted + fitted * fitted / PANEL_SIZE).sqrt();
            *cell = ((y[t * n + i] - fitted) / spread).clamp(-4.0, 4.0);
        }
        let mean = sum2(out) / n as f64;
        out.iter_mut().for_each(|cell| *cell -= mean);
    });
    (size, logs)
}

impl Factors {
    /// Depth and loads of every row.
    fn fit_all(&self, y: &[f64], ridge: f64) -> Vec<f64> {
        let q = self.r + 1;
        let mut u = vec![0.0; y.len() / self.n * q];
        each_row(&mut u, q, |t, own| {
            let row = &y[t * self.n..(t + 1) * self.n];
            own[0] = self.start(row);
            self.fit_marker(row, own, ridge, 25);
        });
        u
    }

    /// The third of the individuals at each end of each axis.
    fn ends(&self, deep: &[usize]) -> Vec<Vec<usize>> {
        let third = (deep.len() / 3).max(8).min(deep.len());
        let mut ends = vec![deep.to_vec()];
        for k in 0..self.r {
            let mut order = deep.to_vec();
            order.sort_by(|&a, &b| self.axes[a * self.r + k].total_cmp(&self.axes[b * self.r + k]));
            ends.push(order[..third].to_vec());
            ends.push(order[order.len() - third..].to_vec());
        }
        ends
    }

    /// Add up to two axes that the residuals still hold.
    fn grow(&mut self, y: &[f64], u: &[f64], max_axes: usize) {
        let (n, r) = (self.n, self.r);
        let rows = (y.len() / n).min(8000);
        let mut rest = vec![0.0; rows * n];
        each_row(&mut rest, n, |t, out| {
            let means = self.means(&u[t * (r + 1)..(t + 1) * (r + 1)]);
            for ((i, cell), mean) in out.iter_mut().enumerate().zip(means) {
                let spread = (mean + mean * mean / PANEL_SIZE).sqrt();
                *cell = ((y[t * n + i] - mean) / spread).clamp(-4.0, 4.0);
            }
        });
        let (more, extra) = axes_above_chance(&rest, n, max_axes.saturating_sub(r).min(2));
        if more == 0 {
            return;
        }
        let mut axes = Vec::with_capacity(n * (r + more));
        for i in 0..n {
            axes.extend_from_slice(&self.axes[i * r..(i + 1) * r]);
            axes.extend_from_slice(&extra[i * more..(i + 1) * more]);
        }
        self.axes = axes;
        self.r = r + more;
        self.standardise(&mut []);
    }
}

/// Share of the panel markers that fit each of [`SIZES`].
fn size_weights(y: &[f64], u: &[f64], factors: &Factors) -> [f64; 3] {
    let (n, q) = (factors.n, factors.r + 1);
    let constants = SIZES.map(ln_gamma_certified);
    let mut likes = vec![0.0; y.len() / n * 3];
    each_row(&mut likes, 3, |t, out| {
        let mut sums = [Sum2::new(); 3];
        let means = factors.means(&u[t * q..(t + 1) * q]);
        for (&depth, mean) in y[t * n..(t + 1) * n].iter().zip(means) {
            for ((sum, &size), constant) in sums.iter_mut().zip(&SIZES).zip(&constants) {
                sum.add(ln_gamma_certified(depth + size) - constant);
                sum.add(-(depth + size) * ln1p_certified(mean / size));
                sum.add(depth * ln_certified(mean / size));
            }
        }
        for (like, sum) in out.iter_mut().zip(&sums) {
            *like = sum.value();
        }
    });
    let mut weights = [1.0f64 / 3.0; 3];
    for _ in 0..50 {
        let mut sums = [0.0; 3];
        for like in likes.chunks(3) {
            let parts = like.iter().zip(&weights);
            let own: Vec<f64> = parts.map(|(l, &w)| l + ln_certified(w)).collect();
            let total = log_sum_exp_certified(&own);
            for (sum, value) in sums.iter_mut().zip(&own) {
                *sum += exp_certified(value - total);
            }
        }
        let all: f64 = sums.iter().sum();
        for (weight, sum) in weights.iter_mut().zip(&sums) {
            *weight = (sum / all).max(0.02);
        }
        let all: f64 = weights.iter().sum();
        weights.iter_mut().for_each(|weight| *weight /= all);
    }
    weights
}

/// Mixture of three normal distributions with mean zero: the usual markers, those that depend
/// on the library, and those that a library loses.
fn load_priors(u: &[f64], r: usize) -> Vec<LoadPrior> {
    if r == 0 {
        return Exposure::flat(Vec::new()).priors;
    }
    let loads: Vec<&[f64]> = u.chunks(r + 1).map(|row| &row[1..]).collect();
    let norms: Vec<f64> = loads
        .iter()
        .map(|load| load.iter().map(|w| w * w).sum())
        .collect();
    let mut sorted = norms.clone();
    sorted.sort_by(f64::total_cmp);
    let at = |share: f64| sorted[((sorted.len() - 1) as f64 * share) as usize];
    let cuts = [at(0.7), at(0.95)];
    let mut post: Vec<[f64; 3]> = norms
        .iter()
        .map(|&norm| {
            let mut own = [0.0; 3];
            own[usize::from(norm > cuts[0]) + usize::from(norm > cuts[1])] = 1.0;
            own
        })
        .collect();
    let mut priors: Vec<LoadPrior> = Vec::new();
    for _ in 0..100 {
        let mut next = Vec::with_capacity(3);
        for c in 0..3 {
            let weight: f64 = post.iter().map(|own| own[c]).sum();
            let mut cov = vec![0.0; r * r];
            for (load, own) in loads.iter().zip(&post) {
                for a in 0..r {
                    for b in 0..r {
                        cov[a * r + b] += own[c] * load[a] * load[b] / weight.max(1e-9);
                    }
                }
            }
            for a in 0..r {
                cov[a * r + a] += 1e-3;
            }
            if let Some((precision, log_det)) = invert(&cov, r) {
                next.push(LoadPrior {
                    precision,
                    log_det,
                    share: (weight / loads.len() as f64).max(0.01),
                });
            }
        }
        if next.len() < 3 {
            break;
        }
        let all: f64 = next.iter().map(|prior| prior.share).sum();
        next.iter_mut().for_each(|prior| prior.share /= all);
        for (load, own) in loads.iter().zip(&mut post) {
            let like: Vec<f64> = next
                .iter()
                .map(|p| ln_certified(p.share) + 0.5 * p.log_det - p.penalty(load))
                .collect();
            let total = log_sum_exp_certified(&like);
            for (value, l) in own.iter_mut().zip(&like) {
                *value = exp_certified(l - total);
            }
        }
        priors = next;
    }
    if priors.is_empty() {
        let mut precision = vec![0.0; r * r];
        for a in 0..r {
            precision[a * r + a] = 1.0;
        }
        priors.push(LoadPrior {
            precision,
            log_det: 0.0,
            share: 1.0,
        });
    }
    priors
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cholesky_solves_and_gives_the_determinant() {
        let matrix = [4.0, 2.0, 0.6, 2.0, 5.0, 1.0, 0.6, 1.0, 3.0];
        let mut factor = matrix;
        let log_det = cholesky(&mut factor, 3).unwrap();
        let determinant =
            4.0 * (5.0 * 3.0 - 1.0) - 2.0 * (2.0 * 3.0 - 0.6) + 0.6 * (2.0 - 5.0 * 0.6);
        assert!((log_det - f64::ln(determinant)).abs() < 1e-12);
        let mut x = [1.0, -2.0, 0.5];
        cholesky_solve(&factor, &mut x, 3);
        for (i, right) in [1.0, -2.0, 0.5].iter().enumerate() {
            let left: f64 = (0..3).map(|j| matrix[i * 3 + j] * x[j]).sum();
            assert!((left - right).abs() < 1e-12);
        }
        assert!(cholesky(&mut [1.0, 2.0, 2.0, 1.0], 2).is_none());
    }

    #[test]
    fn an_exposure_axis_needs_support_across_the_panel() {
        let n = 48;
        let panel = |affected| {
            let rows: Vec<_> = (0..400 * n)
                .map(|index| {
                    let noise = if mix(index as u64 + 7) & 1 == 0 {
                        -1.0
                    } else {
                        1.0
                    };
                    let direction = if index % n < n / 2 { -1.0 } else { 1.0 };
                    if index / n < affected {
                        noise + 1.8 * direction
                    } else {
                        noise
                    }
                })
                .collect();
            axes_above_chance(&rows, n, 3)
        };
        // Ten copy-number tags and a library effect on a third of the panel
        // share a direction. Only the second should inform exposure.
        assert_eq!(panel(10).0, 0);
        let (k, axes) = panel(134);
        assert_eq!(k, 1);
        assert!(sum2(&axes[..n / 2]).abs() > 0.95 * (n / 2) as f64);
    }

    #[test]
    fn leading_eigenvalues_are_those_of_jacobi() {
        let n = 24;
        let rows: Vec<f64> = (0..n * 60)
            .map(|i| mix(i as u64 + 7) as f64 / u64::MAX as f64 - 0.5)
            .collect();
        let matrix = gram(&rows, n);
        let (mut all, _) = jacobi_eigen(&mut matrix.clone(), n);
        all.sort_by(|a, b| b.total_cmp(a));
        let (values, vectors) = leading_eigen(&matrix, n, 3);
        for (value, expected) in values.iter().zip(&all) {
            assert!((value - expected).abs() < 1e-6 * expected);
        }
        for k in 0..3 {
            let norm: f64 = (0..n).map(|i| vectors[i * 3 + k].powi(2)).sum();
            assert!((norm - 1.0).abs() < 1e-9);
        }
    }

    #[test]
    fn sample_keeps_the_smallest_keys() {
        let mut sample = Sample {
            most: 3,
            rows: Vec::new(),
        };
        for key in [9, 4, 7, 1, 8, 2, 6] {
            sample.push(key, &[key as u16]);
        }
        sample.trim();
        let keys: Vec<u64> = sample.rows.iter().map(|row| row.0).collect();
        assert_eq!(keys, [1, 2, 4]);
    }

    /// The panel follows from the axes, so their directions must not depend on the way in which
    /// the model comes out of the last step.
    #[test]
    fn standardise_gives_one_model_the_same_axes() {
        let (n, markers) = (40, 90);
        let noise = |k: usize| mix(k as u64 + 3) as f64 / u64::MAX as f64 - 0.5;
        let axes: Vec<f64> = (0..2 * n).map(noise).collect();
        let loads: Vec<f64> = (0..3 * markers)
            .map(|k| noise(k + 1000) * [1.0, 0.9, 0.4][k % 3])
            .collect();
        // Any turn of axes and loads together is the same model
        let standardised = |angle: f64| {
            let (s, c) = angle.sin_cos();
            let turned = |v: &[f64]| [c * v[0] - s * v[1], s * v[0] + c * v[1]];
            let mut factors = Factors {
                n,
                r: 2,
                offset: vec![0.0; n],
                axes: axes.chunks(2).flat_map(turned).collect(),
            };
            let own = |load: &[f64]| {
                let [first, second] = turned(&load[1..]);
                [load[0], first, second]
            };
            let mut u: Vec<f64> = loads.chunks(3).flat_map(own).collect();
            factors.standardise(&mut u);
            factors.axes
        };
        let expected = standardised(0.0);
        for angle in [1e-9, 0.7, 2.0, 4.0] {
            let found = standardised(angle);
            for axis in 0..2 {
                let sign = if found[axis] * expected[axis] < 0.0 {
                    -1.0
                } else {
                    1.0
                };
                for (a, b) in found.chunks(2).zip(expected.chunks(2)) {
                    assert!((sign * a[axis] - b[axis]).abs() < 1e-9, "{angle} {axis}");
                }
            }
        }
    }

    #[test]
    fn standardise_keeps_the_fitted_means() {
        let mut factors = Factors {
            n: 5,
            r: 2,
            offset: vec![0.0; 5],
            axes: vec![1.0, 0.5, -0.3, 2.0, 0.7, 0.1, 1.9, -1.0, 0.2, 0.4],
        };
        let mut u = vec![1.0, 0.3, -0.2, 2.0, -0.6, 0.9];
        let before: Vec<f64> = (0..10)
            .map(|k| factors.means(&u[k / 5 * 3..k / 5 * 3 + 3])[k % 5])
            .collect();
        factors.standardise(&mut u);
        for (k, value) in before.iter().enumerate() {
            let after = factors.means(&u[k / 5 * 3..k / 5 * 3 + 3])[k % 5];
            assert!((after - value).abs() < 1e-9 * value);
        }
        for b in 0..2 {
            let square: f64 = factors.axes.chunks(2).map(|row| row[b] * row[b]).sum();
            assert!((square / 5.0 - 1.0).abs() < 1e-9);
        }
    }
}
