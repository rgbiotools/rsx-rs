// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `carriage` command: a test of association that asks who *carries* a marker, not who shows it.
//!
//! The other tests take a marker without reads for a missing marker. In shallow individuals,
//! and in libraries that lose fragments of some lengths, this is wrong. When one group was
//! sequenced in such a library, thousands of markers look linked to the group; when both were,
//! markers that are linked are missed.
//!
//! [`crate::exposure`] learns how many reads a carrier should show. Here every marker gets a
//! model of two parts. An individual carries the marker with a probability `p_i`, and
//! then its reads follow a negative binomial distribution with the mean `mu_im` of the
//! exposure. If it does not carry it, only stray reads appear. The carriage is not observed,
//! so the likelihood sums over both cases:
//!
//! ```text
//! logit p_i = alpha_k(i) + beta g_i,   g_i = +1/2 or -1/2
//! ```
//!
//! with a separate `alpha_k` for each stratum `k`. The likelihood ratio of
//! `beta != 0` against `beta = 0` has one degree of freedom. The loads of the marker
//! are integrated out by a Laplace approximation, and the size of the negative binomial and the
//! component of the prior by a sum. Individuals who could not have shown the marker then add
//! nothing to the statistic. When every individual could, it is the G statistic of the table
//! of presence.
//!
//! Individuals of the table that belong to neither group take part as well, in strata of their
//! own and with `g_i = 0`. They say nothing about the difference between the groups, but
//! they show what each library does to the marker. When one library goes with a group in a small
//! sample, only they can tell a lost marker from a missing one.
//!
//! The model knows libraries that lose markers. It does not know a library with additional
//! markers, nor a group that is one family. Both make many markers differ a little, so the
//! command counts the rare p-values among markers that are no hits and warns about an excess.
//!
//! The parts are known: association with a copy number that is not observed (Barnes et al.
//! 2008), read depth with learned factors of the libraries (Babadi et al. 2023), and factors
//! learned from control features (Risso et al. 2014).
//!
//! Logarithms, exponentials and gamma functions come from [`rgsafemath_core`], and the
//! likelihood of a marker is a compensated sum over the individuals.

use crate::commands::cmh::load_popmap_and_strata;
use crate::eft::{Sum2, dot2, sum_of};
use crate::exposure::{Exposure, ExposureOptions, LoadPrior, SIZES, cholesky, cholesky_solve};
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::source::MarkerStream;
use crate::stats::{self, Cg};
use rgsafemath_core::{
    SpdFactor, StorageOrder, exp_certified, exp_certified_slice, ln_certified, ln_gamma_certified,
    ln1p_certified, log_sum_exp_certified,
};
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

/// Mean share of reads that spill over to a non-carrier.
const STRAY_SHARE: f64 = 0.004;
/// Stray reads that do not depend on the depth of the marker.
const STRAY_FLOOR: f64 = 0.003;
/// A marker needs reads in this many individuals to be fitted.
const LEAST_CARRIERS: usize = 4;
/// Bound of the logit of a probability of carriage.
const LOGIT: f64 = 13.0;
/// Weight of the penalty on the logistic coefficients.
const RIDGE: f64 = 1e-3;
/// Weight of the penalty on the logarithm of the depth.
const WEAK: f64 = 1e-4;
/// Lower bound of the logarithm of the depth.
const LEAST_DEPTH: f64 = -3.0;
/// A carrier shows at most `exp` of this times the reads of the deepest individual. Without a
/// bound, the reads of a shallow marker fit as strays of a deep one that nobody carries.
const DEPTH_ABOVE_READS: f64 = 3.0;
/// Least reads of a carrier in the first guesses.
const GUESSES: [f64; 2] = [2.0, 0.0];
/// When the axes explain more than this share of the difference between the groups, lost markers
/// pass for missing ones too often, and the command says so.
const ENTANGLED: f64 = 0.8;
/// A p-value below this is rare enough that few markers of a table have it by chance.
const RARE: f64 = 1e-3;
/// Warn when enough rare p-values remain after Bonferroni hits are set aside.
/// Either library structure or genuine differences can cause an excess.
const MANY_RARE: f64 = 6.0;
/// Fewer markers than this say nothing about how often a rare p-value occurs.
const LEAST_RARE: u64 = 10;
const SETTLE_ROUNDS: usize = 12;
const MAX_ROUNDS: usize = 80;
const TOLERANCE: f64 = 1e-6;

/// Log probability, score and observed and complete-data information for a
/// non-carrier. At ordinary depths spillover is a rare read in a Poisson
/// background. When even one read is expected, allow a library to be free
/// of spillover. Give both states equal weight and preserve the mean.
fn stray_terms(y: f64, log_factorial: f64, mean: f64, bulk: bool) -> (f64, f64, f64, f64) {
    if !bulk {
        let extra = STRAY_SHARE * mean;
        let rate = extra + STRAY_FLOOR;
        let mut log_p = -rate;
        if y > 0.0 {
            log_p += y * ln_certified(rate) - log_factorial;
        }
        let slope = (y / rate - 1.0) * extra;
        let share = extra / rate;
        return (log_p, slope, y * share * share - slope, extra * share);
    }
    let extra = 2.0 * STRAY_SHARE * mean;
    let rate = STRAY_FLOOR + extra;
    let mut clean = -STRAY_FLOOR;
    let mut exposed = -rate;
    if y > 0.0 {
        clean += y * ln_certified(STRAY_FLOOR) - log_factorial;
        exposed += y * ln_certified(rate) - log_factorial;
    }
    let (weight, log_sum) = match exposed - clean {
        gap if gap > 37.0 => (1.0, exposed),
        gap if gap < -37.0 => (0.0, clean),
        gap => {
            let odds = exp_certified(-gap);
            (1.0 / (1.0 + odds), exposed + ln1p_certified(odds))
        }
    };
    let share = extra / rate;
    let slope = (y - rate) * share;
    let bend = y * share * share - slope;
    (
        log_sum - std::f64::consts::LN_2,
        weight * slope,
        weight * (bend - (1.0 - weight) * slope * slope),
        0.5 * extra * share,
    )
}

/// Arguments for `carriage`.
#[derive(Clone, Debug)]
pub struct CarriageParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map: `individual`, `group` and an optional third column with the
    /// stratum.
    pub popmap_file_path: String,
    /// Optional separate TSV (`individual`, `stratum`).
    pub strata_file_path: Option<String>,
    /// Path of the TSV output file to write.
    pub output_file_path: String,
    /// Optional TSV with the probability of carriage of each individual.
    pub carriers_file_path: Option<String>,
    /// Optional TSV with the size factor and the axes of each individual.
    pub exposure_file_path: Option<String>,
    /// Depth at or above which an individual counts as showing a marker.
    pub min_depth: u16,
    /// Level of the Bonferroni-corrected and of the BH-adjusted p-value.
    pub threshold: f64,
    /// Markers are fitted when a plain test at either depth gives a lower p-value than this.
    pub screen: f64,
    /// Settings of the exposure model.
    pub exposure: ExposureOptions,
    /// Leave out the individuals of neither group, who otherwise help to learn the loads.
    pub tested_only: bool,
    /// Emit every fitted marker.
    pub emit_all: bool,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

/// The individuals of the model: first those of both groups, then the others.
struct Design {
    /// Column of each individual in the depth table
    columns: Vec<usize>,
    /// +1/2 in the first group, -1/2 in the second and 0 in neither
    contrast: Vec<f64>,
    stratum: Vec<usize>,
    /// The strata of both groups come first, and individuals of neither have strata of their own
    n_strata: usize,
    n_compared_strata: usize,
    /// Twice the stratum, plus one in the second group: who shares it, shares the logit
    cell: Vec<usize>,
    log_size: Vec<f64>,
    /// One and the axes, `n * q`
    x: Vec<f64>,
    /// Products of every two values in a row of `x`, the lower triangle by rows
    products: Vec<f64>,
    q: usize,
}

/// What the probability of carriage may be.
#[derive(Clone, Copy, PartialEq)]
enum Model {
    /// The same in both groups of a stratum
    Null,
    /// Different by a common log odds ratio
    Free,
    /// One in the group with this sign and zero in the other; free in individuals of neither
    Complete(f64),
}

/// Parameters of a marker and the responses of its individuals.
#[derive(Clone)]
struct State {
    theta: Vec<f64>,
    alpha: Vec<f64>,
    beta: f64,
    carriage: Vec<f64>,
}

/// A peak of the likelihood, with its height.
type Peak = (f64, State);

/// Peaks of the likelihood of one model in the order in which they were found, at least one.
struct Peaks {
    first: Peak,
    others: Vec<Peak>,
}

impl Peaks {
    fn iter(&self) -> impl Iterator<Item = &Peak> {
        std::iter::once(&self.first).chain(&self.others)
    }

    /// The highest peak, and the last one of those with the same height.
    fn highest(&self) -> &Peak {
        self.others.iter().fold(&self.first, |highest, peak| {
            if peak.0.total_cmp(&highest.0).is_lt() {
                highest
            } else {
                peak
            }
        })
    }

    /// Two fits that end on the same peak count once.
    fn distinct(self) -> Self {
        let mut kept = Self {
            first: self.first,
            others: Vec::with_capacity(self.others.len()),
        };
        for (like, state) in self.others {
            let known = kept.iter().any(|(other_like, other)| {
                (like - other_like).abs() < 1e-3
                    && (state.theta[0] - other.theta[0]).abs() < 0.05
                    && state
                        .carriage
                        .iter()
                        .zip(&other.carriage)
                        .all(|(a, b)| (a - b).abs() < 0.05)
            });
            if !known {
                kept.others.push((like, state));
            }
        }
        kept
    }
}

/// The best fits for one prior and size, as logarithms of the likelihood with the weight of both.
struct Part {
    null: f64,
    free: f64,
    complete: f64,
    /// Parameters of the free model
    state: State,
}

/// Derivatives of the logarithm of the likelihood of one individual.
#[derive(Clone, Default)]
struct Term {
    /// First derivative by the logarithm of the expected depth
    depth: f64,
    /// First derivative by the logit of the probability of carriage
    share: f64,
    /// Negative second derivatives: by the depth, by both, by the logit
    exact: [f64; 3],
    /// The same when it is known who carries the marker
    expected: [f64; 3],
}

/// Weak penalties that keep the depth and the logistic coefficients finite.
fn ridge(state: &State) -> f64 {
    let shares: f64 = state.alpha.iter().map(|alpha| alpha * alpha).sum();
    0.5 * (WEAK * state.theta[0] * state.theta[0] + RIDGE * (shares + state.beta * state.beta))
}

/// A trial step changes the predictor and means, but keeps the same cells and
/// distribution of stray reads. Reuse the storage across line searches.
struct Trial {
    log_size: f64,
    bulk: bool,
    shares: Vec<(f64, f64, f64)>,
    log_means: Vec<f64>,
    means: Vec<f64>,
}

impl Trial {
    fn new(design: &Design, reads: &Reads) -> Self {
        Self {
            log_size: ln_certified(reads.size),
            // Choose the regime from observed depths under both hypotheses.
            bulk: reads.depth.iter().any(|&y| y * STRAY_SHARE >= 1.0),
            shares: vec![(0.0, 0.0, 0.0); 2 * design.n_strata],
            log_means: vec![0.0; design.len()],
            means: vec![0.0; design.len()],
        }
    }
}

/// Terms of the likelihood that do not change during the fit.
struct Reads<'a> {
    depth: &'a [f64],
    /// Logarithm of the factorial of the depth
    factorial: &'a [f64],
    /// Constant of the negative binomial distribution
    constant: &'a [f64],
    size: f64,
    /// Upper bound of the logarithm of the depth
    most: f64,
}

/// Result for one marker.
#[derive(Clone, Debug)]
pub struct CarriageFit {
    /// Likelihood ratio statistic of association, one degree of freedom.
    pub statistic: f64,
    /// Common log odds ratio of carriage between the groups.
    pub log_odds: f64,
    /// Reads of a carrier in a library of typical size.
    pub depth: f64,
    /// Likelihood ratio statistic against complete linkage.
    pub complete: f64,
    /// Probability that each individual carries the marker.
    pub carriage: Vec<f64>,
}

/// Logarithm of the likelihood over all parts, for the model that `height` picks.
fn over_parts(parts: &[Part], height: impl Fn(&Part) -> f64) -> f64 {
    log_sum_exp_certified(&parts.iter().map(height).collect::<Vec<f64>>())
}

/// `sum += weight * row`
fn add(sum: &mut [f64], weight: f64, row: &[f64]) {
    for (sum, value) in sum.iter_mut().zip(row) {
        *sum += weight * value;
    }
}

impl Design {
    /// Share of the difference between the groups that the axes explain, within the strata.
    ///
    /// The share is the adjusted `R^2` of a linear regression, so about zero when the libraries
    /// were filled without regard to the group, and one when the library tells the group.
    fn explained_by_axes(&self) -> f64 {
        let (n, r) = (self.compared().count(), self.q - 1);
        let free = n.saturating_sub(self.n_compared_strata);
        // The contrast and the axes, without their means in the stratum
        let mut rows: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                let mut row = self.x[i * self.q..(i + 1) * self.q].to_vec();
                row[0] = self.contrast[i];
                row
            })
            .collect();
        for stratum in 0..self.n_compared_strata {
            let own = || (0..n).filter(|&i| self.stratum[i] == stratum);
            let count = own().count() as f64;
            let mut mean = vec![0.0; self.q];
            own().for_each(|i| add(&mut mean, 1.0 / count, &rows[i]));
            own().for_each(|i| add(&mut rows[i], -1.0, &mean));
        }
        let (mut total, mut cross, mut products) = (0.0, vec![0.0; r], vec![0.0; r * r]);
        for row in &rows {
            total += row[0] * row[0];
            add(&mut cross, row[0], &row[1..]);
            for a in 0..r {
                add(&mut products[a * r..(a + 1) * r], row[a + 1], &row[1..]);
            }
        }
        // Axes, which have a variance of one, can agree in the individuals of both groups
        (0..r).for_each(|a| products[a * r + a] += 1e-9 * n as f64);
        if r == 0 || total == 0.0 {
            return 0.0;
        }
        let mut slopes = cross.clone();
        let order = StorageOrder::RowMajor;
        let solved = SpdFactor::factor(products, r, order)
            .and_then(|factor| factor.solve(&mut slopes, 1, order));
        if solved.is_err() {
            return 0.0;
        }
        let explained = dot2(&cross, &slopes);
        if free <= r {
            // There are no residual degrees of freedom for an adjusted R squared.
            return (explained / total).clamp(0.0, 1.0);
        }
        let rest = (1.0 - explained / total) * free as f64 / (free - r) as f64;
        (1.0 - rest).clamp(0.0, 1.0)
    }

    fn len(&self) -> usize {
        self.columns.len()
    }

    /// The columns of the individuals of both groups.
    fn compared(&self) -> impl Iterator<Item = &usize> + Clone {
        let grouped = self.columns.iter().zip(&self.contrast);
        grouped
            .take_while(|(_, contrast)| **contrast != 0.0)
            .map(|(column, _)| column)
    }

    /// Set the rows of one and the axes, `q` values for each individual.
    fn set_axes(&mut self, x: Vec<f64>, q: usize) {
        self.products = x
            .chunks(q)
            .flat_map(|row| (0..q).flat_map(move |a| (0..=a).map(move |b| row[a] * row[b])))
            .collect();
        (self.x, self.q) = (x, q);
    }

    /// Sum of the products of each individual, with a weight.
    fn information(&self, weights: impl Iterator<Item = f64>) -> Vec<f64> {
        let size = self.q * (self.q + 1) / 2;
        let mut sum = vec![0.0; size];
        for (row, weight) in self.products.chunks_exact(size).zip(weights) {
            add(&mut sum, weight, row);
        }
        sum
    }

    /// The contrast of the individuals in a cell.
    fn contrast_of(&self, cell: usize) -> f64 {
        if cell / 2 < self.n_compared_strata {
            0.5 - (cell % 2) as f64
        } else {
            0.0
        }
    }

    /// Logit of the probability of carriage in a cell.
    fn logit(&self, cell: usize, state: &State, model: Model) -> f64 {
        let contrast = self.contrast_of(cell);
        match model {
            Model::Complete(sign) if contrast != 0.0 => LOGIT * sign * contrast.signum(),
            _ => (state.alpha[cell / 2] + state.beta * contrast).clamp(-LOGIT, LOGIT),
        }
    }

    /// First guesses of who carries the marker, by the least number of reads of a carrier:
    /// those with two reads; everyone, and those without reads have lost it; or only those with
    /// many reads, and the others show strays. The first of them is apart, so there is always one.
    fn guesses(&self, depth: &[f64]) -> ((f64, State), Vec<(f64, State)>) {
        let many = depth.iter().copied().fold(0.0, f64::max) / 4.0;
        let guess = |least: f64| {
            let mut sums = vec![[0.0f64; 2]; self.n_strata];
            let (mut reads, mut carriers) = (0.0, 0.0);
            for (i, &y) in depth.iter().enumerate() {
                let own = &mut sums[self.stratum[i]];
                own[1] += 1.0;
                if y >= least {
                    own[0] += 1.0;
                    carriers += 1.0;
                    reads += y * exp_certified(-self.log_size[i]);
                }
            }
            let mut theta = vec![0.0; self.q];
            theta[0] = ln_certified((reads / f64::max(carriers, 1.0)).max(0.3));
            let state = State {
                theta,
                alpha: sums
                    .iter()
                    .map(|sum| logit(sum[0] / sum[1], 0.03))
                    .collect(),
                beta: 0.0,
                carriage: vec![0.0; self.len()],
            };
            (least, state)
        };
        let [first, others @ ..] = GUESSES.map(guess);
        let mut others = Vec::from(others);
        if depth.iter().any(|&y| y >= 2.0 && y < many) {
            others.push(guess(many));
        }
        (first, others)
    }

    /// Fit the depth and the loads to the individuals with at least `least` reads.
    ///
    /// The few reads of a library that loses the marker look like strays as long as the loads
    /// are zero, so a guess about the carriers leads to its peak only with the loads that fit it.
    fn settle(&self, reads: &Reads, prior: &LoadPrior, least: f64, state: &mut State) {
        let mut terms = vec![Term::default(); self.len()];
        for _ in 0..SETTLE_ROUNDS {
            for (i, term) in terms.iter_mut().enumerate() {
                if reads.depth[i] >= least {
                    let mean = exp_certified(self.log_mean(i, state));
                    let over = 1.0 + mean / reads.size;
                    term.depth = (reads.depth[i] - mean) / over;
                    term.expected[0] = mean / over;
                }
            }
            // Without a term for the carriage, the depth and the loads have a block of their own
            let (mut step, mut hess) = self.slopes(prior, Model::Null, state, &terms, false);
            let m = step.len();
            if cholesky(&mut hess, m).is_none() {
                return;
            }
            cholesky_solve(&hess, &mut step, m);
            step[self.q..].fill(0.0);
            let longest = step.iter().fold(0.0f64, |top, s| top.max(s.abs()));
            *state = self.moved(reads, state, &step, 1.0 / longest.max(1.0));
            if longest < 0.1 {
                return;
            }
        }
    }

    /// Upper bound of the logarithm of the depth, from the deepest individual.
    fn most(&self, depth: &[f64]) -> f64 {
        let in_typical = depth
            .iter()
            .zip(&self.log_size)
            .map(|(y, size)| y * exp_certified(-size));
        ln_certified(in_typical.fold(1.0, f64::max)) + DEPTH_ABOVE_READS
    }

    /// Logarithm of the expected depth of an individual that carries the marker.
    fn log_mean(&self, i: usize, state: &State) -> f64 {
        let x = &self.x[i * self.q..(i + 1) * self.q];
        let linear: f64 = x.iter().zip(&state.theta).map(|(x, t)| x * t).sum();
        (self.log_size[i] + linear).clamp(-8.0, 12.0)
    }

    /// Logarithm of the likelihood with its penalties, and its derivatives for each individual.
    fn evaluate(
        &self,
        reads: &Reads,
        prior: &LoadPrior,
        model: Model,
        state: &mut State,
        terms: &mut [Term],
        trial: &mut Trial,
    ) -> f64 {
        let Trial {
            log_size,
            bulk,
            shares,
            log_means,
            means,
        } = trial;
        let (ln_size, bulk) = (*log_size, *bulk);
        for (cell, share) in shares.iter_mut().enumerate() {
            let logit = self.logit(cell, state, model);
            let (up, down) = (exp_certified(-logit), exp_certified(logit));
            *share = (1.0 / (1.0 + up), -ln1p_certified(up), -ln1p_certified(down));
        }
        for (i, log_mean) in log_means.iter_mut().enumerate() {
            *log_mean = self.log_mean(i, state);
        }
        exp_certified_slice(log_means, means);
        let mut total = Sum2::new();
        for (i, term) in terms.iter_mut().enumerate() {
            let y = reads.depth[i];
            let (eta, mean) = (log_means[i], means[i]);
            let spread = ln1p_certified(mean / reads.size);
            let (share, ln_share, ln_rest) = shares[self.cell[i]];
            let with =
                reads.constant[i] - reads.size * spread + y * (eta - ln_size - spread) + ln_share;
            let (stray, slope_without, bend_without, info_without) =
                stray_terms(y, reads.factorial[i], mean, bulk);
            let without = ln_rest + stray;
            // Beyond this difference the smaller term is lost in rounding
            let (carriage, own) = match with - without {
                gap if gap > 37.0 => (1.0, with),
                gap if gap < -37.0 => (0.0, without),
                gap => {
                    let odds = exp_certified(-gap);
                    (1.0 / (1.0 + odds), with + ln1p_certified(odds))
                }
            };
            total.add(own);
            state.carriage[i] = carriage;

            let rest = 1.0 - carriage;
            let over = 1.0 + mean / reads.size;
            let slope_with = (y - mean) / over;
            let apart = slope_with - slope_without;
            let both = carriage * rest;
            let bend_with = mean * (1.0 + y / reads.size) / (over * over);
            term.depth = carriage * slope_with + rest * slope_without;
            term.share = carriage - share;
            term.exact = [
                carriage * bend_with + rest * bend_without - both * apart * apart,
                -both * apart,
                share * (1.0 - share) - both,
            ];
            term.expected = [
                carriage * mean / over + rest * info_without,
                0.0,
                share * (1.0 - share),
            ];
        }
        total.value() - prior.penalty(&state.theta[1..]) - ridge(state)
    }

    /// Gradient and information, over the depth, the loads, the strata and the contrast. The
    /// lower triangle is filled.
    ///
    /// The exact information leads to the peak in a few steps, but far from it the matrix may
    /// not be positive. The expected one, for known carriers, always is.
    fn slopes(
        &self,
        prior: &LoadPrior,
        model: Model,
        state: &State,
        terms: &[Term],
        exact: bool,
    ) -> (Vec<f64>, Vec<f64>) {
        let (q, k) = (self.q, self.n_strata);
        let m = match model {
            Model::Null => q + k,
            Model::Free => q + k + 1,
            Model::Complete(_) if k > self.n_compared_strata => q + k,
            Model::Complete(_) => q,
        };
        // Complete linkage leaves nothing to fit in the strata of both groups
        let settled = match model {
            Model::Complete(_) => self.n_compared_strata,
            _ => 0,
        };
        let pick = |term: &Term| if exact { term.exact } else { term.expected };
        let depth = self.information(terms.iter().map(|term| pick(term)[0]));
        let mut grad = vec![0.0; m];
        let mut mixed = vec![0.0; 2 * k * q];
        let mut cells = vec![(0.0, 0.0); 2 * k];
        for ((term, x), &cell) in terms.iter().zip(self.x.chunks_exact(q)).zip(&self.cell) {
            let [_, cross, share] = pick(term);
            add(&mut grad[..q], term.depth, x);
            cells[cell].0 += term.share;
            cells[cell].1 += share;
            if cross != 0.0 {
                add(&mut mixed[cell * q..(cell + 1) * q], cross, x);
            }
        }
        let mut hess = vec![0.0; m * m];
        for a in 0..q {
            let row = a * (a + 1) / 2;
            hess[a * m..=a * m + a].copy_from_slice(&depth[row..=row + a]);
        }
        hess[0] += WEAK;
        grad[0] -= WEAK * state.theta[0];
        let r = q - 1;
        for a in 0..r {
            for b in 0..r {
                let precision = prior.precision[a * r + b];
                grad[a + 1] -= precision * state.theta[b + 1];
                if b <= a {
                    hess[(a + 1) * m + b + 1] += precision;
                }
            }
        }
        if m > q {
            for (cell, &(slope, bend)) in cells.iter().enumerate().skip(2 * settled) {
                let own = q + cell / 2;
                grad[own] += slope;
                hess[own * m + own] += bend;
                for a in 0..q {
                    hess[own * m + a] += mixed[cell * q + a];
                }
                if model == Model::Free {
                    let (last, g) = (q + k, self.contrast_of(cell));
                    grad[last] += g * slope;
                    hess[last * m + own] += g * bend;
                    hess[last * m + last] += g * g * bend;
                    for a in 0..q {
                        hess[last * m + a] += g * mixed[cell * q + a];
                    }
                }
            }
            for own in q..q + settled {
                hess[own * m + own] = 1.0;
            }
            for own in q + settled..m {
                let value = state.alpha.get(own - q).copied().unwrap_or(state.beta);
                grad[own] -= RIDGE * value;
                hess[own * m + own] += RIDGE;
            }
        }
        (grad, hess)
    }

    /// Newton's step, or one that surely leads upwards.
    ///
    /// Far from a peak the exact information is not positive. Then it is mixed with as little
    /// of the expected one as makes it so. The expected information alone would give the
    /// steps of an EM algorithm, which are many and small.
    fn step(
        &self,
        reads: &Reads,
        prior: &LoadPrior,
        model: Model,
        state: &State,
        terms: &[Term],
    ) -> Option<Vec<f64>> {
        let (mut grad, exact) = self.slopes(prior, model, state, terms, true);
        let m = grad.len();
        // A depth that would leave its bounds stays there, and the others move alone
        let bound = if grad[0] < 0.0 {
            LEAST_DEPTH
        } else {
            reads.most
        };
        let fixed = state.theta[0] == bound;
        if fixed {
            grad[0] = 0.0;
        }
        let solve = |mut hess: Vec<f64>| {
            if fixed {
                hess[0] = 1.0;
                (1..m).for_each(|a| hess[a * m] = 0.0);
            }
            cholesky(&mut hess, m)?;
            let mut step = grad.clone();
            cholesky_solve(&hess, &mut step, m);
            Some(step)
        };
        if let Some(step) = solve(exact.clone()) {
            return Some(step);
        }
        let (_, expected) = self.slopes(prior, model, state, terms, false);
        [0.1, 0.3, 0.6, 1.0].into_iter().find_map(|part| {
            let mixed = exact.iter().zip(&expected);
            solve(mixed.map(|(a, b)| a + part * (b - a)).collect())
        })
    }

    /// The state after a step. A long step is shortened as a whole, so it still leads upwards.
    fn moved(&self, reads: &Reads, state: &State, step: &[f64], part: f64) -> State {
        let mut next = state.clone();
        self.advance(reads, &mut next, step, part);
        next
    }

    fn advance(&self, reads: &Reads, next: &mut State, step: &[f64], part: f64) {
        let (depth, shares) = step.split_at(self.q);
        for (value, step) in next.theta.iter_mut().zip(depth) {
            *value += part * step;
        }
        next.theta[0] = next.theta[0].clamp(LEAST_DEPTH, reads.most);
        for (value, step) in next
            .alpha
            .iter_mut()
            .chain(std::iter::once(&mut next.beta))
            .zip(shares)
        {
            *value += part * step;
        }
    }

    /// Climb to the next peak of the likelihood, by Newton's method. Returns the logarithm of
    /// the likelihood without the loads, over which Laplace's method integrates.
    fn fit(&self, reads: &Reads, prior: &LoadPrior, model: Model, state: &mut State) -> f64 {
        let mut terms = vec![Term::default(); self.len()];
        let mut tried = terms.clone();
        let mut next = state.clone();
        let mut trial = Trial::new(self, reads);
        let mut like = self.evaluate(reads, prior, model, state, &mut terms, &mut trial);
        'climb: for _ in 0..MAX_ROUNDS {
            let Some(step) = self.step(reads, prior, model, state, &terms) else {
                break;
            };
            let (depth, shares) = step.split_at(self.q);
            let longest = |part: &[f64]| part.iter().fold(0.0f64, |top, s| top.max(s.abs()));
            let mut part = 1.0 / (longest(depth)).max(longest(shares) / 3.0).max(1.0);
            loop {
                // The likelihood overwrites every carriage probability. Only the
                // fitted parameters have to be restored for the next trial.
                next.theta.copy_from_slice(&state.theta);
                next.alpha.copy_from_slice(&state.alpha);
                next.beta = state.beta;
                self.advance(reads, &mut next, &step, part);
                let value = self.evaluate(reads, prior, model, &mut next, &mut tried, &mut trial);
                if value >= like {
                    let gain = value - like;
                    like = value;
                    std::mem::swap(state, &mut next);
                    std::mem::swap(&mut terms, &mut tried);
                    if gain < TOLERANCE {
                        break 'climb;
                    }
                    break;
                }
                part *= 0.5;
                if part < 1e-6 {
                    break 'climb;
                }
            }
        }
        let r = self.q - 1;
        let depth = self.information(terms.iter().map(|term| term.expected[0]));
        let mut inner = prior.precision.clone();
        for a in 0..r {
            // The first row and the first column belong to the depth
            let row = (a + 1) * (a + 2) / 2 + 1;
            add(&mut inner[a * r..=a * r + a], 1.0, &depth[row..=row + a]);
        }
        let curvature = cholesky(&mut inner, r).unwrap_or(0.0);
        like + ridge(state) + 0.5 * (prior.log_det - curvature)
    }

    /// Logistic coefficients from the responses alone.
    fn restart(&self, state: &mut State) {
        let mut sums = vec![[0.0f64; 2]; self.n_strata];
        for (i, &carriage) in state.carriage.iter().enumerate() {
            sums[self.stratum[i]][0] += carriage;
            sums[self.stratum[i]][1] += 1.0;
        }
        state.beta = 0.0;
        for (alpha, sum) in state.alpha.iter_mut().zip(&sums) {
            *alpha = logit(sum[0] / sum[1], 0.01);
        }
    }

    /// Peaks of the null and of the free model.
    ///
    /// The likelihood can have more than one peak. So each model starts from several first guesses,
    /// from the `known` peaks for another prior or size, and from the best solution of the
    /// other model.
    fn solve(&self, reads: &Reads, prior: &LoadPrior, known: Option<&[Peaks; 2]>) -> [Peaks; 2] {
        let models = [Model::Null, Model::Free];
        let fit = |model, mut state: State| {
            let like = self.fit(reads, prior, model, &mut state);
            (like, state)
        };
        let (mut guess, mut others) = self.guesses(reads.depth);
        for (least, state) in std::iter::once(&mut guess).chain(&mut others) {
            self.settle(reads, prior, *least, state);
        }
        let mut found = [0, 1].map(|k| {
            let climb = |(_, state): &(f64, State)| fit(models[k], state.clone());
            match known {
                Some(known) => {
                    let guesses = std::iter::once(&guess).chain(&others);
                    Peaks {
                        first: climb(&known[k].first),
                        others: known[k].others.iter().chain(guesses).map(climb).collect(),
                    }
                }
                None => Peaks {
                    first: climb(&guess),
                    others: others.iter().map(climb).collect(),
                },
            }
        });
        for (own, other) in [(1, 0), (0, 1)] {
            let mut state = found[other].highest().1.clone();
            self.restart(&mut state);
            found[own].others.push(fit(models[own], state));
        }
        found.map(Peaks::distinct)
    }

    /// Keep the p-value of every fit for correction. The complete-linkage
    /// model and the individual posteriors are needed only for the output.
    fn select(
        &self,
        depth: &[f64],
        exposure: &Exposure,
        threshold: Option<f64>,
    ) -> (f64, Option<Vec<Part>>) {
        let factorial: Vec<f64> = depth.iter().map(|&y| ln_gamma_certified(y + 1.0)).collect();
        let constants = SIZES.map(|size| {
            let base = ln_gamma_certified(size);
            depth
                .iter()
                .zip(&factorial)
                .map(|(&y, &f)| ln_gamma_certified(y + size) - base - f)
                .collect::<Vec<f64>>()
        });
        let most = self.most(depth);
        let settings: Vec<(Reads, &LoadPrior, f64)> = (0..SIZES.len())
            .flat_map(|k| exposure.priors.iter().rev().map(move |prior| (k, prior)))
            .map(|(k, prior)| {
                let reads = Reads {
                    depth,
                    factorial: &factorial,
                    constant: &constants[k],
                    size: SIZES[k],
                    most,
                };
                let weight = ln_certified(prior.share) + ln_certified(exposure.size_weights[k]);
                (reads, prior, weight)
            })
            .collect();

        let mut known: Option<[Peaks; 2]> = None;
        let mut parts: Vec<Part> = settings
            .iter()
            .map(|(reads, prior, weight)| {
                let found = self.solve(reads, prior, known.as_ref());
                let [(null, _), free] = known.insert(found).each_ref().map(Peaks::highest);
                Part {
                    null: null + weight,
                    // The null model is a case of the free one
                    free: free.0.max(*null) + weight,
                    complete: f64::NEG_INFINITY,
                    state: free.1.clone(),
                }
            })
            .collect();

        let free = over_parts(&parts, |part| part.free);
        let null = over_parts(&parts, |part| part.null);
        let p = stats::chi2_sf((2.0 * (free - null)).max(0.0), 1);
        // Neither correction can lower p. Keep values within rounding
        // distance of the cutoff for the final weighted BH comparison.
        if threshold.is_some_and(|limit| p - limit > 4.0 * f64::EPSILON) {
            return (p, None);
        }

        // Complete linkage means the group with the higher odds of carriage, over all parts
        let log_odds = sum_of(
            parts
                .iter()
                .map(|part| exp_certified(part.free - free) * part.state.beta),
        );
        let model = Model::Complete(if log_odds < 0.0 { -1.0 } else { 1.0 });
        let mut last: Option<State> = None;
        for (part, (reads, prior, weight)) in parts.iter_mut().zip(&settings) {
            for state in last.take().into_iter().chain([part.state.clone()]) {
                let mut state = state;
                let like = self.fit(reads, prior, model, &mut state) + weight;
                if like > part.complete {
                    part.complete = like;
                    last = Some(state);
                }
            }
        }
        (p, Some(parts))
    }

    #[cfg(test)]
    fn parts(&self, depth: &[f64], exposure: &Exposure) -> Vec<Part> {
        self.select(depth, exposure, None).1.unwrap()
    }

    #[cfg(test)]
    fn test(&self, depth: &[f64], exposure: &Exposure) -> CarriageFit {
        self.combine(&self.parts(depth, exposure))
    }

    fn combine(&self, parts: &[Part]) -> CarriageFit {
        let free = over_parts(parts, |part| part.free);
        let null = over_parts(parts, |part| part.null);
        let complete = over_parts(parts, |part| part.complete);
        let mut fit = CarriageFit {
            statistic: (2.0 * (free - null)).max(0.0),
            log_odds: 0.0,
            depth: 0.0,
            complete: (2.0 * (free - complete)).max(0.0),
            carriage: vec![0.0; self.len()],
        };
        for part in parts {
            let share = exp_certified(part.free - free);
            fit.log_odds += share * part.state.beta;
            fit.depth += share * exp_certified(part.state.theta[0]);
            for (sum, value) in fit.carriage.iter_mut().zip(&part.state.carriage) {
                *sum += share * value;
            }
        }
        fit
    }

    /// Lowest p-value of tests that take the depth at face value, at two depths, over all
    /// strata together and within strata. None of them has a correction for continuity.
    fn screen(&self, depths: &[u16], min_depth: u16) -> f64 {
        let mut lowest = 1.0f64;
        let all = self.n_compared_strata;
        let cutoffs = std::iter::once(1).chain((min_depth != 1).then_some(min_depth));
        for least in cutoffs {
            if all == 1 {
                // The pooled and stratified tables coincide.
                let mut counts = [[0u32; 2]; 2];
                for (i, &column) in self.compared().enumerate() {
                    let row = &mut counts[usize::from(self.contrast[i] < 0.0)];
                    row[0] += u32::from(depths[column] >= least);
                    row[1] += 1;
                }
                let [[a, n1], [b, n2]] = counts;
                let result = stats::cochran_mantel_haenszel(&[(a, b, n1, n2)], false);
                if result.n_informative_strata > 0 {
                    lowest = lowest.min(result.p_value);
                }
                continue;
            }
            let mut strata = vec![[0u32; 4]; all + 1];
            for (i, &column) in self.compared().enumerate() {
                let group = usize::from(self.contrast[i] < 0.0);
                let shows = u32::from(depths[column] >= least);
                for s in [self.stratum[i], all] {
                    strata[s][group] += shows;
                    strata[s][group + 2] += 1;
                }
            }
            let tables: Vec<(u32, u32, u32, u32)> =
                strata.iter().map(|t| (t[0], t[1], t[2], t[3])).collect();
            for part in [&tables[all..], &tables[..all]] {
                let result = stats::cochran_mantel_haenszel(part, false);
                if result.n_informative_strata > 0 {
                    lowest = lowest.min(result.p_value);
                }
            }
        }
        lowest
    }
}

fn logit(share: f64, least: f64) -> f64 {
    let share = share.clamp(least, 1.0 - least);
    ln_certified(share / (1.0 - share))
}

/// Stratum of each individual, by name.
pub type Strata = HashMap<String, String>;

/// Population map, and the stratum of each individual when there is one.
fn load_design(
    params: &CarriageParams,
) -> Result<(Popmap, Option<Strata>), Box<dyn std::error::Error>> {
    let path = Path::new(&params.popmap_file_path);
    let strata = params.strata_file_path.as_deref().map(Path::new);
    let mut three_columns = false;
    for line in std::io::BufReader::new(std::fs::File::open(path)?).lines() {
        let line = line?;
        if !line.is_empty() && !line.starts_with('#') {
            three_columns = line.split('\t').count() > 2;
            break;
        }
    }
    if strata.is_some() || three_columns {
        let (popmap, strata) = load_popmap_and_strata(path, strata)?;
        return Ok((popmap, Some(strata)));
    }
    Ok((Popmap::from_file(path)?, None))
}

/// Run `carriage` from file paths in `params`.
pub fn run(params: &CarriageParams) -> Result<(), Box<dyn std::error::Error>> {
    let (popmap, strata) = load_design(params)?;
    let config = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: false,
        min_depth: params.min_depth,
    };
    let stream =
        MarkersTableStream::open(Path::new(&params.markers_table_path), Some(&popmap), config)?;
    run_with_source(&stream, &popmap, strata.as_ref(), params)
}

struct CarriageRow {
    id: String,
    sequence: String,
    shows: [u32; 2],
    carry: [f64; 2],
    unsure: f64,
    fit: CarriageFit,
}

struct Association {
    p: f64,
    row: Option<Box<CarriageRow>>,
}

/// The individuals of both groups, and after them those of neither unless they are left out.
///
/// An individual without a stratum is not compared when the others have one.
fn compared_and_others(
    names: &[String],
    popmap: &Popmap,
    groups: &GroupConfig,
    strata: Option<&Strata>,
    exposure: &Exposure,
    params: &CarriageParams,
) -> Design {
    let contrast = |name: &String| match popmap.get_group(name) {
        Some(group) if group == groups.group1 => 0.5,
        Some(group) if group == groups.group2 => -0.5,
        _ => 0.0,
    };
    let label = |name: &String| match strata {
        Some(strata) => strata.get(name).map(String::as_str),
        None => Some(""),
    };
    let mut compared = Vec::new();
    let mut others = Vec::new();
    for (column, name) in names.iter().enumerate() {
        if exposure.size[column] == 0.0 {
            continue;
        }
        match (contrast(name), label(name)) {
            (contrast, Some(label)) if contrast != 0.0 => compared.push((column, contrast, label)),
            (_, label) => {
                others.push((column, 0.0, label.unwrap_or("")));
            }
        }
    }
    if params.tested_only {
        others.clear();
    }

    let mut design = Design {
        columns: Vec::new(),
        contrast: Vec::new(),
        stratum: Vec::new(),
        n_strata: 0,
        n_compared_strata: 0,
        cell: Vec::new(),
        log_size: Vec::new(),
        x: Vec::new(),
        products: Vec::new(),
        q: 1,
    };
    let r = exposure.n_axes;
    let mut x = Vec::new();
    for individuals in [compared, others] {
        design.n_compared_strata = design.n_strata;
        let mut labels: Vec<&str> = Vec::new();
        for (column, contrast, label) in individuals {
            let known = labels.iter().position(|known| *known == label);
            let own = design.n_compared_strata + known.unwrap_or(labels.len());
            if known.is_none() {
                labels.push(label);
            }
            design.columns.push(column);
            design.contrast.push(contrast);
            design.stratum.push(own);
            design.cell.push(2 * own + usize::from(contrast < 0.0));
            design.log_size.push(ln_certified(exposure.size[column]));
            x.push(1.0);
            x.extend_from_slice(&exposure.axes[column * r..(column + 1) * r]);
        }
        design.n_strata += labels.len();
    }
    design.set_axes(x, r + 1);
    design
}

/// Number of markers with a rare p-value that are no hits, and how many times as many these are as
/// chance gives. The hits stay out, so that a trait with many linked markers does not count.
fn excess_of_rare(p_values: &[(f64, u64)], tested: u64, threshold: f64) -> (u64, f64) {
    let rare = p_values
        .iter()
        .filter(|&&(p, _)| p < RARE && stats::bonferroni_correct(p, tested) >= threshold)
        .map(|&(_, count)| count)
        .sum();
    (rare, rare as f64 / (RARE * tested.max(1) as f64))
}

/// Run `carriage` against an open marker stream, which has to store depths and sequences.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    strata: Option<&Strata>,
    params: &CarriageParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &source.header().columns[2..])?;
    let names = &source.header().columns[2..];
    if params.min_depth == 0 {
        return Err("carriage: min-depth must be positive".into());
    }
    if !(params.threshold > 0.0 && params.threshold <= 1.0) {
        return Err("carriage: threshold must be in (0, 1]".into());
    }
    if !(params.screen > 0.0 && params.screen <= 1.0) {
        return Err("carriage: screen must be in (0, 1]".into());
    }
    if params.exposure.panel_size == 0 || params.exposure.max_axes > 10 {
        return Err("carriage: use a positive panel size and 0 to 10 exposure axes".into());
    }

    let mut members = [Vec::new(), Vec::new()];
    for (i, name) in names.iter().enumerate() {
        for (g, group) in [&groups.group1, &groups.group2].into_iter().enumerate() {
            if popmap.get_group(name) == Some(group.as_str()) {
                if strata.is_some_and(|strata| !strata.contains_key(name)) {
                    return Err(format!("carriage: missing stratum for {name}").into());
                }
                members[g].push(i);
            }
        }
    }
    let exposure = Exposure::learn_for(source, &params.exposure, &members)?;
    for (i, name) in names.iter().enumerate() {
        if exposure.size[i] == 0.0 {
            eprintln!("warning: carriage: excluding {name}, no reads in the table");
        }
    }
    if exposure.n_axes == 0 {
        eprintln!(
            "warning: carriage: no exposure axes from {} shared markers. Only library sizes are in use",
            exposure.n_panel
        );
    }

    let design = compared_and_others(names, popmap, &groups, strata, &exposure, params);
    let totals = [0.5, -0.5].map(|sign| design.contrast.iter().filter(|&&g| g == sign).count());
    if totals.contains(&0) {
        return Err("carriage: both groups need individuals with reads".into());
    }
    let mut present = vec![[false; 2]; design.n_compared_strata];
    for (i, _) in design.compared().enumerate() {
        present[design.stratum[i]][usize::from(design.contrast[i] < 0.0)] = true;
    }
    if !present.contains(&[true, true]) {
        return Err("carriage: no stratum contains both groups with reads".into());
    }

    if totals.iter().any(|&n| n < 20) {
        eprintln!(
            "warning: carriage: group sizes {} and {}. With fewer than 20 individuals in a group the chi-squared approximation can give too many small p-values. Check hits with independent samples",
            totals[0], totals[1]
        );
    }

    let explained = design.explained_by_axes();
    if explained > ENTANGLED {
        eprintln!(
            "warning: carriage: exposure axes explain {:.0}% of the difference between {} and {}. Library effects and biological dosage can both give this pattern. Check the result with --max-axes 0 and in independent libraries",
            100.0 * explained,
            groups.group1,
            groups.group2
        );
    }

    let visible = AtomicU64::new(0);
    let eligible = AtomicU64::new(0);
    let fitted = AtomicU64::new(0);
    let evaluate = |marker: &crate::marker::Marker| -> Option<Association> {
        // Match the first pass of signif, including rows shown only by a third group.
        if marker.n_individuals == 0 {
            return None;
        }
        visible.fetch_add(1, Ordering::Relaxed);
        let depths = &marker.individual_depths;
        let own = design.compared().map(|&column| depths[column]);
        if !own.clone().any(|d| d >= params.min_depth) {
            return None;
        }
        if params.screen < 1.0
            && own.clone().filter(|&d| d > 0).take(LEAST_CARRIERS).count() < LEAST_CARRIERS
        {
            return None;
        }
        // Count before the contrast screen. The fit count depends on the
        // labels, even when depth and sample membership stay fixed.
        eligible.fetch_add(1, Ordering::Relaxed);
        if params.screen < 1.0 && design.screen(depths, params.min_depth) >= params.screen {
            return None;
        }
        let columns = design.columns.iter();
        let depth: Vec<f64> = columns.map(|&column| f64::from(depths[column])).collect();
        let limit = (!params.emit_all).then_some(params.threshold);
        let (p, parts) = design.select(&depth, &exposure, limit);
        let done = fitted.fetch_add(1, Ordering::Relaxed) + 1;
        if done.is_multiple_of(50_000) {
            eprintln!(
                "carriage: {done} markers fitted, {} visible so far",
                visible.load(Ordering::Relaxed)
            );
        }
        let row = parts.map(|parts| {
            let mut fit = design.combine(&parts);
            let mut shows = [0; 2];
            let mut carry = [0.0; 2];
            let mut unsure = 0.0;
            for ((d, &g), &value) in own.zip(&design.contrast).zip(&fit.carriage) {
                let group = usize::from(g < 0.0);
                shows[group] += u32::from(d >= params.min_depth);
                carry[group] += value;
                unsure += 4.0 * value * (1.0 - value);
            }
            if params.carriers_file_path.is_none() {
                fit.carriage = Vec::new();
            }
            Box::new(CarriageRow {
                id: marker.id.clone(),
                sequence: marker.sequence.clone(),
                shows,
                carry,
                unsure,
                fit,
            })
        });
        Some(Association { p, row })
    };
    #[cfg(feature = "parallel")]
    let rows: Vec<Association> = source.par_filter_map_collect(evaluate)?;
    #[cfg(not(feature = "parallel"))]
    let rows: Vec<Association> = {
        let mut rows = Vec::new();
        source.for_each(|marker| rows.extend(evaluate(marker)))?;
        rows
    };
    let visible = visible.into_inner();
    let eligible = eligible.into_inner();
    let tested = source.n_tests(visible);

    // Markers that were not fitted count as tested, with a p-value of one.
    let mut p_values: Vec<(f64, u64)> = rows.iter().map(|row| (row.p, 1)).collect();
    p_values.push((1.0, tested - rows.len() as u64));
    let q_values = stats::benjamini_hochberg_weighted(&p_values);

    let (rare, excess) = excess_of_rare(&p_values, tested, params.threshold);
    // The original test count belongs in both corrections. For a diagnostic
    // also use the rows that have enough reads to enter the screen.
    let excess_eligible = rare as f64 / (RARE * eligible.max(1) as f64);
    if tested as f64 * RARE <= params.threshold || eligible == 0 {
        eprintln!(
            "warning: carriage: no rare non-hit can be counted with {tested} tests, {eligible} eligible markers and this threshold. A zero excess is uninformative"
        );
    } else if rare >= LEAST_RARE && excess_eligible > MANY_RARE {
        eprintln!(
            "warning: carriage: {rare} markers below p = {RARE} miss the Bonferroni cutoff. This is {excess_eligible:.1} times the baseline among {eligible} eligible markers ({excess:.1} across all tests). Check families, libraries and genomic positions"
        );
    }

    let mut output = std::io::BufWriter::new(std::fs::File::create(&params.output_file_path)?);
    writeln!(
        output,
        "#source:rsx-carriage;min_depth:{};n_strata:{};threshold:{};screen:{};n_axes:{};n_panel:{};axes_explain:{:.2};excess:{:.2};group1:{};group2:{};n_group1:{};n_group2:{};n_others:{};n_tested:{};n_fitted:{};n_visible:{visible};n_eligible:{eligible};n_rare:{rare};excess_eligible:{excess_eligible:.2};n_markers:{tested}",
        params.min_depth,
        design.n_compared_strata,
        Cg(params.threshold),
        Cg(params.screen),
        exposure.n_axes,
        exposure.n_panel,
        explained,
        excess,
        groups.group1,
        groups.group2,
        totals[0],
        totals[1],
        design.len() - totals[0] - totals[1],
        tested,
        rows.len()
    )?;
    writeln!(
        output,
        "id\tsequence\t{0}_Present\t{1}_Present\t{0}_Carriers\t{1}_Carriers\tUnsure\tDepth\tLog_OR\tLR\tP\tCorrectedP\tQ\tSignif\tComplete_LR\tComplete_P",
        groups.group1, groups.group2
    )?;
    let mut carriers = match &params.carriers_file_path {
        Some(path) => {
            let mut file = std::io::BufWriter::new(std::fs::File::create(path)?);
            write!(file, "id")?;
            for &column in &design.columns {
                write!(file, "\t{}", names[column])?;
            }
            writeln!(file)?;
            Some(file)
        }
        None => None,
    };
    // One parameter for each stratum and one for the difference are fixed at a bound
    let complete_df = design.n_compared_strata as u32 + 1;
    for ((row, &(p, _)), &q) in rows.iter().zip(&p_values).zip(&q_values) {
        let corrected = stats::bonferroni_correct(p, tested);
        if !params.emit_all && q >= params.threshold {
            continue;
        }
        let row = row
            .row
            .as_ref()
            .ok_or("carriage: adjusted p-value below its raw bound")?;
        let fit = &row.fit;
        let carry = row.carry;
        let unsure = row.unsure;
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.id,
            row.sequence,
            row.shows[0],
            row.shows[1],
            carry[0],
            carry[1],
            unsure,
            fit.depth,
            fit.log_odds,
            Cg(fit.statistic),
            Cg(p),
            Cg(corrected),
            Cg(q),
            if corrected < params.threshold {
                "True"
            } else {
                "False"
            },
            Cg(fit.complete),
            Cg(stats::chi2_sf(fit.complete, complete_df)),
        )?;
        if let Some(file) = &mut carriers {
            write!(file, "{}", row.id)?;
            for value in &fit.carriage {
                write!(file, "\t{value:.3}")?;
            }
            writeln!(file)?;
        }
    }
    output.flush()?;
    if let Some(mut file) = carriers {
        file.flush()?;
    }
    if let Some(path) = &params.exposure_file_path {
        write_exposure(path, names, &exposure)?;
    }
    Ok(())
}

fn write_exposure(path: &str, names: &[String], exposure: &Exposure) -> std::io::Result<()> {
    let mut file = std::io::BufWriter::new(std::fs::File::create(path)?);
    write!(file, "individual\tsize_factor")?;
    for k in 1..=exposure.n_axes {
        write!(file, "\taxis_{k}")?;
    }
    writeln!(file)?;
    for (i, name) in names.iter().enumerate() {
        write!(file, "{name}\t{:.4}", exposure.size[i])?;
        for value in &exposure.axes[i * exposure.n_axes..(i + 1) * exposure.n_axes] {
            write!(file, "\t{value:.4}")?;
        }
        writeln!(file)?;
    }
    file.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    impl Design {
        fn terms(
            &self,
            reads: &Reads,
            prior: &LoadPrior,
            model: Model,
            state: &mut State,
            terms: &mut [Term],
        ) -> f64 {
            self.evaluate(
                reads,
                prior,
                model,
                state,
                terms,
                &mut Trial::new(self, reads),
            )
        }
    }

    fn design(groups: &[f64], strata: &[usize]) -> Design {
        Design {
            columns: (0..groups.len()).collect(),
            contrast: groups.to_vec(),
            stratum: strata.to_vec(),
            n_strata: strata.iter().max().unwrap() + 1,
            n_compared_strata: strata
                .iter()
                .zip(groups)
                .filter(|(_, g)| **g != 0.0)
                .map(|(s, _)| s + 1)
                .max()
                .unwrap(),
            cell: strata
                .iter()
                .zip(groups)
                .map(|(s, &g)| 2 * s + usize::from(g < 0.0))
                .collect(),
            log_size: vec![0.0; groups.len()],
            x: vec![1.0; groups.len()],
            products: vec![1.0; groups.len()],
            q: 1,
        }
    }

    #[test]
    fn spillover_derivatives_agree_with_the_likelihood() {
        let step = 1e-4;
        for bulk in [false, true] {
            for y in [0.0, 1.0, 4.0, 80.0] {
                for mean in [10.0, 250.0, 2000.0, 20_000.0] {
                    let log_f = ln_gamma_certified(y + 1.0);
                    let at = |t: f64| stray_terms(y, log_f, mean * t.exp(), bulk);
                    let (_, slope, bend, info) = at(0.0);
                    let (plus, dp, _, _) = at(step);
                    let (minus, dm, _, _) = at(-step);
                    assert!(info.is_finite() && info >= 0.0);
                    let numerical = (plus - minus) / (2.0 * step);
                    assert!((numerical - slope).abs() < 1e-6 * (1.0 + slope.abs()));
                    let numerical = (dm - dp) / (2.0 * step);
                    assert!((numerical - bend).abs() < 1e-6 * (1.0 + bend.abs()));
                }
            }
        }
    }

    #[test]
    fn a_clean_library_can_lack_even_the_deepest_marker() {
        let groups = [0.5, 0.5, 0.5, 0.5, -0.5, -0.5, -0.5, -0.5];
        let design = design(&groups, &[0; 8]);
        for y in [2000.0, 20_000.0, f64::from(u16::MAX)] {
            let mut reads = [0.0; 8];
            reads[..4].fill(y);
            let fit = design.test(&reads, &Exposure::flat(vec![1.0; 8]));
            assert!(fit.carriage[..4].iter().all(|&p| p > 0.999));
            assert!(fit.carriage[4..].iter().all(|&p| p < 0.001));
            assert!((fit.depth / y - 1.0).abs() < 0.01, "{fit:?}");
            assert!(
                (fit.statistic - 16.0 * std::f64::consts::LN_2).abs() < 0.1,
                "{fit:?}"
            );
        }
    }

    /// With deep reads the carriage is known, so the statistic is that of the G test.
    #[test]
    fn deep_reads_give_the_g_statistic() {
        let groups: Vec<f64> = (0..40).map(|i| if i < 20 { 0.5 } else { -0.5 }).collect();
        let design = design(&groups, &[0; 40]);
        // 16 of 20 in the first group and 5 of 20 in the second
        let depth: Vec<f64> = (0..40)
            .map(|i| if i % 20 < [16, 5][i / 20] { 60.0 } else { 0.0 })
            .collect();
        let fit = design.test(&depth, &Exposure::flat(vec![1.0; 40]));
        let g: f64 = 2.0
            * [(16.0, 10.5), (4.0, 9.5), (5.0, 10.5), (15.0, 9.5)]
                .iter()
                .map(|&(seen, expected): &(f64, f64)| seen * (seen / expected).ln())
                .sum::<f64>();
        assert!((fit.statistic - g).abs() < 0.01, "{} {g}", fit.statistic);
        let odds = (16.0f64 / 4.0 / (5.0 / 15.0)).ln();
        assert!((fit.log_odds - odds).abs() < 0.02, "{}", fit.log_odds);
        let carriers: f64 = fit.carriage.iter().sum();
        assert!((carriers - 21.0).abs() < 1e-3);
        assert!(stats::chi2_sf(fit.complete, 2) < 1e-9);

        // Individuals of neither group say nothing about the difference
        let (mut groups, mut strata, mut depth) = (groups, vec![0; 40], depth);
        for i in 0..12 {
            groups.push(0.0);
            strata.push(1);
            depth.push([60.0, 0.0, 0.0][i % 3]);
        }
        let design = self::design(&groups, &strata);
        let more = design.test(&depth, &Exposure::flat(vec![1.0; 52]));
        assert!((more.statistic - g).abs() < 0.01, "{} {g}", more.statistic);
        assert!((more.log_odds - odds).abs() < 0.02, "{}", more.log_odds);
        assert!((more.complete - fit.complete).abs() < 0.05);
    }

    /// Two libraries go with the two groups, and the second one loses the marker nearly always.
    /// Individuals of neither group show the same loss, so it is no difference in carriage.
    #[test]
    fn others_tell_a_lost_marker_from_a_missing_one() {
        let groups: Vec<f64> = (0..72)
            .map(|i| [0.5, -0.5, 0.0, 0.0, 0.0, 0.0][i / 12])
            .collect();
        let strata: Vec<usize> = (0..72).map(|i| usize::from(i >= 24)).collect();
        let few = [0.0, 1.0, 0.0, 1.0, 1.0, 2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 1.0];
        let depth: Vec<f64> = (0..72)
            .map(|i| if (i / 12) % 2 == 0 { 20.0 } else { few[i % 12] })
            .collect();
        let mut exposure = Exposure::flat(vec![1.0; 72]);
        exposure.n_axes = 1;
        exposure.priors = vec![LoadPrior {
            share: 1.0,
            precision: vec![25.0],
            log_det: 25.0f64.ln(),
        }];
        let [alone, together] = [24, 72].map(|n| {
            let mut design = design(&groups[..n], &strata[..n]);
            let x = (0..n).flat_map(|i| [1.0, [1.0, -1.0][(i / 12) % 2]]);
            design.set_axes(x.collect(), 2);
            design.test(&depth[..n], &exposure).statistic
        });
        assert!(alone > 10.0, "{alone}");
        assert!(together < 1.0, "{together}");
    }

    /// Individuals who could not have shown the marker are no evidence for its absence.
    #[test]
    fn shallow_individuals_add_nothing() {
        // The first group is deep and carries the marker; the second has no reads at all
        let groups: Vec<f64> = (0..24).map(|i| if i < 12 { 0.5 } else { -0.5 }).collect();
        let mut design = design(&groups, &[0; 24]);
        let depth: Vec<f64> = (0..24).map(|i| if i < 12 { 20.0 } else { 0.0 }).collect();
        let known = design.test(&depth, &Exposure::flat(vec![1.0; 24]));
        assert!(known.statistic > 30.0);
        assert!(known.complete < 0.1);
        // Without a read, a carrier loses as much log-likelihood as it expects reads, so the
        // statistic stays below twice the reads that the second group expects together
        for size in [0.005f64, 0.0005] {
            design.log_size[12..].fill(size.ln());
            let shallow = design.test(&depth, &Exposure::flat(vec![1.0; 24]));
            let expected = 12.0 * 20.0 * size;
            assert!(shallow.statistic < 2.0 * expected, "{}", shallow.statistic);
        }
    }

    /// Sixty individuals of two groups with one axis that goes with the group, as a library
    /// does, and markers that leave room for two readings: few carriers, or many with few reads.
    /// There can be others of neither group.
    struct Simulated {
        design: Design,
        exposure: Exposure,
        state: u64,
    }

    impl Simulated {
        fn new(others: usize) -> Self {
            let n = 60 + others;
            let groups: Vec<f64> = (0..n).map(|i| [0.5, -0.5, 0.0][(i / 30).min(2)]).collect();
            let strata: Vec<usize> = (0..n)
                .map(|i| if i < 60 { (i / 10) % 2 } else { 2 })
                .collect();
            let mut design = design(&groups, &strata);
            let x = (0..n)
                .flat_map(|i| {
                    let sign = if i % 5 < 3 { 1.0 } else { -1.0 };
                    [1.0, if (30..60).contains(&i) { -sign } else { sign }]
                })
                .collect();
            design.set_axes(x, 2);
            let mut exposure = Exposure::flat(vec![1.0; n]);
            exposure.n_axes = 1;
            exposure.priors = [(0.6, 0.1f64), (0.3, 0.5), (0.1, 2.0)]
                .into_iter()
                .map(|(share, spread)| LoadPrior {
                    share,
                    precision: vec![1.0 / (spread * spread)],
                    log_det: -2.0 * spread.ln(),
                })
                .collect();
            Self {
                design,
                exposure,
                state: 5,
            }
        }

        fn uniform(&mut self) -> f64 {
            self.state = self
                .state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (self.state >> 33) as f64 / (1u64 << 31) as f64
        }

        fn marker(&mut self) -> Vec<f64> {
            let depth = 0.5 + 12.0 * self.uniform();
            let (load, share) = (3.0 * self.uniform() - 1.5, self.uniform());
            (0..self.design.len())
                .map(|i| {
                    if self.uniform() > share {
                        return 0.0;
                    }
                    let mean = depth * (load * self.design.x[2 * i + 1]).exp();
                    let (mut product, mut count) = (self.uniform(), 0.0);
                    while product > (-mean).exp() && count < 200.0 {
                        product *= self.uniform();
                        count += 1.0;
                    }
                    count
                })
                .collect()
        }

        fn guess(&mut self) -> State {
            State {
                theta: vec![4.0 * self.uniform() - 1.0, 4.0 * self.uniform() - 2.0],
                alpha: (0..self.design.n_strata)
                    .map(|_| 6.0 * self.uniform() - 3.0)
                    .collect(),
                beta: 8.0 * self.uniform() - 4.0,
                carriage: vec![0.0; self.design.len()],
            }
        }
    }

    /// Call `each` with the reads and the prior of every size and prior of a marker.
    fn for_each_part(
        design: &Design,
        depth: &[f64],
        exposure: &Exposure,
        mut each: impl FnMut(&Reads, &LoadPrior),
    ) {
        let factorial: Vec<f64> = depth.iter().map(|&y| libm::lgamma(y + 1.0)).collect();
        for size in SIZES {
            let constant: Vec<f64> = depth
                .iter()
                .zip(&factorial)
                .map(|(&y, &f)| libm::lgamma(y + size) - libm::lgamma(size) - f)
                .collect();
            let reads = Reads {
                depth,
                factorial: &factorial,
                constant: &constant,
                size,
                most: design.most(depth),
            };
            for prior in exposure.priors.iter().rev() {
                each(&reads, prior);
            }
        }
    }

    #[test]
    fn slopes_are_those_of_the_likelihood() {
        let mut both = [0, 20].map(Simulated::new);
        for round in 0..30 {
            let data = &mut both[round % 2];
            let (depth, state) = (data.marker(), data.guess());
            let (design, exposure) = (&data.design, &data.exposure);
            for_each_part(design, &depth, exposure, |reads, prior| {
                for model in [Model::Null, Model::Free, Model::Complete(1.0)] {
                    let slopes = |state: &State| {
                        let mut terms = vec![Term::default(); design.len()];
                        let mut state = state.clone();
                        let like = design.terms(reads, prior, model, &mut state, &mut terms);
                        let (grad, hess) = design.slopes(prior, model, &state, &terms, true);
                        (like, grad, hess)
                    };
                    let mut state = state.clone();
                    if model != Model::Free {
                        state.beta = 0.0;
                    }
                    let (_, grad, hess) = slopes(&state);
                    let m = grad.len();
                    // Complete linkage fixes the coefficients of the strata of both groups
                    let fixed =
                        |a: usize| matches!(model, Model::Complete(_)) && (2..2 + 2).contains(&a);
                    for a in (0..m).filter(|&a| !fixed(a)) {
                        let mut step = vec![0.0; m];
                        step[a] = 1e-5;
                        let [(up, up_grad, _), (down, down_grad, _)] = [1.0, -1.0]
                            .map(|part| slopes(&design.moved(reads, &state, &step, part)));
                        let slope = (up - down) / 2e-5;
                        assert!((slope - grad[a]).abs() < 1e-4 * (1.0 + slope.abs()));
                        for b in 0..=a {
                            let bend = (down_grad[b] - up_grad[b]) / 2e-5;
                            let own = hess[a * m + b];
                            assert!((bend - own).abs() < 1e-4 * (1.0 + bend.abs()));
                        }
                    }
                }
            });
        }
    }

    /// Logarithm of the likelihood of a marker with its loads integrated out on a grid, from the
    /// formulas of the module page. `shares` are the probabilities of carriage.
    fn integrated(
        data: &Simulated,
        depth: &[f64],
        (size, spread): (f64, f64),
        log_depth: f64,
        shares: &[f64],
    ) -> f64 {
        let ln_prob = |y: f64, mean: f64| {
            libm::lgamma(y + size) - libm::lgamma(size) - libm::lgamma(y + 1.0)
                + size * (size / (size + mean)).ln()
                + y * (mean / (size + mean)).ln()
        };
        let step = 0.04;
        let sums = (-150..=150).map(|k| {
            let load = step * f64::from(k);
            let of_reads: f64 = depth
                .iter()
                .zip(shares)
                .enumerate()
                .map(|(i, (&y, share))| {
                    let mean = (log_depth + load * data.design.x[2 * i + 1]).exp();
                    let of_carrier = ln_prob(y, mean).exp();
                    let stray = STRAY_SHARE * mean + STRAY_FLOOR;
                    let of_stray = (y * stray.ln() - stray - libm::lgamma(y + 1.0)).exp();
                    (share * of_carrier + (1.0 - share) * of_stray).ln()
                })
                .sum();
            let of_load = -0.5 * (load / spread).powi(2)
                - (spread * (2.0 * std::f64::consts::PI).sqrt()).ln();
            of_reads + of_load + step.ln()
        });
        log_sum_exp_certified(&sums.collect::<Vec<f64>>())
    }

    /// Laplace's method gives nearly the same statistic as a sum over a grid of loads.
    #[test]
    fn statistic_is_that_of_integrated_loads() {
        let mut both = [0, 20].map(Simulated::new);
        let (mut largest, mut compared) = (0.0f64, 0);
        for round in 0..24 {
            let data = &mut both[round % 2];
            let depth = data.marker();
            let (design, exposure) = (&data.design, &data.exposure);
            if depth.iter().filter(|&&y| y > 0.0).count() < LEAST_CARRIERS {
                continue;
            }
            let (mut null, mut free) = (Vec::new(), Vec::new());
            for_each_part(design, &depth, exposure, |reads, prior| {
                let peaks = design.solve(reads, prior, None);
                let weight = prior.share.ln();
                for ((model, own), peaks) in [(Model::Null, &mut null), (Model::Free, &mut free)]
                    .into_iter()
                    .zip(&peaks)
                {
                    let state = &peaks.highest().1;
                    let shares: Vec<f64> = design
                        .cell
                        .iter()
                        .map(|&cell| 1.0 / (1.0 + (-design.logit(cell, state, model)).exp()))
                        .collect();
                    let spread = prior.precision[0].powf(-0.5);
                    let form = (reads.size, spread);
                    own.push(weight + integrated(data, &depth, form, state.theta[0], &shares));
                }
            });
            let top = log_sum_exp_certified;
            let summed = 2.0 * (top(&free) - top(&null));
            let laplace = design.test(&depth, exposure).statistic;
            println!("{round} laplace {laplace:.3} grid {summed:.3}");
            largest = largest.max((laplace - summed).abs());
            compared += 1;
        }
        assert!(compared > 15);
        assert!(largest < 0.05, "{largest}");
    }

    /// Two libraries on one axis: the share that they explain follows the split of the groups.
    #[test]
    fn axes_explain_the_groups_that_they_follow() {
        let groups: Vec<f64> = (0..80).map(|i| if i < 40 { 0.5 } else { -0.5 }).collect();
        let explained = |first: usize, strata: &[usize]| {
            let mut design = design(&groups, strata);
            let x = (0..80).flat_map(|i| [1.0, if i % 40 < first { 1.0 } else { -1.0 }]);
            let mut x: Vec<f64> = x.collect();
            // The second group has the libraries the other way round
            (40..80).for_each(|i| x[2 * i + 1] *= -1.0);
            design.set_axes(x, 2);
            design.explained_by_axes()
        };
        let one = [0; 80];
        assert!(explained(40, &one) > 0.999);
        assert_eq!(explained(20, &one), 0.0);
        // Nine tenths against one tenth: the square of the correlation is 0.64
        assert!((explained(36, &one) - 0.64).abs() < 0.01);
        assert_eq!(design(&groups, &one).explained_by_axes(), 0.0);
        // In strata that are a library each, nothing is left to explain
        let library: Vec<usize> = (0..80)
            .map(|i| usize::from((i % 40 < 36) == (i < 40)))
            .collect();
        assert!(explained(36, &library) < 1e-6);
    }

    #[test]
    fn hits_are_no_excess_of_rare_p_values() {
        // Ten by chance and thirty hits among ten thousand
        let mut p_values = vec![(5e-4, 1); 10];
        p_values.extend([(1e-9, 1); 30]);
        p_values.push((1.0, 9960));
        assert_eq!(excess_of_rare(&p_values, 10_000, 0.05), (10, 1.0));
        p_values.extend([(5e-4, 1); 190]);
        assert_eq!(excess_of_rare(&p_values, 10_000, 0.05), (200, 20.0));
        assert_eq!(excess_of_rare(&[], 0, 0.05), (0, 0.0));
    }

    #[test]
    fn no_random_start_leads_to_a_higher_peak() {
        let mut both = [0, 20].map(Simulated::new);
        let mut missed = Vec::new();
        for marker in 0..200 {
            let data = &mut both[marker % 2];
            let depth = data.marker();
            if depth.iter().filter(|&&y| y > 0.0).count() < LEAST_CARRIERS {
                continue;
            }
            let guesses: Vec<State> = (0..8).map(|_| data.guess()).collect();
            let (design, exposure) = (&data.design, &data.exposure);
            let parts = design.parts(&depth, exposure);
            let mut part = 0;
            for_each_part(design, &depth, exposure, |reads, prior| {
                let weight = prior.share.ln() + (1.0f64 / 3.0).ln();
                for (model, name, own) in [
                    (Model::Null, "null", parts[part].null),
                    (Model::Free, "free", parts[part].free),
                ] {
                    for guess in &guesses {
                        let mut state = guess.clone();
                        if model == Model::Null {
                            state.beta = 0.0;
                        }
                        let more = design.fit(reads, prior, model, &mut state) + weight - own;
                        if more > 0.01 {
                            let State {
                                theta, alpha, beta, ..
                            } = state;
                            let found = &parts[part].state;
                            missed.push(format!(
                                "marker {marker}, part {part}, {name}, by {more}: {theta:?} \
                                 {alpha:?} {beta}, not {:?} {:?} {}, in {depth:?}",
                                found.theta, found.alpha, found.beta
                            ));
                        }
                    }
                }
                part += 1;
            });
        }
        assert!(
            missed.is_empty(),
            "{} missed:\n{}",
            missed.len(),
            missed.join("\n")
        );
    }

    #[test]
    fn strata_with_other_frequencies_are_no_association() {
        // Stratum 0: mostly the first group, all carry. Stratum 1: mostly the second, none does
        let groups: Vec<f64> = (0..40)
            .map(|i| if (i % 20 < 16) == (i < 20) { 0.5 } else { -0.5 })
            .collect();
        let strata: Vec<usize> = (0..40).map(|i| i / 20).collect();
        let depth: Vec<f64> = strata.iter().map(|&s| [30.0, 0.0][s]).collect();
        let exposure = Exposure::flat(vec![1.0; 40]);
        let pooled = design(&groups, &[0; 40]).test(&depth, &exposure);
        let within = design(&groups, &strata).test(&depth, &exposure);
        assert!(pooled.statistic > 10.0);
        assert!(within.statistic < 0.01, "{}", within.statistic);
    }
}
