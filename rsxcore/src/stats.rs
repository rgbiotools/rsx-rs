// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Statistical functions: chi-squared test with Yates correction,
//! Bonferroni multiple testing correction, and group bias.
//!
//! The elementary and special functions come from [`rgsafemath_core`], and sums run in
//! [`crate::eft::Sum2`], so that a statistic has the same bits on every platform.

use crate::special;
use std::fmt;

use rgsafemath_core::{
    erfc_certified, erfcx_certified, exp_certified, half_minus_atan_over_pi, ln_certified,
    ln1p_certified, log_add_exp_certified, normal_sf_certified, sincospi_certified,
    solve_quadratic_real, student_t_sf_certified, welford_stats,
};

/// Format a float like C++ operator<< default: %g with 6 significant digits.
/// This matches the C++ radsex output format exactly.
pub struct Cg(pub f64);

impl fmt::Display for Cg {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let val = self.0;
        if val == 0.0 {
            return write!(f, "0");
        }
        // The conversion to six digits gives the exponent, because rounding can
        // raise it. Dividing by a power of ten would fail below 1e-307, where
        // that power is no normal number.
        let scientific = format!("{val:.5e}");
        let Some((mantissa, exponent)) = scientific.split_once('e') else {
            return write!(f, "{val}"); // NaN or infinite
        };
        let exponent: i32 = exponent.parse().map_err(|_| fmt::Error)?;
        if (-4..6).contains(&exponent) {
            let precision = (5 - exponent) as usize;
            write!(f, "{}", trim_zeros(&format!("{val:.precision$}")))
        } else {
            write!(f, "{}e{exponent:+03}", trim_zeros(mantissa))
        }
    }
}

/// `number` without the zeros that end its decimal places.
fn trim_zeros(number: &str) -> &str {
    if number.contains('.') {
        number.trim_end_matches('0').trim_end_matches('.')
    } else {
        number
    }
}

/// Chi-squared statistic with Yates continuity correction for a 2x2 table.
///
/// Implements the shortcut formula::
///
///   chi2 = N * (|ad - bc| - N/2)^2 / (a+b)(c+d)(a+c)(b+d)
///
/// where the contingency table is::
///
///   |           | marker present | marker absent |
///   |-----------|----------------|---------------|
///   | group1    | n_group1       | total1 - n1   |
///   | group2    | n_group2       | total2 - n2   |
pub fn chi_squared_yates(
    n_group1: u32,
    n_group2: u32,
    total_group1: u32,
    total_group2: u32,
) -> f64 {
    // A presence count above its margin is not a contingency table. Returning
    // NaN makes `p_association` report p = 1 instead of a spurious tail from a
    // zero or negative absent count.
    if n_group1 > total_group1 || n_group2 > total_group2 {
        return f64::NAN;
    }
    // Use u64 totals so large valid u32 inputs do not overflow during addition.
    let n = (total_group1 as u64 + total_group2 as u64) as f64;
    let ns = total_group1 as f64;
    let nf = total_group2 as f64;
    let na = (n_group1 as u64 + n_group2 as u64) as f64;
    let nb = n - na;

    // u32 cross products fit within u64 across the full input domain.
    let ad = (n_group1 as u64) * (total_group2 as u64);
    let bc = (n_group2 as u64) * (total_group1 as u64);
    let ad_bc = ad.abs_diff(bc) as f64;
    let yates = (ad_bc - n / 2.0).max(0.0);

    n * yates * yates / (ns * nf * na * nb)
}

/// P-value for a chi-squared statistic with df=1.
///
/// Uses the exact identity: for df=1, the chi-squared CDF is
///   P(chi2) = erf(sqrt(chi2/2))
/// so the p-value is:
///   p = 1 - P(chi2) = erfc(sqrt(chi2/2))
///
/// This replaces the full regularized gamma function. Derived via SymPy::
///
///   gamma(1/2, x) = sqrt(pi) * erf(sqrt(x))
///   Gamma(1/2) = sqrt(pi)
///   P(1/2, x) = erf(sqrt(x))
///   p = erfc(sqrt(chi2/2))
///
/// In the tail, erfc multiplies the rounding error of the square root by chi2. The
/// value is therefore formed as `erfcx(sqrt(q)) * exp(-q)` with `q = chi2 / 2` and
/// `erfcx(t) = exp(t^2) * erfc(t)`: the exponential takes `q` itself, and the error
/// stays at about two units in the last place.
pub fn chi_squared_p(chi_sq: f64) -> f64 {
    if chi_sq.is_nan() || chi_sq <= 0.0 {
        return 1.0;
    }
    let half = chi_sq / 2.0;
    (erfcx_certified(half.sqrt()) * exp_certified(-half)).min(1.0)
}

/// erfc(t) for t >= 0, cut off where rsx tells p-values no longer apart.
///
/// Returns 1 for `t <= 0`, because the argument is `sqrt(chi2 / 2)`, and 0 from
/// `t = 6` on, where erfc is below the floor of 1e-16 at which rsx reports p-values.
/// NaN stays NaN. In between it is [`rgsafemath_core::erfc_certified`], and
/// `tests/test_precision.rs` measures the error.
#[must_use]
pub fn erfc_panelled(t: f64) -> f64 {
    if t.is_nan() {
        f64::NAN
    } else if t <= 0.0 {
        1.0
    } else if t >= 6.0 {
        0.0
    } else {
        erfc_certified(t)
    }
}

/// Compute p-value of association with group using chi-squared test
/// with Yates correction. Matches C++ `get_p_association` exactly.
pub fn p_association(n_group1: u32, n_group2: u32, total_group1: u32, total_group2: u32) -> f64 {
    let chi_sq = chi_squared_yates(n_group1, n_group2, total_group1, total_group2);

    // NaN guard: if chi_sq is NaN (e.g. division by zero when marker
    // is present in all individuals), return p = 1.0
    let p = if chi_sq.is_nan() {
        1.0
    } else {
        chi_squared_p(chi_sq).min(1.0)
    };

    // Lower bound: 1e-16 (matching C++ behavior)
    p.max(1e-16)
}

/// Apply Bonferroni correction to a p-value.
pub fn bonferroni_correct(p: f64, n_markers: u64) -> f64 {
    (p * n_markers as f64).min(1.0)
}

/// Group bias: difference in marker frequency between two groups.
/// Ranges from -1.0 (only in group2) to +1.0 (only in group1).
/// Returns `0.0` if either group has zero individuals (undefined frequency).
pub fn group_bias(n_group1: u32, total_group1: u32, n_group2: u32, total_group2: u32) -> f64 {
    if total_group1 == 0 || total_group2 == 0 {
        return 0.0;
    }
    (n_group1 as f64 / total_group1 as f64) - (n_group2 as f64 / total_group2 as f64)
}

/// Find the mathematical median of a mutable slice (partially reorders in-place).
///
/// Uses order-statistic selection (`select_nth_unstable`) at index `len/2`
/// instead of a full sort. Odd lengths return that middle value. Even lengths
/// average it with the maximum of the lower partition, which is the adjacent
/// order statistic. Selection is O(n) average vs O(n log n) sort; the rank
/// identities are validated in
/// `proofs/lean/MedianSelect/MedianSelect.lean` and
/// `scripts/sympy/median_select_proof.py`.
pub fn find_median(data: &mut [u16]) -> f64 {
    let len = data.len();
    if len == 0 {
        return 0.0;
    }
    let k = len / 2;
    // Partition so data[k] is the element that would sit at index k if fully sorted.
    let (left, mid, _right) = data.select_nth_unstable(k);
    let upper = f64::from(*mid);
    if len % 2 == 1 {
        upper
    } else {
        let Some(lower_value) = left.iter().copied().max() else {
            // `len >= 2` and `k = len / 2` always leave a non-empty lower
            // partition. If that invariant ever fails, return the upper
            // order statistic instead of panicking on user data.
            return upper;
        };
        let lower = f64::from(lower_value);
        (lower + upper) / 2.0
    }
}

// ========================================================================
// Alternative statistical tests
// ========================================================================

/// G-test (log-likelihood ratio) for 2x2 table.
/// Better asymptotic properties than chi-squared.
/// Returns `1.0` if present counts exceed group totals (invalid table).
pub fn g_test(n_g1: u32, n_g2: u32, total_g1: u32, total_g2: u32) -> f64 {
    g_probability(n_g1, n_g2, total_g1, total_g2).max(1e-16)
}

/// Uncorrected G-test probability before the multiple-test compatibility floor.
pub(crate) fn g_probability(n_g1: u32, n_g2: u32, total_g1: u32, total_g2: u32) -> f64 {
    let Some(b_u) = total_g1.checked_sub(n_g1) else {
        return 1.0;
    };
    let Some(d_u) = total_g2.checked_sub(n_g2) else {
        return 1.0;
    };
    // The four signed differences from expectation add to zero. Taking
    // them out of the logarithms leaves four nonnegative contributions.
    let [a, b, c, d] = [n_g1, b_u, n_g2, d_u].map(u64::from);
    chi_squared_p(2.0 * special::table_deviance(a, b, c, d))
}

/// Fisher's exact test for a 2×2 table (**two-sided**, probability method).
///
/// Sums hypergeometric probabilities of all tables with probability less than
/// or equal to the observed table. This matches the common two-sided definition
/// used by R `fisher.test` / SciPy `fisher_exact(..., alternative="two-sided")`
/// density method — **not** a one-sided greater/less tail.
///
/// The probabilities of the other tables follow from that of the observed one by the ratio of
/// two neighbours, outwards on each side until the rest no longer counts. The number of steps
/// thus grows with the standard deviation of the count and not with the group sizes. The
/// largest relative error found is 5e-14, with groups of up to 4e9.
///
/// Where rounding could hide which of two tables is more likely, the cells decide in twice the
/// precision. A table that is more likely than the observed one by less than one part in 10^24
/// counts as equally likely. R and SciPy put that limit at one part in 10^7 and 10^14, so with
/// large groups they can add a table that is more likely than the observed one.
///
/// Returns `1.0` (clamped floor `1e-16` applied only for tiny tails) when the
/// input is not a valid contingency table (`n_g* > total_g*`).
pub fn fisher_exact(n_g1: u32, n_g2: u32, total_g1: u32, total_g2: u32) -> f64 {
    fisher_probability(n_g1, n_g2, total_g1, total_g2, 1e-16)
}

/// The two-sided probability, stopping only when even an upper bound is
/// below the reporting limit of the command.
pub(crate) fn fisher_probability(
    n_g1: u32,
    n_g2: u32,
    total_g1: u32,
    total_g2: u32,
    floor: f64,
) -> f64 {
    let Some(b) = total_g1.checked_sub(n_g1) else {
        return 1.0;
    };
    let Some(d) = total_g2.checked_sub(n_g2) else {
        return 1.0;
    };
    let [a, b, c, d] = [n_g1, b, n_g2, d].map(u64::from);
    // The two group orders must evaluate the same products in the same order.
    let [a, b, c, d] = if (a, b) <= (c, d) {
        [a, b, c, d]
    } else {
        [c, d, a, b]
    };

    let observed = exp_certified(special::ln_hypergeometric(a, b, c, d));
    // No table of the sum is more likely than the observed one
    let tables = 1 + b.min(c) + a.min(d);
    if observed * tables as f64 <= floor {
        return floor;
    }

    // The ratio at the mode can be as large as 1 / observed. A power
    // of two keeps even the opposite tail of a tiny table in range.
    let unit = if observed < 1e-250 {
        f64::MIN_POSITIVE.sqrt()
    } else {
        1.0
    };
    let mut sum = crate::eft::Sum2::from_value(unit);
    // A long walk through the mode amplifies the rounding of the ratios.
    let wide = tables > 4096;
    for (grow, shrink) in [([a, d], [b, c]), ([b, c], [a, d])] {
        let [mut grow1, mut grow2] = grow.map(|cell| cell as f64);
        let [mut shrink1, mut shrink2] = shrink.map(|cell| cell as f64);
        let mut relative = unit;
        let mut residual = 0.0;
        let mut steps = 0.0;
        while shrink1 > 0.0 && shrink2 > 0.0 {
            grow1 += 1.0;
            grow2 += 1.0;
            let step = shrink1 * shrink2 / (grow1 * grow2);
            if wide {
                (relative, residual) =
                    special::fisher_step((relative, residual), [shrink1, shrink2], [grow1, grow2]);
            } else {
                relative *= step;
            }
            shrink1 -= 1.0;
            shrink2 -= 1.0;
            steps += 1.0;
            let excess = relative - unit;
            let counts = if excess.abs() <= special::STEP_ERROR * steps * unit {
                !special::is_likelier(grow, shrink, steps as u64)
            } else {
                excess < 0.0
            };
            if counts {
                sum.add(relative);
                // The steps get smaller, so a geometric series bounds the rest
                if step < 1.0 && relative < unit * 1e-17 * (1.0 - step) {
                    break;
                }
            }
        }
    }

    (observed * (sum.value() / unit)).clamp(floor, 1.0)
}

// ========================================================================
// Benjamini-Hochberg FDR
// ========================================================================

/// Apply Benjamini-Hochberg FDR correction to a vector of p-values.
/// Returns adjusted p-values (q-values). Controls FDR at the given level.
pub fn benjamini_hochberg(p_values: &[f64]) -> Vec<f64> {
    benjamini_hochberg_among(p_values, 0)
}

/// [`benjamini_hochberg`] for p-values that were chosen from `n_tests` tests.
///
/// The p-values of the other tests count as 1. The adjusted p-values are those of all tests
/// together when the chosen ones are the smallest, and too large when they are not.
pub fn benjamini_hochberg_among(p_values: &[f64], n_tests: u64) -> Vec<f64> {
    let m = p_values.len();
    if m == 0 {
        return Vec::new();
    }
    let tests = n_tests.max(m as u64) as f64;

    // Sort indices by p-value
    let mut indices: Vec<usize> = (0..m).collect();
    indices.sort_by(|&a, &b| p_values[a].total_cmp(&p_values[b]));

    let mut q_values = vec![0.0f64; m];
    let mut cummin = f64::INFINITY;

    for (rank_rev, &idx) in indices.iter().rev().enumerate() {
        let rank = m - rank_rev; // 1-based rank from sorted order
        let adjusted = p_values[idx] * tests / rank as f64;
        cummin = cummin.min(adjusted);
        q_values[idx] = cummin.min(1.0);
    }

    q_values
}

/// Apply Benjamini-Hochberg FDR correction to compressed p-value groups.
///
/// Each tuple contains a p-value and the number of marker tests represented by
/// that value. Entries with zero weight do not belong to the testing universe
/// and receive an adjusted p-value of one.
pub fn benjamini_hochberg_weighted(p_values: &[(f64, u64)]) -> Vec<f64> {
    benjamini_hochberg_weighted_among(p_values, 0)
}

/// [`benjamini_hochberg_weighted`] for p-values that were chosen from `n_tests` tests, as in
/// [`benjamini_hochberg_among`].
pub fn benjamini_hochberg_weighted_among(p_values: &[(f64, u64)], n_tests: u64) -> Vec<f64> {
    let total_weight: u64 = p_values.iter().map(|(_, weight)| weight).sum();
    if total_weight == 0 {
        return vec![1.0; p_values.len()];
    }
    let tests = n_tests.max(total_weight) as f64;

    let mut indices: Vec<usize> = p_values
        .iter()
        .enumerate()
        .filter_map(|(index, (_, weight))| (*weight > 0).then_some(index))
        .collect();
    indices.sort_by(|&a, &b| p_values[a].0.total_cmp(&p_values[b].0));

    let mut rank_end = vec![0u64; p_values.len()];
    let mut cumulative_weight = 0u64;
    for &index in &indices {
        cumulative_weight += p_values[index].1;
        rank_end[index] = cumulative_weight;
    }

    let mut q_values = vec![1.0; p_values.len()];
    let mut cummin = f64::INFINITY;
    for &index in indices.iter().rev() {
        let adjusted = p_values[index].0 * tests / rank_end[index] as f64;
        cummin = cummin.min(adjusted);
        q_values[index] = cummin.min(1.0);
    }

    q_values
}

// ========================================================================
// Bayesian methods
// ========================================================================

/// Shape parameters for a Beta prior.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BetaPrior {
    /// Beta shape alpha. Must be finite and greater than zero.
    pub alpha: f64,
    /// Beta shape beta. Must be finite and greater than zero.
    pub beta: f64,
}

impl BetaPrior {
    /// Fn.
    pub const fn uniform() -> Self {
        Self {
            alpha: 1.0,
            beta: 1.0,
        }
    }
}

/// Priors for the independent-group and shared-prevalence hypotheses.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BayesFactorModel {
    /// Beta prior for prevalence in group 1 under separate prevalences.
    pub alternative_group1: BetaPrior,
    /// Beta prior for prevalence in group 2 under separate prevalences.
    pub alternative_group2: BetaPrior,
    /// Prevalence prior for the shared null.
    pub null: BetaPrior,
}

impl BayesFactorModel {
    /// Explicit representation of the uniform-prior calculation in rsx 0.2.
    pub const fn uniform_v1() -> Self {
        Self {
            alternative_group1: BetaPrior::uniform(),
            alternative_group2: BetaPrior::uniform(),
            null: BetaPrior::uniform(),
        }
    }

    /// Reject parameters that are non-finite or outside their domain.
    pub fn validate(&self) -> Result<(), BayesianModelError> {
        validate_beta_prior("alternative_group1", self.alternative_group1)?;
        validate_beta_prior("alternative_group2", self.alternative_group2)?;
        validate_beta_prior("null", self.null)
    }
}

/// Prior for a marker prevalence used in posterior model evidence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PrevalencePrior {
    /// Use one prevalence, stored in `probability`.
    Fixed {
        /// Prevalence strictly between 0 and 1.
        probability: f64,
    },
    /// Integrate prevalence against this Beta prior.
    Beta(BetaPrior),
}

impl PrevalencePrior {
    fn validate(&self, prefix: &str) -> Result<(), BayesianModelError> {
        match *self {
            Self::Fixed { probability } => validate_probability(prefix, probability),
            Self::Beta(prior) => validate_beta_prior(prefix, prior),
        }
    }
}

/// Prevalence priors for the directional alternative and shared null.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PosteriorModel {
    /// Prevalence prior for the sex-linked hypothesis.
    pub linked: PrevalencePrior,
    /// Prevalence prior for the shared null.
    pub null: PrevalencePrior,
}

impl PosteriorModel {
    /// Fn.
    pub const fn fixed(linked_probability: f64, null_probability: f64) -> Self {
        Self {
            linked: PrevalencePrior::Fixed {
                probability: linked_probability,
            },
            null: PrevalencePrior::Fixed {
                probability: null_probability,
            },
        }
    }

    /// Reject parameters that are non-finite or outside their domain.
    pub fn validate(&self) -> Result<(), BayesianModelError> {
        self.linked.validate("posterior.linked")?;
        self.null.validate("posterior.null")
    }
}

/// Invalid parameter or observation in a Bayesian calculation.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BayesianModelError {
    field: String,
    reason: &'static str,
}

impl BayesianModelError {
    /// Name of the parameter that failed validation.
    pub fn field(&self) -> &str {
        &self.field
    }
}

impl std::fmt::Display for BayesianModelError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            formatter,
            "invalid Bayesian model field {}: {}",
            self.field, self.reason
        )
    }
}

impl std::error::Error for BayesianModelError {}

fn validate_beta_prior(prefix: &str, prior: BetaPrior) -> Result<(), BayesianModelError> {
    for (name, value) in [("alpha", prior.alpha), ("beta", prior.beta)] {
        if !value.is_finite() || value <= 0.0 {
            return Err(BayesianModelError {
                field: format!("{prefix}.{name}"),
                reason: "must be finite and greater than zero",
            });
        }
    }
    Ok(())
}

fn validate_probability(prefix: &str, probability: f64) -> Result<(), BayesianModelError> {
    if probability.is_finite() && probability > 0.0 && probability < 1.0 {
        Ok(())
    } else {
        Err(BayesianModelError {
            field: format!("{prefix}.probability"),
            reason: "must be finite and strictly between zero and one",
        })
    }
}

/// Bayes Factor for association in a 2x2 contingency table.
/// BF > 1: evidence for association. BF > 10: strong evidence.
/// Uses the version-1 uniform Beta prior compatibility profile.
///
/// Returns NaN if a count exceeds its group total, because no table has such counts.
/// [`bayes_factor_2x2_with_model`] names the count in an error instead.
pub fn bayes_factor_2x2(n_g1: u32, n_g2: u32, total_g1: u32, total_g2: u32) -> f64 {
    if n_g1 > total_g1 || n_g2 > total_g2 {
        return f64::NAN;
    }
    let model = BayesFactorModel::uniform_v1();
    bayes_factor_2x2_with_validated_model(n_g1, n_g2, total_g1, total_g2, &model)
}

/// Bayes Factor with independently configurable Beta priors.
pub fn bayes_factor_2x2_with_model(
    n_g1: u32,
    n_g2: u32,
    total_g1: u32,
    total_g2: u32,
    model: &BayesFactorModel,
) -> Result<f64, BayesianModelError> {
    model.validate()?;
    if n_g1 > total_g1 {
        return Err(BayesianModelError {
            field: "n_g1".to_owned(),
            reason: "must not exceed total_g1",
        });
    }
    if n_g2 > total_g2 {
        return Err(BayesianModelError {
            field: "n_g2".to_owned(),
            reason: "must not exceed total_g2",
        });
    }

    Ok(bayes_factor_2x2_with_validated_model(
        n_g1, n_g2, total_g1, total_g2, model,
    ))
}

/// Hot-path calculation for models validated before marker iteration.
pub(crate) fn bayes_factor_2x2_with_validated_model(
    n_g1: u32,
    n_g2: u32,
    total_g1: u32,
    total_g2: u32,
    model: &BayesFactorModel,
) -> f64 {
    debug_assert!(model.validate().is_ok());
    debug_assert!(n_g1 <= total_g1);
    debug_assert!(n_g2 <= total_g2);

    // When the groups have similar frequencies, both log probabilities can be
    // of order n even though their difference is near zero. With a uniform prior
    // a sequence has probability 1 / ((n+1) C(n,k)), so a single hypergeometric
    // mass suffices. Add the prior shifts separately for priors of size <= sqrt(n).
    let [a, c, n1, n2] = [n_g1, n_g2, total_g1, total_g2].map(u64::from);
    let n = n1 + n2;
    if n > 4096
        && [
            model.alternative_group1,
            model.alternative_group2,
            model.null,
        ]
        .iter()
        .all(|p| {
            let size = p.alpha + p.beta;
            size * size <= n as f64
        })
    {
        let shift = |k, t, p: BetaPrior| special::change_from_uniform(k, t, p.alpha, p.beta);
        return exp_certified(crate::eft::sum2(&[
            ln1p_certified(n as f64),
            -ln1p_certified(n1 as f64),
            -ln1p_certified(n2 as f64),
            -special::ln_hypergeometric(a, n1 - a, c, n2 - c),
            shift(a, n1, model.alternative_group1),
            shift(c, n2, model.alternative_group2),
            -shift(a + c, n, model.null),
        ]));
    }

    let log_group1 = log_beta_binom_with_prior(
        u64::from(n_g1),
        u64::from(total_g1),
        model.alternative_group1,
    );
    let log_group2 = log_beta_binom_with_prior(
        u64::from(n_g2),
        u64::from(total_g2),
        model.alternative_group2,
    );
    let log_shared = log_beta_binom_with_prior(
        u64::from(n_g1) + u64::from(n_g2),
        u64::from(total_g1) + u64::from(total_g2),
        model.null,
    );

    exp_certified(crate::eft::sum2(&[log_group1, log_group2, -log_shared]))
}

/// ln B(k + alpha, n - k + beta) - ln B(alpha, beta). The two beta functions share their first
/// digits when the prior is strong or the counts are large, so the difference is formed term by
/// term. The CUDA kernel has the same terms.
pub(crate) fn log_beta_binom_with_prior(k: u64, n: u64, prior: BetaPrior) -> f64 {
    debug_assert!(k <= n);
    special::ln_beta_binomial(k as f64, n as f64, prior.alpha, prior.beta)
}

/// Parameters of the directional binomial-mixture model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DirectionalModel {
    /// Prior probability that a marker is sex-linked.
    pub linkage_prior: f64,
    /// Expected prevalence in the linked group.
    pub linked_prevalence: f64,
    /// Expected prevalence under the shared-prevalence null.
    pub null_prevalence: f64,
    /// Mixture weight of the group1-linked direction.
    pub group1_linked_weight: f64,
    /// Prevalence priors used to compute the posterior.
    pub posterior: PosteriorModel,
    /// Beta priors used to compute the Bayes factor.
    pub bayes_factor: BayesFactorModel,
}

impl DirectionalModel {
    /// Stable parameters for the version-1 directional screening profile.
    pub const fn directional_screening_v1() -> Self {
        Self {
            linkage_prior: 0.01,
            linked_prevalence: 0.9,
            null_prevalence: 0.5,
            group1_linked_weight: 0.5,
            posterior: PosteriorModel::fixed(0.9, 0.5),
            bayes_factor: BayesFactorModel::uniform_v1(),
        }
    }

    /// Validate all prior probabilities, mixture weights, and Beta shape parameters.
    pub fn validate(&self) -> Result<(), BayesianModelError> {
        validate_probability("linkage_prior", self.linkage_prior)?;
        validate_probability("group1_linked_weight", self.group1_linked_weight)?;
        self.posterior.validate()?;
        self.bayes_factor.validate()?;
        Ok(())
    }
}

/// Posterior probability under the compatibility parameter surface.
///
/// Calculation paths that expose the complete model use
/// [`posterior_sex_linked_with_model`] so the null prevalence and directional
/// mixture weight are explicit.
pub fn posterior_sex_linked(
    n_g1: u32,
    n_g2: u32,
    total_g1: u32,
    total_g2: u32,
    pi: f64,
    p_sex: f64,
) -> f64 {
    posterior_sex_linked_with_model(
        n_g1,
        n_g2,
        total_g1,
        total_g2,
        &DirectionalModel {
            linkage_prior: pi,
            linked_prevalence: p_sex,
            null_prevalence: 0.5,
            group1_linked_weight: 0.5,
            posterior: PosteriorModel::fixed(p_sex, 0.5),
            bayes_factor: BayesFactorModel::uniform_v1(),
        },
    )
}

/// Posterior under a directional mixture whose calculation inputs are explicit.
pub fn posterior_sex_linked_with_model(
    n_g1: u32,
    n_g2: u32,
    total_g1: u32,
    total_g2: u32,
    model: &DirectionalModel,
) -> f64 {
    debug_assert!(model.posterior.validate().is_ok());
    let Some(absent_g1) = total_g1.checked_sub(n_g1) else {
        return 0.0;
    };
    let Some(absent_g2) = total_g2.checked_sub(n_g2) else {
        return 0.0;
    };
    let linked_total = u64::from(total_g1) + u64::from(total_g2);
    let ll_g1_linked = log_prevalence_marginal(
        u64::from(n_g1) + u64::from(absent_g2),
        linked_total,
        model.posterior.linked,
    );
    let ll_g2_linked = log_prevalence_marginal(
        u64::from(absent_g1) + u64::from(n_g2),
        linked_total,
        model.posterior.linked,
    );
    let ll_linked = log_add_exp_certified(
        ll_g1_linked + ln_certified(model.group1_linked_weight),
        ll_g2_linked + ln1p_certified(-model.group1_linked_weight),
    );
    let ll_null = log_prevalence_marginal(
        u64::from(n_g1) + u64::from(n_g2),
        linked_total,
        model.posterior.null,
    );

    let log_odds = crate::eft::sum2(&[
        ll_linked,
        -ll_null,
        ln_certified(model.linkage_prior),
        -ln1p_certified(-model.linkage_prior),
    ]);

    sigmoid_pair(log_odds, 0.0).0
}

fn log_prevalence_marginal(k: u64, n: u64, prior: PrevalencePrior) -> f64 {
    match prior {
        PrevalencePrior::Fixed { probability } => {
            let mut sum = crate::eft::Sum2::new();
            sum.add_prod(k as f64, ln_certified(probability));
            sum.add_prod((n - k) as f64, ln1p_certified(-probability));
            sum.value()
        }
        PrevalencePrior::Beta(prior) => log_beta_binom_with_prior(k, n, prior),
    }
}

/// Empirical Bayes EM: estimate pi (fraction of sex-linked markers) from data.
/// Returns (pi, posteriors) after convergence.
/// group_counts: Vec of (n_g1, n_g2) for each marker.
pub fn empirical_bayes_em(
    group_counts: &[(u32, u32)],
    total_g1: u32,
    total_g2: u32,
    p_sex: f64,
    max_iter: usize,
) -> (f64, Vec<f64>) {
    let m = group_counts.len();
    if m == 0 {
        return (0.0, Vec::new());
    }

    // Group identical (n_g1, n_g2) pairs and precompute the pi-independent
    // log-likelihood ratio once, reducing each EM iteration from O(m) to
    // O(distinct count pairs).
    let mut cell_index: ahash::AHashMap<(u32, u32), usize> = ahash::AHashMap::new();
    let mut cells: Vec<((u32, u32), u64, Option<f64>)> = Vec::new();
    let mut marker_cells = Vec::with_capacity(m);

    let linked_total = u64::from(total_g1) + u64::from(total_g2);
    let linked_prior = PrevalencePrior::Fixed { probability: p_sex };
    let null_prior = PrevalencePrior::Fixed { probability: 0.5 };
    let log_half = -std::f64::consts::LN_2;

    for &pair in group_counts {
        let idx = *cell_index.entry(pair).or_insert_with(|| {
            let next_idx = cells.len();
            let (n_g1, n_g2) = pair;
            let delta_ll = match (total_g1.checked_sub(n_g1), total_g2.checked_sub(n_g2)) {
                (Some(absent_g1), Some(absent_g2)) => {
                    let ll_g1 = log_prevalence_marginal(
                        u64::from(n_g1) + u64::from(absent_g2),
                        linked_total,
                        linked_prior,
                    );
                    let ll_g2 = log_prevalence_marginal(
                        u64::from(absent_g1) + u64::from(n_g2),
                        linked_total,
                        linked_prior,
                    );
                    let ll_linked = log_add_exp_certified(ll_g1 + log_half, ll_g2 + log_half);
                    let ll_null = log_prevalence_marginal(
                        u64::from(n_g1) + u64::from(n_g2),
                        linked_total,
                        null_prior,
                    );
                    Some(ll_linked - ll_null)
                }
                _ => None,
            };
            cells.push((pair, 0, delta_ll));
            next_idx
        });
        cells[idx].1 += 1;
        marker_cells.push(idx);
    }

    #[inline]
    fn eval_cell_posterior(delta_ll: Option<f64>, log_prior_odds: f64) -> f64 {
        let Some(delta) = delta_ll else {
            return 0.0;
        };
        sigmoid_pair(delta + log_prior_odds, 0.0).0
    }

    let mut pi = 0.01f64; // initial estimate
    let inv_m = 1.0 / m as f64;

    for _iter in 0..max_iter {
        let log_prior_odds = ln_certified(pi) - ln1p_certified(-pi);
        let mut weighted_sum = crate::eft::Sum2::new();
        for &(_, count, delta_ll) in &cells {
            weighted_sum.add_prod(count as f64, eval_cell_posterior(delta_ll, log_prior_odds));
        }
        let new_pi = weighted_sum.value() * inv_m;
        if (new_pi - pi).abs() < 1e-8 {
            pi = new_pi;
            break;
        }
        pi = new_pi;
    }

    let final_log_prior_odds = ln_certified(pi) - ln1p_certified(-pi);
    let cell_posteriors: Vec<f64> = cells
        .iter()
        .map(|&(_, _, delta_ll)| eval_cell_posterior(delta_ll, final_log_prior_odds))
        .collect();
    let posteriors: Vec<f64> = marker_cells
        .into_iter()
        .map(|idx| cell_posteriors[idx])
        .collect();

    (pi, posteriors)
}

// ========================================================================
// Logistic regression (population-aware, Newton-Raphson)
// ========================================================================

/// Cancellation-free `(sigmoid(eta), 1 - sigmoid(eta))` clamped to `[eps, 1 - eps]`.
///
/// Computes both `mu` and `1 - mu` directly from `exp(-|eta|)` so `w = mu * (1 - mu)`
/// never loses precision to `1.0 - mu` cancellation for large positive `eta`.
#[inline]
fn sigmoid_pair(eta: f64, eps: f64) -> (f64, f64) {
    let (raw_mu, raw_one_minus_mu) = if eta >= 0.0 {
        let e = exp_certified(-eta);
        let inv = 1.0 / (1.0 + e);
        (inv, e * inv)
    } else {
        let e = exp_certified(eta);
        let inv = 1.0 / (1.0 + e);
        (e * inv, inv)
    };
    if raw_mu < eps {
        (eps, 1.0 - eps)
    } else if raw_one_minus_mu < eps {
        (1.0 - eps, eps)
    } else {
        (raw_mu, raw_one_minus_mu)
    }
}

/// Logistic regression: fit y ~ X using IRLS (Newton-Raphson).
/// X: n x p design matrix (row-major), y: n binary outcomes (0/1).
/// Returns coefficient vector beta (length p).
pub fn logistic_regression(x: &[f64], y: &[f64], n: usize, p: usize, max_iter: usize) -> Vec<f64> {
    let mut beta = vec![0.0f64; p];
    let mut mu = vec![0.0f64; n];
    let mut one_minus_mu = vec![0.0f64; n];
    let mut grad = vec![crate::eft::Sum2::new(); p];
    let mut hessian = vec![crate::eft::Sum2::new(); p * p];

    for _iter in 0..max_iter {
        // Compute predictions: (mu, 1 - mu) via cancellation-free sigmoid_pair
        for i in 0..n {
            let row = &x[i * p..(i + 1) * p];
            let eta = crate::eft::dot2(row, &beta);
            let (m, om) = sigmoid_pair(eta, 1e-10);
            mu[i] = m;
            one_minus_mu[i] = om;
        }

        // Gradient: X^T @ (y - mu), Hessian: -X^T W X using compensated Sum2
        grad.fill(crate::eft::Sum2::new());
        hessian.fill(crate::eft::Sum2::new());
        for i in 0..n {
            let r = y[i] - mu[i];
            let w = mu[i] * one_minus_mu[i];
            let row = &x[i * p..(i + 1) * p];
            for j1 in 0..p {
                let x1 = row[j1];
                grad[j1].add_prod(x1, r);
                let wx1 = x1 * w;
                let h_row = &mut hessian[j1 * p..(j1 + 1) * p];
                for j2 in 0..p {
                    h_row[j2].add_prod(-wx1, row[j2]);
                }
            }
        }

        let grad_vals: Vec<f64> = grad.iter().map(crate::eft::Sum2::value).collect();
        let hess_vals: Vec<f64> = hessian.iter().map(crate::eft::Sum2::value).collect();

        // Solve: delta = -H^{-1} @ grad (using Gaussian elimination for small p)
        let delta = solve_linear(&hess_vals, &grad_vals, p);

        // Update beta
        let mut max_delta = 0.0f64;
        for j in 0..p {
            beta[j] -= delta[j];
            max_delta = max_delta.max(delta[j].abs());
        }

        if max_delta < 1e-8 {
            break;
        }
    }

    beta
}

/// Solve Ax = b via Gaussian elimination (for small p x p systems).
fn solve_linear(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut aug = vec![0.0f64; n * (n + 1)];
    for i in 0..n {
        for j in 0..n {
            aug[i * (n + 1) + j] = a[i * n + j];
        }
        aug[i * (n + 1) + n] = b[i];
    }

    // Forward elimination
    for col in 0..n {
        // Partial pivoting
        let mut max_row = col;
        for row in (col + 1)..n {
            if aug[row * (n + 1) + col].abs() > aug[max_row * (n + 1) + col].abs() {
                max_row = row;
            }
        }
        if max_row != col {
            for j in 0..=n {
                aug.swap(col * (n + 1) + j, max_row * (n + 1) + j);
            }
        }

        let pivot = aug[col * (n + 1) + col];
        if pivot.abs() < 1e-15 {
            continue;
        }

        for row in (col + 1)..n {
            let factor = aug[row * (n + 1) + col] / pivot;
            for j in col..=n {
                aug[row * (n + 1) + j] -= factor * aug[col * (n + 1) + j];
            }
        }
    }

    // Back substitution (compensated Sum2)
    let mut x = vec![0.0f64; n];
    for i in (0..n).rev() {
        let pivot = aug[i * (n + 1) + i];
        if pivot.abs() < 1e-15 {
            continue;
        }
        let mut rhs = crate::eft::Sum2::from_value(aug[i * (n + 1) + n]);
        for j in (i + 1)..n {
            rhs.add_prod(-aug[i * (n + 1) + j], x[j]);
        }
        x[i] = rhs.value() / pivot;
    }
    x
}

// ========================================================================
// Spectral / PCA dimensionality diagnostics (broken-stick model)
// ========================================================================

/// Broken-stick expected variance proportions for `n_dims` principal components
/// (Frontier 1976; Jackson 1993).
///
/// Component `k` (1-indexed, `1..=n_dims`) has null expectation:
/// `b_k = (1 / n_dims) * sum_{j=k..=n_dims} (1 / j)`.
/// The returned vector has length `n_dims` and sums to `1.0`.
pub fn broken_stick_expectations(n_dims: usize) -> Vec<f64> {
    if n_dims == 0 {
        return Vec::new();
    }
    let mut out = vec![0.0f64; n_dims];
    let mut suffix_harmonic = crate::eft::Sum2::new();
    let inv_p = 1.0 / n_dims as f64;
    for k in (1..=n_dims).rev() {
        suffix_harmonic.add(1.0 / k as f64);
        out[k - 1] = suffix_harmonic.value() * inv_p;
    }
    out
}

/// Count leading principal components whose variance fraction exceeds the
/// broken-stick null model expectation (Jackson 1993 stopping rule).
///
/// `eigenvalues_desc` should be sorted in descending order; non-positive
/// entries are clamped to `0.0`.
pub fn broken_stick_significant_pcs(eigenvalues_desc: &[f64]) -> usize {
    let n_dims = eigenvalues_desc.len();
    if n_dims == 0 {
        return 0;
    }
    let mut total = crate::eft::Sum2::new();
    for &value in eigenvalues_desc {
        total.add(value.max(0.0));
    }
    let total = total.value();
    if total <= 0.0 {
        return 0;
    }
    let thresholds = broken_stick_expectations(n_dims);
    let mut significant = 0usize;
    for (&ev, &threshold) in eigenvalues_desc.iter().zip(thresholds.iter()) {
        if ev.max(0.0) / total > threshold {
            significant += 1;
        } else {
            break;
        }
    }
    significant
}

// ========================================================================
// General chi-squared, Welch t, Mann-Whitney U, ACAT, CMH, and Rao score
// ========================================================================

/// Upper-tail survival function \(P(\chi^2_{\text{df}} \ge x)\) for any `df >= 1`.
///
/// Uses exact `erfc` for `df == 1`, the exponential for `df == 2`, and the regularized upper
/// incomplete gamma function \(Q(\text{df}/2, x/2)\) for other `df`, in a number of steps that
/// does not grow with `df` or `x`. The largest relative error found is 2e-13, and 2e-14 for
/// tails above 1e-16.
///
/// An infinite statistic has the tail 0. A statistic that is NaN gives 1, as in
/// [`chi_squared_p`], [`g_test`] and [`student_t_two_sided_p`]: a test that could not be
/// calculated is no evidence, and rankings such as [`benjamini_hochberg`] need a number.
/// `df == 0` gives 1 as well, because no comparison is left.
pub fn chi2_sf(x: f64, df: u32) -> f64 {
    if x.is_nan() || x <= 0.0 || df == 0 {
        return 1.0;
    }
    if df == 1 {
        return chi_squared_p(x);
    }
    if df == 2 {
        return exp_certified(-0.5 * x).clamp(0.0, 1.0);
    }
    special::gamma_q(0.5 * df as f64, 0.5 * x).clamp(0.0, 1.0)
}

/// Two-sided Student-t p-value \(P(|T_{\text{df}}| \ge |t|)\), floored at 1e-16. Above the floor
/// it is within 0.501 units in the last place for every positive `df`
/// ([`rgsafemath_core::student_t_sf_certified`]).
///
/// An infinite `df` gives the normal distribution, and an infinite `t` the floor. If `t` or
/// `df` is NaN, or `df` is not positive, there is no test and the value is 1.
pub fn student_t_two_sided_p(t: f64, df: f64) -> f64 {
    if t.is_nan() || df.is_nan() || df <= 0.0 {
        return 1.0;
    }
    (2.0 * student_t_sf_certified(t.abs(), df)).clamp(1e-16, 1.0)
}

/// Two-sample Welch's *t*-test (unequal variances) via Welford one-pass moments.
///
/// Returns `(t_statistic, welch_satterthwaite_df, two_sided_p_value)`.
pub fn welch_t_test(x: &[f64], y: &[f64]) -> (f64, f64, f64) {
    let n1 = x.len();
    let n2 = y.len();
    if n1 < 2 || n2 < 2 {
        return (0.0, 0.0, 1.0);
    }
    let (x, y) = (welford_stats(x), welford_stats(y));
    let (m1, m2) = (x.mean, y.mean);
    let s1 = x.variance_sample() / n1 as f64;
    let s2 = y.variance_sample() / n2 as f64;
    let se2 = s1 + s2;
    if se2 <= 1e-30 {
        if (m1 - m2).abs() <= 1e-15 {
            return (0.0, (n1 + n2 - 2) as f64, 1.0);
        }
        return (
            if m1 > m2 { 1e6 } else { -1e6 },
            (n1 + n2 - 2) as f64,
            1e-16,
        );
    }
    let t = (m1 - m2) / se2.sqrt();
    let df_num = se2 * se2;
    let df_den = (s1 * s1) / (n1 - 1) as f64 + (s2 * s2) / (n2 - 1) as f64;
    let df = if df_den > 0.0 {
        df_num / df_den
    } else {
        (n1 + n2 - 2) as f64
    };
    let p = student_t_two_sided_p(t, df);
    (t, df, p)
}

/// Tie-corrected two-sided Mann–Whitney *U* rank-sum test (normal approximation
/// with continuity correction).
///
/// Returns `(u_stat_group1, two_sided_p_value)`.
pub fn mann_whitney_u_test(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n1 = x.len();
    let n2 = y.len();
    if n1 == 0 || n2 == 0 {
        return (0.0, 1.0);
    }
    let n = n1 + n2;
    let mut combined: Vec<(f64, bool)> = Vec::with_capacity(n);
    for &v in x {
        combined.push((v, true));
    }
    for &v in y {
        combined.push((v, false));
    }
    combined.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut rank_sum_1 = crate::eft::Sum2::new();
    let mut max_tie_size: usize = 0;
    let mut other_tie_cubes = crate::eft::Sum2::new();
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && combined[j].0 == combined[i].0 {
            j += 1;
        }
        // Average 1-based rank for indices i..j
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let t_sz = j - i;
        if t_sz > max_tie_size {
            if max_tie_size > 0 {
                let prev = max_tie_size as f64;
                other_tie_cubes.add(prev * prev * prev);
            }
            max_tie_size = t_sz;
        } else {
            let tf = t_sz as f64;
            other_tie_cubes.add(tf * tf * tf);
        }
        for item in &combined[i..j] {
            if item.1 {
                rank_sum_1.add(avg_rank);
            }
        }
        i = j;
    }

    let n1f = n1 as f64;
    let n2f = n2 as f64;
    let nf = n as f64;
    let u1 = rank_sum_1.value() - n1f * (n1f + 1.0) * 0.5;
    let mean_u = 0.5 * n1f * n2f;
    // Cancellation-free complement for `1 - sum(t_k^3 - t_k) / (n*(n^2 - 1))`:
    // Because sum(t_k) = n, n*(n^2 - 1) - sum(t_k^3 - t_k) = n^3 - sum(t_k^3).
    // Factoring out the largest tie group `t_max` with remainder `r = n - t_max`:
    //   n^3 - sum(t_k^3) = 3*t_max^2*r + 3*t_max*r^2 + (r^3 - sum_{k != max} t_k^3)
    // Every term is non-negative, avoiding 1 - P cancellation on sparse depth vectors.
    let tie_corr = if nf > 1.0 {
        let t_max = max_tie_size as f64;
        let r = (n - max_tie_size) as f64;
        let mut num = crate::eft::Sum2::new();
        num.add(3.0 * t_max * t_max * r);
        num.add(3.0 * t_max * r * r);
        num.add((r * r * r - other_tie_cubes.value()).max(0.0));
        (num.value() / (nf * (nf * nf - 1.0))).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let var_u = (n1f * n2f * (nf + 1.0) / 12.0) * tie_corr.max(0.0);
    if var_u <= 1e-30 {
        return (u1, 1.0);
    }
    let z = ((u1 - mean_u).abs() - 0.5).max(0.0) / var_u.sqrt();
    let p = (2.0 * normal_sf_certified(z)).clamp(1e-16, 1.0);
    (u1, p)
}

/// Cauchy Combination Test (ACAT; Liu & Xie 2020) for combining correlated
/// p-values (LD-robust across linked RAD-seq markers in genomic windows).
///
/// The Cauchy transform \(\tan((\tfrac{1}{2} - p)\pi)\) is a quotient of sine and
/// cosine at the smaller of `p` and `1 - p`, so that neither tail loses digits.
///
/// At the upper pole use \(1 - 1/k\) for exactly one, with \(k\) contributing
/// markers. With equal weights each such term tends to \(-1/\pi\) after
/// division by \(k\), so a window with many ties can mask a small p-value.
/// If all inputs are one, return one.
pub fn cauchy_combination_p(p_values: &[f64], weights: Option<&[f64]>) -> f64 {
    if p_values.is_empty() {
        return 1.0;
    }

    let mut valid_count = 0usize;
    let mut single_p = 1.0_f64;
    let mut any_below_one = false;
    for (idx, &raw_p) in p_values.iter().enumerate() {
        let w = match weights {
            Some(ws) if idx < ws.len() && ws[idx] > 0.0 && ws[idx].is_finite() => ws[idx],
            Some(_) => 0.0,
            None => 1.0,
        };
        if w <= 0.0 || !raw_p.is_finite() {
            continue;
        }
        let clamped = raw_p.clamp(0.0, 1.0);
        valid_count += 1;
        single_p = clamped;
        if clamped < 1.0 {
            any_below_one = true;
        }
    }

    if valid_count == 0 || !any_below_one {
        return 1.0;
    }
    if valid_count == 1 {
        return single_p;
    }

    // The cotangent at 1 - 1/k is of order -k before normalization.
    // Accumulate positive and negative terms with compensation.
    let upper_cap = 1.0 - 1.0 / (valid_count as f64);
    let mut w_sum = crate::eft::Sum2::new();
    let mut t_stat = crate::eft::Sum2::new();
    for (idx, &raw_p) in p_values.iter().enumerate() {
        let w = match weights {
            Some(ws) if idx < ws.len() && ws[idx] > 0.0 && ws[idx].is_finite() => ws[idx],
            Some(_) => 0.0,
            None => 1.0,
        };
        if w <= 0.0 || !raw_p.is_finite() {
            continue;
        }
        let p = if raw_p >= 1.0 {
            upper_cap
        } else {
            raw_p.max(1e-300)
        };
        w_sum.add(w);
        // tan((0.5 - p) * pi) from sine and cosine of a multiple of pi. The multiple
        // is `p` below 0.25 and `1 - p` above 0.75, because there 0.5 - p would
        // cancel digits. Each difference that is formed is exact.
        let cauchy_term = if p < 0.25 {
            let (sin, cos) = sincospi_certified(p);
            cos / sin
        } else if p > 0.75 {
            let (sin, cos) = sincospi_certified(1.0 - p);
            -cos / sin
        } else {
            let (sin, cos) = sincospi_certified(0.5 - p);
            sin / cos
        };
        t_stat.add_prod(w, cauchy_term);
    }
    let w_total = w_sum.value();
    if w_total <= 0.0 {
        return 1.0;
    }
    let t_norm = t_stat.value() / w_total;
    // The upper tail of the Cauchy distribution, 1/2 - atan(t)/pi.
    half_minus_atan_over_pi(t_norm).clamp(0.0, 1.0)
}

/// Fisher's method for combining independent p-values:
/// \(X^2 = -2 \sum_{i=1}^k \ln(p_i) \sim \chi^2_{2k}\).
///
/// Returns `(chi2_statistic, combined_p_value)`.
pub fn fisher_combined_p(p_values: &[f64]) -> (f64, f64) {
    if p_values.is_empty() {
        return (0.0, 1.0);
    }
    let mut stat = crate::eft::Sum2::new();
    let mut count = 0u32;
    for &raw_p in p_values {
        if raw_p.is_finite() {
            let p = raw_p.clamp(1e-300, 1.0);
            stat.add(-2.0 * ln_certified(p));
            count += 1;
        }
    }
    if count == 0 {
        return (0.0, 1.0);
    }
    let stat_val = stat.value();
    let p = chi2_sf(stat_val, 2 * count).clamp(0.0, 1.0);
    (stat_val, p)
}

/// Result of a stratified Cochran–Mantel–Haenszel (CMH) + Breslow–Day test.
#[derive(Clone, Copy, Debug)]
pub struct CmhResult {
    /// CMH chi-squared statistic (1 df, with continuity correction when enabled).
    pub chi2: f64,
    /// CMH two-sided p-value (floored at 1e-16).
    pub p_value: f64,
    /// Mantel–Haenszel common odds ratio across informative strata.
    pub common_odds_ratio: f64,
    /// Breslow–Day homogeneity chi-squared statistic across strata, with the
    /// correction of Tarone (1985).
    pub breslow_day_stat: f64,
    /// Breslow–Day degrees of freedom (`informative_strata - 1`).
    pub breslow_day_df: u32,
    /// Breslow–Day p-value (small values indicate stratum-specific sex linkage).
    pub breslow_day_p: f64,
    /// Number of informative strata (nonzero variance).
    pub n_informative_strata: u32,
}

/// Stratified Cochran–Mantel–Haenszel (CMH) test and Breslow–Day homogeneity
/// test across `K` population strata.
///
/// Each stratum tuple is `(n_g1, n_g2, total_g1, total_g2)`.
///
/// The homogeneity test compares the carriers of group 1 in each stratum with the
/// number that the common odds ratio gives there. The Mantel–Haenszel estimate of this
/// ratio leaves a sum of the differences that is not zero, which makes the statistic of
/// Breslow and Day too large. The correction of Tarone (1985) takes the square of this
/// sum over its variance away, and the rest follows a chi-squared distribution.
pub fn cochran_mantel_haenszel(
    strata: &[(u32, u32, u32, u32)],
    continuity_correction: bool,
) -> CmhResult {
    let mut sum_diff = crate::eft::Sum2::new();
    let mut sum_var = crate::eft::Sum2::new();
    let mut mh_num = crate::eft::Sum2::new();
    let mut mh_den = crate::eft::Sum2::new();
    let mut informative = 0u32;

    for &(a_u, c_u, r1_u, r2_u) in strata {
        if a_u > r1_u || c_u > r2_u || r1_u == 0 || r2_u == 0 {
            continue;
        }
        let a = a_u as f64;
        let b = (r1_u - a_u) as f64;
        let c = c_u as f64;
        let d = (r2_u - c_u) as f64;
        let n1 = r1_u as f64;
        let n2 = r2_u as f64;
        let m1 = a + c;
        let m0 = b + d;
        let n = n1 + n2;
        if n <= 1.0 || m1 == 0.0 || m0 == 0.0 {
            continue;
        }
        let exp_a = n1 * m1 / n;
        let var_a = n1 * n2 * m1 * m0 / (n * n * (n - 1.0));
        if var_a <= 0.0 {
            continue;
        }
        informative += 1;
        sum_diff.add(a - exp_a);
        sum_var.add(var_a);
        mh_num.add((a * d) / n);
        mh_den.add((b * c) / n);
    }

    let sum_diff = sum_diff.value();
    let sum_var = sum_var.value();
    let mh_num = mh_num.value();
    let mh_den = mh_den.value();

    if informative == 0 || sum_var <= 0.0 {
        return CmhResult {
            chi2: 0.0,
            p_value: 1.0,
            common_odds_ratio: 1.0,
            breslow_day_stat: 0.0,
            breslow_day_df: 0,
            breslow_day_p: 1.0,
            n_informative_strata: 0,
        };
    }

    let num = if continuity_correction {
        (sum_diff.abs() - 0.5).max(0.0)
    } else {
        sum_diff.abs()
    };
    let chi2 = (num * num) / sum_var;
    let p_value = chi_squared_p(chi2).clamp(1e-16, 1.0);
    let common_or = if mh_den > 0.0 {
        mh_num / mh_den
    } else if mh_num > 0.0 {
        f64::INFINITY
    } else {
        1.0
    };

    // Breslow-Day homogeneity test (requires >= 2 informative strata and finite positive OR).
    let mut bd_stat = crate::eft::Sum2::new();
    let mut bd_diff = crate::eft::Sum2::new();
    let mut bd_var = crate::eft::Sum2::new();
    let mut bd_strata = 0u32;
    if informative >= 2 && common_or.is_finite() && common_or > 0.0 {
        for &(a_u, c_u, r1_u, r2_u) in strata {
            if a_u > r1_u || c_u > r2_u || r1_u == 0 || r2_u == 0 {
                continue;
            }
            let a = a_u as f64;
            let b = (r1_u - a_u) as f64;
            let c = c_u as f64;
            let d = (r2_u - c_u) as f64;
            let n1 = r1_u as f64;
            let n2 = r2_u as f64;
            let m1 = a + c;
            let m0 = b + d;
            if m1 == 0.0 || m0 == 0.0 {
                continue;
            }
            // Solve quadratic: A*(n2 - m1 + A) / ((n1 - A)*(m1 - A)) = common_or
            let a_exp = solve_breslow_day_expected_a(n1, n2, m1, common_or);
            let b_exp = n1 - a_exp;
            let c_exp = m1 - a_exp;
            let d_exp = n2 - c_exp;
            if a_exp > 1e-12 && b_exp > 1e-12 && c_exp > 1e-12 && d_exp > 1e-12 {
                let var_bd = 1.0 / (1.0 / a_exp + 1.0 / b_exp + 1.0 / c_exp + 1.0 / d_exp);
                if var_bd > 0.0 {
                    bd_stat.add((a - a_exp) * (a - a_exp) / var_bd);
                    bd_diff.add(a - a_exp);
                    bd_var.add(var_bd);
                    bd_strata += 1;
                }
            }
        }
    }
    // The correction of Tarone. It is at most as large as the sum, up to rounding.
    let bd_stat = if bd_strata > 0 {
        let correction = bd_diff.value() * bd_diff.value() / bd_var.value();
        (bd_stat.value() - correction).max(0.0)
    } else {
        0.0
    };
    let bd_df = bd_strata.saturating_sub(1);
    let bd_p = if bd_df > 0 {
        chi2_sf(bd_stat, bd_df).clamp(1e-16, 1.0)
    } else {
        1.0
    };

    CmhResult {
        chi2,
        p_value,
        common_odds_ratio: common_or,
        breslow_day_stat: bd_stat,
        breslow_day_df: bd_df,
        breslow_day_p: bd_p,
        n_informative_strata: informative,
    }
}

/// Solve for expected cell `a_exp` in `[max(0, m1 - n2), min(n1, m1)]`
/// satisfying `a_exp * (n2 - m1 + a_exp) = or * (n1 - a_exp) * (m1 - a_exp)`.
fn solve_breslow_day_expected_a(n1: f64, n2: f64, m1: f64, or: f64) -> f64 {
    let lo = (m1 - n2).max(0.0);
    let hi = n1.min(m1);
    if (or - 1.0).abs() < 1e-12 {
        return (n1 * m1 / (n1 + n2)).clamp(lo, hi);
    }
    // (1 - or) A^2 + ((n2 - m1) + or*(n1 + m1)) A - or*n1*m1 = 0
    // One root lies between `lo` and `hi`. Both are free of cancellation, also for an
    // `or` near 1.0, where the quadratic coefficient vanishes.
    let qa = 1.0 - or;
    let qb = or.mul_add(n1 + m1, n2 - m1);
    let qc = -or * n1 * m1;
    let (lower, upper) = solve_quadratic_real(qa, qb, qc).unwrap_or_else(|| {
        let double = -0.5 * qb / qa;
        (double, double)
    });
    if lower >= lo - 1e-9 && lower <= hi + 1e-9 {
        lower.clamp(lo, hi)
    } else {
        upper.clamp(lo, hi)
    }
}

/// Precomputed null logistic regression model `y ~ 1 + C_1 + ... + C_k` for
/// ultra-fast \(O(n \cdot p)\) (or \(O(\text{nnz} \cdot p)\) on binary bitsets)
/// **Rao Score Testing** across millions of markers.
///
/// Fits the null model once via IRLS (with mild ridge stabilization \(10^{-6}\)),
/// stores `resid = y - mu`, `w = mu * (1 - mu)`, `wx` (`p x n` row-major), and
/// `inv_xtwx = (X^T W X)^{-1}` (`p x p`).
///
/// For any candidate marker vector `g`:
/// - Score \(U = g^\top (y - \hat\mu)\)
/// - Variance \(V = g^\top W g - (g^\top W X)(X^\top W X)^{-1}(X^\top W g)\)
/// - Score statistic \(T = U^2 / V \sim \chi^2_1\) under \(H_0\).
#[derive(Clone, Debug)]
pub struct RaoScoreNullModel {
    n: usize,
    p: usize,
    /// Null residuals `y_i - mu_i` (length `n`).
    pub resid: Vec<f64>,
    /// Null IRLS weights `mu_i * (1 - mu_i)` (length `n`).
    pub weights: Vec<f64>,
    /// Column-major / covariate-major `wx[j * n + i] = w_i * X_{i,j}` (`p * n`).
    wx: Vec<f64>,
    /// Inverse Fisher information `(X^T W X)^{-1}` (`p * p`).
    inv_xtwx: Vec<f64>,
    /// Fitted null coefficients `beta` (length `p`).
    pub beta: Vec<f64>,
}

impl RaoScoreNullModel {
    /// Fit null logistic model `y ~ X` (`x` is row-major `n x p`, first column
    /// should be the intercept `1.0`) and precompute the Rao projection operators.
    pub fn fit(x: &[f64], y: &[f64], n: usize, p: usize, max_iter: usize) -> Result<Self, String> {
        if n == 0 || p == 0 || x.len() != n * p || y.len() != n {
            return Err("RaoScoreNullModel::fit: invalid matrix dimensions".to_string());
        }
        let mut beta = vec![0.0_f64; p];
        let mut mu = vec![0.5_f64; n];
        let mut one_minus_mu = vec![0.5_f64; n];
        let mut grad = vec![crate::eft::Sum2::new(); p];
        let mut info = vec![crate::eft::Sum2::new(); p * p];

        // Try exact unpenalized IRLS first so X^T (y - mu) = 0 to machine precision;
        // add a tiny diagonal ridge only if Fisher information is near-singular.
        for _ in 0..max_iter {
            for i in 0..n {
                let row = &x[i * p..(i + 1) * p];
                let eta = crate::eft::dot2(row, &beta);
                let (m, om) = sigmoid_pair(eta, 1e-8);
                mu[i] = m;
                one_minus_mu[i] = om;
            }
            grad.fill(crate::eft::Sum2::new());
            info.fill(crate::eft::Sum2::new());
            for i in 0..n {
                let r = y[i] - mu[i];
                let w = mu[i] * one_minus_mu[i];
                let row = &x[i * p..(i + 1) * p];
                for j1 in 0..p {
                    let x1 = row[j1];
                    grad[j1].add_prod(x1, r);
                    let wx1 = x1 * w;
                    let irow = &mut info[j1 * p..(j1 + 1) * p];
                    for j2 in 0..p {
                        irow[j2].add_prod(wx1, row[j2]);
                    }
                }
            }
            let grad_vals: Vec<f64> = grad.iter().map(crate::eft::Sum2::value).collect();
            let mut info_vals: Vec<f64> = info.iter().map(crate::eft::Sum2::value).collect();
            let min_diag = (0..p)
                .map(|j| info_vals[j * p + j].abs())
                .fold(f64::INFINITY, f64::min);
            if min_diag < 1e-10 {
                for j in 1..p {
                    info_vals[j * p + j] += 1e-6;
                }
            }
            let step = solve_linear(&info_vals, &grad_vals, p);
            let mut max_step = 0.0_f64;
            for j in 0..p {
                beta[j] += step[j];
                max_step = max_step.max(step[j].abs());
            }
            if max_step < 1e-10 {
                break;
            }
        }

        // Recompute final mu, resid, weights, wx, and (X^T W X)^{-1}.
        let mut resid = vec![0.0_f64; n];
        let mut weights = vec![0.0_f64; n];
        let mut wx = vec![0.0_f64; p * n];
        info.fill(crate::eft::Sum2::new());

        for i in 0..n {
            let row = &x[i * p..(i + 1) * p];
            let eta = crate::eft::dot2(row, &beta);
            let (m, om) = sigmoid_pair(eta, 1e-8);
            let w = m * om;
            resid[i] = y[i] - m;
            weights[i] = w;
            for j1 in 0..p {
                let wx1 = w * row[j1];
                wx[j1 * n + i] = wx1;
                let irow = &mut info[j1 * p..(j1 + 1) * p];
                for j2 in 0..p {
                    irow[j2].add_prod(wx1, row[j2]);
                }
            }
        }
        let mut info_vals: Vec<f64> = info.iter().map(crate::eft::Sum2::value).collect();
        let inv_xtwx = match invert_matrix(&info_vals, p) {
            Ok(inv) => inv,
            Err(_) => {
                for j in 1..p {
                    info_vals[j * p + j] += 1e-6;
                }
                invert_matrix(&info_vals, p)?
            }
        };

        Ok(Self {
            n,
            p,
            resid,
            weights,
            wx,
            inv_xtwx,
            beta,
        })
    }

    /// Evaluate the Rao score test for a general numeric predictor `g` (length `n`,
    /// e.g. binary presence or log-transformed depth).
    ///
    /// Returns `(score_u, variance_v, chi2_stat, p_value)`.
    #[inline]
    pub fn score_test_dense(&self, g: &[f64]) -> (f64, f64, f64, f64) {
        debug_assert_eq!(g.len(), self.n);
        let mut u = crate::eft::Sum2::new();
        let mut wgg = crate::eft::Sum2::new();
        for (i, &gi) in g.iter().enumerate().take(self.n) {
            if gi != 0.0 {
                u.add_prod(gi, self.resid[i]);
                wgg.add_prod(self.weights[i], gi * gi);
            }
        }
        let mut c = [0.0_f64; 32];
        let mut c_heap = Vec::new();
        let c_slice: &mut [f64] = if self.p <= 32 {
            &mut c[..self.p]
        } else {
            c_heap.resize(self.p, 0.0);
            &mut c_heap
        };
        for (j, slot) in c_slice.iter_mut().enumerate().take(self.p) {
            let wx_j = &self.wx[j * self.n..(j + 1) * self.n];
            *slot = crate::eft::dot2(wx_j, &g[..self.n]);
        }
        self.finalize_score(u.value(), wgg.value(), c_slice)
    }

    /// Ultra-fast Rao score test for a binary 0/1 marker encoded as a list of
    /// active sample indices (length `nnz` out of `n`). Complexity: `O(nnz * p)`.
    #[inline]
    pub fn score_test_binary_indices(&self, active_indices: &[usize]) -> (f64, f64, f64, f64) {
        let mut u = crate::eft::Sum2::new();
        let mut wgg = crate::eft::Sum2::new();
        let mut c_stack = [crate::eft::Sum2::new(); 32];
        let mut c_heap = Vec::new();
        let c_acc: &mut [crate::eft::Sum2] = if self.p <= 32 {
            &mut c_stack[..self.p]
        } else {
            c_heap.resize(self.p, crate::eft::Sum2::new());
            &mut c_heap
        };
        for &i in active_indices {
            u.add(self.resid[i]);
            wgg.add(self.weights[i]);
            for (j, slot) in c_acc.iter_mut().enumerate() {
                slot.add(self.wx[j * self.n + i]);
            }
        }
        let mut c_vals_stack = [0.0_f64; 32];
        let mut c_vals_heap = Vec::new();
        let c_slice: &mut [f64] = if self.p <= 32 {
            &mut c_vals_stack[..self.p]
        } else {
            c_vals_heap.resize(self.p, 0.0);
            &mut c_vals_heap
        };
        for (dst, src) in c_slice.iter_mut().zip(c_acc.iter()) {
            *dst = src.value();
        }
        self.finalize_score(u.value(), wgg.value(), c_slice)
    }

    #[inline]
    fn finalize_score(&self, u: f64, wgg: f64, c: &[f64]) -> (f64, f64, f64, f64) {
        let mut quad = crate::eft::Sum2::new();
        for (j1, &cj1) in c.iter().enumerate().take(self.p) {
            let row = &self.inv_xtwx[j1 * self.p..(j1 + 1) * self.p];
            let acc = crate::eft::dot2(row, &c[..self.p]);
            quad.add_prod(cj1, acc);
        }
        let v = wgg - quad.value();
        // Collinearity guard: if >99.9% of weighted marker variance is already
        // spanned by the null covariate space (e.g. a marker defining PC1),
        // it carries no independent signal above population structure.
        if v <= (1e-3 * wgg).max(1e-12) || !u.is_finite() {
            return (u, v.max(0.0), 0.0, 1.0);
        }
        let chi2 = (u * u) / v;
        let p = chi_squared_p(chi2).clamp(1e-16, 1.0);
        (u, v, chi2, p)
    }
}

/// Invert a small `p x p` matrix via Gauss–Jordan elimination with partial pivoting.
fn invert_matrix(a: &[f64], p: usize) -> Result<Vec<f64>, String> {
    let mut aug = vec![0.0_f64; p * 2 * p];
    for i in 0..p {
        for j in 0..p {
            aug[i * 2 * p + j] = a[i * p + j];
        }
        aug[i * 2 * p + p + i] = 1.0;
    }
    let w = 2 * p;
    for col in 0..p {
        let mut pivot_row = col;
        let mut max_abs = aug[col * w + col].abs();
        for row in (col + 1)..p {
            let v = aug[row * w + col].abs();
            if v > max_abs {
                max_abs = v;
                pivot_row = row;
            }
        }
        if max_abs < 1e-15 {
            return Err("singular Fisher information matrix in RaoScoreNullModel".to_string());
        }
        if pivot_row != col {
            for j in 0..w {
                aug.swap(col * w + j, pivot_row * w + j);
            }
        }
        let inv_piv = 1.0 / aug[col * w + col];
        for j in col..w {
            aug[col * w + j] *= inv_piv;
        }
        for row in 0..p {
            if row == col {
                continue;
            }
            let factor = aug[row * w + col];
            if factor != 0.0 {
                for j in col..w {
                    aug[row * w + j] -= factor * aug[col * w + j];
                }
            }
        }
    }
    let mut inv = vec![0.0_f64; p * p];
    for i in 0..p {
        for j in 0..p {
            inv[i * p + j] = aug[i * w + p + j];
        }
    }
    Ok(inv)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_broken_stick_expectations_and_stopping_rule() {
        assert!(broken_stick_expectations(0).is_empty());
        let b4 = broken_stick_expectations(4);
        assert_eq!(b4.len(), 4);
        // Exact analytical values for p = 4: (25/48, 13/48, 7/48, 3/48)
        assert!((b4[0] - 25.0 / 48.0).abs() < 1e-12);
        assert!((b4[1] - 13.0 / 48.0).abs() < 1e-12);
        assert!((b4[2] - 7.0 / 48.0).abs() < 1e-12);
        assert!((b4[3] - 3.0 / 48.0).abs() < 1e-12);
        assert!((b4.iter().sum::<f64>() - 1.0).abs() < 1e-12);

        // One strong sex-separating axis + 3 flat noise axes -> 1 significant PC
        assert_eq!(broken_stick_significant_pcs(&[8.0, 0.7, 0.65, 0.65]), 1);
        // Flat isotropic noise -> 0 significant PCs
        assert_eq!(broken_stick_significant_pcs(&[1.0, 1.0, 1.0, 1.0]), 0);
        // Two strong axes (e.g. population structure + sex) -> 2 significant PCs
        assert_eq!(broken_stick_significant_pcs(&[6.0, 3.5, 0.25, 0.25]), 2);
    }

    #[test]
    fn test_chi_squared_known_values() {
        // 10 males with marker, 0 females, out of 15 males and 10 females
        let chi_sq = chi_squared_yates(10, 0, 15, 10);
        assert!(chi_sq > 0.0);
        let p = chi_squared_p(chi_sq);
        assert!(p < 0.05);
    }

    #[test]
    fn test_equal_distribution_not_significant() {
        // 5 males, 5 females, out of 10 each -- no association
        let p = p_association(5, 5, 10, 10);
        assert!(p > 0.05);
    }

    #[test]
    fn test_p_association_floor() {
        // Extreme case: should be capped at 1e-16
        let p = p_association(20, 0, 20, 20);
        assert!(p >= 1e-16);
    }

    #[test]
    fn test_chi_squared_yates_large_values_no_overflow() {
        // These inputs make the u32 cross product exceed i64::MAX while fitting in u64.
        let ng1: u32 = 3_000_000_000;
        let ng2: u32 = 3_000_000_000;
        let tg1: u32 = 4_000_000_000;
        let tg2: u32 = 4_000_000_000;
        let chi = chi_squared_yates(ng1, ng2, tg1, tg2);
        assert!(chi.is_finite(), "chi2 must be finite, got {chi}");
        // Cross-check with explicit wide arithmetic (u64 intermediates)
        let n = (tg1 as u64 + tg2 as u64) as f64;
        let ad = (ng1 as u64) * (tg2 as u64);
        let bc = (ng2 as u64) * (tg1 as u64);
        let adbc = ad.abs_diff(bc) as f64;
        let y = (adbc - n / 2.0).max(0.0);
        let na = (ng1 as u64 + ng2 as u64) as f64;
        let nb = n - na;
        let ns = tg1 as f64;
        let nf = tg2 as f64;
        let expected = n * y * y / (ns * nf * na * nb);
        assert!(
            (chi - expected).abs() < 1e-4,
            "chi2 mismatch: {chi} vs {expected}"
        );
    }

    #[test]
    fn test_bonferroni() {
        assert_eq!(bonferroni_correct(0.01, 10), 0.1);
        assert_eq!(bonferroni_correct(0.5, 10), 1.0); // capped at 1.0
    }

    #[test]
    fn test_group_bias() {
        let bias = group_bias(10, 10, 0, 10);
        assert!((bias - 1.0).abs() < f64::EPSILON);
        let bias = group_bias(0, 10, 10, 10);
        assert!((bias - (-1.0)).abs() < f64::EPSILON);
    }

    #[test]
    fn test_find_median_odd() {
        let mut data = vec![3, 1, 2];
        assert_eq!(find_median(&mut data), 2.0);
    }

    #[test]
    fn test_find_median_even() {
        let mut data = vec![4, 1, 3, 2];
        assert_eq!(find_median(&mut data), 2.5);
    }

    #[test]
    fn test_find_median_avoids_overflow_at_maximum_depth() {
        let mut data = vec![u16::MAX - 1, u16::MAX];
        assert_eq!(find_median(&mut data), 65_534.5);
    }

    #[test]
    fn test_find_median_matches_sorted_definition() {
        for seed in 0u64..40 {
            let mut rng = seed;
            let n = 1 + (rng % 64) as usize;
            let mut data: Vec<u16> = (0..n)
                .map(|_| {
                    rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                    (rng >> 33) as u16
                })
                .collect();
            let mut sorted = data.clone();
            sorted.sort_unstable();
            let lower = f64::from(sorted[(n - 1) / 2]);
            let upper = f64::from(sorted[n / 2]);
            let expected = (lower + upper) / 2.0;
            assert_eq!(find_median(&mut data), expected, "seed={seed} n={n}");
        }
    }

    // === G-test ===

    #[test]
    fn nearly_equal_proportions_keep_their_g_statistic() {
        // erfc(sqrt(sum(o ln(o/e)))) evaluated with 90 decimal digits.
        for (n, extra, expected) in [
            (4_000_000_000, 4, 0.999_928_635_035_449),
            (4_000_000_000, 18, 0.999_678_857_667_763_3),
            (1_000_000, 2, 0.997_743_244_674_811_2),
        ] {
            let p = g_test(n / 2, n / 2 + extra, n, n);
            assert!((p - expected).abs() < 2e-15, "{n} {extra}: {p}");
            assert_eq!(p, g_test(n / 2 + extra, n / 2, n, n));
        }
    }

    #[test]
    fn fisher_tails_keep_their_relative_accuracy_in_both_orders() {
        // Sum the two tails from their first admissible tables at 90 digits.
        for (a, c, n, m, expected) in [
            (
                1_892_248_690,
                789_836_782,
                3_057_917_462,
                1_276_145_584,
                8.975_604_985_843_787e-14,
            ),
            (
                1_037_373_975,
                900_983_610,
                3_773_055_587,
                3_276_060_179,
                2.954_971_596_936_83e-13,
            ),
            (1, 38, 23, 40, 1.147_739_982_797_646e-13),
        ] {
            let p = fisher_exact(a, c, n, m);
            assert!((p / expected - 1.0).abs() < 5e-14, "{a} {c}: {p}");
            assert_eq!(p, fisher_exact(c, a, m, n));
        }
    }
    #[test]
    fn test_g_test_no_association() {
        let p = g_test(5, 5, 10, 10);
        assert!(
            p > 0.05,
            "equal distribution should not be significant: p={p}"
        );
    }

    #[test]
    fn test_g_test_strong_association() {
        let p = g_test(10, 0, 10, 10);
        assert!(
            p < 0.01,
            "all-male marker should be highly significant: p={p}"
        );
    }

    // === Fisher's exact ===
    #[test]
    fn test_fisher_exact_no_association() {
        let p = fisher_exact(3, 3, 6, 6);
        assert!(p > 0.05, "equal distribution: p={p}");
    }

    #[test]
    fn test_fisher_exact_strong_association() {
        let p = fisher_exact(6, 0, 6, 6);
        assert!(p < 0.05, "all-male marker: p={p}");
    }

    #[test]
    fn test_fisher_exact_small_sample() {
        // Fisher's should work well even with tiny samples
        let p = fisher_exact(2, 0, 2, 2);
        assert!(p > 0.0 && p <= 1.0, "valid p-value: p={p}");
    }

    #[test]
    fn test_fisher_exact_strong_signal_stable_sum() {
        // Strong association with enough tables that naive exp() sum would underflow many terms.
        // With logsumexp the p should still be correctly tiny but > 1e-16.
        let p = fisher_exact(20, 0, 25, 25);
        assert!(
            p > 0.0 && p < 1e-6,
            "strong signal should give very small p, got {p}"
        );
        assert!(
            p >= 1e-16,
            "p should not underflow to the floor incorrectly"
        );
    }

    // === Benjamini-Hochberg ===
    #[test]
    fn test_bh_fdr_basic() {
        let pvals = vec![0.01, 0.04, 0.03, 0.20, 0.50];
        let q = benjamini_hochberg(&pvals);
        assert_eq!(q.len(), 5);
        // All q-values should be >= corresponding p-values
        for (p, q) in pvals.iter().zip(q.iter()) {
            assert!(*q >= *p, "q={q} < p={p}");
        }
        // q-values should be <= 1.0
        for &qi in &q {
            assert!(qi <= 1.0);
        }
    }

    #[test]
    fn test_bh_fdr_monotone() {
        let pvals = vec![0.001, 0.01, 0.05, 0.1, 0.5];
        let q = benjamini_hochberg(&pvals);
        // On the order of increasing raw p, adjusted q must be non-decreasing
        // after the standard step-up (reverse cummin) procedure.
        let mut order: Vec<usize> = (0..pvals.len()).collect();
        order.sort_by(|&a, &b| pvals[a].total_cmp(&pvals[b]));
        for w in order.windows(2) {
            assert!(
                q[w[0]] <= q[w[1]] + 1e-15,
                "BH must be non-decreasing on p-sorted order: q[{}]={} > q[{}]={}",
                w[0],
                q[w[0]],
                w[1],
                q[w[1]]
            );
        }
        // Also q_i >= p_i (after adjustment and cap at 1)
        for (p, qi) in pvals.iter().zip(q.iter()) {
            assert!(*qi + 1e-15 >= *p, "q={qi} < p={p}");
            assert!(*qi <= 1.0);
        }
    }

    #[test]
    fn test_weighted_bh_matches_expanded_marker_values() {
        let grouped = vec![(0.20, 3), (0.01, 2), (0.50, 1)];
        let weighted = benjamini_hochberg_weighted(&grouped);
        let expanded = benjamini_hochberg(&[0.20, 0.20, 0.20, 0.01, 0.01, 0.50]);

        assert!((weighted[0] - expanded[0]).abs() < 1e-15);
        assert!((weighted[1] - expanded[3]).abs() < 1e-15);
        assert!((weighted[2] - expanded[5]).abs() < 1e-15);
    }

    #[test]
    fn test_weighted_bh_excludes_zero_weight_cells() {
        let grouped = vec![(1e-9, 0), (0.01, 2), (0.20, 3)];
        let weighted = benjamini_hochberg_weighted(&grouped);
        let expanded = benjamini_hochberg(&[0.01, 0.01, 0.20, 0.20, 0.20]);

        assert_eq!(weighted[0], 1.0);
        assert!((weighted[1] - expanded[0]).abs() < 1e-15);
        assert!((weighted[2] - expanded[2]).abs() < 1e-15);
    }

    #[test]
    fn test_fisher_exact_without_individuals_is_one() {
        // No other table has these margins, so none is less likely than the observed one
        assert_eq!(special::ln_hypergeometric(0, 0, 0, 0), 0.0);
        assert_eq!(fisher_exact(0, 0, 0, 0), 1.0);
        // One empty group leaves one table as well
        assert!((fisher_exact(0, 3, 0, 5) - 1.0).abs() < 1e-15);
        assert!((fisher_exact(2, 0, 4, 0) - 1.0).abs() < 1e-15);
    }

    #[test]
    fn test_fisher_exact_invalid_table_returns_one() {
        // present count exceeds group total — must not underflow
        let p = fisher_exact(5, 0, 3, 3);
        assert_eq!(p, 1.0);
        let p = g_test(5, 0, 3, 3);
        assert_eq!(p, 1.0);
    }

    #[test]
    fn test_group_bias_empty_group() {
        assert_eq!(group_bias(0, 0, 5, 10), 0.0);
        assert_eq!(group_bias(5, 10, 0, 0), 0.0);
    }

    #[test]
    fn test_fisher_exact_two_sided_known_table() {
        // Classic 2×2: [[1,9],[11,3]] → strong association, two-sided p tiny.
        // a=1 present g1 of 10; c=11 present g2 of 14 — use counts as n_g, totals.
        // Table: g1 present=8 of 12, g2 present=1 of 12 (clear association).
        let p = fisher_exact(8, 1, 12, 12);
        assert!(
            p < 0.05,
            "two-sided Fisher should flag strong imbalance: p={p}"
        );
        // Symmetric table should not be significant
        let p_eq = fisher_exact(6, 6, 12, 12);
        assert!(
            p_eq > 0.5,
            "balanced table two-sided p should be large: {p_eq}"
        );
    }

    // === Bayes Factor ===
    #[test]
    fn test_bayes_factor_no_association() {
        let bf = bayes_factor_2x2(5, 5, 10, 10);
        assert!(bf < 3.0, "equal distribution BF should be < 3: BF={bf}");
    }

    #[test]
    fn test_bayes_factor_strong_association() {
        let bf = bayes_factor_2x2(10, 0, 10, 10);
        assert!(bf > 10.0, "all-male marker BF should be > 10: BF={bf}");
    }

    #[test]
    fn test_bayes_factor_of_an_impossible_table_is_nan() {
        assert!(bayes_factor_2x2(11, 0, 10, 10).is_nan());
        assert!(bayes_factor_2x2(0, 11, 10, 10).is_nan());
    }

    #[test]
    fn test_configurable_bayes_factor_uniform_profile_matches_compatibility_api() {
        let model = BayesFactorModel::uniform_v1();
        let configured = bayes_factor_2x2_with_model(10, 0, 10, 10, &model).unwrap();
        let compatibility = bayes_factor_2x2(10, 0, 10, 10);

        assert_eq!(configured, compatibility);
    }

    #[test]
    fn test_configurable_bayes_factor_uses_distinct_group_and_null_priors() {
        let model = BayesFactorModel {
            alternative_group1: BetaPrior {
                alpha: 8.0,
                beta: 2.0,
            },
            alternative_group2: BetaPrior {
                alpha: 2.0,
                beta: 8.0,
            },
            null: BetaPrior {
                alpha: 10.0,
                beta: 10.0,
            },
        };
        let directional = bayes_factor_2x2_with_model(9, 1, 10, 10, &model).unwrap();
        let uniform = bayes_factor_2x2(9, 1, 10, 10);

        assert!(
            directional > uniform,
            "directional={directional}, uniform={uniform}"
        );
    }

    #[test]
    fn test_configurable_bayes_factor_rejects_non_positive_prior_shapes() {
        let model = BayesFactorModel {
            alternative_group1: BetaPrior {
                alpha: 0.0,
                beta: 1.0,
            },
            ..BayesFactorModel::uniform_v1()
        };

        let error = bayes_factor_2x2_with_model(5, 5, 10, 10, &model).unwrap_err();
        assert_eq!(error.field(), "alternative_group1.alpha");
    }

    // === Posterior sex-linked ===
    #[test]
    fn directional_posterior_retains_both_tails() {
        let low = posterior_sex_linked(10, 10, 20, 20, 0.01, 0.9);
        let odds = (0.9_f64 * 0.1 / 0.25).powi(20) / 99.0;
        assert!((low / (odds / (1.0 + odds)) - 1.0).abs() < 1e-13);
        let high = posterior_sex_linked(22, 0, 22, 22, 0.01, 0.9);
        let odds = (1.8_f64.powi(44) + 0.2_f64.powi(44)) / 198.0;
        assert!(high < 1.0 && (high - odds / (1.0 + odds)).abs() < 1e-15);
    }
    #[test]
    fn test_posterior_strong_signal() {
        let post = posterior_sex_linked(10, 0, 10, 10, 0.01, 0.9);
        assert!(
            post > 0.9,
            "strong signal should have high posterior: {post}"
        );
    }

    #[test]
    fn test_posterior_strong_signal_is_symmetric() {
        let group1 = posterior_sex_linked(10, 0, 10, 10, 0.01, 0.9);
        let group2 = posterior_sex_linked(0, 10, 10, 10, 0.01, 0.9);
        assert!(
            group1 > 0.9,
            "group1-linked posterior should be high: {group1}"
        );
        assert!(
            group2 > 0.9,
            "group2-linked posterior should be high: {group2}"
        );
        assert!(
            (group1 - group2).abs() < 1e-12,
            "posterior should be symmetric: group1={group1}, group2={group2}"
        );
    }

    #[test]
    fn test_posterior_no_signal() {
        let post = posterior_sex_linked(5, 5, 10, 10, 0.01, 0.9);
        assert!(
            post < 0.1,
            "equal distribution should have low posterior: {post}"
        );
    }

    // === Empirical Bayes EM ===
    #[test]
    fn test_em_convergence() {
        let counts = vec![
            (10, 0),
            (9, 1),
            (10, 0), // sex-linked
            (5, 5),
            (4, 6),
            (6, 4),
            (5, 5),
            (5, 5),
            (5, 5),
            (5, 5), // null
        ];
        let (pi, posteriors) = empirical_bayes_em(&counts, 10, 10, 0.9, 50);
        assert!(pi > 0.0 && pi < 1.0, "pi should converge: {pi}");
        // Sex-linked markers should have higher posteriors
        let avg_linked: f64 = posteriors[..3].iter().sum::<f64>() / 3.0;
        let avg_null: f64 = posteriors[3..].iter().sum::<f64>() / 7.0;
        assert!(
            avg_linked > avg_null,
            "linked={avg_linked} should > null={avg_null}"
        );
    }

    // === Logistic regression ===
    #[test]
    fn test_logistic_basic() {
        // Simple separable data: 4 samples, 1 predictor
        let x = vec![
            1.0, -2.0, // intercept, x for sample 0
            1.0, -1.0, 1.0, 1.0, 1.0, 2.0,
        ];
        let y = vec![0.0, 0.0, 1.0, 1.0];
        let beta = logistic_regression(&x, &y, 4, 2, 50);
        assert_eq!(beta.len(), 2);
        // beta[1] should be positive (higher x -> higher P(y=1))
        assert!(beta[1] > 0.0, "slope should be positive: {}", beta[1]);
    }

    // === Cg formatter (must match C++ %g 6 sigdig + trim for golden files) ===
    #[test]
    fn test_cg_basic_and_small_p() {
        // Common p-value outputs from chi_squared_p
        assert_eq!(format!("{}", Cg(0.05)), "0.05");
        assert_eq!(format!("{}", Cg(0.01)), "0.01");
        assert_eq!(format!("{}", Cg(1e-16)), "1e-16");
        assert_eq!(format!("{}", Cg(0.0)), "0");
        assert_eq!(format!("{}", Cg(1.0)), "1");
    }

    #[test]
    fn test_cg_significant_digits_and_scientific() {
        // 6 significant digits, trailing zeros trimmed, switches to sci for |exp| large
        assert_eq!(format!("{}", Cg(1.23456789)), "1.23457");
        assert_eq!(format!("{}", Cg(123456.789)), "123457");
        assert_eq!(format!("{}", Cg(1.23456e-10)), "1.23456e-10");
        assert_eq!(format!("{}", Cg(9.99999e-5)), "9.99999e-05");
    }

    #[test]
    fn test_cg_used_in_p_association_matches_expected_strings() {
        // End-to-end: p values that appear in distrib/signif outputs must format consistently
        let p = p_association(10, 0, 15, 10);
        let s = format!("{}", Cg(p));
        // Must be a short non-scientific or e- form, never garbage
        assert!(s.len() <= 12 && (s.contains('.') || s.contains('e')));
    }

    #[test]
    fn test_cg_exponent_boundary_cases() {
        // These values are known to cause log10().floor() off-by-one in naive impls
        assert_eq!(format!("{}", Cg(10.0)), "10");
        assert_eq!(format!("{}", Cg(100.0)), "100");
        assert_eq!(format!("{}", Cg(0.1)), "0.1");
        assert_eq!(format!("{}", Cg(0.01)), "0.01");
        assert_eq!(format!("{}", Cg(1e-4)), "0.0001");
        // Very close to power of 10 from below
        assert_eq!(format!("{}", Cg(9.999999999999998)), "10");
        // Rounding to six digits can lead to the next exponent, and to the other notation
        assert_eq!(format!("{}", Cg(9.999999e-6)), "1e-05");
        assert_eq!(format!("{}", Cg(9.9999999e-5)), "0.0001");
        assert_eq!(format!("{}", Cg(999_999.9)), "1e+06");
        // Small scientific that must not become 0.000099999...
        let s = format!("{}", Cg(9.99999e-5));
        assert!(s == "9.99999e-05" || s == "0.0001" || s.starts_with("1e-04"));
    }

    #[test]
    fn test_cg_smallest_and_other_numbers() {
        assert_eq!(format!("{}", Cg(2.5e-308)), "2.5e-308");
        assert_eq!(format!("{}", Cg(1.25e-316)), "1.25e-316");
        assert_eq!(format!("{}", Cg(5e-324)), "4.94066e-324");
        assert_eq!(format!("{}", Cg(-1.5e-310)), "-1.5e-310");
        assert_eq!(format!("{}", Cg(1.7e308)), "1.7e+308");
        assert_eq!(format!("{}", Cg(f64::INFINITY)), "inf");
        assert_eq!(format!("{}", Cg(f64::NAN)), "NaN");
        // Every number can be read again, to six digits
        for exp in -323..=307 {
            let val: f64 = format!("3.14159e{exp}").parse().unwrap();
            let read: f64 = format!("{}", Cg(val)).parse().unwrap();
            assert!((read / val - 1.0).abs() < 1e-5 || exp < -317, "{val:e}");
        }
    }

    #[test]
    fn test_cg_agrees_with_c_at_the_borders() {
        // Expected: printf("%g") of C.
        for (value, expected) in [
            (1e-310, "1e-310"),
            (3.4e-316, "3.4e-316"),
            (5e-324, "4.94066e-324"),
            (f64::MIN_POSITIVE, "2.22507e-308"),
            (f64::MAX, "1.79769e+308"),
            (1e300, "1e+300"),
            (-2.5e-7, "-2.5e-07"),
            (999999.9, "1e+06"),
            (99999.95, "99999.9"),
            (9.9999999e-6, "1e-05"),
            (9.999999e-5, "0.0001"),
        ] {
            assert_eq!(format!("{}", Cg(value)), expected);
        }
    }

    #[test]
    fn test_chi2_sf_known_quantiles() {
        // df=1: 3.8414588 -> 0.05
        assert!((chi2_sf(3.8414588, 1) - 0.05).abs() < 1e-5);
        // df=2: 5.9914645 -> 0.05
        assert!((chi2_sf(5.9914645, 2) - 0.05).abs() < 1e-5);
        // df=4: 9.487729 -> 0.05
        assert!((chi2_sf(9.487729, 4) - 0.05).abs() < 1e-5);
        // df=5: 11.0704977 -> 0.05
        assert!((chi2_sf(11.0704977, 5) - 0.05).abs() < 1e-5);
        // df=10: 18.307038 -> 0.05
        assert!((chi2_sf(18.307038, 10) - 0.05).abs() < 1e-5);
        assert_eq!(chi2_sf(0.0, 4), 1.0);
        // Many degrees of freedom, below and above x = df + 2, where the sums take the
        // most terms. The values have 40 digits before they are rounded.
        for (x, df, exact) in [
            (40_000.0, 40_000, 0.49905968376625065),
            (40_003.0, 40_000, 0.4948285175203096),
            (200_000.0, 200_000, 0.4995794778896348),
            (2_000_000.0, 2_000_000, 0.4998670192391274),
            (2_000_003.0, 2_000_000, 0.49926860654160715),
        ] {
            let relative = (chi2_sf(x, df) / exact - 1.0).abs();
            assert!(
                relative < 5e-9,
                "df {df}, x {x}: relative error {relative:e}"
            );
        }
    }

    #[test]
    fn test_tails_of_numbers_that_are_not_finite() {
        for df in [1, 2, 3, 10, u32::MAX] {
            assert_eq!(chi2_sf(f64::INFINITY, df), 0.0);
            assert_eq!(chi2_sf(f64::MAX, df), 0.0);
            assert_eq!(chi2_sf(f64::NEG_INFINITY, df), 1.0);
            assert_eq!(chi2_sf(f64::NAN, df), 1.0);
        }
        assert_eq!(chi2_sf(f64::INFINITY, 0), 1.0);

        let normal = chi_squared_p(4.0);
        assert!((student_t_two_sided_p(-2.0, f64::INFINITY) - normal).abs() < 1e-15);
        assert_eq!(student_t_two_sided_p(f64::INFINITY, 5.0), 1e-16);
        assert_eq!(student_t_two_sided_p(1e200, 5.0), 1e-16);
        for (t, df) in [(f64::NAN, 5.0), (2.0, f64::NAN), (2.0, 0.0), (2.0, -1.0)] {
            assert_eq!(student_t_two_sided_p(t, df), 1.0);
        }
    }

    #[test]
    fn test_bayes_factor_with_a_strong_prior() {
        // A prior this narrow fixes the prevalence at 1/2, so both hypotheses are the same
        let narrow = BetaPrior {
            alpha: 1e18,
            beta: 1e18,
        };
        let model = BayesFactorModel {
            alternative_group1: narrow,
            alternative_group2: narrow,
            null: narrow,
        };
        let factor = bayes_factor_2x2_with_model(18, 3, 20, 25, &model).unwrap();
        assert!((factor - 1.0).abs() < 1e-11, "{factor}");
    }

    #[test]
    fn test_welch_t_and_mann_whitney_u() {
        let g1 = vec![20.0, 21.0, 19.0, 22.0, 18.0, 20.5, 19.5, 21.5];
        let g2 = vec![10.0, 9.5, 10.5, 11.0, 9.0, 10.2, 9.8, 10.4];
        let (t, df, p_w) = welch_t_test(&g1, &g2);
        assert!(
            t > 10.0 && df > 8.0 && p_w < 1e-6,
            "t={t}, df={df}, p={p_w}"
        );

        let (_u, p_mw) = mann_whitney_u_test(&g1, &g2);
        assert!(p_mw < 1e-3, "MWU should detect 2:1 dosage: p={p_mw}");

        // Identical groups -> non-significant
        let (_t0, _df0, p_eq) = welch_t_test(&g1, &g1);
        assert!((p_eq - 1.0).abs() < 1e-12);
        let (_u0, p_mw_eq) = mann_whitney_u_test(&g1, &g1);
        assert!((p_mw_eq - 1.0).abs() < 1e-12);
    }

    #[test]
    fn combined_windows_preserve_representable_tails() {
        let raw = 1e-24;
        // With four degrees of freedom the upper tail is exp(-x/2) * (1 + x/2).
        let expected = raw * raw * (1.0 - 2.0 * ln_certified(raw));
        let (_, fisher) = fisher_combined_p(&[raw, raw]);
        assert!((fisher / expected - 1.0).abs() < 2e-13, "{fisher}");
        let acat = cauchy_combination_p(&[raw, raw], None);
        assert!((acat / raw - 1.0).abs() < 2e-13, "{acat}");
        for p in [raw, 1.0 - 1e-14] {
            assert_eq!(cauchy_combination_p(&[p], None), p);
        }
    }

    #[test]
    fn test_cauchy_and_fisher_combination() {
        // Single p-value is preserved identically by ACAT.
        let p1 = cauchy_combination_p(&[0.0123], None);
        assert!((p1 - 0.0123).abs() < 1e-12);

        // Identical correlated p-values under ACAT stay equal to p (LD-robust!).
        let p_corr = cauchy_combination_p(&[1e-6, 1e-6, 1e-6, 1e-6, 1e-6], None);
        assert!(
            (p_corr - 1e-6).abs() < 1e-9,
            "ACAT must remain calibrated under perfect correlation, got {p_corr}"
        );

        // Extreme p-value branch (< 1e-15) must not overflow or return NaN.
        let p_ext = cauchy_combination_p(&[1e-20, 0.5, 0.5], None);
        assert!(p_ext.is_finite() && p_ext <= 1e-15);

        // Fisher combined p on strong independent p-values is very small.
        let (stat, p_f) = fisher_combined_p(&[0.001, 0.002, 0.005]);
        assert!(stat > 30.0 && p_f < 1e-5, "stat={stat}, p={p_f}");
    }

    #[test]
    fn test_cmh_eliminates_simpsons_paradox_and_detects_heterogeneity() {
        // Confounded marker: Pop A is 90% M / 10% F and has 90% marker prevalence
        // in BOTH sexes; Pop B is 10% M / 90% F and has 10% prevalence in BOTH sexes.
        // Naive pooled 2x2 sees massive false-positive sex association, whereas CMH sees p ~ 1.
        let strata_confounded = vec![
            (18, 2, 20, 2), // Pop A: 90% in M, 100% in F
            (0, 2, 2, 20),  // Pop B: 0% in M, 10% in F
        ];
        let naive_p = p_association(18, 4, 22, 22);
        let cmh = cochran_mantel_haenszel(&strata_confounded, true);
        assert!(naive_p < 1e-3, "naive pooled test is fooled: {naive_p}");
        assert!(
            cmh.p_value > 0.3,
            "CMH must reject confounded marker: {}",
            cmh.p_value
        );

        // True shared sex-linked marker across two populations:
        let strata_true = vec![(10, 0, 10, 10), (10, 1, 10, 10)];
        let cmh_true = cochran_mantel_haenszel(&strata_true, true);
        assert!(
            cmh_true.p_value < 1e-5,
            "CMH must detect true marker: {}",
            cmh_true.p_value
        );

        // Stratum-specific sex linkage (XY in Pop A, reversed/absent in Pop B) -> Breslow-Day flags it.
        let strata_het = vec![(18, 2, 20, 20), (2, 18, 20, 20)];
        let cmh_het = cochran_mantel_haenszel(&strata_het, true);
        assert!(
            cmh_het.breslow_day_df == 1 && cmh_het.breslow_day_p < 1e-4,
            "Breslow-Day must flag opposite effects across strata: stat={}, p={}",
            cmh_het.breslow_day_stat,
            cmh_het.breslow_day_p
        );
    }

    #[test]
    fn test_breslow_day_has_the_correction_of_tarone() {
        // Expected: StratifiedTable(tables).test_equal_odds(adjust=True) of statsmodels 0.15.
        // The first table is a trial of migraine treatment in women and men, which has 1.4929
        // without the correction.
        type Strata = &'static [(u32, u32, u32, u32)];
        let cases: [(Strata, f64, f64); 3] = [
            (
                &[(16, 5, 27, 25), (12, 7, 28, 26)],
                1.490_537_337_347_123,
                0.222_133_107_641_235,
            ),
            (
                &[(9, 1, 10, 10), (7, 3, 8, 12), (2, 4, 12, 6)],
                20.148_154_945_780_558,
                4.215_836_341_603_385e-5,
            ),
            (
                &[(5, 1, 6, 9), (3, 2, 9, 7), (1, 1, 4, 12), (6, 2, 7, 4)],
                3.710_179_682_816_154,
                0.294_508_022_894_133,
            ),
        ];
        for (strata, statistic, p) in cases {
            let result = cochran_mantel_haenszel(strata, true);
            assert!(
                (result.breslow_day_stat - statistic).abs() < 1e-10,
                "{strata:?}: {} instead of {statistic}",
                result.breslow_day_stat
            );
            assert!((result.breslow_day_p - p).abs() < 1e-10);
            assert_eq!(result.breslow_day_df as usize, strata.len() - 1);
        }
    }

    #[test]
    fn test_rao_score_model_adjusts_for_population_structure() {
        // 40 samples: Pop A (0..20) has 16 M, 4 F; Pop B (20..40) has 4 M, 16 F.
        // Covariate PC1 = +1 for Pop A, -1 for Pop B.
        let n = 40;
        let mut x = Vec::with_capacity(n * 2);
        let mut y = Vec::with_capacity(n);
        for i in 0..n {
            let pop = if i < 20 { 1.0 } else { -1.0 };
            x.push(1.0);
            x.push(pop);
            let is_male = if i < 20 { i < 16 } else { i < 24 };
            y.push(if is_male { 1.0 } else { 0.0 });
        }
        let null = RaoScoreNullModel::fit(&x, &y, n, 2, 50).expect("null model fits");

        // Confounded marker: present in ALL of Pop A (0..20), absent in Pop B (20..40).
        let g_confounded: Vec<f64> = (0..n).map(|i| if i < 20 { 1.0 } else { 0.0 }).collect();
        let active_conf: Vec<usize> = (0..20).collect();
        let (_, _, chi2_c, p_c) = null.score_test_dense(&g_confounded);
        let (_, _, chi2_c_bin, p_c_bin) = null.score_test_binary_indices(&active_conf);
        assert!((chi2_c - chi2_c_bin).abs() < 1e-10);
        assert!((p_c - p_c_bin).abs() < 1e-10);
        assert!(
            p_c > 0.5,
            "PC-adjusted Rao score must eliminate pop-confounded marker: p={p_c}"
        );

        // True Y-linked marker: present in all males (0..16 and 20..24), absent in females.
        let active_true: Vec<usize> = (0..n).filter(|&i| y[i] > 0.5).collect();
        let (_, _, chi2_t, p_t) = null.score_test_binary_indices(&active_true);
        assert!(
            chi2_t > 15.0 && p_t < 1e-4,
            "Rao score must detect true sex marker: chi2={chi2_t}, p={p_t}"
        );
    }
}
