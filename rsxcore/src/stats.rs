// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Statistical functions: chi-squared test with Yates correction,
//! Bonferroni multiple testing correction, and group bias.

use std::fmt;

/// Format a float like C++ operator<< default: %g with 6 significant digits.
/// This matches the C++ radsex output format exactly.
pub struct Cg(pub f64);

impl fmt::Display for Cg {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // %g with 6 significant digits, strip trailing zeros.
        // Exponent computed safely to avoid log10() floor off-by-one on
        // powers of 10 and values near them (common fp hazard).
        let val = self.0;
        if val == 0.0 {
            return write!(f, "0");
        }
        let abs = val.abs();
        let exp = safe_float_exponent(abs);
        if (-4..6).contains(&exp) {
            // Fixed notation
            let precision = (5 - exp).max(0) as usize;
            let formatted = format!("{:.*}", precision, val);
            if formatted.contains('.') {
                let trimmed = formatted.trim_end_matches('0').trim_end_matches('.');
                write!(f, "{trimmed}")
            } else {
                write!(f, "{formatted}")
            }
        } else {
            // Scientific notation
            let mantissa = val / 10f64.powi(exp);
            let formatted = format!("{:.5}", mantissa);
            let trimmed = formatted.trim_end_matches('0').trim_end_matches('.');
            write!(f, "{trimmed}e{exp:+03}")
        }
    }
}

/// Robust base-10 exponent for %g-style formatting.
/// Uses log10 + explicit boundary check/adjustment to handle
/// cases where f64 log10(10^k) != k exactly.
#[inline]
fn safe_float_exponent(abs: f64) -> i32 {
    if abs == 0.0 || !abs.is_finite() {
        return 0;
    }
    let mut e = abs.log10().floor() as i32;
    // Verify 10^e <= abs < 10^(e+1), adjust for fp error
    if 10f64.powi(e) > abs && e > i32::MIN {
        e -= 1;
    }
    if 10f64.powi(e + 1) <= abs {
        e += 1;
    }
    e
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
/// This replaces the full regularized gamma function with a single
/// libm erfc call. Derived via SymPy::
///
///   gamma(1/2, x) = sqrt(pi) * erf(sqrt(x))
///   Gamma(1/2) = sqrt(pi)
///   P(1/2, x) = erf(sqrt(x))
///   p = erfc(sqrt(chi2/2))
pub fn chi_squared_p(chi_sq: f64) -> f64 {
    if chi_sq.is_nan() || chi_sq <= 0.0 {
        return 1.0;
    }
    fast_erfc((chi_sq / 2.0).sqrt()).min(1.0)
}

/// erfc(t) via libm. Every p-value rsx reports comes through here, on the CPU
/// and on the device, where the CUDA kernels call the device erfc.
#[inline]
fn fast_erfc(t: f64) -> f64 {
    libm::erfc(t)
}

/// erfc(t) for t >= 0 from a panelled minimax table, without libm.
///
/// [0, 6) is cut into 24 panels of width 1/4 and each panel carries a degree-14
/// fit in the centred variable u = t - c, so |u| <= 1/8 and every monomial the
/// Horner loop touches stays O(1). That is what keeps the evaluation error near
/// the approximation error; a single wide fit in the raw variable does not,
/// because its intermediates run to 6^40.
///
/// fpminimax bounds the fitted polynomials at 1.1e-16 relative for t < 4.75;
/// evaluating a degree-14 Horner adds a few ulp, and the measured figure
/// against libm is 4.4e-16. Past t = 4.75 it grows to 2.8e-15 by t = 6, where
/// erfc is already under the 1e-16 floor rsx reports p-values at, and past
/// t = 6 the table returns 0 because what it drops is smaller than that floor.
/// `scripts/sollya/erfc_panels.sollya` generates the table and prints the
/// fitted bound per panel; `tests/test_precision.rs` measures the evaluated
/// error, which is the number that matters and is never the one the generator
/// reports.
///
/// Provided for callers that cannot rely on the platform erfc. `chi_squared_p`
/// uses libm, which is faster on the hosts we benchmark.
#[must_use]
pub fn erfc_panelled(t: f64) -> f64 {
    use crate::erfc_panels::{ERFC_DEGREE, ERFC_PANEL_COEFFS, ERFC_PANEL_WIDTH, ERFC_PANELS};

    // The generated table and its declared degree must agree.
    debug_assert_eq!(ERFC_PANEL_COEFFS[0].len(), ERFC_DEGREE + 1);

    if t.is_nan() {
        return f64::NAN;
    }
    if t <= 0.0 {
        // erfc(0) = 1, and the caller never passes a negative argument because
        // t is sqrt(chi2/2).
        return 1.0;
    }
    if t >= ERFC_PANEL_WIDTH * ERFC_PANELS as f64 {
        return 0.0;
    }
    let panel = (t / ERFC_PANEL_WIDTH) as usize;
    let centre = (panel as f64 + 0.5) * ERFC_PANEL_WIDTH;
    let u = t - centre;
    let mut acc = 0.0f64;
    for &bits in ERFC_PANEL_COEFFS[panel].iter().rev() {
        acc = acc.mul_add(u, f64::from_bits(bits));
    }
    acc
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
    let Some(b_u) = total_g1.checked_sub(n_g1) else {
        return 1.0;
    };
    let Some(d_u) = total_g2.checked_sub(n_g2) else {
        return 1.0;
    };
    let a = n_g1 as f64;
    let b = b_u as f64;
    let c = n_g2 as f64;
    let d = d_u as f64;
    let n = (u64::from(total_g1) + u64::from(total_g2)) as f64;

    let mut g = 0.0f64;
    let expected = |_obs: f64, col_total: f64, row_total: f64| -> f64 { row_total * col_total / n };

    let row1 = a + c;
    let row2 = b + d;
    let col1 = a + b;
    let col2 = c + d;

    for &(obs, rt, ct) in &[
        (a, row1, col1),
        (b, row2, col1),
        (c, row1, col2),
        (d, row2, col2),
    ] {
        if obs > 0.0 {
            let exp = expected(obs, ct, rt);
            if exp > 0.0 {
                g += obs * (obs / exp).ln();
            }
        }
    }
    g *= 2.0;

    // P-value: same chi-squared CDF with df=1
    if g.is_nan() || g <= 0.0 {
        1.0
    } else {
        chi_squared_p(g).clamp(1e-16, 1.0)
    }
}

/// Fisher's exact test for a 2×2 table (**two-sided**, probability method).
///
/// Sums hypergeometric probabilities of all tables with probability less than
/// or equal to the observed table (within a small log-space tolerance). This
/// matches the common two-sided definition used by R `fisher.test` /
/// SciPy `fisher_exact(..., alternative="two-sided")` density method — **not**
/// a one-sided greater/less tail.
///
/// Returns `1.0` (clamped floor `1e-16` applied only for tiny tails) when the
/// input is not a valid contingency table (`n_g* > total_g*`).
pub fn fisher_exact(n_g1: u32, n_g2: u32, total_g1: u32, total_g2: u32) -> f64 {
    let Some(b) = total_g1.checked_sub(n_g1) else {
        return 1.0;
    };
    let Some(d) = total_g2.checked_sub(n_g2) else {
        return 1.0;
    };
    let a = u64::from(n_g1);
    let b = u64::from(b);
    let c = u64::from(n_g2);
    let d = u64::from(d);
    let n = u64::from(total_g1) + u64::from(total_g2);
    let row1 = a + c;
    let col1 = a + b;
    let row2 = n - row1;

    let log_const = lfact(row1) + lfact(row2) + lfact(col1) + lfact(n - col1) - lfact(n);

    // P(table) = C(row1,a) * C(row2,b) / C(n, col1)
    // Sum probabilities of all tables as or more extreme
    let log_p_observed = log_const - lfact(a) - lfact(b) - lfact(c) - lfact(d);

    let min_a = col1.saturating_sub(row2);
    let max_a = row1.min(col1);

    // Online log-sum-exp over the density tail (tables as or more extreme).
    // Same math as collecting a Vec then logsumexp, without per-call heap alloc
    // (signif --test fisher invokes this once per marker).
    // Include if log_p <= observed (within tiny fp tolerance for lgamma error).
    let mut max_log = f64::NEG_INFINITY;
    let mut sum_rel = 0.0f64;
    let mut any = false;
    for a_i in min_a..=max_a {
        let b_i = col1 - a_i;
        let c_i = row1 - a_i;
        let d_i = row2 - b_i;
        let log_p = log_const - lfact(a_i) - lfact(b_i) - lfact(c_i) - lfact(d_i);
        if log_p <= log_p_observed + 1e-9 {
            // Standard online logsumexp update (Goldberg / Press et al.)
            if !any {
                max_log = log_p;
                sum_rel = 1.0;
                any = true;
            } else if log_p > max_log {
                sum_rel = sum_rel * (max_log - log_p).exp() + 1.0;
                max_log = log_p;
            } else {
                sum_rel += (log_p - max_log).exp();
            }
        }
    }

    let p_sum = if !any {
        0.0
    } else {
        (max_log + sum_rel.ln()).exp()
    };

    p_sum.clamp(1e-16, 1.0)
}

const LFACT_LUT_LEN: usize = 2048;

#[inline]
fn lfact(n: u64) -> f64 {
    static LUT: std::sync::OnceLock<Box<[f64; LFACT_LUT_LEN]>> = std::sync::OnceLock::new();
    if (n as usize) < LFACT_LUT_LEN {
        let table = LUT.get_or_init(|| {
            let mut arr = Box::new([0.0f64; LFACT_LUT_LEN]);
            for (i, slot) in arr.iter_mut().enumerate() {
                *slot = libm::lgamma(i as f64 + 1.0);
            }
            arr
        });
        table[n as usize]
    } else {
        libm::lgamma(n as f64 + 1.0)
    }
}

// ========================================================================
// Benjamini-Hochberg FDR
// ========================================================================

/// Apply Benjamini-Hochberg FDR correction to a vector of p-values.
/// Returns adjusted p-values (q-values). Controls FDR at the given level.
pub fn benjamini_hochberg(p_values: &[f64]) -> Vec<f64> {
    let m = p_values.len();
    if m == 0 {
        return Vec::new();
    }

    // Sort indices by p-value
    let mut indices: Vec<usize> = (0..m).collect();
    indices.sort_by(|&a, &b| p_values[a].total_cmp(&p_values[b]));

    let mut q_values = vec![0.0f64; m];
    let mut cummin = f64::INFINITY;

    for (rank_rev, &idx) in indices.iter().rev().enumerate() {
        let rank = m - rank_rev; // 1-based rank from sorted order
        let adjusted = p_values[idx] * m as f64 / rank as f64;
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
    let total_weight: u64 = p_values.iter().map(|(_, weight)| weight).sum();
    if total_weight == 0 {
        return vec![1.0; p_values.len()];
    }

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
        let adjusted = p_values[index].0 * total_weight as f64 / rank_end[index] as f64;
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
pub fn bayes_factor_2x2(n_g1: u32, n_g2: u32, total_g1: u32, total_g2: u32) -> f64 {
    bayes_factor_2x2_with_model(
        n_g1,
        n_g2,
        total_g1,
        total_g2,
        &BayesFactorModel::uniform_v1(),
    )
    .expect("the version-1 uniform Bayes-factor profile is valid")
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

    let log_h1 = log_beta_binom_with_prior(
        u64::from(n_g1),
        u64::from(total_g1),
        model.alternative_group1,
    ) + log_beta_binom_with_prior(
        u64::from(n_g2),
        u64::from(total_g2),
        model.alternative_group2,
    );

    let log_h0 = log_beta_binom_with_prior(
        u64::from(n_g1) + u64::from(n_g2),
        u64::from(total_g1) + u64::from(total_g2),
        model.null,
    );

    (log_h1 - log_h0).exp()
}

fn log_beta_binom_with_prior(k: u64, n: u64, prior: BetaPrior) -> f64 {
    debug_assert!(k <= n);
    log_beta(k as f64 + prior.alpha, (n - k) as f64 + prior.beta)
        - log_beta(prior.alpha, prior.beta)
}

fn log_beta(alpha: f64, beta: f64) -> f64 {
    libm::lgamma(alpha) + libm::lgamma(beta) - libm::lgamma(alpha + beta)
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
    let ll_linked = logsumexp2(
        ll_g1_linked + model.group1_linked_weight.ln(),
        ll_g2_linked + (1.0 - model.group1_linked_weight).ln(),
    );
    let ll_null = log_prevalence_marginal(
        u64::from(n_g1) + u64::from(n_g2),
        linked_total,
        model.posterior.null,
    );

    let log_odds = ll_linked - ll_null + (model.linkage_prior / (1.0 - model.linkage_prior)).ln();

    // Posterior = 1 / (1 + exp(-log_odds))
    if log_odds > 20.0 {
        1.0 // overflow guard
    } else if log_odds < -20.0 {
        0.0
    } else {
        1.0 / (1.0 + (-log_odds).exp())
    }
}

fn log_prevalence_marginal(k: u64, n: u64, prior: PrevalencePrior) -> f64 {
    match prior {
        PrevalencePrior::Fixed { probability } => {
            k as f64 * probability.ln() + (n - k) as f64 * (1.0 - probability).ln()
        }
        PrevalencePrior::Beta(prior) => log_beta_binom_with_prior(k, n, prior),
    }
}

fn logsumexp2(a: f64, b: f64) -> f64 {
    let max = a.max(b);
    if max.is_infinite() {
        max
    } else {
        max + ((a - max).exp() + (b - max).exp()).ln()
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
    let log_half = 0.5_f64.ln();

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
                    let ll_linked = logsumexp2(ll_g1 + log_half, ll_g2 + log_half);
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
        let log_odds = delta + log_prior_odds;
        if log_odds > 20.0 {
            1.0
        } else if log_odds < -20.0 {
            0.0
        } else {
            1.0 / (1.0 + (-log_odds).exp())
        }
    }

    let mut pi = 0.01f64; // initial estimate
    let inv_m = 1.0 / m as f64;

    for _iter in 0..max_iter {
        let log_prior_odds = (pi / (1.0 - pi)).ln();
        let mut weighted_sum = 0.0f64;
        for &(_, count, delta_ll) in &cells {
            weighted_sum += count as f64 * eval_cell_posterior(delta_ll, log_prior_odds);
        }
        let new_pi = weighted_sum * inv_m;
        if (new_pi - pi).abs() < 1e-8 {
            pi = new_pi;
            break;
        }
        pi = new_pi;
    }

    let final_log_prior_odds = (pi / (1.0 - pi)).ln();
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

/// Logistic regression: fit y ~ X using IRLS (Newton-Raphson).
/// X: n x p design matrix (row-major), y: n binary outcomes (0/1).
/// Returns coefficient vector beta (length p).
pub fn logistic_regression(x: &[f64], y: &[f64], n: usize, p: usize, max_iter: usize) -> Vec<f64> {
    let mut beta = vec![0.0f64; p];

    for _iter in 0..max_iter {
        // Compute predictions: mu = sigmoid(X @ beta)
        let mut mu = vec![0.0f64; n];
        for i in 0..n {
            let mut eta = 0.0;
            for j in 0..p {
                eta += x[i * p + j] * beta[j];
            }
            mu[i] = 1.0 / (1.0 + (-eta).exp());
            // Clamp to avoid log(0)
            mu[i] = mu[i].clamp(1e-10, 1.0 - 1e-10);
        }

        // Gradient: X^T @ (y - mu)
        let mut grad = vec![0.0f64; p];
        for j in 0..p {
            for i in 0..n {
                grad[j] += x[i * p + j] * (y[i] - mu[i]);
            }
        }

        // Hessian: -X^T @ W @ X where W = diag(mu * (1 - mu))
        let mut hessian = vec![0.0f64; p * p];
        for i in 0..n {
            let w = mu[i] * (1.0 - mu[i]);
            for j1 in 0..p {
                for j2 in 0..p {
                    hessian[j1 * p + j2] -= x[i * p + j1] * w * x[i * p + j2];
                }
            }
        }

        // Solve: delta = -H^{-1} @ grad (using Gaussian elimination for small p)
        let delta = solve_linear(&hessian, &grad, p);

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

    // Back substitution
    let mut x = vec![0.0f64; n];
    for i in (0..n).rev() {
        let pivot = aug[i * (n + 1) + i];
        if pivot.abs() < 1e-15 {
            continue;
        }
        x[i] = aug[i * (n + 1) + n];
        for j in (i + 1)..n {
            x[i] -= aug[i * (n + 1) + j] * x[j];
        }
        x[i] /= pivot;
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
    let mut suffix_harmonic = 0.0f64;
    let inv_p = 1.0 / n_dims as f64;
    for k in (1..=n_dims).rev() {
        suffix_harmonic += 1.0 / k as f64;
        out[k - 1] = suffix_harmonic * inv_p;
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
    let total: f64 = eigenvalues_desc.iter().map(|&v| v.max(0.0)).sum();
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
        // Small scientific that must not become 0.000099999...
        let s = format!("{}", Cg(9.99999e-5));
        assert!(s == "9.99999e-05" || s == "0.0001" || s.starts_with("1e-04"));
    }
}
