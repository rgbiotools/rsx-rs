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
        let val = self.0;
        // Six digits, correctly rounded, over the whole range of the type. As in C, the exponent
        // after rounding decides about the notation
        let scientific = format!("{val:.5e}");
        let Some((mantissa, exp)) = scientific.split_once('e') else {
            return write!(f, "{val}"); // infinite or not a number
        };
        let exp: i32 = exp.parse().map_err(|_| fmt::Error)?;
        let trim = |digits: &str| -> String {
            match digits.contains('.') {
                true => digits.trim_end_matches('0').trim_end_matches('.').into(),
                false => digits.into(),
            }
        };
        if val == 0.0 {
            write!(f, "0")
        } else if (-4..6).contains(&exp) {
            write!(f, "{}", trim(&format!("{val:.*}", (5 - exp) as usize)))
        } else {
            write!(f, "{}e{exp:+03}", trim(mantissa))
        }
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

    // Online log-sum-exp over the density tail (tables as or more extreme)
    // using compensated summation (`Sum2`) for accumulation stability.
    // Same math as collecting a Vec then logsumexp, without per-call heap alloc
    // (signif --test fisher invokes this once per marker).
    // Include if log_p <= observed (within tiny fp tolerance for lgamma error).
    let mut max_log = f64::NEG_INFINITY;
    let mut sum_rel = crate::eft::Sum2::new();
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
                sum_rel = crate::eft::Sum2::from_value(1.0);
                any = true;
            } else if log_p > max_log {
                let scaled = sum_rel.value() * (max_log - log_p).exp();
                sum_rel = crate::eft::Sum2::from_value(scaled);
                sum_rel.add(1.0);
                max_log = log_p;
            } else {
                sum_rel.add((log_p - max_log).exp());
            }
        }
    }

    let p_sum = if !any {
        0.0
    } else {
        (max_log + sum_rel.value().ln()).exp()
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
            k as f64 * probability.ln() + (n - k) as f64 * (-probability).ln_1p()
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

/// Cancellation-free `(sigmoid(eta), 1 - sigmoid(eta))` clamped to `[eps, 1 - eps]`.
///
/// Computes both `mu` and `1 - mu` directly from `exp(-|eta|)` so `w = mu * (1 - mu)`
/// never loses precision to `1.0 - mu` cancellation for large positive `eta`.
#[inline]
fn sigmoid_pair(eta: f64, eps: f64) -> (f64, f64) {
    let (raw_mu, raw_one_minus_mu) = if eta >= 0.0 {
        let e = (-eta).exp();
        let inv = 1.0 / (1.0 + e);
        (inv, e * inv)
    } else {
        let e = eta.exp();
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

// ========================================================================
// General chi-squared, Welch t, Mann-Whitney U, ACAT, CMH, and Rao score
// ========================================================================

/// Upper-tail survival function \(P(\chi^2_{\text{df}} \ge x)\) for any `df >= 1`.
///
/// Uses exact `erfc` for `df == 1`, exact exponential series for `df == 2`,
/// and regularized upper incomplete gamma \(Q(\text{df}/2, x/2)\) (series for
/// \(x/2 < a+1\), Lentz continued fraction for \(x/2 \ge a+1\)) for general `df`.
pub fn chi2_sf(x: f64, df: u32) -> f64 {
    if !x.is_finite() || x <= 0.0 || df == 0 {
        return 1.0;
    }
    if df == 1 {
        return chi_squared_p(x);
    }
    if df == 2 {
        return (-0.5 * x).exp().clamp(0.0, 1.0);
    }
    gamma_q(0.5 * df as f64, 0.5 * x).clamp(0.0, 1.0)
}

/// Regularized upper incomplete gamma \(Q(a, x) = \Gamma(a, x) / \Gamma(a)\).
fn gamma_q(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    if x < a + 1.0 {
        // Series representation for P(a, x), accumulated with compensated Sum2, then Q = 1 - P.
        // Because x < a + 1, P(a, x) <= 0.632 (for a >= 1), so 1 - P avoids tail cancellation.
        let mut ap = a;
        let mut term = 1.0 / a;
        let mut sum = crate::eft::Sum2::from_value(term);
        for _ in 0..400 {
            ap += 1.0;
            term *= x / ap;
            sum.add(term);
            if term.abs() < sum.value().abs() * 1e-15 {
                break;
            }
        }
        let log_pref = a * x.ln() - x - libm::lgamma(a);
        let p = sum.value() * log_pref.exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Modified Lentz continued fraction for Q(a, x).
        let fpmin = 1e-300_f64;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / fpmin;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..=400 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < fpmin {
                d = fpmin;
            }
            c = b + an / c;
            if c.abs() < fpmin {
                c = fpmin;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-15 {
                break;
            }
        }
        let log_pref = a * x.ln() - x - libm::lgamma(a);
        (log_pref.exp() * h).clamp(0.0, 1.0)
    }
}

/// Regularized incomplete beta function \(I_x(a, b)\) with explicit complement
/// `one_minus_x = 1 - x` so callers with exact algebraic complements (such as
/// `student_t_two_sided_p` where `x = df / (df + t^2)` and `1 - x = t^2 / (df + t^2)`)
/// avoid `1 - x` catastrophic cancellation.
fn betai_pair(x: f64, one_minus_x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if one_minus_x <= 0.0 || x >= 1.0 {
        return 1.0;
    }
    let log_one_minus_x = if x < 0.5 {
        (-x).ln_1p()
    } else {
        one_minus_x.ln()
    };
    let log_bt =
        libm::lgamma(a + b) - libm::lgamma(a) - libm::lgamma(b) + a * x.ln() + b * log_one_minus_x;
    let bt = log_bt.exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        (bt * betacf(x, a, b) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * betacf(one_minus_x, b, a) / b).clamp(0.0, 1.0)
    }
}

fn betacf(x: f64, a: f64, b: f64) -> f64 {
    let fpmin = 1e-300_f64;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < fpmin {
        d = fpmin;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=200 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        h *= d * c;

        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-14 {
            break;
        }
    }
    h
}

/// Two-sided Student-t p-value \(P(|T_{\text{df}}| \ge |t|)\).
pub fn student_t_two_sided_p(t: f64, df: f64) -> f64 {
    if !t.is_finite() || !df.is_finite() || df <= 0.0 {
        return 1.0;
    }
    let t2 = t * t;
    if t2 == 0.0 {
        return 1.0;
    }
    let denom = df + t2;
    let x = df / denom;
    let one_minus_x = t2 / denom;
    betai_pair(x, one_minus_x, 0.5 * df, 0.5).clamp(1e-16, 1.0)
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
    let (m1, v1) = sample_mean_var(x);
    let (m2, v2) = sample_mean_var(y);
    let s1 = v1 / n1 as f64;
    let s2 = v2 / n2 as f64;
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

#[inline]
fn sample_mean_var(xs: &[f64]) -> (f64, f64) {
    let mut mean = 0.0;
    let mut m2 = 0.0;
    for (k, &v) in xs.iter().enumerate() {
        let kf = (k + 1) as f64;
        let delta = v - mean;
        mean += delta / kf;
        let delta2 = v - mean;
        m2 += delta * delta2;
    }
    let var = if xs.len() > 1 {
        m2 / (xs.len() - 1) as f64
    } else {
        0.0
    };
    (mean, var)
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
    let p = fast_erfc(z * std::f64::consts::FRAC_1_SQRT_2).clamp(1e-16, 1.0);
    (u1, p)
}

/// Cauchy Combination Test (ACAT; Liu & Xie 2020) for combining correlated
/// p-values (LD-robust across linked RAD-seq markers in genomic windows).
///
/// Uses the exact Cauchy transform \(\tan((\tfrac{1}{2} - p)\pi)\) for moderate
/// `p` and the asymptotic identity \(1 / (\pi p)\) when \(p < 10^{-15}\) to
/// preserve tail precision without overflow.
///
/// Following Liu & Xie (2020) / `ACAT::ACAT`, exact `p == 1.0` entries (which
/// occur frequently in discrete contingency tables when \(\chi^2 = 0\)) are
/// replaced by \(1 - 1/k\) (for \(k \ge 2\) valid p-values) rather than
/// \(1 - 10^{-15}\), avoiding a spurious \(-3.18 \times 10^{14}\) pole that
/// would otherwise overwhelm genuine small p-values in the same window.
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
        if clamped < 1.0 - 1e-12 {
            any_below_one = true;
        }
    }

    if valid_count == 0 || !any_below_one {
        return 1.0;
    }
    if valid_count == 1 {
        return single_p.clamp(1e-16, 1.0);
    }

    // Liu & Xie (2020) upper cap for p == 1.0: p_max = 1 - 1/k gives an O(1)
    // neutral contribution (w_i * tan((0.5 - p_max) * pi) -> -1/pi) instead of
    // a -1e15 singularity. Accumulate with Ogita–Rump–Oishi Sum2 so extreme
    // positive Cauchy terms mixed with moderate/negative terms retain full precision.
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
        let p = if raw_p >= 1.0 - 1e-12 {
            upper_cap
        } else {
            raw_p.clamp(1e-300, upper_cap.max(1.0 - 1e-12))
        };
        w_sum.add(w);
        // Cancellation-free Cauchy transform tan((0.5 - p) * pi):
        // - For small p (< 0.25): tan((0.5 - p)*pi) == 1 / tan(pi * p), avoiding
        //   0.5 - p cancellation (which otherwise loses up to 15 digits near p = 1e-13).
        // - For very small p (< 1e-15): tan(pi * p) == pi * p to binary64 precision.
        // - For p > 0.75: tan((0.5 - p)*pi) == -1 / tan(pi * (1 - p)).
        // - For 0.25 <= p <= 0.75: both 0.5 - p and its tangent are well-conditioned.
        let cauchy_term = if p < 1e-15 {
            1.0 / (std::f64::consts::PI * p)
        } else if p < 0.25 {
            1.0 / (std::f64::consts::PI * p).tan()
        } else if p > 0.75 {
            -1.0 / (std::f64::consts::PI * (1.0 - p)).tan()
        } else {
            ((0.5 - p) * std::f64::consts::PI).tan()
        };
        t_stat.add_prod(w, cauchy_term);
    }
    let w_total = w_sum.value();
    if w_total <= 0.0 {
        return 1.0;
    }
    let t_norm = t_stat.value() / w_total;
    // Cancellation-free 1 - P Cauchy survival probability:
    // For t > 0, 1/2 - atan(t)/pi == atan(1/t)/pi identically, eliminating up to
    // 15 digits of cancellation when t is large (1e6 .. 1e15).
    // For t <= 0, 1/2 + atan(-t)/pi is a sum of two non-negative terms.
    let p_combined = if t_norm > 0.0 {
        (1.0 / t_norm).atan() / std::f64::consts::PI
    } else {
        0.5 + (-t_norm).atan() / std::f64::consts::PI
    };
    p_combined.clamp(1e-16, 1.0)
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
            stat.add(-2.0 * p.ln());
            count += 1;
        }
    }
    if count == 0 {
        return (0.0, 1.0);
    }
    let stat_val = stat.value();
    let p = chi2_sf(stat_val, 2 * count).clamp(1e-16, 1.0);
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
    // Use Citardauq's cancellation-free quadratic roots so `or` near 1.0
    // (tiny `qa = 1 - or`) never cancels `-qb + sqrt(qb^2 - 4*qa*qc)`.
    let qa = 1.0 - or;
    let qb = (n2 - m1) + or * (n1 + m1);
    let qc = -or * n1 * m1;
    let disc = (qb * qb - 4.0 * qa * qc).max(0.0).sqrt();
    let q = -0.5 * (qb + disc.copysign(qb));
    let (r1, r2) = if q != 0.0 {
        (qc / q, q / qa)
    } else {
        ((-qb + disc) / (2.0 * qa), (-qb - disc) / (2.0 * qa))
    };
    if r1 >= lo - 1e-9 && r1 <= hi + 1e-9 {
        r1.clamp(lo, hi)
    } else {
        r2.clamp(lo, hi)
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
