// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Special functions behind the tests of [`crate::stats`] that [`rgsafemath_core`] does not
//! have: the incomplete gamma function for a large shape, the hypergeometric probability and
//! the beta-binomial probability.
//!
//! The number of steps of each function has a bound that does not depend on its arguments,
//! except in `is_likelier`, where the caller gives it. The reference grid in
//! `tests/data/special_functions.tsv` comes from `scripts/mpmath/special_functions.py`.
//! Separate regression cases include large, nearly balanced tables and extreme tails.
//!
//! The parts come from the NIST Digital Library of Mathematical Functions (DLMF), from Temme
//! (1979, doi:10.1137/0510071), Didonato and Morris (1992, Algorithm 708,
//! doi:10.1145/131766.131776), and Gil, Segura and Temme (2012, doi:10.1137/120872553).

use crate::eft::{Sum2, two_prod_fma};
use rgsafemath_core::{
    erfc_certified, erfcx_certified, exp_certified, fast_two_sum, ln_certified, ln_gamma_certified,
    ln1p_certified,
};
use std::f64::consts::TAU;

/// Stirling's series for ln Γ(x) in powers of 1/x² (DLMF 5.11.1). The CUDA kernels take these
/// numbers and [`STIRLING_FROM`] from here.
pub(crate) const STIRLING: [f64; 8] = [
    1.0 / 12.0,
    -1.0 / 360.0,
    1.0 / 1260.0,
    -1.0 / 1680.0,
    1.0 / 1188.0,
    -691.0 / 360360.0,
    1.0 / 156.0,
    -3617.0 / 122400.0,
];

/// Smallest argument of [`stirling_correction`]. The first term left out is below 2e-18 there.
pub(crate) const STIRLING_FROM: f64 = 10.0;

/// ln Γ(x) - ((x - 1/2) ln x - x + ln(2π)/2) for x >= [`STIRLING_FROM`].
fn stirling_correction(x: f64) -> f64 {
    let t = 1.0 / (x * x);
    STIRLING.iter().rev().fold(0.0, |sum, term| sum * t + term) / x
}

/// ln Γ(a + k) - ln Γ(a) for a > 0 and k >= 0. For a whole k this is the logarithm of
/// a (a + 1) ... (a + k - 1).
///
/// Two values of ln Γ lose the digits that they share, so from [`STIRLING_FROM`] on the
/// difference is taken term by term in Stirling's formula, as in Algorithm 708.
fn ln_rising(a: f64, k: f64) -> f64 {
    if a < STIRLING_FROM {
        return ln_gamma_certified(a + k) - ln_gamma_certified(a);
    }
    k * (ln_certified(a + k) - 1.0)
        + (a - 0.5) * ln1p_certified(k / a)
        + (stirling_correction(a + k) - stirling_correction(a))
}

/// ln_rising(a, k) - ln_rising(a + s, k) for a > 0, s >= 0 and k >= 0, which is never above 0.
///
/// `s` and `k` can change places. With the smaller one as `k`, Stirling's formula leaves
/// -k ln(1 + s/(a + k)) + (a - 1/2) ln(1 + k/a) - (a + s - 1/2) ln(1 + k/(a + s)) and four
/// values of [`stirling_correction`]. Where k is below a, the last two logarithms share their
/// first digits. There [`log1p_gap`] takes the place of both, and -k s/(2 a (a + s)) is what
/// their first terms leave.
fn ln_rising_ratio(a: f64, s: f64, k: f64) -> f64 {
    let (s, k) = if k <= s { (s, k) } else { (k, s) };
    if k == 0.0 {
        return 0.0;
    }
    if a < STIRLING_FROM {
        return ln_rising(a, k) - ln_rising(a + s, k);
    }
    // Where a + s leaves the range of binary64, its terms are far below the first one
    let whole = (a + s).min(f64::MAX);
    let logs = if k <= a {
        (whole - 0.5) * log1p_gap(k / whole)
            - (a - 0.5) * log1p_gap(k / a)
            - 0.5 * (k / a) * (s / whole)
    } else {
        (a - 0.5) * ln1p_certified(k / a) - (whole - 0.5) * ln1p_certified(k / whole)
    };
    let corrections = (stirling_correction(a + k) - stirling_correction(a))
        - (stirling_correction(whole + k) - stirling_correction(whole));
    -k * ln1p_certified(s / (a + k)) + logs + corrections
}

/// ln B(k + alpha, n - k + beta) - ln B(alpha, beta), the logarithm of the probability of one
/// sequence with `k` of `n` under a beta prior.
///
/// Both terms are never above 0, so no digits cancel between them, and the sum
/// alpha + beta + n, which can round away one of its parts, does not occur.
pub(crate) fn ln_beta_binomial(k: f64, n: f64, alpha: f64, beta: f64) -> f64 {
    let rest = n - k;
    let (alpha, k, beta, rest) = if alpha >= beta {
        (alpha, k, beta, rest)
    } else {
        (beta, rest, alpha, k)
    };
    ln_rising_ratio(alpha, beta, k) + ln_rising_ratio(beta, alpha + k, rest)
}

/// Change in log marginal likelihood from the uniform prior to Beta(alpha, beta).
/// Each ratio cancels a rising factorial in the uniform model.
pub(crate) fn change_from_uniform(k: u64, n: u64, alpha: f64, beta: f64) -> f64 {
    let change = |a: f64, b: f64, length: u64| {
        if a >= b {
            -ln_rising_ratio(b, a - b, length as f64)
        } else {
            ln_rising_ratio(a, b - a, length as f64)
        }
    };
    crate::eft::sum2(&[
        change(alpha, 1.0, k),
        change(beta, 1.0, n - k),
        -change(alpha + beta, 2.0, n),
    ])
}

/// Number of terms after which [`log1p_gap`] is exact to 2e-18.
pub(crate) const ATANH_TERMS: usize = 16;

/// Coefficients 1/3, 1/5, 1/7, ... of atanh(s)/s without the first one.
const ATANH: [f64; ATANH_TERMS] = {
    let mut terms = [0.0; ATANH_TERMS];
    let mut k = 0;
    while k < ATANH_TERMS {
        terms[k] = 1.0 / (2 * k + 3) as f64;
        k += 1;
    }
    terms
};

/// m - ln(1 + m) for -1/2 <= m <= 1, without the digits that the two terms share.
///
/// With s = m/(2 + m), ln(1 + m) is 2 atanh(s) and m - 2s is m s.
fn log1p_gap(m: f64) -> f64 {
    let s = m / (2.0 + m);
    let square = s * s;
    let series = ATANH
        .iter()
        .rev()
        .fold(0.0, |sum, term| sum * square + term);
    s * (m - 2.0 * square * series)
}

/// o ln(o/e) + e - o >= 0, the part of a Poisson probability that depends on the distance of
/// the observed `o` from the expected `e`. `gap` is e - o, which callers know better than the
/// difference of the rounded numbers.
fn deviance(o: f64, e: f64, gap: f64) -> f64 {
    let m = gap / o;
    if o == 0.0 {
        e
    } else if (-0.5..=1.0).contains(&m) {
        o * log1p_gap(m)
    } else {
        gap - o * ln_certified(e / o)
    }
}

/// ln n! - (n ln n - n) for a whole n.
fn ln_factorial_excess(n: f64) -> f64 {
    if n == 0.0 {
        0.0
    } else if n < STIRLING_FROM {
        ln_gamma_certified(n + 1.0) - n * (ln_certified(n) - 1.0)
    } else {
        0.5 * ln_certified(TAU * n) + stirling_correction(n)
    }
}

/// Sum of the four Poisson deviances. Products of two cell counts
/// fit in a u64, so even a residual of one count survives division.
pub(crate) fn table_deviance(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let total = a + b + c + d;
    if total == 0 {
        return 0.0;
    }
    let n = total as f64;
    let (ad, bc) = (a * d, b * c);
    let size = ad.abs_diff(bc) as f64 / n;
    let gap = if ad > bc { -size } else { size };
    let (row1, row2, col1, col2) = (a + c, b + d, a + b, c + d);
    let cells = [
        (a, row1, col1, gap),
        (b, row2, col1, -gap),
        (c, row1, col2, -gap),
        (d, row2, col2, gap),
    ];
    crate::eft::sum_of(
        cells.map(|(cell, row, col, gap)| deviance(cell as f64, row as f64 * col as f64 / n, gap)),
    )
}

/// Log probability with the factorials split into their leading terms
/// (the deviance) and their remainders. This also gives zero for an empty table.
pub(crate) fn ln_hypergeometric(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let mut sum = Sum2::from_value(-ln_factorial_excess((a + b + c + d) as f64));
    for margin in [a + c, b + d, a + b, c + d] {
        sum.add(ln_factorial_excess(margin as f64));
    }
    for cell in [a, b, c, d] {
        sum.add(-ln_factorial_excess(cell as f64));
    }
    sum.add(-table_deviance(a, b, c, d));
    sum.value()
}

/// Largest relative error that one step adds to the weight of a table in
/// [`crate::stats::fisher_exact`]: two products, a quotient and a product, each rounded once.
pub(crate) const STEP_ERROR: f64 = 4.5e-16;

/// Largest excess over 1 at which [`is_likelier`] still calls two tables equally likely. The
/// longest walk of [`crate::stats::fisher_exact`] has 550,000 steps, and their rounding stays
/// below 2e-25.
pub(crate) const TIE: f64 = 1e-24;

/// Whether the 2x2 table `steps` steps away from the observed one has a larger probability.
/// A step adds one to both cells in `grow` and takes one from both in `shrink`.
///
/// The ratio of the two probabilities is formed as the sum of two binary64 numbers (Joldes,
/// Muller and Popescu 2017, doi:10.1145/3121432).
pub(crate) fn is_likelier(grow: [u64; 2], shrink: [u64; 2], steps: u64) -> bool {
    let grown = grow.map(|cell| cell + steps);
    if grown == shrink || grown == [shrink[1], shrink[0]] {
        return false; // The same four cells in another order
    }
    let mut ratio = (1.0, 0.0);
    for step in 0..steps {
        let above = two_prod_fma((shrink[0] - step) as f64, (shrink[1] - step) as f64);
        let below = two_prod_fma((grow[0] + step + 1) as f64, (grow[1] + step + 1) as f64);
        ratio = divide(multiply(ratio, above), below);
    }
    (ratio.0 - 1.0) + ratio.1 > TIE
}

/// A step of the hypergeometric recurrence with a carried rounding error.
pub(crate) fn fisher_step(value: (f64, f64), shrink: [f64; 2], grow: [f64; 2]) -> (f64, f64) {
    let above = two_prod_fma(shrink[0], shrink[1]);
    let below = two_prod_fma(grow[0], grow[1]);
    divide(multiply(value, above), below)
}

/// Product of two numbers that are given as sums of a large and a small part.
fn multiply(x: (f64, f64), y: (f64, f64)) -> (f64, f64) {
    let (product, error) = two_prod_fma(x.0, y.0);
    fast_two_sum(product, error + (x.0 * y.1 + x.1 * y.0))
}

/// Quotient of two numbers that are given as sums of a large and a small part.
fn divide(x: (f64, f64), y: (f64, f64)) -> (f64, f64) {
    let quotient = x.0 / y.0;
    let (product, error) = two_prod_fma(quotient, y.0);
    let rest = (x.0 - product - error) + (x.1 - quotient * y.1);
    fast_two_sum(quotient, rest / y.0)
}

/// Below this shape finite sums are short and avoid the truncation error at x = 2a.
const TEMME_FROM: f64 = 16.0;

/// η/(λ - 1) in powers of η, with η²/2 = λ - 1 - ln λ and the sign of λ - 1.
const TEMME: [f64; 26] = [
    1.0,
    -0.3333333333333333,
    0.08333333333333333,
    -0.014814814814814815,
    0.0011574074074074073,
    0.0003527336860670194,
    -0.0001787551440329218,
    3.919263178522438e-05,
    -2.185448510679992e-06,
    -1.85406221071516e-06,
    8.296711340953087e-07,
    -1.7665952736826078e-07,
    6.707853543401498e-09,
    1.0261809784240309e-08,
    -4.382036018453353e-09,
    9.14769958223679e-10,
    -2.5514193994946248e-11,
    -5.830772132550426e-11,
    2.4361948020667415e-11,
    -5.0276692801141755e-12,
    1.1004392031956135e-13,
    3.371763262400985e-13,
    -1.392388722418162e-13,
    2.8534893807047445e-14,
    -5.139111834242572e-16,
    -1.9752288294349442e-15,
];

/// Regularized upper incomplete gamma function Q(a, x) = Γ(a, x)/Γ(a) for a >= 1.
///
/// - For small whole or half shapes above the lower tail, use a finite recurrence.
/// - a >= 16 and a/2 <= x <= 2a: Temme's uniform expansion.
/// - Other x < a + 1: the series of P(a, x), and Q = 1 - P with P <= 0.87.
/// - Other x: the continued fraction of Q(a, x).
///
/// Away from the mean, the ratio of successive terms stays below a constant.
/// The reference grid and deep-tail regression cases check the error separately.
pub(crate) fn gamma_q(a: f64, x: f64) -> f64 {
    debug_assert!(a >= 1.0);
    if x <= 0.0 {
        1.0
    } else if x.is_infinite() {
        0.0
    } else if a < TEMME_FROM && (2.0 * a).fract() == 0.0 && x >= 0.5 * a {
        gamma_q_steps(a, x)
    } else if a >= TEMME_FROM && (0.5 * a..=2.0 * a).contains(&x) {
        gamma_q_near_mean(a, x)
    } else if x < a + 1.0 {
        1.0 - gamma_density(a, x) * lower_series(a, x)
    } else {
        gamma_density(a, x) * upper_fraction(a, x)
    }
}

/// Q(a+1,x) = Q(a,x) + exp(-x) x^a / Gamma(a+1). Start at Q(1,x)
/// or Q(1/2,x) and carry the common exponential outside the sum.
fn gamma_q_steps(a: f64, x: f64) -> f64 {
    if x > 1024.0 {
        // Even Q(16,1024) is below the smallest subnormal.
        return 0.0;
    }
    let (mut order, first, mut term) = if a.fract() == 0.0 {
        (1.0, 1.0, x)
    } else {
        (
            0.5,
            erfcx_certified(x.sqrt()),
            2.0 * (x / std::f64::consts::PI).sqrt(),
        )
    };
    let mut sum = Sum2::from_value(first);
    while order < a {
        sum.add(term);
        order += 1.0;
        term *= x / order;
    }
    if x < 700.0 {
        exp_certified(-x) * sum.value()
    } else {
        let part = exp_certified(-0.5 * x);
        (part * sum.value()) * part
    }
}

/// x^a e^(-x) / Γ(a).
fn gamma_density(a: f64, x: f64) -> f64 {
    if a < STIRLING_FROM {
        let mut exponent = Sum2::from_value(-x);
        exponent.add_prod(a, ln_certified(x));
        exponent.add(-ln_gamma_certified(a));
        exp_certified(exponent.value())
    } else {
        (a / TAU).sqrt() * exp_certified(-deviance(a, x, x - a) - stirling_correction(a))
    }
}

/// Sum of x^n / (a (a + 1) ... (a + n)), the series of P(a, x) (DLMF 8.7.1).
fn lower_series(a: f64, x: f64) -> f64 {
    let mut order = a;
    let mut term = 1.0 / a;
    let mut sum = Sum2::from_value(term);
    while term > sum.value() * 1e-16 {
        order += 1.0;
        term *= x / order;
        sum.add(term);
    }
    sum.value()
}

/// Continued fraction of Γ(a, x) / (x^a e^(-x)) for x >= a + 1 (DLMF 8.9.2), by the method of
/// Lentz.
fn upper_fraction(a: f64, x: f64) -> f64 {
    let mut b = x + 1.0 - a;
    let mut c = f64::INFINITY;
    let mut d = 1.0 / b;
    let mut value = d;
    for i in 1..=100 {
        let i = f64::from(i);
        let numerator = -i * (i - a);
        b += 2.0;
        d = 1.0 / (numerator * d + b);
        c = b + numerator / c;
        let factor = d * c;
        value *= factor;
        if (factor - 1.0).abs() < 1e-15 {
            break;
        }
    }
    value
}

/// Q(a, x) for a large `a` and x near it, by the expansion of Temme (1979; DLMF 8.12.4).
///
/// With λ = x/a and η as in [`TEMME`], Q = erfc(η sqrt(a/2))/2 + e^(-aη²/2)/sqrt(2πa) S. The
/// derivative of Q gives ηS = S'/a + η/(λ - 1)/Γ*(a) - 1, where Γ*(a) is the factor that
/// Stirling's formula lacks. The coefficients of S Γ*(a) = Σ βₙ ηⁿ thus follow from the last
/// one downwards, βₙ₋₁ = fₙ + (n + 1) βₙ₊₁/a with fₙ from [`TEMME`], and Γ*(a) = 1 + β₁/a
/// (Gil, Segura and Temme 2012).
fn gamma_q_near_mean(a: f64, x: f64) -> f64 {
    let m = (x - a) / a;
    let half_square = log1p_gap(m);
    let eta = (2.0 * half_square).sqrt().copysign(m);
    let (mut above, mut own, mut sum) = (0.0, 0.0, 0.0);
    for (n, f) in TEMME.iter().enumerate().skip(1).rev() {
        let below = f + (n + 1) as f64 / a * above;
        (above, own) = (own, below);
        sum = sum * eta + below;
    }
    let s = sum / (1.0 + above / a);
    // Compute x - a - a ln(x/a) with s = (x-a)/(x+a). Carry the
    // rounding error of s into the leading product in the far tail.
    let exponent = if m > 0.0 {
        let gap = x - a;
        let ratio = divide((gap, 0.0), fast_two_sum(x, a));
        let square = ratio.0 * ratio.0;
        let series = ATANH
            .iter()
            .rev()
            .fold(0.0, |acc, term| acc * square + term);
        let leading = multiply((gap, 0.0), ratio);
        leading.0 + (leading.1 - (2.0 * a * ratio.0) * square * series)
    } else {
        a * half_square
    };
    let correction = s / (TAU * a).sqrt();
    if m > 0.0 {
        exp_certified(-exponent) * (0.5 * erfcx_certified(exponent.sqrt()) + correction)
    } else {
        0.5 * erfc_certified(-exponent.sqrt()) + exp_certified(-exponent) * correction
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats;
    use rgsafemath_core::ln_beta_certified;

    /// Rows of the table of reference values with this name: the arguments, then the value.
    fn rows(name: &str) -> Vec<Vec<f64>> {
        include_str!("../tests/data/special_functions.tsv")
            .lines()
            .filter_map(|line| line.strip_prefix(name)?.strip_prefix('\t'))
            .map(|row| {
                row.split('\t')
                    .map(|field| field.parse().unwrap())
                    .collect()
            })
            .collect()
    }

    fn all(_: &[f64]) -> bool {
        true
    }

    /// Compare `function` with the rows of the table that are `wanted`. The error of a
    /// logarithm below 1 is absolute, because its exponential is what counts.
    fn check(
        name: &str,
        bound: f64,
        wanted: impl Fn(&[f64]) -> bool,
        function: impl Fn(&[f64]) -> f64,
    ) {
        let mut rows = rows(name);
        rows.retain(|row| wanted(row));
        assert!(!rows.is_empty(), "no values of {name}");
        let is_log = name.contains("beta");
        let (mut worst, mut at) = (0.0, None);
        for row in &rows {
            let (value, own) = (row[row.len() - 1], function(row));
            let unit = if is_log { value.abs().max(1.0) } else { value };
            let error = (own - value).abs() / unit;
            assert!(error < bound, "{name} {row:?}: {own:e}, error {error:e}");
            if error > worst {
                (worst, at) = (error, Some(row));
            }
        }
        println!("{name}: {} values, error {worst:e} at {at:?}", rows.len());
    }

    #[test]
    fn chi_square_extreme_tails_keep_the_exponent() {
        for (x, df, reference) in [
            (
                2_516_571_195.861_131,
                2_513_942_718,
                7.144_841_621_498_424e-301,
            ),
            (
                2_190_199.840_196_003_2,
                2_113_438,
                2.851_169_282_651_368e-298,
            ),
            (
                1_053_852.446_228_030_6,
                1_000_000,
                5.188_625_987_616_032e-302,
            ),
        ] {
            let q = stats::chi2_sf(x, df);
            assert!((q / reference - 1.0).abs() <= 2e-13, "{x}, {df}, {q:e}");
        }
    }

    #[test]
    fn chi_square_tail_decreases_across_the_series_boundaries() {
        for (x1, x2, df) in [
            (48.0, 48.000_000_000_000_01, 24),
            (20.999_999_999_999_986, 20.999_999_999_999_993, 19),
        ] {
            let [p1, p2] = [x1, x2].map(|x| stats::chi2_sf(x, df));
            assert!(p1 > p2, "{x1}, {x2}, {df}, {p1:e}, {p2:e}");
        }
    }

    #[test]
    fn gamma_q_matches_the_reference_values() {
        check(
            "gamma_q",
            5e-13,
            |row| row[0] >= 1.0,
            |row| gamma_q(row[0], row[1]),
        );
        let central = |row: &[f64]| row[0] >= 1.0 && row[2] >= 1e-16;
        check("gamma_q", 5e-14, central, |row| gamma_q(row[0], row[1]));
        let whole = |row: &[f64]| (2.0 * row[0]).fract() == 0.0;
        check("gamma_q", 5e-13, whole, |row| {
            stats::chi2_sf(2.0 * row[1], (2.0 * row[0]) as u32)
        });
    }

    #[test]
    fn student_t_matches_the_reference_values() {
        check("student_t", 3e-16, all, |row| {
            stats::student_t_two_sided_p(row[0], row[1])
        });
    }

    #[test]
    fn ln_beta_matches_the_reference_values() {
        check("log_beta", 3e-16, all, |row| {
            ln_beta_certified(row[0], row[1])
        });
        // Both arguments at the end of binary64, where ln Γ of one of them is not in range
        let largest = ln_beta_certified(1e308, 1e308);
        assert!((largest / -1.3862943611198906e308 - 1.0).abs() < 3e-16);
    }

    fn fisher(row: &[f64]) -> f64 {
        let [n1, n2, t1, t2] = [0, 1, 2, 3].map(|i| row[i] as u32);
        stats::fisher_exact(n1, n2, t1, t2)
    }

    #[test]
    fn fisher_matches_the_reference_values() {
        check("fisher", 1e-13, all, fisher);
    }

    #[test]
    fn fisher_tells_a_tie_from_a_table_that_is_more_likely() {
        check("fisher_tie", 1e-13, all, fisher);
    }

    /// Whether the table `steps` steps from the one with rows (a, c) and (b, d) is more
    /// likely, where a and d grow.
    fn grown_is_likelier([a, b, c, d]: [u64; 4], steps: u64) -> bool {
        is_likelier([a, d], [b, c], steps)
    }

    #[test]
    fn tables_with_the_same_cells_are_equally_likely() {
        // Two groups of one size, then two groups of which half is marked
        assert!(!grown_is_likelier([3, 7, 7, 3], 4));
        assert!(!grown_is_likelier([2, 8, 5, 5], 3));
        assert!(!grown_is_likelier([3, 5, 7, 5], 2));
    }

    #[test]
    fn tables_with_other_cells_can_be_equally_likely() {
        // C(14, 6) = 3 C(14, 4) and C(55, 21) = 3 C(55, 19). The factors of the two steps,
        // 6/5 and 5/6, are not exact in binary64.
        assert!(!grown_is_likelier([4, 10, 21, 34], 2));
        assert!(grown_is_likelier([4, 10, 21, 34], 1));
    }

    #[test]
    fn one_part_in_four_quintillion_makes_a_table_likelier() {
        // One step changes the probability by the factor h² / ((h + 1)(h - 1))
        let h = 2_000_000_000;
        assert!(grown_is_likelier([h, h, h, h - 2], 1));
        assert!(!is_likelier([h - 1, h - 1], [h + 1, h - 1], 1)); // The step back
    }

    fn beta_binomial(row: &[f64]) -> f64 {
        let prior = stats::BetaPrior {
            alpha: row[2],
            beta: row[3],
        };
        stats::log_beta_binom_with_prior(row[0] as u64, row[1] as u64, prior)
    }

    #[test]
    fn beta_binomial_keeps_its_digits_for_large_counts() {
        check("beta_binomial", 2e-14, all, beta_binomial);
        check("beta_binomial_large", 2e-14, all, beta_binomial);
    }

    /// The factor is the exponential of a sum of three logarithms, so its error is that of
    /// the sum: the bound is 2e-14 for each unit of the logarithms, or for each logarithm
    /// below 1.
    #[test]
    fn bayes_factor_matches_the_reference_values() {
        let rows = rows("bayes_factor");
        assert!(!rows.is_empty(), "no values of bayes_factor");
        let mut worst: f64 = 0.0;
        for row in &rows {
            let [n1, n2, t1, t2] = [0, 1, 2, 3].map(|i| row[i] as u32);
            let prior = stats::BetaPrior {
                alpha: row[4],
                beta: row[5],
            };
            let model = stats::BayesFactorModel {
                alternative_group1: prior,
                alternative_group2: prior,
                null: prior,
            };
            let own = stats::bayes_factor_2x2_with_model(n1, n2, t1, t2, &model).unwrap();
            let counts = [(n1, t1), (n2, t2)].map(|(k, n)| (u64::from(k), u64::from(n)));
            let pooled = (counts[0].0 + counts[1].0, counts[0].1 + counts[1].1);
            let size: f64 = [counts[0], counts[1], pooled]
                .iter()
                .map(|&(k, n)| stats::log_beta_binom_with_prior(k, n, prior).abs().max(1.0))
                .sum();
            let error = (own - row[6]).abs() / row[6] / size;
            assert!(
                error < 2e-14,
                "bayes_factor {row:?}: {own:e}, error {error:e} of {size:e}"
            );
            worst = worst.max(error);
        }
        println!(
            "bayes_factor: {} values, error {worst:e} for each unit of its logarithms",
            rows.len()
        );
    }
}
