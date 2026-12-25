// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Special functions behind the tests of [`crate::stats`].
//!
//! The number of steps of each function has a bound that does not depend on its arguments.
//! The errors in the documentation are the largest ones against 50-digit values, which
//! `scripts/mpmath/special_functions.py` calculates and `tests/data/special_functions.tsv`
//! holds.
//!
//! The parts come from the NIST Digital Library of Mathematical Functions (DLMF), from Temme
//! (1979, doi:10.1137/0510071), Didonato and Morris (1992, Algorithm 708,
//! doi:10.1145/131766.131776), and Gil, Segura and Temme (2012, doi:10.1137/120872553).

use crate::eft::Sum2;
use std::f64::consts::{FRAC_2_SQRT_PI, SQRT_2, TAU};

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
/// difference is taken term by term in Stirling's formula, as in Algorithm 708. The three
/// calls behind the ratio of two beta functions, B(k + α, n - k + β)/B(α, β), give its
/// logarithm L to 2e-12 times the larger of 1 and |L|.
pub(crate) fn ln_rising(a: f64, k: f64) -> f64 {
    if a < STIRLING_FROM {
        return libm::lgamma(a + k) - libm::lgamma(a);
    }
    k * ((a + k).ln() - 1.0)
        + (a - 0.5) * (k / a).ln_1p()
        + (stirling_correction(a + k) - stirling_correction(a))
}

/// ln B(a, b) for a > 0 and b > 0. The largest error is 5e-14 times the larger of 1 and
/// |ln B|, and 1e-14 times that number for arguments up to 1e12.
pub(crate) fn ln_beta(a: f64, b: f64) -> f64 {
    let (small, large) = if a <= b { (a, b) } else { (b, a) };
    libm::lgamma(small) - ln_rising(large, small)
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
        gap - o * (e / o).ln()
    }
}

/// ln n! - (n ln n - n) for a whole n.
fn ln_factorial_excess(n: f64) -> f64 {
    if n == 0.0 {
        0.0
    } else if n < STIRLING_FROM {
        libm::lgamma(n + 1.0) - n * (n.ln() - 1.0)
    } else {
        0.5 * (TAU * n).ln() + stirling_correction(n)
    }
}

/// Logarithm of the hypergeometric probability of the 2x2 table with rows (a, c) and (b, d).
///
/// The terms n ln n of the nine factorials add up to the deviance of the table from the
/// product of its margins. No large terms are left that cancel.
pub(crate) fn ln_hypergeometric(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let n = (a + b + c + d) as f64;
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
    let mut sum = -ln_factorial_excess(n);
    for margin in [row1, row2, col1, col2] {
        sum += ln_factorial_excess(margin as f64);
    }
    for (cell, row, col, gap) in cells {
        let (cell, expected) = (cell as f64, row as f64 * col as f64 / n);
        sum -= ln_factorial_excess(cell) + deviance(cell, expected, gap);
    }
    sum
}

/// Smallest `a` for [`gamma_q_near_mean`]. The coefficients in [`TEMME`] leave a relative
/// error below 1e-15 there, while at 8 they leave 1e-14.
const TEMME_FROM: f64 = 12.0;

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
/// - a >= 12 and a/2 <= x <= 2a: Temme's uniform expansion.
/// - Other x < a + 1: the series of P(a, x), and Q = 1 - P with P <= 0.87.
/// - Other x: the continued fraction of Q(a, x).
///
/// Away from the mean the ratio of two terms stays below a constant, so a larger `a` needs no
/// more steps: the series ends after 53 and the fraction after 38 at the latest.
///
/// The largest relative error is 2e-13, far out in the tail, where the rounding of x alone
/// changes Q by as much. It is 2e-14 where Q is above 1e-16.
pub(crate) fn gamma_q(a: f64, x: f64) -> f64 {
    debug_assert!(a >= 1.0);
    if x <= 0.0 {
        1.0
    } else if x.is_infinite() {
        0.0
    } else if a >= TEMME_FROM && (0.5 * a..=2.0 * a).contains(&x) {
        gamma_q_near_mean(a, x)
    } else if x < a + 1.0 {
        1.0 - gamma_density(a, x) * lower_series(a, x)
    } else {
        gamma_density(a, x) * upper_fraction(a, x)
    }
}

/// x^a e^(-x) / Γ(a).
fn gamma_density(a: f64, x: f64) -> f64 {
    if a < STIRLING_FROM {
        (a * x.ln() - x - libm::lgamma(a)).exp()
    } else {
        (a / TAU).sqrt() * (-deviance(a, x, x - a) - stirling_correction(a)).exp()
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
    let exponent = a * half_square;
    0.5 * libm::erfc(exponent.sqrt().copysign(m)) + (-exponent).exp() / (TAU * a).sqrt() * s
}

/// P(|T| >= |t|) for Student's t with `df` degrees of freedom, `df` > 0 and `t` finite. The
/// largest relative error is 2e-14 for tails above 1e-16.
pub(crate) fn student_t_tail(t: f64, df: f64) -> f64 {
    let square = t * t;
    if square == 0.0 {
        1.0
    } else if df > 1e20 {
        // The next term, t⁴/(4 df) relative, is below 1e-16 for every tail above 1e-16
        libm::erfc(t.abs() / SQRT_2)
    } else if df >= LARGE_DF && square <= df {
        student_t_near_normal(square, df)
    } else {
        let denominator = df + square;
        beta_i(df / denominator, square / denominator, 0.5 * df, 0.5)
    }
}

/// Smallest number of degrees of freedom for [`student_t_near_normal`].
const LARGE_DF: f64 = 40.0;

/// (sinh z / z)^(-1/2) in powers of z², without the first coefficient, which is 1.
const SINH_ROOT: [f64; 8] = [
    -0.08333333333333333,
    0.00625,
    -0.0005042989417989418,
    4.343722442680776e-05,
    -3.896385732323232e-06,
    3.5833354634507906e-07,
    -3.349747072060578e-08,
    3.1675854343161146e-09,
];

/// Tail of Student's t for many degrees of freedom and t² <= df.
///
/// This is the expansion of the incomplete beta function in incomplete gamma functions of
/// Didonato and Morris (1992, section 9), with b = 1/2. The substitution x = e^(-w) in
/// I(df/2, 1/2) leaves the integral of e^(-Tw) w^(-1/2) (sinh(w/2)/(w/2))^(-1/2) from
/// ln(1 + t²/df) on, with T = df/2 - 1/4. The powers of w give Q(1/2 + 2n, u), where
/// u = T ln(1 + t²/df). The same sum at t = 0 takes the place of the beta function.
fn student_t_near_normal(square: f64, df: f64) -> f64 {
    let scale = 0.5 * df - 0.25;
    let u = scale * (square / df).ln_1p();
    let mut order = 0.5;
    // Q(1/2, u), and u^s e^(-u) / Γ(s + 1), by which Q(s + 1, u) is larger than Q(s, u)
    let mut tail = libm::erfc(u.sqrt());
    let mut more = FRAC_2_SQRT_PI * u.sqrt() * (-u).exp();
    let mut weight = 1.0;
    let (mut part, mut whole) = (tail, 1.0);
    for coefficient in SINH_ROOT {
        for _ in 0..2 {
            tail += more;
            weight *= order / (2.0 * scale);
            order += 1.0;
            more *= u / order;
        }
        part += coefficient * weight * tail;
        whole += coefficient * weight;
    }
    part / whole
}

/// Regularized incomplete beta function I_x(a, b). `y` is 1 - x, which callers know better
/// than the difference of the rounded numbers.
fn beta_i(x: f64, y: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if y <= 0.0 {
        return 1.0;
    }
    // The logarithm of a number near 1 has more digits in its distance from 1
    let ln = |own: f64, other: f64| {
        if other < 0.5 {
            (-other).ln_1p()
        } else {
            own.ln()
        }
    };
    let front = (a * ln(x, y) + b * ln(y, x) - ln_beta(a, b)).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        front * beta_fraction(x, a, b) / a
    } else {
        1.0 - front * beta_fraction(y, b, a) / b
    }
}

/// Continued fraction of I_x(a, b) for x < (a + 1)/(a + b + 2) (DLMF 8.17.22), by the method
/// of Lentz. [`student_t_tail`] needs it for b = 1/2 with a < 20 or x < 1/2, and for a = 1/2
/// with b < 20. That takes at most 24 steps.
fn beta_fraction(x: f64, a: f64, b: f64) -> f64 {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats;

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

    // The bounds leave room for the logarithm and the exponential of other platforms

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
        check("student_t", 5e-14, all, |row| {
            stats::student_t_two_sided_p(row[0], row[1])
        });
    }

    #[test]
    fn beta_functions_match_the_reference_values() {
        check("log_beta", 1e-13, all, |row| ln_beta(row[0], row[1]));
        check("beta_binomial", 5e-12, all, |row| {
            ln_rising(row[2], row[0]) + ln_rising(row[3], row[1] - row[0])
                - ln_rising(row[2] + row[3], row[1])
        });
    }

    #[test]
    fn fisher_matches_the_reference_values() {
        check("fisher", 1e-13, all, |row| {
            let [n1, n2, t1, t2] = [0, 1, 2, 3].map(|i| row[i] as u32);
            stats::fisher_exact(n1, n2, t1, t2)
        });
    }

    #[test]
    fn ln_beta_is_symmetric() {
        for row in rows("log_beta") {
            assert_eq!(ln_beta(row[0], row[1]), ln_beta(row[1], row[0]));
        }
    }

    #[test]
    fn ln_beta_keeps_the_error_of_its_documentation() {
        // Both arguments at the end of binary64, where ln Γ of one of them is not in range
        let largest = ln_beta(1e308, 1e308);
        assert!((largest / -1.3862943611198906e308 - 1.0).abs() < 1e-15);
        check("log_beta", 2e-14, all, |row| ln_beta(row[0], row[1]));
    }

    fn fisher(row: &[f64]) -> f64 {
        let [n1, n2, t1, t2] = [0, 1, 2, 3].map(|i| row[i] as u32);
        stats::fisher_exact(n1, n2, t1, t2)
    }

    #[test]
    fn fisher_tells_a_tie_from_a_table_that_is_more_likely() {
        check("fisher_tie", 1e-13, all, fisher);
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

    #[test]
    fn student_t_tail_matches_the_reference_values_below_the_floor() {
        check("student_tail", 5e-13, all, |row| {
            student_t_tail(row[0], row[1])
        });
        let reported = |row: &[f64]| row[2] >= 1e-16;
        check("student_tail", 5e-14, reported, |row| {
            student_t_tail(row[0], row[1])
        });
    }
}
