// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Error-free transformations and compensated summation for IEEE 754 binary64.
//!
//! [`two_sum`] is due to Knuth (*The Art of Computer Programming*, vol. 2). [`two_prod_fma`]
//! and the compensated sum ([`Sum2`], [`sum2`]) and dot product ([`dot2`]) follow Ogita, Rump
//! and Oishi, "Accurate Sum and Dot Product", *SIAM J. Sci. Comput.* 26 (2005) 1955–1988,
//! <https://doi.org/10.1137/030601818>.

/// Knuth's error-free two-sum.
///
/// Returns `(s, e)` with `s = fl(a + b)` and `a + b == s + e` exactly in
/// real arithmetic whenever `s` does not overflow.
#[inline]
pub fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let z = s - a;
    let e = (a - (s - z)) + (b - z);
    (s, e)
}

/// Fused-multiply-add error-free two-product.
///
/// Returns `(p, e)` with `p = fl(a * b)` and `a * b == p + e` exactly whenever
/// `p` neither overflows nor underflows.
#[inline]
pub fn two_prod_fma(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let e = a.mul_add(b, -p);
    (p, e)
}

/// Running Ogita–Rump–Oishi `Sum2` compensated accumulator.
///
/// Maintains `(sum, comp)` such that `sum + comp` approximates the exact sum
/// to quadratic working precision (`O(u^2)`) with zero heap allocation and
/// associative parallel reduction via [`Sum2::merge`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sum2 {
    sum: f64,
    comp: f64,
}

impl Sum2 {
    /// Create a zero-initialized accumulator.
    #[inline]
    pub const fn new() -> Self {
        Self {
            sum: 0.0,
            comp: 0.0,
        }
    }

    /// Create an accumulator initialized to `initial`.
    #[inline]
    pub const fn from_value(initial: f64) -> Self {
        Self {
            sum: initial,
            comp: 0.0,
        }
    }

    /// Add `x` into the compensated sum using Knuth's [`two_sum`].
    #[inline]
    pub fn add(&mut self, x: f64) {
        let (s, e) = two_sum(self.sum, x);
        self.sum = s;
        self.comp += e;
    }

    /// Add `a * b` into the compensated sum using [`two_prod_fma`] + [`two_sum`].
    #[inline]
    pub fn add_prod(&mut self, a: f64, b: f64) {
        let (h, r) = two_prod_fma(a, b);
        let (s, q) = two_sum(self.sum, h);
        self.sum = s;
        self.comp += q + r;
    }

    /// Merge another [`Sum2`] accumulator into `self` (for parallel fold/reduce).
    #[inline]
    pub fn merge(&mut self, other: Self) {
        let (s, e) = two_sum(self.sum, other.sum);
        self.sum = s;
        self.comp += e + other.comp;
    }

    /// Return the final compensated sum `fl(sum + comp)`.
    #[inline]
    pub fn value(&self) -> f64 {
        self.sum + self.comp
    }
}

/// Compensated sum of a slice (`Ogita–Rump–Oishi Sum2`).
#[inline]
pub fn sum2(values: &[f64]) -> f64 {
    let mut acc = Sum2::new();
    for &x in values {
        acc.add(x);
    }
    acc.value()
}

/// Compensated dot product of two equal-length slices (`Ogita–Rump–Oishi Dot2`).
#[inline]
pub fn dot2(x: &[f64], y: &[f64]) -> f64 {
    debug_assert_eq!(x.len(), y.len());
    let mut acc = Sum2::new();
    for (&a, &b) in x.iter().zip(y.iter()) {
        acc.add_prod(a, b);
    }
    acc.value()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_sum_recovers_half_ulp_addend() {
        let eps = 2.0_f64.powi(-53);
        let (s, e) = two_sum(1.0, eps);
        assert_eq!(s, 1.0);
        assert_eq!(e, eps);
    }

    #[test]
    fn sum2_survives_catastrophic_cancellation() {
        // Plain left-to-right sum of [1e16, 1.0, -1e16] returns 0.0; Sum2 returns 1.0.
        let vals = [1e16_f64, 1.0, -1e16];
        let plain: f64 = vals.iter().sum();
        assert_eq!(plain, 0.0);
        assert_eq!(sum2(&vals), 1.0);
    }

    #[test]
    fn dot2_survives_cancellation() {
        // Exact dot product is 1.0, while plain binary64 dot loses all digits.
        let x = [1e8_f64, 1.0, -1e8];
        let y = [1e8_f64, 1.0, 1e8];
        assert_eq!(dot2(&x, &y), 1.0);
    }

    #[test]
    fn sum2_merge_preserves_compensation() {
        let mut a = Sum2::new();
        a.add(1e16);
        a.add(1.0);
        let mut b = Sum2::new();
        b.add(-1e16);
        b.add(2.5);
        a.merge(b);
        assert_eq!(a.value(), 3.5);
    }
}
