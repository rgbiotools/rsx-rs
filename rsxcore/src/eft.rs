// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Error-free transformations and compensated summation for IEEE 754 binary64.
//!
//! The kernels come from [`rgsafemath_core`]. [`two_sum`] is due to Knuth (*The Art of Computer
//! Programming*, vol. 2). The product with its error [`two_prod_fma`], the compensated
//! accumulator [`Sum2`], and the sums [`sum2`] and dot products [`dot2`] follow Ogita, Rump and
//! Oishi, "Accurate Sum and Dot Product", *SIAM J. Sci. Comput.* 26 (2005) 1955–1988,
//! <https://doi.org/10.1137/030601818>. A compensated sum is as accurate as if it had been
//! formed with twice the precision and rounded once, and it has the same bits on every
//! platform.
//!
//! [`verify_no_fp_contraction`] tells whether the compiler kept the single operations
//! that these kernels need. A test of this module calls it.

pub use rgsafemath_core::{Sum2, dot2, sum2, two_prod_fma, two_sum, verify_no_fp_contraction};

/// Compensated sum of values that no slice holds.
pub(crate) fn sum_of(values: impl IntoIterator<Item = f64>) -> f64 {
    let mut sum = Sum2::new();
    for value in values {
        sum.add(value);
    }
    sum.value()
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
        assert_eq!(sum_of(vals), 1.0);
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

    #[test]
    fn fp_contraction_guard_passes() {
        assert!(verify_no_fp_contraction());
    }
}
