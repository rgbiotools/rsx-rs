// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Exact integer Gram products and an Ozaki scheme II emulation.
//!
//! The only GEMM-shaped kernel in rsx is the PCA Gram
//! \(G = X^{\mathsf T} X\) of the marker-by-individual depth matrix. Each
//! marker is one rank-1 update. Logistic regression also forms \(X^{\mathsf T} W X\),
//! but that design matrix is a handful of covariates, not the marker table.
//! Group contrasts are bitset popcounts, not matrix products.
//!
//! Depths are non-negative integers that fit in `u16`. A direct `u64` GEMM is
//! therefore exact. [Ozaki scheme II](https://arxiv.org/abs/2504.08009)
//! (Ozaki, Uchino, Imamura, 2025) reconstructs the same integer product from
//! several INT8-range residue GEMMs via the Chinese Remainder Theorem, which
//! is how FP64 GEMM is emulated on INT8 tensor cores. The kernels are those of
//! [`rgsafemath_core::ozaki`]. The production PCA path keeps the direct integer
//! product, one row at a time, while the entries fit in the f64 mantissa, and the
//! CRT path can be measured without changing command output.

pub use rgsafemath_core::{
    OzakiError, gram_upper_f32, gram_upper_f64, gram_upper_f64_simd, gram_upper_ozaki_ii,
    gram_upper_u64, u64_values_fit_f64,
};

/// Largest integer that is still an exact `f64` and whose every smaller
/// non-negative integer is exact as well.
pub const F64_EXACT_INTEGER_MAX: u64 = 1_u64 << 53;

// The constant belongs to the C interface, and the header generator reads this crate only.
const _: () = assert!(F64_EXACT_INTEGER_MAX == rgsafemath_core::F64_EXACT_INTEGER_MAX);

#[cfg(test)]
mod tests {
    use super::*;

    fn fill(markers: usize, individuals: usize, seed: u64, depth_mod: u16) -> Vec<u16> {
        let mut state = seed;
        let mut rows = Vec::with_capacity(markers * individuals);
        for _ in 0..markers * individuals {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            rows.push((state >> 33) as u16 % depth_mod);
        }
        rows
    }

    #[test]
    fn u64_gram_matches_f64_rank1_inside_the_mantissa() {
        let rows = fill(80, 6, 11, 40);
        let (f64_gram, f64_mean) = gram_upper_f64(&rows, 6);
        let (u64_gram, u64_mean) = gram_upper_u64(&rows, 6);
        assert!(u64_values_fit_f64(&u64_gram));
        for (left, right) in f64_gram.iter().zip(u64_gram.iter()) {
            assert_eq!(left.to_bits(), (*right as f64).to_bits());
        }
        for (left, right) in f64_mean.iter().zip(u64_mean.iter()) {
            assert_eq!(left.to_bits(), (*right as f64).to_bits());
        }
    }

    #[test]
    fn ozaki_ii_matches_direct_integer_gemm() {
        let individuals = 5;
        let rows = fill(300, individuals, 99, 25);
        let (exact, exact_mean) = gram_upper_u64(&rows, individuals);
        let (ozaki, ozaki_mean) = gram_upper_ozaki_ii(&rows, individuals).unwrap();
        assert_eq!(ozaki, exact);
        assert_eq!(ozaki_mean, exact_mean);
    }

    #[test]
    fn ozaki_ii_rejects_a_ragged_matrix() {
        let rows = vec![1_u16, 2, 3];
        assert_eq!(gram_upper_ozaki_ii(&rows, 2), Err(OzakiError::Shape));
    }

    #[test]
    fn simd_f64_gram_matches_scalar_bits() {
        let rows = fill(60, 13, 3, 40);
        let (scalar, scalar_mean) = gram_upper_f64(&rows, 13);
        let (simd, simd_mean) = gram_upper_f64_simd(&rows, 13);
        assert_eq!(scalar, simd);
        assert_eq!(scalar_mean, simd_mean);
    }

    #[test]
    fn f32_gram_drops_bits_on_a_table_sized_product() {
        let individuals = 4;
        let rows = fill(100_000, individuals, 5, 49);
        let (exact, _) = gram_upper_u64(&rows, individuals);
        let (narrow, _) = gram_upper_f32(&rows, individuals);
        let diverged = exact.iter().zip(narrow.iter()).any(|(&wide, &low)| {
            wide <= F64_EXACT_INTEGER_MAX && (wide as f64).to_bits() != f64::from(low).to_bits()
        });
        assert!(diverged, "f32 stayed exact; the fixture is too small");
    }
}
