// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Statistical test and correction method selection.

/// Which statistical test to use for sex-marker association.
#[derive(Debug, Clone, Copy, Default)]
pub enum TestMethod {
    /// Yates-corrected chi-square on the 2x2 presence table. This is the default.
    #[default]
    ChiSquared,
    /// Two-sided Fisher exact test on the same 2x2 table.
    Fisher,
    /// G-test (likelihood ratio) on the same 2x2 table.
    GTest,
}

/// Which multiple testing correction to apply.
#[derive(Debug, Clone, Copy, Default)]
pub enum CorrectionMethod {
    /// Divide the p-value threshold by the number of markers. This is the default.
    #[default]
    Bonferroni,
    /// Benjamini-Hochberg false-discovery rate.
    Fdr,
    /// Compare the raw p-value with the threshold.
    None,
}

impl TestMethod {
    /// Name on the command line and in a run profile.
    pub const fn as_str(self) -> &'static str {
        match self {
            TestMethod::ChiSquared => "chisq",
            TestMethod::Fisher => "fisher",
            TestMethod::GTest => "gtest",
        }
    }

    /// Parse a test name from the CLI or a run profile.
    ///
    /// Accepted values are `chisq` (aliases `chi-squared`, `chi2`), `fisher`
    /// (alias `fisher-exact`), and `gtest` (aliases `g-test`, `g`).
    pub fn parse_str(s: &str) -> Result<Self, String> {
        match s.to_lowercase().as_str() {
            "chisq" | "chi-squared" | "chi2" => Ok(TestMethod::ChiSquared),
            "fisher" | "fisher-exact" => Ok(TestMethod::Fisher),
            "gtest" | "g-test" | "g" => Ok(TestMethod::GTest),
            _ => Err(format!(
                "test '{s}' is not recognized. Accepted values: chisq (aliases: chi-squared, chi2), fisher (alias: fisher-exact), gtest (aliases: g-test, g)"
            )),
        }
    }
}

impl CorrectionMethod {
    /// Raw, uncorrected probabilities retain the tail below the compatibility
    /// floor used by Bonferroni and Benjamini-Hochberg.
    pub(crate) fn probability(
        self,
        method: TestMethod,
        n1: u32,
        n2: u32,
        total1: u32,
        total2: u32,
    ) -> f64 {
        use crate::stats;
        if !matches!(self, Self::None) {
            return compute_p(method, n1, n2, total1, total2);
        }
        match method {
            TestMethod::ChiSquared => {
                stats::chi_squared_p(stats::chi_squared_yates(n1, n2, total1, total2))
            }
            TestMethod::Fisher => {
                stats::fisher_probability(n1, n2, total1, total2, f64::MIN_POSITIVE)
            }
            TestMethod::GTest => stats::g_probability(n1, n2, total1, total2),
        }
        .max(f64::MIN_POSITIVE)
    }
    /// Name on the command line and in a run profile.
    pub const fn as_str(self) -> &'static str {
        match self {
            CorrectionMethod::Bonferroni => "bonferroni",
            CorrectionMethod::Fdr => "fdr",
            CorrectionMethod::None => "none",
        }
    }

    /// Parse a correction name from the CLI or a run profile.
    ///
    /// Accepted values are `bonferroni` (alias `bonf`), `fdr` (aliases `bh`,
    /// `benjamini-hochberg`), and `none` (alias `disabled`).
    pub fn parse_str(s: &str) -> Result<Self, String> {
        match s.to_lowercase().as_str() {
            "bonferroni" | "bonf" => Ok(CorrectionMethod::Bonferroni),
            "fdr" | "bh" | "benjamini-hochberg" => Ok(CorrectionMethod::Fdr),
            "none" | "disabled" => Ok(CorrectionMethod::None),
            _ => Err(format!(
                "correction '{s}' is not recognized. Accepted values: bonferroni (alias: bonf), fdr (aliases: bh, benjamini-hochberg), none (alias: disabled)"
            )),
        }
    }
}

/// Compute p-value using the selected test method.
pub fn compute_p(method: TestMethod, n_g1: u32, n_g2: u32, total_g1: u32, total_g2: u32) -> f64 {
    match method {
        TestMethod::ChiSquared => crate::stats::p_association(n_g1, n_g2, total_g1, total_g2),
        TestMethod::Fisher => crate::stats::fisher_exact(n_g1, n_g2, total_g1, total_g2),
        TestMethod::GTest => crate::stats::g_test(n_g1, n_g2, total_g1, total_g2),
    }
}

/// Precomputed association p-values for every `(n_g1, n_g2)` pair.
///
/// A marker's contingency table is fully determined by the two group counts.
/// With group sizes in the tens or hundreds there are far fewer distinct tables
/// than markers, so one lattice replaces a per-marker Fisher or chi-squared
/// evaluation. The default lattice uses the same floor as `compute_p`.
pub struct AssociationLattice {
    total_g1: u32,
    total_g2: u32,
    method: TestMethod,
    correction: CorrectionMethod,
    stride: usize,
    values: Vec<f64>,
}

impl AssociationLattice {
    /// Build the lattice when it is smaller than about a quarter million cells.
    /// Larger group counts fall back to `compute_p` inside [`Self::p`].
    pub fn build(method: TestMethod, total_g1: u32, total_g2: u32) -> Self {
        Self::for_correction(method, total_g1, total_g2, CorrectionMethod::Bonferroni)
    }

    pub(crate) fn for_correction(
        method: TestMethod,
        total_g1: u32,
        total_g2: u32,
        correction: CorrectionMethod,
    ) -> Self {
        let rows = total_g1 as usize + 1;
        let cols = total_g2 as usize + 1;
        let cells = rows.saturating_mul(cols);
        if cells > 250_000 {
            return Self {
                total_g1,
                total_g2,
                method,
                correction,
                stride: 0,
                values: Vec::new(),
            };
        }
        let mut values = Vec::with_capacity(cells);
        for g1 in 0..=total_g1 {
            for g2 in 0..=total_g2 {
                values.push(correction.probability(method, g1, g2, total_g1, total_g2));
            }
        }
        Self {
            total_g1,
            total_g2,
            method,
            correction,
            stride: cols,
            values,
        }
    }

    /// Look up the precomputed p-value for `(n_g1, n_g2)`, falling back to
    /// direct evaluation when the grid is too large or counts are out of range.
    #[inline]
    pub fn p(&self, n_g1: u32, n_g2: u32) -> f64 {
        if self.stride == 0 || n_g1 > self.total_g1 || n_g2 > self.total_g2 {
            return self.correction.probability(
                self.method,
                n_g1,
                n_g2,
                self.total_g1,
                self.total_g2,
            );
        }
        self.values[n_g1 as usize * self.stride + n_g2 as usize]
    }

    /// True when the full `(total_g1 + 1) * (total_g2 + 1)` lattice is cached in memory.
    #[inline]
    pub fn is_cached(&self) -> bool {
        self.stride != 0
    }

    /// Row stride (`total_g2 + 1`) of the flattened cached lattice, or `0` when uncached.
    #[inline]
    pub fn stride(&self) -> usize {
        self.stride
    }

    /// Flattened row-major p-values for every `(g1, g2)` cell when cached, or empty.
    #[inline]
    pub fn values(&self) -> &[f64] {
        &self.values
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn raw_tails_keep_their_scale_across_the_lattice_limit() {
        let fisher = TestMethod::Fisher;
        let raw = CorrectionMethod::None;
        let p = AssociationLattice::for_correction(fisher, 31, 30, raw).p(31, 0);
        let tables = (1..=30).fold(1.0, |n, i| n * f64::from(i + 31) / f64::from(i));
        assert!((p * tables - 1.0).abs() < 1e-12);
        assert_eq!(AssociationLattice::build(fisher, 31, 30).p(31, 0), 1e-16);
        for method in [
            TestMethod::Fisher,
            TestMethod::ChiSquared,
            TestMethod::GTest,
        ] {
            let lattice = AssociationLattice::for_correction(method, 500, 500, raw);
            assert!(!lattice.is_cached());
            let p = lattice.p(500, 0);
            assert!(p > f64::MIN_POSITIVE && p < 1e-16, "{method:?} {p}");
            assert_eq!(p, lattice.p(0, 500));
            assert_eq!(compute_p(method, 500, 0, 500, 500), 1e-16);
        }
        // Equal margins have an equally rare table at the other end.
        let reciprocal = (1..=500).fold(1.0, |p, i| p * f64::from(i) / f64::from(i + 500));
        let p = raw.probability(fisher, 500, 0, 500, 500);
        assert!((p / (2.0 * reciprocal) - 1.0).abs() < 1e-11);
        assert_eq!(
            raw.probability(fisher, 1000, 0, 1000, 1000),
            f64::MIN_POSITIVE
        );
    }

    #[test]
    fn lattice_matches_direct_p_values() {
        for method in [
            TestMethod::ChiSquared,
            TestMethod::Fisher,
            TestMethod::GTest,
        ] {
            let lattice = AssociationLattice::build(method, 6, 5);
            for g1 in 0..=6 {
                for g2 in 0..=5 {
                    let direct = compute_p(method, g1, g2, 6, 5);
                    assert_eq!(lattice.p(g1, g2).to_bits(), direct.to_bits());
                }
            }
        }
    }
}
