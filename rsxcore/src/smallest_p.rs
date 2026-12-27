// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! What a comparison of two groups can find at best.
//!
//! The strongest table that two groups allow is the complete separation: a marker in every
//! individual of one group and in none of the other. Its p-value depends on the group sizes only.
//! When it does not pass the corrected limit, no marker passes, and an empty result says nothing
//! about the species.
//!
//! For groups of `n1` and `n2` individuals, `n = n1 + n2` together, no other table has a smaller
//! p-value, whether the groups are equal or not:
//!
//! - **Fisher.** A table with all `n1` of one group and `k` of the other has the probability
//!   `C(n1 + k, k) / C(n, n1)`, which is smallest for `k = 0`. The two-sided p-value adds the tables
//!   that are as rare. For unequal groups there is none, and the p-value is `1 / C(n, n1)`. For equal
//!   groups the opposite separation is as rare, and the p-value is `2 / C(n, n1)`.
//! - **Yates.** With `m` carriers the largest difference comes from a table that fills or empties
//!   one group, and chi-squared of such a table grows until the other group is empty or full.
//! - **G-test.** G is `2 n` times the information that the marker has about the group. It cannot be
//!   more than all of it, `2 (n ln n - n1 ln n1 - n2 ln n2)`, which is the value of the complete
//!   separation.
//!
//! In each test the p-value does not grow when a group gets larger, so a number of animals that is
//! enough for both groups stays enough when one group has more.

use crate::stats::Cg;
use crate::test_method::{CorrectionMethod, TestMethod, compute_p};

/// Largest group size that [`animals_needed`] tries. The corrected tests
/// reach their compatibility floor with fewer than 50 in each group.
const MOST_ANIMALS: u32 = 100;

/// The smallest p-value that `method` gives for any marker in groups of `n1` and `n2` individuals.
///
/// The two complete separations have the same p-value. They can differ in the last bit because
/// their terms are added in another order, so the smaller one counts.
///
/// ```
/// use rsx_core::{smallest_p::smallest_p, test_method::TestMethod};
/// // One table out of the C(20, 9) = 167960 ways to choose the 9 females
/// let p = smallest_p(TestMethod::Fisher, 11, 9);
/// assert!((p * 167960.0 - 1.0).abs() < 1e-9);
/// ```
pub fn smallest_p(method: TestMethod, n1: u32, n2: u32) -> f64 {
    compute_p(method, n1, 0, n1, n2).min(compute_p(method, 0, n2, n1, n2))
}

/// The largest number of tests among which a complete separation passes Bonferroni at `level`.
///
/// Zero when it does not pass as the only test.
pub fn most_tests(method: TestMethod, n1: u32, n2: u32, level: f64) -> u64 {
    let p = smallest_p(method, n1, n2);
    // The quotient is right to one unit, and the comparison of the commands decides about that one
    let near = (level / p) as u64;
    [near.saturating_add(1), near]
        .into_iter()
        .find(|&tests| p < level / tests as f64)
        .unwrap_or(near.saturating_sub(1))
}

/// Individuals that each group needs, so that a complete separation passes Bonferroni at `level`
/// among `n_tests` markers.
///
/// `None` when no size is enough at the compatibility floor of 1e-16.
pub fn animals_needed(method: TestMethod, n_tests: u64, level: f64) -> Option<u32> {
    let limit = level / n_tests.max(1) as f64;
    (1..=MOST_ANIMALS).find(|&n| smallest_p(method, n, n) < limit)
}

/// Complete separations that a table of `n_tests` markers needs before one of them passes the
/// false discovery rate `level` of Benjamini and Hochberg.
///
/// No marker has a smaller p-value, so fewer than this number of markers never pass, whatever
/// their tables are. `None` when even a table of nothing but complete separations gives no hit.
pub fn separations_needed(
    method: TestMethod,
    n1: u32,
    n2: u32,
    n_tests: u64,
    level: f64,
) -> Option<u64> {
    let expected = smallest_p(method, n1, n2) * n_tests as f64;
    let near = ((expected / level) as u64).max(1);
    (near..=near.saturating_add(2)).find(|&k| k <= n_tests && expected / (k as f64) < level)
}

/// One comparison of two groups, as a command runs it.
pub(crate) struct Comparison<'a> {
    /// Names of the groups.
    pub groups: [&'a str; 2],
    /// Individuals of each group in the population map.
    pub totals: [u32; 2],
    /// The association test.
    pub method: TestMethod,
    /// The correction for many tests.
    pub correction: CorrectionMethod,
    /// P-value cutoff before correction.
    pub level: f64,
    /// Markers tested.
    pub n_markers: u64,
}

impl Comparison<'_> {
    fn minimum(&self, n1: u32, n2: u32) -> f64 {
        let p = |a, b| self.correction.probability(self.method, a, b, n1, n2);
        p(n1, 0).min(p(0, n2))
    }
    /// The value of the field `smallest_p` in the first line of a result.
    pub fn smallest_p(&self) -> Cg {
        Cg(self.minimum(self.totals[0], self.totals[1]))
    }

    /// Print [`Self::warning`], if there is one, in the name of `command`.
    pub fn warn(&self, command: &str) {
        if let Some(warning) = self.warning() {
            eprintln!("warning: {command}: {warning}");
        }
    }

    /// What to tell when a perfect marker does not pass the corrected limit.
    fn warning(&self) -> Option<String> {
        let n_tests = match self.correction {
            CorrectionMethod::None => 1,
            CorrectionMethod::Bonferroni | CorrectionMethod::Fdr => self.n_markers,
        };
        let [n1, n2] = self.totals;
        let p = self.minimum(n1, n2);
        let limit = self.level / n_tests as f64;
        if self.n_markers == 0 || p < limit {
            return None;
        }

        let tested = match self.n_markers {
            1 => "1 marker was tested".into(),
            n => format!("{n} markers were tested"),
        };
        let [g1, g2] = self.groups;
        let test = match self.method {
            TestMethod::ChiSquared => "the chi-squared test with Yates' correction",
            TestMethod::Fisher => "Fisher's exact test",
            TestMethod::GTest => "the G-test",
        };
        let corrected = match n_tests {
            1 => String::new(),
            _ => format!(" ({} divided by {n_tests} markers)", Cg(self.level)),
        };
        // Under FDR the limit rises with the number of good markers, so together they can pass
        let together = match self.correction {
            CorrectionMethod::Fdr => separations_needed(self.method, n1, n2, n_tests, self.level),
            CorrectionMethod::Bonferroni | CorrectionMethod::None => None,
        };
        let (marker, consequence) = match together {
            Some(k) => (
                "one marker alone",
                format!("Nothing passes unless {k} markers are as good as that"),
            ),
            None => ("a marker", "No marker can pass".into()),
        };
        let needed = match self.correction {
            CorrectionMethod::None => (1..=1024).find(|&n| self.minimum(n, n) < self.level),
            _ => animals_needed(self.method, n_tests, self.level),
        };
        let remedy = match needed {
            Some(n) => format!("One perfect marker passes with at least {n} {g1} and {n} {g2}"),
            None if matches!(self.correction, CorrectionMethod::None) => {
                "Even 1024 animals per group cannot reach this level".into()
            }
            None => "No number of animals is enough, because p-values stop at 1e-16".into(),
        };
        Some(format!(
            "{tested} in {n1} {g1} and {n2} {g2}. A perfect marker, in all of one group and none of the other, reaches p = {} in {test}, but {marker} passes only below {}{corrected}. {consequence}, so finding none does not mean that the species has no sex chromosome. {remedy}",
            Cg(p),
            Cg(limit),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::benjamini_hochberg_weighted;

    const METHODS: [TestMethod; 3] = [
        TestMethod::ChiSquared,
        TestMethod::Fisher,
        TestMethod::GTest,
    ];

    fn close(value: f64, expected: f64) -> bool {
        (value - expected).abs() <= 1e-12 * expected
    }

    fn choose(n: u32, k: u32) -> f64 {
        (1..=k).fold(1.0, |c, i| c * f64::from(n - k + i) / f64::from(i))
    }

    #[test]
    fn no_table_has_a_smaller_p_than_the_complete_separation() {
        for method in METHODS {
            for (n1, n2) in (1..=15).flat_map(|n1| (1..=15).map(move |n2| (n1, n2))) {
                let least = smallest_p(method, n1, n2);
                for (g1, g2) in (0..=n1).flat_map(|g1| (0..=n2).map(move |g2| (g1, g2))) {
                    let p = compute_p(method, g1, g2, n1, n2);
                    let table = format!("{method:?}: {g1} of {n1}, {g2} of {n2}: {p} < {least}");
                    assert!(p >= least || close(p, least), "{table}");
                }
            }
        }
    }

    #[test]
    fn unequal_groups_far_apart_keep_the_complete_separation() {
        for method in METHODS {
            for (n1, n2) in [(1, 60), (2, 45), (3, 200), (60, 4), (35, 12)] {
                let least = smallest_p(method, n1, n2);
                let smaller = (0..=n1)
                    .flat_map(|g1| (0..=n2).map(move |g2| compute_p(method, g1, g2, n1, n2)))
                    .find(|&p| p < least && !close(p, least));
                assert_eq!(smaller, None, "{method:?} {n1} {n2} {least}");
            }
        }
    }

    #[test]
    fn fisher_is_one_table_for_unequal_groups_and_two_for_equal_ones() {
        // With 11 carriers among 11 and 9 the opposite table, 2 and 9, has the probability
        // C(11, 2) / C(20, 9). That is more, so the two-sided value has one table only
        let p = smallest_p(TestMethod::Fisher, 11, 9);
        assert!((p * 167_960.0 - 1.0).abs() < 1e-9, "{p}");
        for (n1, n2) in (1..=15).flat_map(|n1| (1..=15).map(move |n2| (n1, n2))) {
            let tables = if n1 == n2 { 2.0 } else { 1.0 };
            let p = smallest_p(TestMethod::Fisher, n1, n2);
            let expected = tables / choose(n1 + n2, n1);
            assert!((p / expected - 1.0).abs() < 1e-9, "{n1} {n2} {p}");
        }
    }

    #[test]
    fn yates_and_g_have_the_value_of_their_formulas() {
        let yates = smallest_p(TestMethod::ChiSquared, 11, 9);
        assert_eq!(format!("{yates:.2e}"), "5.81e-5");
        // G is 2 (20 ln 20 - 11 ln 11 - 9 ln 9) = 27.526
        let g = smallest_p(TestMethod::GTest, 11, 9);
        assert_eq!(format!("{g:.2e}"), "1.55e-7");
    }

    #[test]
    fn a_larger_group_never_has_a_larger_smallest_p() {
        for method in METHODS {
            for (n1, n2) in (1..=40).flat_map(|n1| (1..=40).map(move |n2| (n1, n2))) {
                let least = smallest_p(method, n1, n2);
                for next in [
                    smallest_p(method, n1 + 1, n2),
                    smallest_p(method, n1, n2 + 1),
                ] {
                    let sizes = format!("{method:?} {n1} {n2}: {next} > {least}");
                    assert!(next <= least * (1.0 + 1e-9), "{sizes}");
                }
            }
        }
    }

    #[test]
    fn the_number_of_tests_is_the_last_one_that_passes() {
        for method in METHODS {
            for (n1, n2) in (1..=30).flat_map(|n1| (1..=30).map(move |n2| (n1, n2))) {
                let p = smallest_p(method, n1, n2);
                let most = most_tests(method, n1, n2, 0.05);
                assert!(most == 0 || p < 0.05 / most as f64, "{method:?} {n1} {n2}");
                assert!(p >= 0.05 / (most + 1) as f64, "{method:?} {n1} {n2} {most}");
            }
        }
        assert_eq!(most_tests(TestMethod::ChiSquared, 11, 9, 0.05), 860);
        // 0.05 C(20, 9) is 8398, where a p-value equal to the limit does not pass. The logarithms
        // behind the p-value decide about that last test
        assert!([8397, 8398].contains(&most_tests(TestMethod::Fisher, 11, 9, 0.05)));
        assert_eq!(most_tests(TestMethod::Fisher, 3, 3, 0.05), 0);
        assert!(most_tests(TestMethod::ChiSquared, 90, 90, 1.0) > 9_999_999_999_999_990);
    }

    #[test]
    fn animals_needed_is_the_first_size_that_passes() {
        for method in METHODS {
            for n_tests in [1, 100, 311_313, 10_000_000] {
                let n = animals_needed(method, n_tests, 0.05).unwrap();
                let limit = 0.05 / n_tests as f64;
                assert!(smallest_p(method, n, n) < limit, "{method:?} {n_tests}");
                assert!(smallest_p(method, n - 1, n - 1) >= limit, "{method:?}");
                assert!(most_tests(method, n, n, 0.05) >= n_tests);
            }
            assert_eq!(smallest_p(method, 50, 50), 1e-16);
            assert_eq!(animals_needed(method, 1, 1e-16), None);
        }
    }

    /// The numbers of the manual: animals of each sex for a number of markers at 0.05.
    #[test]
    fn the_table_of_the_manual_holds() {
        for (n_tests, yates, fisher, g) in [
            (1_000, 11, 9, 6),
            (10_000, 13, 11, 8),
            (50_000, 14, 12, 9),
            (100_000, 15, 13, 10),
            (311_313, 16, 14, 10),
            (1_000_000, 17, 14, 11),
            (3_000_000, 18, 15, 12),
            (10_000_000, 20, 16, 13),
        ] {
            let needed = METHODS.map(|method| animals_needed(method, n_tests, 0.05).unwrap());
            assert_eq!(needed, [yates, fisher, g], "{n_tests}");
            // Fisher's test gives the same p-value with one animal less in one group
            let one_less = smallest_p(TestMethod::Fisher, fisher, fisher - 1);
            assert!(one_less < 0.05 / n_tests as f64, "{n_tests} {one_less}");
        }
        // A marker that one male of each number does not show
        let one_missing = |n: u32| compute_p(TestMethod::ChiSquared, n - 1, 0, n, n);
        assert_eq!(format!("{:.1e}", one_missing(16)), "7.1e-7");
        let needed = (2..50).find(|&n| one_missing(n) < 0.05 / 311_313.0);
        assert_eq!(needed, Some(18));
    }

    #[test]
    fn fewer_separations_than_needed_give_no_hit_under_fdr() {
        assert_eq!(
            separations_needed(TestMethod::Fisher, 11, 9, 311_313, 0.05),
            Some(38)
        );
        assert_eq!(
            separations_needed(TestMethod::Fisher, 3, 3, 311_313, 0.05),
            None
        );
        for method in METHODS {
            for (n1, n2, n_tests) in [(11, 9, 311_313), (8, 8, 5_000), (6, 13, 90), (25, 25, 10)] {
                let p = smallest_p(method, n1, n2);
                let needed = separations_needed(method, n1, n2, n_tests, 0.05).unwrap();
                let q = |k: u64| benjamini_hochberg_weighted(&[(p, k), (1.0, n_tests - k)])[0];
                assert!(q(needed) < 0.05, "{method:?} {n1} {n2} {needed}");
                assert!(needed == 1 || q(needed - 1) >= 0.05, "{method:?} {needed}");
            }
        }
    }

    fn frogs(correction: CorrectionMethod, method: TestMethod) -> Comparison<'static> {
        Comparison {
            groups: ["males", "females"],
            totals: [11, 9],
            method,
            correction,
            level: 0.05,
            n_markers: 311_313,
        }
    }

    #[test]
    fn the_warning_names_markers_p_and_animals() {
        let warning = frogs(CorrectionMethod::Bonferroni, TestMethod::Fisher)
            .warning()
            .unwrap();
        for part in [
            "311313 markers were tested in 11 males and 9 females",
            "reaches p = 5.9538e-06 in Fisher's exact test",
            "only below 1.6061e-07 (0.05 divided by 311313 markers)",
            "No marker can pass",
            "at least 14 males and 14 females",
        ] {
            assert!(warning.contains(part), "{part}: {warning}");
        }
        let warning = frogs(CorrectionMethod::Fdr, TestMethod::Fisher)
            .warning()
            .unwrap();
        assert!(
            warning.contains("unless 38 markers are as good"),
            "{warning}"
        );
    }

    #[test]
    fn there_is_no_warning_when_a_perfect_marker_passes() {
        let quiet = |comparison: Comparison| assert_eq!(comparison.warning(), None);
        quiet(frogs(CorrectionMethod::None, TestMethod::ChiSquared));
        quiet(Comparison {
            totals: [16, 16],
            ..frogs(CorrectionMethod::Bonferroni, TestMethod::ChiSquared)
        });
        quiet(Comparison {
            n_markers: 0,
            ..frogs(CorrectionMethod::Bonferroni, TestMethod::ChiSquared)
        });
        // Without correction the limit is the level itself, which three and three do not reach
        let warning = Comparison {
            totals: [3, 3],
            n_markers: 1,
            ..frogs(CorrectionMethod::None, TestMethod::Fisher)
        }
        .warning()
        .unwrap();
        for part in ["1 marker was tested in 3", "only below 0.05. No marker"] {
            assert!(warning.contains(part), "{part}: {warning}");
        }
    }
}
