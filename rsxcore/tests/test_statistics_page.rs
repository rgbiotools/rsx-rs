// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! The worked examples of `docs/orgmode/explanation/statistics.org`.
//!
//! Each test does the arithmetic of one section in the way the page does it, asks the library
//! for the same number, and checks that the page shows it. The library may differ from the
//! arithmetic by a part in 1e10.

// A part in 1e10 leaves room for the last digits of the platform's functions.
#![allow(clippy::disallowed_methods)]

use rsx_core::commands::sexcheck::{self, SexCheckParams};
use rsx_core::stats::{self, BetaPrior, DirectionalModel, PrevalencePrior};
use std::fmt::Write as _;
use std::path::Path;

fn close(ours: f64, by_hand: f64) {
    let scale = if by_hand == 0.0 { 1.0 } else { by_hand.abs() };
    assert!(
        (ours - by_hand).abs() <= 1e-10 * scale,
        "rsx gives {ours}, by hand it is {by_hand}"
    );
}

/// Fail when a section of the page does not contain one of the numbers.
///
/// A crate that was taken out of the repository has no page to compare with.
fn shows(section: &str, numbers: &[&str]) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    if !root.join("rsx-python").is_dir() {
        return;
    }
    let page = std::fs::read_to_string(root.join("docs/orgmode/explanation/statistics.org"))
        .expect("the page about the statistics");
    let heading = format!("\n* {section}\n");
    let start = page
        .find(&heading)
        .unwrap_or_else(|| panic!("the page has no section \"{section}\""));
    let text = &page[start + heading.len()..];
    let text = &text[..text.find("\n* ").unwrap_or(text.len())];
    for number in numbers {
        assert!(
            text.contains(number),
            "section \"{section}\" does not show {number}"
        );
    }
}

fn factorial(n: u32) -> f64 {
    (1..=n).map(f64::from).product()
}

fn choose(n: u32, k: u32) -> f64 {
    factorial(n) / factorial(k) / factorial(n - k)
}

/// Upper tail of the chi-squared distribution with one degree of freedom.
fn tail(chi_squared: f64) -> f64 {
    libm::erfc((chi_squared / 2.0).sqrt())
}

/// Probability of one particular set of `k` carriers among `n` individuals, when every
/// frequency of carriers is equally likely beforehand.
fn evenly(k: u32, n: u32) -> f64 {
    factorial(k) * factorial(n - k) / factorial(n + 1)
}

#[test]
fn one_marker_in_nine_of_ten_males_and_one_of_ten_females() {
    let section = "Is one marker linked to sex?";
    let chi_squared = 20.0 * 70.0 * 70.0 / 10_000.0;
    close(stats::chi_squared_yates(9, 1, 10, 10), chi_squared);
    close(stats::p_association(9, 1, 10, 10), tail(chi_squared));
    close(choose(20, 10), 184_756.0);
    close(stats::fisher_exact(9, 1, 10, 10), 202.0 / 184_756.0);
    let g = 2.0 * 2.0 * (9.0 * (9.0f64 / 5.0).ln() + (1.0f64 / 5.0).ln());
    close(stats::g_test(9, 1, 10, 10), tail(g));
    shows(
        section,
        &[
            &format!("{chi_squared:.1}"),
            &format!("{:.4}", tail(chi_squared)),
            "202 / 184{,}756",
            &format!("{:.4}", 202.0 / 184_756.0),
            &format!("{g:.1}"),
            &format!("{:.5}", tail(g)),
        ],
    );
}

#[test]
fn a_perfect_marker_needs_enough_individuals() {
    // The largest table in which a marker that all of n males and none of n females carry is
    // still below 0.05 after the Bonferroni correction
    let largest = |p: f64| {
        let markers = (0.05 / p).ceil() - 1.0;
        if markers >= 1e9 {
            format!("{:.1} billion", markers / 1e9)
        } else if markers >= 1e6 {
            format!("{:.1} million", markers / 1e6)
        } else if markers >= 1e3 {
            format!("{:.0},{:03.0}", (markers / 1e3).floor(), markers % 1e3)
        } else {
            format!("{markers:.0}")
        }
    };
    for n in [6, 8, 10, 12, 15, 20] {
        let fisher = 2.0 / choose(2 * n, n);
        close(stats::fisher_exact(n, 0, n, n), fisher);
        let row = format!(
            "| {n} | {} | {} |",
            largest(stats::p_association(n, 0, n, n)),
            largest(fisher)
        );
        shows("Is one marker linked to sex?", &[&row]);
    }
}

#[test]
fn perfect_markers_after_the_false_discovery_rate() {
    let section = "Is one marker linked to sex?";
    // How many markers of ten males and no female, among 100,000, get a q-value below 0.05
    let needed = |p: f64| {
        let passes = |perfect: u64| {
            let q = stats::benjamini_hochberg_weighted(&[(p, perfect), (1.0, 100_000 - perfect)]);
            q[0] < 0.05
        };
        let found = (1..1_000).find(|&perfect| passes(perfect)).unwrap();
        // The largest rank decides: M p / i < 0.05
        assert!(100_000.0 * p / (found as f64) < 0.05);
        assert!(found == 1 || 100_000.0 * p / (found as f64 - 1.0) >= 0.05);
        found
    };
    let fisher = stats::fisher_exact(10, 0, 10, 10);
    let gtest = stats::g_test(10, 0, 10, 10);
    shows(
        section,
        &[
            &format!("needs {} of them", needed(fisher)),
            &format!(
                "and {} with the chi-squared test",
                needed(stats::p_association(10, 0, 10, 10))
            ),
            &format!("\\(p = {gtest:.8}\\)"),
            &format!("number is {:.0} times larger", fisher / gtest),
        ],
    );
    // A single perfect marker passes Bonferroni with the G-test only
    assert_eq!(needed(gtest), 1);
    assert!(stats::bonferroni_correct(gtest, 100_000) < 0.05);
    assert!(stats::bonferroni_correct(fisher, 100_000) >= 0.05);
}

#[test]
fn the_same_marker_in_more_than_one_lake() {
    let section = "Does the link hold in every lake?";
    // Common in the lake with many males, rare in the lake with many females: a false hit of
    // the pooled table
    close(stats::chi_squared_yates(37, 13, 50, 50), 21.16);
    let lakes = stats::cochran_mantel_haenszel(&[(36, 9, 40, 10), (1, 4, 10, 40)], true);
    close(lakes.chi2, 0.0);
    close(lakes.p_value, 1.0);

    // Four of five males and one of five females in both lakes
    let variance = 5.0 * 5.0 * 5.0 * 5.0 / (100.0 * 9.0);
    let chi_squared = (3.0f64 - 0.5).powi(2) / (2.0 * variance);
    let shared = stats::cochran_mantel_haenszel(&[(4, 1, 5, 5), (4, 1, 5, 5)], true);
    close(shared.chi2, chi_squared);
    close(shared.p_value, tail(chi_squared));
    close(shared.common_odds_ratio, 16.0);
    close(shared.breslow_day_stat, 0.0);

    // The sexes change places in the second lake
    let turnover = stats::cochran_mantel_haenszel(&[(4, 1, 5, 5), (1, 4, 5, 5)], true);
    let breslow_day = 2.0 * 1.5 * 1.5 / (2.5 / 4.0);
    close(turnover.chi2, 0.0);
    close(turnover.common_odds_ratio, 1.0);
    close(turnover.breslow_day_stat, breslow_day);
    close(turnover.breslow_day_p, tail(breslow_day));
    assert_eq!(turnover.breslow_day_df, 1);

    // No link in the first lake and a complete one in the second. 3 of 4 males and 1 of 4
    // females have the common odds ratio 9, and so have 6 of 8 and 2 of 8
    let uneven = stats::cochran_mantel_haenszel(&[(2, 2, 4, 4), (8, 0, 8, 8)], true);
    let link = (4.0f64 - 0.5).powi(2) / (4.0 / 7.0 + 16.0 / 15.0);
    close(uneven.chi2, link);
    close(uneven.common_odds_ratio, 9.0);
    let correction = 1.0 / (3.0 / 8.0 + 3.0 / 4.0);
    let corrected = 8.0 / 3.0 + 4.0 * 4.0 / 3.0 - correction;
    close(uneven.breslow_day_stat, corrected);
    close(uneven.breslow_day_p, tail(corrected));

    // A marker of all males and no female in both lakes has no finite odds ratio to compare
    let complete = stats::cochran_mantel_haenszel(&[(5, 0, 5, 5), (5, 0, 5, 5)], true);
    assert!(complete.common_odds_ratio.is_infinite());
    assert_eq!((complete.breslow_day_df, complete.breslow_day_p), (0, 1.0));

    shows(
        section,
        &[
            "21.16",
            &format!("{:.7}", stats::p_association(37, 13, 50, 50)),
            &format!("{chi_squared:.1}"),
            &format!("{:.3}", tail(chi_squared)),
            &format!("{breslow_day:.1}"),
            &format!("{:.4}", tail(breslow_day)),
            &format!("{link:.2}"),
            &format!("{:.4}", tail(link)),
            &format!("{correction:.2}"),
            &format!("{corrected:.2}"),
            &format!("{:.4}", tail(corrected)),
        ],
    );
}

#[test]
fn an_exact_test_keeps_its_level_without_a_link() {
    // For every number of carriers, the probability of a table with p < 0.05
    for (males, females) in [(10_u32, 10_u32), (28, 15)] {
        for carriers in 1..males + females {
            let below: f64 = (carriers.saturating_sub(females)..=carriers.min(males))
                .filter(|&x| stats::fisher_exact(x, carriers - x, males, females) < 0.05)
                .map(|x| choose(males, x) * choose(females, carriers - x))
                .sum::<f64>()
                / choose(males + females, carriers);
            assert!(below < 0.05, "{carriers} carriers: {below}");
        }
    }
}

#[test]
fn five_markers_after_correction() {
    let p = [0.001, 0.012, 0.025, 0.028, 0.6];
    // M p / i for the i-th smallest p-value, and then the smallest value from there to the end
    let ratio = [0.005, 0.03, 0.125 / 3.0, 0.035, 0.6];
    let expected = [0.005, 0.03, 0.035, 0.035, 0.6];
    for (i, value) in ratio.iter().enumerate() {
        close(5.0 * p[i] / (i + 1) as f64, *value);
    }
    for (q, value) in stats::benjamini_hochberg(&p).iter().zip(expected) {
        close(*q, value);
    }
    for (p, value) in p.iter().zip([0.005, 0.06, 0.125, 0.14, 1.0]) {
        close(stats::bonferroni_correct(*p, 5), value);
    }
    // Markers with the same counts have the same p-value, so counting them together changes
    // nothing
    let together = stats::benjamini_hochberg_weighted(&[(0.012, 2), (0.6, 1), (0.001, 2)]);
    let apart = stats::benjamini_hochberg(&[0.012, 0.6, 0.001, 0.012, 0.001]);
    close(together[0], apart[0]);
    close(together[1], apart[1]);
    close(together[2], apart[2]);
    shows(
        "Many markers at once",
        &[
            "| 0.001 | 0.005 | 0.005 | 0.005 |",
            "| 0.012 | 0.06 | 0.03 | 0.03 |",
            "| 0.025 | 0.125 | 0.0417 | 0.035 |",
            "| 0.028 | 0.14 | 0.035 | 0.035 |",
            "| 0.6 | 1 | 0.6 | 0.6 |",
        ],
    );
}

#[test]
fn bayes_factor_from_factorials() {
    let section = "How much better do two frequencies fit than one?";
    close(evenly(9, 10), 1.0 / 110.0);
    close(evenly(1, 10), 1.0 / 110.0);
    close(evenly(10, 20) * 3_879_876.0, 1.0);
    let factor = 3_879_876.0 / 12_100.0;
    close(stats::bayes_factor_2x2(9, 1, 10, 10), factor);
    let odds = factor / 999.0;
    let any_difference = evenly(14, 28) * evenly(1, 15) / evenly(15, 43);
    close(stats::bayes_factor_2x2(14, 1, 28, 15), any_difference);
    shows(
        section,
        &[
            "3{,}879{,}876",
            &format!("{factor:.1}"),
            &format!("{:.2}", odds / (1.0 + odds)),
            &format!("{any_difference:.1}"),
        ],
    );
}

/// The model of the page: how many times likelier the counts are under linkage.
fn likelihood_ratio(x: u32, y: u32, males: u32, females: u32) -> f64 {
    let n = (males + females) as i32;
    let agree = (x + females - y) as i32;
    let pattern = |k: i32| 0.9f64.powi(k) * 0.1f64.powi(n - k);
    0.5 * (pattern(agree) + pattern(n - agree)) * 2.0f64.powi(n)
}

fn probability(likelihood_ratio: f64, prior: f64) -> f64 {
    let odds = likelihood_ratio * prior / (1.0 - prior);
    odds / (1.0 + odds)
}

#[test]
fn directional_posterior_from_powers() {
    let section = "How likely is linkage, and to which sex?";
    let nine = likelihood_ratio(9, 1, 10, 10);
    let ten = likelihood_ratio(10, 1, 10, 10);
    close(nine, 0.5 * 0.9f64.powi(18) * 0.01 * 1_048_576.0);
    for (prior, shown) in [(0.001, "0.44"), (0.01, "0.89"), (0.1, "0.99")] {
        let by_hand = probability(nine, prior);
        close(
            stats::posterior_sex_linked(9, 1, 10, 10, prior, 0.9),
            by_hand,
        );
        assert_eq!(format!("{by_hand:.2}"), shown);
    }
    close(
        stats::posterior_sex_linked(10, 1, 10, 10, 0.01, 0.9),
        probability(ten, 0.01),
    );
    shows(
        section,
        &[
            &format!("{nine:.1}"),
            &format!("{:.2}", nine / 99.0),
            &format!("{:.3}", probability(nine, 0.01)),
            &format!("{:.3}", probability(ten, 0.01)),
            "0.44",
            "0.99",
        ],
    );
}

#[test]
fn a_rare_marker_in_unequal_groups() {
    // None of 28 males and 7 of 15 females
    let fixed = DirectionalModel::directional_screening_v1();
    let by_hand = probability(likelihood_ratio(0, 7, 28, 15), 0.01);
    close(
        stats::posterior_sex_linked_with_model(0, 7, 28, 15, &fixed),
        by_hand,
    );
    let mut even = fixed;
    even.posterior.null = PrevalencePrior::Beta(BetaPrior::uniform());
    let linked = 0.5 * (0.9f64.powi(35) * 0.1f64.powi(8) + 0.9f64.powi(8) * 0.1f64.powi(35));
    let under_even = probability(linked / evenly(7, 43), 0.01);
    close(
        stats::posterior_sex_linked_with_model(0, 7, 28, 15, &even),
        under_even,
    );
    shows(
        "How likely is linkage, and to which sex?",
        &[&format!("{by_hand:.2}"), &format!("{under_even:.4}")],
    );
}

/// The kinds of markers of the example: carriers among 4 males, carriers among 4 females, and
/// how many markers have these counts.
const KINDS: [(u32, u32, u32); 3] = [(4, 0, 3), (2, 2, 12), (1, 0, 5)];
const MARKERS: f64 = 20.0;

/// The EM with two parts, as the page writes it. Returns the share after each step.
fn two_parts() -> Vec<f64> {
    let ratios = KINDS.map(|(x, y, _)| likelihood_ratio(x, y, 4, 4));
    let mut shares = vec![0.01];
    loop {
        let before = shares[shares.len() - 1];
        let mut expected = 0.0;
        for ((_, _, count), ratio) in KINDS.iter().zip(ratios) {
            expected += f64::from(*count) * probability(ratio, before);
        }
        let share = expected / MARKERS;
        shares.push(share);
        if (share - before).abs() < 1e-8 {
            return shares;
        }
    }
}

/// The EM with three parts, as the page writes it. Returns the shares after each step, in the
/// order unlinked, group 1, group 2.
fn three_parts() -> Vec<[f64; 3]> {
    let mut steps = vec![[0.99, 0.005, 0.005]];
    loop {
        let before = steps[steps.len() - 1];
        let mut expected = [0.0; 3];
        for (x, y, count) in KINDS {
            let agree = (x + 4 - y) as i32;
            let pattern = |k: i32| 0.9f64.powi(k) * 0.1f64.powi(8 - k);
            let part = [
                before[0] * evenly(x + y, 8),
                before[1] * pattern(agree),
                before[2] * pattern(8 - agree),
            ];
            let total: f64 = part.iter().sum();
            for (sum, part) in expected.iter_mut().zip(part) {
                *sum += f64::from(count) * part / total;
            }
        }
        let bounded = expected.map(|sum| (sum / MARKERS).clamp(1e-9, 1.0 - 2e-9));
        let total: f64 = bounded.iter().sum();
        let shares = bounded.map(|share| share / total);
        steps.push(shares);
        if (shares[1] - before[1]).abs() + (shares[2] - before[2]).abs() < 1e-8 {
            return steps;
        }
    }
}

#[test]
fn em_with_two_parts() {
    let mut counts = Vec::new();
    for (x, y, count) in KINDS {
        counts.extend(vec![(x, y); count as usize]);
    }
    let steps = two_parts();
    let share = steps[steps.len() - 1];

    // One step from the start value, then the end
    let (one_step, _) = stats::empirical_bayes_em(&counts, 4, 4, 0.9, 1);
    assert!((one_step - steps[1]).abs() < 1e-10);
    let (pi, posteriors) = stats::empirical_bayes_em(&counts, 4, 4, 0.9, 100);
    assert!((pi - share).abs() < 1e-10, "rsx {pi}, by hand {share}");
    let linked = probability(likelihood_ratio(4, 0, 4, 4), share);
    close(posteriors[0], linked);

    shows(
        "How large is the linked share?",
        &[
            &format!("{:.2}", likelihood_ratio(4, 0, 4, 4)),
            &format!("{:.4}", likelihood_ratio(2, 2, 4, 4)),
            &format!("{:.4}", likelihood_ratio(1, 0, 4, 4)),
            &format!("{:.4}", probability(likelihood_ratio(4, 0, 4, 4), 0.01)),
            &format!("{:.5}", probability(likelihood_ratio(2, 2, 4, 4), 0.01)),
            &format!("{:.5}", probability(likelihood_ratio(1, 0, 4, 4), 0.01)),
            &format!("{:.4}", steps[1]),
            &format!("{:.4}", steps[2]),
            &format!("{share:.4}"),
            &format!("After {} steps", steps.len() - 1),
        ],
    );
}

#[test]
fn the_share_falls_without_linked_markers_and_the_likelihood_never_does() {
    // Logarithm of the probability of the table, up to a constant
    let likelihood = |counts: &[(u32, u32)], share: f64| -> f64 {
        counts
            .iter()
            .map(|&(x, y)| (share * likelihood_ratio(x, y, 4, 4) + 1.0 - share).ln())
            .sum()
    };
    let mut counts = Vec::new();
    for (x, y, count) in KINDS {
        counts.extend(vec![(x, y); count as usize]);
    }
    for (table, climbs) in [(&counts[..], true), (&counts[3..], false)] {
        let mut before = 0.01;
        for step in 1..=6 {
            let (share, _) = stats::empirical_bayes_em(table, 4, 4, 0.9, step);
            assert_eq!(share > before, climbs, "step {step}: {before} to {share}");
            assert!(likelihood(table, share) >= likelihood(table, before));
            before = share;
        }
    }
    let after = |steps| stats::empirical_bayes_em(&counts[3..], 4, 4, 0.9, steps).0;
    let mean = (12.0 * probability(likelihood_ratio(2, 2, 4, 4), 0.01)
        + 5.0 * probability(likelihood_ratio(1, 0, 4, 4), 0.01))
        / 17.0;
    close(after(1), mean);
    shows(
        "How large is the linked share?",
        &[&format!("{:.5}", after(1)), &format!("{:.6}", after(2))],
    );
}

#[test]
fn em_with_three_parts_and_the_sex_of_each_individual() {
    let folder = tempfile::tempdir().unwrap();
    let path = |name: &str| folder.path().join(name).to_str().unwrap().to_string();
    let mut table = String::from("#Number of markers : 20\nid\tsequence");
    let mut popmap = String::new();
    for i in 0..8 {
        let (sex, number) = if i < 4 { ("M", i + 1) } else { ("F", i - 3) };
        write!(table, "\t{sex}{number}").unwrap();
        writeln!(popmap, "{sex}{number}\t{sex}").unwrap();
    }
    table.push('\n');
    let mut id = 0;
    for (x, y, count) in KINDS {
        for shift in 0..count {
            write!(table, "{id}\tACGT").unwrap();
            for i in 0..8u32 {
                let carriers = if i < 4 { x } else { y };
                let depth = if (i + shift) % 4 < carriers { 10 } else { 0 };
                write!(table, "\t{depth}").unwrap();
            }
            table.push('\n');
            id += 1;
        }
    }
    std::fs::write(path("table.tsv"), table).unwrap();
    std::fs::write(path("popmap.tsv"), popmap).unwrap();

    let summary = sexcheck::run(&SexCheckParams {
        markers_table_path: path("table.tsv"),
        popmap_file_path: path("popmap.tsv"),
        output_file_path: path("sexcheck.tsv"),
        min_depth: 1,
        posterior_threshold: 0.9,
        linked_prevalence: 0.9,
        min_informative_markers: 3,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    let steps = three_parts();
    let [_, males, females] = steps[steps.len() - 1];
    assert!((summary.pi_g1 - males).abs() < 1e-10);
    assert!((summary.pi_g2 - females).abs() < 1e-10);
    assert_eq!(summary.system, "XY");
    assert_eq!((summary.n_g1_markers, summary.n_g2_markers), (3, 0));

    // Each of the three markers makes a carrier (5/6) / (1/6) = 5 times likelier to be a male
    let body = std::fs::read_to_string(path("sexcheck.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = body
        .lines()
        .skip(2)
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 8);
    for row in rows {
        let (hits, log_ratio, posterior) = match row[1] {
            "M" => ("3", 3.0 * 5.0f64.ln(), 125.0 / 126.0),
            _ => ("0", -3.0 * 5.0f64.ln(), 1.0 / 126.0),
        };
        assert_eq!((row[3], row[4], row[5]), ("concordant", hits, "0"));
        // The file has six digits
        assert!((row[6].parse::<f64>().unwrap() - log_ratio).abs() < 1e-5);
        assert!((row[7].parse::<f64>().unwrap() - posterior).abs() < 1e-6);
    }

    let linked = males * 0.9f64.powi(8);
    let unlinked = steps[steps.len() - 1][0] * evenly(4, 8);
    shows(
        "Which sex-determination system do the markers fit?",
        &[
            "1/630",
            "1/72",
            &format!("{:.3}", steps[1][1]),
            &format!("{:.3}", steps[2][1]),
            &format!("{males:.4}"),
            &format!("{:.2}", linked / (linked + unlinked)),
            &format!("After {} steps", steps.len() - 1),
            &format!("{:.2}", 3.0 * 5.0f64.ln()),
            &format!("{:.3}", 125.0 / 126.0),
            &format!("{:.0}", 0.9f64.powi(8) / evenly(4, 8)),
        ],
    );
}

#[test]
fn relatives_count_as_one() {
    // Ten males and ten females that each decide for themselves, against one family of each
    // sex in which all are alike
    let independent = stats::bayes_factor_2x2(10, 0, 10, 10);
    close(independent, 3_879_876.0 / 121.0);
    let alike = stats::bayes_factor_2x2(1, 0, 1, 1);
    close(alike, (0.5 * 0.5) / (1.0 / 6.0));
    shows(
        "When libraries, families and populations differ",
        &[
            &format!(
                "{}{{,}}{:03}",
                independent as u64 / 1000,
                independent as u64 % 1000
            ),
            &format!("= {alike:.1}"),
        ],
    );
}
