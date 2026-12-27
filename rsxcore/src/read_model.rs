// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Library sizes and read model from the tags of a depth table.
//!
//! [`crate::copy_model`] has to know how deep every individual was sequenced and
//! how far its reads scatter. The table itself shows both:
//!
//! - tags that nearly everyone carries give the library sizes,
//! - those among them without another version show how the depth of a place
//!   varies between individuals, and how many reads sequencing errors turn into
//!   other versions,
//! - places with two common versions show how evenly these give reads, how many
//!   reads of a version turn up in individuals without it, and how far the
//!   frequencies of the strata lie apart.
//!
//! All estimates are moments, and every tag or place has the same weight.

use crate::copy_model::ReadModel;
use crate::eft::{Sum2, dot2, sum_of, sum2};
use rgsafemath_core::ln_certified;

/// Shares of the individuals that carry a tag which shows how deep each of them
/// was sequenced. The first share that enough tags reach is used.
pub(crate) const COMMON: [f64; 3] = [0.95, 0.8, 0.5];
/// Fewest of these tags.
pub(crate) const MIN_COMMON_TAGS: usize = 50;
/// Fewest tags or places for an estimate.
const MIN_ESTIMATES: usize = 30;
/// Fewest reads of a tag, averaged over the individuals, for the depth.
const MIN_MEAN_READS: f64 = 5.0;
/// Fewest reads at a place that show the genotype of an individual.
const COVERED: f64 = 20.0;
/// Shares of a version in an individual that has both versions.
const HETEROZYGOUS: (f64, f64) = (0.2, 0.8);
/// Largest share of a version in an individual without it.
const ABSENT: f64 = 0.1;
/// Fewest individuals with both versions at a place.
const MIN_HETEROZYGOTES: usize = 8;
/// Fewest individuals with only the one and with only the other version. Two
/// places with a sequence each have none of them.
const MIN_HOMOZYGOTES: usize = 3;
/// Fewest chromosomes for the frequency of a version in a stratum.
const MIN_CHROMOSOMES: f64 = 6.0;
/// `F_ST` between strata when too few places show it.
const STRATA_FST: f64 = 0.1;

/// Reads of a tag and of the other versions of its sequence, for each individual.
pub(crate) type TagAndOthers<'a> = (&'a [u32], &'a [u32]);

/// Read model with the numbers of tags and places behind it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Estimates {
    pub(crate) model: ReadModel,
    /// Tags behind the spread of the depth, zero for the default value.
    pub(crate) depth_tags: usize,
    /// Places behind the comparison of two versions, zero for default values.
    pub(crate) version_pairs: usize,
    /// `F_ST` between the strata.
    pub(crate) strata_fst: f64,
    /// Places behind this value, zero for the default.
    pub(crate) strata_places: usize,
}

impl Estimates {
    /// The default values.
    pub(crate) fn none() -> Self {
        Estimates {
            model: ReadModel::copies_v1(),
            depth_tags: 0,
            version_pairs: 0,
            strata_fst: STRATA_FST,
            strata_places: 0,
        }
    }

    /// Estimates from tags that nearly everyone carries and that have no other
    /// version (`single`), and from places with two versions (`double`). `strata`
    /// lists the individuals of each stratum.
    pub(crate) fn new(
        single: &[TagAndOthers],
        double: &[TagAndOthers],
        sizes: &[f64],
        strata: &[Vec<usize>],
    ) -> Self {
        let mut estimates = Estimates::none();
        estimates.depth(single, sizes);
        estimates.shares(double);
        estimates.relation(double, strata);
        estimates
    }

    fn depth(&mut self, tags: &[TagAndOthers], sizes: &[f64]) {
        let total_size = sum2(sizes);
        let parts = parts(sizes);
        let mut shapes = Vec::new();
        let (mut own, mut errors) = (0.0, 0.0);
        for (tag, others) in tags {
            let total = sum(tag);
            if total < MIN_MEAN_READS * sizes.len() as f64 {
                continue;
            }
            // Reads of the mean `m` have the variance `m + m^2 / shape`.
            let (mut excess, mut squares) = (Sum2::new(), Sum2::new());
            for ((&reads, size), part) in tag.iter().zip(sizes).zip(&parts) {
                let mean = total * size / total_size;
                let distance = f64::from(reads) - mean;
                excess.add_prod(distance, distance);
                excess.add_prod(-part, mean);
                squares.add_prod(part * mean, mean);
            }
            let (excess, squares) = (excess.value(), squares.value());
            shapes.push(squares / excess.max(1e-3 * squares));
            own += total;
            errors += sum(others);
        }
        if shapes.len() >= MIN_ESTIMATES {
            self.depth_tags = shapes.len();
            self.model.depth_shape = median(shapes);
            self.model.errors_from_tag = (errors / own).clamp(1e-4, 0.5);
        }
    }

    fn shares(&mut self, places: &[TagAndOthers]) {
        let places: Vec<TwoVersions> = places
            .iter()
            .filter_map(|(tag, other)| TwoVersions::new(tag, other))
            .collect();
        if places.len() < MIN_ESTIMATES {
            return;
        }
        let mean = |value: &dyn Fn(&TwoVersions) -> f64| {
            sum_of(places.iter().map(value)) / places.len() as f64
        };
        let spread = mean(&|place| place.spread);
        // The log ratio scatters by the bias and by the reads themselves.
        let bias = mean(&|place| place.log_ratio * place.log_ratio - place.noise(spread));
        let background = mean(&|place| place.background);
        self.version_pairs = places.len();
        self.model.share_spread = spread.clamp(1e-4, 0.5);
        self.model.bias_sd = bias.max(4e-4).sqrt();
        // Individuals without the version have two copies of the other one, and
        // sequencing errors turn some of their reads into it.
        self.model.background = (2.0 * (background - self.model.errors_to_tag)).clamp(1e-4, 0.5);
    }

    /// Hudson's estimator of `F_ST`, with sums over all places and all pairs of
    /// strata.
    fn relation(&mut self, places: &[TagAndOthers], strata: &[Vec<usize>]) {
        let (mut between, mut total) = (Sum2::new(), Sum2::new());
        let mut used = 0;
        for (first, second) in places {
            let genotypes: Vec<Option<u32>> = first
                .iter()
                .zip(*second)
                .map(|(&a, &b)| copies(a.into(), b.into()))
                .collect();
            // Two places with a sequence each show both in every individual.
            let homozygotes = |copies: u32| {
                genotypes
                    .iter()
                    .filter(|&&known| known == Some(copies))
                    .count()
            };
            if homozygotes(0).min(homozygotes(2)) < MIN_HOMOZYGOTES {
                continue;
            }
            // Frequency of the first version, and the chromosomes that show it.
            let frequencies: Vec<(f64, f64)> = strata
                .iter()
                .filter_map(|members| {
                    let known = members.iter().filter_map(|&i| genotypes[i]);
                    let chromosomes = 2.0 * known.clone().count() as f64;
                    (chromosomes >= MIN_CHROMOSOMES)
                        .then(|| (f64::from(known.sum::<u32>()) / chromosomes, chromosomes))
                })
                .collect();
            for (number, (p, n)) in frequencies.iter().enumerate() {
                for (q, m) in &frequencies[..number] {
                    let sampling = p * (1.0 - p) / (n - 1.0) + q * (1.0 - q) / (m - 1.0);
                    between.add_prod(p - q, p - q);
                    between.add(-sampling);
                    total.add_prod(*p, 1.0 - q);
                    total.add_prod(*q, 1.0 - p);
                }
            }
            used += usize::from(frequencies.len() > 1);
        }
        // A place can vary only in strata with too few chromosomes for
        // the comparison. Fixed, identical strata contribute zero to both
        // sums, so they alone cannot identify a distance.
        if used >= MIN_ESTIMATES && total.value() > 0.0 {
            self.strata_places = used;
            self.strata_fst = (between.value() / total.value()).clamp(0.0, 0.9);
        }
    }
}

/// Copies of the first version in an individual with `a` reads of it and `b` of
/// the second one, when they show the genotype.
fn copies(a: f64, b: f64) -> Option<u32> {
    let n = a + b;
    if n < COVERED {
        None
    } else if a > HETEROZYGOUS.0 * n && a < HETEROZYGOUS.1 * n {
        Some(1)
    } else if a.min(b) <= ABSENT * n {
        Some(if a < b { 0 } else { 2 })
    } else {
        None
    }
}

/// A place with two versions that all three genotypes show.
struct TwoVersions {
    /// Reads of the individuals with both versions, their squares, and the share
    /// of the first version among them.
    reads: f64,
    squares: f64,
    share: f64,
    /// Intraclass correlation of these reads.
    spread: f64,
    log_ratio: f64,
    /// Share of the first version among the reads of individuals without it. The
    /// second one can stand for several versions, some of them sequencing errors
    /// of the first, so its reads tell less.
    background: f64,
}

impl TwoVersions {
    fn new(first: &[u32], second: &[u32]) -> Option<Self> {
        let mut both = Vec::new();
        let mut homozygotes = [0; 2];
        let mut covered = 0;
        let (mut absent, mut present) = (0.0, 0.0);
        for (&a, &b) in first.iter().zip(second) {
            let (a, b) = (f64::from(a), f64::from(b));
            let n = a + b;
            if n < COVERED {
                continue;
            }
            covered += 1;
            match copies(a, b) {
                Some(1) => both.push((a, n)),
                Some(0) => {
                    homozygotes[0] += 1;
                    absent += a;
                    present += n;
                }
                Some(_) => homozygotes[1] += 1,
                None => {}
            }
        }
        if 2 * covered < first.len()
            || both.len() < MIN_HETEROZYGOTES
            || homozygotes.iter().any(|&count| count < MIN_HOMOZYGOTES)
        {
            return None;
        }
        let (of_first, all): (Vec<f64>, Vec<f64>) = both.into_iter().unzip();
        let (reads, squares) = (sum2(&all), dot2(&all, &all));
        let share = sum2(&of_first) / reads;
        // `n` reads have the variance `share (1 - share) (n + n (n - 1) spread)`.
        let (mut excess, mut pairs) = (Sum2::new(), Sum2::new());
        for ((a, n), part) in of_first.iter().zip(&all).zip(parts(&all)) {
            let distance = a - n * share;
            excess.add(distance * distance / (share * (1.0 - share)));
            excess.add_prod(-part, *n);
            pairs.add_prod(part * n, n - 1.0);
        }
        Some(TwoVersions {
            reads,
            squares,
            share,
            spread: excess.value() / pairs.value(),
            log_ratio: ln_certified(share / (1.0 - share)),
            background: absent / present,
        })
    }

    /// Variance that the reads give to the log ratio.
    fn noise(&self, spread: f64) -> f64 {
        let reads_together = self.squares / self.reads - 1.0;
        (1.0 + spread.max(0.0) * reads_together) / (self.reads * self.share * (1.0 - self.share))
    }
}

/// Library size of each individual: its reads of a tag relative to the mean of
/// all individuals, averaged over the tags.
pub(crate) fn library_sizes<'a>(
    tags: impl ExactSizeIterator<Item = &'a [u32]>,
    individuals: usize,
) -> Vec<f64> {
    let n_tags = tags.len() as f64;
    let mut sizes = vec![Sum2::new(); individuals];
    for reads in tags {
        let scale = individuals as f64 / (sum(reads) * n_tags);
        for (size, &reads) in sizes.iter_mut().zip(reads) {
            size.add_prod(scale, f64::from(reads));
        }
    }
    sizes.iter().map(Sum2::value).collect()
}

/// Values whose means have the ratio `weights` scatter less around the mean that
/// was fitted to them than around the true one. Returns the part of its variance
/// that each value keeps.
fn parts(weights: &[f64]) -> Vec<f64> {
    let (total, squares) = (sum2(weights), dot2(weights, weights));
    weights
        .iter()
        .map(|weight| 1.0 - 2.0 * weight / total + squares / (total * total))
        .collect()
}

fn sum(reads: &[u32]) -> f64 {
    reads.iter().map(|&reads| u64::from(reads)).sum::<u64>() as f64
}

/// Median of at least one value.
fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let middle = values.len() / 2;
    if values.len() % 2 == 1 {
        values[middle]
    } else {
        0.5 * (values[middle - 1] + values[middle])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::Random;

    const N: usize = 60;

    fn sizes() -> Vec<f64> {
        let raw: Vec<f64> = (0..N).map(|i| 0.4 + 0.3 * (i % 6) as f64).collect();
        let mean = raw.iter().sum::<f64>() / N as f64;
        raw.into_iter().map(|size| size / mean).collect()
    }

    /// Tags with two copies of 20 reads and a shape of 3. Two reads in a hundred
    /// become other versions.
    fn single(random: &mut Random, n: usize) -> Vec<(Vec<u32>, Vec<u32>)> {
        let sizes = sizes();
        (0..n)
            .map(|_| {
                let means: Vec<f64> = sizes
                    .iter()
                    .map(|size| 40.0 * size * random.gamma(3) / 3.0)
                    .collect();
                (
                    means.iter().map(|mean| random.poisson(*mean)).collect(),
                    means
                        .iter()
                        .map(|mean| random.poisson(0.02 * mean))
                        .collect(),
                )
            })
            .collect()
    }

    /// Places with two equally common versions. The share of the first one in
    /// heterozygotes has an intraclass correlation of 1/41 and a log ratio of
    /// `bias` or `-bias`. Individuals without the first version have 0.4 % of its
    /// reads. Two reads of it in a hundred count for the second one.
    fn double(random: &mut Random, n: usize, bias: f64) -> Vec<(Vec<u32>, Vec<u32>)> {
        double_with(random, n, bias, |_, _| 0.5)
    }

    /// The same with the frequency `frequency(place, individual)` of the first
    /// version.
    fn double_with(
        random: &mut Random,
        n: usize,
        bias: f64,
        frequency: impl Fn(usize, usize) -> f64,
    ) -> Vec<(Vec<u32>, Vec<u32>)> {
        let sizes = sizes();
        (0..n)
            .map(|place| {
                let odds = if place % 2 == 0 { bias } else { -bias }.exp();
                sizes
                    .iter()
                    .enumerate()
                    .map(|(i, size)| {
                        let depth = 60.0 * size;
                        let mut carries = || {
                            let below = 1000.0 * frequency(place, i);
                            usize::from((random.below(1000) as f64) < below)
                        };
                        let copies = carries() + carries();
                        let share = match copies {
                            0 => 0.004,
                            1 => {
                                let (a, b) = (random.gamma(20) * odds, random.gamma(20));
                                a / (a + b)
                            }
                            _ => 0.98,
                        };
                        (
                            random.poisson(depth * share),
                            random.poisson(depth * (1.0 - share)),
                        )
                    })
                    .unzip()
            })
            .collect()
    }

    fn borrowed(tags: &[(Vec<u32>, Vec<u32>)]) -> Vec<TagAndOthers<'_>> {
        tags.iter()
            .map(|(tag, other)| (tag.as_slice(), other.as_slice()))
            .collect()
    }

    fn assert_near(value: f64, expected: f64, tolerance: f64, what: &str) {
        assert!(
            (value - expected).abs() < tolerance,
            "{what}: {value}, expected {expected}"
        );
    }

    #[test]
    fn library_sizes_are_relative_reads() {
        let tags = [vec![10, 20, 30, 0], vec![100, 200, 300, 0]];
        let sizes = library_sizes(tags.iter().map(Vec::as_slice), 4);
        for (size, expected) in sizes.iter().zip([2.0 / 3.0, 4.0 / 3.0, 2.0, 0.0]) {
            assert_near(*size, expected, 1e-12, "size");
        }
    }

    #[test]
    fn recovers_the_values_behind_simulated_reads() {
        let mut random = Random::new(1);
        let (single, double) = (single(&mut random, 400), double(&mut random, 400, 0.2));
        let estimates = Estimates::new(&borrowed(&single), &borrowed(&double), &sizes(), &[]);
        assert_eq!(estimates.depth_tags, 400);
        assert!(estimates.version_pairs > 380, "{estimates:?}");
        let model = estimates.model;
        assert_near(model.depth_shape, 3.0, 0.3, "shape");
        assert_near(model.errors_from_tag, 0.02, 0.001, "errors");
        assert_near(model.share_spread, 1.0 / 41.0, 0.003, "spread");
        assert_near(model.bias_sd, 0.2, 0.02, "bias");
        let background = 2.0 * (0.004 - model.errors_to_tag);
        assert_near(model.background, background, 0.001, "background");
        assert_eq!(model.errors_to_tag, ReadModel::copies_v1().errors_to_tag);
        model.validate().unwrap();
    }

    #[test]
    fn reads_without_extra_scatter_give_usable_values() {
        let means: Vec<u32> = sizes().iter().map(|size| (40.0 * size) as u32).collect();
        let nothing = vec![0; N];
        let single = vec![(means.clone(), nothing); 40];
        let estimates = Estimates::new(&borrowed(&single), &[], &sizes(), &[]);
        assert_eq!((estimates.depth_tags, estimates.version_pairs), (40, 0));
        assert!(estimates.model.depth_shape > 100.0);
        estimates.model.validate().unwrap();
    }

    #[test]
    fn few_tags_leave_the_default_values() {
        let mut random = Random::new(2);
        let (single, double) = (single(&mut random, 29), double(&mut random, 29, 0.2));
        let halves = [(0..30).collect(), (30..N).collect()];
        let estimates = Estimates::new(&borrowed(&single), &borrowed(&double), &sizes(), &halves);
        assert_eq!((estimates.depth_tags, estimates.version_pairs), (0, 0));
        assert_eq!(estimates.model, ReadModel::copies_v1());
        assert_eq!((estimates.strata_fst, estimates.strata_places), (0.1, 0));
    }

    #[test]
    fn fixed_comparable_strata_leave_the_default_distance() {
        let places = vec![
            (
                vec![30, 30, 30, 30, 30, 30, 0, 0, 0],
                vec![0, 0, 0, 0, 0, 0, 30, 30, 30]
            );
            MIN_ESTIMATES
        ];
        let strata = [vec![0, 1, 2], vec![3, 4, 5], vec![6, 7], vec![8]];
        let mut estimates = Estimates::none();
        estimates.relation(&borrowed(&places), &strata);
        assert_eq!(estimates.strata_fst, STRATA_FST);
        assert_eq!(estimates.strata_places, 0);
    }

    #[test]
    fn the_distance_between_strata_is_that_of_their_frequencies() {
        let mut random = Random::new(4);
        let strata: Vec<Vec<usize>> = (0..3)
            .map(|stratum| (0..N).filter(|i| i % 3 == stratum).collect())
            .collect();
        // Frequencies 0.5 - d, 0.5 and 0.5 + d have squared differences of 2 d^2 on
        // average, and chromosomes of two strata differ with a probability of
        // 1/2 + 2 d^2 / 3 on average.
        for (d, expected) in [(0.0, 0.0), (0.1, 0.0395), (0.3, 0.3214)] {
            let places = double_with(&mut random, 400, 0.0, |place, i| {
                0.5 + d * (((place + i) % 3) as f64 - 1.0)
            });
            let mut estimates = Estimates::none();
            estimates.relation(&borrowed(&places), &strata);
            assert!(estimates.strata_places > 390, "{estimates:?}");
            assert_near(estimates.strata_fst, expected, 0.01, "F_ST");
            // One stratum has no distance to others.
            let mut alone = Estimates::none();
            alone.relation(&borrowed(&places), &[(0..N).collect()]);
            assert_eq!((alone.strata_fst, alone.strata_places), (0.1, 0));
        }
    }

    #[test]
    fn two_places_with_one_version_each_are_no_place_with_two_versions() {
        let mut random = Random::new(3);
        let two_places: (Vec<u32>, Vec<u32>) = (0..N)
            .map(|_| (random.poisson(30.0), random.poisson(30.0)))
            .unzip();
        assert!(TwoVersions::new(&two_places.0, &two_places.1).is_none());
        let place = double(&mut random, 1, 0.0).remove(0);
        assert!(TwoVersions::new(&place.0, &place.1).is_some());
    }

    #[test]
    fn values_of_equal_weight_keep_all_but_one_degree_of_freedom() {
        let kept: f64 = parts(&[2.0; 5]).iter().sum();
        assert_near(kept, 4.0, 1e-12, "equal weights");
        // The first value fixes the mean, the second one scatters around it.
        for (part, expected) in parts(&[3.0, 1.0]).iter().zip([0.125, 1.125]) {
            assert_near(*part, expected, 1e-12, "unequal weights");
        }
    }

    #[test]
    fn median_of_odd_and_even_numbers() {
        assert_eq!(median(vec![3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(vec![4.0, 1.0, 2.0, 3.0]), 2.5);
    }
}
