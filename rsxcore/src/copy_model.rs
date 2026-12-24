// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Copy model: which versions of a sequence the two sex chromosomes carry.
//!
//! A marker of a depth table is one exact sequence. A place in the genome with
//! two versions therefore gives two markers, and a marker that is more common
//! in one sex can be
//!
//! - sequence at a place where the other sex chromosome gives no tag,
//! - the version that the Y (or W) has of a sequence that the X (or Z) has too,
//! - a version that some X (or Z) carry as well.
//!
//! Counts of carriers do not tell these apart. The reads of the *other*
//! versions of the same sequence do, because they show what the chromosomes
//! without the tag carry.
//!
//! # Model
//!
//! At the place of the marker a chromosome carries `T` (the tag), `O` (another
//! version that gives reads) or `N` (nothing that gives reads: no cut site at
//! the right distance, or no sequence). X chromosomes carry them at the
//! frequencies `x = (xT, xO, xN)` and Y chromosomes at `y`, with separate
//! values in every stratum. The homogametic sex draws two alleles from `x`, the
//! heterogametic sex one from `x` and one from `y`. Every individual may carry
//! `m` further copies of the other versions elsewhere in the genome.
//!
//! The reads at the place are negative binomial with a mean proportional to the
//! library size and the number of copies. The share of the tag among them is
//! beta-binomial, around a value that depends on the copies and on a bias of the
//! place: one version can give more reads than another. The reported sex of an
//! individual is wrong with a given probability, so each individual is a mixture
//! of the two karyotypes.
//!
//! # Evaluation
//!
//! Everything is a deterministic sum. Frequencies have the prior
//! `Beta(1/2, 1/2)` and are integrated with its Gauss nodes. Depth and bias are
//! integrated on a lattice whose spacing follows their posterior spread. A
//! coarse table of frequencies finds the nodes of that lattice that matter, a
//! fine one evaluates them.

use std::f64::consts::{LN_2, PI};
use std::ops::Range;

/// Genotypes at the place of the marker: `TT`, `TO`, `TN`, `OO`, `ON`, `NN`.
const GENOTYPES: usize = 6;
/// Copies of the tag in each genotype.
const TAG_COPIES: [f64; GENOTYPES] = [2.0, 1.0, 1.0, 0.0, 0.0, 0.0];
/// Copies of the other versions in each genotype.
const OTHER_COPIES: [f64; GENOTYPES] = [0.0, 1.0, 0.0, 2.0, 1.0, 0.0];

/// Smallest relative probability of the reads of one individual. It keeps a
/// single individual from ruling a hypothesis out completely, and products of
/// four such factors stay normal numbers.
const FLOOR: f64 = 1e-60;
/// Individuals multiplied between two rescalings of a product.
const RESCALE_EVERY: usize = 4;
/// Spacing of the lattice in posterior standard deviations.
const LATTICE_SPACING: f64 = 1.5;
/// Distribution of the bias between places: a share of the places, and their
/// standard deviation in units of [`ReadModel::bias_sd`]. Both versions give
/// nearly the same number of reads in most places, and one of them gives far
/// more in a few. The shape is that of 3701 places with two versions in a
/// double-digest RAD-seq table; together the parts have the variance 0.96.
const BIAS_PARTS: [(f64, f64); 2] = [(0.9, 0.25), (0.1, 3.0)];
/// Range of the bias on either side of zero, in standard deviations of the wide
/// part.
const BIAS_RANGE: f64 = 3.5;
/// Number of nodes from the middle after which the spacing of the bias has gone
/// half the way from that of the narrow part to that of the wide one.
const BIAS_TURN: f64 = 8.0;
/// Finest resolution of the bias.
const BIAS_RESOLUTION: f64 = 0.0125;
/// Nodes by which the coarse table may misjudge the weight of a lattice node,
/// in units of the log posterior.
const COARSE_MARGIN: f64 = 3.0;

/// How reads arise from copies of a sequence.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReadModel {
    /// Shape of the gamma distribution of the depth of one place between
    /// individuals of the same library size.
    pub depth_shape: f64,
    /// Spread of the share of one version in heterozygotes, as the intraclass
    /// correlation of its reads.
    pub share_spread: f64,
    /// Standard deviation of the log ratio at which two versions give reads,
    /// between places.
    pub bias_sd: f64,
    /// Reads of a version in an individual without it, in units of one copy.
    pub background: f64,
    /// Share of the reads of another version that sequencing errors turn into
    /// the tag.
    pub errors_to_tag: f64,
    /// Share of the reads of the tag that sequencing errors turn into other
    /// versions. It is large in tables that keep tags with single reads.
    pub errors_from_tag: f64,
}

impl ReadModel {
    /// Values of a double-digest RAD-seq table of 169 diploid individuals.
    ///
    /// They apply when a table has too few places with two versions for an
    /// estimate of its own.
    pub const fn copies_v1() -> Self {
        ReadModel {
            depth_shape: 3.0,
            share_spread: 0.01,
            bias_sd: 0.14,
            background: 0.0035,
            errors_to_tag: 3e-4,
            errors_from_tag: 0.0065,
        }
    }

    /// Check that every value is usable.
    pub fn validate(&self) -> Result<(), String> {
        for (name, value, upper) in [
            ("depth_shape", self.depth_shape, 1e6),
            ("share_spread", self.share_spread, 1.0),
            ("bias_sd", self.bias_sd, 10.0),
            ("background", self.background, 1.0),
            ("errors_to_tag", self.errors_to_tag, 1.0),
            ("errors_from_tag", self.errors_from_tag, 1.0),
        ] {
            if !(value > 0.0 && value < upper) {
                return Err(format!(
                    "read model: {name} must lie between 0 and {upper}, got {value}"
                ));
            }
        }
        Ok(())
    }

    /// Log density of the bias.
    fn log_bias(&self, bias: f64) -> f64 {
        BIAS_PARTS
            .iter()
            .map(|&(share, width)| {
                let sd = width * self.bias_sd;
                (share / (sd * (2.0 * PI).sqrt())).ln() - 0.5 * (bias / sd).powi(2)
            })
            .fold(f64::NEG_INFINITY, log_add)
    }

    /// Nodes for a sum over the bias when the reads of a place tell it with the
    /// standard deviation `resolution`: the bias and the log of its weight.
    ///
    /// The spacing follows the narrow part of the distribution near zero and the
    /// wide part outside, in a smooth way, so that the sum stays as exact as one
    /// over even steps.
    fn bias_nodes(&self, resolution: f64) -> Vec<(f64, f64)> {
        let [narrow, wide] = BIAS_PARTS.map(|(_, width)| {
            let precision = (width * self.bias_sd).powi(-2) + resolution.powi(-2);
            LATTICE_SPACING / precision.sqrt()
        });
        let bias =
            |step: f64| wide * step - (wide - narrow) * BIAS_TURN * (step / BIAS_TURN).atan();
        let spacing =
            |step: f64| narrow + (wide - narrow) * step * step / (step * step + BIAS_TURN.powi(2));
        let end = BIAS_RANGE * BIAS_PARTS[1].1 * self.bias_sd;
        let last = (1..)
            .find(|&step| bias(f64::from(step)) >= end)
            .unwrap_or(1);
        (-last..=last)
            .map(|step| {
                let step = f64::from(step);
                (bias(step), self.log_bias(bias(step)) + spacing(step).ln())
            })
            .collect()
    }
}

/// Prior probabilities of the copy model.
#[derive(Debug, Clone, PartialEq)]
pub struct CopyPriors {
    /// Probability that a marker is linked to sex.
    pub linked: f64,
    /// Probability that the sequence has a single place in the genome.
    pub single_place: f64,
    /// Numbers of further copies that share the remaining probability.
    pub further_copies: Vec<u32>,
}

impl CopyPriors {
    /// One marker in a hundred linked, two sequences in three with one place.
    pub fn copies_v1() -> Self {
        CopyPriors {
            linked: 0.01,
            single_place: 2.0 / 3.0,
            further_copies: vec![2, 4, 8, 16, 32, 64, 128, 256],
        }
    }

    /// Check that every value is usable.
    pub fn validate(&self) -> Result<(), String> {
        if !(self.linked > 0.0 && self.linked < 1.0) {
            return Err(format!(
                "copy model: the prior of linkage must lie between 0 and 1, got {}",
                self.linked
            ));
        }
        if !(self.single_place > 0.0 && self.single_place <= 1.0) {
            return Err(format!(
                "copy model: the prior of a single place must lie between 0 and 1, got {}",
                self.single_place
            ));
        }
        if self.further_copies.contains(&0) {
            return Err("copy model: the numbers of further copies must be positive".to_string());
        }
        Ok(())
    }

    /// Numbers of further copies with their log prior.
    fn places(&self) -> Vec<(u32, f64)> {
        if self.further_copies.is_empty() {
            return vec![(0, 0.0)];
        }
        let each = (1.0 - self.single_place) / self.further_copies.len() as f64;
        let mut places = vec![(0, self.single_place.ln())];
        if each > 0.0 {
            places.extend(self.further_copies.iter().map(|&m| (m, each.ln())));
        }
        places
    }
}

/// Individuals whose reads are compared.
#[derive(Debug, Clone)]
pub struct Cohort {
    /// Library size of each individual, relative to the others.
    pub library_size: Vec<f64>,
    /// Probability that each individual has the two different sex chromosomes.
    pub heterogametic: Vec<f64>,
    /// Individuals of each stratum. Frequencies may differ between strata.
    pub strata: Vec<Vec<usize>>,
}

/// Fineness of the sums.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Integration {
    /// Nodes for the frequency of the tag on one kind of chromosome.
    pub frequency_nodes: usize,
    /// Nodes for the share of silent chromosomes among those without the tag.
    pub silent_nodes: usize,
    /// Nodes of depth and bias are left out when their log weight lies this
    /// far below the best one. Infinity sums the complete lattice.
    pub window: f64,
}

impl Integration {
    /// Fineness that resolves the frequencies in a stratum of `individuals`.
    pub fn for_stratum_of(individuals: usize) -> Self {
        let nodes = (2.25 * (individuals as f64).sqrt()).ceil() as usize;
        Integration {
            frequency_nodes: nodes.clamp(9, 65),
            silent_nodes: 9,
            window: 12.0,
        }
    }
}

/// Kind of a marker.
///
/// `Yw` stands for the chromosome that only the heterogametic sex has (Y or W),
/// `Xz` for the one that both sexes have (X or Z).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum MarkerKind {
    /// Only the Y carries the tag, and the place on the X gives no tag at all.
    YwOnly,
    /// Only the Y carries the tag, and the X has another version.
    YwVersion,
    /// Only the Y carries the tag, a version of a sequence with further copies
    /// elsewhere in the genome.
    YwRepeat,
    /// The Y carries the tag, and so do some of the X.
    XzShared,
    /// Every X carries the tag, or no Y does.
    XzLinked,
    /// X and Y carry the tag at the same frequency.
    Unlinked,
}

impl MarkerKind {
    /// Every kind, in the order of [`CopyFit::posterior`].
    pub const ALL: [MarkerKind; 6] = [
        MarkerKind::YwOnly,
        MarkerKind::YwVersion,
        MarkerKind::YwRepeat,
        MarkerKind::XzShared,
        MarkerKind::XzLinked,
        MarkerKind::Unlinked,
    ];

    /// Name in tables.
    pub const fn label(self) -> &'static str {
        match self {
            MarkerKind::YwOnly => "YW-only",
            MarkerKind::YwVersion => "YW-version",
            MarkerKind::YwRepeat => "YW-repeat",
            MarkerKind::XzShared => "XZ-shared",
            MarkerKind::XzLinked => "XZ-linked",
            MarkerKind::Unlinked => "unlinked",
        }
    }
}

/// What the reads say about one marker.
#[derive(Debug, Clone, PartialEq)]
pub struct CopyFit {
    /// Posterior probability of each kind, in the order of [`MarkerKind::ALL`].
    pub posterior: [f64; 6],
    /// Most probable number of further copies elsewhere in the genome.
    pub further_copies: u32,
    /// Posterior probability of any further copies.
    pub p_further_copies: f64,
    /// Share of the X chromosomes with the tag, all strata together.
    pub xz_frequency: f64,
    /// Upper limit of that share with a probability of 95 %.
    pub xz_upper95: f64,
    /// Share of the X chromosomes that give no reads at the place. It cannot be
    /// told when the sequence has further copies elsewhere.
    pub xz_silent: f64,
    /// Share of the Y chromosomes with the tag, all strata together.
    pub yw_frequency: f64,
    /// Lower limit of that share with a probability of 95 %.
    pub yw_lower95: f64,
}

impl CopyFit {
    /// The kind with the highest posterior probability, and that probability.
    pub fn best(&self) -> (MarkerKind, f64) {
        MarkerKind::ALL
            .into_iter()
            .zip(self.posterior)
            .reduce(|best, next| if next.1 > best.1 { next } else { best })
            .unwrap_or((MarkerKind::Unlinked, 0.0))
    }
}

/// Copy model for one cohort. [`CopyModel::fit`] evaluates it for one marker.
pub struct CopyModel {
    reads: ReadModel,
    places: Vec<(u32, f64)>,
    individuals: Vec<Individual>,
    strata: Vec<Range<usize>>,
    coarse: FrequencyTable,
    fine: FrequencyTable,
    window: f64,
}

/// One individual of the cohort, in the order of the strata.
struct Individual {
    column: usize,
    size: f64,
    log_size: f64,
    heterogametic: f64,
}

impl CopyModel {
    /// Prepare the model for a cohort.
    pub fn new(
        reads: ReadModel,
        priors: &CopyPriors,
        cohort: &Cohort,
        integration: Integration,
    ) -> Result<Self, String> {
        reads.validate()?;
        priors.validate()?;
        if integration.frequency_nodes < 2 || integration.silent_nodes < 1 {
            return Err("copy model: too few nodes".to_string());
        }
        if cohort.library_size.len() != cohort.heterogametic.len() {
            return Err("copy model: library sizes and sexes differ in number".to_string());
        }
        let mut individuals = Vec::new();
        let mut strata = Vec::new();
        for stratum in cohort.strata.iter().filter(|stratum| !stratum.is_empty()) {
            let first = individuals.len();
            for &column in stratum {
                let size = cohort.library_size.get(column).copied().unwrap_or(0.0);
                let heterogametic = cohort.heterogametic.get(column).copied().unwrap_or(-1.0);
                if !(size > 0.0 && size.is_finite()) {
                    return Err(format!(
                        "copy model: individual {column} has no library size"
                    ));
                }
                if !(heterogametic > 0.0 && heterogametic < 1.0) {
                    return Err(format!(
                        "copy model: the sex of individual {column} needs a probability between 0 and 1, got {heterogametic}"
                    ));
                }
                individuals.push(Individual {
                    column,
                    size,
                    log_size: size.ln(),
                    heterogametic,
                });
            }
            strata.push(first..individuals.len());
        }
        if individuals.is_empty() {
            return Err("copy model: no individuals to compare".to_string());
        }
        let coarse_nodes = integration
            .frequency_nodes
            .div_ceil(2)
            .max(9.min(integration.frequency_nodes));
        Ok(CopyModel {
            reads,
            places: priors.places(),
            individuals,
            strata,
            coarse: FrequencyTable::new(
                coarse_nodes,
                integration.silent_nodes.min(3),
                priors.linked,
            ),
            fine: FrequencyTable::new(
                integration.frequency_nodes,
                integration.silent_nodes,
                priors.linked,
            ),
            window: integration.window,
        })
    }

    /// Evaluate the model for one marker.
    ///
    /// `tag` holds the reads of the marker and `other` the reads of all other
    /// versions of its sequence, one value for each individual of the cohort's
    /// vectors. Returns `None` when no individual has any reads.
    pub fn fit(&self, tag: &[u32], other: &[u32]) -> Option<CopyFit> {
        let place = PlaceReads::new(self, tag, other)?;
        let lattices: Vec<Lattice> = self
            .places
            .iter()
            .map(|&(copies, log_prior)| Lattice::new(self, &place, copies, log_prior))
            .collect();
        let nodes = self.relevant_nodes(&lattices);

        let mut sums = TableSums::new(&self.fine, self.strata.len());
        let mut relative = vec![[0.0; GENOTYPES]; self.individuals.len()];
        let mut results: Vec<PlaceResult> = lattices
            .iter()
            .map(|_| PlaceResult::new(&self.fine))
            .collect();
        for &(which, node) in &nodes {
            let lattice = &lattices[which];
            let base = lattice.relative_likelihoods(node, &mut relative) + lattice.log_prior;
            self.sum_table(&self.fine, &relative, &mut sums);
            results[which].add(&self.fine, &sums, base);
        }
        Some(self.summarize(&results))
    }

    /// Nodes of depth and bias that carry the posterior, for each number of
    /// further copies.
    fn relevant_nodes(&self, lattices: &[Lattice]) -> Vec<(usize, Node)> {
        if self.window.is_infinite() {
            return lattices
                .iter()
                .enumerate()
                .flat_map(|(which, lattice)| lattice.nodes().map(move |node| (which, node)))
                .collect();
        }
        let mut sums = TableSums::new(&self.coarse, self.strata.len());
        let mut relative = vec![[0.0; GENOTYPES]; self.individuals.len()];
        let mut weigh = |lattice: &Lattice, node: Node| -> f64 {
            let base = lattice.relative_likelihoods(node, &mut relative) + lattice.log_prior;
            self.sum_table(&self.coarse, &relative, &mut sums);
            self.coarse.log_total(&sums, base)
        };

        // The number of copies whose bound is highest comes first, so that the
        // others can be compared with it.
        let mut seeds: Vec<(usize, Vec<(f64, Node)>)> = lattices
            .iter()
            .enumerate()
            .map(|(which, lattice)| (which, lattice.peaks_of_bound()))
            .collect();
        let height = |peaks: &[(f64, Node)]| peaks.first().map_or(f64::NEG_INFINITY, |peak| peak.0);
        seeds.sort_by(|a, b| {
            height(&b.1)
                .total_cmp(&height(&a.1))
                .then_with(|| a.0.cmp(&b.0))
        });

        let mut best = f64::NEG_INFINITY;
        let mut weighed: Vec<(f64, usize, Node)> = Vec::new();
        for (which, peaks) in seeds {
            let lattice = &lattices[which];
            let mut weights: Vec<f64> = vec![f64::NAN; lattice.len()];
            let mut seen: Vec<Node> = Vec::new();
            let mut weight_of = |node: Node, weights: &mut Vec<f64>, seen: &mut Vec<Node>| {
                let slot = &mut weights[lattice.index(node)];
                if slot.is_nan() {
                    *slot = weigh(lattice, node);
                    seen.push(node);
                }
                *slot
            };
            for (bound, seed) in peaks {
                // No node near this peak can reach the window.
                if bound + lattice.log_prior < best - self.window {
                    break;
                }
                if !weights[lattice.index(seed)].is_nan() {
                    continue;
                }
                let mut here = seed;
                let mut height = weight_of(here, &mut weights, &mut seen);
                loop {
                    let mut next = None;
                    for neighbour in lattice.neighbours(here) {
                        let weight = weight_of(neighbour, &mut weights, &mut seen);
                        if weight > height {
                            height = weight;
                            next = Some(neighbour);
                        }
                    }
                    match next {
                        Some(node) => here = node,
                        None => break,
                    }
                }
                best = best.max(height);
            }
            // Grow the region around the peaks until its rim is negligible.
            let mut open = seen.clone();
            while let Some(node) = open.pop() {
                if weights[lattice.index(node)] < best - self.window - COARSE_MARGIN {
                    continue;
                }
                for neighbour in lattice.neighbours(node) {
                    if weights[lattice.index(neighbour)].is_nan() {
                        best = best.max(weight_of(neighbour, &mut weights, &mut seen));
                        open.push(neighbour);
                    }
                }
            }
            weighed.extend(
                seen.into_iter()
                    .map(|node| (weights[lattice.index(node)], which, node)),
            );
        }
        weighed.retain(|&(weight, _, _)| weight >= best - self.window - COARSE_MARGIN);
        weighed
            .into_iter()
            .map(|(_, which, node)| (which, node))
            .collect()
    }

    /// Fill the sums of a frequency table for one node of depth and bias.
    ///
    /// `relative` holds the likelihoods of every individual relative to its
    /// best genotype. Rows of the table are frequencies on X, columns are
    /// frequencies on Y.
    fn sum_table(
        &self,
        table: &FrequencyTable,
        relative: &[[f64; GENOTYPES]],
        sums: &mut TableSums,
    ) {
        sums.reset();
        let n_blocks = table.blocks.len();
        let free = table.free();
        for (x_block, block) in table.blocks.iter().enumerate() {
            for x in block.points.clone() {
                let (tag, other, nothing) = (table.tag[x], table.other[x], table.nothing[x]);
                let is_free = free.contains(&x);
                if is_free {
                    sums.pooled.fill(1.0);
                    sums.pooled_exponents.fill(0);
                }
                for (stratum, members) in self.strata.iter().enumerate() {
                    sums.row.fill(1.0);
                    sums.exponents.fill(0);
                    for (count, i) in members.clone().enumerate() {
                        let [tt, to, tn, oo, on, nn] = relative[i];
                        // One allele from X; the second one is `T`, `O` or `N`.
                        let with_tag = tag * tt + other * to + nothing * tn;
                        let with_other = tag * to + other * oo + nothing * on;
                        let with_nothing = tag * tn + other * on + nothing * nn;
                        let two_x = tag * with_tag + other * with_other + nothing * with_nothing;
                        let p = self.individuals[i].heterogametic;
                        multiply(
                            &mut sums.row,
                            table,
                            [p * with_tag, p * with_other, p * with_nothing],
                            (1.0 - p) * two_x + FLOOR,
                        );
                        if count % RESCALE_EVERY == RESCALE_EVERY - 1 {
                            split_exponents(&mut sums.row, &mut sums.exponents);
                        }
                    }
                    split_exponents(&mut sums.row, &mut sums.exponents);
                    let first = stratum * n_blocks * n_blocks + x_block * n_blocks;
                    for (y_block, columns) in table.blocks.iter().enumerate() {
                        let columns = columns.points.clone();
                        sums.blocks[first + y_block]
                            .add(&sums.row[columns.clone()], &sums.exponents[columns]);
                    }
                    sums.diagonals[stratum * n_blocks + x_block]
                        .add(&sums.row[x..=x], &sums.exponents[x..=x]);
                    if is_free {
                        for (((product, exponent), &value), &added) in sums
                            .pooled
                            .iter_mut()
                            .zip(sums.pooled_exponents.iter_mut())
                            .zip(&sums.row[free.clone()])
                            .zip(&sums.exponents[free.clone()])
                        {
                            *product *= value;
                            *exponent += added;
                        }
                        split_exponents(&mut sums.pooled, &mut sums.pooled_exponents);
                    }
                }
                if is_free {
                    sums.add_pooled_row(x - free.start);
                }
            }
        }
    }

    /// Posterior probabilities and frequencies from the sums over all nodes.
    fn summarize(&self, results: &[PlaceResult]) -> CopyFit {
        let table = &self.fine;
        let total = results
            .iter()
            .flat_map(|result| result.evidence.iter().copied())
            .fold(f64::NEG_INFINITY, log_add);

        let mut posterior = [0.0; 6];
        let mut p_places = vec![0.0; results.len()];
        for ((result, &(copies, _)), p_place) in results.iter().zip(&self.places).zip(&mut p_places)
        {
            for (hypothesis, &evidence) in table.hypotheses.iter().zip(&result.evidence) {
                let p = (evidence - total).exp();
                *p_place += p;
                posterior[table.kind(hypothesis, copies) as usize] += p;
            }
        }
        let mode = p_places
            .iter()
            .enumerate()
            .reduce(|best, next| if next.1 > best.1 { next } else { best })
            .map_or(0, |(which, _)| which);

        // Frequencies as if all strata had the same ones, both free.
        let n_free = table.free().len();
        let mut on_x = vec![0.0; n_free];
        let mut on_y = vec![0.0; n_free];
        for (result, &p_place) in results.iter().zip(&p_places) {
            let sum: f64 = result.on_x.iter().sum();
            if sum > 0.0 {
                for (to, from) in on_x.iter_mut().zip(&result.on_x) {
                    *to += p_place * from / sum;
                }
                for (to, from) in on_y.iter_mut().zip(&result.on_y) {
                    *to += p_place * from / sum;
                }
            }
        }
        let x_points = table.free();
        let mean = |weights: &[f64], values: &[f64]| -> f64 {
            weights
                .iter()
                .zip(&values[x_points.clone()])
                .map(|(weight, value)| weight * value)
                .sum()
        };
        CopyFit {
            posterior,
            further_copies: self.places[mode].0,
            p_further_copies: self
                .places
                .iter()
                .zip(&p_places)
                .filter(|((copies, _), _)| *copies > 0)
                .map(|(_, p)| p)
                .sum(),
            xz_frequency: mean(&on_x, &table.tag),
            xz_upper95: table.frequency_quantile(&on_x, 0.95),
            xz_silent: mean(&on_x, &table.nothing),
            yw_frequency: mean(&on_y, &table.tag),
            yw_lower95: table.frequency_quantile(&on_y, 0.05),
        }
    }
}

/// Reads of one marker and of the other versions of its sequence.
struct PlaceReads {
    tag: Vec<f64>,
    all: Vec<f64>,
    /// Terms of the log likelihood that depend on the reads only.
    constant: Vec<f64>,
    /// Depth of the place per unit of library size: a low and a high value
    /// among the individuals with reads.
    rate: (f64, f64),
    step_depth: f64,
    /// Nodes of the bias with the log of their weight.
    biases: Vec<(f64, f64)>,
}

impl PlaceReads {
    fn new(model: &CopyModel, tag: &[u32], other: &[u32]) -> Option<Self> {
        let shape = model.reads.depth_shape;
        let together = beta_total(model.reads.share_spread);
        let read = |values: &[u32], column: usize| f64::from(*values.get(column).unwrap_or(&0));
        let mut tags = Vec::with_capacity(model.individuals.len());
        let mut all = Vec::with_capacity(model.individuals.len());
        let mut constant = Vec::with_capacity(model.individuals.len());
        let mut rates = Vec::new();
        let mut both = 0usize;
        for individual in &model.individuals {
            let (t, o) = (read(tag, individual.column), read(other, individual.column));
            let n = t + o;
            tags.push(t);
            all.push(n);
            constant.push(
                libm::lgamma(n + shape) - libm::lgamma(shape) + shape * shape.ln()
                    - libm::lgamma(t + 1.0)
                    - libm::lgamma(o + 1.0)
                    + libm::lgamma(together)
                    - libm::lgamma(n + together),
            );
            if n > 0.0 {
                rates.push(n / individual.size);
            }
            both += usize::from(t >= 2.0 && o >= 2.0);
        }
        if rates.is_empty() {
            return None;
        }
        rates.sort_by(f64::total_cmp);
        let quantile = |p: f64| rates[((rates.len() - 1) as f64 * p).round() as usize];
        let mean_rate = rates.iter().sum::<f64>() / rates.len() as f64;
        let mean_reads = all.iter().sum::<f64>() / rates.len() as f64;
        let n_covered = rates.len() as f64;
        let step_depth =
            LATTICE_SPACING * ((1.0 / shape + 1.0 / mean_reads.max(1.0)) / n_covered).sqrt();
        let resolution = ((4.0 / mean_reads.max(1.0) + 4.0 * model.reads.share_spread)
            / both.max(1) as f64)
            .sqrt();
        Some(PlaceReads {
            tag: tags,
            all,
            constant,
            rate: (quantile(0.1).min(mean_rate), quantile(0.9).max(mean_rate)),
            step_depth,
            biases: model.reads.bias_nodes(resolution.max(BIAS_RESOLUTION)),
        })
    }
}

/// Sum of the two parameters of the beta distribution of a share.
fn beta_total(share_spread: f64) -> f64 {
    (1.0 - share_spread) / share_spread
}

/// One node of the lattice: index of the depth and of the bias.
type Node = (usize, usize);

/// Likelihood of the reads for one number of further copies, on a lattice of
/// depth (log reads per copy and unit of library size) and bias.
struct Lattice<'a> {
    model: &'a CopyModel,
    place: &'a PlaceReads,
    log_prior: f64,
    first_depth: f64,
    n_depth: usize,
    biases: Vec<BiasNode>,
}

/// Terms of the likelihood that depend on the bias but not on the depth.
struct BiasNode {
    log_weight: f64,
    /// Copies of both versions in each genotype, and their logarithm.
    copies: [f64; GENOTYPES],
    log_copies: [f64; GENOTYPES],
    /// Log likelihood of the share of the tag, for each individual.
    share: Vec<[f64; GENOTYPES]>,
}

impl<'a> Lattice<'a> {
    fn new(
        model: &'a CopyModel,
        place: &'a PlaceReads,
        further_copies: u32,
        log_prior: f64,
    ) -> Self {
        let reads = &model.reads;
        let further = f64::from(further_copies);
        let together = beta_total(reads.share_spread);
        let biases = place
            .biases
            .iter()
            .map(|&(bias, log_weight)| {
                let (more, less) = ((0.5 * bias).exp(), (-0.5 * bias).exp());
                let mut copies = [0.0; GENOTYPES];
                let mut log_copies = [0.0; GENOTYPES];
                let mut first = [0.0; GENOTYPES];
                let mut second = [0.0; GENOTYPES];
                let mut norm = [0.0; GENOTYPES];
                for genotype in 0..GENOTYPES {
                    let tag = TAG_COPIES[genotype] + reads.background;
                    let other = OTHER_COPIES[genotype] + further + reads.background;
                    let seen_tag = (tag + reads.errors_to_tag * other) * more;
                    let seen_other = (other + reads.errors_from_tag * tag) * less;
                    copies[genotype] = seen_tag + seen_other;
                    log_copies[genotype] = copies[genotype].ln();
                    first[genotype] = together * seen_tag / copies[genotype];
                    second[genotype] = together * seen_other / copies[genotype];
                    norm[genotype] = libm::lgamma(first[genotype]) + libm::lgamma(second[genotype]);
                }
                let share = place
                    .tag
                    .iter()
                    .zip(&place.all)
                    .map(|(&t, &n)| {
                        let mut value = [0.0; GENOTYPES];
                        for genotype in 0..GENOTYPES {
                            value[genotype] = libm::lgamma(t + first[genotype])
                                + libm::lgamma(n - t + second[genotype])
                                - norm[genotype];
                        }
                        value
                    })
                    .collect();
                BiasNode {
                    log_weight,
                    copies,
                    log_copies,
                    share,
                }
            })
            .collect();
        // Every individual with reads has between `max(1, m)` and `m + 2` copies.
        let first_depth = place.rate.0.ln() - (further + 2.0).ln() - 1.0;
        let last_depth = place.rate.1.ln() - further.max(1.0).ln() + 1.0;
        Lattice {
            model,
            place,
            log_prior,
            first_depth,
            n_depth: ((last_depth - first_depth) / place.step_depth).ceil() as usize + 1,
            biases,
        }
    }

    fn len(&self) -> usize {
        self.n_depth * self.biases.len()
    }

    fn index(&self, (depth, bias): Node) -> usize {
        depth * self.biases.len() + bias
    }

    fn nodes(&self) -> impl Iterator<Item = Node> + use<> {
        let n_bias = self.biases.len();
        (0..self.n_depth).flat_map(move |depth| (0..n_bias).map(move |bias| (depth, bias)))
    }

    fn neighbours(&self, (depth, bias): Node) -> impl Iterator<Item = Node> + use<> {
        let (n_depth, n_bias) = (self.n_depth, self.biases.len());
        [
            (depth.wrapping_sub(1), bias),
            (depth + 1, bias),
            (depth, bias.wrapping_sub(1)),
            (depth, bias + 1),
        ]
        .into_iter()
        .filter(move |&(depth, bias)| depth < n_depth && bias < n_bias)
    }

    /// Log likelihood of the reads of individual `i` in every genotype.
    #[inline(always)]
    fn log_likelihood(&self, i: usize, depth: f64, bias: &BiasNode) -> [f64; GENOTYPES] {
        let individual = &self.model.individuals[i];
        let shape = self.model.reads.depth_shape;
        let n = self.place.all[i];
        let per_copy = depth.exp() * individual.size;
        let log_per_copy = depth + individual.log_size;
        let mut value = [0.0; GENOTYPES];
        for genotype in 0..GENOTYPES {
            value[genotype] = self.place.constant[i] + bias.share[i][genotype]
                - (n + shape) * (shape + per_copy * bias.copies[genotype]).ln()
                + n * (log_per_copy + bias.log_copies[genotype]);
        }
        value
    }

    /// Fill `relative` with the likelihoods relative to the best genotype of
    /// every individual. Returns the log of what was divided out, with the
    /// weight of the bias.
    fn relative_likelihoods(&self, (depth, bias): Node, relative: &mut [[f64; GENOTYPES]]) -> f64 {
        let depth = self.first_depth + depth as f64 * self.place.step_depth;
        let bias = &self.biases[bias];
        let mut base = bias.log_weight;
        for (i, slot) in relative.iter_mut().enumerate() {
            let value = self.log_likelihood(i, depth, bias);
            let peak = value.into_iter().fold(f64::NEG_INFINITY, f64::max);
            base += peak;
            *slot = value.map(|v| (v - peak).exp());
        }
        base
    }

    /// Upper bound of the log weight at a node: every individual has the
    /// genotype that explains its reads best.
    fn bound(&self, (depth, bias): Node) -> f64 {
        let depth = self.first_depth + depth as f64 * self.place.step_depth;
        let bias = &self.biases[bias];
        (0..self.model.individuals.len())
            .map(|i| {
                self.log_likelihood(i, depth, bias)
                    .into_iter()
                    .fold(f64::NEG_INFINITY, f64::max)
            })
            .sum::<f64>()
            + bias.log_weight
    }

    /// Peaks of the bound on every second node, highest first.
    fn peaks_of_bound(&self) -> Vec<(f64, Node)> {
        let n_depth = self.n_depth.div_ceil(2);
        let centre = self.biases.len() / 2;
        let offset = centre % 2;
        let n_bias = (self.biases.len() - offset).div_ceil(2);
        let values: Vec<f64> = (0..n_depth * n_bias)
            .map(|slot| self.bound((2 * (slot / n_bias), offset + 2 * (slot % n_bias))))
            .collect();
        let mut peaks = Vec::new();
        for depth in 0..n_depth {
            for bias in 0..n_bias {
                let value = values[depth * n_bias + bias];
                let is_peak = (-1i64..=1)
                    .flat_map(|a| (-1i64..=1).map(move |b| (a, b)))
                    .filter(|&(a, b)| (a, b) != (0, 0))
                    .all(|(a, b)| {
                        let (to_depth, to_bias) = (depth as i64 + a, bias as i64 + b);
                        if to_depth < 0
                            || to_bias < 0
                            || to_depth >= n_depth as i64
                            || to_bias >= n_bias as i64
                        {
                            return true;
                        }
                        let neighbour = values[to_depth as usize * n_bias + to_bias as usize];
                        // On a level stretch the first node is the peak.
                        if (a, b) < (0, 0) {
                            neighbour < value
                        } else {
                            neighbour <= value
                        }
                    });
                if is_peak {
                    peaks.push((value, (2 * depth, offset + 2 * bias)));
                }
            }
        }
        peaks.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        peaks
    }
}

/// How many chromosomes of one kind carry the tag.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Carried {
    None,
    Some,
    All,
}

/// What the chromosomes without the tag carry at its place.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Rest {
    /// Another version, all of them.
    Other,
    /// Nothing that gives reads, all of them.
    Nothing,
    /// Another version or nothing.
    Both,
}

/// Points of the frequencies on one chromosome under one assumption.
struct Block {
    carried: Carried,
    rest: Rest,
    points: Range<usize>,
}

/// Assumption on X and Y together.
struct Hypothesis {
    x: usize,
    y: usize,
    /// False when X and Y share one frequency, so that `x == y` and only the
    /// diagonal of the table counts.
    linked: bool,
    log_prior: f64,
    /// Log number of cells that one stratum has in the table.
    log_cells: f64,
}

/// How X and Y may carry the tag when it is linked to sex.
const LINKED_PATTERNS: [(Carried, Carried); 7] = [
    (Carried::None, Carried::All),
    (Carried::None, Carried::Some),
    (Carried::All, Carried::None),
    (Carried::Some, Carried::None),
    (Carried::Some, Carried::All),
    (Carried::All, Carried::Some),
    (Carried::Some, Carried::Some),
];

/// Frequencies on X and Y at which the likelihood is summed.
struct FrequencyTable {
    tag: Vec<f64>,
    other: Vec<f64>,
    nothing: Vec<f64>,
    blocks: Vec<Block>,
    hypotheses: Vec<Hypothesis>,
    silent_nodes: usize,
}

/// Gauss nodes of `Beta(1/2, 1/2)`. They all have the same weight.
fn beta_nodes(n: usize) -> Vec<f64> {
    (1..=n)
        .map(|k| ((2 * k - 1) as f64 * PI / (4 * n) as f64).sin().powi(2))
        .collect()
}

impl FrequencyTable {
    fn new(frequency_nodes: usize, silent_nodes: usize, linked: f64) -> Self {
        let mut table = FrequencyTable {
            tag: Vec::new(),
            other: Vec::new(),
            nothing: Vec::new(),
            blocks: Vec::new(),
            hypotheses: Vec::new(),
            silent_nodes,
        };
        let frequencies = beta_nodes(frequency_nodes);
        let silent = beta_nodes(silent_nodes);
        for (carried, tags) in [
            (Carried::None, &[0.0][..]),
            (Carried::Some, &frequencies[..]),
        ] {
            table.add_block(carried, Rest::Other, tags, &[0.0]);
            table.add_block(carried, Rest::Nothing, tags, &[1.0]);
            table.add_block(carried, Rest::Both, tags, &silent);
        }
        table.add_block(Carried::All, Rest::Other, &[1.0], &[0.0]);

        let with = |blocks: &[Block], carried: Carried| -> Vec<usize> {
            (0..blocks.len())
                .filter(|&b| blocks[b].carried == carried)
                .collect()
        };
        let size = |blocks: &[Block], b: usize| blocks[b].points.len() as f64;
        for (on_x, on_y) in LINKED_PATTERNS {
            let (x_blocks, y_blocks) = (with(&table.blocks, on_x), with(&table.blocks, on_y));
            let prior = linked / (LINKED_PATTERNS.len() * x_blocks.len() * y_blocks.len()) as f64;
            for &x in &x_blocks {
                for &y in &y_blocks {
                    table.hypotheses.push(Hypothesis {
                        x,
                        y,
                        linked: true,
                        log_prior: prior.ln(),
                        log_cells: (size(&table.blocks, x) * size(&table.blocks, y)).ln(),
                    });
                }
            }
        }
        let shared = with(&table.blocks, Carried::Some);
        for &block in &shared {
            table.hypotheses.push(Hypothesis {
                x: block,
                y: block,
                linked: false,
                log_prior: ((1.0 - linked) / shared.len() as f64).ln(),
                log_cells: size(&table.blocks, block).ln(),
            });
        }
        table
    }

    fn add_block(&mut self, carried: Carried, rest: Rest, tags: &[f64], silent: &[f64]) {
        let first = self.tag.len();
        for &tag in tags {
            for &share in silent {
                self.tag.push(tag);
                self.other.push((1.0 - tag) * (1.0 - share));
                self.nothing.push((1.0 - tag) * share);
            }
        }
        self.blocks.push(Block {
            carried,
            rest,
            points: first..self.tag.len(),
        });
    }

    /// Points at which the tag, the other version and silence are all free.
    fn free(&self) -> Range<usize> {
        self.blocks
            .iter()
            .find(|block| block.carried == Carried::Some && block.rest == Rest::Both)
            .map_or(0..0, |block| block.points.clone())
    }

    /// Kind of marker that a hypothesis describes.
    fn kind(&self, hypothesis: &Hypothesis, further_copies: u32) -> MarkerKind {
        if !hypothesis.linked {
            return MarkerKind::Unlinked;
        }
        let (x, y) = (&self.blocks[hypothesis.x], &self.blocks[hypothesis.y]);
        match (x.carried, y.carried) {
            (_, Carried::None) | (Carried::All, _) => MarkerKind::XzLinked,
            (Carried::Some, _) => MarkerKind::XzShared,
            (Carried::None, _) if further_copies > 0 => MarkerKind::YwRepeat,
            (Carried::None, _) if x.rest == Rest::Nothing => MarkerKind::YwOnly,
            (Carried::None, _) => MarkerKind::YwVersion,
        }
    }

    /// Log evidence of one hypothesis at one node, with its prior.
    fn log_evidence(&self, hypothesis: &Hypothesis, sums: &TableSums, base: f64) -> f64 {
        let n_blocks = self.blocks.len();
        let n_strata = sums.diagonals.len() / n_blocks;
        let mut value = base + hypothesis.log_prior - n_strata as f64 * hypothesis.log_cells;
        for stratum in 0..n_strata {
            value += if hypothesis.linked {
                sums.blocks[(stratum * n_blocks + hypothesis.x) * n_blocks + hypothesis.y].ln()
            } else {
                sums.diagonals[stratum * n_blocks + hypothesis.x].ln()
            };
        }
        value
    }

    /// Log weight of one node over all hypotheses.
    fn log_total(&self, sums: &TableSums, base: f64) -> f64 {
        self.hypotheses
            .iter()
            .map(|hypothesis| self.log_evidence(hypothesis, sums, base))
            .fold(f64::NEG_INFINITY, log_add)
    }

    /// Quantile of the frequency of the tag for weights on the free points.
    ///
    /// Every node stands for an equal part of the prior, which is uniform in
    /// `asin(sqrt(frequency))`, so the weight is spread evenly over that part.
    fn frequency_quantile(&self, weights: &[f64], p: f64) -> f64 {
        let total: f64 = weights.iter().sum();
        if total <= 0.0 {
            return f64::NAN;
        }
        let n = weights.len() / self.silent_nodes;
        let mut below = 0.0;
        for (k, part) in weights.chunks(self.silent_nodes).enumerate() {
            let here = part.iter().sum::<f64>() / total;
            if below + here >= p || k + 1 == n {
                let inside = if here > 0.0 {
                    ((p - below) / here).clamp(0.0, 1.0)
                } else {
                    1.0
                };
                return ((k as f64 + inside) * PI / (2 * n) as f64).sin().powi(2);
            }
            below += here;
        }
        1.0
    }
}

/// Sum of products that can lie far below the smallest `f64`: `sum * 2^exponent`.
#[derive(Debug, Clone, Copy)]
struct Scaled {
    sum: f64,
    exponent: i64,
}

impl Scaled {
    const ZERO: Scaled = Scaled {
        sum: 0.0,
        exponent: i64::MIN / 4,
    };

    /// Add the values `values[i] * 2^exponents[i]`.
    fn add(&mut self, values: &[f64], exponents: &[i64]) {
        let top = exponents.iter().copied().fold(self.exponent, i64::max);
        if top > self.exponent {
            self.sum *= power_of_two(self.exponent - top);
            self.exponent = top;
        }
        self.sum += values
            .iter()
            .zip(exponents)
            .map(|(&value, &exponent)| value * power_of_two(exponent - top))
            .sum::<f64>();
    }

    fn ln(self) -> f64 {
        self.sum.ln() + self.exponent as f64 * LN_2
    }
}

/// `2^exponent` for `exponent <= 0`, and zero below the normal range.
#[inline(always)]
fn power_of_two(exponent: i64) -> f64 {
    f64::from_bits(((exponent.max(-1023) + 1023) as u64) << 52)
}

/// Move the binary exponents of positive normal values into `exponents`, which
/// leaves values between 1 and 2.
#[inline(always)]
fn split_exponents(values: &mut [f64], exponents: &mut [i64]) {
    for (value, exponent) in values.iter_mut().zip(exponents) {
        let bits = value.to_bits();
        *exponent += ((bits >> 52) & 0x7ff) as i64 - 1023;
        *value = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    }
}

/// Multiply every column of a row by the likelihood of one individual.
#[inline(always)]
fn multiply(row: &mut [f64], table: &FrequencyTable, from_y: [f64; 3], from_two_x: f64) {
    let [with_tag, with_other, with_nothing] = from_y;
    for (((value, &tag), &other), &nothing) in row
        .iter_mut()
        .zip(&table.tag)
        .zip(&table.other)
        .zip(&table.nothing)
    {
        *value *= with_tag * tag + with_other * other + with_nothing * nothing + from_two_x;
    }
}

/// `ln(exp(a) + exp(b))`.
fn log_add(a: f64, b: f64) -> f64 {
    let (high, low) = if a >= b { (a, b) } else { (b, a) };
    if low == f64::NEG_INFINITY {
        high
    } else {
        high + (low - high).exp().ln_1p()
    }
}

/// Sums over a frequency table at one node, and the buffers to fill them.
struct TableSums {
    row: Vec<f64>,
    exponents: Vec<i64>,
    pooled: Vec<f64>,
    pooled_exponents: Vec<i64>,
    /// Sum over each pair of blocks, for each stratum.
    blocks: Vec<Scaled>,
    /// Sum over the diagonal of each block, for each stratum.
    diagonals: Vec<Scaled>,
    /// Weights of the free points on X and on Y with all strata together, in
    /// units of `2^free_exponent`.
    on_x: Vec<f64>,
    on_y: Vec<f64>,
    free_exponent: i64,
}

impl TableSums {
    fn new(table: &FrequencyTable, n_strata: usize) -> Self {
        let n_points = table.tag.len();
        let n_blocks = table.blocks.len();
        let n_free = table.free().len();
        TableSums {
            row: vec![1.0; n_points],
            exponents: vec![0; n_points],
            pooled: vec![1.0; n_free],
            pooled_exponents: vec![0; n_free],
            blocks: vec![Scaled::ZERO; n_strata * n_blocks * n_blocks],
            diagonals: vec![Scaled::ZERO; n_strata * n_blocks],
            on_x: vec![0.0; n_free],
            on_y: vec![0.0; n_free],
            free_exponent: Scaled::ZERO.exponent,
        }
    }

    fn reset(&mut self) {
        self.blocks.fill(Scaled::ZERO);
        self.diagonals.fill(Scaled::ZERO);
        self.on_x.fill(0.0);
        self.on_y.fill(0.0);
        self.free_exponent = Scaled::ZERO.exponent;
    }

    /// Add the pooled row of the free point `x`.
    fn add_pooled_row(&mut self, x: usize) {
        let top = self
            .pooled_exponents
            .iter()
            .copied()
            .fold(self.free_exponent, i64::max);
        if top > self.free_exponent {
            let shrink = power_of_two(self.free_exponent - top);
            self.on_x.iter_mut().for_each(|weight| *weight *= shrink);
            self.on_y.iter_mut().for_each(|weight| *weight *= shrink);
            self.free_exponent = top;
        }
        let mut sum = 0.0;
        for ((weight, &value), &exponent) in self
            .on_y
            .iter_mut()
            .zip(&self.pooled)
            .zip(&self.pooled_exponents)
        {
            let here = value * power_of_two(exponent - top);
            *weight += here;
            sum += here;
        }
        self.on_x[x] += sum;
    }
}

/// Sums over the lattice for one number of further copies.
struct PlaceResult {
    /// Log evidence of each hypothesis with all priors.
    evidence: Vec<f64>,
    /// Weights of the free points, in units of `exp(log_scale)`.
    on_x: Vec<f64>,
    on_y: Vec<f64>,
    log_scale: f64,
}

impl PlaceResult {
    fn new(table: &FrequencyTable) -> Self {
        let n_free = table.free().len();
        PlaceResult {
            evidence: vec![f64::NEG_INFINITY; table.hypotheses.len()],
            on_x: vec![0.0; n_free],
            on_y: vec![0.0; n_free],
            log_scale: f64::NEG_INFINITY,
        }
    }

    /// Add one node.
    fn add(&mut self, table: &FrequencyTable, sums: &TableSums, base: f64) {
        for (slot, hypothesis) in self.evidence.iter_mut().zip(&table.hypotheses) {
            *slot = log_add(*slot, table.log_evidence(hypothesis, sums, base));
        }
        let log_weight = base + sums.free_exponent as f64 * LN_2;
        if log_weight > self.log_scale {
            let shrink = (self.log_scale - log_weight).exp();
            self.on_x.iter_mut().for_each(|weight| *weight *= shrink);
            self.on_y.iter_mut().for_each(|weight| *weight *= shrink);
            self.log_scale = log_weight;
        }
        let scale = (log_weight - self.log_scale).exp();
        for (to, from) in self.on_x.iter_mut().zip(&sums.on_x) {
            *to += scale * from;
        }
        for (to, from) in self.on_y.iter_mut().zip(&sums.on_y) {
            *to += scale * from;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `B(a, b)`.
    fn beta(a: f64, b: f64) -> f64 {
        (libm::lgamma(a) + libm::lgamma(b) - libm::lgamma(a + b)).exp()
    }

    fn assert_close(value: f64, expected: f64, tolerance: f64, what: &str) {
        assert!(
            (value - expected).abs() <= tolerance * expected.abs().max(1e-3),
            "{what}: {value:e}, expected {expected:e}"
        );
    }

    #[test]
    fn beta_nodes_have_the_moments_of_the_prior() {
        for n in [5, 9, 17] {
            let nodes = beta_nodes(n);
            for (power, moment) in [(1, 1.0 / 2.0), (2, 3.0 / 8.0), (3, 5.0 / 16.0)] {
                let mean = nodes.iter().map(|q| q.powi(power)).sum::<f64>() / n as f64;
                assert_close(mean, moment, 1e-14, "moment");
            }
        }
    }

    #[test]
    fn bias_nodes_have_the_moments_of_the_distribution() {
        let model = ReadModel::copies_v1();
        // The middle of the distribution without anything that the reads tell,
        // and with reads that tell less or more than its narrow part.
        for resolution in [10.0, 0.2, 0.05, 0.0125] {
            let nodes = model.bias_nodes(resolution);
            let moment = |power: i32| -> f64 {
                nodes
                    .iter()
                    .map(|(bias, log_weight)| log_weight.exp() * bias.powi(power))
                    .sum()
            };
            assert_close(moment(0), 1.0, 1e-3, "sum");
            assert!(moment(1).abs() < 1e-12);
            let variance = (0.9 * 0.0625 + 0.1 * 9.0) * model.bias_sd.powi(2);
            assert_close(moment(2), variance, 0.01, "variance");
            // Product with reads that favour the bias 0.1.
            let sum: f64 = nodes
                .iter()
                .map(|(bias, log_weight)| {
                    (log_weight - 0.5 * ((bias - 0.1) / resolution).powi(2)).exp()
                })
                .sum();
            let expected: f64 = BIAS_PARTS
                .iter()
                .map(|(share, width)| {
                    let variance = (width * model.bias_sd).powi(2) + resolution * resolution;
                    share * resolution / variance.sqrt() * (-0.005 / variance).exp()
                })
                .sum();
            assert_close(sum, expected, 0.01, "product with the reads");
        }
    }

    /// Six individuals of each sex, whose genotypes are certain.
    fn certain_genotypes(homogametic: usize, heterogametic: usize) -> Vec<[f64; GENOTYPES]> {
        (0..12)
            .map(|i| {
                let mut value = [0.0; GENOTYPES];
                value[if i < 6 { homogametic } else { heterogametic }] = 1.0;
                value
            })
            .collect()
    }

    #[test]
    fn sums_over_frequencies_are_beta_functions_when_genotypes_are_certain() {
        const TO: usize = 1;
        const OO: usize = 3;
        let sure = 1e-15;
        let cohort = Cohort {
            library_size: vec![1.0; 12],
            heterogametic: (0..12)
                .map(|i| if i < 6 { sure } else { 1.0 - sure })
                .collect(),
            strata: vec![(0..12).collect()],
        };
        let integration = Integration {
            frequency_nodes: 13,
            silent_nodes: 3,
            window: f64::INFINITY,
        };
        let model = CopyModel::new(
            ReadModel::copies_v1(),
            &CopyPriors::copies_v1(),
            &cohort,
            integration,
        )
        .unwrap();
        let table = &model.fine;
        let mut sums = TableSums::new(table, 1);
        model.sum_table(table, &certain_genotypes(OO, TO), &mut sums);

        // Every X and Y without the tag carries another version.
        let evidence = |x: Carried, y: Carried, linked: bool| -> f64 {
            let hypothesis = table
                .hypotheses
                .iter()
                .find(|h| {
                    let (on_x, on_y) = (&table.blocks[h.x], &table.blocks[h.y]);
                    h.linked == linked
                        && (on_x.carried, on_x.rest) == (x, Rest::Other)
                        && (on_y.carried, on_y.rest) == (y, Rest::Other)
                })
                .unwrap();
            (table.log_evidence(hypothesis, &sums, 0.0) - hypothesis.log_prior).exp()
        };
        let unit = beta(0.5, 0.5);
        use Carried::{All, None, Some};
        for (value, expected, what) in [
            // Six females `OO` and six males `TO` are certain.
            (evidence(None, All, true), 1.0, "only and every Y"),
            (evidence(None, Some, true), beta(6.5, 0.5) / unit, "only Y"),
            // The 18 X chromosomes carry `O` at the frequency `1 - x`.
            (evidence(Some, All, true), beta(0.5, 18.5) / unit, "some X"),
            // `2q(1 - q)` for every male and `(1 - q)^2` for every female.
            (
                evidence(Some, Some, false),
                64.0 * beta(6.5, 18.5) / unit,
                "same frequency",
            ),
        ] {
            assert_close(value, expected, 1e-12, what);
        }
    }

    /// Markers of `scripts/copy_model_reference.py` and its results.
    struct Reference {
        name: &'static str,
        tag: [u32; 12],
        other: [u32; 12],
        kind: MarkerKind,
        posterior: [f64; 6],
        further_copies: u32,
        /// In the order in which the script prints them.
        numbers: [f64; 6],
    }

    /// Twelve individuals cannot prove a link to sex for a tag that some X carry
    /// too, so the second marker stays "unlinked" with five sixths.
    const REFERENCES: [Reference; 5] = [
        Reference {
            name: "Y version",
            tag: [9, 14, 11, 0, 0, 12, 8, 15, 21, 0, 0, 0],
            other: [10, 15, 8, 30, 17, 9, 9, 14, 18, 12, 25, 20],
            kind: MarkerKind::YwVersion,
            posterior: [
                2.187568373004636e-60,
                0.9579570588563323,
                0.0011515579799777343,
                0.03704659041400474,
                6.007812583202887e-7,
                0.0038441919684268863,
            ],
            further_copies: 0,
            numbers: [
                0.0012438091587708873,
                0.031162822573161164,
                0.09296198967341922,
                0.06608200595179202,
                0.9343040642493684,
                0.7128661827488905,
            ],
        },
        Reference {
            name: "shared with X",
            tag: [7, 12, 20, 13, 0, 11, 9, 12, 16, 0, 11, 0],
            other: [8, 13, 0, 15, 18, 12, 6, 17, 20, 9, 12, 19],
            kind: MarkerKind::Unlinked,
            posterior: [
                4.1365533924198554e-69,
                0.004035842568531085,
                1.0528746051192272e-8,
                0.16990601077367662,
                3.7613145989422476e-5,
                0.8260205229830568,
            ],
            further_copies: 0,
            numbers: [
                8.173010539751214e-6,
                0.1904027349499833,
                0.33823663449552455,
                0.055647767605225294,
                0.9216072918473196,
                0.6868931244060984,
            ],
        },
        Reference {
            name: "no other version",
            tag: [6, 12, 9, 0, 0, 10, 7, 14, 15, 0, 0, 0],
            other: [0; 12],
            kind: MarkerKind::YwOnly,
            posterior: [
                0.8976178229679898,
                0.03184377194992092,
                7.443088885330893e-20,
                0.05337667173898069,
                7.834138233428208e-7,
                0.017160949929285338,
            ],
            further_copies: 0,
            numbers: [
                2.92503599031769e-16,
                0.04624450722356412,
                0.22706436478506742,
                0.8898453204707317,
                0.9340191178898968,
                0.7120782125527856,
            ],
        },
        Reference {
            name: "further copies",
            tag: [5, 9, 8, 0, 0, 10, 6, 12, 14, 0, 0, 0],
            other: [50, 88, 70, 130, 75, 90, 60, 120, 150, 45, 110, 85],
            kind: MarkerKind::YwRepeat,
            posterior: [
                6.749201567540617e-26,
                1.6944517985363873e-9,
                0.9549037981992755,
                0.04001364170751097,
                1.5487355035243503e-6,
                0.005081009663258215,
            ],
            further_copies: 8,
            numbers: [
                0.9999999982333433,
                0.03356783326473136,
                0.09545456095466004,
                0.4335039606661134,
                0.9323726444214341,
                0.7088366738559485,
            ],
        },
        Reference {
            name: "not linked",
            tag: [8, 0, 10, 14, 7, 0, 6, 13, 15, 5, 0, 9],
            other: [7, 20, 0, 13, 9, 19, 7, 0, 16, 0, 22, 10],
            kind: MarkerKind::Unlinked,
            posterior: [
                3.189776108929874e-48,
                3.55479916080387e-8,
                1.796507077797049e-15,
                0.0006013572696810549,
                0.00016883609971328654,
                0.9992297710826122,
            ],
            further_copies: 0,
            numbers: [
                1.3303811998541313e-7,
                0.472177278100881,
                0.6749201088789422,
                0.05895381783696811,
                0.4104617057369097,
                0.010113240072209177,
            ],
        },
    ];

    fn small_model(window: f64) -> CopyModel {
        let priors = CopyPriors {
            further_copies: vec![2, 8],
            ..CopyPriors::copies_v1()
        };
        let males = [0, 1, 2, 5, 6, 7, 8];
        let cohort = Cohort {
            library_size: vec![0.6, 1.1, 0.9, 1.4, 0.8, 1.0, 0.7, 1.3, 1.6, 0.5, 1.2, 0.9],
            heterogametic: (0..12)
                .map(|i| if males.contains(&i) { 0.95 } else { 0.05 })
                .collect(),
            strata: vec![(0..5).collect(), (5..12).collect()],
        };
        let integration = Integration {
            frequency_nodes: 5,
            silent_nodes: 3,
            window,
        };
        CopyModel::new(ReadModel::copies_v1(), &priors, &cohort, integration).unwrap()
    }

    fn numbers(fit: &CopyFit) -> [f64; 6] {
        [
            fit.p_further_copies,
            fit.xz_frequency,
            fit.xz_upper95,
            fit.xz_silent,
            fit.yw_frequency,
            fit.yw_lower95,
        ]
    }

    #[test]
    fn agrees_with_the_independent_calculation() {
        let model = small_model(f64::INFINITY);
        for reference in REFERENCES {
            let fit = model.fit(&reference.tag, &reference.other).unwrap();
            for (kind, (value, expected)) in MarkerKind::ALL
                .into_iter()
                .zip(fit.posterior.into_iter().zip(reference.posterior))
            {
                assert_close(
                    value,
                    expected,
                    1e-9,
                    &format!("{}, {kind:?}", reference.name),
                );
            }
            for (value, expected) in numbers(&fit).into_iter().zip(reference.numbers) {
                assert_close(value, expected, 1e-9, reference.name);
            }
            assert_eq!(
                fit.further_copies, reference.further_copies,
                "{}",
                reference.name
            );
            assert_eq!(fit.best().0, reference.kind, "{}", reference.name);
        }
    }

    #[test]
    fn the_nodes_that_matter_give_the_sum_over_all_nodes() {
        let (complete, window) = (small_model(f64::INFINITY), small_model(12.0));
        for reference in REFERENCES {
            let all = complete.fit(&reference.tag, &reference.other).unwrap();
            let some = window.fit(&reference.tag, &reference.other).unwrap();
            for (a, b) in all.posterior.iter().zip(&some.posterior) {
                assert!((a - b).abs() < 1e-4, "{}: {a} and {b}", reference.name);
            }
            for (a, b) in numbers(&all).iter().zip(&numbers(&some)) {
                assert!((a - b).abs() < 1e-4, "{}: {a} and {b}", reference.name);
            }
        }
    }

    /// Twenty individuals of each sex, females first, in two strata.
    fn forty() -> Cohort {
        Cohort {
            library_size: (0..40)
                .map(|i| [0.6, 1.3, 0.9, 1.6, 0.4, 1.1, 0.8][i % 7])
                .collect(),
            heterogametic: (0..40).map(|i| if i < 20 { 0.05 } else { 0.95 }).collect(),
            strata: (0..2)
                .map(|s| (0..40).filter(|i| i % 2 == s).collect())
                .collect(),
        }
    }

    fn model_of(cohort: &Cohort) -> CopyModel {
        let largest = cohort.strata.iter().map(Vec::len).max().unwrap_or(0);
        CopyModel::new(
            ReadModel::copies_v1(),
            &CopyPriors::copies_v1(),
            cohort,
            Integration::for_stratum_of(largest),
        )
        .unwrap()
    }

    /// Reads of `copies(i)` copies at 20 reads per copy, with a fixed scatter.
    fn reads(cohort: &Cohort, copies: impl Fn(usize) -> f64) -> Vec<u32> {
        let scatter = [1.0, 0.7, 1.4, 0.8, 1.2, 0.5, 1.7, 0.9, 1.1];
        cohort
            .library_size
            .iter()
            .enumerate()
            .map(|(i, size)| (20.0 * size * scatter[i % 9] * copies(i)).round() as u32)
            .collect()
    }

    #[test]
    fn tells_the_kinds_of_markers_apart() {
        let cohort = forty();
        let model = model_of(&cohort);
        let male = |i: usize| i >= 20;
        let on_y = |i: usize| f64::from(male(i));
        // Copies of the tag on X, one X in four carries it.
        let on_x = |i: usize| -> f64 {
            if male(i) {
                f64::from(i.is_multiple_of(4))
            } else {
                [1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 2.0, 0.0][i % 10]
            }
        };
        let x_copies = |i: usize| if male(i) { 1.0 } else { 2.0 };
        type Copies<'a> = Box<dyn Fn(usize) -> f64 + 'a>;
        let cases: [(MarkerKind, u32, Copies, Copies); 6] = [
            (MarkerKind::YwOnly, 0, Box::new(on_y), Box::new(|_| 0.0)),
            (MarkerKind::YwVersion, 0, Box::new(on_y), Box::new(x_copies)),
            (
                MarkerKind::YwRepeat,
                16,
                Box::new(on_y),
                Box::new(|i| 16.0 + x_copies(i)),
            ),
            (
                MarkerKind::XzShared,
                0,
                Box::new(|i| on_y(i) + on_x(i)),
                Box::new(|i| x_copies(i) - on_x(i)),
            ),
            (MarkerKind::XzLinked, 0, Box::new(x_copies), Box::new(on_y)),
            (
                MarkerKind::Unlinked,
                0,
                Box::new(|i| [1.0, 0.0, 2.0, 1.0, 1.0, 0.0, 1.0][i % 7]),
                Box::new(|i| [1.0, 2.0, 0.0, 1.0, 1.0, 2.0, 1.0][i % 7]),
            ),
        ];
        for (kind, further_copies, tag, other) in cases {
            let fit = model
                .fit(&reads(&cohort, tag), &reads(&cohort, other))
                .unwrap();
            let (best, p) = fit.best();
            assert_eq!(best, kind, "{fit:?}");
            assert!(p > 0.9, "{kind:?}: {fit:?}");
            assert_eq!(fit.further_copies, further_copies, "{kind:?}: {fit:?}");
            let total: f64 = fit.posterior.iter().sum();
            assert!((total - 1.0).abs() < 1e-9, "{kind:?}: {total}");
        }
    }

    #[test]
    fn a_mislabelled_individual_does_not_hide_a_version_of_the_y() {
        let cohort = forty();
        let model = model_of(&cohort);
        // Individual 3 is listed as a female and has the Y.
        let has_y = |i: usize| i >= 20 || i == 3;
        let fit = model
            .fit(
                &reads(&cohort, |i| f64::from(has_y(i))),
                &reads(&cohort, |i| if has_y(i) { 1.0 } else { 2.0 }),
            )
            .unwrap();
        assert_eq!(fit.best().0, MarkerKind::YwVersion, "{fit:?}");
        // The same fish as a real carrier on X, when labels are certain.
        let certain = Cohort {
            heterogametic: (0..40)
                .map(|i| if i < 20 { 1e-9 } else { 1.0 - 1e-9 })
                .collect(),
            ..cohort.clone()
        };
        let fit = model_of(&certain)
            .fit(
                &reads(&cohort, |i| f64::from(has_y(i))),
                &reads(&cohort, |i| if has_y(i) { 1.0 } else { 2.0 }),
            )
            .unwrap();
        assert_eq!(fit.best().0, MarkerKind::XzShared, "{fit:?}");
    }

    #[test]
    fn the_order_of_individuals_and_strata_does_not_matter() {
        let cohort = forty();
        let tag = reads(&cohort, |i| f64::from(i >= 20 || i % 9 == 0));
        let other = reads(&cohort, |i| if i >= 20 || i % 9 == 0 { 1.0 } else { 2.0 });
        let first = model_of(&cohort).fit(&tag, &other).unwrap();

        let order: Vec<usize> = (0..40).map(|i| (i * 17 + 5) % 40).collect();
        let turned = Cohort {
            library_size: order.iter().map(|&i| cohort.library_size[i]).collect(),
            heterogametic: order.iter().map(|&i| cohort.heterogametic[i]).collect(),
            strata: cohort
                .strata
                .iter()
                .rev()
                .map(|members| (0..40).filter(|&at| members.contains(&order[at])).collect())
                .collect(),
        };
        let pick = |values: &[u32]| -> Vec<u32> { order.iter().map(|&i| values[i]).collect() };
        let second = model_of(&turned).fit(&pick(&tag), &pick(&other)).unwrap();
        for (a, b) in first.posterior.iter().zip(&second.posterior) {
            assert!((a - b).abs() < 1e-9, "{a} and {b}");
        }
        for (a, b) in numbers(&first).iter().zip(&numbers(&second)) {
            assert!((a - b).abs() < 1e-9, "{a} and {b}");
        }
    }

    #[test]
    fn no_reads_give_no_result_and_bad_input_gives_an_error() {
        let cohort = forty();
        let model = model_of(&cohort);
        assert_eq!(model.fit(&[0; 40], &[0; 40]), None);

        let build = |cohort: &Cohort, reads: ReadModel, priors: &CopyPriors| {
            CopyModel::new(reads, priors, cohort, Integration::for_stratum_of(20)).err()
        };
        let (reads, priors) = (ReadModel::copies_v1(), CopyPriors::copies_v1());
        assert_eq!(build(&cohort, reads, &priors), None);
        let mut without_library = cohort.clone();
        without_library.library_size[7] = 0.0;
        assert!(build(&without_library, reads, &priors).is_some());
        let mut certain = cohort.clone();
        certain.heterogametic[7] = 1.0;
        assert!(build(&certain, reads, &priors).is_some());
        let nobody = Cohort {
            strata: Vec::new(),
            ..cohort.clone()
        };
        assert!(build(&nobody, reads, &priors).is_some());
        let no_spread = ReadModel {
            share_spread: 0.0,
            ..reads
        };
        assert!(build(&cohort, no_spread, &priors).is_some());
        let certain_linkage = CopyPriors {
            linked: 1.0,
            ..priors.clone()
        };
        assert!(build(&cohort, reads, &certain_linkage).is_some());
    }
}
