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
//! frequencies `x = (xT, xO, xN)` and Y chromosomes at `y`. The homogametic sex
//! draws two alleles from `x`, the heterogametic sex one from `x` and one from
//! `y`. Every individual may carry `m` further copies of the other versions
//! elsewhere in the genome.
//!
//! Individuals can come from several strata, such as lakes. Related populations
//! have similar frequencies but not the same ones, so the frequencies of a
//! stratum scatter around common values, with the variance `F q (1 - q)` for the
//! common value `q` and the `F_ST` between the strata, `F`. One frequency for all
//! would take differences between the strata for chromosomes that give no reads.
//! Unrelated frequencies would count every stratum as a proof of its own.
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
//! Everything is a deterministic sum. Common frequencies have the prior
//! `Beta(1/2, 1/2)` and are integrated with its Gauss nodes. Those of a stratum
//! have a beta distribution around them, which is spread over the same nodes,
//! zero and one. Depth and bias are integrated on a lattice whose spacing follows
//! their posterior spread. A coarse table of frequencies finds the nodes of that
//! lattice that matter, a fine one evaluates them.
//!
//! The reported shares of chromosomes with the tag come from every stratum by
//! itself and are averages over the chromosomes of the cohort.
//!
//! Logarithms, exponentials and beta functions come from [`rgsafemath_core`], and
//! the log likelihood of all individuals together is a compensated sum. The terms
//! of an average over frequencies are all positive. Plain sums add them with a
//! relative error far below that of the nodes.

use crate::eft::{Sum2, sum_of, sum2};
use rgsafemath_core::{
    atan_certified, beta_inc_certified, exp_certified, exp_certified_slice, ln_beta_certified,
    ln_certified, ln_gamma_certified, log_add_exp_certified, sinpi_certified,
};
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
/// Smallest `F_ST` that the nodes can show. Below it all strata have the same
/// frequencies.
const MIN_FST: f64 = 1e-3;
/// Most nodes for the share of silent chromosomes among the Y without the tag.
/// What these Y carry never decides the kind of a marker, so a few nodes do.
const SILENT_NODES_Y: usize = 5;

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
                let in_sd = bias / sd;
                ln_certified(share / (sd * (2.0 * PI).sqrt())) - 0.5 * in_sd * in_sd
            })
            .fold(f64::NEG_INFINITY, log_add_exp_certified)
    }

    /// Nodes for a sum over the bias when the reads of a place tell it with the
    /// standard deviation `resolution`: the bias and the log of its weight.
    ///
    /// The spacing follows the narrow part of the distribution near zero and the
    /// wide part outside, in a smooth way, so that the sum stays as exact as one
    /// over even steps.
    fn bias_nodes(&self, resolution: f64) -> Vec<(f64, f64)> {
        let [narrow, wide] = BIAS_PARTS.map(|(_, width)| {
            let sd = width * self.bias_sd;
            let precision = 1.0 / (sd * sd) + 1.0 / (resolution * resolution);
            LATTICE_SPACING / precision.sqrt()
        });
        let bias = |step: f64| {
            wide * step - (wide - narrow) * BIAS_TURN * atan_certified(step / BIAS_TURN)
        };
        let spacing = |step: f64| {
            narrow + (wide - narrow) * step * step / (step * step + BIAS_TURN * BIAS_TURN)
        };
        let end = BIAS_RANGE * BIAS_PARTS[1].1 * self.bias_sd;
        let last = (1..)
            .find(|&step| bias(f64::from(step)) >= end)
            .unwrap_or(1);
        (-last..=last)
            .map(|step| {
                let step = f64::from(step);
                let log_weight = self.log_bias(bias(step)) + ln_certified(spacing(step));
                (bias(step), log_weight)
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
        let mut places = vec![(0, ln_certified(self.single_place))];
        if each > 0.0 {
            let log_each = ln_certified(each);
            places.extend(self.further_copies.iter().map(|&m| (m, log_each)));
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
    /// Individuals of each stratum, such as the lake they come from.
    pub strata: Vec<Vec<usize>>,
    /// `F_ST` between the strata: how far their frequencies scatter around common
    /// ones. It means nothing for a single stratum.
    pub strata_fst: f64,
}

/// Fineness of the sums.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Integration {
    /// Nodes for the frequency of the tag on one kind of chromosome.
    pub frequency_nodes: usize,
    /// Nodes for the share of silent chromosomes among the X without the tag.
    pub silent_nodes: usize,
    /// Nodes of depth and bias are left out when their log weight lies this
    /// far below the best one. Infinity sums the complete lattice.
    pub window: f64,
}

impl Integration {
    /// Fineness that resolves the frequencies of the largest stratum, and the
    /// common ones of all strata.
    pub fn for_cohort(cohort: &Cohort) -> Self {
        let sizes = || cohort.strata.iter().map(|stratum| stratum.len() as f64);
        let largest = sizes().fold(0.0, f64::max);
        // The scatter between strata limits what each of them tells about the
        // common frequencies.
        let together = sum_of(sizes().map(|size| size / (1.0 + 2.0 * size * cohort.strata_fst)));
        let nodes = (2.25 * largest.max(together).sqrt()).ceil() as usize;
        let nodes = nodes.clamp(9, 65);
        Integration {
            frequency_nodes: nodes,
            silent_nodes: nodes,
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
    ///
    /// cbindgen:ignore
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
    strata: Vec<Stratum>,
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

/// Individuals of one stratum, and its part in all X and in all Y chromosomes.
struct Stratum {
    members: Range<usize>,
    of_x: f64,
    of_y: f64,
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
        if !(cohort.strata_fst >= 0.0 && cohort.strata_fst < 1.0) {
            return Err(format!(
                "copy model: the F_ST between strata must lie between 0 and 1, got {}",
                cohort.strata_fst
            ));
        }
        let mut individuals: Vec<Individual> = Vec::new();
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
                    log_size: ln_certified(size),
                    heterogametic,
                });
            }
            let on_y = sum_of(
                individuals[first..]
                    .iter()
                    .map(|individual| individual.heterogametic),
            );
            strata.push(Stratum {
                members: first..individuals.len(),
                of_x: 2.0 * stratum.len() as f64 - on_y,
                of_y: on_y,
            });
        }
        if individuals.is_empty() {
            return Err("copy model: no individuals to compare".to_string());
        }
        let on_x = sum_of(strata.iter().map(|stratum| stratum.of_x));
        let on_y = sum_of(strata.iter().map(|stratum| stratum.of_y));
        for stratum in &mut strata {
            stratum.of_x /= on_x;
            stratum.of_y /= on_y;
        }
        let fst = if strata.len() > 1 {
            cohort.strata_fst
        } else {
            0.0
        };
        let coarse_nodes = integration
            .frequency_nodes
            .div_ceil(2)
            .max(9.min(integration.frequency_nodes));
        let silent_nodes = integration.silent_nodes;
        let table = |tag_nodes: usize, silent_x: usize, silent_y: usize| FrequencyTable {
            x: Grid::new(tag_nodes, silent_x, fst),
            y: Grid::new(tag_nodes, silent_y, fst),
            hypotheses: Vec::new(),
        };
        Ok(CopyModel {
            reads,
            places: priors.places(),
            individuals,
            strata,
            coarse: table(coarse_nodes, silent_nodes.min(3), silent_nodes.min(3))
                .with_hypotheses(priors.linked),
            fine: table(
                integration.frequency_nodes,
                silent_nodes,
                silent_nodes.min(SILENT_NODES_Y),
            )
            .with_hypotheses(priors.linked),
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

        let mut sums = TableSums::new(&self.fine);
        let mut logs = vec![[0.0; GENOTYPES]; self.individuals.len()];
        let mut relative = logs.clone();
        let mut result = LatticeSums::new(&self.fine, lattices.len());
        for &(which, node) in &nodes {
            let lattice = &lattices[which];
            let base =
                lattice.relative_likelihoods(node, &mut logs, &mut relative) + lattice.log_prior;
            self.sum_table(&self.fine, &relative, &mut sums);
            result.add(&self.fine, which, &sums, base);
        }
        Some(self.summarize(&result))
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
        let mut sums = TableSums::new(&self.coarse);
        let mut logs = vec![[0.0; GENOTYPES]; self.individuals.len()];
        let mut relative = logs.clone();
        let mut weigh = |lattice: &Lattice, node: Node| -> f64 {
            let base =
                lattice.relative_likelihoods(node, &mut logs, &mut relative) + lattice.log_prior;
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
    /// best genotype.
    fn sum_table(
        &self,
        table: &FrequencyTable,
        relative: &[[f64; GENOTYPES]],
        sums: &mut TableSums,
    ) {
        let (n_x, n_y) = (table.x.len(), table.y.len());
        sums.common.fill(1.0);
        sums.same.fill(1.0);
        (sums.common_exponent, sums.same_exponent) = (0, 0);
        sums.shares = [0.0; 5];
        let (mut variance_x, mut variance_y) = (0.0, 0.0);
        for stratum in &self.strata {
            let exponent = self.likelihood_of(stratum, table, relative, sums);
            sums.common_exponent += exponent;
            sums.same_exponent += exponent;

            // Average over the frequencies on X, then over those on Y. The last
            // column has Y chromosomes with the frequencies of X and is complete
            // after the first step.
            let averages = &mut sums.averages;
            (table.x).average(&sums.likelihood, averages, &mut sums.buffer);
            for (x, row) in averages.chunks(n_y + 1).enumerate() {
                for (y, &value) in row.iter().enumerate() {
                    sums.turned[y * n_x + x] = value;
                }
            }
            let (linked, same) = sums.turned.split_at(n_y * n_x);
            let averages = &mut averages[..n_y * n_x];
            table.y.average(linked, averages, &mut sums.buffer);
            multiply_all(&mut sums.common, averages, &mut sums.common_exponent);
            multiply_all(&mut sums.same, same, &mut sums.same_exponent);

            let [tag_x, square_x, silent_x, tag_y, square_y] = table.shares(&sums.likelihood);
            let (of_x, of_y) = (stratum.of_x, stratum.of_y);
            sums.shares[0] += of_x * tag_x;
            variance_x += of_x * of_x * (square_x - tag_x * tag_x);
            sums.shares[2] += of_x * silent_x;
            sums.shares[3] += of_y * tag_y;
            variance_y += of_y * of_y * (square_y - tag_y * tag_y);
        }
        sums.shares[1] = variance_x + sums.shares[0] * sums.shares[0];
        sums.shares[4] = variance_y + sums.shares[3] * sums.shares[3];
    }

    /// Fill `sums.likelihood` with the likelihood of one stratum at every pair of
    /// points, and return the binary exponent that all values share.
    fn likelihood_of(
        &self,
        stratum: &Stratum,
        table: &FrequencyTable,
        relative: &[[f64; GENOTYPES]],
        sums: &mut TableSums,
    ) -> i64 {
        let n_y = table.y.len();
        let rows = sums.likelihood.chunks_mut(n_y + 1);
        for (x, (row, exponents)) in rows.zip(sums.exponents.chunks_mut(n_y + 1)).enumerate() {
            let on_x = &table.x;
            let (tag, other, nothing) = (on_x.tag[x], on_x.other[x], on_x.nothing[x]);
            row.fill(1.0);
            exponents.fill(0);
            for (count, i) in stratum.members.clone().enumerate() {
                let [tt, to, tn, oo, on, nn] = relative[i];
                // One allele from X; the second one is `T`, `O` or `N`.
                let with_tag = tag * tt + other * to + nothing * tn;
                let with_other = tag * to + other * oo + nothing * on;
                let with_nothing = tag * tn + other * on + nothing * nn;
                let two_x = tag * with_tag + other * with_other + nothing * with_nothing;
                let p = self.individuals[i].heterogametic;
                multiply(
                    &mut row[..n_y],
                    &table.y,
                    [p * with_tag, p * with_other, p * with_nothing],
                    (1.0 - p) * two_x + FLOOR,
                );
                // With equal frequencies it does not matter where an allele is from.
                row[n_y] *= two_x + FLOOR;
                if count % RESCALE_EVERY == RESCALE_EVERY - 1 {
                    split_exponents(row, exponents);
                }
            }
            split_exponents(row, exponents);
        }
        let top = sums.exponents.iter().copied().fold(i64::MIN, i64::max);
        for (value, &exponent) in sums.likelihood.iter_mut().zip(&sums.exponents) {
            *value *= power_of_two(exponent - top);
        }
        top
    }

    /// Posterior probabilities and shares from the sums over all nodes.
    fn summarize(&self, result: &LatticeSums) -> CopyFit {
        let table = &self.fine;
        let total = (result.evidence.iter().flatten())
            .copied()
            .fold(f64::NEG_INFINITY, log_add_exp_certified);

        let mut posterior = [Sum2::new(); 6];
        let mut p_places = vec![Sum2::new(); self.places.len()];
        for ((evidence, &(copies, _)), p_place) in
            result.evidence.iter().zip(&self.places).zip(&mut p_places)
        {
            for (hypothesis, &evidence) in table.hypotheses.iter().zip(evidence) {
                let p = exp_certified(evidence - total);
                p_place.add(p);
                posterior[table.kind(hypothesis, copies) as usize].add(p);
            }
        }
        let p_places: Vec<f64> = p_places.iter().map(Sum2::value).collect();
        let mode = p_places
            .iter()
            .enumerate()
            .reduce(|best, next| if next.1 > best.1 { next } else { best })
            .map_or(0, |(which, _)| which);

        let [tag_x, square_x, silent_x, tag_y, square_y] =
            result.shares.map(|share| share / result.weight);
        let further = (self.places.iter().zip(&p_places))
            .filter(|((copies, _), _)| *copies > 0)
            .map(|(_, p)| *p);
        CopyFit {
            posterior: posterior.map(|sum| sum.value()),
            further_copies: self.places[mode].0,
            p_further_copies: sum_of(further),
            xz_frequency: tag_x,
            xz_upper95: beta_quantile(tag_x, square_x - tag_x * tag_x, 0.95),
            xz_silent: silent_x,
            yw_frequency: tag_y,
            yw_lower95: beta_quantile(tag_y, square_y - tag_y * tag_y, 0.05),
        }
    }
}

/// Reads of one marker and of the other versions of its sequence.
struct PlaceReads {
    tag: Vec<f64>,
    all: Vec<f64>,
    /// Terms of the log likelihood of the depth that depend on the reads only.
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
            constant.push(sum2(&[
                ln_gamma_certified(n + shape),
                -ln_gamma_certified(shape),
                shape * ln_certified(shape),
                -ln_gamma_certified(t + 1.0),
                -ln_gamma_certified(o + 1.0),
            ]));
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
        let n_covered = rates.len() as f64;
        let (mean_rate, mean_reads) = (sum2(&rates) / n_covered, sum2(&all) / n_covered);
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
    /// Log likelihood of the share of the tag, for each individual. The binomial
    /// coefficient is among the terms of [`PlaceReads::constant`].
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
                let (more, less) = (exp_certified(0.5 * bias), exp_certified(-0.5 * bias));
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
                    log_copies[genotype] = ln_certified(copies[genotype]);
                    first[genotype] = together * seen_tag / copies[genotype];
                    second[genotype] = together * seen_other / copies[genotype];
                    norm[genotype] = ln_beta_certified(first[genotype], second[genotype]);
                }
                let share = place
                    .tag
                    .iter()
                    .zip(&place.all)
                    .map(|(&t, &n)| {
                        let mut value = [0.0; GENOTYPES];
                        for genotype in 0..GENOTYPES {
                            let (of_tag, of_other) = (first[genotype], second[genotype]);
                            value[genotype] =
                                ln_beta_certified(t + of_tag, n - t + of_other) - norm[genotype];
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
        let first_depth = ln_certified(place.rate.0) - ln_certified(further + 2.0) - 1.0;
        let last_depth = ln_certified(place.rate.1) - ln_certified(further.max(1.0)) + 1.0;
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

    fn nodes(&self) -> impl Iterator<Item = Node> {
        let n_bias = self.biases.len();
        (0..self.n_depth).flat_map(move |depth| (0..n_bias).map(move |bias| (depth, bias)))
    }

    fn neighbours(&self, (depth, bias): Node) -> impl Iterator<Item = Node> {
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

    /// Depth at a node, and its logarithm.
    fn depth(&self, node: usize) -> (f64, f64) {
        let log_depth = self.first_depth + node as f64 * self.place.step_depth;
        (exp_certified(log_depth), log_depth)
    }

    /// Log likelihood of the reads of individual `i` in every genotype.
    #[inline(always)]
    fn log_likelihood(
        &self,
        i: usize,
        (depth, log_depth): (f64, f64),
        bias: &BiasNode,
    ) -> [f64; GENOTYPES] {
        let individual = &self.model.individuals[i];
        let shape = self.model.reads.depth_shape;
        let n = self.place.all[i];
        let per_copy = depth * individual.size;
        let log_per_copy = log_depth + individual.log_size;
        let mut value = [0.0; GENOTYPES];
        for genotype in 0..GENOTYPES {
            value[genotype] = self.place.constant[i] + bias.share[i][genotype]
                - (n + shape) * ln_certified(shape + per_copy * bias.copies[genotype])
                + n * (log_per_copy + bias.log_copies[genotype]);
        }
        value
    }

    /// Fill `relative` with the likelihoods relative to the best genotype of
    /// every individual, and `logs` with their logarithms. Returns the log of
    /// what was divided out, with the weight of the bias.
    fn relative_likelihoods(
        &self,
        (depth, bias): Node,
        logs: &mut [[f64; GENOTYPES]],
        relative: &mut [[f64; GENOTYPES]],
    ) -> f64 {
        let depth = self.depth(depth);
        let bias = &self.biases[bias];
        let mut base = Sum2::from_value(bias.log_weight);
        for (i, slot) in logs.iter_mut().enumerate() {
            let value = self.log_likelihood(i, depth, bias);
            let peak = value.into_iter().fold(f64::NEG_INFINITY, f64::max);
            base.add(peak);
            *slot = value.map(|v| v - peak);
        }
        exp_certified_slice(logs.as_flattened(), relative.as_flattened_mut());
        base.value()
    }

    /// Upper bound of the log weight at a node: every individual has the
    /// genotype that explains its reads best.
    fn bound(&self, (depth, bias): Node) -> f64 {
        let depth = self.depth(depth);
        let bias = &self.biases[bias];
        let mut bound = Sum2::from_value(bias.log_weight);
        for i in 0..self.model.individuals.len() {
            let value = self.log_likelihood(i, depth, bias);
            bound.add(value.into_iter().fold(f64::NEG_INFINITY, f64::max));
        }
        bound.value()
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

/// Common frequencies on one chromosome under one assumption.
struct Block {
    carried: Carried,
    rest: Rest,
    /// Their positions among the common frequencies of all assumptions.
    points: Range<usize>,
}

/// Assumption on X and Y together: numbers of blocks in both grids.
struct Hypothesis {
    x: usize,
    y: usize,
    /// False when X and Y have the same frequencies, so that `x == y` and only
    /// the points of X count.
    linked: bool,
    log_prior: f64,
    /// Log number of common frequencies, or of pairs of them.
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

/// Gauss nodes of `Beta(1/2, 1/2)`. They all have the same weight.
fn beta_nodes(n: usize) -> Vec<f64> {
    (1..=n)
        .map(|k| {
            let sine = sinpi_certified((2 * k - 1) as f64 / (4 * n) as f64);
            sine * sine
        })
        .collect()
}

/// How the frequencies of single strata scatter around a common one.
struct Scatter {
    /// Number of common frequencies.
    centres: usize,
    /// For each common frequency the weights of the frequencies 0, all common
    /// ones and 1 in a stratum.
    weights: Vec<f64>,
}

impl Scatter {
    /// Beta distributions around `centres` with the variance `fst q (1 - q)`.
    ///
    /// Each of them is spread over the frequencies by linear interpolation, which
    /// keeps its mean and widens it by a known part. The distribution is narrower
    /// by this part, so that the weights have the wanted variance.
    fn new(centres: &[f64], fst: f64) -> Self {
        let widening = PI * PI / (6 * centres.len() * centres.len()) as f64;
        let fst = (fst - widening) / (1.0 - widening);
        let grid: Vec<f64> = std::iter::once(0.0)
            .chain(centres.iter().copied())
            .chain(std::iter::once(1.0))
            .collect();
        let mut weights = vec![0.0; centres.len() * grid.len()];
        let rows = weights.chunks_mut(grid.len());
        for (k, (&centre, row)) in centres.iter().zip(rows).enumerate() {
            if fst < MIN_FST {
                row[k + 1] = 1.0;
                continue;
            }
            let total = (1.0 - fst) / fst;
            let (a, b) = (centre * total, (1.0 - centre) * total);
            // Mass and first moment of the parts below and above a frequency.
            let parts: Vec<[(f64, f64); 2]> = grid
                .iter()
                .map(|&q| [a, a + 1.0].map(|a| beta_inc_certified(a, b, q, 1.0 - q)))
                .collect();
            let intervals = grid.windows(2).zip(parts.windows(2));
            for (j, (ends, parts)) in intervals.enumerate() {
                let (left, right) = (ends[0], ends[1]);
                // Differences of the smaller parts keep small masses exact.
                let [mass, moment] = [0, 1].map(|which| {
                    let (at_left, at_right) = (parts[0][which], parts[1][which]);
                    if right <= centre {
                        at_right.0 - at_left.0
                    } else {
                        at_left.1 - at_right.1
                    }
                });
                let mass = mass.max(0.0);
                let of_right = ((centre * moment - left * mass) / (right - left)).clamp(0.0, mass);
                row[j] += mass - of_right;
                row[j + 1] += of_right;
            }
        }
        Scatter {
            centres: centres.len(),
            weights,
        }
    }

    /// Weights around the common frequency `k`.
    fn around(&self, k: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let width = self.centres + 2;
        self.weights[k * width..(k + 1) * width]
            .iter()
            .copied()
            .enumerate()
            .filter(|&(_, weight)| weight > 0.0)
    }
}

/// Frequencies on one kind of chromosome at which the likelihood is summed.
///
/// All assumptions share the grid. It has the frequency of the tag, and the share
/// of silent chromosomes among those without it, both from 0 to 1. The last point
/// stands for chromosomes that all carry the tag. Averages over the frequencies of
/// a stratum turn this grid into one of common frequencies, with the same number
/// of points.
struct Grid {
    tag: Vec<f64>,
    other: Vec<f64>,
    nothing: Vec<f64>,
    tag_scatter: Scatter,
    silent_scatter: Scatter,
    blocks: Vec<Block>,
}

impl Grid {
    fn new(frequency_nodes: usize, silent_nodes: usize, fst: f64) -> Self {
        let (tags, silent) = (beta_nodes(frequency_nodes), beta_nodes(silent_nodes));
        let mut grid = Grid {
            tag: Vec::new(),
            other: Vec::new(),
            nothing: Vec::new(),
            tag_scatter: Scatter::new(&tags, fst),
            silent_scatter: Scatter::new(&silent, fst),
            blocks: Vec::new(),
        };
        for tag in std::iter::once(0.0).chain(tags) {
            for share in std::iter::once(0.0)
                .chain(silent.iter().copied())
                .chain(std::iter::once(1.0))
            {
                grid.add_point(tag, share);
            }
        }
        grid.add_point(1.0, 0.0);

        let mut first = 0;
        for (carried, rest, points) in [
            (Carried::None, Rest::Other, 1),
            (Carried::None, Rest::Nothing, 1),
            (Carried::None, Rest::Both, silent_nodes),
            (Carried::Some, Rest::Other, frequency_nodes),
            (Carried::Some, Rest::Nothing, frequency_nodes),
            (Carried::Some, Rest::Both, frequency_nodes * silent_nodes),
            (Carried::All, Rest::Other, 1),
        ] {
            grid.blocks.push(Block {
                carried,
                rest,
                points: first..first + points,
            });
            first += points;
        }
        debug_assert_eq!(first, grid.len());
        grid
    }

    fn add_point(&mut self, tag: f64, silent: f64) {
        self.tag.push(tag);
        self.other.push((1.0 - tag) * (1.0 - silent));
        self.nothing.push((1.0 - tag) * silent);
    }

    /// Number of points of the grid, and of common frequencies.
    fn len(&self) -> usize {
        self.tag.len()
    }

    /// Points of the grid at which neither a version nor silence is excluded.
    fn inner(&self) -> impl Iterator<Item = usize> {
        let (tags, silent) = (self.tag_scatter.centres, self.silent_scatter.centres);
        (1..=tags).flat_map(move |j| (1..=silent).map(move |m| j * (silent + 2) + m))
    }

    /// Numbers of the blocks in which this many chromosomes carry the tag.
    fn blocks_with(&self, carried: Carried) -> Vec<usize> {
        (0..self.blocks.len())
            .filter(|&block| self.blocks[block].carried == carried)
            .collect()
    }

    /// Average the rows of a matrix, one for each point of the grid, over the
    /// frequencies of a stratum. The result has one row for each common
    /// frequency, in the order of the blocks.
    fn average(&self, rows: &[f64], averages: &mut [f64], buffer: &mut Vec<f64>) {
        let columns = rows.len() / self.len();
        let (tags, silent) = (self.tag_scatter.centres, self.silent_scatter.centres);
        let row = |point: usize| &rows[point * columns..(point + 1) * columns];
        // Rows with the frequency `j` of the tag and the silent share number `m`.
        let at = |j: usize, m: usize| {
            if j > tags {
                row(self.len() - 1)
            } else {
                row(j * (silent + 2) + m)
            }
        };
        buffer.clear();
        buffer.resize((tags + 1) * silent * columns, 0.0);
        for (slot, to) in buffer.chunks_mut(columns).enumerate() {
            for (m, weight) in self.silent_scatter.around(slot % silent) {
                add_scaled(to, at(slot / silent, m), weight);
            }
        }
        averages.fill(0.0);
        for block in &self.blocks {
            let to = &mut averages[block.points.start * columns..block.points.end * columns];
            for (point, to) in to.chunks_mut(columns).enumerate() {
                match (block.carried, block.rest) {
                    (Carried::All, _) => to.copy_from_slice(at(tags + 1, 0)),
                    (Carried::None, Rest::Other) => to.copy_from_slice(at(0, 0)),
                    (Carried::None, Rest::Nothing) => to.copy_from_slice(at(0, silent + 1)),
                    (Carried::None, Rest::Both) => {
                        to.copy_from_slice(&buffer[point * columns..(point + 1) * columns]);
                    }
                    (Carried::Some, Rest::Both) => {
                        for (j, weight) in self.tag_scatter.around(point / silent) {
                            let first = (j * silent + point % silent) * columns;
                            let from = if j > tags {
                                at(j, 0)
                            } else {
                                &buffer[first..first + columns]
                            };
                            add_scaled(to, from, weight);
                        }
                    }
                    (Carried::Some, rest) => {
                        let m = if rest == Rest::Other { 0 } else { silent + 1 };
                        for (j, weight) in self.tag_scatter.around(point) {
                            add_scaled(to, at(j, m), weight);
                        }
                    }
                }
            }
        }
    }
}

/// Frequencies on X and Y, and the assumptions on both together.
struct FrequencyTable {
    x: Grid,
    y: Grid,
    hypotheses: Vec<Hypothesis>,
}

impl FrequencyTable {
    /// Add every assumption with its prior probability.
    fn with_hypotheses(mut self, linked: f64) -> Self {
        let size = |grid: &Grid, block: usize| grid.blocks[block].points.len() as f64;
        for (on_x, on_y) in LINKED_PATTERNS {
            let (x_blocks, y_blocks) = (self.x.blocks_with(on_x), self.y.blocks_with(on_y));
            let prior = linked / (LINKED_PATTERNS.len() * x_blocks.len() * y_blocks.len()) as f64;
            for &x in &x_blocks {
                for &y in &y_blocks {
                    self.hypotheses.push(Hypothesis {
                        x,
                        y,
                        linked: true,
                        log_prior: ln_certified(prior),
                        log_cells: ln_certified(size(&self.x, x) * size(&self.y, y)),
                    });
                }
            }
        }
        let shared = self.x.blocks_with(Carried::Some);
        for &block in &shared {
            self.hypotheses.push(Hypothesis {
                x: block,
                y: block,
                linked: false,
                log_prior: ln_certified((1.0 - linked) / shared.len() as f64),
                log_cells: ln_certified(size(&self.x, block)),
            });
        }
        self
    }

    /// Shares of the chromosomes of a stratum when nothing is excluded, from its
    /// likelihood at every pair of points.
    fn shares(&self, likelihood: &[f64]) -> Shares {
        let mut sum = 0.0;
        let mut shares = [0.0; 5];
        let columns = self.y.len() + 1;
        for x in self.x.inner() {
            let row = &likelihood[x * columns..(x + 1) * columns];
            let (mut of_row, mut tag_y, mut square_y) = (0.0, 0.0, 0.0);
            for y in self.y.inner() {
                let (value, tag) = (row[y], self.y.tag[y]);
                of_row += value;
                tag_y += value * tag;
                square_y += value * tag * tag;
            }
            let tag = self.x.tag[x];
            let parts = [
                tag * of_row,
                tag * tag * of_row,
                self.x.nothing[x] * of_row,
                tag_y,
                square_y,
            ];
            for (share, part) in shares.iter_mut().zip(parts) {
                *share += part;
            }
            sum += of_row;
        }
        shares.map(|share| share / sum)
    }

    /// Kind of marker that a hypothesis describes.
    fn kind(&self, hypothesis: &Hypothesis, further_copies: u32) -> MarkerKind {
        if !hypothesis.linked {
            return MarkerKind::Unlinked;
        }
        let (x, y) = (&self.x.blocks[hypothesis.x], &self.y.blocks[hypothesis.y]);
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
        let (x, y) = (&self.x.blocks[hypothesis.x], &self.y.blocks[hypothesis.y]);
        let (sum, exponent) = if hypothesis.linked {
            let n = self.x.len();
            let sum: f64 = (y.points.clone())
                .map(|row| {
                    let row = &sums.common[row * n..(row + 1) * n];
                    row[x.points.clone()].iter().sum::<f64>()
                })
                .sum();
            (sum, sums.common_exponent)
        } else {
            let sum = sums.same[x.points.clone()].iter().sum();
            (sum, sums.same_exponent)
        };
        if sum == 0.0 {
            return f64::NEG_INFINITY;
        }
        let mut evidence = Sum2::from_value(base);
        evidence.add(hypothesis.log_prior);
        evidence.add(-hypothesis.log_cells);
        evidence.add(ln_certified(sum));
        evidence.add_prod(exponent as f64, LN_2);
        evidence.value()
    }

    /// Log weight of one node over all hypotheses.
    fn log_total(&self, sums: &TableSums, base: f64) -> f64 {
        self.hypotheses
            .iter()
            .map(|hypothesis| self.log_evidence(hypothesis, sums, base))
            .fold(f64::NEG_INFINITY, log_add_exp_certified)
    }
}

/// `to += weight * from`.
#[inline(always)]
fn add_scaled(to: &mut [f64], from: &[f64], weight: f64) {
    for (to, from) in to.iter_mut().zip(from) {
        *to += weight * from;
    }
}

/// `2^exponent` for `exponent <= 1023`, and zero below the normal range.
#[inline(always)]
fn power_of_two(exponent: i64) -> f64 {
    f64::from_bits(((exponent.max(-1023) + 1023) as u64) << 52)
}

/// Binary exponent of a positive normal value.
#[inline(always)]
fn exponent_of(value: f64) -> i64 {
    ((value.to_bits() >> 52) & 0x7ff) as i64 - 1023
}

/// Move the binary exponents of positive normal values into `exponents`, which
/// leaves values between 1 and 2.
#[inline(always)]
fn split_exponents(values: &mut [f64], exponents: &mut [i64]) {
    for (value, exponent) in values.iter_mut().zip(exponents) {
        *exponent += exponent_of(*value);
        *value = f64::from_bits((value.to_bits() & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    }
}

/// Multiply `product` by `factor` and move the exponent of the largest value into
/// `exponent`. Values far below it become zero.
fn multiply_all(product: &mut [f64], factor: &[f64], exponent: &mut i64) {
    let mut largest = 0.0_f64;
    for (product, factor) in product.iter_mut().zip(factor) {
        *product *= factor;
        largest = largest.max(*product);
    }
    if largest > 0.0 {
        let shift = exponent_of(largest);
        let scale = power_of_two(-shift);
        product.iter_mut().for_each(|value| *value *= scale);
        *exponent += shift;
    }
}

/// Multiply a row, with one value for each point of Y, by the likelihood of one
/// individual.
#[inline(always)]
fn multiply(row: &mut [f64], on_y: &Grid, from_y: [f64; 3], from_two_x: f64) {
    let [with_tag, with_other, with_nothing] = from_y;
    for (((value, &tag), &other), &nothing) in row
        .iter_mut()
        .zip(&on_y.tag)
        .zip(&on_y.other)
        .zip(&on_y.nothing)
    {
        *value *= with_tag * tag + with_other * other + with_nothing * nothing + from_two_x;
    }
}

/// Quantile of the beta distribution with a given mean and variance.
fn beta_quantile(mean: f64, variance: f64, p: f64) -> f64 {
    let total = (mean * (1.0 - mean) / variance - 1.0).max(1e-3);
    let (a, b) = (mean * total, (1.0 - mean) * total);
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if beta_inc_certified(a, b, middle, 1.0 - middle).0 < p {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

/// Means of the share of X with the tag, its square, the share of X without
/// reads, the share of Y with the tag, and its square.
type Shares = [f64; 5];

/// Sums over a frequency table at one node, and the buffers to fill them.
struct TableSums {
    /// Likelihood of one stratum at every pair of points, rows for X and columns
    /// for Y. One more column has Y chromosomes with the frequencies of X.
    likelihood: Vec<f64>,
    exponents: Vec<i64>,
    averages: Vec<f64>,
    turned: Vec<f64>,
    buffer: Vec<f64>,
    /// Likelihood of all strata at every pair of common frequencies, rows for Y
    /// and columns for X, in units of `2^common_exponent`.
    common: Vec<f64>,
    common_exponent: i64,
    /// Likelihood of all strata when X and Y have the same frequencies, in units
    /// of `2^same_exponent`.
    same: Vec<f64>,
    same_exponent: i64,
    /// Shares of the chromosomes of all strata together.
    shares: Shares,
}

impl TableSums {
    fn new(table: &FrequencyTable) -> Self {
        let (n_x, n_y) = (table.x.len(), table.y.len());
        TableSums {
            likelihood: vec![1.0; n_x * (n_y + 1)],
            exponents: vec![0; n_x * (n_y + 1)],
            averages: vec![0.0; n_x * (n_y + 1)],
            turned: vec![0.0; n_x * (n_y + 1)],
            buffer: Vec::new(),
            common: vec![1.0; n_x * n_y],
            common_exponent: 0,
            same: vec![1.0; n_x],
            same_exponent: 0,
            shares: [0.0; 5],
        }
    }
}

/// Sums over the lattices of depth and bias.
struct LatticeSums {
    /// Log evidence of each hypothesis with all priors, for each number of
    /// further copies.
    evidence: Vec<Vec<f64>>,
    /// Sum of the shares with the posterior weights of the nodes, and the sum of
    /// these weights, both in units of `exp(log_scale)`.
    shares: Shares,
    weight: f64,
    log_scale: f64,
}

impl LatticeSums {
    fn new(table: &FrequencyTable, lattices: usize) -> Self {
        LatticeSums {
            evidence: vec![vec![f64::NEG_INFINITY; table.hypotheses.len()]; lattices],
            shares: [0.0; 5],
            weight: 0.0,
            log_scale: f64::NEG_INFINITY,
        }
    }

    /// Add one node of the lattice number `which`.
    fn add(&mut self, table: &FrequencyTable, which: usize, sums: &TableSums, base: f64) {
        let mut log_weight = f64::NEG_INFINITY;
        for (slot, hypothesis) in self.evidence[which].iter_mut().zip(&table.hypotheses) {
            let here = table.log_evidence(hypothesis, sums, base);
            *slot = log_add_exp_certified(*slot, here);
            log_weight = log_add_exp_certified(log_weight, here);
        }
        if log_weight > self.log_scale {
            let shrink = exp_certified(self.log_scale - log_weight);
            self.shares.iter_mut().for_each(|share| *share *= shrink);
            self.weight *= shrink;
            self.log_scale = log_weight;
        }
        let weight = exp_certified(log_weight - self.log_scale);
        for (share, here) in self.shares.iter_mut().zip(sums.shares) {
            *share += weight * here;
        }
        self.weight += weight;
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

    const TO: usize = 1;
    const TN: usize = 2;
    const OO: usize = 3;
    const NN: usize = 5;

    /// What X and Y carry, and whether the tag is linked to sex.
    type Assumption = ((Carried, Rest), (Carried, Rest), bool);

    /// Individuals whose sex is certain, the first half of them females.
    fn certain_sexes(individuals: usize, strata: Vec<Vec<usize>>, strata_fst: f64) -> Cohort {
        let sure = 1e-15;
        Cohort {
            library_size: vec![1.0; individuals],
            heterogametic: (0..individuals)
                .map(|i| {
                    if 2 * i < individuals {
                        sure
                    } else {
                        1.0 - sure
                    }
                })
                .collect(),
            strata,
            strata_fst,
        }
    }

    /// Evidence for some assumptions, without their prior, when all females have
    /// one genotype and all males another one.
    fn certain_evidence<const N: usize>(
        cohort: &Cohort,
        integration: Integration,
        (females, males): (usize, usize),
        assumptions: [Assumption; N],
    ) -> [f64; N] {
        let model = CopyModel::new(
            ReadModel::copies_v1(),
            &CopyPriors::copies_v1(),
            cohort,
            integration,
        )
        .unwrap();
        let table = &model.fine;
        let mut sums = TableSums::new(table);
        let relative: Vec<[f64; GENOTYPES]> = (model.individuals.iter())
            .map(|individual| {
                let mut value = [0.0; GENOTYPES];
                let is_male = individual.heterogametic > 0.5;
                value[if is_male { males } else { females }] = 1.0;
                value
            })
            .collect();
        model.sum_table(table, &relative, &mut sums);
        assumptions.map(|(x, y, linked)| {
            let hypothesis = (table.hypotheses.iter())
                .find(|h| {
                    let (on_x, on_y) = (&table.x.blocks[h.x], &table.y.blocks[h.y]);
                    h.linked == linked
                        && (on_x.carried, on_x.rest) == x
                        && (on_y.carried, on_y.rest) == y
                })
                .unwrap();
            (table.log_evidence(hypothesis, &sums, 0.0) - hypothesis.log_prior).exp()
        })
    }

    /// Evidence that six females `OO` and six males `TO` give to four assumptions:
    /// the tag is on every Y, on some Y, on every Y and some X, or at the same
    /// frequency on both. All other chromosomes carry another version.
    fn y_version_evidence(strata: Vec<Vec<usize>>, strata_fst: f64) -> [f64; 4] {
        let integration = Integration {
            frequency_nodes: 13,
            silent_nodes: 3,
            window: f64::INFINITY,
        };
        let with_version = |x: Carried, y: Carried, linked: bool| -> Assumption {
            ((x, Rest::Other), (y, Rest::Other), linked)
        };
        certain_evidence(
            &certain_sexes(12, strata, strata_fst),
            integration,
            (OO, TO),
            [
                with_version(Carried::None, Carried::All, true),
                with_version(Carried::None, Carried::Some, true),
                with_version(Carried::Some, Carried::All, true),
                with_version(Carried::Some, Carried::Some, false),
            ],
        )
    }

    #[test]
    fn sums_over_frequencies_are_beta_functions_when_genotypes_are_certain() {
        let unit = beta(0.5, 0.5);
        let expected = [
            // Six females `OO` and six males `TO` are certain.
            (1.0, "only and every Y"),
            (beta(6.5, 0.5) / unit, "only Y"),
            // The 18 X chromosomes carry `O` at the frequency `1 - x`.
            (beta(0.5, 18.5) / unit, "some X"),
            // `2q(1 - q)` for every male and `(1 - q)^2` for every female.
            (64.0 * beta(6.5, 18.5) / unit, "same frequency"),
        ];
        // Strata with an `F_ST` of zero are one population.
        let halves = vec![(0..12).step_by(2).collect(), (1..12).step_by(2).collect()];
        for (strata, fst) in [(vec![(0..12).collect()], 0.3), (halves, 0.0)] {
            for (value, (expected, what)) in y_version_evidence(strata, fst).iter().zip(expected) {
                assert_close(*value, expected, 1e-12, what);
            }
        }
    }

    #[test]
    fn the_nodes_resolve_rare_versions_in_a_large_population() {
        // 75 females `NN` and 75 males `TN`: 225 X chromosomes that give no reads.
        let cohort = certain_sexes(150, vec![(0..150).collect()], 0.0);
        let every_y = (Carried::All, Rest::Other);
        let values = certain_evidence(
            &cohort,
            Integration::for_cohort(&cohort),
            (NN, TN),
            [
                ((Carried::None, Rest::Both), every_y, true),
                ((Carried::Some, Rest::Nothing), every_y, true),
            ],
        );
        let expected = beta(0.5, 225.5) / beta(0.5, 0.5);
        assert_close(values[0], expected, 1e-4, "another version on some X");
        assert_close(values[1], expected, 1e-4, "the tag on some X");
    }

    #[test]
    fn related_strata_share_their_common_frequency() {
        // Three strata with two females and two males each.
        let strata: Vec<Vec<usize>> = (0..3).map(|s| (s..12).step_by(3).collect()).collect();
        for fst in [0.03, 0.1, 0.3] {
            let total = (1.0 - fst) / fst;
            // The probability that a stratum shows `k` times the one and `n` times
            // the other version, around the common frequency `q`.
            let of_stratum = |q: f64, k: i32, n: i32| -> f64 {
                let rising = |start: f64, steps: i32| -> f64 {
                    (0..steps).map(|step| start + f64::from(step)).product()
                };
                rising(q * total, k) * rising((1.0 - q) * total, n) / rising(total, k + n)
            };
            let over_common = |k: i32, n: i32| -> f64 {
                let nodes = beta_nodes(400);
                nodes
                    .iter()
                    .map(|&q| of_stratum(q, k, n).powi(3))
                    .sum::<f64>()
                    / 400.0
            };
            let expected = [
                (1.0, "only and every Y"),
                (over_common(2, 0), "only Y"),
                (over_common(0, 6), "some X"),
                (64.0 * over_common(2, 6), "same frequency"),
            ];
            let values = y_version_evidence(strata.clone(), fst);
            for (value, (expected, what)) in values.iter().zip(expected) {
                assert_close(*value, expected, 0.01, &format!("{what}, F_ST {fst}"));
            }
        }
    }

    #[test]
    fn frequencies_of_strata_scatter_around_the_common_one() {
        let centres = beta_nodes(14);
        for fst in [0.0, 0.02, 0.1, 0.4] {
            let scatter = Scatter::new(&centres, fst);
            for (k, &centre) in centres.iter().enumerate() {
                let mean = |f: &dyn Fn(f64) -> f64| -> f64 {
                    let frequency = |j: usize| match j {
                        0 => 0.0,
                        15 => 1.0,
                        j => centres[j - 1],
                    };
                    (scatter.around(k))
                        .map(|(j, weight)| weight * f(frequency(j)))
                        .sum()
                };
                assert_close(mean(&|_| 1.0), 1.0, 1e-12, "sum");
                assert_close(mean(&|q| q), centre, 1e-12, "mean");
                let unit = centre * (1.0 - centre);
                let measured = mean(&|q| (q - centre).powi(2)) / unit;
                assert!(measured <= 1.001 * fst, "{measured}, F_ST {fst}");
                assert!(measured >= 0.9 * fst, "{measured}, F_ST {fst}");
            }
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
                1.6673104483159156e-60,
                0.8337161332555887,
                0.0009525063978299651,
                0.16230420695923797,
                5.351272863844471e-7,
                0.0030266182600570454,
            ],
            further_copies: 0,
            numbers: [
                0.0011760119069538458,
                0.0596549692916469,
                0.17302439535544437,
                0.07628410984996196,
                0.8760886542743973,
                0.6575585916935223,
            ],
        },
        Reference {
            name: "shared with X",
            tag: [7, 12, 20, 13, 0, 11, 9, 12, 16, 0, 11, 0],
            other: [8, 13, 0, 15, 18, 12, 6, 17, 20, 9, 12, 19],
            kind: MarkerKind::Unlinked,
            posterior: [
                3.727006503438167e-69,
                0.005262481797470178,
                1.0242592593205274e-8,
                0.16921235371020693,
                3.992037187284133e-5,
                0.8254852338778574,
            ],
            further_copies: 0,
            numbers: [
                7.495319054961504e-6,
                0.2070832158194927,
                0.3978687091455792,
                0.0744462541512923,
                0.8419606530456509,
                0.5569951038250134,
            ],
        },
        Reference {
            name: "no other version",
            tag: [6, 12, 9, 0, 0, 10, 7, 14, 15, 0, 0, 0],
            other: [0; 12],
            kind: MarkerKind::YwOnly,
            posterior: [
                0.6953297420974411,
                0.11597241903360386,
                6.557474263151509e-20,
                0.17527569178092545,
                7.150780839942867e-7,
                0.013421432009945562,
            ],
            further_copies: 0,
            numbers: [
                3.5289564612439507e-16,
                0.0872273481855203,
                0.24695033146072165,
                0.8480596739362015,
                0.8752828856641022,
                0.655794256476916,
            ],
        },
        Reference {
            name: "further copies",
            tag: [5, 9, 8, 0, 0, 10, 6, 12, 14, 0, 0, 0],
            other: [50, 88, 70, 130, 75, 90, 60, 120, 150, 45, 110, 85],
            kind: MarkerKind::YwRepeat,
            posterior: [
                2.3471105398188284e-25,
                1.670293274352673e-9,
                0.8311826918823809,
                0.16483657899527482,
                1.2131643080992079e-6,
                0.003979514287742901,
            ],
            further_copies: 8,
            numbers: [
                0.9999999979988898,
                0.06881484519009155,
                0.19988917799198894,
                0.4350743183393501,
                0.8657195158365147,
                0.6257344552323889,
            ],
        },
        Reference {
            name: "not linked",
            tag: [8, 0, 10, 14, 7, 0, 6, 13, 15, 5, 0, 9],
            other: [7, 20, 0, 13, 9, 19, 7, 0, 16, 0, 22, 10],
            kind: MarkerKind::Unlinked,
            posterior: [
                2.656535104255473e-48,
                2.658072852839514e-8,
                1.5936718001439797e-15,
                0.0004600936262975802,
                0.00013976393666828758,
                0.9994001158563041,
            ],
            further_copies: 0,
            numbers: [
                1.1891979180026664e-7,
                0.4530186619660479,
                0.6757757436144697,
                0.09343067296484275,
                0.4568007045787614,
                0.11381898276250287,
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
            strata_fst: 0.25,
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
            strata_fst: 0.01,
        }
    }

    fn model_of(cohort: &Cohort) -> CopyModel {
        CopyModel::new(
            ReadModel::copies_v1(),
            &CopyPriors::copies_v1(),
            cohort,
            Integration::for_cohort(cohort),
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
        // Sixty X without reads leave room for a rare version of the place, and
        // for a rare carrier of the tag.
        let rare = beta(0.5, 60.5) / beta(0.5, 0.5);
        let without_reads = (1.0 + rare).powi(-2);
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
            let least = if kind == MarkerKind::YwOnly {
                without_reads
            } else {
                1.0
            };
            assert!(p > 0.9 * least, "{kind:?}: {fit:?}");
            assert!(p < 1.05 * least, "{kind:?}: {fit:?}");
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
    fn shares_are_averages_over_strata_that_differ() {
        // The tag is on every Y. Seven in ten X carry it in one stratum, none in
        // the other one, and all other X have another version.
        let cohort = Cohort {
            strata_fst: 0.3,
            ..forty()
        };
        let on_x = |i: usize| -> f64 {
            match (i % 2, i < 20) {
                (1, _) => 0.0,
                (_, true) => [2.0, 1.0, 2.0, 1.0, 2.0, 1.0, 2.0, 1.0, 2.0, 0.0][i / 2],
                (_, false) => f64::from(![22, 28, 34].contains(&i)),
            }
        };
        let tag = reads(&cohort, |i| on_x(i) + f64::from(i >= 20));
        let other = reads(&cohort, |i| if i < 20 { 2.0 } else { 1.0 } - on_x(i));
        let fit = model_of(&cohort).fit(&tag, &other).unwrap();
        assert_eq!(fit.best().0, MarkerKind::XzShared, "{fit:?}");
        assert!((fit.xz_frequency - 21.0 / 60.0).abs() < 0.03, "{fit:?}");
        assert!(fit.xz_upper95 > 0.4 && fit.xz_upper95 < 0.5, "{fit:?}");
        assert!(fit.xz_silent < 0.06, "{fit:?}");
        assert!(fit.yw_frequency > 0.9, "{fit:?}");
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
            strata_fst: cohort.strata_fst,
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
            CopyModel::new(reads, priors, cohort, Integration::for_cohort(cohort)).err()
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
        let unrelated = Cohort {
            strata_fst: 1.0,
            ..cohort.clone()
        };
        assert!(build(&unrelated, reads, &priors).is_some());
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
