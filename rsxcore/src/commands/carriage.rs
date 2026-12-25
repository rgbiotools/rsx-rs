// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `carriage` command: a test of association that asks who *carries* a marker, not who shows it.
//!
//! The other tests take a marker without reads for a missing marker. In shallow individuals,
//! and in libraries that lose fragments of some lengths, this is wrong. When one group was
//! sequenced in such a library, thousands of markers look linked to the group; when both were,
//! markers that are linked are missed.
//!
//! [`crate::exposure`] learns how many reads a carrier should show. Here every marker gets a
//! model of two parts. An individual carries the marker with a probability \\(p_i\\), and
//! then its reads follow a negative binomial distribution with the mean \\(\mu_{im}\\) of the
//! exposure. If it does not carry it, only stray reads appear. The carriage is not observed,
//! so its probability comes out of an EM algorithm:
//!
//! \\[ \operatorname{logit} p_i = \alpha_{k(i)} + \beta g_i, \quad g_i = \pm\tfrac12 \\]
//!
//! with a separate \\(\alpha_k\\) for each stratum \\(k\\). The likelihood ratio of
//! \\(\beta \ne 0\\) against \\(\beta = 0\\) has one degree of freedom. The loads of the marker
//! are integrated out by a Laplace approximation, and the size of the negative binomial and the
//! component of the prior by a sum. Individuals who could not have shown the marker then add
//! nothing to the statistic. When every individual could, it is the G statistic of the table
//! of presence.

use crate::commands::cmh::load_popmap_and_strata;
use crate::exposure::{
    Exposure, ExposureOptions, LoadPrior, SIZES, accumulate, cholesky, cholesky_solve,
};
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::source::MarkerStream;
use crate::stats::{self, Cg};
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

/// Stray reads of an individual without the marker, as a share of the reads of a carrier.
const STRAY_SHARE: f64 = 0.004;
/// Stray reads that do not depend on the depth of the marker.
const STRAY_FLOOR: f64 = 0.003;
/// A marker needs reads in this many individuals to be fitted.
const LEAST_CARRIERS: usize = 4;
/// Bound of the logit of a probability of carriage.
const LOGIT: f64 = 13.0;
/// Weak penalty that keeps the logistic coefficients finite.
const RIDGE: f64 = 1e-3;
const MAX_ROUNDS: usize = 80;
const TOLERANCE: f64 = 1e-6;

/// Arguments for `carriage`.
#[derive(Clone, Debug)]
pub struct CarriageParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map: `individual`, `group` and an optional third column with the
    /// stratum.
    pub popmap_file_path: String,
    /// Optional separate TSV (`individual`, `stratum`).
    pub strata_file_path: Option<String>,
    /// Path of the TSV output file to write.
    pub output_file_path: String,
    /// Optional TSV with the probability of carriage of each individual.
    pub carriers_file_path: Option<String>,
    /// Optional TSV with the size factor and the axes of each individual.
    pub exposure_file_path: Option<String>,
    /// Depth at or above which an individual counts as showing a marker.
    pub min_depth: u16,
    /// Level of the Bonferroni-corrected and of the BH-adjusted p-value.
    pub threshold: f64,
    /// Markers are fitted when a plain test at either depth gives a lower p-value than this.
    pub screen: f64,
    /// Settings of the exposure model.
    pub exposure: ExposureOptions,
    /// Emit every fitted marker.
    pub emit_all: bool,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

/// The compared individuals.
struct Design {
    /// Column of each individual in the depth table
    columns: Vec<usize>,
    /// +1/2 in the first group and -1/2 in the second
    contrast: Vec<f64>,
    stratum: Vec<usize>,
    n_strata: usize,
    log_size: Vec<f64>,
    /// One and the axes, `n * q`
    x: Vec<f64>,
    q: usize,
}

/// What the probability of carriage may be.
#[derive(Clone, Copy, PartialEq)]
enum Model {
    /// The same in both groups of a stratum
    Null,
    /// Different by a common log odds ratio
    Free,
    /// One in the group with this sign and zero in the other
    Complete(f64),
}

/// Parameters of a marker and the responses of its individuals.
#[derive(Clone)]
struct State {
    theta: Vec<f64>,
    alpha: Vec<f64>,
    beta: f64,
    carriage: Vec<f64>,
}

/// Terms of the likelihood that do not change during the fit.
struct Reads<'a> {
    depth: &'a [f64],
    /// Logarithm of the factorial of the depth
    factorial: &'a [f64],
    /// Constant of the negative binomial distribution
    constant: &'a [f64],
    size: f64,
}

/// Result for one marker.
#[derive(Clone, Debug)]
pub struct CarriageFit {
    /// Likelihood ratio statistic of association, one degree of freedom.
    pub statistic: f64,
    /// Common log odds ratio of carriage between the groups.
    pub log_odds: f64,
    /// Reads of a carrier in a library of typical size.
    pub depth: f64,
    /// Likelihood ratio statistic against complete linkage.
    pub complete: f64,
    /// Probability that each individual carries the marker.
    pub carriage: Vec<f64>,
}

#[inline]
fn ln_add(a: f64, b: f64) -> f64 {
    let (high, low) = if a > b { (a, b) } else { (b, a) };
    high + (low - high).exp().ln_1p()
}

fn ln_sum(values: impl Iterator<Item = f64> + Clone) -> f64 {
    let top = values.clone().fold(f64::NEG_INFINITY, f64::max);
    top + values.map(|value| (value - top).exp()).sum::<f64>().ln()
}

impl Design {
    fn len(&self) -> usize {
        self.columns.len()
    }

    fn logit(&self, i: usize, state: &State, model: Model) -> f64 {
        match model {
            Model::Complete(sign) => LOGIT * (sign * self.contrast[i]).signum(),
            _ => {
                (state.alpha[self.stratum[i]] + state.beta * self.contrast[i]).clamp(-LOGIT, LOGIT)
            }
        }
    }

    /// Start of the EM algorithm: whoever has two reads carries the marker.
    fn start(&self, depth: &[f64]) -> State {
        let mut sums = vec![[0.0f64; 2]; self.n_strata];
        let (mut reads, mut carriers) = (0.0, 0.0);
        for (i, &y) in depth.iter().enumerate() {
            let own = &mut sums[self.stratum[i]];
            own[1] += 1.0;
            if y >= 2.0 {
                own[0] += 1.0;
                carriers += 1.0;
                reads += y * (-self.log_size[i]).exp();
            }
        }
        let mut theta = vec![0.0; self.q];
        theta[0] = (reads / f64::max(carriers, 1.0)).max(0.3).ln();
        State {
            theta,
            alpha: sums
                .iter()
                .map(|sum| logit(sum[0] / sum[1], 0.03))
                .collect(),
            beta: 0.0,
            carriage: vec![0.0; self.len()],
        }
    }

    /// Two Newton steps of the logistic regression on the responses.
    fn logistic(&self, state: &mut State, free: bool) {
        let k = self.n_strata;
        for _ in 0..2 {
            let mut grad: Vec<f64> = state.alpha.iter().map(|alpha| -RIDGE * alpha).collect();
            let mut hess = vec![RIDGE; k];
            let mut cross = vec![0.0; k];
            let (mut grad_beta, mut hess_beta) = (-RIDGE * state.beta, RIDGE);
            for (i, &carriage) in state.carriage.iter().enumerate() {
                let (g, s) = (self.contrast[i], self.stratum[i]);
                let p = 1.0 / (1.0 + (-self.logit(i, state, Model::Free)).exp());
                let v = (p * (1.0 - p)).max(1e-9);
                let rest = carriage - p;
                grad[s] += rest;
                hess[s] += v;
                if free {
                    cross[s] += v * g;
                    grad_beta += rest * g;
                    hess_beta += v * g * g;
                }
            }
            let mut step = 0.0;
            if free {
                for s in 0..k {
                    grad_beta -= cross[s] * grad[s] / hess[s];
                    hess_beta -= cross[s] * cross[s] / hess[s];
                }
                step = (grad_beta / hess_beta.max(1e-6)).clamp(-3.0, 3.0);
                state.beta = (state.beta + step).clamp(-14.0, 14.0);
            }
            for s in 0..k {
                let own = ((grad[s] - cross[s] * step) / hess[s]).clamp(-3.0, 3.0);
                state.alpha[s] = (state.alpha[s] + own).clamp(-12.0, 12.0);
            }
        }
    }

    /// EM algorithm. Returns the logarithm of the likelihood without the loads.
    fn fit(&self, reads: &Reads, prior: &LoadPrior, model: Model, state: &mut State) -> f64 {
        let (n, q, r) = (self.len(), self.q, self.q - 1);
        let mut hess = vec![0.0; q * q];
        let mut grad = vec![0.0; q];
        let ln_size = reads.size.ln();
        let mut last = f64::NEG_INFINITY;
        for round in 1.. {
            hess.fill(0.0);
            grad.fill(0.0);
            let mut total = 0.0;
            for i in 0..n {
                let x = &self.x[i * q..(i + 1) * q];
                let y = reads.depth[i];
                let linear: f64 = x.iter().zip(&state.theta).map(|(x, t)| x * t).sum();
                let eta = (self.log_size[i] + linear).clamp(-8.0, 12.0);
                let mean = eta.exp();
                let spread = (mean / reads.size).ln_1p();
                let with = reads.constant[i] - reads.size * spread + y * (eta - ln_size - spread);
                let stray = STRAY_SHARE * mean + STRAY_FLOOR;
                let without = y * stray.ln() - stray - reads.factorial[i];
                let logit = self.logit(i, state, model);
                let with = with - (-logit).exp().ln_1p();
                let own = ln_add(with, without - logit.exp().ln_1p());
                let carriage = (with - own).exp();
                state.carriage[i] = carriage;
                total += own;
                let ratio = carriage / (1.0 + mean / reads.size);
                accumulate(&mut hess, &mut grad, x, ratio * mean, ratio * (y - mean));
            }
            hess[0] += 1e-4;
            grad[0] -= 1e-4 * state.theta[0];
            let mut penalty = 0.0;
            for a in 0..r {
                let mut own = 0.0;
                for b in 0..r {
                    own += prior.precision[a * r + b] * state.theta[b + 1];
                    if b <= a {
                        hess[(a + 1) * q + b + 1] += prior.precision[a * r + b];
                    }
                }
                grad[a + 1] -= own;
                penalty += own * state.theta[a + 1];
            }
            total -= 0.5 * penalty;
            if round == MAX_ROUNDS || (round > 5 && (total - last).abs() < TOLERANCE) {
                let mut inner: Vec<f64> = (1..q)
                    .flat_map(|a| hess[a * q + 1..(a + 1) * q].to_vec())
                    .collect();
                let curvature = cholesky(&mut inner, r).unwrap_or(0.0);
                return total + 0.5 * (prior.log_det - curvature);
            }
            last = total;
            match model {
                Model::Null => self.logistic(state, false),
                Model::Free => self.logistic(state, true),
                Model::Complete(_) => {}
            }
            if cholesky(&mut hess, q).is_some() {
                cholesky_solve(&hess, &mut grad, q);
                for (value, step) in state.theta.iter_mut().zip(&grad) {
                    *value += step.clamp(-1.0, 1.0);
                }
            }
            state.theta[0] = state.theta[0].clamp(-3.0, 9.0);
        }
        unreachable!("the loop ends at MAX_ROUNDS")
    }

    /// Fit from a start of its own and from the solution of the other model.
    fn best(
        &self,
        reads: &Reads,
        prior: &LoadPrior,
        model: Model,
        own: (f64, State),
        other: &State,
    ) -> (f64, State) {
        let mut state = other.clone();
        self.restart(&mut state);
        let like = self.fit(reads, prior, model, &mut state);
        if like > own.0 { (like, state) } else { own }
    }

    /// Logistic coefficients from the responses alone.
    fn restart(&self, state: &mut State) {
        let mut sums = vec![[0.0f64; 2]; self.n_strata];
        for (i, &carriage) in state.carriage.iter().enumerate() {
            sums[self.stratum[i]][0] += carriage;
            sums[self.stratum[i]][1] += 1.0;
        }
        state.beta = 0.0;
        for (alpha, sum) in state.alpha.iter_mut().zip(&sums) {
            *alpha = logit(sum[0] / sum[1], 0.01);
        }
    }

    /// Test one marker.
    fn test(&self, depth: &[f64], exposure: &Exposure) -> CarriageFit {
        let n = self.len();
        let factorial: Vec<f64> = depth.iter().map(|&y| libm::lgamma(y + 1.0)).collect();
        let parts = exposure.priors.len() * SIZES.len();
        let mut likes = [
            Vec::with_capacity(parts),
            Vec::with_capacity(parts),
            Vec::with_capacity(parts),
        ];
        let mut states = Vec::with_capacity(parts);
        let mut constant = vec![0.0; n];
        for (&size, &size_weight) in SIZES.iter().zip(&exposure.size_weights) {
            let base = libm::lgamma(size);
            for (c, (&y, &f)) in constant.iter_mut().zip(depth.iter().zip(&factorial)) {
                *c = libm::lgamma(y + size) - base - f;
            }
            let reads = Reads {
                depth,
                factorial: &factorial,
                constant: &constant,
                size,
            };
            for prior in &exposure.priors {
                let weight = prior.share.ln() + size_weight.ln();
                let mut free = self.start(depth);
                let mut null = free.clone();
                let free_like = self.fit(&reads, prior, Model::Free, &mut free);
                let null_like = self.fit(&reads, prior, Model::Null, &mut null);
                let first = (null_like, null);
                let free = self.best(&reads, prior, Model::Free, (free_like, free), &first.1);
                let null = self.best(&reads, prior, Model::Null, first, &free.1);
                let mut complete = free.1.clone();
                let sign = if free.1.beta < 0.0 { -1.0 } else { 1.0 };
                let complete_like = self.fit(&reads, prior, Model::Complete(sign), &mut complete);
                likes[0].push(null.0 + weight);
                // The null model is a case of the free one
                likes[1].push(free.0.max(null.0) + weight);
                likes[2].push(complete_like + weight);
                states.push(free.1);
            }
        }
        let [null, free, complete] = likes.each_ref().map(|part| ln_sum(part.iter().copied()));
        let mut fit = CarriageFit {
            statistic: (2.0 * (free - null)).max(0.0),
            log_odds: 0.0,
            depth: 0.0,
            complete: (2.0 * (free - complete)).max(0.0),
            carriage: vec![0.0; n],
        };
        for (like, state) in likes[1].iter().zip(&states) {
            let share = (like - free).exp();
            fit.log_odds += share * state.beta;
            fit.depth += share * state.theta[0].exp();
            for (sum, value) in fit.carriage.iter_mut().zip(&state.carriage) {
                *sum += share * value;
            }
        }
        fit
    }

    /// Lowest p-value of tests that take the depth at face value, at two depths, over all
    /// strata together and within strata. None of them has a correction for continuity.
    fn screen(&self, depths: &[u16], min_depth: u16) -> f64 {
        let mut lowest = 1.0f64;
        for least in [1, min_depth] {
            let mut strata = vec![[0u32; 4]; self.n_strata + 1];
            for (i, &column) in self.columns.iter().enumerate() {
                let group = usize::from(self.contrast[i] < 0.0);
                let shows = u32::from(depths[column] >= least);
                for s in [self.stratum[i], self.n_strata] {
                    strata[s][group] += shows;
                    strata[s][group + 2] += 1;
                }
            }
            let tables: Vec<(u32, u32, u32, u32)> =
                strata.iter().map(|t| (t[0], t[1], t[2], t[3])).collect();
            for part in [&tables[self.n_strata..], &tables[..self.n_strata]] {
                let result = stats::cochran_mantel_haenszel(part, false);
                if result.n_informative_strata > 0 {
                    lowest = lowest.min(result.p_value);
                }
            }
        }
        lowest
    }
}

fn logit(share: f64, least: f64) -> f64 {
    let share = share.clamp(least, 1.0 - least);
    (share / (1.0 - share)).ln()
}

/// Stratum of each individual, by name.
pub type Strata = HashMap<String, String>;

/// Population map, and the stratum of each individual when there is one.
fn load_design(
    params: &CarriageParams,
) -> Result<(Popmap, Option<Strata>), Box<dyn std::error::Error>> {
    let path = Path::new(&params.popmap_file_path);
    let strata = params.strata_file_path.as_deref().map(Path::new);
    let mut three_columns = false;
    for line in std::io::BufReader::new(std::fs::File::open(path)?).lines() {
        let line = line?;
        if !line.is_empty() && !line.starts_with('#') {
            three_columns = line.split('\t').count() > 2;
            break;
        }
    }
    if strata.is_some() || three_columns {
        let (popmap, strata) = load_popmap_and_strata(path, strata)?;
        return Ok((popmap, Some(strata)));
    }
    Ok((Popmap::from_file(path)?, None))
}

/// Run `carriage` from file paths in `params`.
pub fn run(params: &CarriageParams) -> Result<(), Box<dyn std::error::Error>> {
    let (popmap, strata) = load_design(params)?;
    let config = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: false,
        min_depth: params.min_depth,
    };
    let stream =
        MarkersTableStream::open(Path::new(&params.markers_table_path), Some(&popmap), config)?;
    run_with_source(&stream, &popmap, strata.as_ref(), params)
}

struct CarriageRow {
    id: String,
    sequence: String,
    shows: [u32; 2],
    fit: CarriageFit,
}

/// Run `carriage` against an open marker stream, which has to store depths and sequences.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    strata: Option<&Strata>,
    params: &CarriageParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    let names = &source.header().columns[2..];

    let exposure = Exposure::learn(source, &params.exposure)?;
    if exposure.n_axes == 0 {
        log::warn!("carriage: no axes of exposure, only the size factors are in use");
    }

    let mut labels: Vec<&str> = Vec::new();
    let mut design = Design {
        columns: Vec::new(),
        contrast: Vec::new(),
        stratum: Vec::new(),
        n_strata: 0,
        log_size: Vec::new(),
        x: Vec::new(),
        q: exposure.n_axes + 1,
    };
    for (column, name) in names.iter().enumerate() {
        let contrast = match popmap.get_group(name) {
            Some(group) if group == groups.group1 => 0.5,
            Some(group) if group == groups.group2 => -0.5,
            _ => continue,
        };
        let label = match strata {
            Some(strata) => match strata.get(name) {
                Some(label) => label.as_str(),
                None => continue,
            },
            None => "",
        };
        let stratum = labels.iter().position(|known| *known == label);
        design.stratum.push(stratum.unwrap_or(labels.len()));
        if stratum.is_none() {
            labels.push(label);
        }
        design.columns.push(column);
        design.contrast.push(contrast);
        design.log_size.push(exposure.size[column].ln());
        design.x.push(1.0);
        let r = exposure.n_axes;
        design
            .x
            .extend_from_slice(&exposure.axes[column * r..(column + 1) * r]);
    }
    design.n_strata = labels.len();
    let totals = [0.5, -0.5].map(|sign| design.contrast.iter().filter(|&&g| g == sign).count());
    if totals.contains(&0) {
        return Err("carriage: the depth table needs individuals of both groups".into());
    }

    let tested = AtomicU64::new(0);
    let evaluate = |marker: &crate::marker::Marker| -> Option<CarriageRow> {
        let depths = &marker.individual_depths;
        let own = design.columns.iter().map(|&column| depths[column]);
        let shown = own.clone().filter(|&d| d >= params.min_depth).count();
        if shown == 0 {
            return None;
        }
        tested.fetch_add(1, Ordering::Relaxed);
        if own.clone().filter(|&d| d > 0).count() < LEAST_CARRIERS
            || design.screen(depths, params.min_depth) >= params.screen
        {
            return None;
        }
        let depth: Vec<f64> = own.clone().map(f64::from).collect();
        let mut shows = [0; 2];
        for (d, &g) in own.zip(&design.contrast) {
            shows[usize::from(g < 0.0)] += u32::from(d >= params.min_depth);
        }
        Some(CarriageRow {
            id: marker.id.clone(),
            sequence: marker.sequence.clone(),
            shows,
            fit: design.test(&depth, &exposure),
        })
    };
    #[cfg(feature = "parallel")]
    let rows: Vec<CarriageRow> = source.par_filter_map_collect(evaluate)?;
    #[cfg(not(feature = "parallel"))]
    let rows: Vec<CarriageRow> = {
        let mut rows = Vec::new();
        source.for_each(|marker| rows.extend(evaluate(marker)))?;
        rows
    };
    let tested = tested.into_inner();

    // Markers that were not fitted count as tested, with a p-value of one.
    let mut p_values: Vec<(f64, u64)> = rows
        .iter()
        .map(|row| (stats::chi2_sf(row.fit.statistic, 1), 1))
        .collect();
    p_values.push((1.0, tested - rows.len() as u64));
    let q_values = stats::benjamini_hochberg_weighted(&p_values);

    let mut output = std::io::BufWriter::new(std::fs::File::create(&params.output_file_path)?);
    writeln!(
        output,
        "#source:rsx-carriage;min_depth:{};n_strata:{};threshold:{};screen:{};n_axes:{};n_panel:{};group1:{};group2:{};n_group1:{};n_group2:{};n_tested:{};n_fitted:{}",
        params.min_depth,
        design.n_strata,
        Cg(params.threshold),
        Cg(params.screen),
        exposure.n_axes,
        exposure.n_panel,
        groups.group1,
        groups.group2,
        totals[0],
        totals[1],
        tested,
        rows.len()
    )?;
    writeln!(
        output,
        "id\tsequence\t{0}_Present\t{1}_Present\t{0}_Carriers\t{1}_Carriers\tUnsure\tDepth\tLog_OR\tLR\tP\tCorrectedP\tQ\tSignif\tComplete_LR\tComplete_P",
        groups.group1, groups.group2
    )?;
    let mut carriers = match &params.carriers_file_path {
        Some(path) => {
            let mut file = std::io::BufWriter::new(std::fs::File::create(path)?);
            write!(file, "id")?;
            for &column in &design.columns {
                write!(file, "\t{}", names[column])?;
            }
            writeln!(file)?;
            Some(file)
        }
        None => None,
    };
    // One parameter for each stratum and one for the difference are fixed at a bound
    let complete_df = design.n_strata as u32 + 1;
    for ((row, &(p, _)), &q) in rows.iter().zip(&p_values).zip(&q_values) {
        let corrected = stats::bonferroni_correct(p, tested);
        if !params.emit_all && q >= params.threshold {
            continue;
        }
        let fit = &row.fit;
        let mut carry = [0.0; 2];
        for (value, &g) in fit.carriage.iter().zip(&design.contrast) {
            carry[usize::from(g < 0.0)] += value;
        }
        let unsure: f64 = fit.carriage.iter().map(|c| 4.0 * c * (1.0 - c)).sum();
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.id,
            row.sequence,
            row.shows[0],
            row.shows[1],
            carry[0],
            carry[1],
            unsure,
            fit.depth,
            fit.log_odds,
            Cg(fit.statistic),
            Cg(p),
            Cg(corrected),
            Cg(q),
            if corrected < params.threshold {
                "True"
            } else {
                "False"
            },
            Cg(fit.complete),
            Cg(stats::chi2_sf(fit.complete, complete_df)),
        )?;
        if let Some(file) = &mut carriers {
            write!(file, "{}", row.id)?;
            for value in &fit.carriage {
                write!(file, "\t{value:.3}")?;
            }
            writeln!(file)?;
        }
    }
    output.flush()?;
    if let Some(mut file) = carriers {
        file.flush()?;
    }
    if let Some(path) = &params.exposure_file_path {
        write_exposure(path, names, &exposure)?;
    }
    Ok(())
}

fn write_exposure(path: &str, names: &[String], exposure: &Exposure) -> std::io::Result<()> {
    let mut file = std::io::BufWriter::new(std::fs::File::create(path)?);
    write!(file, "individual\tsize_factor")?;
    for k in 1..=exposure.n_axes {
        write!(file, "\taxis_{k}")?;
    }
    writeln!(file)?;
    for (i, name) in names.iter().enumerate() {
        write!(file, "{name}\t{:.4}", exposure.size[i])?;
        for value in &exposure.axes[i * exposure.n_axes..(i + 1) * exposure.n_axes] {
            write!(file, "\t{value:.4}")?;
        }
        writeln!(file)?;
    }
    file.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn design(groups: &[f64], strata: &[usize]) -> Design {
        Design {
            columns: (0..groups.len()).collect(),
            contrast: groups.to_vec(),
            stratum: strata.to_vec(),
            n_strata: strata.iter().max().unwrap() + 1,
            log_size: vec![0.0; groups.len()],
            x: vec![1.0; groups.len()],
            q: 1,
        }
    }

    /// With deep reads the carriage is known, so the statistic is that of the G test.
    #[test]
    fn deep_reads_give_the_g_statistic() {
        let groups: Vec<f64> = (0..40).map(|i| if i < 20 { 0.5 } else { -0.5 }).collect();
        let design = design(&groups, &[0; 40]);
        // 16 of 20 in the first group and 5 of 20 in the second
        let depth: Vec<f64> = (0..40)
            .map(|i| if i % 20 < [16, 5][i / 20] { 60.0 } else { 0.0 })
            .collect();
        let fit = design.test(&depth, &Exposure::flat(vec![1.0; 40]));
        let g: f64 = 2.0
            * [(16.0, 10.5), (4.0, 9.5), (5.0, 10.5), (15.0, 9.5)]
                .iter()
                .map(|&(seen, expected): &(f64, f64)| seen * (seen / expected).ln())
                .sum::<f64>();
        assert!((fit.statistic - g).abs() < 0.01, "{} {g}", fit.statistic);
        let odds = (16.0f64 / 4.0 / (5.0 / 15.0)).ln();
        assert!((fit.log_odds - odds).abs() < 0.02, "{}", fit.log_odds);
        let carriers: f64 = fit.carriage.iter().sum();
        assert!((carriers - 21.0).abs() < 1e-3);
        assert!(stats::chi2_sf(fit.complete, 2) < 1e-9);
    }

    /// Individuals who could not have shown the marker are no evidence for its absence.
    #[test]
    fn shallow_individuals_add_nothing() {
        // The first group is deep and carries the marker; the second has no reads at all
        let groups: Vec<f64> = (0..24).map(|i| if i < 12 { 0.5 } else { -0.5 }).collect();
        let mut design = design(&groups, &[0; 24]);
        let depth: Vec<f64> = (0..24).map(|i| if i < 12 { 20.0 } else { 0.0 }).collect();
        let known = design.test(&depth, &Exposure::flat(vec![1.0; 24]));
        assert!(known.statistic > 30.0);
        assert!(known.complete < 0.1);
        // Without a read, a carrier loses as much log-likelihood as it expects reads, so the
        // statistic stays below twice the reads that the second group expects together
        for size in [0.005f64, 0.0005] {
            design.log_size[12..].fill(size.ln());
            let shallow = design.test(&depth, &Exposure::flat(vec![1.0; 24]));
            let expected = 12.0 * 20.0 * size;
            assert!(shallow.statistic < 2.0 * expected, "{}", shallow.statistic);
        }
    }

    #[test]
    fn strata_with_other_frequencies_are_no_association() {
        // Stratum 0: mostly the first group, all carry. Stratum 1: mostly the second, none does
        let groups: Vec<f64> = (0..40)
            .map(|i| if (i % 20 < 16) == (i < 20) { 0.5 } else { -0.5 })
            .collect();
        let strata: Vec<usize> = (0..40).map(|i| i / 20).collect();
        let depth: Vec<f64> = strata.iter().map(|&s| [30.0, 0.0][s]).collect();
        let exposure = Exposure::flat(vec![1.0; 40]);
        let pooled = design(&groups, &[0; 40]).test(&depth, &exposure);
        let within = design(&groups, &strata).test(&depth, &exposure);
        assert!(pooled.statistic > 10.0);
        assert!(within.statistic < 0.01, "{}", within.statistic);
    }
}
