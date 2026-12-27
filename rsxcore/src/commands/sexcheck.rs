// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `sexcheck` command: Empirical Bayes EM sex-determination system inference
//! (`XY`, `ZW` or `undifferentiated`) and per-individual mislabelled /
//! sex-reversed sample detector. `undifferentiated` means that too few markers follow the
//! groups. It is not evidence of environmental sex determination.
//!
//! Operates in bounded memory. The first pass counts markers and estimates
//! library sizes. When depth tracks the groups, a further pass counts markers
//! on samples of comparable depth. These counts feed a 3-component
//! directional empirical Bayes mixture (autosomal, specific to group 1,
//! specific to group 2) to estimate the shares of the three classes.
//! The final pass scores every individual using the log-likelihood ratio
//! across the selected markers. Discordance alone cannot identify its cause.
//!
//! An individual with few reads lacks many markers that it carries. The first
//! pass therefore also measures how often each individual shows a sequence of
//! which it has one copy, and a marker counts only as much as this rate allows.
//! The common tags give the rate without a model of the reads: most individuals
//! have two copies of them, and each read comes from either copy with the same
//! chance.

use crate::bitset::GroupMask;
use crate::eft::{Sum2, dot2, sum2};
use crate::marker::Marker;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::read_model::{COMMON, MIN_COMMON_TAGS};
use crate::source::{MarkerStream, fold_markers};
use crate::stats::Cg;
use rgsafemath_core::{exp_certified, ln_beta_certified, ln_certified, ln1p_certified};
use std::io::Write;
use std::path::Path;

/// Whole of a chance that is added up in whole numbers, so that the sums do not
/// depend on the order of the markers.
const WHOLE: f64 = (1u64 << 32) as f64;
/// Rate of an individual without reads in the common tags.
const LEAST_RATE: f64 = 1e-9;

/// Arguments for `sexcheck`.
#[derive(Clone, Debug)]
pub struct SexCheckParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the per-individual TSV output file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// Posterior probability cutoff for selecting informative sex-linked markers
    /// (default: [`POSTERIOR_THRESHOLD`](crate::defaults::POSTERIOR_THRESHOLD)).
    pub posterior_threshold: f64,
    /// Expected presence probability of a sex-linked marker in the heterogametic
    /// group during EM fitting (default: [`LINKED_PREVALENCE`](crate::defaults::sexcheck::LINKED_PREVALENCE)).
    pub linked_prevalence: f64,
    /// Minimum number of informative markers required to make confident sex calls
    /// (default: [`MIN_INFORMATIVE_MARKERS`](crate::defaults::sexcheck::MIN_INFORMATIVE_MARKERS)).
    pub min_informative_markers: u64,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

/// Summary of the inferred sex-determination system from Directional EM.
#[derive(Clone, Debug)]
pub struct SexSystemSummary {
    /// Inferred system label (`XY`, `ZW`, `<g1>-heterogametic`, `<g2>-heterogametic`, `undifferentiated`).
    pub system: String,
    /// Estimated proportion of `group1`-specific markers.
    pub pi_g1: f64,
    /// Estimated proportion of `group2`-specific markers.
    pub pi_g2: f64,
    /// Number of high-posterior `group1`-specific markers.
    pub n_g1_markers: u64,
    /// Number of high-posterior `group2`-specific markers.
    pub n_g2_markers: u64,
    /// Total non-empty markers analyzed.
    pub n_markers: u64,
    /// Fewest common tags behind the rate at which an individual shows one copy.
    /// Zero when the table has too few of them, and every individual then counts
    /// alike.
    pub n_common_tags: u64,
    /// Other read cutoffs where the same panel supports the opposite group.
    /// None when the requested cutoff gives no directional call.
    pub opposite_depths: Option<Vec<u16>>,
}

/// Cell of the presence count table.
#[derive(Clone, Copy)]
struct CellInfo {
    /// `0` = null, `1` = g1-specific, `2` = g2-specific
    direction: u8,
    /// Share of each group that carries the markers, with Laplace smoothing:
    /// `(g1+1)/(n1+2)` and `(g2+1)/(n2+2)`.
    present: [f64; 2],
    /// Share that lacks them, from the absent counts and not as a difference to 1.
    absent: [f64; 2],
}

impl CellInfo {
    const NULL: CellInfo = CellInfo {
        direction: 0,
        present: [0.5; 2],
        absent: [0.5; 2],
    };

    fn new(direction: u8, carriers: [u32; 2], totals: [u32; 2]) -> Self {
        let share = |count: u32, total: u32| (f64::from(count) + 1.0) / (f64::from(total) + 2.0);
        CellInfo {
            direction,
            present: [0, 1].map(|g| share(carriers[g], totals[g])),
            absent: [0, 1].map(|g| share(totals[g] - carriers[g], totals[g])),
        }
    }

    /// Log-likelihood ratio of group 1 against group 2 for an individual that
    /// shows the marker, and for one that does not.
    ///
    /// The share of the group that has the marker holds for an individual with the
    /// mean rate of this group and changes with `relative`, its own rate divided by
    /// this mean, as far as `least` allows, the smallest share that the smoothing
    /// gives. The share of the other group stays, because reads of other samples
    /// and wrong labels do not become fewer with the reads of the individual. It
    /// never exceeds the first one, so that a marker which is present does not
    /// speak against its group.
    fn log_ratios(&self, relative: [f64; 2], least: [f64; 2]) -> (f64, f64) {
        let own = usize::from(self.direction == 2);
        let other = 1 - own;
        let missed = self.present[own] * (1.0 - relative[own]);
        let shows = (self.present[own] * relative[own]).min(1.0 - least[own]);
        let lacks = (self.absent[own] + missed).max(least[own]);
        let (shows_too, lacks_too) = if self.present[other] < shows {
            (self.present[other], self.absent[other])
        } else {
            (shows, lacks)
        };
        let ratios = (
            ln_certified(shows / shows_too),
            ln_certified(lacks / lacks_too),
        );
        match own {
            0 => ratios,
            _ => (-ratios.0, -ratios.1),
        }
    }
}

/// What the first pass counts.
#[derive(Clone)]
struct Counts {
    /// Markers in each cell of the `(g1, g2)` table.
    cells: Vec<u64>,
    /// Reads at tags observed in at least one quarter of each group.
    library: Vec<u64>,
    /// Expected number of those tags visible at one copy, scaled by WHOLE.
    visible: Vec<u64>,
    /// A stream must supply depths to distinguish absence from shallow sequencing.
    missing_depths: bool,
    /// For each entry of [`COMMON`] and each individual, the tags which this share
    /// of the others carries, but not the share of the entry before it. Its own
    /// reads have no say, or they would seem deeper than they are.
    common: Vec<u64>,
    /// The chances that the individual shows one copy of these tags, added up.
    shown: Vec<u64>,
}

impl Counts {
    fn new(cells: usize, individuals: usize) -> Self {
        Counts {
            cells: vec![0; cells],
            library: vec![0; individuals],
            visible: vec![0; individuals],
            missing_depths: false,
            common: vec![0; COMMON.len() * individuals],
            shown: vec![0; COMMON.len() * individuals],
        }
    }

    fn add_depths(&mut self, marker: &Marker, labels: &[usize], totals: [u32; 2], chances: &[u64]) {
        let depths = &marker.individual_depths;
        if depths.len() != labels.len() {
            self.missing_depths = true;
            return;
        }
        // Measure effort before the presence cutoff. Group-specific tags
        // would otherwise make even equal libraries look unbalanced.
        let mut seen = [0u32; 3];
        for (&depth, &group) in depths.iter().zip(labels) {
            seen[group] += u32::from(depth > 0);
        }
        if 4 * seen[0] >= totals[0] && 4 * seen[1] >= totals[1] {
            for (i, &depth) in depths.iter().enumerate() {
                self.library[i] += u64::from(depth);
                self.visible[i] += chances
                    .get(usize::from(depth))
                    .copied()
                    .unwrap_or(WHOLE as u64);
            }
        }
    }

    fn add_common(
        &mut self,
        marker: &Marker,
        min_depth: u16,
        chances: &[u64],
        labels: &[usize],
        size: usize,
        hits: usize,
    ) {
        let depths = &marker.individual_depths;
        let level = |carriers: usize, others: usize| {
            COMMON
                .iter()
                .position(|&share| carriers as f64 >= share * others as f64)
        };
        let if_absent = level(hits, size - 1);
        let if_present = level(hits - 1, size - 1);
        let outside = level(hits, size);
        if if_absent.is_none() {
            return;
        }
        for (individual, &depth) in depths.iter().enumerate() {
            let level = if labels[individual] == 2 {
                outside
            } else if depth >= min_depth {
                if_present
            } else {
                if_absent
            };
            if let Some(level) = level {
                let at = level * depths.len() + individual;
                self.common[at] += 1;
                self.shown[at] += match chances.get(usize::from(depth)) {
                    Some(&chance) => chance,
                    None => WHOLE as u64,
                };
            }
        }
    }

    fn merge(mut self, other: Counts) -> Counts {
        let add = |all: &mut [u64], more: &[u64]| {
            for (sum, part) in all.iter_mut().zip(more) {
                *sum += part;
            }
        };
        add(&mut self.cells, &other.cells);
        add(&mut self.common, &other.common);
        add(&mut self.shown, &other.shown);
        add(&mut self.library, &other.library);
        add(&mut self.visible, &other.visible);
        self.missing_depths |= other.missing_depths;
        self
    }
}

/// For each depth of a tag with two copies, the chance that one of them has
/// `min_depth` reads or more, in parts of [`WHOLE`]. Ends where the chance is 1.
fn one_copy_chances(min_depth: u16) -> Vec<u64> {
    let below = f64::from(min_depth.max(1)) - 1.0;
    let mut chances = vec![0; below as usize + 1];
    // Of the reads so far, one copy has just `below`, one too few.
    let mut ln_just_below = Sum2::new();
    ln_just_below.add_prod(-below, std::f64::consts::LN_2);
    let (mut depth, mut chance) = (below, Sum2::new());
    while chance.value() < 1.0 - 0.5 / WHOLE {
        chance.add(0.5 * exp_certified(ln_just_below.value()));
        chances.push((chance.value() * WHOLE).round() as u64);
        depth += 1.0;
        ln_just_below.add(ln_certified(0.5 * depth / (depth - below)));
    }
    chances
}

/// Select the samples that can distinguish a group effect from a difference
/// in sequencing effort. Index vectors refer to the original sample columns.
struct Panel {
    members: [Vec<usize>; 2],
    check: &'static str,
}

impl Panel {
    fn new(counts: &Counts, names: &[String], labels: &[usize]) -> Self {
        let library = &counts.library;
        let mut members = [Vec::new(), Vec::new()];
        for (i, &group) in labels.iter().enumerate() {
            if group < 2 && library[i] > 0 {
                members[group].push(i);
            }
        }
        let no_overlap = || Self {
            members: [Vec::new(), Vec::new()],
            check: "no_overlap",
        };
        if members.iter().any(Vec::is_empty) {
            return no_overlap();
        }
        // Copy number can change the ranks of deep libraries even when
        // every tag is detectable. Match only if individual expectations
        // differ by at least one shared tag at the requested cutoff.
        let visible = members.iter().flatten().map(|&i| counts.visible[i]);
        if visible.clone().max().unwrap_or(0) - visible.min().unwrap_or(0) < WHOLE as u64 {
            return Self {
                members,
                check: "balanced",
            };
        }
        let imbalanced = |members: &[Vec<usize>; 2]| {
            let [x, y] = members.each_ref().map(|indices| {
                indices
                    .iter()
                    .map(|&i| library[i] as f64)
                    .collect::<Vec<_>>()
            });
            crate::stats::mann_whitney_u_test(&x, &y).1 < 0.05
        };
        for group in &mut members {
            group.sort_unstable_by_key(|&i| (library[i], &names[i]));
        }
        let [left, right] = &members;
        // A rank test has little power in a small panel. Check disjoint
        // ranges directly, using the same caliper as for pairs below.
        let far = |a: usize, b: usize| 11 * u128::from(library[a]) < 10 * u128::from(library[b]);
        if !far(left[left.len() - 1], right[0])
            && !far(right[right.len() - 1], left[0])
            && !imbalanced(&members)
        {
            return Self {
                members,
                check: "balanced",
            };
        }

        // Match from the shallow end. An unmatched smaller library cannot
        // match any remaining larger one either. No sample is reused.
        let (mut i, mut j) = (0, 0);
        let mut pairs = [Vec::new(), Vec::new()];
        while i < left.len() && j < right.len() {
            let (a, b) = (left[i], right[j]);
            if far(a, b) {
                i += 1;
            } else if far(b, a) {
                j += 1;
            } else {
                pairs[0].push(a);
                pairs[1].push(b);
                i += 1;
                j += 1;
            }
        }
        if pairs[0].is_empty() || imbalanced(&pairs) {
            return no_overlap();
        }
        Self {
            members: pairs,
            check: "matched",
        }
    }
}

/// Recount presence on a reduced discovery panel. A marker found only in
/// the excluded libraries must not change the estimated mixture weights.
fn recount<S: MarkerStream>(
    source: &S,
    first: &GroupMask,
    second: &GroupMask,
) -> std::io::Result<Vec<u64>> {
    let cols = second.count() as usize + 1;
    let cells = (first.count() as usize + 1) * cols;
    if first.count() == 0 || second.count() == 0 {
        return Ok(vec![0; cells]);
    }
    fold_markers(
        source,
        vec![0; cells],
        |dist, marker| {
            let i = marker.presence.count_masked(first) as usize;
            let j = marker.presence.count_masked(second) as usize;
            if i + j != 0 {
                dist[i * cols + j] += 1;
            }
        },
        |mut a, b| {
            for (cell, extra) in a.iter_mut().zip(b) {
                *cell += extra;
            }
            a
        },
    )
}

/// How often each individual shows a sequence of which it has one copy.
struct Detection {
    /// Fewest common tags behind the rate of an individual, zero when every
    /// individual counts alike.
    tags: u64,
    /// Rate of each individual.
    rates: Vec<f64>,
    /// This rate divided by the mean rate of each group.
    relative: Vec<[f64; 2]>,
}

impl Detection {
    fn new(counts: &Counts, panel: &Panel) -> Self {
        let individuals = counts.library.len();
        let (mut common, mut shown) = (vec![0u64; individuals], vec![0u64; individuals]);
        let mut tags = 0;
        for level in 0..COMMON.len() {
            for individual in 0..individuals {
                let at = level * individuals + individual;
                common[individual] += counts.common[at];
                shown[individual] += counts.shown[at];
            }
            tags = common.iter().copied().min().unwrap_or(0);
            if tags >= MIN_COMMON_TAGS as u64 {
                break;
            }
        }
        // At the lowest occupancy boundary a tag can qualify only for
        // noncarriers. Zero detections across the panel give no rate.
        let rates: Vec<f64> = if tags < MIN_COMMON_TAGS as u64 || shown.iter().all(|&x| x == 0) {
            tags = 0;
            vec![1.0; individuals]
        } else {
            (shown.iter().zip(&common))
                .map(|(&shown, &tags)| (shown as f64 / WHOLE / tags as f64).max(LEAST_RATE))
                .collect()
        };
        let means = panel.members.each_ref().map(|members| {
            let rates: Vec<_> = members.iter().map(|&i| rates[i]).collect();
            if rates.is_empty() {
                1.0
            } else {
                sum2(&rates) / rates.len() as f64
            }
        });
        let relative = rates
            .iter()
            .map(|rate| means.map(|mean| rate / mean))
            .collect();
        Detection {
            tags,
            rates,
            relative,
        }
    }
}

/// Counts at the other cutoffs on the same individuals. Only occupied cells
/// need a count in each worker. Reuse the dense table when fitting each depth.
#[derive(Clone)]
struct OtherDepths {
    tables: Vec<(u16, ahash::AHashMap<usize, u64>)>,
}

impl OtherDepths {
    fn new(requested: u16, directional: bool) -> Self {
        Self {
            tables: [1, 2, 5, 10]
                .into_iter()
                .filter(|&d| directional && d != requested)
                .map(|d| (d, ahash::AHashMap::new()))
                .collect(),
        }
    }

    fn count(&mut self, depths: &[u16], panel: &Panel, cols: usize) {
        for (cutoff, table) in &mut self.tables {
            let [g1, g2] = panel
                .members
                .each_ref()
                .map(|indices| indices.iter().filter(|&&i| depths[i] >= *cutoff).count());
            if g1 + g2 > 0 {
                *table.entry(g1 * cols + g2).or_default() += 1;
            }
        }
    }

    fn merge(&mut self, other: Self) {
        for ((_, target), (_, source)) in self.tables.iter_mut().zip(other.tables) {
            for (index, count) in source {
                *target.entry(index).or_default() += count;
            }
        }
    }

    fn opposite(
        self,
        group: Option<usize>,
        totals: [u32; 2],
        params: &SexCheckParams,
        dist: &mut [u64],
    ) -> Option<Vec<u16>> {
        let group = group?;
        let mut result = Vec::new();
        for (cutoff, counts) in self.tables {
            dist.fill(0);
            for (index, count) in counts {
                dist[index] = count;
            }
            let (_, _, _, n1, n2) = fit_directional_em(
                dist,
                totals[0],
                totals[1],
                dist.iter().sum(),
                params.linked_prevalence,
                params.posterior_threshold,
            );
            if linked_group(n1, n2, params.min_informative_markers) == Some(1 - group) {
                result.push(cutoff);
            }
        }
        Some(result)
    }
}

/// Run `sexcheck` from file paths in `params`.
pub fn run(params: &SexCheckParams) -> Result<SexSystemSummary, Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;

    let config = ParserConfig {
        store_sequence: false,
        store_depths: true,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream = MarkersTableStream::open(table_path, Some(&popmap), config)?;
    run_with_source(&stream, &popmap, params)
}

/// Run `sexcheck` against an open `MarkerStream`.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    params: &SexCheckParams,
) -> Result<SexSystemSummary, Box<dyn std::error::Error>> {
    if params.min_depth == 0 || params.min_informative_markers == 0 {
        return Err("sexcheck: --min-depth and --min-informative must be positive".into());
    }
    if !(params.posterior_threshold > 0.5 && params.posterior_threshold <= 1.0) {
        return Err("sexcheck: --posterior-threshold must be in (0.5, 1]".into());
    }
    if !(params.linked_prevalence > 0.5 && params.linked_prevalence < 1.0) {
        return Err("sexcheck: --linked-probability must be in (0.5, 1)".into());
    }
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &source.header().columns[2..])?;

    let total_g1 = popmap.get_count(&groups.group1);
    let total_g2 = popmap.get_count(&groups.group2);
    let n_ind = source.header().n_individuals as usize;

    let mask_g1 = GroupMask::from_columns(source.groups(), &groups.group1, n_ind as u16);
    let mask_g2 = GroupMask::from_columns(source.groups(), &groups.group2, n_ind as u16);
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    let labels: Vec<usize> = source.groups()[2..]
        .iter()
        .map(|group| {
            if *group == groups.group1 {
                0
            } else if *group == groups.group2 {
                1
            } else {
                2
            }
        })
        .collect();
    let rows = (total_g1 + 1) as usize;
    let cols = (total_g2 + 1) as usize;

    // Pass 1: flat contiguous (g1, g2) histogram, and the reads of common tags.
    let chances = one_copy_chances(params.min_depth);
    let counts = fold_markers(
        source,
        Counts::new(rows * cols, n_ind),
        |counts, marker| {
            counts.add_depths(marker, &labels, [total_g1, total_g2], &chances);
            if marker.n_individuals == 0 {
                return;
            }
            let g1 = marker.presence.count_masked(&mask_g1) as usize;
            let g2 = marker.presence.count_masked(&mask_g2) as usize;
            if g1 + g2 == 0 {
                return;
            }
            counts.cells[g1 * cols + g2] += 1;
            if marker.individual_depths.len() == n_ind {
                counts.add_common(
                    marker,
                    params.min_depth,
                    &chances,
                    &labels,
                    (total_g1 + total_g2) as usize,
                    g1 + g2,
                );
            }
        },
        Counts::merge,
    )?;
    if counts.missing_depths {
        return Err("sexcheck needs a depth for each sample in each marker".into());
    }
    let panel = Panel::new(&counts, &source.header().columns[2..], &labels);
    let [mask_g1, mask_g2] = panel
        .members
        .each_ref()
        .map(|members| GroupMask::from_indices(members, n_ind as u16));
    let detection = Detection::new(&counts, &panel);
    let mut dist = if mask_g1.count() == total_g1 && mask_g2.count() == total_g2 {
        counts.cells
    } else {
        recount(source, &mask_g1, &mask_g2)?
    };
    let (total_g1, total_g2) = (mask_g1.count(), mask_g2.count());
    let cols = total_g2 as usize + 1;
    let n_markers = dist.iter().sum();
    if panel.check != "balanced"
        || total_g1 + total_g2
            != popmap.get_count(&groups.group1) + popmap.get_count(&groups.group2)
    {
        eprintln!(
            "warning: sexcheck: library depth check {}, fitting on {total_g1} {} and {total_g2} {} samples",
            panel.check, groups.group1, groups.group2
        );
    }

    // Fit 3-component Directional Empirical Bayes EM over compressed cells.
    let (pi_g1, pi_g2, cell_table, n_g1_markers, n_g2_markers) = fit_directional_em(
        &dist,
        total_g1,
        total_g2,
        n_markers,
        params.linked_prevalence,
        params.posterior_threshold,
    );

    let total_informative = n_g1_markers + n_g2_markers;
    let system = infer_sex_system(
        &groups.group1,
        &groups.group2,
        n_g1_markers,
        n_g2_markers,
        params.min_informative_markers,
    );

    let group = linked_group(n_g1_markers, n_g2_markers, params.min_informative_markers);

    // Score every sample, including those outside the discovery panel.
    // The histogram gives the sum for an individual lacking every marker.
    // Each marker changes only the scores of individuals with its bit set
    // (`O(nnz)` per marker).
    let least = [total_g1, total_g2].map(|total| 1.0 / (f64::from(total) + 2.0));
    let (g1_hits, g2_hits, llr_delta, other_depths) = fold_markers(
        source,
        (
            vec![0u64; n_ind],
            vec![0u64; n_ind],
            vec![crate::eft::Sum2::new(); n_ind],
            OtherDepths::new(params.min_depth, group.is_some()),
        ),
        |(g1_hits, g2_hits, llr_delta, other), marker| {
            // An empty row at the requested depth can have carriers at another cutoff.
            other.count(&marker.individual_depths, &panel, cols);
            if marker.n_individuals == 0 {
                return;
            }
            let g1 = marker.presence.count_masked(&mask_g1) as usize;
            let g2 = marker.presence.count_masked(&mask_g2) as usize;
            let info = cell_table[g1 * cols + g2];
            if info.direction == 0 {
                return;
            }
            let hits_vec = if info.direction == 1 {
                g1_hits
            } else {
                g2_hits
            };

            for (w_idx, &word) in marker.presence.words().iter().enumerate() {
                let mut w = word;
                let base = w_idx * 64;
                while w != 0 {
                    let tz = w.trailing_zeros() as usize;
                    w &= w - 1;
                    let ind = base + tz;
                    if ind < n_ind {
                        let (carries, lacks) = info.log_ratios(detection.relative[ind], least);
                        hits_vec[ind] += 1;
                        llr_delta[ind].add(carries - lacks);
                    }
                }
            }
        },
        |(mut h1a, mut h2a, mut la, mut a), (h1b, h2b, lb, b)| {
            for (d, s) in h1a.iter_mut().zip(h1b) {
                *d += s;
            }
            for (d, s) in h2a.iter_mut().zip(h2b) {
                *d += s;
            }
            for (d, s) in la.iter_mut().zip(lb) {
                d.merge(s);
            }
            a.merge(b);
            (h1a, h2a, la, a)
        },
    )?;
    let informative: Vec<(&CellInfo, f64)> = (cell_table.iter().zip(&dist))
        .filter(|(info, count)| info.direction != 0 && **count > 0)
        .map(|(info, &count)| (info, count as f64))
        .collect();

    let opposite_depths = other_depths.opposite(group, [total_g1, total_g2], params, &mut dist);
    let warning = match &opposite_depths {
        None => "NA".to_string(),
        Some(ds) if ds.is_empty() => "none".to_string(),
        Some(ds) => {
            let depths = ds.iter().map(u16::to_string).collect::<Vec<_>>().join(",");
            eprintln!(
                "warning: sexcheck: the same panel supports the opposite group at read depths {depths}. Treat the system and individual assignments as depth-sensitive."
            );
            depths
        }
    };

    let prior_log_odds = ln_certified((total_g1 as f64).max(1.0) / (total_g2 as f64).max(1.0));
    let header_cols = &source.header().columns;

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-sexcheck;sex_system:{};group1:{};group2:{};pi_g1:{};pi_g2:{};n_g1_markers:{};n_g2_markers:{};n_markers:{};n_common_tags:{};depth_check:{};fit_g1:{};fit_g2:{};opposite_depths:{warning}",
        system,
        groups.group1,
        groups.group2,
        Cg(pi_g1),
        Cg(pi_g2),
        n_g1_markers,
        n_g2_markers,
        n_markers,
        detection.tags,
        panel.check,
        total_g1,
        total_g2
    )?;
    writeln!(
        output,
        "Sample\tReported_Group\tInferred_Group\tStatus\t{}_Markers_Present\t{}_Markers_Present\tLogLR_{}_vs_{}\tPosterior_{}\tOne_Copy_Rate",
        groups.group1, groups.group2, groups.group1, groups.group2, groups.group1
    )?;

    for i in 0..n_ind {
        let sample = header_cols.get(i + 2).map_or("", String::as_str);
        let reported = popmap.get_group(sample).unwrap_or("unassigned");
        let mut llr_acc = llr_delta[i];
        for (info, count) in &informative {
            llr_acc.add_prod(*count, info.log_ratios(detection.relative[i], least).1);
        }
        let no_coverage = counts.library[i] == 0 || llr_acc.value() == 0.0;
        let llr = if no_coverage { 0.0 } else { llr_acc.value() };
        let log_post_odds = llr + prior_log_odds;
        let post_g1 = if no_coverage || total_informative < params.min_informative_markers {
            0.5
        } else if log_post_odds > 35.0 {
            1.0
        } else if log_post_odds < -35.0 {
            0.0
        } else {
            1.0 / (1.0 + exp_certified(-log_post_odds))
        };

        let (inferred, status) = if total_informative < params.min_informative_markers {
            ("undetermined", "undetermined")
        } else if post_g1 >= 0.95 {
            let st = if reported == groups.group1 {
                "concordant"
            } else if reported == groups.group2 {
                "discordant_swap"
            } else {
                "unassigned"
            };
            (groups.group1.as_str(), st)
        } else if post_g1 <= 0.05 {
            let st = if reported == groups.group2 {
                "concordant"
            } else if reported == groups.group1 {
                "discordant_swap"
            } else {
                "unassigned"
            };
            (groups.group2.as_str(), st)
        } else {
            ("ambiguous", "ambiguous")
        };

        let one_copy = match detection.tags {
            0 => "NA".to_string(),
            _ => Cg(detection.rates[i]).to_string(),
        };
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            sample,
            reported,
            inferred,
            status,
            g1_hits[i],
            g2_hits[i],
            Cg(llr),
            Cg(post_g1),
            one_copy
        )?;
    }
    output.flush()?;

    Ok(SexSystemSummary {
        system,
        pi_g1,
        pi_g2,
        n_g1_markers,
        n_g2_markers,
        n_markers,
        n_common_tags: detection.tags,
        opposite_depths,
    })
}

/// 3-component Directional Empirical Bayes EM over the `(total_g1+1) x (total_g2+1)`
/// presence count table.
fn fit_directional_em(
    dist: &[u64],
    total_g1: u32,
    total_g2: u32,
    n_markers: u64,
    p_linked: f64,
    posterior_threshold: f64,
) -> (f64, f64, Vec<CellInfo>, u64, u64) {
    let rows = (total_g1 + 1) as usize;
    let cols = (total_g2 + 1) as usize;
    let mut cell_table = vec![CellInfo::NULL; rows * cols];
    if n_markers == 0 {
        return (0.0, 0.0, cell_table, 0, 0);
    }

    let n1 = total_g1 as f64;
    let n2 = total_g2 as f64;
    let ln_shares = [ln_certified(p_linked), ln1p_certified(-p_linked)];

    // Precompute component log-likelihoods for every occupied cell:
    // - Null: empirical pooled prevalence p0 = (g1 + g2) / (n1 + n2) (Beta-Binomial(1,1) marginal)
    // - G1-linked: p_g1 = p_linked, p_g2 = 1 - p_linked
    // - G2-linked: p_g1 = 1 - p_linked, p_g2 = p_linked
    let mut occupied: Vec<(usize, u32, u32, u64, f64, f64, f64)> = Vec::new();
    for g1 in 0..=total_g1 {
        for g2 in 0..=total_g2 {
            let idx = g1 as usize * cols + g2 as usize;
            let count = dist[idx];
            if count == 0 || (g1 == 0 && g2 == 0) {
                continue;
            }
            let k1 = g1 as f64;
            let k2 = g2 as f64;
            let a1 = (total_g1 - g1) as f64;
            let a2 = (total_g2 - g2) as f64;

            // Uniform Beta(1,1) marginal under H0 (allows autosomal markers at any MAF!).
            let k_tot = k1 + k2;
            let n_tot = n1 + n2;
            let ll_0 = ln_beta_certified(k_tot + 1.0, n_tot - k_tot + 1.0);
            let ll_1 = dot2(&[k1 + a2, a1 + k2], &ln_shares);
            let ll_2 = dot2(&[a1 + k2, k1 + a2], &ln_shares);
            occupied.push((idx, g1, g2, count, ll_0, ll_1, ll_2));
        }
    }

    let mut pi_1 = 0.005_f64;
    let mut pi_2 = 0.005_f64;
    let mut pi_0 = 0.99_f64;
    let inv_m = 1.0 / n_markers as f64;

    for _iter in 0..100 {
        let lp0 = ln_certified(pi_0.max(1e-12));
        let lp1 = ln_certified(pi_1.max(1e-12));
        let lp2 = ln_certified(pi_2.max(1e-12));
        let mut s0 = Sum2::new();
        let mut s1 = Sum2::new();
        let mut s2 = Sum2::new();
        for &(_, _, _, count, ll0, ll1, ll2) in &occupied {
            let a0 = lp0 + ll0;
            let a1 = lp1 + ll1;
            let a2 = lp2 + ll2;
            let m = a0.max(a1).max(a2);
            let e0 = exp_certified(a0 - m);
            let e1 = exp_certified(a1 - m);
            let e2 = exp_certified(a2 - m);
            let z = sum2(&[e0, e1, e2]);
            let c = count as f64;
            s0.add_prod(c, e0 / z);
            s1.add_prod(c, e1 / z);
            s2.add_prod(c, e2 / z);
        }
        let n_pi0 = (s0.value() * inv_m).clamp(1e-9, 1.0 - 2e-9);
        let n_pi1 = (s1.value() * inv_m).clamp(1e-9, 1.0 - 2e-9);
        let n_pi2 = (s2.value() * inv_m).clamp(1e-9, 1.0 - 2e-9);
        let norm = sum2(&[n_pi0, n_pi1, n_pi2]);
        let d = (n_pi1 / norm - pi_1).abs() + (n_pi2 / norm - pi_2).abs();
        pi_0 = n_pi0 / norm;
        pi_1 = n_pi1 / norm;
        pi_2 = n_pi2 / norm;
        if d < 1e-8 {
            break;
        }
    }

    let lp0 = ln_certified(pi_0.max(1e-12));
    let lp1 = ln_certified(pi_1.max(1e-12));
    let lp2 = ln_certified(pi_2.max(1e-12));
    let mut n_g1_markers = 0u64;
    let mut n_g2_markers = 0u64;

    for &(idx, g1, g2, count, ll0, ll1, ll2) in &occupied {
        let a0 = lp0 + ll0;
        let a1 = lp1 + ll1;
        let a2 = lp2 + ll2;
        let m = a0.max(a1).max(a2);
        let e0 = exp_certified(a0 - m);
        let e1 = exp_certified(a1 - m);
        let e2 = exp_certified(a2 - m);
        let z = sum2(&[e0, e1, e2]);
        let post1 = e1 / z;
        let post2 = e2 / z;

        // The shares are Laplace-smoothed, which keeps them robust against 1-2
        // swapped samples.
        if post1 >= posterior_threshold && g1 as f64 / n1.max(1.0) > g2 as f64 / n2.max(1.0) {
            cell_table[idx] = CellInfo::new(1, [g1, g2], [total_g1, total_g2]);
            n_g1_markers += count;
        } else if post2 >= posterior_threshold && g2 as f64 / n2.max(1.0) > g1 as f64 / n1.max(1.0)
        {
            cell_table[idx] = CellInfo::new(2, [g1, g2], [total_g1, total_g2]);
            n_g2_markers += count;
        }
    }

    (pi_1, pi_2, cell_table, n_g1_markers, n_g2_markers)
}

/// Group with the excess of informative markers, given enough evidence for
/// a directional call. Group indices agree with the two entries in the panel.
fn linked_group(n1: u64, n2: u64, minimum: u64) -> Option<usize> {
    if n1 + n2 < minimum {
        None
    } else if n1 >= 3 * n2.max(1) || (n1 >= minimum && n2 == 0) {
        Some(0)
    } else if n2 >= 3 * n1.max(1) || (n2 >= minimum && n1 == 0) {
        Some(1)
    } else {
        None
    }
}

fn infer_sex_system(
    group1: &str,
    group2: &str,
    n_g1_markers: u64,
    n_g2_markers: u64,
    min_markers: u64,
) -> String {
    let total = n_g1_markers + n_g2_markers;
    if total < min_markers {
        return "undifferentiated".to_string();
    }
    let is_male = |g: &str| {
        let u = g.to_ascii_uppercase();
        u == "M" || u == "MALE" || u == "MALES"
    };
    let is_female = |g: &str| {
        let u = g.to_ascii_uppercase();
        u == "F" || u == "FEMALE" || u == "FEMALES"
    };

    let group = match linked_group(n_g1_markers, n_g2_markers, min_markers) {
        Some(0) => group1,
        Some(_) => group2,
        None => return "bidirectional_sex_linked".to_string(),
    };
    if is_male(group) {
        "XY".to_string()
    } else if is_female(group) {
        "ZW".to_string()
    } else {
        format!("{group}-heterogametic")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::Random;

    fn params(folder: &Path, min_depth: u16) -> SexCheckParams {
        let path = |name: &str| folder.join(name).to_str().unwrap().to_string();
        SexCheckParams {
            markers_table_path: path("markers.tsv"),
            popmap_file_path: path("popmap.tsv"),
            output_file_path: path("sexcheck.tsv"),
            min_depth,
            posterior_threshold: 0.9,
            linked_prevalence: 0.9,
            min_informative_markers: 3,
            group1: "M".to_string(),
            group2: "F".to_string(),
        }
    }

    #[test]
    fn one_copy_has_its_share_of_the_reads() {
        let chance = |min_depth: u16, depth: usize| {
            let chances = one_copy_chances(min_depth);
            assert!(chances.is_sorted() && *chances.last().unwrap() == WHOLE as u64);
            chances.get(depth).map_or(1.0, |&part| part as f64 / WHOLE)
        };
        // Sums of binomial coefficients, divided by the powers of 2.
        for (min_depth, depth, expected) in [
            (1, 0, 0.0),
            (1, 1, 0.5),
            (1, 3, 0.875),
            (5, 4, 0.0),
            (5, 5, 1.0 / 32.0),
            (5, 10, 638.0 / 1024.0),
            (5, 1000, 1.0),
            (1200, 1199, 0.0),
            (1200, 2400, 0.508_142_527),
        ] {
            let found = chance(min_depth, depth);
            assert!(
                (found - expected).abs() < 1e-6,
                "{min_depth} of {depth}: {found}"
            );
        }
    }

    #[test]
    fn a_marker_counts_as_much_as_the_reads_of_the_individual_allow() {
        let near = |(present, absent): (f64, f64), expected: (f64, f64)| {
            assert!((present - expected.0.ln()).abs() < 1e-12, "{present}");
            assert!((absent - expected.1.ln()).abs() < 1e-12, "{absent}");
        };
        // 17 of 18 males and 1 of 18 females: 0.9 and 0.1 with the smoothing.
        let males = CellInfo::new(1, [17, 1], [18, 18]);
        let least = [0.05; 2];
        near(males.log_ratios([1.0, 3.0], least), (9.0, 1.0 / 9.0));
        near(males.log_ratios([0.5, 3.0], least), (4.5, 0.55 / 0.9));
        near(males.log_ratios([2.0, 3.0], least), (9.5, 0.05 / 0.9));
        // The other samples explain as many reads as one copy would give.
        near(males.log_ratios([0.1, 3.0], least), (1.0, 1.0));
        let females = CellInfo::new(2, [1, 17], [18, 18]);
        near(
            females.log_ratios([3.0, 0.5], least),
            (1.0 / 4.5, 0.9 / 0.55),
        );
    }

    /// Twelve males and twelve females with 40 reads of a tag, 20 of them from
    /// each copy. `m0` and `f0` have a fifth of these reads, `m1` a hundredth.
    #[test]
    fn few_reads_do_not_turn_a_male_into_a_female() {
        let folder = tempfile::tempdir().unwrap();
        let params = params(folder.path(), 5);
        let names: Vec<String> = (0..24)
            .map(|i| format!("{}{}", if i < 12 { "m" } else { "f" }, i % 12))
            .collect();
        let popmap: String = (names.iter())
            .map(|name| format!("{name}\t{}\n", name[..1].to_uppercase()))
            .collect();
        std::fs::write(&params.popmap_file_path, popmap).unwrap();

        let mut random = Random::new(1);
        let mut table = format!(
            "#Number of markers : 160\nid\tsequence\t{}\n",
            names.join("\t")
        );
        for marker in 0..160 {
            table += &format!("{marker}\tACGT");
            let only_males = marker >= 100;
            for name in &names {
                let copies = match (only_males, name.starts_with('m')) {
                    (true, male) => f64::from(u8::from(male)),
                    (false, _) => 2.0,
                };
                let library = match name.as_str() {
                    "m0" | "f0" => 0.2,
                    "m1" => 0.01,
                    _ => 1.0,
                };
                let mean = 20.0 * copies * library * random.gamma(5) / 5.0;
                table += &format!("\t{}", random.poisson(mean));
            }
            table += "\n";
        }
        std::fs::write(&params.markers_table_path, table).unwrap();

        let summary = run(&params).unwrap();
        assert_eq!(summary.system, "XY");
        assert!(summary.n_g1_markers >= 58, "{summary:?}");
        assert!((50..=100).contains(&summary.n_common_tags), "{summary:?}");
        let text = std::fs::read_to_string(&params.output_file_path).unwrap();
        for line in text.lines().skip(2) {
            let fields: Vec<&str> = line.split('\t').collect();
            let [
                name,
                _,
                inferred,
                status,
                males,
                females,
                _,
                posterior,
                rate,
            ] = fields[..]
            else {
                panic!("{line}");
            };
            let (males, rate): (u64, f64) = (males.parse().unwrap(), rate.parse().unwrap());
            assert_eq!(females, "0", "{line}");
            match name {
                // Shows fewer than half of the markers that it carries.
                "m0" => {
                    assert!(
                        males > 5 && males < 28 && rate > 0.2 && rate < 0.5,
                        "{line}"
                    );
                    assert_eq!((inferred, status), ("M", "concordant"), "{line}");
                }
                // Nothing tells its group, so that the share of the males stays.
                "m1" => {
                    assert!(males == 0 && rate < 0.01, "{line}");
                    assert_eq!((inferred, status), ("ambiguous", "ambiguous"), "{line}");
                    let posterior: f64 = posterior.parse().unwrap();
                    assert!((posterior - 0.5).abs() < 0.1, "{line}");
                }
                _ => {
                    assert_eq!(inferred, name[..1].to_uppercase(), "{line}");
                    assert_eq!(status, "concordant", "{line}");
                    assert!(name == "f0" || rate > 0.9, "{line}");
                }
            }
        }
    }

    #[test]
    fn opposite_depths_hold_the_panel_fixed_in_both_directions() {
        let folder = tempfile::tempdir().unwrap();
        let mut p = params(folder.path(), 1);
        let mut table = "id\tsequence".to_string();
        let mut pop = String::new();
        for i in 0..32 {
            let group = if i < 16 { "M" } else { "F" };
            pop += &format!("s{i}\t{group}\n");
            table += &format!("\ts{i}");
        }
        // Both groups have the same depth summed over shared tags. At two
        // reads the first row is confined to M. At five only F shows the
        // second row. The first row then has no carriers in either group.
        for (i, (m, f)) in [(2, 0), (2, 10), (18, 10)]
            .into_iter()
            .cycle()
            .take(45)
            .enumerate()
        {
            table += &format!(
                "\n{i}\tACGT{}{}",
                format!("\t{m}").repeat(16),
                format!("\t{f}").repeat(16)
            );
        }
        std::fs::write(&p.markers_table_path, &table).unwrap();
        std::fs::write(&p.popmap_file_path, pop).unwrap();
        for _ in 0..2 {
            for (d, expected, other) in [
                (1, "XY", vec![5, 10]),
                (2, "XY", vec![5, 10]),
                (3, "ZW", vec![1, 2]),
                (10, "ZW", vec![1, 2]),
            ] {
                p.min_depth = d;
                let fit = run(&p).unwrap();
                assert_eq!(fit.system, expected);
                let field = format!(";opposite_depths:{},{}", other[0], other[1]);
                assert_eq!(fit.opposite_depths, Some(other));
                let body = std::fs::read_to_string(&p.output_file_path).unwrap();
                assert!(body.lines().next().unwrap().contains(&field));
            }
            std::mem::swap(&mut p.group1, &mut p.group2);
        }

        p.min_informative_markers = 16;
        assert_eq!(run(&p).unwrap().opposite_depths, None);
        p.min_informative_markers = 3;
        p.min_depth = 2;
        // Keep equal shared depths but remove all tags specific to F at five reads.
        let shared = format!("ACGT{}{}", "\t2".repeat(16), "\t10".repeat(16));
        let stable = table
            .replace(&shared, &format!("ACGT{}", "\t10".repeat(32)))
            .replace("\t18", "\t10");
        std::fs::write(&p.markers_table_path, stable).unwrap();
        let fit = run(&p).unwrap();
        assert_eq!(fit.system, "XY");
        assert_eq!(fit.opposite_depths, Some(Vec::new()));
    }

    #[test]
    fn a_depth_threshold_cannot_turn_shared_tags_into_a_sex_system() {
        let folder = tempfile::tempdir().unwrap();
        let mut p = params(folder.path(), 5);
        let mut table = "id\tsequence".to_string();
        let mut pop = String::new();
        for i in 0..20 {
            let group = if i < 10 { "M" } else { "F" };
            pop += &format!("s{i}\t{group}\n");
            table += &format!("\ts{i}");
        }
        for row in 0..200 {
            table += &format!("\n{row}\tACGT{}{}", "\t30".repeat(10), "\t2".repeat(10));
        }
        std::fs::write(&p.markers_table_path, table).unwrap();
        std::fs::write(&p.popmap_file_path, pop).unwrap();
        for _ in 0..2 {
            let summary = run(&p).unwrap();
            assert_eq!(summary.system, "undifferentiated");
            assert_eq!((summary.n_g1_markers, summary.n_g2_markers), (0, 0));
            let body = std::fs::read_to_string(&p.output_file_path).unwrap();
            assert!(body.contains(";depth_check:no_overlap;fit_g1:0;fit_g2:0"));
            assert!(
                body.lines()
                    .skip(2)
                    .all(|row| row.contains("\tundetermined\t"))
            );
            std::mem::swap(&mut p.group1, &mut p.group2);
        }
    }

    #[test]
    fn comparable_libraries_recover_a_signal_despite_unequal_depth() {
        let folder = tempfile::tempdir().unwrap();
        let p = params(folder.path(), 5);
        let mut table = "id\tsequence\tempty".to_string();
        let mut pop = "empty\tF\n".to_string();
        for i in 0..40 {
            let group = if i < 20 { "M" } else { "F" };
            pop += &format!("s{i}\t{group}\n");
            table += &format!("\ts{i}");
        }
        // Twelve shallow males and twelve deep females cannot contribute
        // to discovery. Eight of each sex share the same sequencing effort.
        for row in 0..120 {
            table += &format!("\n{row}\tACGT\t0");
            if row < 100 {
                table += &format!(
                    "{}{}{}",
                    "\t2".repeat(12),
                    "\t20".repeat(16),
                    "\t40".repeat(12)
                );
            } else {
                table += &format!("{}{}", "\t10".repeat(20), "\t0".repeat(20));
            }
        }
        std::fs::write(&p.markers_table_path, table).unwrap();
        std::fs::write(&p.popmap_file_path, pop).unwrap();
        let summary = run(&p).unwrap();
        assert_eq!(summary.system, "XY");
        assert_eq!((summary.n_g1_markers, summary.n_g2_markers), (20, 0));
        let body = std::fs::read_to_string(&p.output_file_path).unwrap();
        assert!(body.contains(";depth_check:matched;fit_g1:8;fit_g2:8"));
        assert!(
            body.contains("empty\tF\tambiguous\tambiguous\t0\t0\t0\t0.5\t"),
            "{body}"
        );
    }

    #[test]
    fn only_the_two_compared_groups_contribute_markers() {
        let folder = tempfile::tempdir().unwrap();
        let p = params(folder.path(), 1);
        std::fs::write(&p.popmap_file_path, "a\tM\nb\tF\nc\tother\n").unwrap();
        std::fs::write(
            &p.markers_table_path,
            "id\tsequence\ta\tb\tc\n0\tACGT\t0\t0\t9\n",
        )
        .unwrap();
        let summary = run(&p).unwrap();
        assert_eq!(summary.n_markers, 0);
        assert_eq!((summary.pi_g1, summary.pi_g2), (0.0, 0.0));
        assert_eq!(summary.system, "undifferentiated");

        let mut invalid = p.clone();
        invalid.min_depth = 0;
        assert!(run(&invalid).is_err());
        invalid = p.clone();
        invalid.min_informative_markers = 0;
        assert!(run(&invalid).is_err());
        for x in [0.5, 0.1, 1.1, f64::INFINITY, f64::NAN] {
            invalid = p.clone();
            invalid.posterior_threshold = x;
            assert!(run(&invalid).is_err());
            invalid = p.clone();
            invalid.linked_prevalence = x;
            assert!(run(&invalid).is_err());
        }
    }

    #[test]
    fn too_few_common_tags_leave_every_individual_alike() {
        let folder = tempfile::tempdir().unwrap();
        let params = params(folder.path(), 1);
        std::fs::write(&params.popmap_file_path, "a\tM\nb\tM\nc\tF\nd\tF\n").unwrap();
        let mut table = "#Number of markers : 49\nid\tsequence\ta\tb\tc\td\n".to_string();
        for marker in 0..49 {
            table += &format!("{marker}\tACGT\t9\t9\t9\t1\n");
        }
        std::fs::write(&params.markers_table_path, table).unwrap();
        assert_eq!(run(&params).unwrap().n_common_tags, 0);
        let text = std::fs::read_to_string(&params.output_file_path).unwrap();
        assert!(
            text.lines().skip(2).all(|line| line.ends_with("\tNA")),
            "{text}"
        );
    }

    #[test]
    fn sexcheck_infers_xy_system_and_flags_sex_reversed_individual() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let pop = dir.path().join("popmap.tsv");
        let out = dir.path().join("sexcheck.tsv");

        // 10 males (m0..m9), 10 females (f0..f9).
        // m9 is actually an XX male (sex-reversed / mislabelled: lacks all Y markers!).
        // f9 is actually an XY female (carries all Y markers!).
        let mut pf = std::fs::File::create(&pop).unwrap();
        for i in 0..10 {
            writeln!(pf, "m{i}\tM").unwrap();
        }
        for i in 0..10 {
            writeln!(pf, "f{i}\tF").unwrap();
        }

        let mut tf = std::fs::File::create(&table).unwrap();
        writeln!(tf, "#Number of markers : 115").unwrap();
        write!(tf, "id\tsequence").unwrap();
        for i in 0..10 {
            write!(tf, "\tm{i}").unwrap();
        }
        for i in 0..10 {
            write!(tf, "\tf{i}").unwrap();
        }
        writeln!(tf).unwrap();

        // 100 autosomal markers (present equally in both sexes).
        for m in 0..100 {
            write!(tf, "{m}\tACGTACGT{:04}", m).unwrap();
            for j in 0..20 {
                let d = if (m + j) % 2 == 0 { 10 } else { 0 };
                write!(tf, "\t{d}").unwrap();
            }
            writeln!(tf).unwrap();
        }
        // 15 Y-linked markers: present in m0..m8 AND f9, absent in m9 AND f0..f8!
        for m in 100..115 {
            write!(tf, "{m}\tGGGGTTTT{:04}", m).unwrap();
            for i in 0..10 {
                let d = if i < 9 { 12 } else { 0 }; // m9 is XX!
                write!(tf, "\t{d}").unwrap();
            }
            for i in 0..10 {
                let d = if i == 9 { 12 } else { 0 }; // f9 is XY!
                write!(tf, "\t{d}").unwrap();
            }
            writeln!(tf).unwrap();
        }

        let summary = run(&params(dir.path(), 1)).expect("sexcheck must succeed");

        assert_eq!(summary.system, "XY");
        assert_eq!(summary.n_g1_markers, 15);
        assert_eq!(summary.n_g2_markers, 0);

        let body = std::fs::read_to_string(&out).unwrap();
        let mut swaps: Vec<String> = Vec::new();
        for line in body.lines().filter(|l| !l.starts_with('#')).skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols[3] == "discordant_swap" {
                swaps.push(format!("{}->{}", cols[0], cols[2]));
            }
        }
        assert_eq!(swaps, vec!["m9->F", "f9->M"], "body:\n{body}");
    }
}
