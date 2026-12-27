// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `classify` command: what kind of marker each sex-linked tag is.
//!
//! A tag of a depth table is one exact sequence, so a place with two versions
//! gives two tags. A tag that is more common in one sex can come from a place of
//! the Y at which the X gives no tag, it can be the version that the Y has of a
//! sequence that the X has too, or a version that some X carry as well. Presence
//! and absence do not tell these apart. The reads of the other versions do.
//!
//! The command makes four passes over the table:
//!
//! 1. count the markers for the correction of the p-values,
//! 2. choose the markers: by the association test, or from a list,
//! 3. draw samples of tags for the library sizes and the model of the reads,
//! 4. find the other versions of all chosen and sampled tags, and add up their
//!    reads.
//!
//! [`crate::copy_model`] then compares, for every chosen marker, which versions
//! X and Y chromosomes can carry. Samples are drawn by a hash of the sequence,
//! so that neither the order of the table nor the number of threads matters.

use crate::bitset::GroupMask;
use crate::commands::cmh;
use crate::copy_model::{
    Cohort, CopyFit, CopyModel, CopyPriors, Integration, MarkerKind, ReadModel,
};
use crate::defaults::{self, classify as own};
use crate::marker::Marker;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::read_model::{COMMON, Estimates, MIN_COMMON_TAGS, TagAndOthers, library_sizes};
use crate::source::{MarkerStream, fold_markers};
use crate::stats::{self, Cg};
use crate::test_method::{AssociationLattice, CorrectionMethod, TestMethod};
use crate::versions::{VersionDifference, VersionIndex, VersionLimits};
use ahash::{AHashMap, AHashSet};
use std::collections::{BinaryHeap, HashMap};
use std::fmt::{self, Display};
use std::io::{BufRead, Write};
use std::path::Path;

/// Tags in the sample for library sizes and the spread of the depth.
const COMMON_SAMPLE: usize = 2_000;
/// Tags in the sample for places with two versions.
const PAIR_SAMPLE: usize = 6_000;
/// Shares of the individuals that carry a tag of the second sample.
const PAIR_CARRIERS: (f64, f64) = (0.25, 0.95);
/// A version is more than sequencing errors of a tag when it has this share of
/// the reads of the tag.
const REAL_VERSION: f64 = 0.02;
/// An individual shows a version with this many reads and this share of the
/// reads at the place.
const SHOWN: (u32, f64) = (2, 0.02);
/// Reads of a marker in the individuals whose share of it is reported.
const CARRIER_READS: u32 = 5;
/// Reads of one copy in an average library, enough to see every copy.
const PERFECT_READS: f64 = 30.0;

/// Arguments for `classify`.
#[derive(Clone, Debug)]
pub struct ClassifyParams {
    /// Path of the marker depth table. It has to list all tags, because the
    /// other versions of a marker are looked up in it.
    pub markers_table_path: String,
    /// Path of the population map. A third column gives the stratum.
    pub popmap_file_path: String,
    /// Optional two-column file with the stratum of each individual. It replaces
    /// the third column of the population map.
    pub strata_file_path: Option<String>,
    /// Optional output of `sexcheck`. Its posterior replaces the reported group.
    pub sexcheck_file_path: Option<String>,
    /// Optional table with the identifiers of the markers to classify. Without
    /// it the association test chooses them.
    pub markers_file_path: Option<String>,
    /// Path of the TSV output file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying a marker in the
    /// association test. The copy model uses every read.
    pub min_depth: u16,
    /// P-value cutoff before multiple-testing correction.
    pub signif_threshold: f32,
    /// Multiple-testing correction: `bonferroni` or `none`.
    pub correction: CorrectionMethod,
    /// Association test: `chisq`, `fisher`, or `gtest`.
    pub test_method: TestMethod,
    /// Limits within which two tags count as versions of one sequence.
    pub limits: VersionLimits,
    /// Probability that the reported group of an individual is wrong.
    pub label_error: f64,
    /// Probability that the group of an individual in the `sexcheck` table is wrong.
    /// It limits the posterior of these individuals in place of `label_error`.
    pub sexcheck_error: f64,
    /// Prior probabilities of the copy model.
    pub priors: CopyPriors,
    /// A kind is named when its posterior probability reaches this value.
    pub min_posterior: f64,
    /// Group with two different sex chromosomes. Empty means the group in which
    /// most of the chosen markers are more common.
    pub heterogametic: String,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

impl ClassifyParams {
    /// Default settings for a marker depth table, a population map and the file
    /// to write.
    pub fn new(markers_table: String, popmap: String, output_file: String) -> Self {
        ClassifyParams {
            markers_table_path: markers_table,
            popmap_file_path: popmap,
            strata_file_path: None,
            sexcheck_file_path: None,
            markers_file_path: None,
            output_file_path: output_file,
            min_depth: defaults::MIN_DEPTH,
            signif_threshold: defaults::SIGNIF_THRESHOLD,
            correction: defaults::CORRECTION,
            test_method: defaults::TEST_METHOD,
            limits: VersionLimits::up_to(own::MAX_DIFFERENCES, own::MAX_GAP),
            label_error: own::LABEL_ERROR,
            sexcheck_error: own::SEXCHECK_ERROR,
            priors: CopyPriors {
                linked: own::LINKAGE_PRIOR,
                ..CopyPriors::copies_v1()
            },
            min_posterior: own::MIN_POSTERIOR,
            heterogametic: String::new(),
            group1: String::new(),
            group2: String::new(),
        }
    }
}

/// What `classify` found.
#[derive(Clone, Debug)]
pub struct ClassifySummary {
    /// Group with two different sex chromosomes.
    pub heterogametic: String,
    /// Number of individuals that the model compares.
    pub n_individuals: usize,
    /// Number of markers in the table, all of which count as tested.
    pub n_markers: u64,
    /// Number of markers of each kind, in the order of [`MarkerKind::ALL`].
    pub kinds: [usize; 6],
    /// Number of markers without a clear kind.
    pub unresolved: usize,
    /// Model of the reads.
    pub read_model: ReadModel,
    /// Number of tags behind the spread of the depth, zero for the default.
    pub depth_tags: usize,
    /// Number of places behind the comparison of two versions, zero for the
    /// default.
    pub version_pairs: usize,
    /// `F_ST` between the strata. `None` with a single stratum.
    pub strata_fst: Option<f64>,
    /// Number of places behind this value, zero for the default.
    pub strata_places: usize,
    /// Largest probabilities of [`MarkerKind::YwOnly`] and
    /// [`MarkerKind::YwVersion`] that these individuals allow, for a marker that
    /// every Y carries and no X. `None` without a marker to classify.
    pub highest: Option<[f64; 2]>,
}

/// One line with the number of markers of each kind.
impl Display for ClassifySummary {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let markers = self.kinds.iter().sum::<usize>() + self.unresolved;
        write!(
            f,
            "{markers} markers, heterogametic group {}",
            self.heterogametic
        )?;
        for (kind, count) in MarkerKind::ALL.iter().zip(self.kinds) {
            write!(f, ", {count} {}", kind.label())?;
        }
        write!(f, ", {} unresolved", self.unresolved)
    }
}

/// Run `classify` from file paths in `params`.
pub fn run(params: &ClassifyParams) -> Result<ClassifySummary, Box<dyn std::error::Error>> {
    let (popmap, strata) = load_popmap(params)?;
    let config = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream =
        MarkersTableStream::open(Path::new(&params.markers_table_path), Some(&popmap), config)?;
    run_with_source(&stream, &popmap, strata.as_ref(), params)
}

/// Stratum of each individual, by name.
type Strata = HashMap<String, String>;

/// Population map with the strata, if there are any.
fn load_popmap(
    params: &ClassifyParams,
) -> Result<(Popmap, Option<Strata>), Box<dyn std::error::Error>> {
    let path = Path::new(&params.popmap_file_path);
    let strata = params.strata_file_path.as_deref().map(Path::new);
    if strata.is_some() || columns_of(path)? > 2 {
        let (popmap, strata) = cmh::load_popmap_and_strata(path, strata)?;
        Ok((popmap, Some(strata)))
    } else {
        Ok((Popmap::from_file(path)?, None))
    }
}

/// Number of columns in the first line that is no comment.
fn columns_of(path: &Path) -> Result<usize, String> {
    let lines = lines_of(path, "popmap")?;
    Ok(lines.first().map_or(0, |line| line.split('\t').count()))
}

/// Lines of a file without comments and empty lines.
fn lines_of(path: &Path, what: &str) -> Result<Vec<String>, String> {
    lines_with_comments(path, what, |_| {})
}

fn lines_with_comments(
    path: &Path,
    what: &str,
    mut comment: impl FnMut(&str),
) -> Result<Vec<String>, String> {
    let file = std::fs::File::open(path)
        .map_err(|error| format!("cannot open {what} {}: {error}", path.display()))?;
    let mut lines = Vec::new();
    for line in std::io::BufReader::new(file).lines() {
        let line = line.map_err(|error| format!("cannot read {}: {error}", path.display()))?;
        let line = line.trim_end_matches('\r');
        if line.starts_with('#') {
            comment(line);
        } else if !line.is_empty() {
            lines.push(line.to_string());
        }
    }
    Ok(lines)
}

/// Run `classify` against an open `MarkerStream` that keeps sequences and depths.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    strata: Option<&HashMap<String, String>>,
    params: &ClassifyParams,
) -> Result<ClassifySummary, Box<dyn std::error::Error>> {
    check(params)?;
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &source.header().columns[2..])?;

    log::info!("classify pass 1: counting markers");
    let n_markers = source.count_markers()?;
    log::info!("classify pass 2: choosing among {n_markers} markers");
    let chosen = choose_markers(source, popmap, &groups, n_markers, params)?;
    let heterogametic = heterogametic_group(&chosen, &groups, &params.heterogametic)?;
    let mut people = People::new(source, popmap, strata, &groups, heterogametic, params)?;

    let Classified {
        estimates,
        highest,
        rows,
    } = if chosen.is_empty() {
        eprintln!("warning: classify: no marker passes the association test");
        Classified {
            estimates: Estimates::none(),
            highest: None,
            rows: Vec::new(),
        }
    } else {
        classify_markers(source, &mut people, &chosen, params)?
    };
    if let Some([highest, _]) = highest
        && highest < params.min_posterior
    {
        eprintln!(
            "warning: classify: with these individuals the probability of YW-only stays below {}, at about {highest:.2} for the clearest marker; individuals of more populations raise it",
            params.min_posterior
        );
    }
    let mut summary = ClassifySummary {
        heterogametic: if chosen.is_empty() && params.heterogametic.is_empty() {
            "undetermined".to_string()
        } else {
            heterogametic.to_string()
        },
        n_individuals: people.members.len(),
        n_markers,
        kinds: [0; 6],
        unresolved: 0,
        read_model: estimates.model,
        depth_tags: estimates.depth_tags,
        version_pairs: estimates.version_pairs,
        strata_fst: (people.n_strata > 1).then_some(estimates.strata_fst),
        strata_places: estimates.strata_places,
        highest,
    };
    for row in &rows {
        match row.kind {
            Some(kind) => summary.kinds[kind as usize] += 1,
            None => summary.unresolved += 1,
        }
    }
    write_table(params, &groups, &summary, &people, &rows)?;
    Ok(summary)
}

/// Reject values that no run can use before the table is read.
fn check(params: &ClassifyParams) -> Result<(), String> {
    if !(params.signif_threshold > 0.0 && params.signif_threshold <= 1.0) {
        return Err("classify: --signif-threshold must be in (0, 1]".to_string());
    }
    if matches!(params.correction, CorrectionMethod::Fdr) {
        return Err(
            "classify: --correction fdr is not supported; run signif with --correction fdr \
             and pass its table with --markers"
                .to_string(),
        );
    }
    for (option, error) in [
        ("--label-error", params.label_error),
        ("--sexcheck-error", params.sexcheck_error),
    ] {
        if !(error > 0.0 && error < 0.5) {
            return Err(format!(
                "classify: {option} must lie between 0 and 0.5, got {error}"
            ));
        }
    }
    if !(params.min_posterior >= 0.0 && params.min_posterior <= 1.0) {
        return Err(format!(
            "classify: --min-posterior must lie between 0 and 1, got {}",
            params.min_posterior
        ));
    }
    if params.limits.max_differences > 20 || params.limits.max_gap > 100 {
        return Err(
            "classify: at most 20 differences and gaps of at most 100 bases are supported"
                .to_string(),
        );
    }
    params.priors.validate()
}

/// The group with two different sex chromosomes: the wanted one, or the one in
/// which most markers are more common.
fn heterogametic_group<'a>(
    chosen: &[Chosen],
    groups: &'a GroupConfig,
    wanted: &str,
) -> Result<&'a str, String> {
    let both = [groups.group1.as_str(), groups.group2.as_str()];
    if !wanted.is_empty() {
        return both
            .into_iter()
            .find(|&group| group == wanted)
            .ok_or_else(|| {
                format!(
                    "classify: --heterogametic \"{wanted}\" is neither \"{}\" nor \"{}\"",
                    both[0], both[1]
                )
            });
    }
    let in_first = chosen.iter().filter(|marker| marker.bias > 0.0).count();
    let in_second = chosen.iter().filter(|marker| marker.bias < 0.0).count();
    if !chosen.is_empty() && in_first == in_second {
        return Err(format!(
            "classify: {in_first} markers favour each group. Specify --heterogametic {} or --heterogametic {}",
            both[0], both[1]
        ));
    }
    Ok(both[usize::from(in_second > in_first)])
}

/// What passes 3 and 4 give.
struct Classified<'a> {
    estimates: Estimates,
    /// See [`ClassifySummary::highest`].
    highest: Option<[f64; 2]>,
    rows: Vec<Row<'a>>,
}

/// Passes 3 and 4, and the model for every chosen marker.
fn classify_markers<'a, S: MarkerStream>(
    source: &S,
    people: &mut People,
    chosen: &'a [Chosen],
    params: &ClassifyParams,
) -> Result<Classified<'a>, Box<dyn std::error::Error>> {
    log::info!("classify pass 3: sampling tags for the model of the reads");
    let Samples { common, pairs } = draw_samples(source, people)?;
    let (mut common, mut pairs) = (common.sorted(), pairs.sorted());
    let kept = people.set_library_sizes(&common)?;
    for tag in common.iter_mut().chain(&mut pairs) {
        let mut kept = kept.iter();
        tag.reads.retain(|_| *kept.next().unwrap_or(&false));
    }

    log::info!(
        "classify pass 4: searching versions of {} markers and {} sampled tags",
        chosen.len(),
        common.len() + pairs.len()
    );
    let found = find_versions(source, people, chosen, &common, &pairs, params.limits)?;
    let (of_chosen, of_samples) = found.tags.split_at(chosen.len());
    let (of_common, of_pairs) = of_samples.split_at(common.len());
    let estimates = estimate_read_model(people, (&common, of_common), (&pairs, of_pairs));

    let cohort = people.cohort(estimates.strata_fst);
    let model = CopyModel::new(
        estimates.model,
        &params.priors,
        &cohort,
        Integration::for_cohort(&cohort),
    )?;
    let loci = number_loci(chosen.len(), &found.links);
    let rows = map_all(chosen, |at, marker| {
        let reads = people.reads(&marker.depths);
        let fit = model.fit(&reads, &of_chosen[at].reads);
        Row::new(
            marker,
            loci[at],
            fit,
            &reads,
            &of_chosen[at],
            people,
            params,
        )
    });
    Ok(Classified {
        estimates,
        highest: Some(highest_probabilities(&model, people)),
        rows,
    })
}

/// Largest probabilities of "YW-only" and "YW-version" that the individuals
/// allow. Every Y carries the perfect marker and no X does, and in the second
/// case every X shows another version. What is missing to 1 is the chance that
/// some X in the populations carry the marker and none of them was sampled.
fn highest_probabilities(model: &CopyModel, people: &People) -> [f64; 2] {
    let reads = |copies: fn(f64) -> f64| -> Vec<u32> {
        (people.members.iter())
            .map(|person| {
                let y = f64::from(u8::from(person.probability > 0.5));
                (PERFECT_READS * person.library_size * copies(y)).round() as u32
            })
            .collect()
    };
    let tag = reads(|y| y);
    [
        (MarkerKind::YwOnly, reads(|_| 0.0)),
        (MarkerKind::YwVersion, reads(|y| 2.0 - y)),
    ]
    .map(|(kind, other)| {
        model
            .fit(&tag, &other)
            .map_or(0.0, |fit| fit.posterior[kind as usize])
    })
}

/// Call `f` for every item, in parallel when possible. Results keep the order.
fn map_all<'a, T: Sync, U: Send>(
    items: &'a [T],
    f: impl Fn(usize, &'a T) -> U + Sync + Send,
) -> Vec<U> {
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        items
            .par_iter()
            .with_max_len(1)
            .enumerate()
            .map(|(at, item)| f(at, item))
            .collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        items
            .iter()
            .enumerate()
            .map(|(at, item)| f(at, item))
            .collect()
    }
}

/// A marker to classify.
struct Chosen {
    id: String,
    sequence: String,
    depths: Vec<u16>,
    /// Carriers in the first and in the second group.
    present: [u32; 2],
    p: f64,
    /// Share of carriers in the first group minus that in the second one.
    bias: f64,
}

/// Markers that pass the association test, or those of a list, in table order.
fn choose_markers<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    groups: &GroupConfig,
    n_markers: u64,
    params: &ClassifyParams,
) -> Result<Vec<Chosen>, Box<dyn std::error::Error>> {
    let n_columns = source.header().n_individuals;
    let mask1 = GroupMask::from_columns(source.groups(), &groups.group1, n_columns);
    let mask2 = GroupMask::from_columns(source.groups(), &groups.group2, n_columns);
    popmap.check_compared_columns(&groups.group1, mask1.count(), &groups.group2, mask2.count())?;
    let total1 = popmap.get_count(&groups.group1);
    let total2 = popmap.get_count(&groups.group2);
    let lattice = AssociationLattice::build(params.test_method, total1, total2);
    let tests = match params.correction {
        CorrectionMethod::None => 1.0,
        _ => n_markers.max(1) as f64,
    };
    let threshold = f64::from(params.signif_threshold) / tests;
    let listed = params
        .markers_file_path
        .as_deref()
        .map(|path| read_identifiers(Path::new(path)))
        .transpose()?;

    let choose = |marker: &Marker| -> Option<Chosen> {
        let present = [&mask1, &mask2].map(|mask| marker.presence.count_masked(mask));
        let p = lattice.p(present[0], present[1]);
        let wanted = match &listed {
            Some(listed) => listed.contains(&marker.id),
            None => marker.n_individuals > 0 && p < threshold,
        };
        wanted.then(|| Chosen {
            id: marker.id.clone(),
            sequence: marker.sequence.clone(),
            depths: marker.individual_depths.clone(),
            present,
            p,
            bias: stats::group_bias(present[0], total1, present[1], total2),
        })
    };
    #[cfg(feature = "parallel")]
    let chosen = source.par_filter_map_collect(choose)?;
    #[cfg(not(feature = "parallel"))]
    let chosen = {
        let mut chosen = Vec::new();
        source.for_each(|marker| chosen.extend(choose(marker)))?;
        chosen
    };

    if let Some(listed) = &listed {
        if chosen.is_empty() {
            return Err("classify: the table has none of the listed markers".into());
        }
        if chosen.len() < listed.len() {
            eprintln!(
                "warning: classify: the table has {} of the {} listed markers",
                chosen.len(),
                listed.len()
            );
        }
    }
    Ok(chosen)
}

/// Identifiers in the column `id` or `Marker_id` of a table with a header line,
/// or in the first column of a list without one.
fn read_identifiers(path: &Path) -> Result<AHashSet<String>, String> {
    let lines = lines_of(path, "marker list")?;
    let column_of_header = lines.first().and_then(|line| {
        line.split('\t')
            .position(|name| name == "id" || name == "Marker_id")
    });
    let identifiers: AHashSet<String> = lines
        .iter()
        .skip(usize::from(column_of_header.is_some()))
        .filter_map(|line| line.split('\t').nth(column_of_header.unwrap_or(0)))
        .map(str::to_string)
        .collect();
    if identifiers.is_empty() {
        return Err(format!("classify: no markers in {}", path.display()));
    }
    Ok(identifiers)
}

/// An individual that the model compares.
struct Person {
    /// Position among the depths of a marker.
    column: usize,
    name: String,
    /// Whether it is reported in the second group.
    second: bool,
    /// Whether it is reported in the group with two different sex chromosomes.
    heterogametic: bool,
    /// Probability that it has two different sex chromosomes.
    probability: f64,
    stratum: usize,
    library_size: f64,
}

struct People {
    members: Vec<Person>,
    n_strata: usize,
}

impl People {
    fn new<S: MarkerStream>(
        source: &S,
        popmap: &Popmap,
        strata: Option<&Strata>,
        groups: &GroupConfig,
        heterogametic: &str,
        params: &ClassifyParams,
    ) -> Result<Self, String> {
        let checked = params
            .sexcheck_file_path
            .as_deref()
            .map(|path| read_sexcheck(Path::new(path), groups))
            .transpose()?;
        let mut members = Vec::new();
        let mut numbers: HashMap<&str, usize> = HashMap::new();
        let (mut without_stratum, mut unchecked) = (Vec::new(), Vec::new());
        for (column, name) in source.header().columns.iter().skip(2).enumerate() {
            let Some(group) = popmap
                .get_group(name)
                .filter(|&group| group == groups.group1 || group == groups.group2)
            else {
                continue;
            };
            let stratum = match strata {
                None => "",
                Some(strata) => match strata.get(name) {
                    Some(stratum) => stratum,
                    None => {
                        without_stratum.push(name.as_str());
                        continue;
                    }
                },
            };
            let is_heterogametic = group == heterogametic;
            let mut probability = f64::from(is_heterogametic);
            let mut error = params.label_error;
            if let Some(checked) = &checked {
                if let Some(&first) = checked.get(name) {
                    let in_first = heterogametic == groups.group1;
                    probability = if in_first { first } else { 1.0 - first };
                    error = params.sexcheck_error;
                } else {
                    unchecked.push(name.as_str());
                }
            }
            let next = numbers.len();
            members.push(Person {
                column,
                name: name.clone(),
                second: group == groups.group2,
                heterogametic: is_heterogametic,
                probability: probability.clamp(error, 1.0 - error),
                stratum: *numbers.entry(stratum).or_insert(next),
                library_size: 1.0,
            });
        }
        warn_of(&without_stratum, "left out, no stratum");
        warn_of(&unchecked, "no result of sexcheck, reported group used");
        let n_strata = numbers.len();
        let people = People { members, n_strata };
        people.require_both_groups()?;
        Ok(people)
    }

    fn require_both_groups(&self) -> Result<(), String> {
        for heterogametic in [true, false] {
            if !(self.members.iter()).any(|person| person.heterogametic == heterogametic) {
                return Err(format!(
                    "classify: the table has no individual of the {} group to compare",
                    if heterogametic {
                        "heterogametic"
                    } else {
                        "homogametic"
                    }
                ));
            }
        }
        Ok(())
    }

    /// Set the library sizes from the most common tags and leave out individuals
    /// without reads in them. Returns who stays.
    fn set_library_sizes(&mut self, common: &[SampledTag]) -> Result<Vec<bool>, String> {
        let Some(enough) = (0..COMMON.len())
            .map(|level| common.partition_point(|tag| tag.level <= level))
            .find(|&tags| tags >= MIN_COMMON_TAGS)
        else {
            return Err(format!(
                "classify: the library sizes need at least {MIN_COMMON_TAGS} tags that half of the individuals carry, found {}; the table has to list all tags, not only chosen ones",
                common.len()
            ));
        };
        let tags = common[..enough].iter().map(|tag| tag.reads.as_slice());
        let sizes = library_sizes(tags, self.members.len());
        for (person, &size) in self.members.iter_mut().zip(&sizes) {
            person.library_size = size;
        }
        let empty: Vec<&str> = (self.members.iter())
            .filter(|person| person.library_size <= 0.0)
            .map(|person| person.name.as_str())
            .collect();
        warn_of(&empty, "left out, no reads in the common tags");
        self.members.retain(|person| person.library_size > 0.0);
        self.require_both_groups()?;
        Ok(sizes.iter().map(|&size| size > 0.0).collect())
    }

    /// Reads of the individuals from the depths of a marker.
    fn reads(&self, depths: &[u16]) -> Vec<u32> {
        self.members
            .iter()
            .map(|person| depths.get(person.column).map_or(0, |&depth| depth.into()))
            .collect()
    }

    /// Number of individuals with reads of a marker.
    fn carriers(&self, depths: &[u16]) -> usize {
        self.members
            .iter()
            .filter(|person| depths.get(person.column).is_some_and(|&depth| depth > 0))
            .count()
    }

    fn strata(&self) -> Vec<Vec<usize>> {
        let mut strata = vec![Vec::new(); self.n_strata];
        for (number, person) in self.members.iter().enumerate() {
            strata[person.stratum].push(number);
        }
        strata
    }

    fn cohort(&self, strata_fst: f64) -> Cohort {
        Cohort {
            library_size: self.members.iter().map(|p| p.library_size).collect(),
            heterogametic: self.members.iter().map(|p| p.probability).collect(),
            strata: self.strata(),
            strata_fst,
        }
    }
}

fn warn_of(names: &[&str], what: &str) {
    if !names.is_empty() {
        eprintln!("warning: classify: {what}: {}", names.join(", "));
    }
}

/// Posterior probability of the first group for each individual, from the output
/// of `sexcheck`. Individuals that it calls `undetermined` are left out, because
/// their posterior is a placeholder.
fn read_sexcheck(path: &Path, groups: &GroupConfig) -> Result<HashMap<String, f64>, String> {
    let lines = lines_with_comments(path, "sexcheck table", |line| {
        if line.starts_with("#source:rsx-sexcheck;")
            && let Some(depths) = line
                .split(';')
                .find_map(|s| s.strip_prefix("opposite_depths:"))
            && !matches!(depths, "none" | "NA" | "")
        {
            eprintln!(
                "warning: classify: the sexcheck panel supports the opposite group at read depths {depths}. Treat assignments from this table as depth-sensitive."
            );
        }
    })?;
    let mut rows = lines
        .iter()
        .map(|line| line.split('\t').collect::<Vec<_>>());
    let header = rows.next().unwrap_or_default();
    let find = |name: String| header.iter().position(|column| *column == name);
    let first = find(format!("Posterior_{}", groups.group1));
    let second = find(format!("Posterior_{}", groups.group2));
    let (Some(sample), Some(posterior)) = (find("Sample".to_string()), first.or(second)) else {
        return Err(format!(
            "classify: {} has no columns Sample and Posterior_{}; expected the output of sexcheck",
            path.display(),
            groups.group1
        ));
    };
    let status = find("Status".to_string());
    rows.filter(|row| status.and_then(|at| row.get(at)) != Some(&"undetermined"))
        .map(|row| {
            let field = |at: usize| row.get(at).copied().unwrap_or_default();
            match field(posterior).parse::<f64>() {
                Ok(p) if (0.0..=1.0).contains(&p) => Ok((
                    field(sample).to_string(),
                    if first.is_some() { p } else { 1.0 - p },
                )),
                _ => Err(format!(
                    "classify: {}: \"{}\" is no probability",
                    path.display(),
                    field(posterior)
                )),
            }
        })
        .collect()
}

/// A tag drawn for the library sizes or for the model of the reads.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
struct SampledTag {
    /// First entry of [`COMMON`] that the tag reaches.
    level: usize,
    hash: u64,
    sequence: String,
    /// Reads of each individual.
    reads: Vec<u32>,
}

/// The tags with the lowest level and the smallest hashes.
#[derive(Clone)]
struct Sample {
    size: usize,
    tags: BinaryHeap<SampledTag>,
}

impl Sample {
    fn new(size: usize) -> Self {
        Sample {
            size,
            tags: BinaryHeap::new(),
        }
    }

    /// Add the tag that `make` returns unless it comes after all kept ones.
    fn offer(&mut self, level: usize, hash: u64, make: impl FnOnce() -> SampledTag) {
        let full = self.tags.len() >= self.size;
        let last = self.tags.peek().map(|last| (last.level, last.hash));
        if !full || last.is_some_and(|last| (level, hash) <= last) {
            self.tags.push(make());
            if full {
                self.tags.pop();
            }
        }
    }

    fn merge(mut self, other: Sample) -> Sample {
        for tag in other.tags {
            self.offer(tag.level, tag.hash, || tag.clone());
        }
        self
    }

    fn sorted(self) -> Vec<SampledTag> {
        self.tags.into_sorted_vec()
    }
}

#[derive(Clone)]
struct Samples {
    /// Tags that most individuals carry.
    common: Sample,
    /// Tags that some individuals carry and others do not.
    pairs: Sample,
}

/// Draw both samples from the table.
fn draw_samples<S: MarkerStream>(source: &S, people: &People) -> std::io::Result<Samples> {
    let n = people.members.len() as f64;
    fold_markers(
        source,
        Samples {
            common: Sample::new(COMMON_SAMPLE),
            pairs: Sample::new(PAIR_SAMPLE),
        },
        |samples, marker| {
            let carriers = people.carriers(&marker.individual_depths) as f64;
            let level = COMMON.iter().position(|&share| carriers >= share * n);
            let polymorphic = carriers >= PAIR_CARRIERS.0 * n && carriers <= PAIR_CARRIERS.1 * n;
            if level.is_none() && !polymorphic {
                return;
            }
            let hash = hash_of(marker.sequence.as_bytes());
            let tag = |level: usize| SampledTag {
                level,
                hash,
                sequence: marker.sequence.clone(),
                reads: people.reads(&marker.individual_depths),
            };
            if let Some(level) = level {
                samples.common.offer(level, hash, || tag(level));
            }
            if polymorphic {
                samples.pairs.offer(0, hash, || tag(0));
            }
        },
        |a, b| Samples {
            common: a.common.merge(b.common),
            pairs: a.pairs.merge(b.pairs),
        },
    )
}

/// Hash that is the same on every machine (FNV-1a with a final mix).
fn hash_of(sequence: &[u8]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    for &base in sequence {
        hash = (hash ^ u64::from(base)).wrapping_mul(0x0100_0000_01b3);
    }
    hash = (hash ^ (hash >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    hash = (hash ^ (hash >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    hash ^ (hash >> 31)
}

/// The version that is closest to a tag.
#[derive(Clone)]
struct Nearest {
    id: String,
    sequence: String,
    difference: VersionDifference,
    reads: u64,
}

impl Nearest {
    /// The closer one of two versions, then the one with more reads.
    fn or_closer(self, other: Nearest) -> Nearest {
        let key = |version: &Nearest| {
            (
                version.difference.rank(),
                std::cmp::Reverse(version.reads),
                version.sequence.clone(),
            )
        };
        if key(&other) < key(&self) {
            other
        } else {
            self
        }
    }
}

/// Other versions of one tag.
#[derive(Clone, Default)]
struct OtherVersions {
    /// Reads of all other versions together, for each individual.
    reads: Vec<u32>,
    /// Number of versions with more reads than sequencing errors cause.
    real: u32,
    /// The closest one of them.
    nearest: Option<Nearest>,
}

impl OtherVersions {
    fn add(&mut self, other: OtherVersions) {
        if self.reads.is_empty() {
            self.reads = other.reads;
        } else {
            for (to, from) in self.reads.iter_mut().zip(other.reads) {
                *to = to.saturating_add(from);
            }
        }
        self.real += other.real;
        self.nearest = match (self.nearest.take(), other.nearest) {
            (Some(a), Some(b)) => Some(a.or_closer(b)),
            (a, b) => a.or(b),
        };
    }
}

/// Other versions of the chosen markers, then of both samples.
struct FoundVersions {
    tags: Vec<OtherVersions>,
    /// Pairs of chosen markers that are versions of each other.
    links: Vec<(usize, usize)>,
}

fn find_versions<S: MarkerStream>(
    source: &S,
    people: &People,
    chosen: &[Chosen],
    common: &[SampledTag],
    pairs: &[SampledTag],
    limits: VersionLimits,
) -> std::io::Result<FoundVersions> {
    let total = |reads: &[u32]| reads.iter().map(|&reads| u64::from(reads)).sum::<u64>();
    // Sequence and reads of every tag whose versions are searched.
    let tags: Vec<(&str, u64)> = (chosen.iter())
        .map(|marker| {
            (
                marker.sequence.as_str(),
                total(&people.reads(&marker.depths)),
            )
        })
        .chain((common.iter().chain(pairs)).map(|tag| (tag.sequence.as_str(), total(&tag.reads))))
        .collect();
    let number_of: AHashMap<&str, usize> = (chosen.iter().enumerate())
        .map(|(number, marker)| (marker.sequence.as_str(), number))
        .collect();
    let sequences: Vec<&str> = tags.iter().map(|&(sequence, _)| sequence).collect();
    let index = VersionIndex::new(&sequences, limits);

    type Found = (AHashMap<usize, OtherVersions>, Vec<(usize, usize)>);
    let (mut found, mut links) = fold_markers(
        source,
        Found::default(),
        |(found, links), marker| {
            let hits = index.find(marker.sequence.as_bytes());
            if hits.is_empty() {
                return;
            }
            let reads = people.reads(&marker.individual_depths);
            let version = total(&reads);
            for (tag, difference) in hits {
                if tag < chosen.len()
                    && let Some(&number) = number_of.get(marker.sequence.as_str())
                {
                    links.push((number, tag));
                }
                let real = version > 0 && version as f64 >= REAL_VERSION * tags[tag].1 as f64;
                found.entry(tag).or_default().add(OtherVersions {
                    reads: reads.clone(),
                    real: real.into(),
                    nearest: real.then(|| Nearest {
                        id: marker.id.clone(),
                        sequence: marker.sequence.clone(),
                        difference,
                        reads: version,
                    }),
                });
            }
        },
        |(mut found, mut links), (more, more_links)| {
            for (tag, versions) in more {
                found.entry(tag).or_default().add(versions);
            }
            links.extend(more_links);
            (found, links)
        },
    )?;
    links.sort_unstable();
    let tags = (0..tags.len())
        .map(|tag| {
            let mut versions = found.remove(&tag).unwrap_or_default();
            versions.reads.resize(people.members.len(), 0);
            versions
        })
        .collect();
    Ok(FoundVersions { tags, links })
}

/// Number the places of the markers from 1, in the order of the table. Markers
/// that are versions of each other share a number.
fn number_loci(n: usize, links: &[(usize, usize)]) -> Vec<usize> {
    // The first marker of each place, reached over any number of steps.
    let mut first: Vec<usize> = (0..n).collect();
    fn root(first: &[usize], mut at: usize) -> usize {
        while first[at] != at {
            at = first[at];
        }
        at
    }
    for &(a, b) in links {
        let (a, b) = (root(&first, a), root(&first, b));
        first[a.max(b)] = a.min(b);
    }
    let mut numbers = AHashMap::new();
    (0..n)
        .map(|at| {
            let next = numbers.len() + 1;
            *numbers.entry(root(&first, at)).or_insert(next)
        })
        .collect()
}

/// Estimate the model of the reads from both samples and their versions.
fn estimate_read_model(
    people: &People,
    common: (&[SampledTag], &[OtherVersions]),
    pairs: (&[SampledTag], &[OtherVersions]),
) -> Estimates {
    let single: Vec<TagAndOthers> = (common.0.iter().zip(common.1))
        .filter(|(tag, versions)| tag.level == 0 && versions.real == 0)
        .map(|(tag, versions)| (tag.reads.as_slice(), versions.reads.as_slice()))
        .collect();
    // Both versions of a place can be in the sample.
    let mut seen = AHashSet::new();
    let double: Vec<TagAndOthers> = (pairs.0.iter().zip(pairs.1))
        .filter(|(tag, versions)| {
            versions.real == 1
                && versions.nearest.as_ref().is_some_and(|nearest| {
                    let (a, b) = (tag.sequence.as_str(), nearest.sequence.as_str());
                    seen.insert((a.min(b), a.max(b)))
                })
        })
        .map(|(tag, versions)| (tag.reads.as_slice(), versions.reads.as_slice()))
        .collect();
    let sizes: Vec<f64> = people.members.iter().map(|p| p.library_size).collect();
    let estimates = Estimates::new(&single, &double, &sizes, &people.strata());
    if people.n_strata > 1 && estimates.strata_places == 0 {
        eprintln!(
            "warning: classify: the sample has too few places that show how far the strata lie apart; F_ST is taken as {}",
            estimates.strata_fst
        );
    }
    for (found, what) in [
        (estimates.depth_tags, "tags without another version"),
        (estimates.version_pairs, "places with two versions"),
    ] {
        if found == 0 {
            eprintln!(
                "warning: classify: the sample has too few {what}; default values describe the reads"
            );
        }
    }
    log::info!("classify: {estimates:?}");
    estimates
}

/// One line of the output.
struct Row<'a> {
    marker: &'a Chosen,
    locus: usize,
    /// `None` when no compared individual has any reads.
    fit: Option<CopyFit>,
    /// `None` when no kind reaches the wanted probability.
    kind: Option<MarkerKind>,
    versions: u32,
    nearest: Option<Nearest>,
    /// Share of the tag in the carriers of the heterogametic group.
    read_share: Option<f64>,
    /// Individuals of each group that show only the tag, the tag and another
    /// version, only other versions, or nothing.
    shown: [[u32; 4]; 2],
}

impl<'a> Row<'a> {
    fn new(
        marker: &'a Chosen,
        locus: usize,
        fit: Option<CopyFit>,
        reads: &[u32],
        versions: &OtherVersions,
        people: &People,
        params: &ClassifyParams,
    ) -> Self {
        let mut shown = [[0; 4]; 2];
        let (mut of_tag, mut at_place) = (0.0, 0.0);
        for ((person, &tag), &other) in people.members.iter().zip(reads).zip(&versions.reads) {
            let all = f64::from(tag) + f64::from(other);
            let shows = |reads: u32| reads >= SHOWN.0 && f64::from(reads) >= SHOWN.1 * all;
            let class = match (shows(tag), shows(other)) {
                (true, false) => 0,
                (true, true) => 1,
                (false, true) => 2,
                (false, false) => 3,
            };
            shown[usize::from(person.second)][class] += 1;
            if person.heterogametic && tag >= CARRIER_READS {
                of_tag += f64::from(tag);
                at_place += all;
            }
        }
        Row {
            marker,
            locus,
            kind: (fit.as_ref().map(CopyFit::best))
                .filter(|&(_, p)| p >= params.min_posterior)
                .map(|(kind, _)| kind),
            fit,
            versions: versions.real,
            nearest: versions.nearest.clone(),
            read_share: if at_place > 0.0 {
                Some(of_tag / at_place)
            } else {
                None
            },
            shown,
        }
    }

    /// Fields of the line, in the order of [`columns`].
    fn fields(&self, n_markers: u64, corrected: bool) -> Vec<String> {
        fn number(value: Option<f64>) -> String {
            text(value.map(Cg))
        }
        fn text(value: Option<impl Display>) -> String {
            value.map_or("NA".to_string(), |value| value.to_string())
        }
        let marker = self.marker;
        let fit = self.fit.as_ref();
        let p = marker.p;
        let p_corrected = if corrected {
            stats::bonferroni_correct(p, n_markers)
        } else {
            p
        };
        let mut fields = vec![
            marker.id.clone(),
            marker.sequence.clone(),
            marker.present[0].to_string(),
            marker.present[1].to_string(),
            Cg(p).to_string(),
            Cg(p_corrected).to_string(),
            self.locus.to_string(),
            self.kind
                .map_or("unresolved", MarkerKind::label)
                .to_string(),
            number(fit.map(|fit| fit.best().1)),
        ];
        for kind in MarkerKind::ALL {
            fields.push(number(fit.map(|fit| fit.posterior[kind as usize])));
        }
        // Copies elsewhere give reads whether the X has the place or not.
        let silent = fit
            .filter(|fit| fit.further_copies == 0)
            .map(|fit| fit.xz_silent);
        let nearest = self.nearest.as_ref();
        fields.extend([
            number(fit.map(|fit| fit.xz_frequency)),
            number(fit.map(|fit| fit.xz_upper95)),
            number(silent),
            number(fit.map(|fit| fit.yw_frequency)),
            number(fit.map(|fit| fit.yw_lower95)),
            text(fit.map(|fit| fit.further_copies)),
            number(fit.map(|fit| fit.p_further_copies)),
            self.versions.to_string(),
            text(nearest.map(|nearest| &nearest.id)),
            text(nearest.map(|nearest| nearest.difference.substitutions)),
            text(nearest.map(|nearest| nearest.difference.gap)),
            number(self.read_share),
        ]);
        fields.extend(self.shown.iter().flatten().map(u32::to_string));
        fields
    }
}

/// Column names for two groups.
fn columns(groups: &GroupConfig) -> Vec<String> {
    let (first, second) = (&groups.group1, &groups.group2);
    let mut columns: Vec<String> = ["id", "sequence"].map(str::to_string).into();
    columns.extend([first, second].map(|group| format!("{group}_Present")));
    columns.extend(["P", "CorrectedP", "Locus", "Kind", "Kind_Posterior"].map(str::to_string));
    columns.extend(MarkerKind::ALL.map(|kind| format!("P_{}", kind.label())));
    columns.extend(
        [
            "XZ_Frequency",
            "XZ_Upper95",
            "XZ_Silent",
            "YW_Frequency",
            "YW_Lower95",
            "Copies_Elsewhere",
            "P_Copies_Elsewhere",
            "Versions",
            "Nearest_Version",
            "Nearest_Substitutions",
            "Nearest_Gap",
            "Read_Share",
        ]
        .map(str::to_string),
    );
    for group in [first, second] {
        for class in ["Tag_Alone", "Both", "Other_Alone", "Neither"] {
            columns.push(format!("{group}_{class}"));
        }
    }
    columns
}

/// Every setting and estimate that the results depend on, for the first line.
fn settings(
    params: &ClassifyParams,
    groups: &GroupConfig,
    summary: &ClassifySummary,
    people: &People,
) -> String {
    let (reads, limits, priors) = (&summary.read_model, params.limits, &params.priors);
    let cohort = people.cohort(summary.strata_fst.unwrap_or(0.0));
    let integration = Integration::for_cohort(&cohort);
    let known = |value: Option<f64>| value.map_or("NA".to_string(), |value| Cg(value).to_string());
    let further: Vec<String> = priors.further_copies.iter().map(u32::to_string).collect();
    let correction = match params.correction {
        CorrectionMethod::Bonferroni => "bonferroni",
        CorrectionMethod::Fdr => "fdr",
        CorrectionMethod::None => "none",
    };
    let test = match params.test_method {
        TestMethod::ChiSquared => "chisq",
        TestMethod::Fisher => "fisher",
        TestMethod::GTest => "gtest",
    };
    let settings: Vec<(&str, String)> = vec![
        ("min_depth", params.min_depth.to_string()),
        ("signif_threshold", params.signif_threshold.to_string()),
        ("correction", correction.to_string()),
        ("test", test.to_string()),
        ("n_markers", summary.n_markers.to_string()),
        ("n_individuals", summary.n_individuals.to_string()),
        ("n_strata", people.n_strata.to_string()),
        ("group1", groups.group1.clone()),
        ("group2", groups.group2.clone()),
        ("heterogametic", summary.heterogametic.clone()),
        ("label_error", Cg(params.label_error).to_string()),
        (
            "sexcheck_error",
            known((params.sexcheck_file_path.as_ref()).map(|_| params.sexcheck_error)),
        ),
        ("linkage_prior", Cg(priors.linked).to_string()),
        ("single_place_prior", Cg(priors.single_place).to_string()),
        ("copies_elsewhere", further.join(",")),
        ("min_posterior", Cg(params.min_posterior).to_string()),
        (
            "highest_yw_only",
            known(summary.highest.map(|both| both[0])),
        ),
        (
            "highest_yw_version",
            known(summary.highest.map(|both| both[1])),
        ),
        ("max_differences", limits.max_differences.to_string()),
        ("max_gap", limits.max_gap.to_string()),
        (
            "max_differences_with_gap",
            limits.max_differences_with_gap.to_string(),
        ),
        ("depth_shape", Cg(reads.depth_shape).to_string()),
        ("errors_from_tag", Cg(reads.errors_from_tag).to_string()),
        ("depth_tags", summary.depth_tags.to_string()),
        ("share_spread", Cg(reads.share_spread).to_string()),
        ("bias_sd", Cg(reads.bias_sd).to_string()),
        ("background", Cg(reads.background).to_string()),
        ("version_pairs", summary.version_pairs.to_string()),
        ("errors_to_tag", Cg(reads.errors_to_tag).to_string()),
        ("strata_fst", known(summary.strata_fst)),
        ("strata_places", summary.strata_places.to_string()),
        ("frequency_nodes", integration.frequency_nodes.to_string()),
        ("silent_nodes", integration.silent_nodes.to_string()),
    ];
    settings
        .iter()
        .map(|(name, value)| format!(";{name}:{value}"))
        .collect()
}

fn write_table(
    params: &ClassifyParams,
    groups: &GroupConfig,
    summary: &ClassifySummary,
    people: &People,
    rows: &[Row],
) -> std::io::Result<()> {
    let file = std::fs::File::create(&params.output_file_path)?;
    let mut output = std::io::BufWriter::new(file);
    writeln!(
        output,
        "#source:rsx-classify{}",
        settings(params, groups, summary, people)
    )?;
    writeln!(output, "{}", columns(groups).join("\t"))?;
    let corrected = !matches!(params.correction, CorrectionMethod::None);
    for row in rows {
        let fields = row.fields(summary.n_markers, corrected);
        writeln!(output, "{}", fields.join("\t"))?;
    }
    output.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::Random;
    use std::fmt::Write as _;
    use std::path::PathBuf;

    const MALES: usize = 20;
    const N: usize = 40;

    /// Depth table with simulated reads. The first half of the individuals has
    /// two different sex chromosomes.
    struct Table {
        random: Random,
        sizes: Vec<f64>,
        rows: Vec<String>,
    }

    impl Table {
        /// 90 tags without another version and 60 places with two versions.
        fn new(start: u64) -> Self {
            let mut random = Random::new(start);
            let sizes = (0..N).map(|_| 0.4 + 0.2 * random.gamma(3)).collect();
            let mut table = Table {
                random,
                sizes,
                rows: Vec::new(),
            };
            for number in 0..90 {
                let tag = table.sequence();
                table.place(&[(&format!("one{number}"), &tag)], |_, _| 2.0);
            }
            for number in 0..60 {
                let tag = table.sequence();
                let other = table.version(&tag, 1 + number % 3);
                let genotypes: Vec<usize> = (0..N)
                    .map(|_| table.random.below(2) + table.random.below(2))
                    .collect();
                let names = ["a", "b"].map(|version| format!("snp{number}{version}"));
                table.place(&[(&names[0], &tag), (&names[1], &other)], |version, i| {
                    [genotypes[i], 2 - genotypes[i]][version] as f64
                });
            }
            table
        }

        fn sequence(&mut self) -> Vec<u8> {
            self.random.tag(80, b"ACGT")
        }

        fn version(&mut self, tag: &[u8], substitutions: usize) -> Vec<u8> {
            let mut version = tag.to_vec();
            self.random.substitute(&mut version, substitutions);
            version
        }

        /// Add the versions of one place, with `copies(version, individual)`
        /// copies at 25 reads each.
        fn place(&mut self, versions: &[(&str, &[u8])], copies: impl Fn(usize, usize) -> f64) {
            let depths: Vec<f64> = (self.sizes.iter())
                .map(|size| 25.0 * size * self.random.gamma(3) / 3.0)
                .collect();
            for (version, (name, sequence)) in versions.iter().enumerate() {
                let mut row = format!("{name}\t{}", String::from_utf8_lossy(sequence));
                for (i, depth) in depths.iter().enumerate() {
                    let mean = depth * (copies(version, i) + 0.0065);
                    write!(row, "\t{}", self.random.poisson(mean)).unwrap();
                }
                self.rows.push(row);
            }
        }

        /// One place for every kind of marker.
        fn with_sex_chromosomes(start: u64) -> Self {
            let mut table = Table::new(start);
            let on_y = |i: usize| f64::from(i < MALES);
            let on_x = |i: usize| if i < MALES { 1.0 } else { 2.0 };
            // One X in six carries the tag `shared` as well.
            let some_x = |i: usize| f64::from(i.is_multiple_of(6));

            let tag = table.sequence();
            table.place(&[("only", &tag)], |_, i| on_y(i));

            let tag = table.sequence();
            let other = table.version(&tag, 2);
            table.place(&[("version", &tag), ("version_x", &other)], |version, i| {
                [on_y(i), on_x(i)][version]
            });

            // The X has four bases more after the 30th one.
            let mut tag = table.sequence();
            tag[30..32].copy_from_slice(b"AC");
            let other = [&tag[..30], b"TGTG", &tag[30..76]].concat();
            table.place(&[("gap", &tag), ("gap_x", &other)], |version, i| {
                [on_y(i), on_x(i)][version]
            });

            let tag = table.sequence();
            let other = table.version(&tag, 1);
            table.place(&[("repeat", &tag), ("repeat_x", &other)], |version, i| {
                [on_y(i), 8.0 + on_x(i)][version]
            });

            let tag = table.sequence();
            let other = table.version(&tag, 1);
            table.place(&[("shared", &tag), ("shared_x", &other)], |version, i| {
                [on_y(i) + some_x(i), on_x(i) - some_x(i)][version]
            });
            table
        }

        /// Individuals of a range that carry a marker, with two reads or more.
        fn carriers(&self, marker: &str, individuals: std::ops::Range<usize>) -> String {
            let row = (self.rows.iter())
                .find(|row| row.split('\t').next() == Some(marker))
                .unwrap();
            let depths: Vec<u32> = (row.split('\t').skip(2))
                .map(|depth| depth.parse().unwrap())
                .collect();
            let carriers = depths[individuals].iter().filter(|&&depth| depth >= 2);
            carriers.count().to_string()
        }

        fn write(&self, folder: &Path) -> String {
            let mut text = format!("#Number of markers : {}\nid\tsequence", self.rows.len());
            for i in 0..N {
                write!(text, "\ti{i}").unwrap();
            }
            for row in &self.rows {
                write!(text, "\n{row}").unwrap();
            }
            text.push('\n');
            save(folder, "table.tsv", &text)
        }
    }

    fn save(folder: &Path, name: &str, text: &str) -> String {
        let path: PathBuf = folder.join(name);
        std::fs::write(&path, text).unwrap();
        path.to_str().unwrap().to_string()
    }

    /// Population map in which the group of individual `i` is `group(i)`.
    fn popmap(folder: &Path, group: impl Fn(usize) -> String) -> String {
        let lines: String = (0..N).map(|i| format!("i{i}\t{}\n", group(i))).collect();
        save(folder, "popmap.tsv", &lines)
    }

    fn sexes(i: usize) -> String {
        if i < MALES { "M" } else { "F" }.to_string()
    }

    fn params(folder: &Path, table: &Table) -> ClassifyParams {
        let output = folder.join("out.tsv").to_str().unwrap().to_string();
        ClassifyParams {
            min_depth: 2,
            priors: CopyPriors {
                further_copies: vec![2, 8, 32],
                ..CopyPriors::copies_v1()
            },
            group1: "M".to_string(),
            group2: "F".to_string(),
            ..ClassifyParams::new(table.write(folder), popmap(folder, sexes), output)
        }
    }

    /// Lines of the output by marker, each with its fields by column.
    fn read(params: &ClassifyParams) -> (String, HashMap<String, HashMap<String, String>>) {
        let text = std::fs::read_to_string(&params.output_file_path).unwrap();
        let mut lines = text.lines();
        let settings = lines.next().unwrap().to_string();
        let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let rows = lines.map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!(fields.len(), columns.len(), "{line}");
            let named = columns.iter().zip(&fields);
            let row: HashMap<String, String> = named
                .map(|(column, field)| (column.to_string(), field.to_string()))
                .collect();
            (row["id"].clone(), row)
        });
        (settings, rows.collect())
    }

    #[test]
    fn names_the_kind_of_every_marker() {
        let folder = tempfile::tempdir().unwrap();
        let table = Table::with_sex_chromosomes(11);
        let params = params(folder.path(), &table);
        let summary = run(&params).unwrap();
        assert_eq!(summary.heterogametic, "M");
        assert_eq!((summary.n_markers, summary.n_individuals), (219, N));
        assert_eq!(summary.kinds, [1, 2, 1, 1, 0, 0], "{summary:?}");
        assert_eq!((summary.unresolved, summary.depth_tags), (0, 90));
        assert_eq!(
            summary.to_string(),
            "5 markers, heterogametic group M, 1 YW-only, 2 YW-version, 1 YW-repeat, \
             1 XZ-shared, 0 XZ-linked, 0 unlinked, 0 unresolved"
        );
        assert!(summary.version_pairs >= 50, "{summary:?}");
        let shape = summary.read_model.depth_shape;
        assert!((shape - 3.0).abs() < 0.6, "{summary:?}");
        // With n X chromosomes, B(1/2, n + 1/2) / B(1/2, 1/2) is the weight of a
        // version that some X have and none of the sampled ones shows. It counts
        // for the marker, and for a silent X once more. Here n is 60.
        let unseen = (1..=60).fold(1.0, |a, n| a * (f64::from(n) - 0.5) / f64::from(n));
        let highest = summary.highest.unwrap();
        for (found, expected) in highest
            .iter()
            .zip([1.0 / (1.0 + unseen).powi(2), 1.0 / (1.0 + unseen)])
        {
            assert!(
                (found / expected - 1.0).abs() < 0.02,
                "{found} and {expected}"
            );
        }

        let (settings, rows) = read(&params);
        for (marker, kind, highest) in [
            ("only", "P_YW-only", highest[0]),
            ("version", "P_YW-version", highest[1]),
        ] {
            let p: f64 = rows[marker][kind].parse().unwrap();
            assert!(p < highest + 0.005, "{marker}: {p} and {highest}");
        }
        assert!(settings.starts_with("#source:rsx-classify;min_depth:2;"));
        assert!(settings.contains(";correction:bonferroni;test:chisq;n_markers:219;"));
        assert_eq!(rows.len(), 5);
        for (marker, kind, nearest, substitutions, gap, copies) in [
            ("only", "YW-only", "NA", "NA", "NA", "0"),
            ("version", "YW-version", "version_x", "2", "0", "0"),
            ("gap", "YW-version", "gap_x", "0", "4", "0"),
            ("repeat", "YW-repeat", "repeat_x", "1", "0", "8"),
            ("shared", "XZ-shared", "shared_x", "1", "0", "0"),
        ] {
            let row = &rows[marker];
            for (column, expected) in [
                ("Kind", kind),
                ("Nearest_Version", nearest),
                ("Nearest_Substitutions", substitutions),
                ("Nearest_Gap", gap),
                ("Copies_Elsewhere", copies),
                ("M_Present", &table.carriers(marker, 0..MALES)),
                ("F_Present", &table.carriers(marker, MALES..N)),
            ] {
                assert_eq!(row[column], expected, "{marker}, {column}: {row:?}");
            }
            let shown: u32 = ["Tag_Alone", "Both", "Other_Alone", "Neither"]
                .iter()
                .map(|class| row[&format!("F_{class}")].parse::<u32>().unwrap())
                .sum();
            assert_eq!(shown, 20, "{marker}: {row:?}");
        }
        assert_eq!(rows["repeat"]["XZ_Silent"], "NA");
        assert_eq!(rows["version"]["M_Both"], "20");
        assert_eq!(rows["version"]["F_Other_Alone"], "20");
        let share: f64 = rows["version"]["Read_Share"].parse().unwrap();
        assert!((share - 0.5).abs() < 0.05, "{share}");
    }

    #[test]
    fn neither_the_names_of_the_groups_nor_the_order_of_the_table_matter() {
        let folder = tempfile::tempdir().unwrap();
        let mut table = Table::with_sex_chromosomes(12);
        let mut params = params(folder.path(), &table);
        run(&params).unwrap();
        let (_, expected) = read(&params);

        // The heterogametic sex is called F, as with Z and W.
        table.rows.reverse();
        params.markers_table_path = table.write(folder.path());
        params.popmap_file_path = popmap(folder.path(), |i| sexes(N - 1 - i));
        let summary = run(&params).unwrap();
        assert_eq!(summary.heterogametic, "F");
        let (_, turned) = read(&params);
        assert_eq!(turned.len(), expected.len());
        for (marker, row) in &expected {
            for (column, value) in row {
                let column = match column.split_once('_') {
                    _ if column == "Locus" => continue,
                    Some(("M", rest)) => format!("F_{rest}"),
                    Some(("F", rest)) => format!("M_{rest}"),
                    _ => column.clone(),
                };
                assert_eq!(&turned[marker][&column], value, "{marker}, {column}");
            }
        }
    }

    #[test]
    fn a_tie_cannot_identify_the_heterogametic_group() {
        let marker = |bias| Chosen {
            id: String::new(),
            sequence: String::new(),
            depths: Vec::new(),
            present: [0, 0],
            p: 1.0,
            bias,
        };
        let mut groups = GroupConfig {
            group1: "F".into(),
            group2: "M".into(),
        };
        let tied = [marker(-0.8), marker(0.8)];
        for _ in 0..2 {
            let err = heterogametic_group(&tied, &groups, "").unwrap_err();
            assert!(err.contains("--heterogametic"));
            assert_eq!(heterogametic_group(&tied, &groups, "M").unwrap(), "M");
            std::mem::swap(&mut groups.group1, &mut groups.group2);
        }
    }

    #[test]
    fn classifies_the_markers_of_a_list() {
        let folder = tempfile::tempdir().unwrap();
        let mut params = params(folder.path(), &Table::with_sex_chromosomes(13));
        params.markers_file_path = Some(save(
            folder.path(),
            "markers.tsv",
            "#a comment\nContig\tMarker_id\nchr1\tversion_x\nchr1\tsnp7a\nchr2\tversion\nchr2\tnowhere\n",
        ));
        params.heterogametic = "M".to_string();
        let summary = run(&params).unwrap();
        let (_, rows) = read(&params);
        assert_eq!(rows["version_x"]["Kind"], "XZ-linked", "{rows:?}");
        assert_eq!(rows["snp7a"]["Kind"], "unlinked", "{rows:?}");
        assert_eq!(rows["version"]["Kind"], "YW-version", "{rows:?}");
        assert_eq!(rows["version"]["Locus"], rows["version_x"]["Locus"]);
        assert_ne!(rows["version"]["Locus"], rows["snp7a"]["Locus"]);
        assert_eq!(summary.kinds.iter().sum::<usize>(), 3);

        let ids = save(folder.path(), "ids.txt", "version\nsnp7a\n");
        assert_eq!(read_identifiers(Path::new(&ids)).unwrap().len(), 2);
        params.markers_file_path = Some(save(folder.path(), "ids.txt", "nowhere\n"));
        let error = run(&params).unwrap_err().to_string();
        assert!(error.contains("none of the listed markers"), "{error}");
    }

    #[test]
    fn sexcheck_and_strata_are_used() {
        let folder = tempfile::tempdir().unwrap();
        let mut params = params(folder.path(), &Table::with_sex_chromosomes(14));
        // Males 0 to 2 are recorded as females.
        let recorded = |i: usize| sexes(if i < 3 { N - 1 } else { i });
        params.popmap_file_path =
            popmap(folder.path(), |i| format!("{}\tlake{}", recorded(i), i % 2));
        let summary = run(&params).unwrap();
        // Individuals with even and odd numbers have the same frequencies.
        assert!(
            summary.strata_fst.is_some_and(|fst| fst < 0.05),
            "{summary:?}"
        );
        assert!(summary.strata_places >= 50, "{summary:?}");
        let (settings, rows) = read(&params);
        assert!(settings.contains(";n_strata:2;"), "{settings}");
        assert!(
            settings.contains(";label_error:0.05;sexcheck_error:NA;"),
            "{settings}"
        );
        let p = |rows: &HashMap<String, HashMap<String, String>>| -> f64 {
            rows["version"]["P_YW-version"].parse().unwrap()
        };
        let before = p(&rows);

        let mut checked = "#source:rsx-sexcheck\nSample\tStatus\tPosterior_M\n".to_string();
        for i in 0..N {
            let posterior = if i < MALES { 0.9999 } else { 0.0001 };
            writeln!(checked, "i{i}\tconcordant\t{posterior}").unwrap();
        }
        params.sexcheck_file_path = Some(save(folder.path(), "sexcheck.tsv", &checked));
        run(&params).unwrap();
        let (settings, rows) = read(&params);
        assert!(settings.contains(";sexcheck_error:0.01;"), "{settings}");
        let after = p(&rows);
        // Sixty X with another version leave room for a rare one with the tag, so
        // no table of this size gives more than 0.93.
        assert!(after > before && after > 0.92, "{before} and {after}");

        // A separate file with strata replaces the third column.
        let one: String = (0..N).map(|i| format!("i{i}\tlake\n")).collect();
        params.strata_file_path = Some(save(folder.path(), "strata.tsv", &one));
        assert_eq!(run(&params).unwrap().strata_fst, None);
        let (settings, _) = read(&params);
        assert!(settings.contains(";n_strata:1;"), "{settings}");
        assert!(settings.contains(";strata_fst:NA;"), "{settings}");

        params.sexcheck_file_path = Some(save(folder.path(), "sexcheck.tsv", "Sample\tStatus\n"));
        let error = run(&params).unwrap_err().to_string();
        assert!(error.contains("Posterior_M"), "{error}");
    }

    #[test]
    fn checked_and_reported_groups_have_their_own_error() {
        let folder = tempfile::tempdir().unwrap();
        let mut params = params(folder.path(), &Table::new(17));
        (params.label_error, params.sexcheck_error) = (0.1, 0.02);
        // Individuals 0 to 3 are recorded as males. The first is a female, the
        // second has few reads, and the others have no result.
        params.sexcheck_file_path = Some(save(
            folder.path(),
            "sexcheck.tsv",
            "Sample\tStatus\tPosterior_M\n\
             i0\tdiscordant_swap\t0\ni1\tambiguous\t0.4\ni2\tundetermined\t0.5\n",
        ));
        let popmap = Popmap::from_file(Path::new(&params.popmap_file_path)).unwrap();
        let table = Path::new(&params.markers_table_path);
        let source =
            MarkersTableStream::open(table, Some(&popmap), ParserConfig::default()).unwrap();
        let groups = GroupConfig {
            group1: "M".to_string(),
            group2: "F".to_string(),
        };
        for (heterogametic, expected) in
            [("M", [0.02, 0.4, 0.9, 0.9]), ("F", [0.98, 0.6, 0.1, 0.1])]
        {
            let people =
                People::new(&source, &popmap, None, &groups, heterogametic, &params).unwrap();
            let found = people.members[..4].iter().map(|person| person.probability);
            assert_eq!(found.collect::<Vec<_>>(), expected, "{heterogametic}");
        }
    }

    #[test]
    fn a_table_without_sex_linked_markers_gives_no_lines() {
        let folder = tempfile::tempdir().unwrap();
        let params = params(folder.path(), &Table::new(15));
        let summary = run(&params).unwrap();
        assert_eq!((summary.kinds, summary.unresolved), ([0; 6], 0));
        assert_eq!(summary.highest, None);
        assert!(read(&params).1.is_empty());
    }

    #[test]
    fn says_what_is_wrong_with_the_input() {
        let folder = tempfile::tempdir().unwrap();
        let mut table = Table::with_sex_chromosomes(16);
        let params = params(folder.path(), &table);
        let error = |change: &dyn Fn(&mut ClassifyParams)| -> String {
            let mut changed = params.clone();
            change(&mut changed);
            run(&changed).unwrap_err().to_string()
        };
        for (text, what) in [
            (
                error(&|p| p.correction = CorrectionMethod::Fdr),
                "--markers",
            ),
            (error(&|p| p.label_error = 0.5), "--label-error"),
            (error(&|p| p.signif_threshold = 0.0), "--signif-threshold"),
            (
                error(&|p| p.signif_threshold = f32::NAN),
                "--signif-threshold",
            ),
            (error(&|p| p.signif_threshold = 1.1), "--signif-threshold"),
            (error(&|p| p.sexcheck_error = 0.0), "--sexcheck-error"),
            (error(&|p| p.min_posterior = 1.5), "--min-posterior"),
            (error(&|p| p.limits.max_gap = 101), "at most 100 bases"),
            (error(&|p| p.priors.linked = 0.0), "prior of linkage"),
            (
                error(&|p| p.heterogametic = "X".to_string()),
                "--heterogametic",
            ),
        ] {
            assert!(text.contains(what), "{text}");
        }
        // A table of chosen markers has no tags for the library sizes.
        table
            .rows
            .retain(|row| !row.starts_with("one") && !row.starts_with("snp"));
        table.write(folder.path());
        let text = error(&|_| ());
        assert!(text.contains("has to list all tags"), "{text}");
    }

    #[test]
    fn numbers_places_over_several_steps() {
        assert_eq!(
            number_loci(6, &[(4, 1), (1, 4), (4, 5), (2, 3)]),
            [1, 2, 3, 3, 2, 2]
        );
        assert_eq!(number_loci(2, &[]), [1, 2]);
    }

    #[test]
    fn a_sample_keeps_the_same_tags_in_any_order() {
        let tag = |level: usize, hash: u64| SampledTag {
            level,
            hash,
            sequence: format!("{level}-{hash}"),
            reads: vec![1],
        };
        let all: Vec<SampledTag> = (0..40).map(|k| tag(k % 3, (k as u64 * 7) % 11)).collect();
        let draw = |tags: &[SampledTag]| {
            let mut sample = Sample::new(9);
            for tag in tags {
                sample.offer(tag.level, tag.hash, || tag.clone());
            }
            sample
        };
        let names = |sample: Sample| -> Vec<String> {
            sample
                .sorted()
                .into_iter()
                .map(|tag| tag.sequence)
                .collect()
        };
        let expected = names(draw(&all));
        assert_eq!(expected.len(), 9);
        let turned: Vec<SampledTag> = all.iter().rev().cloned().collect();
        assert_eq!(names(draw(&turned)), expected);
        assert_eq!(names(draw(&all[25..]).merge(draw(&all[..25]))), expected);
    }
}
