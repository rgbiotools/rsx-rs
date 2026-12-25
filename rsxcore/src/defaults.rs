// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! The command line, the MCP server and the Python module read their defaults from this module,
//! so that one analysis gives one result whichever way it is started. A constant has the type of
//! the field that it fills. What several commands share stands at the top, and the rest is
//! in a module with the name of the command.

use crate::compute_backend::PValueBackend;
use crate::test_method::{CorrectionMethod, TestMethod};

/// Worker threads of `process`.
pub const THREADS: u32 = 1;
/// Depth at or above which an individual counts as carrying a marker.
pub const MIN_DEPTH: u16 = 1;
/// P-value cutoff before a correction for the number of markers.
pub const SIGNIF_THRESHOLD: f32 = 0.05;
/// Correction for the number of markers.
pub const CORRECTION: CorrectionMethod = CorrectionMethod::Bonferroni;
/// Association test.
pub const TEST_METHOD: TestMethod = TestMethod::ChiSquared;
/// Where p-values, Bayes factors and the matrix of `pca` are computed.
pub const BACKEND: PValueBackend = PValueBackend::Cpu;
/// False-discovery rate by the method of Benjamini and Hochberg.
pub const Q_THRESHOLD: f64 = 0.05;
/// Posterior probability at which a marker counts as linked to sex.
pub const POSTERIOR_THRESHOLD: f64 = 0.9;

/// Priors of the Bayes factor and of the posterior probability.
pub mod bayes {
    use crate::bayes_profile::BetaPriorProfile;
    use crate::stats::DirectionalModel;

    const MODEL: DirectionalModel = DirectionalModel::directional_screening_v1();

    /// Prior probability that a marker is linked to sex.
    pub const LINKAGE_PRIOR: f64 = MODEL.linkage_prior;
    /// Share of the linked group that shows a linked marker.
    pub const LINKED_PREVALENCE: f64 = MODEL.linked_prevalence;
    /// Share of either group that shows a marker without linkage.
    pub const NULL_PREVALENCE: f64 = MODEL.null_prevalence;
    /// Weight of linkage to the first group against linkage to the second.
    pub const GROUP1_LINKED_WEIGHT: f64 = MODEL.group1_linked_weight;
    /// Alpha and beta of every Beta distribution. One makes them uniform.
    pub const BETA_SHAPE: f64 = BetaPriorProfile::uniform().alpha;
    /// Family of both prevalences in the posterior: a fixed value, not a Beta distribution.
    pub const PREVALENCE_FAMILY: &str = "fixed";
}

/// `triage`
pub mod triage {
    /// Bayes factor at which a marker counts as linked to sex.
    pub const BAYES_FACTOR_THRESHOLD: f64 = 10.0;
}

/// `depth`
pub mod depth {
    use crate::run_profile::StreamingMode;

    /// Share of the individuals that has to carry a marker of the median.
    pub const MIN_FREQUENCY: f32 = 0.75;
    /// File size above which the median comes from an external sort.
    pub const STREAMING_THRESHOLD_BYTES: u64 = 2_000_000_000;
    /// Where the median is computed. The size of the file decides.
    pub const STREAMING_MODE: StreamingMode = StreamingMode::Auto;
}

/// `map`
pub mod map {
    /// Lowest mapping quality.
    pub const MIN_QUALITY: u32 = 20;
    /// Share of the individuals that has to carry a marker.
    pub const MIN_FREQUENCY: f32 = 0.1;
}

/// `subset`
pub mod subset {
    /// Fewest carriers, in each group and in both together.
    pub const MIN_CARRIERS: u32 = 0;
    /// Most carriers, in each group and in both together. No usual cohort is larger.
    pub const MAX_CARRIERS: u32 = 9999;
}

/// `merge`
pub mod merge {
    /// Rows in memory before a sorted part goes to the disk.
    pub const BUFFER_SIZE: usize = 2_000_000;
}

/// `dosage`
pub mod dosage {
    /// Share of the individuals that has to carry a marker.
    pub const MIN_FREQUENCY: f32 = 0.25;
    /// Least `|log2FC|` of a marker with one copy in one group and two in the other. Its expected
    /// value is one, and the margin allows for the noise of the depth and for dropout.
    pub const MIN_ABS_LOG2FC: f64 = 0.65;
}

/// `cmh`
pub mod cmh {
    /// P-value of the Breslow-Day test below which the strata differ in the effect.
    pub const HETEROGENEITY_THRESHOLD: f64 = 0.01;
}

/// `carriage`
pub mod carriage {
    /// Level of the corrected and of the adjusted p-value.
    pub const THRESHOLD: f64 = 0.05;
    /// P-value of a plain test below which a marker is fitted.
    pub const SCREEN: f64 = 0.1;
    /// Most axes of the exposure.
    pub const MAX_AXES: usize = 10;
    /// Most markers from which the exposure is learned.
    pub const PANEL_SIZE: usize = 16_000;
}

/// `assoc`
pub mod assoc {
    /// Leading principal components that the test adjusts for.
    pub const N_PCS: usize = 3;
}

/// `sexcheck`
pub mod sexcheck {
    /// Share of the group with two different sex chromosomes that shows a marker of Y or W.
    pub const LINKED_PREVALENCE: f64 = super::bayes::LINKED_PREVALENCE;
    /// Fewest sex-linked markers from which the sex of an individual is told.
    pub const MIN_INFORMATIVE_MARKERS: u64 = 3;
}

/// `windows`
pub mod windows {
    /// Width of a window in base pairs.
    pub const WINDOW_SIZE: u64 = 500_000;
    /// Distance between the starts of two windows in base pairs.
    pub const STEP_SIZE: u64 = 100_000;
    /// Fewest markers of a window that is tested.
    pub const MIN_MARKERS: usize = 3;
    /// What every marker takes off its `-log10(p)` in the search for the region: `p = 0.01`.
    pub const KADANE_BASELINE: f64 = 2.0;
}

/// `alleles`
pub mod alleles {
    /// Share of the individuals that has to carry a marker.
    pub const MIN_FREQUENCY: f32 = 0.1;
    /// Most markers with the same half of a sequence. Larger buckets hold repeats.
    pub const MAX_BUCKET_SIZE: usize = 256;
}

/// `classify`
pub mod classify {
    use crate::versions::VersionLimits;

    const LIMITS: VersionLimits = VersionLimits::versions_v1();

    /// Most substitutions between two versions of a sequence.
    pub const MAX_DIFFERENCES: u32 = LIMITS.max_differences;
    /// Longest gap between two versions of a sequence, in bases.
    pub const MAX_GAP: u32 = LIMITS.max_gap;
    /// Probability that the reported group of an individual is wrong.
    pub const LABEL_ERROR: f64 = 0.05;
    /// Probability that the group of an individual in the table of `sexcheck` is wrong.
    pub const SEXCHECK_ERROR: f64 = 0.01;
    /// Prior probability that a marker is linked to sex.
    pub const LINKAGE_PRIOR: f64 = 0.01;
    /// Posterior probability at which a kind is named.
    pub const MIN_POSTERIOR: f64 = 0.8;
}

/// `discover`
pub mod discover {
    /// Least share of the individuals that carries a candidate.
    pub const MIN_FREQUENCY: f32 = 0.25;
    /// Largest share of the individuals that carries a candidate.
    pub const MAX_FREQUENCY: f32 = 0.75;
    /// Least `|phi|` that joins two markers.
    pub const MIN_PHI: f64 = 0.70;
    /// Fewest joined markers that divide the individuals into two groups.
    pub const MIN_CLUSTER_SIZE: usize = 3;
    /// Most candidates that are compared with each other.
    pub const MAX_CANDIDATES: usize = 5_000;
}

/// `cite`
pub mod cite {
    /// Format of the references.
    pub const FORMAT: &str = "text";
}
