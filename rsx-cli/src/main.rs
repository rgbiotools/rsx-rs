// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Command-line interface for rsx, a RAD-seq sex-marker analysis tool.
//!
//! `rsx --help` lists the commands. `rsx <command> --help` lists that
//! command's arguments and the table it writes. Failures are printed to
//! stderr as `error: ...` and exit with status 1.

// The list of MCP tools is one `json!` macro, which expands entry by entry.
#![recursion_limit = "256"]

use std::ffi::OsString;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

use clap::{Args, Parser, Subcommand, ValueEnum};
use rsx_core::commands;
use rsx_core::defaults;
use rsx_core::run_profile::{self, CommandProfile, RunProfile};

mod mcp;
mod profile_args;
mod repro_archive;

#[derive(Parser)]
#[command(
    name = "rsx",
    version,
    about = "RAD-seq sex-marker analysis",
    long_about = "\
rsx builds a marker depth table from demultiplexed RAD-seq reads and tests \
markers for association with two groups named in a population map. The \
commands follow RADSex (process, distrib, signif, freq, depth, map, subset) \
and add merge, pca, triage, dosage, cmh, carriage, assoc, sexcheck, windows, alleles, \
classify, and discover.\n\
\n\
--profile loads a schema_version = 1 TOML file. Flags typed on the command \
line override the profile. --write-hydrated-profile writes the values the \
calculation receives. --reproducibility-archive writes a zip of that \
configuration before the analysis starts; a later failure updates the zip \
instead of deleting it.",
    after_help = "\
Examples:
  rsx process -i reads/ -o markers.tsv -T 8 -d 5
  rsx signif -t markers.tsv -p popmap.tsv -o signif.tsv -G M,F

Run `rsx <command> --help` for arguments and output columns.
-V and --version print the version. -v is also accepted as a version flag.",
    args_override_self = true
)]
struct Cli {
    /// TOML run profile (schema_version = 1) that supplies one complete command
    #[arg(long, global = true, value_name = "FILE")]
    profile: Option<String>,
    /// Write the resolved command, including defaults, before analysis starts
    #[arg(long, global = true, value_name = "FILE")]
    write_hydrated_profile: Option<String>,
    /// Write a zip of the resolved configuration, build, and citation files
    #[arg(long, global = true, value_name = "ZIP")]
    reproducibility_archive: Option<String>,
    /// Write a BibTeX (.bib) file for the exact methods used in this run
    #[arg(long, global = true, value_name = "FILE")]
    write_citations: Option<String>,
    /// Suppress the method-specific citation notice printed to stderr (or set RSX_NO_CITE=1 / NO_CITE=1)
    #[arg(long, global = true)]
    no_cite: bool,
    #[command(subcommand)]
    command: Commands,
}

#[derive(Clone, Copy, Debug, Default, ValueEnum)]
enum CitationFormat {
    /// Human-readable summary notice (default).
    #[default]
    Text,
    /// BibTeX entries ready for a .bib file.
    Bibtex,
}

#[derive(Clone, Copy, Debug, Default, ValueEnum)]
enum PosteriorFamily {
    /// Use one prevalence for every marker.
    #[default]
    Fixed,
    /// Integrate the prevalence against a Beta(alpha, beta) prior.
    Beta,
}

impl PosteriorFamily {
    fn to_profile(
        self,
        probability: f64,
        alpha: f64,
        beta: f64,
    ) -> rsx_core::bayes_profile::PrevalencePriorProfile {
        match self {
            Self::Fixed => rsx_core::bayes_profile::PrevalencePriorProfile::Fixed { probability },
            Self::Beta => rsx_core::bayes_profile::PrevalencePriorProfile::Beta { alpha, beta },
        }
    }
}

#[derive(Args, Clone, Debug)]
struct BayesModelArgs {
    /// Prior probability that a marker is sex-linked
    #[arg(long = "prior-probability", default_value_t = defaults::bayes::LINKAGE_PRIOR)]
    linkage_prior: f64,
    /// Expected marker prevalence in the linked group
    #[arg(long = "linked-probability", default_value_t = defaults::bayes::LINKED_PREVALENCE)]
    linked_prevalence: f64,
    /// Expected marker prevalence under the directional null model
    #[arg(long = "null-prevalence", default_value_t = defaults::bayes::NULL_PREVALENCE)]
    null_prevalence: f64,
    /// Mixture weight assigned to the group-1-linked direction
    #[arg(long = "group1-linked-weight", default_value_t = defaults::bayes::GROUP1_LINKED_WEIGHT)]
    group1_linked_weight: f64,
    /// Posterior prevalence family for the linked group
    #[arg(long = "posterior-linked-family", value_enum, default_value = defaults::bayes::PREVALENCE_FAMILY)]
    posterior_linked_family: PosteriorFamily,
    /// Fixed linked-group prevalence used by the posterior model
    #[arg(long = "posterior-linked-probability")]
    posterior_linked_probability: Option<f64>,
    /// Alpha shape for a Beta linked-group posterior prevalence
    #[arg(long = "posterior-linked-alpha", default_value_t = defaults::bayes::BETA_SHAPE)]
    posterior_linked_alpha: f64,
    /// Beta shape for a Beta linked-group posterior prevalence
    #[arg(long = "posterior-linked-beta", default_value_t = defaults::bayes::BETA_SHAPE)]
    posterior_linked_beta: f64,
    /// Posterior prevalence family for the shared null
    #[arg(long = "posterior-null-family", value_enum, default_value = defaults::bayes::PREVALENCE_FAMILY)]
    posterior_null_family: PosteriorFamily,
    /// Fixed prevalence used by the posterior null model
    #[arg(long = "posterior-null-probability")]
    posterior_null_probability: Option<f64>,
    /// Alpha shape for a Beta posterior null prevalence
    #[arg(long = "posterior-null-alpha", default_value_t = defaults::bayes::BETA_SHAPE)]
    posterior_null_alpha: f64,
    /// Beta shape for a Beta posterior null prevalence
    #[arg(long = "posterior-null-beta", default_value_t = defaults::bayes::BETA_SHAPE)]
    posterior_null_beta: f64,
    /// Alpha shape for group 1 under the separate-prevalence hypothesis
    #[arg(long = "bf-group1-alpha", default_value_t = defaults::bayes::BETA_SHAPE)]
    bf_group1_alpha: f64,
    /// Beta shape for group 1 under the separate-prevalence hypothesis
    #[arg(long = "bf-group1-beta", default_value_t = defaults::bayes::BETA_SHAPE)]
    bf_group1_beta: f64,
    /// Alpha shape for group 2 under the separate-prevalence hypothesis
    #[arg(long = "bf-group2-alpha", default_value_t = defaults::bayes::BETA_SHAPE)]
    bf_group2_alpha: f64,
    /// Beta shape for group 2 under the separate-prevalence hypothesis
    #[arg(long = "bf-group2-beta", default_value_t = defaults::bayes::BETA_SHAPE)]
    bf_group2_beta: f64,
    /// Alpha shape for the shared-prevalence null hypothesis
    #[arg(long = "bf-null-alpha", default_value_t = defaults::bayes::BETA_SHAPE)]
    bf_null_alpha: f64,
    /// Beta shape for the shared-prevalence null hypothesis
    #[arg(long = "bf-null-beta", default_value_t = defaults::bayes::BETA_SHAPE)]
    bf_null_beta: f64,
}

impl BayesModelArgs {
    fn to_profile(&self) -> rsx_core::bayes_profile::ModelProfile {
        use rsx_core::bayes_profile::{
            BayesFactorProfile, BetaPriorProfile, ModelProfile, PosteriorProfile,
        };

        ModelProfile {
            linkage_prior: self.linkage_prior,
            linked_prevalence: self.linked_prevalence,
            null_prevalence: self.null_prevalence,
            group1_linked_weight: self.group1_linked_weight,
            posterior: Some(PosteriorProfile {
                linked: self.posterior_linked_family.to_profile(
                    self.posterior_linked_probability
                        .unwrap_or(self.linked_prevalence),
                    self.posterior_linked_alpha,
                    self.posterior_linked_beta,
                ),
                null: self.posterior_null_family.to_profile(
                    self.posterior_null_probability
                        .unwrap_or(self.null_prevalence),
                    self.posterior_null_alpha,
                    self.posterior_null_beta,
                ),
            }),
            bayes_factor: BayesFactorProfile {
                alternative_group1: BetaPriorProfile {
                    alpha: self.bf_group1_alpha,
                    beta: self.bf_group1_beta,
                },
                alternative_group2: BetaPriorProfile {
                    alpha: self.bf_group2_alpha,
                    beta: self.bf_group2_beta,
                },
                null: BetaPriorProfile {
                    alpha: self.bf_null_alpha,
                    beta: self.bf_null_beta,
                },
            },
        }
    }

    fn to_runtime(
        &self,
    ) -> Result<rsx_core::stats::DirectionalModel, rsx_core::bayes_profile::ProfileError> {
        self.to_profile().to_runtime()
    }
}

#[derive(Clone, Copy, Debug, Default, ValueEnum)]
enum DepthStreamingMode {
    /// Stream when the markers file is larger than --streaming-threshold-bytes.
    #[default]
    Auto,
    /// Keep every retained depth in memory and compute the median there.
    Memory,
    /// Compute the median with an external sort of (individual, depth) pairs.
    Streaming,
}

impl DepthStreamingMode {
    fn resolve(self, file_size: u64, threshold_bytes: u64) -> bool {
        match self {
            Self::Auto => file_size > threshold_bytes,
            Self::Memory => false,
            Self::Streaming => true,
        }
    }

    const fn to_profile(self) -> run_profile::StreamingMode {
        match self {
            Self::Auto => run_profile::StreamingMode::Auto,
            Self::Memory => run_profile::StreamingMode::Memory,
            Self::Streaming => run_profile::StreamingMode::Streaming,
        }
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Count marker depths from demultiplexed reads.
    ///
    /// Each file in the directory is one individual. The individual name is
    /// the filename with the sequence extension removed.
    #[command(after_help = "\
Writes a marker depth table:
  #Number of markers : N
  id, sequence, then one column per individual
  one row per retained marker, depths as integers

Accepted read extensions: .fq .fq.gz .fastq .fastq.gz .fa .fa.gz .fasta .fasta.gz .fna .fna.gz")]
    Process {
        /// Directory of demultiplexed FASTA or FASTQ files, optionally gzipped
        #[arg(short = 'i', long = "input-dir", value_name = "DIR")]
        input_dir: String,
        /// Marker depth table to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Worker threads (at least 1, at most four per available CPU with a minimum limit of 64 and maximum of 1024)
        #[arg(short = 'T', long = "threads", default_value_t = defaults::THREADS, value_name = "N")]
        threads: u32,
        /// Keep a marker when at least one individual has depth >= this value
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Optional canonical k-mer length used to collapse near-duplicate sequences. Must be >= 1
        #[arg(short = 'k', long = "kmer-dedup", value_name = "K")]
        kmer_dedup: Option<usize>,
    },

    /// Count markers by how many individuals in each group carry them.
    ///
    /// Each output row is one (group1 count, group2 count) cell, not one marker.
    #[command(after_help = "\
Writes a distribution table. The comment line records min_depth, the threshold,
the correction, and the marker count. Columns:
  <group1>  <group2>  Markers  P  CorrectedP  Signif  Bias
With --bayes, Bayes_Factor and Posterior_SexLinked are appended.
--groups takes exactly two names, for example --groups M,F.
If the popmap has exactly two groups, --groups may be omitted.")]
    Distrib {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map: one `individual<TAB>group` row per line
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Distribution table to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
        /// P-value cutoff before correction. Bonferroni divides it by the marker count
        #[arg(
            short = 'S',
            long = "signif-threshold",
            default_value_t = defaults::SIGNIF_THRESHOLD,
            value_name = "P"
        )]
        signif_threshold: f32,
        /// Set the correction to none. Prefer --correction none
        #[arg(short = 'C', long = "disable-correction")]
        disable_correction: bool,
        /// Multiple-testing correction: bonferroni (default), fdr, or none
        #[arg(
            long = "correction",
            default_value = defaults::CORRECTION.as_str(),
            value_name = "METHOD"
        )]
        correction: String,
        /// Association test: chisq (default), fisher, or gtest
        #[arg(long = "test", default_value = defaults::TEST_METHOD.as_str(), value_name = "TEST")]
        test_method: String,
        /// Append Bayes_Factor and Posterior_SexLinked to each cell
        #[arg(long = "bayes")]
        output_bayes: bool,
        #[command(flatten)]
        bayes_model: BayesModelArgs,
    },

    /// Write markers whose corrected p-value passes the threshold.
    ///
    /// Table output has the same columns as the input depth table.
    /// `--output-fasta` is rejected together with `--correction fdr`.
    #[command(after_help = "\
Table output starts with a #source:rsx-signif comment, then the input header.
With --bayes, Bayes_Factor and Posterior_SexLinked are appended.
FASTA records look like:
  >id_<group1>:<count>_<group2>:<count>_p:<p>_pcorr:<pcorr>_mindepth:<d>
  SEQUENCE
--groups takes exactly two names, for example --groups M,F.")]
    Signif {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map: one `individual<TAB>group` row per line
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Significant-marker table or FASTA file to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
        /// P-value cutoff before correction
        #[arg(
            short = 'S',
            long = "signif-threshold",
            default_value_t = defaults::SIGNIF_THRESHOLD,
            value_name = "P"
        )]
        signif_threshold: f32,
        /// Multiple-testing correction: bonferroni (default), fdr, or none
        #[arg(
            long = "correction",
            default_value = defaults::CORRECTION.as_str(),
            value_name = "METHOD"
        )]
        correction: String,
        /// Association test: chisq (default), fisher, or gtest
        #[arg(long = "test", default_value = defaults::TEST_METHOD.as_str(), value_name = "TEST")]
        test_method: String,
        /// Where the p-values are computed: cpu (default) or cuda
        #[arg(long = "backend", default_value = defaults::BACKEND.name(), value_name = "BACKEND")]
        backend: String,
        /// Write FASTA instead of a depth table. Not valid with --correction fdr
        #[arg(short = 'a', long = "output-fasta")]
        output_fasta: bool,
        /// Append Bayes_Factor and Posterior_SexLinked to each table row
        #[arg(long = "bayes")]
        output_bayes: bool,
        #[command(flatten)]
        bayes_model: BayesModelArgs,
    },

    /// Report markers passing a strict, posterior or Bayes factor cutoff.
    ///
    /// Calls follow input order. If no marker passes, report the marker with
    /// the highest posterior as exploratory. An empty screen gives no rows.
    #[command(after_help = "\
Writes one row per retained marker. Columns:
  id sequence Group1 Group1_Present Group1_Total Group1_Penetrance
  Group2 Group2_Present Group2_Total Group2_Penetrance
  Bias_Direction Bias P CorrectedP Bayes_Factor Posterior_SexLinked
  Strict_Call Posterior_Call Bayes_Factor_Call Candidate_Class
Candidate_Class is one of strict+posterior, strict_only, posterior_only,
bayes_factor_only, exploratory.
Strict calls use a Bonferroni threshold (signif_threshold / n_markers).")]
    Triage {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map: one `individual<TAB>group` row per line
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Candidate table to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
        /// Raw p-value cutoff. The strict call uses this divided by the marker count
        #[arg(
            short = 'S',
            long = "signif-threshold",
            default_value_t = defaults::SIGNIF_THRESHOLD,
            value_name = "P"
        )]
        signif_threshold: f32,
        /// Posterior P(sex-linked) must exceed this value for Posterior_Call
        #[arg(long = "posterior-threshold", default_value_t = defaults::POSTERIOR_THRESHOLD, value_name = "P")]
        posterior_threshold: f64,
        /// Where the p-value and Bayesian evidence are computed: cpu (default) or cuda
        #[arg(long = "backend", default_value = defaults::BACKEND.name(), value_name = "BACKEND")]
        backend: String,
        /// Bayes factor must exceed this value for Bayes_Factor_Call
        #[arg(
            long = "bayes-factor-threshold",
            default_value_t = defaults::triage::BAYES_FACTOR_THRESHOLD,
            value_name = "BF"
        )]
        bayes_factor_threshold: f64,
        #[command(flatten)]
        bayes_model: BayesModelArgs,
    },

    /// Histogram of how many individuals carry each marker.
    #[command(after_help = "\
Writes:
  #source:rsx-freq;min_depth:N
  Frequency  Count
Frequency is the number of individuals with depth >= min-depth.
The Frequency 0 row is omitted.")]
    Freq {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Frequency table to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
    },

    /// Summarize retained reads and marker depths for each individual.
    #[command(after_help = "\
Writes one row per individual. Columns:
  Sample Group Reads Markers Retained Min_depth Max_depth Median_depth Average_depth
Retained counts markers present in at least --min-frequency of individuals.
The median is exact in both memory and streaming mode.
A missing popmap group is left blank; the individual is still reported.")]
    Depth {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map: one `individual<TAB>group` row per line
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Per-individual depth summary to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Fraction of individuals that must carry a marker before it enters the median
        #[arg(
            short = 'f',
            long = "min-frequency",
            default_value_t = defaults::depth::MIN_FREQUENCY,
            value_name = "F"
        )]
        min_frequency: f32,
        /// auto, memory, or streaming. auto streams above --streaming-threshold-bytes
        #[arg(long = "streaming-mode", value_enum, default_value = defaults::depth::STREAMING_MODE.as_str())]
        streaming_mode: DepthStreamingMode,
        /// File size in bytes above which --streaming-mode auto uses the external sort
        #[arg(
            long = "streaming-threshold-bytes",
            default_value_t = defaults::depth::STREAMING_THRESHOLD_BYTES,
            value_name = "BYTES"
        )]
        streaming_threshold_bytes: u64,
    },

    /// Align markers to a genome and report association at each hit.
    ///
    /// This command is omitted from binaries built without the `map` feature.
    #[command(after_help = "\
Writes one row per marker with a single best alignment that passes --min-quality.
Columns:
  Contig Position Length Marker_id Bias P CorrectedP Signif
With --differences, the last column counts the bases in which marker and
reference differ: substituted, inserted, deleted, or not aligned.
The comment line counts the markers tested, placed, identical with the
reference, and left out, by reason.
The markers file is a depth table written by rsx. A table from signif or subset
is corrected for all markers tested before its rows were chosen.
The genome file is FASTA. --groups takes exactly two names, for example M,F.")]
    #[cfg(feature = "map")]
    Map {
        /// Marker depth table to align
        #[arg(short = 't', long = "markers-file", value_name = "FILE")]
        markers_file: String,
        /// Alignment table to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Population map: one `individual<TAB>group` row per line
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Reference genome in FASTA format
        #[arg(short = 'g', long = "genome-file", value_name = "FASTA")]
        genome_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
        /// Minimum mapping quality retained
        #[arg(
            short = 'q',
            long = "min-quality",
            default_value_t = defaults::map::MIN_QUALITY,
            value_name = "Q"
        )]
        min_quality: u32,
        /// Minimum fraction of individuals that must carry a marker before it is aligned
        #[arg(
            short = 'Q',
            long = "min-frequency",
            default_value_t = defaults::map::MIN_FREQUENCY,
            value_name = "F"
        )]
        min_frequency: f32,
        /// P-value cutoff before Bonferroni correction
        #[arg(
            short = 'S',
            long = "signif-threshold",
            default_value_t = defaults::SIGNIF_THRESHOLD,
            value_name = "P"
        )]
        signif_threshold: f32,
        /// Compare the raw p-value with the threshold instead of the Bonferroni cutoff
        #[arg(short = 'C', long = "disable-correction")]
        disable_correction: bool,
        /// Append the number of differences between marker and reference to each row
        #[arg(long = "differences")]
        output_differences: bool,
    },

    /// Keep markers whose group counts fall inside the requested ranges.
    #[command(after_help = "\
Table output is a marker depth table with a #source:rsx-subset comment.
The comment states how many markers the first table had (n_markers), and the
commands that correct for the number of tests use it.
FASTA records use the same header shape as `signif --output-fasta`.
Counts are of individuals with depth >= --min-depth.
--groups takes exactly two names, for example --groups M,F.
The default maxima leave those bounds open for typical cohorts.")]
    Subset {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map: one `individual<TAB>group` row per line
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Filtered depth table or FASTA file to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
        /// Written to the comment line. The numbers of carriers alone decide which markers are kept
        #[arg(
            short = 'S',
            long = "signif-threshold",
            default_value_t = defaults::SIGNIF_THRESHOLD,
            value_name = "P"
        )]
        signif_threshold: f32,
        /// Leave pcorr of the FASTA headers without the Bonferroni correction
        #[arg(short = 'C', long = "disable-correction")]
        disable_correction: bool,
        /// Write FASTA instead of a depth table
        #[arg(short = 'a', long = "output-fasta")]
        output_fasta: bool,
        /// Minimum number of group1 individuals that must carry the marker
        #[arg(
            short = 'm',
            long = "min-group1",
            default_value_t = defaults::subset::MIN_CARRIERS,
            value_name = "N"
        )]
        min_group1: u32,
        /// Minimum number of group2 individuals that must carry the marker
        #[arg(
            short = 'n',
            long = "min-group2",
            default_value_t = defaults::subset::MIN_CARRIERS,
            value_name = "N"
        )]
        min_group2: u32,
        /// Maximum number of group1 individuals that may carry the marker
        #[arg(
            short = 'M',
            long = "max-group1",
            default_value_t = defaults::subset::MAX_CARRIERS,
            value_name = "N"
        )]
        max_group1: u32,
        /// Maximum number of group2 individuals that may carry the marker
        #[arg(
            short = 'N',
            long = "max-group2",
            default_value_t = defaults::subset::MAX_CARRIERS,
            value_name = "N"
        )]
        max_group2: u32,
        /// Minimum number of carriers across all samples, including other groups
        #[arg(
            short = 'i',
            long = "min-individuals",
            default_value_t = defaults::subset::MIN_CARRIERS,
            value_name = "N"
        )]
        min_individuals: u32,
        /// Maximum number of carriers across all samples, including other groups
        #[arg(
            short = 'I',
            long = "max-individuals",
            default_value_t = defaults::subset::MAX_CARRIERS,
            value_name = "N"
        )]
        max_individuals: u32,
    },

    /// Merge marker depth tables by sequence and sample name.
    #[command(after_help = "\
Each sample has one column, in order of first appearance. Give distinct
samples distinct names. Depths for the same sequence and sample add up to
a maximum of 65535. Use --output-parquet to write Parquet instead of TSV.
Progress messages are written to stderr and are not part of the table.")]
    Merge {
        /// Marker depth tables to merge, in individual-column order
        #[arg(required = true, num_args = 1.., value_name = "TABLE")]
        input_files: Vec<String>,
        /// Merged marker depth table to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Rows held in memory before a sorted chunk is written
        #[arg(
            short = 'B',
            long = "buffer-size",
            default_value_t = defaults::merge::BUFFER_SIZE,
            value_name = "N"
        )]
        buffer_size: usize,
        /// Write Parquet instead of TSV. Requires a build with the parquet-io feature
        #[arg(long = "output-parquet")]
        output_parquet: bool,
    },

    /// Sample-space PCA of the marker-by-individual depth matrix.
    #[command(after_help = "\
Creates OUTPUT_DIR and writes:
  eigenvalues.tsv     component, eigenvalue, variance_fraction, cumulative
  loadings.tsv        individual, PC1, PC2, ... (same contents as sample_scores.tsv)
  sample_scores.tsv   individual, PC1, PC2, ...
  summary.txt         marker count, individual count, and the leading fractions
--components limits how many components are written. The default is all of them.")]
    Pca {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Directory to create for eigenvalues.tsv, loadings.tsv, sample_scores.tsv, and summary.txt
        #[arg(short = 'o', long = "output-dir", value_name = "DIR")]
        output_dir: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// How many leading components to write. Default: every component
        #[arg(short = 'r', long = "components", value_name = "N")]
        components: Option<usize>,
        /// Where the Gram matrix is accumulated: cpu (default) or cuda
        #[arg(long = "backend", default_value = defaults::BACKEND.name(), value_name = "BACKEND")]
        backend: String,
    },

    /// Detect X/Z 2:1 depth-ratio and hemizygous sex-linked markers.
    #[command(after_help = "\
Library-size normalizes read depths across autosomal-like markers and tests
every shared marker for 2:1 vs 1:1 dosage differences using Welch's t-test,
tie-corrected Mann-Whitney U, and an overdispersion-adjusted 2:1 dosage log-BF.")]
    Dosage {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map (two tab-separated columns: individual, group)
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Dosage results TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Minimum fraction of individuals carrying a marker to test for dosage
        #[arg(
            short = 'f',
            long = "min-frequency",
            default_value_t = defaults::dosage::MIN_FREQUENCY,
            value_name = "F"
        )]
        min_frequency: f32,
        /// BH FDR q-value threshold for calling significant dosage differences
        #[arg(
            short = 'q',
            long = "q-threshold",
            default_value_t = defaults::Q_THRESHOLD,
            value_name = "Q"
        )]
        q_threshold: f64,
        /// Minimum |log2FC| required for 2:1 hemizygous classification
        #[arg(long = "min-abs-log2fc", default_value_t = defaults::dosage::MIN_ABS_LOG2FC, value_name = "X")]
        min_abs_log2fc: f64,
        /// Emit every tested marker (default emits significant/non-autosomal rows)
        #[arg(long = "all")]
        emit_all: bool,
        /// Exactly two group names, comma-separated, for example F,M
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
    },

    /// Population-stratified Cochran-Mantel-Haenszel + Breslow-Day homogeneity test.
    #[command(after_help = "\
Eliminates Simpson's-paradox confounding across subpopulations while flagging
population-specific sex-chromosome turnover via the Breslow-Day test.
Accepts a 3-column popmap (individual, group, stratum) or a 2-column popmap
paired with --strata <FILE>.")]
    Cmh {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map (3-col individual,group,stratum or 2-col with --strata)
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Optional separate 2-column TSV mapping individual -> stratum
        #[arg(long = "strata", value_name = "FILE")]
        strata: Option<String>,
        /// CMH results TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// BH FDR q-value threshold for significant CMH markers
        #[arg(
            short = 'q',
            long = "q-threshold",
            default_value_t = defaults::Q_THRESHOLD,
            value_name = "Q"
        )]
        q_threshold: f64,
        /// Breslow-Day p-value threshold for flagging heterogeneous effects across strata
        #[arg(
            long = "heterogeneity-threshold",
            default_value_t = defaults::cmh::HETEROGENEITY_THRESHOLD,
            value_name = "P"
        )]
        heterogeneity_threshold: f64,
        /// Disable Yates continuity correction on the CMH statistic
        #[arg(long = "no-continuity")]
        no_continuity: bool,
        /// Emit every tested marker
        #[arg(long = "all")]
        emit_all: bool,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
    },

    /// Association of carriage with the groups when libraries differ in what they show.
    #[command(after_help = "\
A marker without reads may be missing from the individual, or from its library.
This test learns from common markers how many reads a carrier should show, and
compares the groups by the probability that each individual carries the marker.
Individuals who could not have shown it add nothing to the statistic.
Accepts a 3-column popmap (individual, group, stratum) or a 2-column popmap,
with or without --strata <FILE>.")]
    Carriage {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map (individual, group, and an optional stratum)
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Optional separate 2-column TSV mapping individual -> stratum
        #[arg(long = "strata", value_name = "FILE")]
        strata: Option<String>,
        /// Results TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// TSV to write with the probability that each individual carries each reported marker
        #[arg(long = "carriers", value_name = "FILE")]
        carriers: Option<String>,
        /// TSV to write with the size factor and the axes of each individual
        #[arg(long = "exposure", value_name = "FILE")]
        exposure: Option<String>,
        /// Depth at or above which an individual counts as showing the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Level of the Bonferroni-corrected p-value (Signif) and of the BH q-value (output)
        #[arg(
            short = 'q',
            long = "threshold",
            default_value_t = defaults::carriage::THRESHOLD,
            value_name = "P"
        )]
        threshold: f64,
        /// Fit tags with reads in at least four individuals and a lower plain p-value.
        /// Use 1 to fit every tag shown by either group, including singletons.
        #[arg(long = "screen", default_value_t = defaults::carriage::SCREEN, value_name = "P")]
        screen: f64,
        /// Most axes of exposure to learn (0 to 10). Use 0 for size factors alone
        #[arg(long = "max-axes", default_value_t = defaults::carriage::MAX_AXES, value_name = "N")]
        max_axes: usize,
        /// Most markers from which the exposure is learned
        #[arg(long = "panel-size", default_value_t = defaults::carriage::PANEL_SIZE, value_name = "N")]
        panel_size: usize,
        /// Leave out the individuals of neither group, who help to tell a lost marker from a
        /// missing one
        #[arg(long = "tested-only")]
        tested_only: bool,
        /// Emit every fitted marker
        #[arg(long = "all")]
        emit_all: bool,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
    },

    /// Population-structure-adjusted Rao score test using leading PCs or covariates.
    #[command(after_help = "\
Fits the null logistic model sex ~ 1 + PC1 + ... + PCk once via IRLS and tests
every marker in O(nnz * p) bitset operations, removing continuous population
structure confounding without discrete stratum labels.")]
    Assoc {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map (two tab-separated columns: individual, group)
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Association results TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Optional external numeric covariates TSV (individual<TAB>cov1<TAB>...)
        #[arg(long = "covariates", value_name = "FILE")]
        covariates: Option<String>,
        /// Number of leading PCs computed via streaming PCA when --covariates is omitted
        #[arg(long = "pcs", default_value_t = defaults::assoc::N_PCS, value_name = "K")]
        n_pcs: usize,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Test continuous log1p(depth) instead of binary presence/absence
        #[arg(long = "use-depth")]
        use_depth: bool,
        /// BH FDR q-value threshold
        #[arg(
            short = 'q',
            long = "q-threshold",
            default_value_t = defaults::Q_THRESHOLD,
            value_name = "Q"
        )]
        q_threshold: f64,
        /// Emit every tested marker
        #[arg(long = "all")]
        emit_all: bool,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
    },

    /// Estimate sex linkage and flag samples that disagree with the population map.
    #[command(after_help = "\
Estimate how many markers follow each group and how strongly the markers of
each sample support its label. An undifferentiated result means too few markers
clear the cutoff. A disagreement alone cannot establish sex reversal.

For a directional call, opposite_depths lists the other read cutoffs among
1, 2, 5 and 10 that point to the opposite group on the same samples. Check
coverage and population structure before using a depth-sensitive call.

Writes one row per individual. Columns:
  Sample Reported_Group Inferred_Group Status
  <group1>_Markers_Present <group2>_Markers_Present
  LogLR_<group1>_vs_<group2> Posterior_<group1> One_Copy_Rate

One_Copy_Rate is the share of single-copy sequences that an individual shows at
--min-depth. An individual with few reads misses markers that it has, so a missing
marker counts only as much as this rate allows. NA: the table has too few common
tags to tell, and all individuals count the same.")]
    Sexcheck {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map (two tab-separated columns: individual, group)
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Per-individual sexcheck TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Posterior threshold for selecting informative sex-linked markers
        #[arg(long = "posterior-threshold", default_value_t = defaults::POSTERIOR_THRESHOLD, value_name = "P")]
        posterior_threshold: f64,
        /// Expected prevalence of sex-linked markers in the heterogametic group
        #[arg(long = "linked-probability", default_value_t = defaults::sexcheck::LINKED_PREVALENCE, value_name = "P")]
        linked_prevalence: f64,
        /// Minimum informative markers required for sex assignment calls
        #[arg(long = "min-informative", default_value_t = defaults::sexcheck::MIN_INFORMATIVE_MARKERS, value_name = "N")]
        min_informative_markers: u64,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
    },

    /// Genomic sliding-window SDR scanner (ACAT Cauchy, Fisher, log-BF, Kadane).
    #[command(after_help = "\
Scans mapped marker tables (`rsx map` output) in two-pointer sliding windows,
combining correlated p-values with the LD-robust Cauchy Combination Test (ACAT)
and Fisher's method, and pinpointing peak SDR boundaries via Kadane's algorithm.")]
    Windows {
        /// Mapped markers TSV from `rsx map`
        #[arg(short = 'i', long = "mapped-table", value_name = "FILE")]
        mapped_table: String,
        /// Sliding-window results TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Window size in base pairs
        #[arg(
            short = 'w',
            long = "window-size",
            default_value_t = defaults::windows::WINDOW_SIZE,
            value_name = "BP"
        )]
        window_size: u64,
        /// Step size in base pairs
        #[arg(
            short = 's',
            long = "step-size",
            default_value_t = defaults::windows::STEP_SIZE,
            value_name = "BP"
        )]
        step_size: u64,
        /// Minimum markers inside a window to test it
        #[arg(
            short = 'm',
            long = "min-markers",
            default_value_t = defaults::windows::MIN_MARKERS,
            value_name = "N"
        )]
        min_markers: usize,
        /// Baseline -log10(p) subtracted per marker during Kadane peak SDR detection
        #[arg(long = "kadane-baseline", default_value_t = defaults::windows::KADANE_BASELINE, value_name = "X")]
        kadane_baseline: f64,
        /// BH FDR q-value threshold on ACAT window p-values
        #[arg(
            short = 'q',
            long = "q-threshold",
            default_value_t = defaults::Q_THRESHOLD,
            value_name = "Q"
        )]
        q_threshold: f64,
    },

    /// Exact Hamming-1 pigeonhole clustering for X/Y & Z/W gametolog SNP pairs.
    #[command(after_help = "\
Packs markers into 2-bit u64 DNA words, indexes half-keys via the pigeonhole
principle (zero false negatives), verifies exact Hamming distance 1 via XOR +
popcount, and tests differential heterozygosity between groups.")]
    Alleles {
        /// Marker depth table from `process`
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map (two tab-separated columns: individual, group)
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Allelic SNP pair results TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Depth at or above which an individual counts as carrying an allele
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Minimum fraction of individuals carrying a marker to enter allele pairing
        #[arg(
            short = 'f',
            long = "min-frequency",
            default_value_t = defaults::alleles::MIN_FREQUENCY,
            value_name = "F"
        )]
        min_frequency: f32,
        /// BH FDR q-value threshold on differential heterozygosity
        #[arg(
            short = 'q',
            long = "q-threshold",
            default_value_t = defaults::Q_THRESHOLD,
            value_name = "Q"
        )]
        q_threshold: f64,
        /// Maximum half-key bucket size (guards against low-complexity repeats)
        #[arg(long = "max-bucket-size", default_value_t = defaults::alleles::MAX_BUCKET_SIZE, value_name = "N")]
        max_bucket_size: usize,
        /// Emit every Hamming-1 SNP pair
        #[arg(long = "all")]
        emit_all: bool,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
    },

    /// Tell what kind of marker each sex-linked tag is, from its other versions.
    ///
    /// A tag is one exact sequence, so a place in the genome with two versions
    /// gives two tags. The association test shows that one group carries a tag
    /// more often. The reads of the other versions show why: they tell what the
    /// chromosomes without the tag carry.
    #[command(after_help = "\
Kinds (YW: the chromosome that only the heterogametic group has; XZ: the one that
both groups have):
  YW-only     only Y or W has the tag, and its place on X or Z gives no tag
  YW-version  only Y or W has the tag, and X or Z has another version of it
  YW-repeat   as YW-version, and the sequence has further copies elsewhere
  XZ-shared   some X or Z have the tag as well
  XZ-linked   every X or Z has the tag, or no Y or W has it
  unlinked    both chromosomes have the tag at the same frequency
  unresolved  no kind reaches --min-posterior

Writes one row for every marker that passes the association test, or for every
marker of --markers. Columns:
  id sequence <group1>_Present <group2>_Present P CorrectedP Locus Kind
  Kind_Posterior, P_<kind> for every kind,
  XZ_Frequency XZ_Upper95 XZ_Silent YW_Frequency YW_Lower95
  Copies_Elsewhere P_Copies_Elsewhere
  Versions Nearest_Version Nearest_Substitutions Nearest_Gap Read_Share,
  and for each group <group>_Tag_Alone _Both _Other_Alone _Neither
The comment line holds every setting and the measured model of the reads.

The table has to list all tags, as process writes them, because the other
versions are looked up in it. --groups takes exactly two names, for example M,F.")]
    Classify {
        /// Marker depth table from `process`, with all tags
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// Population map: `individual<TAB>group`, with the stratum in an optional third column
        #[arg(short = 'p', long = "popmap", value_name = "FILE")]
        popmap: String,
        /// Table with one row per marker to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Classify the markers of this file instead of testing all of them.
        /// Reads the column `id` or `Marker_id`, or the first column without a header
        #[arg(long = "markers", value_name = "FILE")]
        markers: Option<String>,
        /// Two-column file with the stratum (lake, river, family) of each individual.
        /// Give strata when individuals come from several populations: without them
        /// all count as one population, and the probabilities are too high
        #[arg(long = "strata", value_name = "FILE")]
        strata: Option<String>,
        /// Output of `sexcheck`. Its posterior replaces the reported group of each individual
        #[arg(long = "sexcheck", value_name = "FILE")]
        sexcheck: Option<String>,
        /// Depth at or above which an individual counts as carrying the marker in
        /// the association test. The classification uses every read
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Exactly two group names, comma-separated, for example M,F
        #[arg(
            short = 'G',
            long = "groups",
            value_delimiter = ',',
            value_name = "A,B"
        )]
        groups: Option<Vec<String>>,
        /// Group with two different sex chromosomes: M for XY, F for ZW.
        /// Defaults to the group favoured by more markers. Required for a tie.
        #[arg(long = "heterogametic", value_name = "GROUP")]
        heterogametic: Option<String>,
        /// P-value cutoff before correction. Bonferroni divides it by the marker count
        #[arg(
            short = 'S',
            long = "signif-threshold",
            default_value_t = defaults::SIGNIF_THRESHOLD,
            value_name = "P"
        )]
        signif_threshold: f32,
        /// Multiple-testing correction: bonferroni or none. For fdr, pass the table
        /// of `signif --correction fdr` with --markers
        #[arg(
            long = "correction",
            default_value = defaults::CORRECTION.as_str(),
            value_name = "METHOD"
        )]
        correction: String,
        /// Association test: chisq, fisher, or gtest
        #[arg(long = "test", default_value = defaults::TEST_METHOD.as_str(), value_name = "TEST")]
        test_method: String,
        /// Most substitutions between two versions of a sequence, at most 20
        #[arg(long = "max-differences", default_value_t = defaults::classify::MAX_DIFFERENCES, value_name = "N")]
        max_differences: u32,
        /// Longest gap between two versions in bases, at most 100, with up to three
        /// substitutions beside it. 0 allows no gap
        #[arg(long = "max-gap", default_value_t = defaults::classify::MAX_GAP, value_name = "BASES")]
        max_gap: u32,
        /// Probability that the reported group of an individual is wrong. With a value
        /// below the true share, markers of Y or W look as if some X or Z had them
        #[arg(long = "label-error", default_value_t = defaults::classify::LABEL_ERROR, value_name = "P")]
        label_error: f64,
        /// Probability that the group of an individual in the --sexcheck table is
        /// wrong. It rests on all sex-linked markers and is wrong less often
        #[arg(
            long = "sexcheck-error",
            default_value_t = defaults::classify::SEXCHECK_ERROR,
            value_name = "P",
            requires = "sexcheck"
        )]
        sexcheck_error: f64,
        /// Prior probability that a marker is sex-linked
        #[arg(long = "prior-probability", default_value_t = defaults::classify::LINKAGE_PRIOR, value_name = "P")]
        linkage_prior: f64,
        /// Name a kind when its posterior probability reaches this value
        #[arg(long = "min-posterior", default_value_t = defaults::classify::MIN_POSTERIOR, value_name = "P")]
        min_posterior: f64,
    },

    /// Unsupervised popmap-free sex-cluster discovery via bitset LD.
    #[command(after_help = "\
Requires NO population map or sex labels. Filters intermediate-frequency
markers, computes parallel pairwise bitset Phi correlations (popcount(a & b)),
extracts the dominant co-segregating haplotype module, and partitions samples
de novo into GroupA / GroupB.")]
    Discover {
        /// Marker depth table from `process` (no popmap required)
        #[arg(short = 't', long = "markers-table", value_name = "FILE")]
        markers_table: String,
        /// De novo inferred popmap TSV to write
        #[arg(short = 'o', long = "output-file", value_name = "FILE")]
        output_file: String,
        /// Optional TSV file to write discovered co-segregating cluster markers
        #[arg(long = "markers-out", value_name = "FILE")]
        markers_out: Option<String>,
        /// Depth at or above which an individual counts as carrying the marker
        #[arg(short = 'd', long = "min-depth", default_value_t = defaults::MIN_DEPTH, value_name = "N")]
        min_depth: u16,
        /// Minimum individual presence fraction for candidate markers
        #[arg(long = "min-frequency", default_value_t = defaults::discover::MIN_FREQUENCY, value_name = "F")]
        min_frequency: f32,
        /// Maximum individual presence fraction for candidate markers
        #[arg(long = "max-frequency", default_value_t = defaults::discover::MAX_FREQUENCY, value_name = "F")]
        max_frequency: f32,
        /// Minimum absolute pairwise Phi correlation |phi| to link markers
        #[arg(long = "min-phi", default_value_t = defaults::discover::MIN_PHI, value_name = "R")]
        min_phi: f64,
        /// Minimum markers in the dominant module to emit group assignments
        #[arg(long = "min-cluster-size", default_value_t = defaults::discover::MIN_CLUSTER_SIZE, value_name = "N")]
        min_cluster_size: usize,
        /// Maximum intermediate-frequency candidates evaluated for pairwise LD
        #[arg(long = "max-candidates", default_value_t = defaults::discover::MAX_CANDIDATES, value_name = "N")]
        max_candidates: usize,
    },

    /// Run a stdio JSON-RPC 2.0 Model Context Protocol (MCP) server.
    #[command(after_help = "\
Speaks newline-delimited JSON-RPC 2.0 over stdin/stdout (MCP 2025-11-25).
Exposes 19 inspection and analysis tools (popmap/header inspection, profile
validation, freq, depth, distrib, signif, triage, pca, dosage, cmh, carriage,
assoc, sexcheck, windows, alleles, classify, discover), documentation resources,
and guided RAD-seq analysis prompts.")]
    Mcp,

    /// Print scholarly citations for rsx and its statistical/algorithmic methods.
    #[command(after_help = "\
Examples:
  rsx cite --format bibtex
  rsx cite --all --format bibtex
  rsx cite --command signif --test fisher --correction fdr --bayes --format bibtex
  rsx cite --command map --format text")]
    Cite {
        /// Analysis command to resolve citations for (process, distrib, signif, triage, freq, depth, map, subset, merge, pca, dosage, cmh, carriage, assoc, sexcheck, windows, alleles, classify, discover)
        #[arg(short = 'c', long = "command", value_name = "CMD")]
        command: Option<String>,
        /// Association test: chisq, fisher, or gtest (for distrib, signif, and classify)
        #[arg(long = "test", value_name = "TEST")]
        test_method: Option<String>,
        /// Multiple-testing correction: bonferroni, fdr, or none
        #[arg(long = "correction", value_name = "METHOD")]
        correction: Option<String>,
        /// Include Bayesian marker evidence (Bayes factors) citation
        #[arg(long = "bayes")]
        bayes: bool,
        /// List every peer-reviewed reference in the rsx citation registry
        #[arg(long = "all")]
        all: bool,
        /// Output format: text (default) or bibtex
        #[arg(short = 'f', long = "format", value_enum, default_value = defaults::cite::FORMAT)]
        format: CitationFormat,
    },
}

fn extract_groups(
    groups: &Option<Vec<String>>,
) -> Result<(String, String), Box<dyn std::error::Error>> {
    match groups {
        None => Ok((String::new(), String::new())),
        Some(g) if g.len() == 2 && !g[0].is_empty() && !g[1].is_empty() => {
            Ok((g[0].clone(), g[1].clone()))
        }
        Some(g) => Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!(
                "--groups requires exactly two non-empty group names separated by a comma, for example --groups M,F; got {} ({})",
                g.len(),
                if g.is_empty() {
                    "none".to_string()
                } else {
                    g.join(", ")
                }
            ),
        )
        .into()),
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    env_logger::init();

    // Handle top-level --version / -V / -v early so it works even with required subcommands,
    // without hijacking option values like `-o -v` passed to subcommands.
    let raw_arguments: Vec<OsString> = std::env::args_os().collect();
    if raw_arguments.len() == 2
        && matches!(raw_arguments[1].to_str(), Some("--version" | "-V" | "-v"))
    {
        println!("rsx {}", env!("CARGO_PKG_VERSION"));
        std::process::exit(0);
    }

    let cli = match parse_cli_from(raw_arguments.clone()) {
        Ok(cli) => cli,
        Err(error) => {
            if let Err(archive_error) =
                capture_profile_resolution_failure(&raw_arguments, error.as_ref())
            {
                eprintln!("error: could not create configuration-failure archive: {archive_error}");
            }
            return Err(error);
        }
    };

    if matches!(cli.command, Commands::Mcp) {
        return mcp::run_stdio();
    }

    if let Commands::Cite {
        command,
        test_method,
        correction,
        bayes,
        all,
        format,
    } = &cli.command
    {
        let citations = resolve_cite_command(
            command.as_deref(),
            test_method.as_deref(),
            correction.as_deref(),
            *bayes,
            *all,
        )?;
        match format {
            CitationFormat::Text => print!("{}", citations.format_notice()),
            CitationFormat::Bibtex => print!("{}", citations.format_bibtex()),
        }
        return Ok(());
    }

    let no_cite = cli.no_cite;
    let write_citations = cli.write_citations.clone();

    // Dispatch extended analytical subcommands directly (outside schema_version=1
    // run-profile hydration so existing strict TOML profile schemas stay untouched).
    match cli.command {
        Commands::Dosage {
            markers_table,
            popmap,
            output_file,
            min_depth,
            min_frequency,
            q_threshold,
            min_abs_log2fc,
            emit_all,
            groups,
        } => {
            let (group1, group2) = extract_groups(&groups)?;
            commands::dosage::run(&commands::dosage::DosageParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                min_depth,
                min_frequency,
                q_threshold,
                min_abs_log2fc,
                emit_all,
                group1,
                group2,
            })?;
            return emit_run_citations(
                &rsx_core::citations::for_methods("dosage", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Cmh {
            markers_table,
            popmap,
            strata,
            output_file,
            min_depth,
            q_threshold,
            heterogeneity_threshold,
            no_continuity,
            emit_all,
            groups,
        } => {
            let (group1, group2) = extract_groups(&groups)?;
            commands::cmh::run(&commands::cmh::CmhParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                strata_file_path: strata,
                output_file_path: output_file,
                min_depth,
                q_threshold,
                heterogeneity_threshold,
                continuity_correction: !no_continuity,
                emit_all,
                group1,
                group2,
            })?;
            return emit_run_citations(
                &rsx_core::citations::for_methods("cmh", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Carriage {
            markers_table,
            popmap,
            strata,
            output_file,
            carriers,
            exposure,
            min_depth,
            threshold,
            screen,
            max_axes,
            panel_size,
            tested_only,
            emit_all,
            groups,
        } => {
            let (group1, group2) = extract_groups(&groups)?;
            commands::carriage::run(&commands::carriage::CarriageParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                strata_file_path: strata,
                output_file_path: output_file,
                carriers_file_path: carriers,
                exposure_file_path: exposure,
                min_depth,
                threshold,
                screen,
                exposure: rsx_core::exposure::ExposureOptions {
                    max_axes,
                    panel_size,
                },
                tested_only,
                emit_all,
                group1,
                group2,
            })?;
            return emit_run_citations(
                &rsx_core::citations::for_methods("carriage", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Assoc {
            markers_table,
            popmap,
            output_file,
            covariates,
            n_pcs,
            min_depth,
            use_depth,
            q_threshold,
            emit_all,
            groups,
        } => {
            let (group1, group2) = extract_groups(&groups)?;
            commands::assoc::run(&commands::assoc::AssocParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                covariates_file_path: covariates,
                n_pcs,
                min_depth,
                use_depth,
                q_threshold,
                emit_all,
                group1,
                group2,
            })?;
            return emit_run_citations(
                &rsx_core::citations::for_methods("assoc", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Sexcheck {
            markers_table,
            popmap,
            output_file,
            min_depth,
            posterior_threshold,
            linked_prevalence,
            min_informative_markers,
            groups,
        } => {
            let (group1, group2) = extract_groups(&groups)?;
            let summary = commands::sexcheck::run(&commands::sexcheck::SexCheckParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                min_depth,
                posterior_threshold,
                linked_prevalence,
                min_informative_markers,
                group1,
                group2,
            })?;
            eprintln!(
                "sexcheck: inferred system={} (g1_markers={}, g2_markers={}, pi_g1={:.4}, pi_g2={:.4})",
                summary.system,
                summary.n_g1_markers,
                summary.n_g2_markers,
                summary.pi_g1,
                summary.pi_g2
            );
            return emit_run_citations(
                &rsx_core::citations::for_methods("sexcheck", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Windows {
            mapped_table,
            output_file,
            window_size,
            step_size,
            min_markers,
            kadane_baseline,
            q_threshold,
        } => {
            let peaks = commands::windows::run(&commands::windows::WindowsParams {
                mapped_table_path: mapped_table,
                output_file_path: output_file,
                window_size,
                step_size,
                min_markers,
                kadane_baseline,
                q_threshold,
            })?;
            if let Some(top) = peaks.first() {
                eprintln!(
                    "windows: top SDR peak {}:{}-{} ({} markers, kadane={:.2}, acat_p={:.3e})",
                    top.contig,
                    top.start_bp,
                    top.end_bp,
                    top.n_markers,
                    top.kadane_score,
                    top.acat_p
                );
            }
            return emit_run_citations(
                &rsx_core::citations::for_methods("windows", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Alleles {
            markers_table,
            popmap,
            output_file,
            min_depth,
            min_frequency,
            q_threshold,
            max_bucket_size,
            emit_all,
            groups,
        } => {
            let (group1, group2) = extract_groups(&groups)?;
            commands::alleles::run(&commands::alleles::AllelesParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                min_depth,
                min_frequency,
                q_threshold,
                max_bucket_size,
                emit_all,
                group1,
                group2,
            })?;
            return emit_run_citations(
                &rsx_core::citations::for_methods("alleles", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Classify {
            markers_table,
            popmap,
            output_file,
            markers,
            strata,
            sexcheck,
            min_depth,
            groups,
            heterogametic,
            signif_threshold,
            correction,
            test_method,
            max_differences,
            max_gap,
            label_error,
            sexcheck_error,
            linkage_prior,
            min_posterior,
        } => {
            let (group1, group2) = extract_groups(&groups)?;
            let correction = rsx_core::test_method::CorrectionMethod::parse_str(&correction)
                .map_err(|e| format!("classify: {e}"))?;
            let test_method = rsx_core::test_method::TestMethod::parse_str(&test_method)
                .map_err(|e| format!("classify: {e}"))?;
            let mut params =
                commands::classify::ClassifyParams::new(markers_table, popmap, output_file);
            params.markers_file_path = markers;
            params.strata_file_path = strata;
            params.sexcheck_file_path = sexcheck;
            params.min_depth = min_depth;
            params.group1 = group1;
            params.group2 = group2;
            params.heterogametic = heterogametic.unwrap_or_default();
            params.signif_threshold = signif_threshold;
            params.correction = correction;
            params.test_method = test_method;
            params.limits = rsx_core::versions::VersionLimits::up_to(max_differences, max_gap);
            params.label_error = label_error;
            params.sexcheck_error = sexcheck_error;
            params.priors.linked = linkage_prior;
            params.min_posterior = min_posterior;
            let summary = commands::classify::run(&params)?;
            eprintln!("classify: {summary}");
            return emit_run_citations(
                &rsx_core::citations::for_methods(
                    "classify",
                    Some(test_method),
                    Some(correction),
                    false,
                ),
                no_cite,
                write_citations.as_deref(),
            );
        }
        Commands::Discover {
            markers_table,
            output_file,
            markers_out,
            min_depth,
            min_frequency,
            max_frequency,
            min_phi,
            min_cluster_size,
            max_candidates,
        } => {
            let summary = commands::discover::run(&commands::discover::DiscoverParams {
                markers_table_path: markers_table,
                output_file_path: output_file,
                markers_output_path: markers_out,
                min_depth,
                min_frequency,
                max_frequency,
                min_phi,
                min_cluster_size,
                max_candidates,
            })?;
            eprintln!(
                "discover: cluster_size={} (mean_|phi|={:.3}), GroupA={}, GroupB={}, mean_confidence={:.3}",
                summary.cluster_size,
                summary.mean_abs_phi,
                summary.n_group_a,
                summary.n_group_b,
                summary.mean_confidence
            );
            return emit_run_citations(
                &rsx_core::citations::for_methods("discover", None, None, false),
                no_cite,
                write_citations.as_deref(),
            );
        }
        _ => {}
    }

    let hydrated = resolved_run_profile(&cli)?;
    write_hydrated_profile(&hydrated)?;
    let input_profile = match &cli.profile {
        Some(path) => fs::read_to_string(path)?,
        None => hydrated.to_toml()?,
    };
    let archive_path = hydrated.reproducibility_archive.clone();
    if let Some(path) = &archive_path {
        repro_archive::write_archive(
            Path::new(path),
            &input_profile,
            &hydrated,
            repro_archive::ArchiveStatus::Started,
        )?;
    }

    let result: Result<(), Box<dyn std::error::Error>> = match cli.command {
        Commands::Process {
            input_dir,
            output_file,
            threads,
            min_depth,
            kmer_dedup,
        } => {
            let params = commands::process::ProcessParams {
                input_dir_path: input_dir,
                output_file_path: output_file,
                n_threads: threads,
                min_depth,
                kmer_dedup,
            };
            // Use MPI if available (feature-gated), else single-node rayon
            #[cfg(feature = "mpi")]
            {
                commands::process_mpi::run_mpi(&params)
            }
            #[cfg(not(feature = "mpi"))]
            {
                commands::process::run(&params)
            }
        }

        Commands::Distrib {
            markers_table,
            popmap,
            output_file,
            min_depth,
            ref groups,
            signif_threshold,
            disable_correction,
            correction,
            test_method,
            output_bayes,
            bayes_model,
        } => {
            let (g1, g2) = extract_groups(groups)?;
            let mut corr = rsx_core::test_method::CorrectionMethod::parse_str(&correction)
                .map_err(|e| format!("distrib: {e}"))?;
            if disable_correction {
                corr = rsx_core::test_method::CorrectionMethod::None;
            }
            let test = rsx_core::test_method::TestMethod::parse_str(&test_method)
                .map_err(|e| format!("distrib: {e}"))?;
            commands::distrib::run(&commands::distrib::DistribParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                min_depth,
                signif_threshold,
                correction: corr,
                test_method: test,
                output_bayes,
                bayes_model: bayes_model.to_runtime()?,
                group1: g1,
                group2: g2,
            })
        }

        Commands::Signif {
            markers_table,
            popmap,
            output_file,
            min_depth,
            ref groups,
            signif_threshold,
            correction,
            test_method,
            backend,
            output_fasta,
            output_bayes,
            bayes_model,
        } => {
            let (g1, g2) = extract_groups(groups)?;
            let corr = rsx_core::test_method::CorrectionMethod::parse_str(&correction)
                .map_err(|e| format!("signif: {e}"))?;
            let test = rsx_core::test_method::TestMethod::parse_str(&test_method)
                .map_err(|e| format!("signif: {e}"))?;
            let backend = rsx_core::compute_backend::PValueBackend::parse_str(&backend)
                .map_err(|e| format!("signif: {e}"))?;
            commands::signif::run_with_backend(
                &commands::signif::SignifParams {
                    markers_table_path: markers_table,
                    popmap_file_path: popmap,
                    output_file_path: output_file,
                    min_depth,
                    signif_threshold,
                    correction: corr,
                    test_method: test,
                    output_fasta,
                    output_bayes,
                    bayes_model: bayes_model.to_runtime()?,
                    group1: g1,
                    group2: g2,
                },
                backend,
            )
        }

        Commands::Triage {
            markers_table,
            popmap,
            output_file,
            min_depth,
            ref groups,
            signif_threshold,
            posterior_threshold,
            bayes_factor_threshold,
            bayes_model,
            backend,
        } => {
            let (g1, g2) = extract_groups(groups)?;
            let backend = rsx_core::compute_backend::PValueBackend::parse_str(&backend)
                .map_err(|e| format!("triage: {e}"))?;
            commands::triage::run(&commands::triage::TriageParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                min_depth,
                signif_threshold,
                posterior_threshold,
                bayes_factor_threshold,
                bayes_model: bayes_model.to_runtime()?,
                group1: g1,
                group2: g2,
                backend,
            })
        }

        Commands::Freq {
            markers_table,
            output_file,
            min_depth,
        } => commands::freq::run(&commands::freq::FreqParams {
            markers_table_path: markers_table,
            output_file_path: output_file,
            min_depth,
        }),

        Commands::Depth {
            markers_table,
            popmap,
            output_file,
            min_frequency,
            streaming_mode,
            streaming_threshold_bytes,
        } => {
            let file_size = std::fs::metadata(&markers_table)
                .map(|m| m.len())
                .unwrap_or(0);
            let streaming = streaming_mode.resolve(file_size, streaming_threshold_bytes);
            if streaming {
                log::info!(
                    "using streaming depth mode (file bytes: {file_size}, auto threshold bytes: {streaming_threshold_bytes})"
                );
            }
            commands::depth::run(&commands::depth::DepthParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                min_frequency,
                streaming,
            })
        }

        #[cfg(feature = "map")]
        Commands::Map {
            markers_file,
            output_file,
            popmap,
            genome_file,
            min_depth,
            ref groups,
            min_quality,
            min_frequency,
            signif_threshold,
            disable_correction,
            output_differences,
        } => {
            let (g1, g2) = extract_groups(groups)?;
            commands::map::run(&commands::map::MapParams {
                markers_table_path: markers_file,
                popmap_file_path: popmap,
                genome_file_path: genome_file,
                output_file_path: output_file,
                min_depth,
                min_quality,
                min_frequency,
                signif_threshold,
                correction: if disable_correction {
                    rsx_core::test_method::CorrectionMethod::None
                } else {
                    rsx_core::test_method::CorrectionMethod::Bonferroni
                },
                test_method: rsx_core::test_method::TestMethod::ChiSquared,
                output_bayes: false,
                output_differences,
                group1: g1,
                group2: g2,
            })
        }

        Commands::Subset {
            markers_table,
            popmap,
            output_file,
            min_depth,
            ref groups,
            signif_threshold,
            disable_correction,
            output_fasta,
            min_group1,
            min_group2,
            max_group1,
            max_group2,
            min_individuals,
            max_individuals,
        } => {
            let (g1, g2) = extract_groups(groups)?;
            commands::subset::run(&commands::subset::SubsetParams {
                markers_table_path: markers_table,
                popmap_file_path: popmap,
                output_file_path: output_file,
                min_depth,
                signif_threshold,
                correction: if disable_correction {
                    rsx_core::test_method::CorrectionMethod::None
                } else {
                    rsx_core::test_method::CorrectionMethod::Bonferroni
                },
                test_method: rsx_core::test_method::TestMethod::ChiSquared,
                output_bayes: false,
                output_fasta,
                group1: g1,
                group2: g2,
                min_group1,
                min_group2,
                max_group1,
                max_group2,
                min_individuals,
                max_individuals,
            })
        }

        Commands::Merge {
            input_files,
            output_file,
            buffer_size,
            output_parquet,
        } => commands::merge::run(&commands::merge::MergeParams {
            input_files,
            buffer_size: Some(buffer_size),
            output_file_path: output_file,
            output_parquet,
        }),

        Commands::Pca {
            markers_table,
            output_dir,
            min_depth,
            components,
            backend,
        } => {
            let backend = rsx_core::compute_backend::PValueBackend::parse_str(&backend)
                .map_err(|e| format!("pca: {e}"))?;
            commands::pca::run(&commands::pca::PcaParams {
                markers_table_path: markers_table,
                output_dir,
                min_depth,
                n_components: components,
                backend,
            })
        }

        Commands::Mcp
        | Commands::Cite { .. }
        | Commands::Dosage { .. }
        | Commands::Cmh { .. }
        | Commands::Carriage { .. }
        | Commands::Assoc { .. }
        | Commands::Sexcheck { .. }
        | Commands::Windows { .. }
        | Commands::Alleles { .. }
        | Commands::Classify { .. }
        | Commands::Discover { .. } => {
            unreachable!("Non-profile commands are dispatched before run profile hydration")
        }
    };

    if let Some(path) = &archive_path {
        let error_message = result.as_ref().err().map(ToString::to_string);
        let status = match error_message.as_deref() {
            Some(message) => repro_archive::ArchiveStatus::Failed(message),
            None => repro_archive::ArchiveStatus::Completed,
        };
        if let Err(archive_error) =
            repro_archive::write_archive(Path::new(path), &input_profile, &hydrated, status)
        {
            if result.is_ok() {
                return Err(archive_error);
            }
            eprintln!("error: could not enrich reproducibility archive: {archive_error}");
        }
    }

    if result.is_ok() {
        let citations = rsx_core::citations::for_command_profile(&hydrated.run);
        emit_run_citations(&citations, no_cite, write_citations.as_deref())?;
    }

    result
}

fn emit_run_citations(
    citations: &rsx_core::citations::CitationSet,
    no_cite: bool,
    write_citations: Option<&str>,
) -> Result<(), Box<dyn std::error::Error>> {
    if let Some(path) = write_citations {
        fs::write(path, citations.format_bibtex())
            .map_err(|error| format!("cannot write citations file {path}: {error}"))?;
    }
    if !no_cite && !rsx_core::citations::citations_suppressed_by_env() {
        eprint!("{}", citations.format_notice());
    }
    Ok(())
}

fn resolve_cite_command(
    command: Option<&str>,
    test_method: Option<&str>,
    correction: Option<&str>,
    bayes: bool,
    all: bool,
) -> Result<rsx_core::citations::CitationSet, Box<dyn std::error::Error>> {
    if all {
        return Ok(rsx_core::citations::all_citations_set());
    }
    let cmd = command.unwrap_or("rsx");
    let test = match test_method {
        Some(raw) => Some(
            rsx_core::test_method::TestMethod::parse_str(raw).map_err(|e| format!("cite: {e}"))?,
        ),
        None if matches!(
            cmd.to_ascii_lowercase().as_str(),
            "distrib" | "signif" | "triage" | "map" | "subset" | "classify"
        ) =>
        {
            Some(rsx_core::test_method::TestMethod::ChiSquared)
        }
        None => None,
    };
    let corr = match correction {
        Some(raw) => Some(
            rsx_core::test_method::CorrectionMethod::parse_str(raw)
                .map_err(|e| format!("cite: {e}"))?,
        ),
        None if matches!(
            cmd.to_ascii_lowercase().as_str(),
            "distrib" | "signif" | "triage" | "map" | "subset" | "classify"
        ) =>
        {
            Some(rsx_core::test_method::CorrectionMethod::Bonferroni)
        }
        None => None,
    };
    Ok(rsx_core::citations::for_methods(cmd, test, corr, bayes))
}

fn capture_profile_resolution_failure(
    arguments: &[OsString],
    error: &dyn std::error::Error,
) -> Result<(), Box<dyn std::error::Error>> {
    let profile_path = option_value(arguments, "--profile").map(std::path::PathBuf::from);
    let input_profile = match &profile_path {
        Some(path) => fs::read_to_string(path).unwrap_or_default(),
        None => String::new(),
    };
    let archive_path = option_value(arguments, "--reproducibility-archive")
        .or_else(|| archive_path_from_loose_profile(&input_profile));
    if let Some(path) = archive_path {
        repro_archive::write_resolution_failure(
            Path::new(&path),
            &input_profile,
            &error.to_string(),
        )?;
    }
    Ok(())
}

fn option_value(arguments: &[OsString], name: &str) -> Option<String> {
    let prefix = format!("{name}=");
    let mut index = 1;
    while index < arguments.len() {
        let argument = arguments[index].to_string_lossy();
        if argument == name {
            return arguments
                .get(index + 1)
                .map(|value| value.to_string_lossy().into_owned());
        }
        if let Some(value) = argument.strip_prefix(&prefix)
            && !value.is_empty()
        {
            return Some(value.to_owned());
        }
        index += 1;
    }
    None
}

fn archive_path_from_loose_profile(input_profile: &str) -> Option<String> {
    toml::from_str::<toml::Value>(input_profile)
        .ok()?
        .get("reproducibility_archive")?
        .as_str()
        .map(str::to_owned)
}

/// Clap reports `--help` and `--version` as errors. They are requests for
/// output rather than failures, so they must not take the failure path, which
/// writes to the error log and would also archive a configuration failure.
fn is_display_request(kind: clap::error::ErrorKind) -> bool {
    matches!(
        kind,
        clap::error::ErrorKind::DisplayHelp
            | clap::error::ErrorKind::DisplayVersion
            | clap::error::ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand
    )
}

fn parse_cli_from<I>(arguments: I) -> Result<Cli, Box<dyn std::error::Error>>
where
    I: IntoIterator<Item = OsString>,
{
    let expanded = profile_args::expand_profile_args(arguments)?;
    match Cli::try_parse_from(expanded) {
        Ok(cli) => Ok(cli),
        // `exit` writes help and version to stdout and exits 0.
        Err(error) if is_display_request(error.kind()) => error.exit(),
        Err(error) => Err(error.into()),
    }
}

fn resolved_run_profile(cli: &Cli) -> Result<RunProfile, Box<dyn std::error::Error>> {
    let profile_name = match &cli.profile {
        Some(path) => {
            let text = fs::read_to_string(path)
                .map_err(|error| format!("cannot read --profile {path}: {error}"))?;
            RunProfile::parse_toml(&text)
                .map_err(|error| {
                    format!("cannot parse --profile {path}: {error}. Expected schema_version = 1")
                })?
                .profile_name
        }
        None => "cli-v1".to_owned(),
    };
    let run = match &cli.command {
        Commands::Process {
            input_dir,
            output_file,
            threads,
            min_depth,
            kmer_dedup,
        } => CommandProfile::Process(run_profile::ProcessProfile {
            input_dir: input_dir.clone(),
            output_file: output_file.clone(),
            threads: *threads,
            min_depth: *min_depth,
            kmer_dedup: *kmer_dedup,
        }),
        Commands::Distrib {
            markers_table,
            popmap,
            output_file,
            min_depth,
            groups,
            signif_threshold,
            disable_correction,
            correction,
            test_method,
            output_bayes,
            bayes_model,
        } => CommandProfile::Distrib(run_profile::DistribProfile {
            markers_table: markers_table.clone(),
            popmap: popmap.clone(),
            output_file: output_file.clone(),
            min_depth: *min_depth,
            groups: groups.clone(),
            signif_threshold: *signif_threshold,
            disable_correction: *disable_correction,
            correction: correction.clone(),
            test_method: test_method.clone(),
            output_bayes: *output_bayes,
            bayes_model: bayes_model.to_profile(),
        }),
        Commands::Signif {
            markers_table,
            popmap,
            output_file,
            min_depth,
            groups,
            signif_threshold,
            correction,
            test_method,
            backend,
            output_fasta,
            output_bayes,
            bayes_model,
        } => CommandProfile::Signif(run_profile::SignifProfile {
            markers_table: markers_table.clone(),
            popmap: popmap.clone(),
            output_file: output_file.clone(),
            min_depth: *min_depth,
            groups: groups.clone(),
            signif_threshold: *signif_threshold,
            correction: correction.clone(),
            test_method: test_method.clone(),
            backend: backend.clone(),
            output_fasta: *output_fasta,
            output_bayes: *output_bayes,
            bayes_model: bayes_model.to_profile(),
        }),
        Commands::Triage {
            markers_table,
            popmap,
            output_file,
            min_depth,
            groups,
            signif_threshold,
            posterior_threshold,
            bayes_factor_threshold,
            bayes_model,
            backend: _,
        } => CommandProfile::Triage(run_profile::TriageProfile {
            markers_table: markers_table.clone(),
            popmap: popmap.clone(),
            output_file: output_file.clone(),
            min_depth: *min_depth,
            groups: groups.clone(),
            signif_threshold: *signif_threshold,
            posterior_threshold: *posterior_threshold,
            bayes_factor_threshold: *bayes_factor_threshold,
            bayes_model: bayes_model.to_profile(),
        }),
        Commands::Freq {
            markers_table,
            output_file,
            min_depth,
        } => CommandProfile::Freq(run_profile::FreqProfile {
            markers_table: markers_table.clone(),
            output_file: output_file.clone(),
            min_depth: *min_depth,
        }),
        Commands::Depth {
            markers_table,
            popmap,
            output_file,
            min_frequency,
            streaming_mode,
            streaming_threshold_bytes,
        } => CommandProfile::Depth(run_profile::DepthProfile {
            markers_table: markers_table.clone(),
            popmap: popmap.clone(),
            output_file: output_file.clone(),
            min_frequency: *min_frequency,
            streaming_mode: streaming_mode.to_profile(),
            streaming_threshold_bytes: *streaming_threshold_bytes,
        }),
        #[cfg(feature = "map")]
        Commands::Map {
            markers_file,
            output_file,
            popmap,
            genome_file,
            min_depth,
            groups,
            min_quality,
            min_frequency,
            signif_threshold,
            disable_correction,
            output_differences,
        } => CommandProfile::Map(run_profile::MapProfile {
            markers_file: markers_file.clone(),
            output_file: output_file.clone(),
            popmap: popmap.clone(),
            genome_file: genome_file.clone(),
            min_depth: *min_depth,
            groups: groups.clone(),
            min_quality: *min_quality,
            min_frequency: *min_frequency,
            signif_threshold: *signif_threshold,
            disable_correction: *disable_correction,
            output_differences: *output_differences,
        }),
        Commands::Subset {
            markers_table,
            popmap,
            output_file,
            min_depth,
            groups,
            signif_threshold,
            disable_correction,
            output_fasta,
            min_group1,
            min_group2,
            max_group1,
            max_group2,
            min_individuals,
            max_individuals,
        } => CommandProfile::Subset(run_profile::SubsetProfile {
            markers_table: markers_table.clone(),
            popmap: popmap.clone(),
            output_file: output_file.clone(),
            min_depth: *min_depth,
            groups: groups.clone(),
            signif_threshold: *signif_threshold,
            disable_correction: *disable_correction,
            output_fasta: *output_fasta,
            min_group1: *min_group1,
            min_group2: *min_group2,
            max_group1: *max_group1,
            max_group2: *max_group2,
            min_individuals: *min_individuals,
            max_individuals: *max_individuals,
        }),
        Commands::Merge {
            input_files,
            output_file,
            buffer_size,
            output_parquet,
        } => CommandProfile::Merge(run_profile::MergeProfile {
            input_files: input_files.clone(),
            output_file: output_file.clone(),
            buffer_size: *buffer_size,
            output_parquet: *output_parquet,
        }),
        Commands::Pca {
            markers_table,
            output_dir,
            min_depth,
            components,
            backend: _,
        } => CommandProfile::Pca(run_profile::PcaProfile {
            markers_table: markers_table.clone(),
            output_dir: output_dir.clone(),
            min_depth: *min_depth,
            components: *components,
        }),
        Commands::Mcp
        | Commands::Cite { .. }
        | Commands::Dosage { .. }
        | Commands::Cmh { .. }
        | Commands::Carriage { .. }
        | Commands::Assoc { .. }
        | Commands::Sexcheck { .. }
        | Commands::Windows { .. }
        | Commands::Alleles { .. }
        | Commands::Classify { .. }
        | Commands::Discover { .. } => {
            return Err("this command does not use schema_version = 1 run profiles".into());
        }
    };
    Ok(RunProfile {
        schema_version: 1,
        profile_name,
        reproducibility_archive: cli.reproducibility_archive.clone(),
        write_hydrated_profile: cli.write_hydrated_profile.clone(),
        run,
    })
}

fn write_hydrated_profile(profile: &RunProfile) -> Result<(), Box<dyn std::error::Error>> {
    let Some(destination) = &profile.write_hydrated_profile else {
        return Ok(());
    };
    let destination = Path::new(destination);
    let parent = destination.parent().unwrap_or_else(|| Path::new("."));
    let file_name = destination
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or("profile.hydrated.toml");
    static TEMP_SEQUENCE: AtomicU64 = AtomicU64::new(0);
    let sequence = TEMP_SEQUENCE.fetch_add(1, Ordering::Relaxed);
    let temporary = parent.join(format!(
        ".{file_name}.rsx-{}-{sequence}.tmp",
        std::process::id()
    ));
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&temporary)
        .map_err(|error| {
            format!(
                "cannot create hydrated profile {} (temporary file {}): {error}",
                destination.display(),
                temporary.display()
            )
        })?;
    file.write_all(profile.to_toml()?.as_bytes())
        .map_err(|error| {
            format!(
                "cannot write hydrated profile {}: {error}",
                destination.display()
            )
        })?;
    file.sync_all().map_err(|error| {
        format!(
            "cannot finish writing hydrated profile {}: {error}",
            destination.display()
        )
    })?;
    fs::rename(&temporary, destination).map_err(|error| {
        format!(
            "cannot replace hydrated profile {} with {}: {error}",
            destination.display(),
            temporary.display()
        )
    })?;
    Ok(())
}

fn report_error(error: &dyn std::error::Error) {
    let message = error.to_string();
    if message.starts_with("error:") {
        if message.ends_with('\n') {
            eprint!("{message}");
        } else {
            eprintln!("{message}");
        }
    } else {
        eprintln!("error: {message}");
    }
}

fn main() {
    if let Err(error) = run() {
        report_error(error.as_ref());
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use std::fs;

    use super::{Commands, extract_groups, is_display_request, parse_cli_from};
    use clap::Parser;

    #[test]
    fn help_and_version_are_display_requests_not_failures() {
        for arguments in [
            vec!["rsx", "--help"],
            vec!["rsx", "-h"],
            vec!["rsx", "freq", "--help"],
            vec!["rsx", "--version"],
        ] {
            let error = match super::Cli::try_parse_from(&arguments) {
                Ok(_) => panic!("{arguments:?} should be reported as a clap error"),
                Err(error) => error,
            };
            assert!(
                is_display_request(error.kind()),
                "{arguments:?} produced {:?}, which would exit non-zero",
                error.kind()
            );
        }
    }

    #[test]
    fn a_genuine_parse_error_is_not_a_display_request() {
        let error = match super::Cli::try_parse_from(["rsx", "no-such-command"]) {
            Ok(_) => panic!("an unknown subcommand must fail"),
            Err(error) => error,
        };
        assert!(!is_display_request(error.kind()));
    }

    #[test]
    fn missing_groups_uses_popmap_resolution() {
        let groups = None;
        let resolved = extract_groups(&groups).expect("missing groups are valid");
        assert_eq!(resolved, (String::new(), String::new()));
    }

    #[test]
    fn pair_groups_are_accepted() {
        let groups = Some(vec!["male".to_string(), "female".to_string()]);
        let resolved = extract_groups(&groups).expect("two groups are valid");
        assert_eq!(resolved, ("male".to_string(), "female".to_string()));
    }

    #[test]
    fn malformed_groups_are_rejected() {
        let groups = Some(vec!["male".to_string()]);
        let err = extract_groups(&groups).expect_err("single group must fail");
        assert!(
            err.to_string()
                .contains("exactly two non-empty group names")
        );
    }

    #[test]
    fn profile_supplies_required_arguments_and_cli_overrides_values() {
        let path = std::env::temp_dir().join(format!(
            "rsx-process-profile-{}-{}.toml",
            std::process::id(),
            std::thread::current()
                .name()
                .unwrap_or("test")
                .replace("::", "_")
        ));
        fs::write(
            &path,
            r#"
schema_version = 1
profile_name = "process-v1"

[run]
command = "process"
input_dir = "reads"
output_file = "markers.tsv"
threads = 4
min_depth = 2
kmer_dedup = 31
"#,
        )
        .unwrap();

        let cli = parse_cli_from([
            "rsx".into(),
            "--profile".into(),
            path.clone().into_os_string(),
            "--threads".into(),
            "8".into(),
        ])
        .unwrap();

        match cli.command {
            Commands::Process {
                input_dir,
                output_file,
                threads,
                min_depth,
                kmer_dedup,
            } => {
                assert_eq!(input_dir, "reads");
                assert_eq!(output_file, "markers.tsv");
                assert_eq!(threads, 8);
                assert_eq!(min_depth, 2);
                assert_eq!(kmer_dedup, Some(31));
            }
            _ => panic!("profile selected the wrong command"),
        }

        fs::remove_file(path).unwrap();
    }

    #[test]
    fn bayesian_profile_fields_are_cli_overridable() {
        let path =
            std::env::temp_dir().join(format!("rsx-distrib-profile-{}.toml", std::process::id()));
        fs::write(
            &path,
            r#"
schema_version = 1
profile_name = "distrib-bayes-v1"

[run]
command = "distrib"
markers_table = "markers.tsv"
popmap = "popmap.tsv"
output_file = "distrib.tsv"
min_depth = 1
groups = ["M", "F"]
signif_threshold = 0.05
disable_correction = false
correction = "bonferroni"
test_method = "chisq"
output_bayes = true

[run.bayes_model]
linkage_prior = 0.01
linked_prevalence = 0.9
null_prevalence = 0.5
group1_linked_weight = 0.5
"#,
        )
        .unwrap();

        let cli = parse_cli_from([
            "rsx".into(),
            "--profile".into(),
            path.clone().into_os_string(),
            "--null-prevalence".into(),
            "0.4".into(),
        ])
        .unwrap();

        match cli.command {
            Commands::Distrib { bayes_model, .. } => {
                assert_eq!(bayes_model.linkage_prior, 0.01);
                assert_eq!(bayes_model.linked_prevalence, 0.9);
                assert_eq!(bayes_model.null_prevalence, 0.4);
                assert_eq!(bayes_model.group1_linked_weight, 0.5);
                assert_eq!(bayes_model.bf_group1_alpha, 1.0);
                assert_eq!(bayes_model.bf_null_beta, 1.0);
            }
            _ => panic!("profile selected the wrong command"),
        }

        fs::remove_file(path).unwrap();
    }
}
