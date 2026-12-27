// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Python bindings for rsx via PyO3.
//!
//! Two surfaces are exposed:
//!
//! 1. **Path-based wrappers** (`process`, `freq`, `depth`, `distrib`,
//!    `signif`, `triage`, `merge`, `pca`) mirror the rsx CLI 1:1 and
//!    drive the existing streaming TSV-based commands.
//!
//! 2. **Arrow entry points** used by the high-level `MarkerTable` API:
//!    - `triage_to_arrow` / `pca_to_arrow` take a TSV path and return
//!      Arrow directly via `commands::*::run_to_arrow`.
//!    - `*_from_arrow` (markers/popmap as Arrow IPC bytes) decode the
//!      bytes into a [`rsx_core::source::MarkerTableSource`] that
//!      either keeps the data in memory or spills it to a Parquet temp
//!      file (driven by a Beissinger-style working-set estimator). The
//!      analysis commands then run against the source through the
//!      generic [`rsx_core::source::MarkerStream`] trait, so no markers
//!      TSV is ever materialised on the Python side.
//!
//! ## Output handling and backend agnosticism
//!
//! When the high-level API (or direct `*_from_arrow` helpers) need to
//! materialize results from commands that currently write TSV outputs
//! (e.g. `freq`, `depth`, `distrib`, `signif`), the Rust side uses pure
//! `pyarrow.csv` to skip an optional leading "#Number of markers" comment and
//! produce a native `pyarrow.Table`. The Python layer then
//! immediately wraps it via `to_narwhals(table)` (see `_adapters.py` and
//! `_read_core_tsv` in `api/markers.py`).
//!
//! The exposed object is always a **narwhals DataFrame** — fully backend
//! agnostic. The concrete implementation is pyarrow by default (lightweight,
//! no forced pandas/polars dependency for internal I/O), but users can
//! convert on demand with `.to_pandas()`, `.to_polars()`, `to_dataframe(backend=...)`,
//! or by passing the result to any narwhals-compatible library (siuba,
//! plotnine, etc.). There is no "pandas fallback" as an implementation detail;
//! pandas is only ever a user-requested output backend.

use arrow::record_batch::RecordBatch;
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;

// Custom exception for better error handling from Python side.
// Registered in the module below so Python users see pyrsx.PyrsxError.
pyo3::create_exception!(pyrsx, PyrsxError, PyRuntimeError);
use rsx_core::defaults;
use rsx_core::popmap::Popmap;
use rsx_core::source::{MarkerTableSource, text_column};
use tempfile::NamedTempFile;

/// One posterior prevalence prior as it crosses the Python boundary.
struct PrevalenceArgs<'a> {
    family: &'a str,
    probability: f64,
    alpha: f64,
    beta: f64,
}

/// Bayesian model inputs regrouped from the flat scalar list PyO3 passes in.
///
/// Named fields keep the three Beta priors and the two prevalence priors
/// distinguishable at each call site; they all arrive as bare `f64` and `&str`.
struct DirectionalModelArgs<'a> {
    linkage_prior: f64,
    linked_prevalence: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1: rsx_core::bayes_profile::BetaPriorProfile,
    bf_group2: rsx_core::bayes_profile::BetaPriorProfile,
    bf_null: rsx_core::bayes_profile::BetaPriorProfile,
    posterior_linked: PrevalenceArgs<'a>,
    posterior_null: PrevalenceArgs<'a>,
}

fn directional_model(
    args: DirectionalModelArgs<'_>,
) -> PyResult<rsx_core::stats::DirectionalModel> {
    use rsx_core::bayes_profile::{
        BayesFactorProfile, ModelProfile, PosteriorProfile, PrevalencePriorProfile,
    };

    let prevalence_prior = |prior: PrevalenceArgs<'_>| -> PyResult<PrevalencePriorProfile> {
        match prior.family {
            "fixed" => Ok(PrevalencePriorProfile::Fixed {
                probability: prior.probability,
            }),
            "beta" => Ok(PrevalencePriorProfile::Beta {
                alpha: prior.alpha,
                beta: prior.beta,
            }),
            other => Err(PyrsxError::new_err(format!(
                "posterior prevalence family must be 'fixed' or 'beta', got {other:?}"
            ))),
        }
    };

    ModelProfile {
        linkage_prior: args.linkage_prior,
        linked_prevalence: args.linked_prevalence,
        null_prevalence: args.null_prevalence,
        group1_linked_weight: args.group1_linked_weight,
        posterior: Some(PosteriorProfile {
            linked: prevalence_prior(args.posterior_linked)?,
            null: prevalence_prior(args.posterior_null)?,
        }),
        bayes_factor: BayesFactorProfile {
            alternative_group1: args.bf_group1,
            alternative_group2: args.bf_group2,
            null: args.bf_null,
        },
    }
    .to_runtime()
    .map_err(|error| PyrsxError::new_err(error.to_string()))
}

// --------------------------------------------------------------------------- //
// Path-based low-level wrappers.
// --------------------------------------------------------------------------- //

/// Process demultiplexed reads into a marker depth table.
#[pyfunction]
#[pyo3(signature = (input_dir, output_file, threads=defaults::THREADS, min_depth=defaults::MIN_DEPTH, kmer_dedup=None), text_signature = "(input_dir, output_file, threads=1, min_depth=1, kmer_dedup=None)")]
fn process(
    input_dir: &str,
    output_file: &str,
    threads: u32,
    min_depth: u16,
    kmer_dedup: Option<usize>,
) -> PyResult<()> {
    Python::attach(|py| {
        py.detach(|| {
            rsx_core::commands::process::run(&rsx_core::commands::process::ProcessParams {
                input_dir_path: input_dir.to_string(),
                output_file_path: output_file.to_string(),
                n_threads: threads,
                min_depth,
                kmer_dedup,
            })
            .map_err(|e| PyrsxError::new_err(e.to_string()))
        })
    })
}

#[pyfunction]
#[pyo3(signature = (table_path, popmap_path, output_file, min_depth=defaults::MIN_DEPTH, signif_threshold=defaults::SIGNIF_THRESHOLD, group1="", group2="", correction=defaults::CORRECTION.as_str(), test=defaults::TEST_METHOD.as_str(), bayes=false, prior_probability=defaults::bayes::LINKAGE_PRIOR, linked_probability=defaults::bayes::LINKED_PREVALENCE, null_prevalence=defaults::bayes::NULL_PREVALENCE, group1_linked_weight=defaults::bayes::GROUP1_LINKED_WEIGHT, bf_group1_alpha=defaults::bayes::BETA_SHAPE, bf_group1_beta=defaults::bayes::BETA_SHAPE, bf_group2_alpha=defaults::bayes::BETA_SHAPE, bf_group2_beta=defaults::bayes::BETA_SHAPE, bf_null_alpha=defaults::bayes::BETA_SHAPE, bf_null_beta=defaults::bayes::BETA_SHAPE, posterior_linked_family=defaults::bayes::PREVALENCE_FAMILY, posterior_linked_probability=None, posterior_linked_alpha=defaults::bayes::BETA_SHAPE, posterior_linked_beta=defaults::bayes::BETA_SHAPE, posterior_null_family=defaults::bayes::PREVALENCE_FAMILY, posterior_null_probability=None, posterior_null_alpha=defaults::bayes::BETA_SHAPE, posterior_null_beta=defaults::bayes::BETA_SHAPE), text_signature = r#"(table_path, popmap_path, output_file, min_depth=1, signif_threshold=0.05, group1="", group2="", correction="bonferroni", test="chisq", bayes=False, prior_probability=0.01, linked_probability=0.9, null_prevalence=0.5, group1_linked_weight=0.5, bf_group1_alpha=1.0, bf_group1_beta=1.0, bf_group2_alpha=1.0, bf_group2_beta=1.0, bf_null_alpha=1.0, bf_null_beta=1.0, posterior_linked_family="fixed", posterior_linked_probability=None, posterior_linked_alpha=1.0, posterior_linked_beta=1.0, posterior_null_family="fixed", posterior_null_probability=None, posterior_null_alpha=1.0, posterior_null_beta=1.0)"#)]
#[allow(clippy::too_many_arguments)]
fn distrib(
    table_path: &str,
    popmap_path: &str,
    output_file: &str,
    min_depth: u16,
    signif_threshold: f32,
    group1: &str,
    group2: &str,
    correction: &str,
    test: &str,
    bayes: bool,
    prior_probability: f64,
    linked_probability: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1_alpha: f64,
    bf_group1_beta: f64,
    bf_group2_alpha: f64,
    bf_group2_beta: f64,
    bf_null_alpha: f64,
    bf_null_beta: f64,
    posterior_linked_family: &str,
    posterior_linked_probability: Option<f64>,
    posterior_linked_alpha: f64,
    posterior_linked_beta: f64,
    posterior_null_family: &str,
    posterior_null_probability: Option<f64>,
    posterior_null_alpha: f64,
    posterior_null_beta: f64,
) -> PyResult<()> {
    let corr = rsx_core::test_method::CorrectionMethod::parse_str(correction)
        .map_err(PyrsxError::new_err)?;
    let tm = rsx_core::test_method::TestMethod::parse_str(test).map_err(PyrsxError::new_err)?;

    rsx_core::commands::distrib::run(&rsx_core::commands::distrib::DistribParams {
        markers_table_path: table_path.to_string(),
        popmap_file_path: popmap_path.to_string(),
        output_file_path: output_file.to_string(),
        min_depth,
        signif_threshold,
        correction: corr,
        test_method: tm,
        output_bayes: bayes,
        bayes_model: directional_model(DirectionalModelArgs {
            linkage_prior: prior_probability,
            linked_prevalence: linked_probability,
            null_prevalence,
            group1_linked_weight,
            bf_group1: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group1_alpha,
                beta: bf_group1_beta,
            },
            bf_group2: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group2_alpha,
                beta: bf_group2_beta,
            },
            bf_null: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_null_alpha,
                beta: bf_null_beta,
            },
            posterior_linked: PrevalenceArgs {
                family: posterior_linked_family,
                probability: posterior_linked_probability.unwrap_or(linked_probability),
                alpha: posterior_linked_alpha,
                beta: posterior_linked_beta,
            },
            posterior_null: PrevalenceArgs {
                family: posterior_null_family,
                probability: posterior_null_probability.unwrap_or(null_prevalence),
                alpha: posterior_null_alpha,
                beta: posterior_null_beta,
            },
        })?,
        group1: group1.to_string(),
        group2: group2.to_string(),
    })
    .map_err(|e| PyrsxError::new_err(e.to_string()))
}

#[pyfunction]
#[pyo3(signature = (table_path, popmap_path, output_file, min_depth=defaults::MIN_DEPTH, signif_threshold=defaults::SIGNIF_THRESHOLD, group1="", group2="", correction=defaults::CORRECTION.as_str(), test=defaults::TEST_METHOD.as_str(), output_fasta=false, bayes=false, prior_probability=defaults::bayes::LINKAGE_PRIOR, linked_probability=defaults::bayes::LINKED_PREVALENCE, null_prevalence=defaults::bayes::NULL_PREVALENCE, group1_linked_weight=defaults::bayes::GROUP1_LINKED_WEIGHT, bf_group1_alpha=defaults::bayes::BETA_SHAPE, bf_group1_beta=defaults::bayes::BETA_SHAPE, bf_group2_alpha=defaults::bayes::BETA_SHAPE, bf_group2_beta=defaults::bayes::BETA_SHAPE, bf_null_alpha=defaults::bayes::BETA_SHAPE, bf_null_beta=defaults::bayes::BETA_SHAPE, posterior_linked_family=defaults::bayes::PREVALENCE_FAMILY, posterior_linked_probability=None, posterior_linked_alpha=defaults::bayes::BETA_SHAPE, posterior_linked_beta=defaults::bayes::BETA_SHAPE, posterior_null_family=defaults::bayes::PREVALENCE_FAMILY, posterior_null_probability=None, posterior_null_alpha=defaults::bayes::BETA_SHAPE, posterior_null_beta=defaults::bayes::BETA_SHAPE), text_signature = r#"(table_path, popmap_path, output_file, min_depth=1, signif_threshold=0.05, group1="", group2="", correction="bonferroni", test="chisq", output_fasta=False, bayes=False, prior_probability=0.01, linked_probability=0.9, null_prevalence=0.5, group1_linked_weight=0.5, bf_group1_alpha=1.0, bf_group1_beta=1.0, bf_group2_alpha=1.0, bf_group2_beta=1.0, bf_null_alpha=1.0, bf_null_beta=1.0, posterior_linked_family="fixed", posterior_linked_probability=None, posterior_linked_alpha=1.0, posterior_linked_beta=1.0, posterior_null_family="fixed", posterior_null_probability=None, posterior_null_alpha=1.0, posterior_null_beta=1.0)"#)]
#[allow(clippy::too_many_arguments)]
fn signif(
    table_path: &str,
    popmap_path: &str,
    output_file: &str,
    min_depth: u16,
    signif_threshold: f32,
    group1: &str,
    group2: &str,
    correction: &str,
    test: &str,
    output_fasta: bool,
    bayes: bool,
    prior_probability: f64,
    linked_probability: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1_alpha: f64,
    bf_group1_beta: f64,
    bf_group2_alpha: f64,
    bf_group2_beta: f64,
    bf_null_alpha: f64,
    bf_null_beta: f64,
    posterior_linked_family: &str,
    posterior_linked_probability: Option<f64>,
    posterior_linked_alpha: f64,
    posterior_linked_beta: f64,
    posterior_null_family: &str,
    posterior_null_probability: Option<f64>,
    posterior_null_alpha: f64,
    posterior_null_beta: f64,
) -> PyResult<()> {
    let corr = rsx_core::test_method::CorrectionMethod::parse_str(correction)
        .map_err(PyrsxError::new_err)?;
    let tm = rsx_core::test_method::TestMethod::parse_str(test).map_err(PyrsxError::new_err)?;

    Python::attach(|py| {
        py.detach(|| {
            rsx_core::commands::signif::run(&rsx_core::commands::signif::SignifParams {
                markers_table_path: table_path.to_string(),
                popmap_file_path: popmap_path.to_string(),
                output_file_path: output_file.to_string(),
                min_depth,
                signif_threshold,
                correction: corr,
                test_method: tm,
                output_fasta,
                output_bayes: bayes,
                bayes_model: directional_model(DirectionalModelArgs {
                    linkage_prior: prior_probability,
                    linked_prevalence: linked_probability,
                    null_prevalence,
                    group1_linked_weight,
                    bf_group1: rsx_core::bayes_profile::BetaPriorProfile {
                        alpha: bf_group1_alpha,
                        beta: bf_group1_beta,
                    },
                    bf_group2: rsx_core::bayes_profile::BetaPriorProfile {
                        alpha: bf_group2_alpha,
                        beta: bf_group2_beta,
                    },
                    bf_null: rsx_core::bayes_profile::BetaPriorProfile {
                        alpha: bf_null_alpha,
                        beta: bf_null_beta,
                    },
                    posterior_linked: PrevalenceArgs {
                        family: posterior_linked_family,
                        probability: posterior_linked_probability.unwrap_or(linked_probability),
                        alpha: posterior_linked_alpha,
                        beta: posterior_linked_beta,
                    },
                    posterior_null: PrevalenceArgs {
                        family: posterior_null_family,
                        probability: posterior_null_probability.unwrap_or(null_prevalence),
                        alpha: posterior_null_alpha,
                        beta: posterior_null_beta,
                    },
                })?,
                group1: group1.to_string(),
                group2: group2.to_string(),
            })
            .map_err(|e| PyrsxError::new_err(e.to_string()))
        })
    })
}

#[pyfunction]
#[pyo3(signature = (table_path, popmap_path, output_file, min_depth=defaults::MIN_DEPTH, signif_threshold=defaults::SIGNIF_THRESHOLD, posterior_threshold=defaults::POSTERIOR_THRESHOLD, bayes_factor_threshold=defaults::triage::BAYES_FACTOR_THRESHOLD, prior_probability=defaults::bayes::LINKAGE_PRIOR, linked_probability=defaults::bayes::LINKED_PREVALENCE, null_prevalence=defaults::bayes::NULL_PREVALENCE, group1_linked_weight=defaults::bayes::GROUP1_LINKED_WEIGHT, bf_group1_alpha=defaults::bayes::BETA_SHAPE, bf_group1_beta=defaults::bayes::BETA_SHAPE, bf_group2_alpha=defaults::bayes::BETA_SHAPE, bf_group2_beta=defaults::bayes::BETA_SHAPE, bf_null_alpha=defaults::bayes::BETA_SHAPE, bf_null_beta=defaults::bayes::BETA_SHAPE, group1="", group2="", posterior_linked_family=defaults::bayes::PREVALENCE_FAMILY, posterior_linked_probability=None, posterior_linked_alpha=defaults::bayes::BETA_SHAPE, posterior_linked_beta=defaults::bayes::BETA_SHAPE, posterior_null_family=defaults::bayes::PREVALENCE_FAMILY, posterior_null_probability=None, posterior_null_alpha=defaults::bayes::BETA_SHAPE, posterior_null_beta=defaults::bayes::BETA_SHAPE), text_signature = r#"(table_path, popmap_path, output_file, min_depth=1, signif_threshold=0.05, posterior_threshold=0.9, bayes_factor_threshold=10.0, prior_probability=0.01, linked_probability=0.9, null_prevalence=0.5, group1_linked_weight=0.5, bf_group1_alpha=1.0, bf_group1_beta=1.0, bf_group2_alpha=1.0, bf_group2_beta=1.0, bf_null_alpha=1.0, bf_null_beta=1.0, group1="", group2="", posterior_linked_family="fixed", posterior_linked_probability=None, posterior_linked_alpha=1.0, posterior_linked_beta=1.0, posterior_null_family="fixed", posterior_null_probability=None, posterior_null_alpha=1.0, posterior_null_beta=1.0)"#)]
#[allow(clippy::too_many_arguments)]
fn triage(
    table_path: &str,
    popmap_path: &str,
    output_file: &str,
    min_depth: u16,
    signif_threshold: f32,
    posterior_threshold: f64,
    bayes_factor_threshold: f64,
    prior_probability: f64,
    linked_probability: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1_alpha: f64,
    bf_group1_beta: f64,
    bf_group2_alpha: f64,
    bf_group2_beta: f64,
    bf_null_alpha: f64,
    bf_null_beta: f64,
    group1: &str,
    group2: &str,
    posterior_linked_family: &str,
    posterior_linked_probability: Option<f64>,
    posterior_linked_alpha: f64,
    posterior_linked_beta: f64,
    posterior_null_family: &str,
    posterior_null_probability: Option<f64>,
    posterior_null_alpha: f64,
    posterior_null_beta: f64,
) -> PyResult<()> {
    rsx_core::commands::triage::run(&rsx_core::commands::triage::TriageParams {
        markers_table_path: table_path.to_string(),
        popmap_file_path: popmap_path.to_string(),
        output_file_path: output_file.to_string(),
        min_depth,
        signif_threshold,
        posterior_threshold,
        bayes_factor_threshold,
        bayes_model: directional_model(DirectionalModelArgs {
            linkage_prior: prior_probability,
            linked_prevalence: linked_probability,
            null_prevalence,
            group1_linked_weight,
            bf_group1: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group1_alpha,
                beta: bf_group1_beta,
            },
            bf_group2: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group2_alpha,
                beta: bf_group2_beta,
            },
            bf_null: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_null_alpha,
                beta: bf_null_beta,
            },
            posterior_linked: PrevalenceArgs {
                family: posterior_linked_family,
                probability: posterior_linked_probability.unwrap_or(linked_probability),
                alpha: posterior_linked_alpha,
                beta: posterior_linked_beta,
            },
            posterior_null: PrevalenceArgs {
                family: posterior_null_family,
                probability: posterior_null_probability.unwrap_or(null_prevalence),
                alpha: posterior_null_alpha,
                beta: posterior_null_beta,
            },
        })?,
        group1: group1.to_string(),
        group2: group2.to_string(),
        backend: rsx_core::compute_backend::PValueBackend::Cpu,
    })
    .map_err(|e| PyrsxError::new_err(e.to_string()))
}

#[pyfunction]
#[pyo3(signature = (table_path, output_file, min_depth=defaults::MIN_DEPTH), text_signature = "(table_path, output_file, min_depth=1)")]
fn freq(table_path: &str, output_file: &str, min_depth: u16) -> PyResult<()> {
    rsx_core::commands::freq::run(&rsx_core::commands::freq::FreqParams {
        markers_table_path: table_path.to_string(),
        output_file_path: output_file.to_string(),
        min_depth,
    })
    .map_err(|e| PyrsxError::new_err(e.to_string()))
}

#[pyfunction]
#[pyo3(signature = (table_path, popmap_path, output_file, min_frequency=defaults::depth::MIN_FREQUENCY, streaming=None, streaming_threshold_bytes=defaults::depth::STREAMING_THRESHOLD_BYTES), text_signature = "(table_path, popmap_path, output_file, min_frequency=0.75, streaming=None, streaming_threshold_bytes=2000000000)")]
fn depth(
    table_path: &str,
    popmap_path: &str,
    output_file: &str,
    min_frequency: f32,
    streaming: Option<bool>,
    streaming_threshold_bytes: u64,
) -> PyResult<()> {
    let file_size = std::fs::metadata(table_path).map(|m| m.len()).unwrap_or(0);
    rsx_core::commands::depth::run(&rsx_core::commands::depth::DepthParams {
        markers_table_path: table_path.to_string(),
        popmap_file_path: popmap_path.to_string(),
        output_file_path: output_file.to_string(),
        min_frequency,
        streaming: streaming.unwrap_or(file_size > streaming_threshold_bytes),
    })
    .map_err(|e| PyrsxError::new_err(e.to_string()))
}

#[pyfunction]
#[pyo3(signature = (input_files, output_file, buffer_size=defaults::merge::BUFFER_SIZE, output_parquet=false), text_signature = "(input_files, output_file, buffer_size=2000000, output_parquet=False)")]
fn merge(
    input_files: Vec<String>,
    output_file: &str,
    buffer_size: usize,
    output_parquet: bool,
) -> PyResult<()> {
    Python::attach(|py| {
        py.detach(|| {
            rsx_core::commands::merge::run(&rsx_core::commands::merge::MergeParams {
                input_files,
                output_file_path: output_file.to_string(),
                buffer_size: Some(buffer_size),
                output_parquet,
            })
            .map_err(|e| PyrsxError::new_err(e.to_string()))
        })
    })
}

#[pyfunction]
#[pyo3(signature = (table_path, output_dir, min_depth=defaults::MIN_DEPTH, n_components=None), text_signature = "(table_path, output_dir, min_depth=1, n_components=None)")]
fn pca(
    table_path: &str,
    output_dir: &str,
    min_depth: u16,
    n_components: Option<usize>,
) -> PyResult<()> {
    Python::attach(|py| {
        py.detach(|| {
            rsx_core::commands::pca::run(&rsx_core::commands::pca::PcaParams {
                markers_table_path: table_path.to_string(),
                output_dir: output_dir.to_string(),
                min_depth,
                n_components,
                backend: rsx_core::compute_backend::PValueBackend::Cpu,
            })
            .map_err(|e| PyrsxError::new_err(e.to_string()))
        })
    })
}

// --------------------------------------------------------------------------- //
// Arrow IPC bridge helpers
// --------------------------------------------------------------------------- //

/// A name that is not blank.
fn present(name: Option<&str>) -> Option<&str> {
    name.filter(|name| !name.trim().is_empty())
}

/// Decode an Arrow IPC popmap payload into a real `Popmap`. An individual or a group without a
/// name is an error, which gives the column and the row. The popmap is
/// tiny (one row per individual), so we still flow it through a hidden TSV
/// because `Popmap::from_file` is the only constructor exposed by the core.
fn popmap_from_ipc(ipc_bytes: &[u8]) -> PyResult<Popmap> {
    use std::io::Write;

    if ipc_bytes.is_empty() {
        return Err(PyrsxError::new_err(
            "popmap Arrow payload is empty — pass a non-empty popmap DataFrame",
        ));
    }

    let cursor = std::io::Cursor::new(ipc_bytes);
    let reader = arrow::ipc::reader::StreamReader::try_new(cursor, None)
        .map_err(|e| PyrsxError::new_err(format!("popmap IPC reader: {e}")))?;
    let schema = reader.schema();
    if schema.fields().len() < 2 {
        return Err(PyrsxError::new_err(format!(
            "popmap Arrow table needs at least 2 columns (individual, group); got {}",
            schema.fields().len()
        )));
    }

    let tmp =
        NamedTempFile::new().map_err(|e| PyrsxError::new_err(format!("popmap tempfile: {e}")))?;
    let file = std::fs::File::create(tmp.path())
        .map_err(|e| PyrsxError::new_err(format!("create popmap tsv: {e}")))?;
    let mut w = std::io::BufWriter::new(file);

    let mut first_row = 0;
    for batch in reader {
        let batch = batch.map_err(|e| PyrsxError::new_err(format!("popmap batch: {e}")))?;
        let text = |index: usize| {
            text_column(schema.field(index).name(), batch.column(index), first_row)
                .map_err(|e| PyrsxError::new_err(format!("popmap: {e}")))
        };
        for (row, names) in text(0)?.iter().zip(text(1)?.iter()).enumerate() {
            let missing = |index: usize, what: &str| {
                PyrsxError::new_err(format!(
                    "popmap: column \"{}\", row {} (the first is 0): {what}",
                    schema.field(index).name(),
                    first_row + row
                ))
            };
            let individual = present(names.0)
                .ok_or_else(|| missing(0, "the name of the individual is missing"))?;
            let group = present(names.1).ok_or_else(|| {
                let what = "drop the rows without a group, or give these individuals a group name";
                missing(
                    1,
                    &format!("the group of \"{individual}\" is missing; {what}"),
                )
            })?;
            writeln!(w, "{individual}\t{group}")
                .map_err(|e| PyrsxError::new_err(format!("write popmap row: {e}")))?;
        }
        first_row += batch.num_rows();
    }
    w.flush()
        .map_err(|e| PyrsxError::new_err(format!("flush popmap tsv: {e}")))?;
    drop(w);

    Popmap::from_file(tmp.path()).map_err(|e| PyrsxError::new_err(format!("read popmap: {e}")))
}

/// The marker table of an Arrow IPC payload. Other Python threads run while it is read.
fn markers_from_ipc(
    py: Python<'_>,
    ipc_bytes: &[u8],
    popmap: Option<&Popmap>,
    min_depth: u16,
    overhead: f64,
) -> PyResult<MarkerTableSource> {
    py.detach(|| MarkerTableSource::from_arrow_ipc(ipc_bytes, popmap, min_depth, overhead))
        .map_err(|e| PyrsxError::new_err(format!("MarkerTableSource: {e}")))
}

/// Read an output TSV produced by a low-level rsx command and return it
/// to Python as a native `pyarrow.Table`.
///
/// Core command outputs may begin with a single "#Number of markers : N"
/// metadata comment line followed by the real TSV header. We skip that
/// comment when it is present for a clean parse without any pandas dependency
/// inside the extension.
///
/// This is deliberately kept as a pure pyarrow Table (the Arrow interchange
/// format between Rust and Python). The *caller* (in the high-level Python
/// API) is expected to wrap it with `to_narwhals(table)`. The resulting
/// narwhals DataFrame is fully **backend agnostic** — its concrete backend
/// is pyarrow by default, but users can request pandas/polars/etc. on demand
/// via the normal narwhals conversion paths (`.to_pandas()`, `to_dataframe(backend=...)`,
/// etc.). This ensures there is never a "pandas fallback" or hard-coded
/// backend as an implementation detail when materializing command outputs.
///
/// See `_read_core_tsv` in `python/pyrsx/api/markers.py` for the matching
/// pure-Python helper used by the path-backed high-level `MarkerTable`
/// methods, and `_adapters.py` for the to/from narwhals conversions.
fn read_tsv_to_pyarrow_table(py: Python<'_>, path: &str) -> PyResult<Py<PyAny>> {
    use std::io::BufRead;

    let file = std::fs::File::open(path)
        .map_err(|e| PyrsxError::new_err(format!("read TSV header: {e}")))?;
    let mut reader = std::io::BufReader::new(file);
    let mut line = String::new();
    let mut skip_rows = 0usize;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| PyrsxError::new_err(format!("read TSV header: {e}")))?;
        if n == 0 || !line.starts_with('#') {
            break;
        }
        skip_rows += 1;
    }

    let pa_csv = py.import("pyarrow.csv")?;

    let read_opts_dict = pyo3::types::PyDict::new(py);
    read_opts_dict.set_item("skip_rows", skip_rows)?;
    read_opts_dict.set_item("use_threads", true)?;
    let read_opts = pa_csv
        .getattr("ReadOptions")?
        .call((), Some(&read_opts_dict))?;

    let parse_opts_dict = pyo3::types::PyDict::new(py);
    parse_opts_dict.set_item("delimiter", "\t")?;
    let parse_opts = pa_csv
        .getattr("ParseOptions")?
        .call((), Some(&parse_opts_dict))?;

    let read_dict = pyo3::types::PyDict::new(py);
    read_dict.set_item("read_options", read_opts)?;
    read_dict.set_item("parse_options", parse_opts)?;

    let table = pa_csv
        .getattr("read_csv")?
        .call((path,), Some(&read_dict))?;

    Ok(table.into())
}

/// Build a `pyarrow.Table` from RecordBatches via Arrow IPC. Pure RAM,
/// never touches disk.
fn batches_to_pyarrow_table(py: Python<'_>, batches: &[RecordBatch]) -> PyResult<Py<PyAny>> {
    if batches.is_empty() {
        let pyarrow = py.import("pyarrow")?;
        let empty = pyo3::types::PyDict::new(py);
        return Ok(pyarrow.call_method1("table", (empty,))?.into());
    }
    let bytes = batches_to_ipc_bytes(&batches.iter().collect::<Vec<_>>())?;
    ipc_bytes_to_pyarrow_table(py, &bytes)
}

fn batches_to_ipc_bytes(batches: &[&RecordBatch]) -> PyResult<Vec<u8>> {
    if batches.is_empty() {
        return Ok(Vec::new());
    }
    let mut buf = Vec::new();
    {
        let mut writer = arrow::ipc::writer::StreamWriter::try_new(&mut buf, &batches[0].schema())
            .map_err(|e| PyrsxError::new_err(format!("IPC writer: {e}")))?;
        for b in batches {
            writer
                .write(b)
                .map_err(|e| PyrsxError::new_err(format!("IPC write: {e}")))?;
        }
        writer
            .finish()
            .map_err(|e| PyrsxError::new_err(format!("IPC finish: {e}")))?;
    }
    Ok(buf)
}

fn ipc_bytes_to_pyarrow_table(py: Python<'_>, bytes: &[u8]) -> PyResult<Py<PyAny>> {
    let pyarrow = py.import("pyarrow")?;
    if bytes.is_empty() {
        let empty = pyo3::types::PyDict::new(py);
        return Ok(pyarrow.call_method1("table", (empty,))?.into());
    }
    let py_bytes = pyo3::types::PyBytes::new(py, bytes);
    let ipc = pyarrow.getattr("ipc")?;
    let reader = ipc.call_method1("RecordBatchStreamReader", (py_bytes,))?;
    Ok(reader.call_method0("read_all")?.into())
}

// --------------------------------------------------------------------------- //
// Arrow entry points keyed on a TSV path.
// --------------------------------------------------------------------------- //

#[pyfunction]
#[pyo3(signature = (table_path, popmap_path, min_depth=defaults::MIN_DEPTH, posterior_threshold=defaults::POSTERIOR_THRESHOLD, prior_probability=defaults::bayes::LINKAGE_PRIOR, linked_probability=defaults::bayes::LINKED_PREVALENCE, null_prevalence=defaults::bayes::NULL_PREVALENCE, group1_linked_weight=defaults::bayes::GROUP1_LINKED_WEIGHT, bf_group1_alpha=defaults::bayes::BETA_SHAPE, bf_group1_beta=defaults::bayes::BETA_SHAPE, bf_group2_alpha=defaults::bayes::BETA_SHAPE, bf_group2_beta=defaults::bayes::BETA_SHAPE, bf_null_alpha=defaults::bayes::BETA_SHAPE, bf_null_beta=defaults::bayes::BETA_SHAPE, group1="", group2="", signif_threshold=defaults::SIGNIF_THRESHOLD, bayes_factor_threshold=defaults::triage::BAYES_FACTOR_THRESHOLD, posterior_linked_family=defaults::bayes::PREVALENCE_FAMILY, posterior_linked_probability=None, posterior_linked_alpha=defaults::bayes::BETA_SHAPE, posterior_linked_beta=defaults::bayes::BETA_SHAPE, posterior_null_family=defaults::bayes::PREVALENCE_FAMILY, posterior_null_probability=None, posterior_null_alpha=defaults::bayes::BETA_SHAPE, posterior_null_beta=defaults::bayes::BETA_SHAPE), text_signature = r#"(table_path, popmap_path, min_depth=1, posterior_threshold=0.9, prior_probability=0.01, linked_probability=0.9, null_prevalence=0.5, group1_linked_weight=0.5, bf_group1_alpha=1.0, bf_group1_beta=1.0, bf_group2_alpha=1.0, bf_group2_beta=1.0, bf_null_alpha=1.0, bf_null_beta=1.0, group1="", group2="", signif_threshold=0.05, bayes_factor_threshold=10.0, posterior_linked_family="fixed", posterior_linked_probability=None, posterior_linked_alpha=1.0, posterior_linked_beta=1.0, posterior_null_family="fixed", posterior_null_probability=None, posterior_null_alpha=1.0, posterior_null_beta=1.0)"#)]
#[allow(clippy::too_many_arguments)]
fn triage_to_arrow(
    py: Python<'_>,
    table_path: &str,
    popmap_path: &str,
    min_depth: u16,
    posterior_threshold: f64,
    prior_probability: f64,
    linked_probability: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1_alpha: f64,
    bf_group1_beta: f64,
    bf_group2_alpha: f64,
    bf_group2_beta: f64,
    bf_null_alpha: f64,
    bf_null_beta: f64,
    group1: &str,
    group2: &str,
    signif_threshold: f32,
    bayes_factor_threshold: f64,
    posterior_linked_family: &str,
    posterior_linked_probability: Option<f64>,
    posterior_linked_alpha: f64,
    posterior_linked_beta: f64,
    posterior_null_family: &str,
    posterior_null_probability: Option<f64>,
    posterior_null_alpha: f64,
    posterior_null_beta: f64,
) -> PyResult<Py<PyAny>> {
    let params = rsx_core::commands::triage::TriageParams {
        markers_table_path: table_path.to_string(),
        popmap_file_path: popmap_path.to_string(),
        output_file_path: String::new(),
        min_depth,
        signif_threshold,
        posterior_threshold,
        bayes_factor_threshold,
        bayes_model: directional_model(DirectionalModelArgs {
            linkage_prior: prior_probability,
            linked_prevalence: linked_probability,
            null_prevalence,
            group1_linked_weight,
            bf_group1: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group1_alpha,
                beta: bf_group1_beta,
            },
            bf_group2: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group2_alpha,
                beta: bf_group2_beta,
            },
            bf_null: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_null_alpha,
                beta: bf_null_beta,
            },
            posterior_linked: PrevalenceArgs {
                family: posterior_linked_family,
                probability: posterior_linked_probability.unwrap_or(linked_probability),
                alpha: posterior_linked_alpha,
                beta: posterior_linked_beta,
            },
            posterior_null: PrevalenceArgs {
                family: posterior_null_family,
                probability: posterior_null_probability.unwrap_or(null_prevalence),
                alpha: posterior_null_alpha,
                beta: posterior_null_beta,
            },
        })?,
        group1: group1.to_string(),
        group2: group2.to_string(),
        backend: rsx_core::compute_backend::PValueBackend::Cpu,
    };
    let batches = rsx_core::commands::triage::run_to_arrow(&params)
        .map_err(|e| PyrsxError::new_err(e.to_string()))?;
    batches_to_pyarrow_table(py, &batches)
}

#[pyfunction]
#[pyo3(signature = (table_path, min_depth=defaults::MIN_DEPTH, n_components=None), text_signature = "(table_path, min_depth=1, n_components=None)")]
fn pca_to_arrow(
    py: Python<'_>,
    table_path: &str,
    min_depth: u16,
    n_components: Option<usize>,
) -> PyResult<Py<PyAny>> {
    let params = rsx_core::commands::pca::PcaParams {
        markers_table_path: table_path.to_string(),
        output_dir: String::new(),
        min_depth,
        n_components,
        backend: rsx_core::compute_backend::PValueBackend::Cpu,
    };
    let res = rsx_core::commands::pca::run_to_arrow(&params)
        .map_err(|e| PyrsxError::new_err(e.to_string()))?;

    let eigenvalues = batches_to_pyarrow_table(py, &[res.eigenvalues])?;
    let loadings = batches_to_pyarrow_table(py, &[res.loadings])?;

    let dict = pyo3::types::PyDict::new(py);
    dict.set_item("eigenvalues", eigenvalues)?;
    dict.set_item("loadings", loadings)?;
    dict.set_item("n_markers", res.n_markers)?;
    dict.set_item("n_individuals", res.n_individuals)?;
    dict.set_item("n_components", res.n_components)?;
    dict.set_item("total_variance", res.total_variance)?;
    Ok(dict.into())
}

// --------------------------------------------------------------------------- //
// from-Arrow entry points (Arrow IPC bytes in → Arrow Table / pyarrow out).
// All of these route the markers payload through MarkerTableSource so the
// command runs against either in-memory RecordBatches or a Parquet spill,
// never through a hidden markers TSV.
// --------------------------------------------------------------------------- //

/// Command-specific working-set multiplier for the spill heuristic.
mod cmd_overhead {
    /// freq is a single streaming pass with no per-marker accumulators.
    pub const FREQ: f64 = 1.3;
    /// depth keeps per-individual buffers; default mode is in-memory.
    pub const DEPTH: f64 = 1.8;
    /// distrib accumulates a 2D group table.
    pub const DISTRIB: f64 = 1.5;
    /// signif may keep full p-value vectors for FDR; widen the prediction.
    pub const SIGNIF: f64 = 2.0;
    /// triage builds Arrow output rows in addition to streaming work.
    pub const TRIAGE: f64 = 2.0;
    /// pca holds the full Gram matrix + intermediate Mean vector.
    pub const PCA: f64 = 1.5;
}

#[pyfunction]
#[pyo3(signature = (markers_ipc, popmap_ipc, min_depth=defaults::MIN_DEPTH, posterior_threshold=defaults::POSTERIOR_THRESHOLD, prior_probability=defaults::bayes::LINKAGE_PRIOR, linked_probability=defaults::bayes::LINKED_PREVALENCE, null_prevalence=defaults::bayes::NULL_PREVALENCE, group1_linked_weight=defaults::bayes::GROUP1_LINKED_WEIGHT, bf_group1_alpha=defaults::bayes::BETA_SHAPE, bf_group1_beta=defaults::bayes::BETA_SHAPE, bf_group2_alpha=defaults::bayes::BETA_SHAPE, bf_group2_beta=defaults::bayes::BETA_SHAPE, bf_null_alpha=defaults::bayes::BETA_SHAPE, bf_null_beta=defaults::bayes::BETA_SHAPE, group1="", group2="", signif_threshold=defaults::SIGNIF_THRESHOLD, bayes_factor_threshold=defaults::triage::BAYES_FACTOR_THRESHOLD, posterior_linked_family=defaults::bayes::PREVALENCE_FAMILY, posterior_linked_probability=None, posterior_linked_alpha=defaults::bayes::BETA_SHAPE, posterior_linked_beta=defaults::bayes::BETA_SHAPE, posterior_null_family=defaults::bayes::PREVALENCE_FAMILY, posterior_null_probability=None, posterior_null_alpha=defaults::bayes::BETA_SHAPE, posterior_null_beta=defaults::bayes::BETA_SHAPE), text_signature = r#"(markers_ipc, popmap_ipc, min_depth=1, posterior_threshold=0.9, prior_probability=0.01, linked_probability=0.9, null_prevalence=0.5, group1_linked_weight=0.5, bf_group1_alpha=1.0, bf_group1_beta=1.0, bf_group2_alpha=1.0, bf_group2_beta=1.0, bf_null_alpha=1.0, bf_null_beta=1.0, group1="", group2="", signif_threshold=0.05, bayes_factor_threshold=10.0, posterior_linked_family="fixed", posterior_linked_probability=None, posterior_linked_alpha=1.0, posterior_linked_beta=1.0, posterior_null_family="fixed", posterior_null_probability=None, posterior_null_alpha=1.0, posterior_null_beta=1.0)"#)]
#[allow(clippy::too_many_arguments)]
fn triage_to_arrow_from_arrow(
    py: Python<'_>,
    markers_ipc: &[u8],
    popmap_ipc: &[u8],
    min_depth: u16,
    posterior_threshold: f64,
    prior_probability: f64,
    linked_probability: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1_alpha: f64,
    bf_group1_beta: f64,
    bf_group2_alpha: f64,
    bf_group2_beta: f64,
    bf_null_alpha: f64,
    bf_null_beta: f64,
    group1: &str,
    group2: &str,
    signif_threshold: f32,
    bayes_factor_threshold: f64,
    posterior_linked_family: &str,
    posterior_linked_probability: Option<f64>,
    posterior_linked_alpha: f64,
    posterior_linked_beta: f64,
    posterior_null_family: &str,
    posterior_null_probability: Option<f64>,
    posterior_null_alpha: f64,
    posterior_null_beta: f64,
) -> PyResult<Py<PyAny>> {
    let popmap = py.detach(|| popmap_from_ipc(popmap_ipc))?;
    let source = markers_from_ipc(
        py,
        markers_ipc,
        Some(&popmap),
        min_depth,
        cmd_overhead::TRIAGE,
    )?;

    let params = rsx_core::commands::triage::TriageParams {
        markers_table_path: String::new(),
        popmap_file_path: String::new(),
        output_file_path: String::new(),
        min_depth,
        signif_threshold,
        posterior_threshold,
        bayes_factor_threshold,
        bayes_model: directional_model(DirectionalModelArgs {
            linkage_prior: prior_probability,
            linked_prevalence: linked_probability,
            null_prevalence,
            group1_linked_weight,
            bf_group1: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group1_alpha,
                beta: bf_group1_beta,
            },
            bf_group2: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group2_alpha,
                beta: bf_group2_beta,
            },
            bf_null: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_null_alpha,
                beta: bf_null_beta,
            },
            posterior_linked: PrevalenceArgs {
                family: posterior_linked_family,
                probability: posterior_linked_probability.unwrap_or(linked_probability),
                alpha: posterior_linked_alpha,
                beta: posterior_linked_beta,
            },
            posterior_null: PrevalenceArgs {
                family: posterior_null_family,
                probability: posterior_null_probability.unwrap_or(null_prevalence),
                alpha: posterior_null_alpha,
                beta: posterior_null_beta,
            },
        })?,
        group1: group1.to_string(),
        group2: group2.to_string(),
        backend: rsx_core::compute_backend::PValueBackend::Cpu,
    };

    let batches = py.detach(|| {
        rsx_core::commands::triage::run_to_arrow_with_source(&source, &popmap, &params)
            .map_err(|e| PyrsxError::new_err(e.to_string()))
    })?;
    batches_to_pyarrow_table(py, &batches)
}

#[pyfunction]
#[pyo3(signature = (markers_ipc, min_depth=defaults::MIN_DEPTH, n_components=None), text_signature = "(markers_ipc, min_depth=1, n_components=None)")]
fn pca_to_arrow_from_arrow(
    py: Python<'_>,
    markers_ipc: &[u8],
    min_depth: u16,
    n_components: Option<usize>,
) -> PyResult<Py<PyAny>> {
    let source = markers_from_ipc(py, markers_ipc, None, min_depth, cmd_overhead::PCA)?;

    let params = rsx_core::commands::pca::PcaParams {
        markers_table_path: String::new(),
        output_dir: String::new(),
        min_depth,
        n_components,
        backend: rsx_core::compute_backend::PValueBackend::Cpu,
    };
    let res = py.detach(|| {
        rsx_core::commands::pca::run_to_arrow_with_source(&source, &params)
            .map_err(|e| PyrsxError::new_err(e.to_string()))
    })?;

    let eigenvalues = batches_to_pyarrow_table(py, &[res.eigenvalues])?;
    let loadings = batches_to_pyarrow_table(py, &[res.loadings])?;

    let dict = pyo3::types::PyDict::new(py);
    dict.set_item("eigenvalues", eigenvalues)?;
    dict.set_item("loadings", loadings)?;
    dict.set_item("n_markers", res.n_markers)?;
    dict.set_item("n_individuals", res.n_individuals)?;
    dict.set_item("n_components", res.n_components)?;
    dict.set_item("total_variance", res.total_variance)?;
    Ok(dict.into())
}

/// Low-level: run freq on an Arrow IPC markers payload and return a
/// pyarrow.Table.
///
/// The table is produced by writing a temp TSV from the core (via
/// run_with_source) and reading it back with the pure-pyarrow
/// `read_tsv_to_pyarrow_table`. The high-level API (and direct callers)
/// are expected to immediately do `to_narwhals(...)` on the result so the
/// user sees a backend-agnostic narwhals DataFrame (see Python-side
/// `_read_core_tsv` and adapters for the symmetric path used by
/// path-backed `MarkerTable`).
#[pyfunction]
#[pyo3(signature = (markers_ipc, min_depth=defaults::MIN_DEPTH), text_signature = "(markers_ipc, min_depth=1)")]
fn freq_from_arrow(py: Python<'_>, markers_ipc: &[u8], min_depth: u16) -> PyResult<Py<PyAny>> {
    let source = markers_from_ipc(py, markers_ipc, None, min_depth, cmd_overhead::FREQ)?;

    let out =
        NamedTempFile::new().map_err(|e| PyrsxError::new_err(format!("freq output temp: {e}")))?;
    let out_path = out.path().to_string_lossy().to_string();

    let params = rsx_core::commands::freq::FreqParams {
        markers_table_path: String::new(),
        output_file_path: out_path.clone(),
        min_depth,
    };

    py.detach(|| {
        rsx_core::commands::freq::run_with_source(&source, &params)
            .map_err(|e| PyrsxError::new_err(e.to_string()))
    })?;

    read_tsv_to_pyarrow_table(py, &out_path)
}

/// Low-level: run depth on Arrow IPC payloads (markers + popmap) and
/// return a pyarrow.Table.
///
/// See `freq_from_arrow` for the general pattern and narwhals
/// backend-agnostic consumption story.
#[pyfunction]
#[pyo3(signature = (markers_ipc, popmap_ipc, min_frequency=defaults::depth::MIN_FREQUENCY), text_signature = "(markers_ipc, popmap_ipc, min_frequency=0.75)")]
fn depth_from_arrow(
    py: Python<'_>,
    markers_ipc: &[u8],
    popmap_ipc: &[u8],
    min_frequency: f32,
) -> PyResult<Py<PyAny>> {
    let popmap = py.detach(|| popmap_from_ipc(popmap_ipc))?;
    // depth reads `individual_depths`; min_depth=1 matches the file-based
    // behaviour where the parser stores raw depths and the command does
    // its own thresholding via `min_frequency`.
    let source = markers_from_ipc(py, markers_ipc, Some(&popmap), 1, cmd_overhead::DEPTH)?;

    let out =
        NamedTempFile::new().map_err(|e| PyrsxError::new_err(format!("depth output temp: {e}")))?;
    let out_path = out.path().to_string_lossy().to_string();

    let params = rsx_core::commands::depth::DepthParams {
        markers_table_path: String::new(),
        popmap_file_path: String::new(),
        output_file_path: out_path.clone(),
        min_frequency,
        // External-sort streaming mode would write LZ4 sort chunks to a temp
        // dir; the in-memory path is fine since the source already fit in
        // RAM (or is paged via Parquet, which is roughly the same cost).
        streaming: false,
    };
    py.detach(|| {
        rsx_core::commands::depth::run_with_source(&source, &popmap, &params)
            .map_err(|e| PyrsxError::new_err(e.to_string()))
    })?;

    read_tsv_to_pyarrow_table(py, &out_path)
}

#[pyfunction]
#[pyo3(signature = (markers_ipc, popmap_ipc, min_depth=defaults::MIN_DEPTH, signif_threshold=defaults::SIGNIF_THRESHOLD, group1="", group2="", correction=defaults::CORRECTION.as_str(), test=defaults::TEST_METHOD.as_str(), bayes=false, prior_probability=defaults::bayes::LINKAGE_PRIOR, linked_probability=defaults::bayes::LINKED_PREVALENCE, null_prevalence=defaults::bayes::NULL_PREVALENCE, group1_linked_weight=defaults::bayes::GROUP1_LINKED_WEIGHT, bf_group1_alpha=defaults::bayes::BETA_SHAPE, bf_group1_beta=defaults::bayes::BETA_SHAPE, bf_group2_alpha=defaults::bayes::BETA_SHAPE, bf_group2_beta=defaults::bayes::BETA_SHAPE, bf_null_alpha=defaults::bayes::BETA_SHAPE, bf_null_beta=defaults::bayes::BETA_SHAPE, posterior_linked_family=defaults::bayes::PREVALENCE_FAMILY, posterior_linked_probability=None, posterior_linked_alpha=defaults::bayes::BETA_SHAPE, posterior_linked_beta=defaults::bayes::BETA_SHAPE, posterior_null_family=defaults::bayes::PREVALENCE_FAMILY, posterior_null_probability=None, posterior_null_alpha=defaults::bayes::BETA_SHAPE, posterior_null_beta=defaults::bayes::BETA_SHAPE), text_signature = r#"(markers_ipc, popmap_ipc, min_depth=1, signif_threshold=0.05, group1="", group2="", correction="bonferroni", test="chisq", bayes=False, prior_probability=0.01, linked_probability=0.9, null_prevalence=0.5, group1_linked_weight=0.5, bf_group1_alpha=1.0, bf_group1_beta=1.0, bf_group2_alpha=1.0, bf_group2_beta=1.0, bf_null_alpha=1.0, bf_null_beta=1.0, posterior_linked_family="fixed", posterior_linked_probability=None, posterior_linked_alpha=1.0, posterior_linked_beta=1.0, posterior_null_family="fixed", posterior_null_probability=None, posterior_null_alpha=1.0, posterior_null_beta=1.0)"#)]
#[allow(clippy::too_many_arguments)]
fn distrib_from_arrow(
    py: Python<'_>,
    markers_ipc: &[u8],
    popmap_ipc: &[u8],
    min_depth: u16,
    signif_threshold: f32,
    group1: &str,
    group2: &str,
    correction: &str,
    test: &str,
    bayes: bool,
    prior_probability: f64,
    linked_probability: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1_alpha: f64,
    bf_group1_beta: f64,
    bf_group2_alpha: f64,
    bf_group2_beta: f64,
    bf_null_alpha: f64,
    bf_null_beta: f64,
    posterior_linked_family: &str,
    posterior_linked_probability: Option<f64>,
    posterior_linked_alpha: f64,
    posterior_linked_beta: f64,
    posterior_null_family: &str,
    posterior_null_probability: Option<f64>,
    posterior_null_alpha: f64,
    posterior_null_beta: f64,
) -> PyResult<Py<PyAny>> {
    let popmap = py.detach(|| popmap_from_ipc(popmap_ipc))?;
    let source = markers_from_ipc(
        py,
        markers_ipc,
        Some(&popmap),
        min_depth,
        cmd_overhead::DISTRIB,
    )?;

    let out = NamedTempFile::new()
        .map_err(|e| PyrsxError::new_err(format!("distrib output temp: {e}")))?;
    let out_path = out.path().to_string_lossy().to_string();

    let corr = rsx_core::test_method::CorrectionMethod::parse_str(correction)
        .map_err(PyrsxError::new_err)?;
    let tm = rsx_core::test_method::TestMethod::parse_str(test).map_err(PyrsxError::new_err)?;

    let params = rsx_core::commands::distrib::DistribParams {
        markers_table_path: String::new(),
        popmap_file_path: String::new(),
        output_file_path: out_path.clone(),
        min_depth,
        signif_threshold,
        correction: corr,
        test_method: tm,
        output_bayes: bayes,
        bayes_model: directional_model(DirectionalModelArgs {
            linkage_prior: prior_probability,
            linked_prevalence: linked_probability,
            null_prevalence,
            group1_linked_weight,
            bf_group1: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group1_alpha,
                beta: bf_group1_beta,
            },
            bf_group2: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group2_alpha,
                beta: bf_group2_beta,
            },
            bf_null: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_null_alpha,
                beta: bf_null_beta,
            },
            posterior_linked: PrevalenceArgs {
                family: posterior_linked_family,
                probability: posterior_linked_probability.unwrap_or(linked_probability),
                alpha: posterior_linked_alpha,
                beta: posterior_linked_beta,
            },
            posterior_null: PrevalenceArgs {
                family: posterior_null_family,
                probability: posterior_null_probability.unwrap_or(null_prevalence),
                alpha: posterior_null_alpha,
                beta: posterior_null_beta,
            },
        })?,
        group1: group1.to_string(),
        group2: group2.to_string(),
    };
    py.detach(|| {
        rsx_core::commands::distrib::run_with_source(&source, &popmap, &params)
            .map_err(|e| PyrsxError::new_err(e.to_string()))
    })?;

    read_tsv_to_pyarrow_table(py, &out_path)
}

#[pyfunction]
#[pyo3(signature = (markers_ipc, popmap_ipc, min_depth=defaults::MIN_DEPTH, signif_threshold=defaults::SIGNIF_THRESHOLD, group1="", group2="", correction=defaults::CORRECTION.as_str(), test=defaults::TEST_METHOD.as_str(), output_fasta=false, bayes=false, prior_probability=defaults::bayes::LINKAGE_PRIOR, linked_probability=defaults::bayes::LINKED_PREVALENCE, null_prevalence=defaults::bayes::NULL_PREVALENCE, group1_linked_weight=defaults::bayes::GROUP1_LINKED_WEIGHT, bf_group1_alpha=defaults::bayes::BETA_SHAPE, bf_group1_beta=defaults::bayes::BETA_SHAPE, bf_group2_alpha=defaults::bayes::BETA_SHAPE, bf_group2_beta=defaults::bayes::BETA_SHAPE, bf_null_alpha=defaults::bayes::BETA_SHAPE, bf_null_beta=defaults::bayes::BETA_SHAPE, posterior_linked_family=defaults::bayes::PREVALENCE_FAMILY, posterior_linked_probability=None, posterior_linked_alpha=defaults::bayes::BETA_SHAPE, posterior_linked_beta=defaults::bayes::BETA_SHAPE, posterior_null_family=defaults::bayes::PREVALENCE_FAMILY, posterior_null_probability=None, posterior_null_alpha=defaults::bayes::BETA_SHAPE, posterior_null_beta=defaults::bayes::BETA_SHAPE), text_signature = r#"(markers_ipc, popmap_ipc, min_depth=1, signif_threshold=0.05, group1="", group2="", correction="bonferroni", test="chisq", output_fasta=False, bayes=False, prior_probability=0.01, linked_probability=0.9, null_prevalence=0.5, group1_linked_weight=0.5, bf_group1_alpha=1.0, bf_group1_beta=1.0, bf_group2_alpha=1.0, bf_group2_beta=1.0, bf_null_alpha=1.0, bf_null_beta=1.0, posterior_linked_family="fixed", posterior_linked_probability=None, posterior_linked_alpha=1.0, posterior_linked_beta=1.0, posterior_null_family="fixed", posterior_null_probability=None, posterior_null_alpha=1.0, posterior_null_beta=1.0)"#)]
#[allow(clippy::too_many_arguments)]
fn signif_from_arrow(
    py: Python<'_>,
    markers_ipc: &[u8],
    popmap_ipc: &[u8],
    min_depth: u16,
    signif_threshold: f32,
    group1: &str,
    group2: &str,
    correction: &str,
    test: &str,
    output_fasta: bool,
    bayes: bool,
    prior_probability: f64,
    linked_probability: f64,
    null_prevalence: f64,
    group1_linked_weight: f64,
    bf_group1_alpha: f64,
    bf_group1_beta: f64,
    bf_group2_alpha: f64,
    bf_group2_beta: f64,
    bf_null_alpha: f64,
    bf_null_beta: f64,
    posterior_linked_family: &str,
    posterior_linked_probability: Option<f64>,
    posterior_linked_alpha: f64,
    posterior_linked_beta: f64,
    posterior_null_family: &str,
    posterior_null_probability: Option<f64>,
    posterior_null_alpha: f64,
    posterior_null_beta: f64,
) -> PyResult<Py<PyAny>> {
    if output_fasta {
        return Err(PyrsxError::new_err(
            "Use pyrsx.signif with an output file to write FASTA",
        ));
    }
    let popmap = py.detach(|| popmap_from_ipc(popmap_ipc))?;
    let source = markers_from_ipc(
        py,
        markers_ipc,
        Some(&popmap),
        min_depth,
        cmd_overhead::SIGNIF,
    )?;

    let out = NamedTempFile::new()
        .map_err(|e| PyrsxError::new_err(format!("signif output temp: {e}")))?;
    let out_path = out.path().to_string_lossy().to_string();

    let corr = rsx_core::test_method::CorrectionMethod::parse_str(correction)
        .map_err(PyrsxError::new_err)?;
    let tm = rsx_core::test_method::TestMethod::parse_str(test).map_err(PyrsxError::new_err)?;

    let params = rsx_core::commands::signif::SignifParams {
        markers_table_path: String::new(),
        popmap_file_path: String::new(),
        output_file_path: out_path.clone(),
        min_depth,
        signif_threshold,
        correction: corr,
        test_method: tm,
        output_fasta,
        output_bayes: bayes,
        bayes_model: directional_model(DirectionalModelArgs {
            linkage_prior: prior_probability,
            linked_prevalence: linked_probability,
            null_prevalence,
            group1_linked_weight,
            bf_group1: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group1_alpha,
                beta: bf_group1_beta,
            },
            bf_group2: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_group2_alpha,
                beta: bf_group2_beta,
            },
            bf_null: rsx_core::bayes_profile::BetaPriorProfile {
                alpha: bf_null_alpha,
                beta: bf_null_beta,
            },
            posterior_linked: PrevalenceArgs {
                family: posterior_linked_family,
                probability: posterior_linked_probability.unwrap_or(linked_probability),
                alpha: posterior_linked_alpha,
                beta: posterior_linked_beta,
            },
            posterior_null: PrevalenceArgs {
                family: posterior_null_family,
                probability: posterior_null_probability.unwrap_or(null_prevalence),
                alpha: posterior_null_alpha,
                beta: posterior_null_beta,
            },
        })?,
        group1: group1.to_string(),
        group2: group2.to_string(),
    };
    py.detach(|| {
        rsx_core::commands::signif::run_with_source(&source, &popmap, &params)
            .map_err(|e| PyrsxError::new_err(e.to_string()))
    })?;

    read_tsv_to_pyarrow_table(py, &out_path)
}

// --------------------------------------------------------------------------- //
// PyO3 module registration
// --------------------------------------------------------------------------- //

// The bindings are not tested without the GIL, so a free-threaded interpreter turns it on.
#[pymodule(gil_used = true)]
fn pyrsx(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(process, m)?)?;
    m.add_function(wrap_pyfunction!(distrib, m)?)?;
    m.add_function(wrap_pyfunction!(signif, m)?)?;
    m.add_function(wrap_pyfunction!(triage, m)?)?;
    m.add_function(wrap_pyfunction!(freq, m)?)?;
    m.add_function(wrap_pyfunction!(depth, m)?)?;
    m.add_function(wrap_pyfunction!(merge, m)?)?;
    m.add_function(wrap_pyfunction!(pca, m)?)?;

    m.add_function(wrap_pyfunction!(triage_to_arrow, m)?)?;
    m.add_function(wrap_pyfunction!(pca_to_arrow, m)?)?;
    m.add_function(wrap_pyfunction!(triage_to_arrow_from_arrow, m)?)?;
    m.add_function(wrap_pyfunction!(pca_to_arrow_from_arrow, m)?)?;
    m.add_function(wrap_pyfunction!(freq_from_arrow, m)?)?;
    m.add_function(wrap_pyfunction!(depth_from_arrow, m)?)?;
    m.add_function(wrap_pyfunction!(distrib_from_arrow, m)?)?;
    m.add_function(wrap_pyfunction!(signif_from_arrow, m)?)?;

    // Custom exception for idiomatic error handling in Python
    m.add("PyrsxError", m.py().get_type::<PyrsxError>())?;

    Ok(())
}
