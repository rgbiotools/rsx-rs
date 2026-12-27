# Changelog

## rsxr (development version)

#### Changed

- The package needs Rust 1.89 or newer to build (1.88 before), because
  the numerics of the engine come from `rgsafemath-core`.

#### Fixed

- [`rsx_triage()`](https://rsx.rgoswami.me/reference/rsx_triage.md) has
  `min_depth = 1L` instead of `10L`, and
  [`rsx_depth()`](https://rsx.rgoswami.me/reference/rsx_depth.md) has
  `min_frequency = 0.75` instead of `0.5`.
- [`rsx_triage()`](https://rsx.rgoswami.me/reference/rsx_triage.md)
  compares the two groups of the population map in the order in which
  the map has them. It compared `"M"` with `"F"`, so a map with other
  names gave an error, and a map with a female in the first line gave
  the columns of the groups and the sign of `Bias` the other way round
  from `rsx triage`. Name the groups (`group1 = "M", group2 = "F"`) to
  choose the order.
- With these defaults a call without options gives the result of the
  command line.
- `group1` or `group2` alone is enough when the population map has two
  groups. The name was ignored when the other one was missing.

## rsxr 0.2.0

#### Added

- High-level
  [`pca_markers()`](https://rsx.rgoswami.me/reference/pca_markers.md)
  verb for `marker_table` objects, returning `eigenvalues`, `loadings`,
  and `summary` (including broken-stick significant PC diagnostics from
  `rsx pca`).
- End-to-end `testthat` tests exercising real marker-table workflows
  ([`frequencies()`](https://rsx.rgoswami.me/reference/frequencies.md),
  [`depth()`](https://rsx.rgoswami.me/reference/depth.md),
  [`distrib()`](https://rsx.rgoswami.me/reference/distrib.md),
  [`signif_markers()`](https://rsx.rgoswami.me/reference/signif_markers.md)
  with FDR and Bayesian output,
  [`triage()`](https://rsx.rgoswami.me/reference/triage.md), and
  [`pca_markers()`](https://rsx.rgoswami.me/reference/pca_markers.md)).
- CRAN offline vendoring option (`RSXR_VENDOR_STAGED=1 tools/vendor.sh`)
  that vendors all crates.io dependencies against the staged `rsxcore`
  tree.

#### Changed

- Upgraded embedded `rsxcore` engine to `0.3.1` with:
  - Single-pass parallel `O(n_individuals)` exact two-tier `u16`
    histogram median in `depth` (zero temp files, exact mathematical
    median).
  - Bounded-memory `O(n_individuals^2)` exact weighted
    Benjamini-Hochberg FDR and precomputed contingency lattices in
    `signif` and `triage`.
  - Sparse-adaptive parallel exact `u64` PCA Gram contraction with
    broken-stick dimensionality diagnostics.
  - Exact slice arithmetic (`ozaki_exact`) and Ozaki Scheme II Gram
    kernels with Lean 4, Sollya, SymPy, and TLA+ verification artifacts.
  - Correctness audit hardening (strict numeric depth parsing, `u32`
    overflow guards, duplicate sample rejection, wired `output_bayes` on
    `subset`/`map`).
- Updated CRAN metadata (`DESCRIPTION`, `codemeta.json`, `CITATION.cff`,
  `inst/CITATION`, `README.md`, vignette) for the published *BMC
  Bioinformatics*
  2026. paper (`doi:10.1186/s12859-026-06628-4`) and MSRV `1.88.0`.

## rsxr 0.1.0

#### Added

- Raw C bindings to the rsx C API (no subprocess):
  [`rsx_process()`](https://rsx.rgoswami.me/reference/rsx_process.md),
  [`rsx_freq()`](https://rsx.rgoswami.me/reference/rsx_freq.md),
  [`rsx_distrib()`](https://rsx.rgoswami.me/reference/rsx_distrib.md),
  [`rsx_signif()`](https://rsx.rgoswami.me/reference/rsx_signif.md),
  [`rsx_triage()`](https://rsx.rgoswami.me/reference/rsx_triage.md),
  [`rsx_depth()`](https://rsx.rgoswami.me/reference/rsx_depth.md),
  [`rsx_merge()`](https://rsx.rgoswami.me/reference/rsx_merge.md),
  [`rsx_pca()`](https://rsx.rgoswami.me/reference/rsx_pca.md), and
  [`rsx_version()`](https://rsx.rgoswami.me/reference/rsx_version.md).
- Ergonomic
  [`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
  workflow returning tibbles, with the verbs
  [`triage()`](https://rsx.rgoswami.me/reference/triage.md),
  [`signif_markers()`](https://rsx.rgoswami.me/reference/signif_markers.md),
  [`distrib()`](https://rsx.rgoswami.me/reference/distrib.md),
  [`depth()`](https://rsx.rgoswami.me/reference/depth.md), and
  [`frequencies()`](https://rsx.rgoswami.me/reference/frequencies.md).
- `configure` + `Makevars` that build the rsxcore static library with
  cargo and link it into the package.
