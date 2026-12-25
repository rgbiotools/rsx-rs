# rsxr (development version)

### Fixed
- `rsx_triage()` has `min_depth = 1L` instead of `10L`, and `rsx_depth()` has
  `min_frequency = 0.75` instead of `0.5`. These are the defaults of the command
  line, so both ways give the same result.

# rsxr 0.2.0

### Added
- High-level `pca_markers()` verb for `marker_table` objects, returning
  `eigenvalues`, `loadings`, and `summary` (including broken-stick significant
  PC diagnostics from `rsx pca`).
- End-to-end `testthat` tests exercising real marker-table workflows
  (`frequencies()`, `depth()`, `distrib()`, `signif_markers()` with FDR and
  Bayesian output, `triage()`, and `pca_markers()`).
- CRAN offline vendoring option (`RSXR_VENDOR_STAGED=1 tools/vendor.sh`) that
  vendors all crates.io dependencies against the staged `rsxcore` tree.

### Changed
- Upgraded embedded `rsxcore` engine to `0.3.1` with:
  - Single-pass parallel `O(n_individuals)` exact two-tier `u16` histogram
    median in `depth` (zero temp files, exact mathematical median).
  - Bounded-memory `O(n_individuals^2)` exact weighted Benjamini-Hochberg FDR
    and precomputed contingency lattices in `signif` and `triage`.
  - Sparse-adaptive parallel exact `u64` PCA Gram contraction with broken-stick
    dimensionality diagnostics.
  - Exact slice arithmetic (`ozaki_exact`) and Ozaki Scheme II Gram kernels
    with Lean 4, Sollya, SymPy, and TLA+ verification artifacts.
  - Correctness audit hardening (strict numeric depth parsing, `u32` overflow
    guards, duplicate sample rejection, wired `output_bayes` on `subset`/`map`).
- Updated CRAN metadata (`DESCRIPTION`, `codemeta.json`, `CITATION.cff`,
  `inst/CITATION`, `README.md`, vignette) for the published *BMC Bioinformatics*
  (2026) paper (`doi:10.1186/s12859-026-06628-4`) and MSRV `1.88.0`.

# rsxr 0.1.0

### Added
- Raw C bindings to the rsx C API (no subprocess): `rsx_process()`,
  `rsx_freq()`, `rsx_distrib()`, `rsx_signif()`, `rsx_triage()`, `rsx_depth()`,
  `rsx_merge()`, `rsx_pca()`, and `rsx_version()`.
- Ergonomic `marker_table()` workflow returning tibbles, with the verbs
  `triage()`, `signif_markers()`, `distrib()`, `depth()`, and `frequencies()`.
- `configure` + `Makevars` that build the rsxcore static library with cargo
  and link it into the package.
