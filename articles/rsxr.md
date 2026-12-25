# Introduction to rsxr

## Statement of need

RAD-seq sex-determination analyses need marker depth tables, group
contrasts, and significance or Bayesian triage. The
[rsx](https://github.com/rgbiotools/rsx-rs) engine implements those
steps as streaming, bounded-memory commands with a stable C API.
**rsxr** binds that C API directly from R (no subprocess), so pipelines
can call
[`rsx_process()`](https://rsx.rgoswami.me/reference/rsx_process.md),
[`rsx_freq()`](https://rsx.rgoswami.me/reference/rsx_freq.md),
[`rsx_distrib()`](https://rsx.rgoswami.me/reference/rsx_distrib.md),
[`rsx_signif()`](https://rsx.rgoswami.me/reference/rsx_signif.md),
[`rsx_triage()`](https://rsx.rgoswami.me/reference/rsx_triage.md),
[`rsx_depth()`](https://rsx.rgoswami.me/reference/rsx_depth.md),
[`rsx_merge()`](https://rsx.rgoswami.me/reference/rsx_merge.md), and
[`rsx_pca()`](https://rsx.rgoswami.me/reference/rsx_pca.md) without
leaving R, and consume results as tibbles via
[`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md).

Target users are R-first bioinformaticians who already work with popmaps
and marker TSVs (including outputs compatible with the classic RADSex
workflow) and want an in-process R entry point to the Rust
implementation.

## Installation

rsxr lives in the `rsx-r/` subdirectory of the rsx-rs monorepo and
requires a Rust toolchain (`cargo`, `rustc`; see <https://rustup.rs>)
plus the `rsxcore` sources as a sibling of the package directory
(default in a full clone).

``` r

# pak (recommended)
pak::pak("rgbiotools/rsx-rs/rsx-r")

# remotes
remotes::install_github("rgbiotools/rsx-rs", subdir = "rsx-r")
```

From a local clone of the monorepo:

``` bash
cd rsx-r
R CMD INSTALL .
# or: pixi run install
```

Set `RSX_CORE_DIR` if `rsxcore` is not at `../rsxcore` relative to the
package.

## Low-level API

Each function mirrors one rsx CLI command and returns the output path
invisibly:

``` r

library(rsxr)

rsx_version()

# After demultiplexed FASTQ files exist under reads/:
rsx_process("reads/", "markers.tsv", threads = 8L, min_depth = 5L)
rsx_freq("markers.tsv", "freq.tsv", min_depth = 5L)
rsx_signif(
  "markers.tsv", "popmap.tsv", "signif.tsv",
  test = "fisher", correction = "fdr", bayes = TRUE
)
rsx_triage("markers.tsv", "popmap.tsv", "triage.tsv", min_depth = 10L)
```

## High-level `marker_table()` workflow

[`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
holds a path (or writes a data frame to a temp TSV). Verbs run the
corresponding command into a temporary file and return a tibble (or a
list of tibbles for
[`pca_markers()`](https://rsx.rgoswami.me/reference/pca_markers.md)):

``` r

mt <- marker_table("markers.tsv")

triaged <- triage(mt, popmap = "popmap.tsv", min_depth = 10L)
sig     <- signif_markers(
  mt, popmap = "popmap.tsv", test = "fisher", correction = "fdr"
)
dist    <- distrib(mt, popmap = "popmap.tsv", group1 = "M", group2 = "F")
freqs   <- frequencies(mt, min_depth = 5L)
depths  <- depth(mt, popmap = "popmap.tsv")
pca     <- pca_markers(mt, min_depth = 1L, n_components = 5L)
pca$eigenvalues
```

## Citation

> Goswami R, Goswami R (2026). rsx: a high-performance streaming toolkit
> for RAD-seq sex determination. *BMC Bioinformatics*.
> <https://doi.org/10.1186/s12859-026-06628-4>

## System requirements and CRAN builds

- **Runtime build:** `cargo` and `rustc` (see `Config/rsxr/MSRV` in
  `DESCRIPTION`).
- **Compression libs** used by the Rust stack: zlib, bzip2, xz (usually
  present on CRAN builders; install `-dev` packages on Linux if linking
  fails).
- **Release tarballs** may ship vendored Rust crates under
  `src/rust/vendor.tar.xz` so CRAN can build offline; developer clones
  without vendoring build online against the in-repo `rsxcore` path
  dependency.

## Related packages

Downstream R analyses on the same marker outputs are developed in
companion packages (ChromSex, SexPCR) that consume RADSex-compatible
TSVs. Use the CLI, Python (`pyrsx`), or this package to produce those
tables.

## Further reading

- Project site: <https://rsx.rgoswami.me>
- Source and issues: <https://github.com/rgbiotools/rsx-rs>
- Contributing: repository root `CONTRIBUTING.md` and package
  `README.md`
