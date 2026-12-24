# rsxr

<!-- badges: start -->
[![Project Status: Active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![DOI](https://img.shields.io/badge/BMC%20Bioinformatics-10.1186%2Fs12859--026--06628--4-blue.svg)](https://doi.org/10.1186/s12859-026-06628-4)
[![R-CMD-check](https://github.com/rgbiotools/rsx-rs/actions/workflows/rsxr-R-CMD-check.yaml/badge.svg)](https://github.com/rgbiotools/rsx-rs/actions/workflows/rsxr-R-CMD-check.yaml)
[![pkgcheck](https://github.com/rgbiotools/rsx-rs/actions/workflows/rsxr-pkgcheck.yaml/badge.svg)](https://github.com/rgbiotools/rsx-rs/actions/workflows/rsxr-pkgcheck.yaml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

R bindings for [rsx](https://github.com/rgbiotools/rsx-rs), a high-performance
streaming toolkit for RAD-seq sex determination published in
*BMC Bioinformatics* (2026), [doi:10.1186/s12859-026-06628-4](https://doi.org/10.1186/s12859-026-06628-4).

## Statement of need

Sex-determination studies from RAD-seq data need marker depth tables, group
contrasts, and frequentist or Bayesian triage. The **rsx** engine implements
those steps with bounded-memory streaming and a C API. **rsxr** exposes that
API in-process from R (no subprocess), so analysts can run `rsx_process()`,
`rsx_freq()`, `rsx_distrib()`, `rsx_signif()`, `rsx_triage()`, `rsx_depth()`,
`rsx_merge()`, and `rsx_pca()` and consume results as tibbles via
`marker_table()` without leaving R. It targets R-first workflows that already
use popmaps and RADSex-compatible marker TSVs.

rsxr talks to rsx through R's native C interface: the package's C glue calls
the rsx C API directly and links against the rsxcore static library. There is
no intermediate serialization beyond the marker TSVs the commands already stream.

## Requirements

- A Rust toolchain (`cargo`, `rustc >= 1.89.0`); see <https://rustup.rs>. Minimum
  supported Rust version is recorded in `DESCRIPTION` as `Config/rsxr/MSRV`.
- The **rsxcore** sources as a sibling of this package (`../rsxcore` inside the
  rsx-rs monorepo). Otherwise set `RSX_CORE_DIR` before installing.
- On Linux, development headers for zlib, bzip2, and xz if the linker cannot
  find them.

## Install

From GitHub (package lives in the `rsx-r` subdirectory):

```r
# pak
pak::pak("rgbiotools/rsx-rs/rsx-r")

# remotes
remotes::install_github("rgbiotools/rsx-rs", subdir = "rsx-r")
```

From a local clone of [rsx-rs](https://github.com/rgbiotools/rsx-rs):

```bash
cd rsx-r
R CMD INSTALL .
# or with the package pixi environment (R + cargo pinned):
pixi run install
```

## Usage

### Low-level (mirrors the CLI)

```r
library(rsxr)

rsx_version()

rsx_process("reads/", "markers.tsv", threads = 8L, min_depth = 5L)
rsx_signif("markers.tsv", "popmap.tsv", "signif.tsv",
           test = "fisher", correction = "fdr", bayes = TRUE)
rsx_triage("markers.tsv", "popmap.tsv", "triage.tsv", min_depth = 10L)
```

### High-level (tibbles)

```r
mt <- marker_table("markers.tsv")

triaged <- triage(mt, popmap = "popmap.tsv", min_depth = 10L)
sig     <- signif_markers(mt, popmap = "popmap.tsv", test = "fisher", correction = "fdr")
dist    <- distrib(mt, popmap = "popmap.tsv", group1 = "M", group2 = "F")
freqs   <- frequencies(mt, min_depth = 5L)
depths  <- depth(mt, popmap = "popmap.tsv")
pca     <- pca_markers(mt, min_depth = 1L, n_components = 5L)
```

See `vignette("rsxr", package = "rsxr")` after install.

## Citation

If you use **rsxr** or **rsx**, please cite:

> Goswami R, Goswami R (2026). rsx: a high-performance streaming toolkit for
> RAD-seq sex determination. *BMC Bioinformatics*.
> <https://doi.org/10.1186/s12859-026-06628-4>

Run `citation("rsxr")` in R for the BibTeX entry.

## Ecosystem

rsxr is the R entry point to the rsx engine alongside the standalone CLI (`rsx`)
and Python package (`pyrsx`). All three consume and emit RADSex-compatible TSV
tables and share the same bounded-memory Rust core (`rsxcore`).

## Contributing and community guidelines

Contributions are welcome. Please open issues and pull requests on the
[rsx-rs repository](https://github.com/rgbiotools/rsx-rs).

- Contribution guidelines: repository root
  [`CONTRIBUTING.md`](https://github.com/rgbiotools/rsx-rs/blob/main/CONTRIBUTING.md)
- Code of conduct: repository root
  [`CODE_OF_CONDUCT.md`](https://github.com/rgbiotools/rsx-rs/blob/main/CODE_OF_CONDUCT.md)
  (if present) or the GitHub Community Guidelines

For the R package specifically:

```bash
cd rsx-r
pixi install
pixi run document   # roxygen2
pixi run test
pixi run check      # rcmdcheck --no-manual
pixi run check-cran # rcmdcheck --as-cran --no-manual
```

## License

GPL-3. See `LICENSE.md`.
