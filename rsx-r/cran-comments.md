## Resubmission

This is a resubmission of `rsxr` 0.2.0 addressing the CRAN review comments from
Uwe Ligges and additional community QA checks (`goodpractice`, `pkgcheck`,
`lintr`, `urlchecker`, `spelling`):

- Wrote all function names with parentheses across `DESCRIPTION`,
  documentation (`man/*.Rd`), `README.md`, `NEWS.md`, and `vignettes/rsxr.Rmd`
  (e.g., `rsx_process()`, `rsx_freq()`, `rsx_distrib()`, `rsx_signif()`,
  `rsx_triage()`, `rsx_depth()`, `rsx_merge()`, `rsx_pca()`, and
  `marker_table()`), and single-quoted `'rsx'` and `'tibble'` in `DESCRIPTION`.
- Changed `License:` in `DESCRIPTION` from `GPL-3 + file LICENSE` to `GPL-3`
  and removed the `LICENSE` file from the package.
- Replaced `\dontrun{}` examples across all exported functions with fast,
  self-contained runnable examples using temporary files cleaned up via
  `unlink()`.
- Added `on.exit(unlink(out), add = TRUE)` temporary-file cleanup in all
  tibble-returning `marker_table` methods and removed a duplicate `pca_markers()`
  definition in `R/marker_table.R`.

## Build and vendoring

The submitted source tarball (`rsxr_0.2.0.tar.gz`, 3.5 MB) vendors `rsxcore`
0.3.1 and all crates.io dependencies into `src/rust/vendor.tar.xz` with
`src/cargo_vendor_config.toml` via `tools/vendor.sh`, so installation builds
completely offline (`cargo build --jobs 2 --lib --release --offline`) using a
package-local `CARGO_HOME` and removes intermediate Rust build artifacts after
linking.

## R CMD check and community QA results

Ran `R CMD check --as-cran --no-manual` on the vendored `rsxr_0.2.0.tar.gz`
tarball with R 4.5.3 (`x86_64-conda-linux-gnu`), `rustc 1.96.0`, and
`cargo 1.96.0` (`R_MAKEVARS_USER=/dev/null`, `_R_CHECK_CRAN_INCOMING_=true`,
`_R_CHECK_FORCE_SUGGESTS_=true`):

- 0 errors | 0 package warnings | 1 package NOTE (`New submission`)
- Runnable examples: `checking examples ... OK`
- `testthat`: `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 48 ]`
- Offline vendored Rust build: `checking Rust compilation ... OK`
- `lintr::lint_package(".")`: 0 lints
- `goodpractice::gp(".")` (119 local checks): 0 failures
- `urlchecker::url_check(".")`: all 14 URLs OK
- `cyclocomp::cyclocomp_package("rsxr")`: max complexity 8
- GitHub Actions `rsxr-R-CMD-check` (R release + R devel, `--as-cran`) and
  `rsxr-pkgcheck` (full PDF manual + `checkbashisms`): 0 errors, 0 warnings,
  0 notes.
