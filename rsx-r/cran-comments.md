## Resubmission

This is a resubmission of `rsxr` 0.2.0 addressing the CRAN review comments from
Uwe Ligges:

- Wrote all function names with parentheses across `DESCRIPTION`,
  documentation (`man/*.Rd`), `README.md`, `NEWS.md`, and `vignettes/rsxr.Rmd`
  (e.g., `rsx_process()`, `rsx_freq()`, `rsx_distrib()`, `rsx_signif()`,
  `rsx_triage()`, `rsx_depth()`, `rsx_merge()`, `rsx_pca()`, and
  `marker_table()`).
- Changed `License:` in `DESCRIPTION` from `GPL-3 + file LICENSE` to `GPL-3`
  and removed the `LICENSE` file from the package.
- Removed a duplicate `pca_markers()` definition in `R/marker_table.R` (and
  regenerated `man/pca_markers.Rd`) and a duplicate test block in
  `tests/testthat/test-bindings.R`.

## Build and vendoring

The submitted source tarball (`rsxr_0.2.0.tar.gz`, 3.5 MB) vendors `rsxcore`
0.3.1 and all crates.io dependencies into `src/rust/vendor.tar.xz` with
`src/cargo_vendor_config.toml` via `tools/vendor.sh`, so installation builds
completely offline (`cargo build --jobs 2 --lib --release --offline`) using a
package-local `CARGO_HOME` and removes intermediate Rust build artifacts after
linking.

## R CMD check results

Ran `R CMD check --as-cran --no-manual` on the vendored `rsxr_0.2.0.tar.gz`
tarball with R 4.5.3 (conda-forge, `x86_64-conda-linux-gnu`), `rustc 1.96.0`,
and `cargo 1.96.0` (`R_MAKEVARS_USER=/dev/null`, `_R_CHECK_CRAN_INCOMING_=true`,
`_R_CHECK_FORCE_SUGGESTS_=true`):

- 0 errors | 0 package warnings | 1 package NOTE (`New submission`)
- `testthat`: `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 44 ]`
- Offline vendored Rust build: `checking Rust compilation ... OK`
- Installed size: `INFO` (8.1 Mb, `libs` 7.9 Mb)

(Local Arch Linux host lacked `checkbashisms` and could not query external time
servers; GitHub Actions Ubuntu `R-CMD-check` on R release and R devel verifies
those checks as well.)
