# Ergonomic high-level API. A marker_table wraps a marker depth table on disk;
# the analysis verbs run the corresponding rsx command into a temporary file and
# read the result back as a tibble.

#' Create a marker table handle
#'
#' @param x A path to an rsx marker depth table (TSV), or a data frame in the
#'   rsx marker-table layout.
#' @return An object of class `marker_table`.
#' @export
#' @examples
#' tmp <- tempfile(fileext = ".tsv")
#' writeLines(c("#Number of markers: 0", "id\tsequence"), tmp)
#' mt <- marker_table(tmp)
#' print(mt)
#' unlink(tmp)
marker_table <- function(x) {
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) {
      stop("marker_table: file does not exist: ", x, call. = FALSE)
    }
    return(structure(list(path = x), class = "marker_table"))
  }
  if (is.data.frame(x)) {
    tmp <- tempfile(fileext = ".tsv")
    readr::write_tsv(x, tmp)
    return(structure(list(path = tmp), class = "marker_table"))
  }
  stop("marker_table: 'x' must be a file path or a data frame", call. = FALSE)
}

#' @export
print.marker_table <- function(x, ...) {
  cat("<marker_table>\n  path:", x$path, "\n")
  invisible(x)
}

#' @export
format.marker_table <- function(x, ...) {
  paste0("<marker_table: ", x$path, ">")
}

# Verb generics (named to avoid clashing with base::signif and base::merge).

#' Bayesian sex-linkage triage
#' @param x A [marker_table()] object.
#' @param popmap Population map path.
#' @param ... Passed to [rsx_triage()].
#' @return A tibble of triaged markers.
#' @export
#' @examples
#' td <- tempfile("rsx_mt_tri_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' pop <- file.path(td, "popmap.tsv")
#' m <- paste0("m", 1:6)
#' f <- paste0("f", 1:6)
#' writeLines(
#'   c("#Number of markers: 1",
#'     paste(c("id", "sequence", m, f), collapse = "\t"),
#'     paste(c("0", "AAAAAAAA", rep("12", 6), rep("0", 6)), collapse = "\t")),
#'   tbl
#' )
#' writeLines(c(paste(m, "M", sep = "\t"), paste(f, "F", sep = "\t")), pop)
#' mt <- marker_table(tbl)
#' triage(mt, popmap = pop, min_depth = 1L)
#' unlink(td, recursive = TRUE)
triage <- function(x, ...) UseMethod("triage")

#' @rdname triage
#' @export
triage.marker_table <- function(x, popmap, ...) {
  out <- tempfile(fileext = ".tsv")
  on.exit(unlink(out), add = TRUE)
  rsx_triage(x$path, popmap, out, ...)
  rsxr_read_core_tsv(out)
}

#' Significant sex-linked markers
#' @param x A [marker_table()] object.
#' @param popmap Population map path.
#' @param ... Passed to [rsx_signif()].
#' @return A tibble of significant markers.
#' @export
#' @examples
#' td <- tempfile("rsx_mt_sig_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' pop <- file.path(td, "popmap.tsv")
#' m <- paste0("m", 1:6)
#' f <- paste0("f", 1:6)
#' writeLines(
#'   c("#Number of markers: 1",
#'     paste(c("id", "sequence", m, f), collapse = "\t"),
#'     paste(c("0", "AAAAAAAA", rep("12", 6), rep("0", 6)), collapse = "\t")),
#'   tbl
#' )
#' writeLines(c(paste(m, "M", sep = "\t"), paste(f, "F", sep = "\t")), pop)
#' mt <- marker_table(tbl)
#' signif_markers(mt, popmap = pop, group1 = "M", group2 = "F", test = "fisher")
#' unlink(td, recursive = TRUE)
signif_markers <- function(x, ...) UseMethod("signif_markers")

#' @rdname signif_markers
#' @export
signif_markers.marker_table <- function(x, popmap, ...) {
  out <- tempfile(fileext = ".tsv")
  on.exit(unlink(out), add = TRUE)
  rsx_signif(x$path, popmap, out, ...)
  rsxr_read_core_tsv(out)
}

#' Marker distribution across groups
#' @param x A [marker_table()] object.
#' @param popmap Population map path.
#' @param ... Passed to [rsx_distrib()].
#' @return A tibble of the marker distribution.
#' @export
#' @examples
#' td <- tempfile("rsx_mt_dist_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' pop <- file.path(td, "popmap.tsv")
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\tm1\tm2\tf1\tf2",
#'     "0\tAAAAAAAA\t10\t12\t0\t0"),
#'   tbl
#' )
#' writeLines(c("m1\tM", "m2\tM", "f1\tF", "f2\tF"), pop)
#' mt <- marker_table(tbl)
#' distrib(mt, popmap = pop, group1 = "M", group2 = "F")
#' unlink(td, recursive = TRUE)
distrib <- function(x, ...) UseMethod("distrib")

#' @rdname distrib
#' @export
distrib.marker_table <- function(x, popmap, ...) {
  out <- tempfile(fileext = ".tsv")
  on.exit(unlink(out), add = TRUE)
  rsx_distrib(x$path, popmap, out, ...)
  rsxr_read_core_tsv(out)
}

#' Per-individual marker depth
#' @param x A [marker_table()] object.
#' @param popmap Population map path.
#' @param ... Passed to [rsx_depth()].
#' @return A tibble of per-individual depths.
#' @export
#' @examples
#' td <- tempfile("rsx_mt_dep_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' pop <- file.path(td, "popmap.tsv")
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t8"),
#'   tbl
#' )
#' writeLines(c("m1\tM", "f1\tF"), pop)
#' mt <- marker_table(tbl)
#' depth(mt, popmap = pop, min_frequency = 0.25)
#' unlink(td, recursive = TRUE)
depth <- function(x, ...) UseMethod("depth")

#' @rdname depth
#' @export
depth.marker_table <- function(x, popmap, ...) {
  out <- tempfile(fileext = ".tsv")
  on.exit(unlink(out), add = TRUE)
  rsx_depth(x$path, popmap, out, ...)
  rsxr_read_core_tsv(out)
}

#' Per-marker allele frequencies
#' @param x A [marker_table()] object.
#' @param ... Passed to [rsx_freq()].
#' @return A tibble of frequencies.
#' @export
#' @examples
#' td <- tempfile("rsx_mt_freq_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t0"),
#'   tbl
#' )
#' mt <- marker_table(tbl)
#' frequencies(mt, min_depth = 1L)
#' unlink(td, recursive = TRUE)
frequencies <- function(x, ...) UseMethod("frequencies")

#' @rdname frequencies
#' @export
frequencies.marker_table <- function(x, ...) {
  out <- tempfile(fileext = ".tsv")
  on.exit(unlink(out), add = TRUE)
  rsx_freq(x$path, out, ...)
  rsxr_read_core_tsv(out)
}

#' Streaming PCA of marker depths
#' @param x A [marker_table()] object.
#' @param ... Passed to [rsx_pca()].
#' @return A list with `eigenvalues` (tibble), `loadings` (tibble), and
#'   `summary` (character vector including broken-stick significant PC count).
#' @export
#' @examples
#' td <- tempfile("rsx_mt_pca_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' writeLines(
#'   c("#Number of markers: 3",
#'     "id\tsequence\ts1\ts2\ts3\ts4",
#'     "0\tAAAAAAAA\t10\t12\t0\t0",
#'     "1\tCCCCCCCC\t6\t5\t6\t7",
#'     "2\tGGGGGGGG\t0\t0\t11\t13"),
#'   tbl
#' )
#' mt <- marker_table(tbl)
#' res <- pca_markers(mt, min_depth = 1L, n_components = 2L)
#' res$eigenvalues
#' unlink(td, recursive = TRUE)
pca_markers <- function(x, ...) UseMethod("pca_markers")

#' @rdname pca_markers
#' @export
pca_markers.marker_table <- function(x, ...) {
  out_dir <- tempfile("rsx_pca_")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(out_dir, recursive = TRUE, force = TRUE), add = TRUE)
  rsx_pca(x$path, out_dir, ...)
  list(
    eigenvalues = rsxr_read_core_tsv(file.path(out_dir, "eigenvalues.tsv")),
    loadings = rsxr_read_core_tsv(file.path(out_dir, "loadings.tsv")),
    summary = readLines(file.path(out_dir, "summary.txt"), warn = FALSE)
  )
}

#' Read an rsx core TSV output
#'
#' rsx commands prefix their TSV output with a `#Number of markers` comment
#' line; this reads past it and returns a tibble.
#' @param path TSV path.
#' @return A tibble.
#' @noRd
rsxr_read_core_tsv <- function(path) {
  tibble::as_tibble(
    readr::read_tsv(path, comment = "#", show_col_types = FALSE,
                    progress = FALSE)
  )
}
