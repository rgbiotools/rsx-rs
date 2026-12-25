# Low-level path-based wrappers. Each maps one rsx CLI command to one C call
# and returns the output path invisibly. These mirror the pyrsx surface.

#' Process demultiplexed reads into a marker depth table
#'
#' @param input_dir Directory of demultiplexed FASTQ files.
#' @param output_file Path to write the marker depth table (TSV).
#' @param threads Number of worker threads.
#' @param min_depth Minimum depth for a marker to be retained.
#' @return The output path, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_proc_")
#' reads <- file.path(td, "reads")
#' dir.create(reads, recursive = TRUE)
#' writeLines(c("@r1", "ACGTACGT", "+", "IIIIIIII"), file.path(reads, "m1.fq"))
#' writeLines(c("@r1", "TGCATGCA", "+", "IIIIIIII"), file.path(reads, "f1.fq"))
#' out <- file.path(td, "markers.tsv")
#' rsx_process(reads, out, threads = 1L, min_depth = 1L)
#' readLines(out)
#' unlink(td, recursive = TRUE)
rsx_process <- function(input_dir, output_file, threads = 1L, min_depth = 1L) {
  .Call(C_rsx_process, input_dir, output_file,
        as.integer(threads), as.integer(min_depth))
  invisible(output_file)
}

#' Compute per-marker allele frequencies
#'
#' @param table_path Marker depth table (TSV).
#' @param output_file Output path (TSV).
#' @param min_depth Minimum depth threshold.
#' @return The output path, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_freq_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t0"),
#'   tbl
#' )
#' out <- file.path(td, "freq.tsv")
#' rsx_freq(tbl, out, min_depth = 1L)
#' readLines(out)
#' unlink(td, recursive = TRUE)
rsx_freq <- function(table_path, output_file, min_depth = 1L) {
  .Call(C_rsx_freq, table_path, output_file, as.integer(min_depth))
  invisible(output_file)
}

#' Marker distribution across groups
#'
#' @param table_path Marker depth table (TSV).
#' @param popmap_path Population map (TSV).
#' @param output_file Output path (TSV).
#' @param min_depth Minimum depth threshold.
#' @param signif_threshold Significance threshold.
#' @param group1,group2 Group labels to contrast (e.g. "M", "F"). Without them,
#'   the two groups of the population map in the order in which it has them.
#' @param correction Multiple-testing correction: "bonferroni", "fdr", "none".
#' @param test Statistical test: "chisq", "fisher", "gtest".
#' @param output_bayes Also emit Bayesian columns.
#' @param prior_probability Prior probability that a marker is sex-linked.
#' @param linked_probability Expected marker prevalence in the linked group.
#' @param null_prevalence Expected marker prevalence under the null model.
#' @param group1_linked_weight Mixture weight for the group-1-linked direction.
#' @param bf_group1_alpha,bf_group1_beta Beta-prior shape parameters for
#'   marker prevalence under the group-1-linked alternative.
#' @param bf_group2_alpha,bf_group2_beta Beta-prior shape parameters for
#'   marker prevalence under the group-2-linked alternative.
#' @param bf_null_alpha,bf_null_beta Beta-prior shape parameters for marker
#'   prevalence under the null model.
#' @param posterior_linked_family,posterior_null_family Posterior prevalence
#'   family: `"fixed"` uses its explicit probability; `"beta"` integrates over
#'   the corresponding Beta shape parameters.
#' @param posterior_linked_probability,posterior_null_probability Fixed
#'   posterior prevalence probabilities. Their defaults preserve the legacy
#'   `linked_probability` and `null_prevalence` behavior.
#' @param posterior_linked_alpha,posterior_linked_beta Beta-prior shape
#'   parameters for linked-marker prevalence.
#' @param posterior_null_alpha,posterior_null_beta Beta-prior shape parameters
#'   for null-marker prevalence.
#' @return The output path, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_dist_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' pop <- file.path(td, "popmap.tsv")
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\tm1\tm2\tf1\tf2",
#'     "0\tAAAAAAAA\t10\t12\t0\t0"),
#'   tbl
#' )
#' writeLines(c("m1\tM", "m2\tM", "f1\tF", "f2\tF"), pop)
#' out <- file.path(td, "distrib.tsv")
#' rsx_distrib(tbl, pop, out, group1 = "M", group2 = "F")
#' readLines(out)
#' unlink(td, recursive = TRUE)
rsx_distrib <- function(table_path, popmap_path, output_file,
                        min_depth = 1L, signif_threshold = 0.05,
                        group1 = "", group2 = "",
                        correction = "bonferroni", test = "chisq",
                        output_bayes = FALSE,
                        prior_probability = 0.01,
                        linked_probability = 0.9,
                        null_prevalence = 0.5,
                        group1_linked_weight = 0.5,
                        bf_group1_alpha = 1.0,
                        bf_group1_beta = 1.0,
                        bf_group2_alpha = 1.0,
                        bf_group2_beta = 1.0,
                        bf_null_alpha = 1.0,
                        bf_null_beta = 1.0,
                        posterior_linked_family = "fixed",
                        posterior_linked_probability = linked_probability,
                        posterior_linked_alpha = 1.0,
                        posterior_linked_beta = 1.0,
                        posterior_null_family = "fixed",
                        posterior_null_probability = null_prevalence,
                        posterior_null_alpha = 1.0,
                        posterior_null_beta = 1.0) {
  .Call(C_rsx_distrib, table_path, popmap_path, output_file,
        as.integer(min_depth), as.numeric(signif_threshold),
        group1, group2, correction, test, as.logical(output_bayes),
        as.numeric(prior_probability), as.numeric(linked_probability),
        as.numeric(null_prevalence), as.numeric(group1_linked_weight),
        as.numeric(bf_group1_alpha), as.numeric(bf_group1_beta),
        as.numeric(bf_group2_alpha), as.numeric(bf_group2_beta),
        as.numeric(bf_null_alpha), as.numeric(bf_null_beta),
        posterior_linked_family,
        as.numeric(posterior_linked_probability),
        as.numeric(posterior_linked_alpha), as.numeric(posterior_linked_beta),
        posterior_null_family,
        as.numeric(posterior_null_probability),
        as.numeric(posterior_null_alpha), as.numeric(posterior_null_beta))
  invisible(output_file)
}

#' Extract significant sex-linked markers
#'
#' @inheritParams rsx_distrib
#' @param output_fasta Also write a FASTA of significant markers.
#' @param bayes Also emit Bayesian columns.
#' @return The output path, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_sig_")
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
#' out <- file.path(td, "signif.tsv")
#' rsx_signif(tbl, pop, out, group1 = "M", group2 = "F",
#'            test = "fisher", correction = "fdr")
#' readLines(out)
#' unlink(td, recursive = TRUE)
rsx_signif <- function(table_path, popmap_path, output_file,
                       min_depth = 1L, signif_threshold = 0.05,
                       group1 = "", group2 = "",
                       correction = "bonferroni", test = "chisq",
                       output_fasta = FALSE, bayes = FALSE,
                       prior_probability = 0.01,
                       linked_probability = 0.9,
                       null_prevalence = 0.5,
                       group1_linked_weight = 0.5,
                       bf_group1_alpha = 1.0,
                       bf_group1_beta = 1.0,
                       bf_group2_alpha = 1.0,
                       bf_group2_beta = 1.0,
                       bf_null_alpha = 1.0,
                       bf_null_beta = 1.0,
                       posterior_linked_family = "fixed",
                       posterior_linked_probability = linked_probability,
                       posterior_linked_alpha = 1.0,
                       posterior_linked_beta = 1.0,
                       posterior_null_family = "fixed",
                       posterior_null_probability = null_prevalence,
                       posterior_null_alpha = 1.0,
                       posterior_null_beta = 1.0) {
  .Call(C_rsx_signif, table_path, popmap_path, output_file,
        as.integer(min_depth), as.numeric(signif_threshold),
        group1, group2, correction, test,
        as.logical(output_fasta), as.logical(bayes),
        as.numeric(prior_probability), as.numeric(linked_probability),
        as.numeric(null_prevalence), as.numeric(group1_linked_weight),
        as.numeric(bf_group1_alpha), as.numeric(bf_group1_beta),
        as.numeric(bf_group2_alpha), as.numeric(bf_group2_beta),
        as.numeric(bf_null_alpha), as.numeric(bf_null_beta),
        posterior_linked_family,
        as.numeric(posterior_linked_probability),
        as.numeric(posterior_linked_alpha), as.numeric(posterior_linked_beta),
        posterior_null_family,
        as.numeric(posterior_null_probability),
        as.numeric(posterior_null_alpha), as.numeric(posterior_null_beta))
  invisible(output_file)
}

#' Bayesian sex-linkage triage of markers
#'
#' @inheritParams rsx_distrib
#' @param posterior_threshold Posterior probability cutoff.
#' @param bayes_factor_threshold Bayes factor cutoff.
#' @return The output path, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_tri_")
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
#' out <- file.path(td, "triage.tsv")
#' rsx_triage(tbl, pop, out, min_depth = 1L)
#' readLines(out)
#' unlink(td, recursive = TRUE)
rsx_triage <- function(table_path, popmap_path, output_file,
                       min_depth = 1L, signif_threshold = 0.05,
                       posterior_threshold = 0.9,
                       bayes_factor_threshold = 10.0,
                       prior_probability = 0.01,
                       linked_probability = 0.9,
                       null_prevalence = 0.5,
                       group1_linked_weight = 0.5,
                       bf_group1_alpha = 1.0,
                       bf_group1_beta = 1.0,
                       bf_group2_alpha = 1.0,
                       bf_group2_beta = 1.0,
                       bf_null_alpha = 1.0,
                       bf_null_beta = 1.0,
                       group1 = "", group2 = "",
                       posterior_linked_family = "fixed",
                       posterior_linked_probability = linked_probability,
                       posterior_linked_alpha = 1.0,
                       posterior_linked_beta = 1.0,
                       posterior_null_family = "fixed",
                       posterior_null_probability = null_prevalence,
                       posterior_null_alpha = 1.0,
                       posterior_null_beta = 1.0) {
  .Call(C_rsx_triage, table_path, popmap_path, output_file,
        as.integer(min_depth), as.numeric(signif_threshold),
        as.numeric(posterior_threshold), as.numeric(bayes_factor_threshold),
        as.numeric(prior_probability), as.numeric(linked_probability),
        as.numeric(null_prevalence), as.numeric(group1_linked_weight),
        as.numeric(bf_group1_alpha), as.numeric(bf_group1_beta),
        as.numeric(bf_group2_alpha), as.numeric(bf_group2_beta),
        as.numeric(bf_null_alpha), as.numeric(bf_null_beta),
        group1, group2, posterior_linked_family,
        as.numeric(posterior_linked_probability),
        as.numeric(posterior_linked_alpha), as.numeric(posterior_linked_beta),
        posterior_null_family,
        as.numeric(posterior_null_probability),
        as.numeric(posterior_null_alpha), as.numeric(posterior_null_beta))
  invisible(output_file)
}

#' Marker depth per individual
#'
#' @param table_path Marker depth table (TSV).
#' @param popmap_path Population map (TSV).
#' @param output_file Output path (TSV).
#' @param min_frequency Minimum group presence frequency.
#' @param streaming Use the streaming (bounded-memory) path.
#' @return The output path, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_dep_")
#' dir.create(td)
#' tbl <- file.path(td, "markers.tsv")
#' pop <- file.path(td, "popmap.tsv")
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t8"),
#'   tbl
#' )
#' writeLines(c("m1\tM", "f1\tF"), pop)
#' out <- file.path(td, "depth.tsv")
#' rsx_depth(tbl, pop, out, min_frequency = 0.25)
#' readLines(out)
#' unlink(td, recursive = TRUE)
rsx_depth <- function(table_path, popmap_path, output_file,
                      min_frequency = 0.75, streaming = FALSE) {
  .Call(C_rsx_depth, table_path, popmap_path, output_file,
        as.numeric(min_frequency), as.logical(streaming))
  invisible(output_file)
}

#' Merge marker depth tables (bounded memory)
#'
#' @param input_files Character vector of marker table paths.
#' @param output_file Output path.
#' @param buffer_size External-sort buffer size; 0 uses the default.
#' @param output_parquet Write Parquet instead of TSV.
#' @return The output path, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_merge_")
#' dir.create(td)
#' a <- file.path(td, "a.tsv")
#' b <- file.path(td, "b.tsv")
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\ts1", "0\tAAAAAAAA\t5"), a
#' )
#' writeLines(
#'   c("#Number of markers: 1", "id\tsequence\ts2", "0\tAAAAAAAA\t7"), b
#' )
#' out <- file.path(td, "merged.tsv")
#' rsx_merge(c(a, b), out)
#' readLines(out)
#' unlink(td, recursive = TRUE)
rsx_merge <- function(input_files, output_file, buffer_size = 0L,
                      output_parquet = FALSE) {
  .Call(C_rsx_merge, as.character(input_files), output_file,
        as.integer(buffer_size), as.logical(output_parquet))
  invisible(output_file)
}

#' Streaming PCA of the marker matrix
#'
#' @param table_path Marker depth table (TSV).
#' @param output_dir Directory for PCA outputs.
#' @param min_depth Minimum depth threshold.
#' @param n_components Number of components; 0 uses the default.
#' @return The output directory, invisibly.
#' @export
#' @examples
#' td <- tempfile("rsx_pca_")
#' out_dir <- file.path(td, "pca")
#' dir.create(out_dir, recursive = TRUE)
#' tbl <- file.path(td, "markers.tsv")
#' writeLines(
#'   c("#Number of markers: 3",
#'     "id\tsequence\ts1\ts2\ts3\ts4",
#'     "0\tAAAAAAAA\t10\t12\t0\t0",
#'     "1\tCCCCCCCC\t6\t5\t6\t7",
#'     "2\tGGGGGGGG\t0\t0\t11\t13"),
#'   tbl
#' )
#' rsx_pca(tbl, out_dir, min_depth = 1L, n_components = 2L)
#' list.files(out_dir)
#' unlink(td, recursive = TRUE)
rsx_pca <- function(table_path, output_dir, min_depth = 1L, n_components = 0L) {
  .Call(C_rsx_pca, table_path, output_dir,
        as.integer(min_depth), as.integer(n_components))
  invisible(output_dir)
}

#' rsx C library version
#'
#' @return The rsx version string the bindings were compiled against.
#' @export
#' @examples
#' rsx_version()
rsx_version <- function() {
  .Call(C_rsx_version)
}
