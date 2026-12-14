test_that("marker_table validates its input", {
  expect_error(marker_table("/does/not/exist.tsv"), "does not exist")
  expect_error(marker_table(42), "file path or a data frame")
})

test_that("marker_table prints its path", {
  tmp <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp), add = TRUE)
  writeLines("#Number of markers: 0\nid\tsequence", tmp)
  mt <- marker_table(tmp)
  expect_s3_class(mt, "marker_table")
  expect_output(print(mt), "marker_table")
  expect_match(format(mt), "marker_table")
})

test_that("marker_table accepts a data frame", {
  df <- data.frame(id = "m1", sequence = "ACGT", check.names = FALSE)
  mt <- marker_table(df)
  on.exit(unlink(mt$path), add = TRUE)
  expect_s3_class(mt, "marker_table")
  expect_true(file.exists(mt$path))
})

test_that("high-level verbs error when inputs are missing", {
  tmp <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp), add = TRUE)
  writeLines("#Number of markers: 0\nid\tsequence", tmp)
  mt <- marker_table(tmp)
  miss <- tempfile()
  expect_error(triage(mt, popmap = miss), "rsx:")
  expect_error(signif_markers(mt, popmap = miss), "rsx:")
  expect_error(distrib(mt, popmap = miss), "rsx:")
  expect_error(depth(mt, popmap = miss), "rsx:")
  bad <- marker_table(tmp)
  file.remove(bad$path)
  expect_error(frequencies(bad), "rsx:")
})

test_that("end-to-end marker_table verbs run on a real RAD-seq panel", {
  td <- tempfile("rsxr_panel_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)

  table_path <- file.path(td, "markers.tsv")
  popmap_path <- file.path(td, "popmap.tsv")

  males <- paste0("m", 1:8)
  females <- paste0("f", 1:8)
  header <- paste(c("id", "sequence", males, females), collapse = "\t")
  rows <- c(
    "#Number of markers : 3",
    header,
    paste(c("0", "AAAAAAAA", rep("12", 8), rep("0", 8)), collapse = "\t"),
    paste(c("1", "CCCCCCCC", rep("6", 16)), collapse = "\t"),
    paste(c("2", "GGGGGGGG", rep("0", 8), rep("14", 8)), collapse = "\t")
  )
  writeLines(rows, table_path)
  writeLines(
    c(paste(males, "M", sep = "\t"), paste(females, "F", sep = "\t")),
    popmap_path
  )

  mt <- marker_table(table_path)

  freqs <- frequencies(mt, min_depth = 1L)
  expect_s3_class(freqs, "tbl_df")
  expect_gte(nrow(freqs), 1L)

  dep <- depth(mt, popmap = popmap_path, min_frequency = 0.25)
  expect_s3_class(dep, "tbl_df")
  expect_identical(nrow(dep), 16L)
  expect_true(all(c("Sample", "Group", "Median_depth") %in% names(dep)))

  dist <- distrib(
    mt, popmap = popmap_path, group1 = "M", group2 = "F",
    correction = "fdr", output_bayes = TRUE
  )
  expect_s3_class(dist, "tbl_df")
  expect_gte(nrow(dist), 1L)

  sig <- signif_markers(
    mt, popmap = popmap_path, group1 = "M", group2 = "F",
    test = "fisher", correction = "fdr", bayes = TRUE
  )
  expect_s3_class(sig, "tbl_df")
  expect_true(all(c("AAAAAAAA", "GGGGGGGG") %in% sig$sequence))
  expect_false("CCCCCCCC" %in% sig$sequence)
  expect_true(all(c("Bayes_Factor", "Posterior_SexLinked") %in% names(sig)))

  tri <- triage(
    mt, popmap = popmap_path, group1 = "M", group2 = "F", min_depth = 1L
  )
  expect_s3_class(tri, "tbl_df")
  expect_gte(nrow(tri), 2L)

  pca <- pca_markers(mt, min_depth = 1L, n_components = 3L)
  expect_type(pca, "list")
  expect_s3_class(pca$eigenvalues, "tbl_df")
  expect_s3_class(pca$loadings, "tbl_df")
  expect_identical(nrow(pca$eigenvalues), 3L)
  expect_identical(nrow(pca$loadings), 16L)
  expect_true(
    any(grepl("Significant PCs (broken-stick):", pca$summary, fixed = TRUE))
  )
})
