test_that("a missing input surfaces the rsx error message", {
  expect_error(
    rsx_freq("/no/such/markers.tsv", tempfile(), min_depth = 1L),
    "rsx:"
  )
})

test_that("low-level commands error on missing paths", {
  miss <- tempfile()
  out <- tempfile()
  expect_error(rsx_process(miss, out), "rsx:")
  expect_error(rsx_distrib(miss, miss, out), "rsx:")
  expect_error(rsx_signif(miss, miss, out), "rsx:")
  expect_error(rsx_triage(miss, miss, out), "rsx:")
  expect_error(rsx_depth(miss, miss, out), "rsx:")
  expect_error(rsx_merge(miss, out), "rsx:")
  expect_error(rsx_pca(miss, tempdir()), "rsx:")
})

test_that("Bayesian R bindings accept the complete directional model", {
  miss <- tempfile()
  out <- tempfile()
  model <- list(
    prior_probability = 0.02,
    linked_probability = 0.85,
    null_prevalence = 0.4,
    group1_linked_weight = 0.7,
    bf_group1_alpha = 8.0,
    bf_group1_beta = 2.0,
    bf_group2_alpha = 2.0,
    bf_group2_beta = 8.0,
    bf_null_alpha = 10.0,
    bf_null_beta = 10.0,
    posterior_linked_family = "beta",
    posterior_linked_probability = 0.8,
    posterior_linked_alpha = 9.0,
    posterior_linked_beta = 1.0,
    posterior_null_family = "beta",
    posterior_null_probability = 0.4,
    posterior_null_alpha = 5.0,
    posterior_null_beta = 5.0
  )
  expect_error(
    do.call(rsx_distrib, c(list(miss, miss, out, output_bayes = TRUE), model)),
    "rsx:"
  )
  expect_error(
    do.call(rsx_signif, c(list(miss, miss, out, bayes = TRUE), model)),
    "rsx:"
  )
  expect_error(
    do.call(rsx_triage, c(list(miss, miss, out), model)),
    "rsx:"
  )
})

test_that("rsx_process and rsx_merge work end-to-end on tiny inputs", {
  td <- tempfile("rsxr_ll_")
  reads <- file.path(td, "reads")
  dir.create(reads, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)

  writeLines(
    c("@r1", "ACGTACGT", "+", "IIIIIIII", "@r2", "ACGTACGT", "+", "IIIIIIII"),
    file.path(reads, "m1.fq")
  )
  writeLines(
    c("@r1", "TGCATGCA", "+", "IIIIIIII", "@r2", "TGCATGCA", "+", "IIIIIIII"),
    file.path(reads, "f1.fq")
  )

  proc_out <- file.path(td, "markers.tsv")
  expect_identical(
    rsx_process(reads, proc_out, threads = 1L, min_depth = 1L),
    proc_out
  )
  expect_true(file.exists(proc_out))

  a <- file.path(td, "a.tsv")
  b <- file.path(td, "b.tsv")
  writeLines(
    c("#Number of markers: 1", "id\tsequence\ts1", "0\tAAAAAAAA\t5"), a
  )
  writeLines(
    c("#Number of markers: 1", "id\tsequence\ts2", "0\tAAAAAAAA\t7"), b
  )
  merged <- file.path(td, "merged.tsv")
  expect_identical(rsx_merge(c(a, b), merged), merged)
  expect_true(file.exists(merged))
})
