# Bayesian sex-linkage triage of markers

Bayesian sex-linkage triage of markers

## Usage

``` r
rsx_triage(
  table_path,
  popmap_path,
  output_file,
  min_depth = 1L,
  signif_threshold = 0.05,
  posterior_threshold = 0.9,
  bayes_factor_threshold = 10,
  prior_probability = 0.01,
  linked_probability = 0.9,
  null_prevalence = 0.5,
  group1_linked_weight = 0.5,
  bf_group1_alpha = 1,
  bf_group1_beta = 1,
  bf_group2_alpha = 1,
  bf_group2_beta = 1,
  bf_null_alpha = 1,
  bf_null_beta = 1,
  group1 = "",
  group2 = "",
  posterior_linked_family = "fixed",
  posterior_linked_probability = linked_probability,
  posterior_linked_alpha = 1,
  posterior_linked_beta = 1,
  posterior_null_family = "fixed",
  posterior_null_probability = null_prevalence,
  posterior_null_alpha = 1,
  posterior_null_beta = 1
)
```

## Arguments

- table_path:

  Marker depth table (TSV).

- popmap_path:

  Population map (TSV).

- output_file:

  Output path (TSV).

- min_depth:

  Minimum depth threshold.

- signif_threshold:

  Significance threshold.

- posterior_threshold:

  Posterior probability cutoff.

- bayes_factor_threshold:

  Bayes factor cutoff.

- prior_probability:

  Prior probability that a marker is sex-linked.

- linked_probability:

  Expected marker prevalence in the linked group.

- null_prevalence:

  Expected marker prevalence under the null model.

- group1_linked_weight:

  Mixture weight for the group-1-linked direction.

- bf_group1_alpha, bf_group1_beta:

  Beta-prior shape parameters for marker prevalence under the
  group-1-linked alternative.

- bf_group2_alpha, bf_group2_beta:

  Beta-prior shape parameters for marker prevalence under the
  group-2-linked alternative.

- bf_null_alpha, bf_null_beta:

  Beta-prior shape parameters for marker prevalence under the null
  model.

- group1, group2:

  Group labels to contrast (e.g. "M", "F"). Without them, the two groups
  of the population map in the order in which it has them.

- posterior_linked_family, posterior_null_family:

  Posterior prevalence family: `"fixed"` uses its explicit probability;
  `"beta"` integrates over the corresponding Beta shape parameters.

- posterior_linked_probability, posterior_null_probability:

  Fixed posterior prevalence probabilities. Their defaults preserve the
  legacy `linked_probability` and `null_prevalence` behavior.

- posterior_linked_alpha, posterior_linked_beta:

  Beta-prior shape parameters for linked-marker prevalence.

- posterior_null_alpha, posterior_null_beta:

  Beta-prior shape parameters for null-marker prevalence.

## Value

The output path, invisibly.

## Examples

``` r
td <- tempfile("rsx_tri_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
pop <- file.path(td, "popmap.tsv")
m <- paste0("m", 1:6)
f <- paste0("f", 1:6)
writeLines(
  c("#Number of markers: 1",
    paste(c("id", "sequence", m, f), collapse = "\t"),
    paste(c("0", "AAAAAAAA", rep("12", 6), rep("0", 6)), collapse = "\t")),
  tbl
)
writeLines(c(paste(m, "M", sep = "\t"), paste(f, "F", sep = "\t")), pop)
out <- file.path(td, "triage.tsv")
rsx_triage(tbl, pop, out, min_depth = 1L)
readLines(out)
#> [1] "#source:rsx-triage;min_depth:1;signif_threshold:0.05;posterior_threshold:0.9;bayes_factor_threshold:10;prior_probability:0.01;linked_probability:0.9;n_markers:1;smallest_p:0.00389242"                                                                                 
#> [2] "id\tsequence\tGroup1\tGroup1_Present\tGroup1_Total\tGroup1_Penetrance\tGroup2\tGroup2_Present\tGroup2_Total\tGroup2_Penetrance\tBias_Direction\tBias\tP\tCorrectedP\tBayes_Factor\tPosterior_SexLinked\tStrict_Call\tPosterior_Call\tBayes_Factor_Call\tCandidate_Class"
#> [3] "0\tAAAAAAAA\tM\t6\t6\t1\tF\t0\t6\t0\tM-biased\t1\t0.00389242\t0.00389242\t245.143\t0.853856\ttrue\tfalse\ttrue\tstrict_only"                                                                                                                                            
unlink(td, recursive = TRUE)
```
