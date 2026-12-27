# Marker distribution across groups

Marker distribution across groups

## Usage

``` r
rsx_distrib(
  table_path,
  popmap_path,
  output_file,
  min_depth = 1L,
  signif_threshold = 0.05,
  group1 = "",
  group2 = "",
  correction = "bonferroni",
  test = "chisq",
  output_bayes = FALSE,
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

- group1, group2:

  Group labels to contrast (e.g. "M", "F"). Without them, the two groups
  of the population map in the order in which it has them.

- correction:

  Multiple-testing correction: "bonferroni", "fdr", "none".

- test:

  Statistical test: "chisq", "fisher", "gtest".

- output_bayes:

  Also emit Bayesian columns.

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
td <- tempfile("rsx_dist_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
pop <- file.path(td, "popmap.tsv")
writeLines(
  c("#Number of markers: 1", "id\tsequence\tm1\tm2\tf1\tf2",
    "0\tAAAAAAAA\t10\t12\t0\t0"),
  tbl
)
writeLines(c("m1\tM", "m2\tM", "f1\tF", "f2\tF"), pop)
out <- file.path(td, "distrib.tsv")
rsx_distrib(tbl, pop, out, group1 = "M", group2 = "F")
readLines(out)
#>  [1] "#source:rsx-distrib;min_depth:1;signif_threshold:0.05;correction:bonferroni;n_markers:1;n_tests:1;n_fdr_tests:1;smallest_p:0.317311"
#>  [2] "M\tF\tMarkers\tP\tCorrectedP\tSignif\tBias"                                                                                         
#>  [3] "0\t1\t0\t1\t1\tFalse\t-0.5"                                                                                                         
#>  [4] "0\t2\t0\t0.317311\t0.317311\tFalse\t-1"                                                                                             
#>  [5] "1\t0\t0\t1\t1\tFalse\t0.5"                                                                                                          
#>  [6] "1\t1\t0\t1\t1\tFalse\t0"                                                                                                            
#>  [7] "1\t2\t0\t1\t1\tFalse\t-0.5"                                                                                                         
#>  [8] "2\t0\t1\t0.317311\t0.317311\tFalse\t1"                                                                                              
#>  [9] "2\t1\t0\t1\t1\tFalse\t0.5"                                                                                                          
#> [10] "2\t2\t0\t1\t1\tFalse\t0"                                                                                                            
unlink(td, recursive = TRUE)
```
