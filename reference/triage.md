# Bayesian sex-linkage triage

Bayesian sex-linkage triage

## Usage

``` r
triage(x, ...)

# S3 method for class 'marker_table'
triage(x, popmap, ...)
```

## Arguments

- x:

  A
  [`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
  object.

- ...:

  Passed to
  [`rsx_triage()`](https://rsx.rgoswami.me/reference/rsx_triage.md).

- popmap:

  Population map path.

## Value

A tibble of triaged markers.

## Examples

``` r
td <- tempfile("rsx_mt_tri_")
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
mt <- marker_table(tbl)
triage(mt, popmap = pop, min_depth = 1L)
#> # A tibble: 1 × 20
#>      id sequence Group1 Group1_Present Group1_Total Group1_Penetrance Group2
#>   <dbl> <chr>    <chr>           <dbl>        <dbl>             <dbl> <lgl> 
#> 1     0 AAAAAAAA M                   6            6                 1 FALSE 
#> # ℹ 13 more variables: Group2_Present <dbl>, Group2_Total <dbl>,
#> #   Group2_Penetrance <dbl>, Bias_Direction <chr>, Bias <dbl>, P <dbl>,
#> #   CorrectedP <dbl>, Bayes_Factor <dbl>, Posterior_SexLinked <dbl>,
#> #   Strict_Call <lgl>, Posterior_Call <lgl>, Bayes_Factor_Call <lgl>,
#> #   Candidate_Class <chr>
unlink(td, recursive = TRUE)
```
