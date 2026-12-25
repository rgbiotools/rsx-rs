# Marker distribution across groups

Marker distribution across groups

## Usage

``` r
distrib(x, ...)

# S3 method for class 'marker_table'
distrib(x, popmap, ...)
```

## Arguments

- x:

  A
  [`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
  object.

- ...:

  Passed to
  [`rsx_distrib()`](https://rsx.rgoswami.me/reference/rsx_distrib.md).

- popmap:

  Population map path.

## Value

A tibble of the marker distribution.

## Examples

``` r
td <- tempfile("rsx_mt_dist_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
pop <- file.path(td, "popmap.tsv")
writeLines(
  c("#Number of markers: 1", "id\tsequence\tm1\tm2\tf1\tf2",
    "0\tAAAAAAAA\t10\t12\t0\t0"),
  tbl
)
writeLines(c("m1\tM", "m2\tM", "f1\tF", "f2\tF"), pop)
mt <- marker_table(tbl)
distrib(mt, popmap = pop, group1 = "M", group2 = "F")
#> # A tibble: 8 × 7
#>       M     F Markers     P CorrectedP Signif  Bias
#>   <dbl> <dbl>   <dbl> <dbl>      <dbl> <lgl>  <dbl>
#> 1     0     1       0 1          1     FALSE   -0.5
#> 2     0     2       0 0.317      0.317 FALSE   -1  
#> 3     1     0       0 1          1     FALSE    0.5
#> 4     1     1       0 1          1     FALSE    0  
#> 5     1     2       0 1          1     FALSE   -0.5
#> 6     2     0       1 0.317      0.317 FALSE    1  
#> 7     2     1       0 1          1     FALSE    0.5
#> 8     2     2       0 1          1     FALSE    0  
unlink(td, recursive = TRUE)
```
