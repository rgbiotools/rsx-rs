# Per-individual marker depth

Per-individual marker depth

## Usage

``` r
depth(x, ...)

# S3 method for class 'marker_table'
depth(x, popmap, ...)
```

## Arguments

- x:

  A
  [`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
  object.

- ...:

  Passed to
  [`rsx_depth()`](https://rsx.rgoswami.me/reference/rsx_depth.md).

- popmap:

  Population map path.

## Value

A tibble of per-individual depths.

## Examples

``` r
td <- tempfile("rsx_mt_dep_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
pop <- file.path(td, "popmap.tsv")
writeLines(
  c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t8"),
  tbl
)
writeLines(c("m1\tM", "f1\tF"), pop)
mt <- marker_table(tbl)
depth(mt, popmap = pop, min_frequency = 0.25)
#> # A tibble: 2 × 9
#>   Sample Group Reads Markers Retained Min_depth Max_depth Median_depth
#>   <chr>  <chr> <dbl>   <dbl>    <dbl>     <dbl>     <dbl>        <dbl>
#> 1 m1     M        10       1        1        10        10           10
#> 2 f1     F         8       1        1         8         8            8
#> # ℹ 1 more variable: Average_depth <dbl>
unlink(td, recursive = TRUE)
```
