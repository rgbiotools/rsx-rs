# Per-marker allele frequencies

Per-marker allele frequencies

## Usage

``` r
frequencies(x, ...)

# S3 method for class 'marker_table'
frequencies(x, ...)
```

## Arguments

- x:

  A
  [`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
  object.

- ...:

  Passed to
  [`rsx_freq()`](https://rsx.rgoswami.me/reference/rsx_freq.md).

## Value

A tibble of frequencies.

## Examples

``` r
td <- tempfile("rsx_mt_freq_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
writeLines(
  c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t0"),
  tbl
)
mt <- marker_table(tbl)
frequencies(mt, min_depth = 1L)
#> # A tibble: 2 × 2
#>   Frequency Count
#>       <dbl> <dbl>
#> 1         1     1
#> 2         2     0
unlink(td, recursive = TRUE)
```
