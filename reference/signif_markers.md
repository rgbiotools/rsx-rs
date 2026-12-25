# Significant sex-linked markers

Significant sex-linked markers

## Usage

``` r
signif_markers(x, ...)

# S3 method for class 'marker_table'
signif_markers(x, popmap, ...)
```

## Arguments

- x:

  A
  [`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
  object.

- ...:

  Passed to
  [`rsx_signif()`](https://rsx.rgoswami.me/reference/rsx_signif.md).

- popmap:

  Population map path.

## Value

A tibble of significant markers.

## Examples

``` r
td <- tempfile("rsx_mt_sig_")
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
signif_markers(mt, popmap = pop, group1 = "M", group2 = "F", test = "fisher")
#> # A tibble: 1 × 14
#>      id sequence    m1    m2    m3    m4    m5    m6    f1    f2    f3    f4
#>   <dbl> <chr>    <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>
#> 1     0 AAAAAAAA    12    12    12    12    12    12     0     0     0     0
#> # ℹ 2 more variables: f5 <dbl>, f6 <dbl>
unlink(td, recursive = TRUE)
```
