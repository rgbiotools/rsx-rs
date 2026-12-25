# Streaming PCA of marker depths

Streaming PCA of marker depths

## Usage

``` r
pca_markers(x, ...)

# S3 method for class 'marker_table'
pca_markers(x, ...)
```

## Arguments

- x:

  A
  [`marker_table()`](https://rsx.rgoswami.me/reference/marker_table.md)
  object.

- ...:

  Passed to [`rsx_pca()`](https://rsx.rgoswami.me/reference/rsx_pca.md).

## Value

A list with `eigenvalues` (tibble), `loadings` (tibble), and `summary`
(character vector including broken-stick significant PC count).

## Examples

``` r
td <- tempfile("rsx_mt_pca_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
writeLines(
  c("#Number of markers: 3",
    "id\tsequence\ts1\ts2\ts3\ts4",
    "0\tAAAAAAAA\t10\t12\t0\t0",
    "1\tCCCCCCCC\t6\t5\t6\t7",
    "2\tGGGGGGGG\t0\t0\t11\t13"),
  tbl
)
mt <- marker_table(tbl)
res <- pca_markers(mt, min_depth = 1L, n_components = 2L)
res$eigenvalues
#> # A tibble: 2 × 4
#>   component eigenvalue variance_fraction cumulative
#>   <chr>          <dbl>             <dbl>      <dbl>
#> 1 PC1           267.             0.995        0.995
#> 2 PC2             1.42           0.00529      1    
unlink(td, recursive = TRUE)
```
