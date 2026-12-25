# Streaming PCA of the marker matrix

Streaming PCA of the marker matrix

## Usage

``` r
rsx_pca(table_path, output_dir, min_depth = 1L, n_components = 0L)
```

## Arguments

- table_path:

  Marker depth table (TSV).

- output_dir:

  Directory for PCA outputs.

- min_depth:

  Minimum depth threshold.

- n_components:

  Number of components; 0 uses the default.

## Value

The output directory, invisibly.

## Examples

``` r
td <- tempfile("rsx_pca_")
out_dir <- file.path(td, "pca")
dir.create(out_dir, recursive = TRUE)
tbl <- file.path(td, "markers.tsv")
writeLines(
  c("#Number of markers: 3",
    "id\tsequence\ts1\ts2\ts3\ts4",
    "0\tAAAAAAAA\t10\t12\t0\t0",
    "1\tCCCCCCCC\t6\t5\t6\t7",
    "2\tGGGGGGGG\t0\t0\t11\t13"),
  tbl
)
rsx_pca(tbl, out_dir, min_depth = 1L, n_components = 2L)
list.files(out_dir)
#> [1] "eigenvalues.tsv"   "loadings.tsv"      "sample_scores.tsv"
#> [4] "summary.txt"      
unlink(td, recursive = TRUE)
```
