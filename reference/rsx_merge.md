# Merge marker depth tables (bounded memory)

Merge marker depth tables (bounded memory)

## Usage

``` r
rsx_merge(input_files, output_file, buffer_size = 0L, output_parquet = FALSE)
```

## Arguments

- input_files:

  Character vector of marker table paths.

- output_file:

  Output path.

- buffer_size:

  External-sort buffer size; 0 uses the default.

- output_parquet:

  Write Parquet instead of TSV.

## Value

The output path, invisibly.

## Examples

``` r
td <- tempfile("rsx_merge_")
dir.create(td)
a <- file.path(td, "a.tsv")
b <- file.path(td, "b.tsv")
writeLines(
  c("#Number of markers: 1", "id\tsequence\ts1", "0\tAAAAAAAA\t5"), a
)
writeLines(
  c("#Number of markers: 1", "id\tsequence\ts2", "0\tAAAAAAAA\t7"), b
)
out <- file.path(td, "merged.tsv")
rsx_merge(c(a, b), out)
readLines(out)
#> [1] "#Number of markers : 1                   "
#> [2] "id\tsequence\ts1\ts2"                     
#> [3] "0\tAAAAAAAA\t5\t7"                        
unlink(td, recursive = TRUE)
```
