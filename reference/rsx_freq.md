# Compute per-marker allele frequencies

Compute per-marker allele frequencies

## Usage

``` r
rsx_freq(table_path, output_file, min_depth = 1L)
```

## Arguments

- table_path:

  Marker depth table (TSV).

- output_file:

  Output path (TSV).

- min_depth:

  Minimum depth threshold.

## Value

The output path, invisibly.

## Examples

``` r
td <- tempfile("rsx_freq_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
writeLines(
  c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t0"),
  tbl
)
out <- file.path(td, "freq.tsv")
rsx_freq(tbl, out, min_depth = 1L)
readLines(out)
#> [1] "#source:rsx-freq;min_depth:1" "Frequency\tCount"            
#> [3] "1\t1"                         "2\t0"                        
unlink(td, recursive = TRUE)
```
