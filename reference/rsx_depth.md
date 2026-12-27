# Marker depth per individual

Marker depth per individual

## Usage

``` r
rsx_depth(
  table_path,
  popmap_path,
  output_file,
  min_frequency = 0.75,
  streaming = FALSE
)
```

## Arguments

- table_path:

  Marker depth table (TSV).

- popmap_path:

  Population map (TSV).

- output_file:

  Output path (TSV).

- min_frequency:

  Minimum group presence frequency.

- streaming:

  Use the streaming (bounded-memory) path.

## Value

The output path, invisibly.

## Examples

``` r
td <- tempfile("rsx_dep_")
dir.create(td)
tbl <- file.path(td, "markers.tsv")
pop <- file.path(td, "popmap.tsv")
writeLines(
  c("#Number of markers: 1", "id\tsequence\tm1\tf1", "0\tAAAAAAAA\t10\t8"),
  tbl
)
writeLines(c("m1\tM", "f1\tF"), pop)
out <- file.path(td, "depth.tsv")
rsx_depth(tbl, pop, out, min_frequency = 0.25)
readLines(out)
#> [1] "Sample\tGroup\tReads\tMarkers\tRetained\tMin_depth\tMax_depth\tMedian_depth\tAverage_depth"
#> [2] "m1\tM\t10\t1\t1\t10\t10\t10\t10"                                                           
#> [3] "f1\tF\t8\t1\t1\t8\t8\t8\t8"                                                                
unlink(td, recursive = TRUE)
```
