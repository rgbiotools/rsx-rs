# Process demultiplexed reads into a marker depth table

Process demultiplexed reads into a marker depth table

## Usage

``` r
rsx_process(input_dir, output_file, threads = 1L, min_depth = 1L)
```

## Arguments

- input_dir:

  Directory of demultiplexed FASTQ files.

- output_file:

  Path to write the marker depth table (TSV).

- threads:

  Number of worker threads.

- min_depth:

  Minimum depth for a marker to be retained.

## Value

The output path, invisibly.

## Examples

``` r
td <- tempfile("rsx_proc_")
reads <- file.path(td, "reads")
dir.create(reads, recursive = TRUE)
writeLines(c("@r1", "ACGTACGT", "+", "IIIIIIII"), file.path(reads, "m1.fq"))
writeLines(c("@r1", "TGCATGCA", "+", "IIIIIIII"), file.path(reads, "f1.fq"))
out <- file.path(td, "markers.tsv")
rsx_process(reads, out, threads = 1L, min_depth = 1L)
readLines(out)
#> [1] "#Number of markers : 2" "id\tsequence\tf1\tm1"   "0\tACGTACGT\t0\t1"     
#> [4] "1\tTGCATGCA\t1\t0"     
unlink(td, recursive = TRUE)
```
