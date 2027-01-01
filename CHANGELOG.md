# Changelog

All notable changes to rsx-rs are documented here.

## [Unreleased]

## [0.7.0] - 2026-12-31

### Changed
- Depend on `rgsafemath-core` 0.25 and replace the remaining `libm` base-2
  and base-10 logarithm calls in `assoc`, `dosage`, and `windows` with
  certified `rgsafemath_core` elementary kernels.
- Enforce `clippy.toml` `disallowed-methods` across library code to prevent
  uncertified host `f64` elementary math regressions.

## [0.6.0] - 2026-12-26

### Added
- The power guide gives the exact last test count at which a marker can
  pass Bonferroni correction. The 57,600 individual results and 5,144
  comparisons of carrier counts are available in `benchmarks/results`.
- The library-depth comparison includes a frog cross, wild samples and
  restricted label permutations. The nine fish screens report both
  selected markers and fitted markers, including runs with no hits.
- For an XY or ZW call, or its equivalent under other group names,
  `sexcheck` checks the same individuals at one, two, five and ten reads.
  `opposite_depths` lists any cutoffs that support the opposite group.
  Both `sexcheck` and `classify --sexcheck` warn about such a reversal.
- `signif`, `distrib` and `triage` tell when a study could not have found anything. The new
  field `smallest_p` at the end of the `#source` line is the p-value of a perfect marker, in every
  individual of one group and in none of the other. When it does not pass the corrected limit,
  a warning says how many markers were tested, which p-value a perfect marker reaches, and how
  many individuals of each group it needs. With 11 and 9 individuals and 311,313 markers no
  marker can pass with the default test, so zero hits say nothing about the species. The column
  names and the rows of the results do not change.
- `rsxcore::smallest_p`: the smallest p-value of each test for two group sizes, the number of
  tests among which it passes Bonferroni, the individuals needed for a number of markers, and
  the number of perfect markers that the false discovery rate needs.
- The FAQ answers "I found no marker. Does my species have no sex chromosome?" with a table of
  the animals needed.
- **Manual page on the statistics** (`docs/orgmode/explanation/statistics.org`): for the
  tests of one marker and of several populations, the corrections for many tests, the Bayes
  factor, the directional posterior and the EM of `sexcheck`, it has the question, the
  mathematics, the steps, an example to redo by hand, and the cases in which the method must
  not be used. `rsxcore/tests/test_statistics_page.rs` works out every example and compares
  it with the library and with the page.
- **When a GPU helps** (`docs/orgmode/explanation/benchmarks.org`): measurements of an A100 and
  an RTX 5070 with the time of each copy and of the calculation, next to the CPU of this
  version. The raw files are in `benchmarks/results`, and `benchmarks/plot_cuda_benchmarks.py`
  draws the figures from them. The older A100 file and its figures are gone.
- `benchmarks/sexcheck_panel_size.py` draws small panels from one table and asks `sexcheck` for
  their system. The table on the statistics page comes from it.
- `pixi run -e benchmark test-benchmarks` tests the benchmark scripts and compares the numbers
  of the manual with the raw results. CI runs it.
- `rsxcore::commands::pca::accumulate_gram_streaming` is public, so that a program can time or
  use the pass over the markers alone.
- **`map` counts the markers it leaves out (`rsxcore/src/commands/map.rs`)**:
  the comment line of the output states how many markers have a row
  (`n_placed`) and why the others do not: too few individuals
  (`n_below_min_freq`), no alignment (`n_no_hit`), several alignments with the
  same highest score (`n_tied`), or a mapping quality below `--min-quality`
  (`n_below_min_qual`).
- **`map --differences` (`rsxcore/src/commands/map.rs`)**: appends the number of
  bases in which marker and reference differ. A marker of the Y chromosome finds
  a place in the genome of a female wherever the X has another version of the
  same sequence, and the column tells such a place from one with the marker
  itself. The comment line counts the markers without a difference
  (`n_identical`).
- **`classify` (`rsxcore/src/commands/classify.rs`, `copy_model.rs`,
  `versions.rs`, `read_model.rs`)**: tells what kind of marker each sex-linked
  marker is. `signif` shows that one sex has a marker more often. `classify`
  finds the other versions of the same sequence in the depth table and gives the
  posterior probability that the marker is on the Y (or W) and the X (or Z)
  gives no reads there (`YW-only`), is the version that the Y has of a sequence
  on the X (`YW-version`), is one version of a repeat (`YW-repeat`), is on some
  X as well (`XZ-shared`), is linked to the X (`XZ-linked`), or is not linked to
  sex (`unlinked`). A marker without a clear answer is `unresolved`. The model
  takes the scatter of the reads, stray reads and sequencing errors from the
  table, allows for wrong labels of sex (`--label-error`), takes checked ones from
  `sexcheck` (`--sexcheck`, `--sexcheck-error`), allows for populations that
  differ (`--strata`), and states how sure the panel can be at best
  (`highest_yw_only`, `highest_yw_version`). It is also the MCP tool
  `rsx_run_classify`. The page "Kinds of Sex-Linked Markers" explains the model,
  and `scripts/classify_calibration.py` compares the stated probabilities with
  simulated tables.
- **`sexcheck` writes `One_Copy_Rate` (`rsxcore/src/commands/sexcheck.rs`)**: how
  often the reads of an individual show a sequence of which it has one copy. The
  comment line states the number of common markers behind it (`n_common_tags`).
- **`rsxcore::defaults` (`rsxcore/src/defaults.rs`)**: one public constant for the
  default of every setting. The command line, the MCP server and the Python module
  read them. Tests compare the help of every command with the command reference, and
  with the MCP tool and the functions of the R and the Python package where the
  command has them.
- **More parameters for the MCP tools (`rsx-cli/src/mcp.rs`)**: `linked_probability`
  and `min_informative` of `rsx_run_sexcheck`, `max_bucket_size` of
  `rsx_run_alleles`, `min_frequency`, `max_frequency` and `max_candidates` of
  `rsx_run_discover`, `kadane_baseline` of `rsx_run_windows`, `no_continuity` of
  `rsx_run_cmh`, and `panel_size` and `exposure_file` of `rsx_run_carriage`.
- `cargo bench -p rsxcore --bench bench_parser` prints the lines and bytes per second of each
  path of the table parser. `RSX_BENCH_TABLE` names another table.
- `benchmarks/thread_sweep.py` times `process` and the table commands at several numbers of
  threads and fails when a program writes other bytes in one of the runs.
- `scripts/perf/sample_shares.py` splits a sampling profile by source function, inlined
  functions included.
- The command reference says how to set the number of threads of each command.
- **What the commands find on known marker tables** (`docs/orgmode/explanation/power.org`):
  power and realised error of `signif`, `triage`, `cmh` and `carriage` by group size, read
  depth, share of carriers and design of the libraries, and in species with several types
  of the Y, relatives, two populations, wrong labels or no sex chromosomes. The page also has
  the smallest groups that can pass the Bonferroni correction, and the designs in which the
  posterior of `triage` is overconfident or a command fails.
- `benchmarks/compare_sex_marker_methods.py`: RADSex and the rsx commands on the same tables of
  six species, with the recorded sexes, with sexes in random order, and with planted markers.
- A simulated table with its truth in `rsx-cli/tests/fixtures/ground_truth`, which the tests of
  the commands read.

### Changed
- **Breaking, `rsxcore` with the feature `arrow-input`:** `ArrowSourceError` has the new
  variants `Convert`, `TextType`, `TextValue`, `DepthType` and `DepthValue`, and
  `ArrowMarkerSource::batches` gives ids and sequences as strings and depths as `UInt16`
  without nulls, whatever the types of the input. `source::text_column` reads a column of any
  string, number or dictionary type as text.
  `ArrowMarkerSource::from_batches` and `from_ipc_bytes` refuse columns of other types, such as
  booleans, dates and binary data, which were empty text or depths of 0.
- **`pyrsx`:** a depth in a DataFrame that is negative, fractional or infinite is an error that
  names the column and the row. It was changed without a message: -1 became 0 and 2.5 became 3.
  A depth above 65535 still counts as 65535, and a missing depth as 0.
- **`pyrsx`:** a depth stored as text is read as the number that it spells and then follows the
  same rule: `12`, `12.0` and `1e3` are 12, 12 and 1000, and blank text is a missing depth. Text
  that is no number, such as `NA`, is an error. All text but plain digits counted as 0.
- **`pyrsx`:** a fractional or infinite number in the column of ids or sequences is an error
  naming the column and the row. It was changed without a message: 6.5 became 7 and infinity
  became empty text. Store such numbers as strings to keep them as text.
- **`pyrsx`:** a popmap DataFrame with a missing or blank individual or group is an error naming
  the column and the row. Drop the rows without a group, or name the group.
- The release workflow installs `dist` from an archive with a pinned SHA256 and
  no longer runs a downloaded script.
- `CITATION.cff` gives the paper as the preferred citation, and lists the Zenodo
  record of the paper as data and not as an identifier of the software.
- **`cmh` applies the correction of Tarone (1985) to the Breslow-Day test**, as the notes for
  0.4.0 and the citations say. Up to now it wrote the plain sum. `BreslowDay_Stat` becomes a
  little smaller and `BreslowDay_P` a little larger when the differences between the strata do
  not cancel, so a marker close to `--heterogeneity-threshold` can lose its flag. The other
  columns stay the same.
- The example `benchmark_cuda_coverage` writes two times for one CPU core: `cpu_s` works out
  every marker anew, and `cpu_rsx_s` is the code of the commands. It does not write the name of
  the host.
- **`carriage` takes its numerics from `rgsafemath-core` as well
  (`rsxcore/src/exposure.rs`, `rsxcore/src/commands/carriage.rs`)**: logarithms,
  log-gamma, compensated sums, the factorisation of symmetric matrices and the
  orthogonal exposure factors.
- **Reanalyse marker tables when comparing with 0.5.0.** The exposure
  model in `carriage` checks support for each exposure factor after limiting the
  influence of extreme tags. A small set of tags with different copy
  numbers can otherwise look like a library effect. Individual estimates,
  p-values and membership of the hit list can all change.
- An exposure warning alone cannot diagnose lost markers. At balanced
  library sizes, ten fish of each sex and depth 20, one simulation in 20
  lost more than half the shared markers without the warning. Check
  library composition before interpreting an empty result. Turning off
  the exposure factors in a confounded design can produce many false positives.
- With one stratum for each of four Icelandic lakes, `carriage` has
  260 Bonferroni hits in 432,469 tests at five reads, including all 113
  hits of `signif`. Of 224 placed hits, 222 lie on LG28. With another
  22 individuals outside the comparison, the same groups have 259 and
  112 hits respectively in 476,751 tests.
- The six-species comparison at five reads gives 281 hits of `carriage`
  in medaka, 18 in cod, eight in tench, none in marbled rockcod, 79 in
  carp and 482 in ayu. The power guide reports where these markers lie
  and which comparisons have an independently known chromosome.
- The `carriage` output distinguishes the number of tests, markers
  eligible for the screen and markers fitted. It reports rare p-values
  relative to all tests and to the eligible markers. The number of fits
  can vary by more than thirtyfold between permutations of the same
  table. The command reuses work buffers and avoids the complete-linkage
  fit for markers that cannot be written.
- The library uses `rgsafemath-core` 0.13 for compensated sums, Gram
  matrices, elementary functions, the incomplete beta function and
  Student's t. The names in `rsxcore::eft` and `rsxcore::ozaki_ii`
  stay available. The base-2 and base-10 logarithms use `libm`.
  `rsxcore` computes the upper incomplete gamma ratio and beta quantiles.
- **Fisher's exact test starts at the observed table (`rsxcore/src/stats.rs`)** and stops
  where the rest is below the rounding. In groups of 200 it takes about a third of the time,
  in groups of a million 25 microseconds in place of 80 milliseconds. In groups of 10 to 20 it
  takes up to 0.3 microseconds longer. For groups of up to 40 the p-values agree with the ones
  of 0.5.0 to 1.5e-13.
- `scripts/mpmath/special_functions.py` calculates the reference values that the tests of
  the special functions read.
- **Rust 1.89 is the oldest version that builds rsx**, because `rgsafemath-core`
  needs it.
- Commands that read a marker table skip absent individuals eight bytes at a time. On full RAD
  tables of 7 and 29 million markers `signif`, `distrib`, `freq` and `depth` are 1.4 to 1.8 times
  as fast as v0.5.0 with one thread, and 1.1 to 1.4 times with 16. On a synthetic table with 97%
  of the depths above 0 the commands need between 8% fewer and 5% more cycles, and single paths of
  the parser read up to 16% fewer lines per second.
- `process` formats its table in windows while it writes, and no longer holds the whole text
  in memory. With one thread the largest memory falls by 18% and 30% on two RAD panels.
- Tables in Arrow and Parquet are filtered in parallel, also when the data come as one batch.
  The Arrow output of `triage` selects its rows in parallel like the file output.
- `benchmarks/simulate_ground_truth.py` simulates marker tables, runs the commands on them and
  counts their hits against the truth. It replaces a script whose results were constants. The
  subcommand `table` writes one table with the truth of every marker in a documented format.

### Fixed
- `sexcheck` checks depth at shared tags and matches libraries when the
  groups differ in expected detection. The header records the individuals
  used for discovery. Insufficient overlap yields no system call.
- `signif`, `distrib` and `carriage` retain the input test count across
  subsets. Corrected tests retain their compatibility floor. Uncorrected
  chi-squared, likelihood-ratio and Fisher tests preserve smaller tails.
- The `triage` help distinguishes strict calls, posterior calls, evidence
  by Bayes factor and the best exploratory row when nothing passes.
- Marker-table readers reject malformed text, duplicate sample names and
  unsupported Arrow columns. Partial input and failed writes propagate to
  the caller. Merging lanes of the same sample adds depth with saturation.
- The pinned thread benchmark measures workers with the requested CPU
  affinity even when the parent has set a fixed OpenMP team size.
- **`pyrsx`:** the index of a pandas DataFrame was read as one more individual, for example
  after a filter or `sort_values`, so `freq`, `depth` and `pca` counted one too many, and
  `set_index("id")` moved the ids to the end of the table. An index without a name is now
  dropped, and an index with a name, also each named level of a `MultiIndex`, gives the first
  columns, so `df.set_index("id")` is the same table as `df`. The same holds for a pyarrow table
  made from a pandas DataFrame, including a named range stored only in the schema.
  To preserve those identifiers when slicing an Arrow table, set
  `preserve_index=True` in `pyarrow.Table.from_pandas` before slicing. In a polars
  DataFrame, row labels are dropped and a named index stays where it is.
- **`pyrsx`:** other Python threads run while a DataFrame is read, and during `triage` and `pca`.
- **`pyrsx`:** a DataFrame is read in batches of 65536 rows, and the memory of a batch is freed
  when its depths are converted. For 1,000,000 markers of 60 individuals with `float64` depths the
  reader needs about 280 MB next to the data that it is given, where it needed about 1070 MB.
  The columns of a batch are converted in parallel.
- **`pyrsx`:** columns of some types in a DataFrame were read as empty text or as depths of 0
  without an error.
  - Categories of pandas and polars and string-view columns gave empty ids, sequences,
    individuals and groups. With a categorical group column, `depth` returned a blank `Group`
    for every individual, and `distrib`, `signif` and `triage` stopped with
    `Found 1 group(s) in popmap`. A categorical column of individuals stopped every command that
    takes a popmap with `duplicate individual ""`. They now give the same results as plain
    strings, and so do groups stored as 8-bit, 16-bit or floating-point whole numbers.
  - Depths stored as `float16` or as string views counted as 0, so the individual seemed to
    have no markers. They are now read.
  - A column of any other type, such as a group or a depth stored as `bool`, is an error that
    names the column and its type.
- **`pyrsx`:** in a popmap file that is used with a DataFrame, groups such as `true`, `1.5` or a
  date became empty, and `01` became `1`. They now keep their names.
- `benchmarks/check_literature_manifest.py` rejects an accession that is not a
  BioProject, also in a commented row, and `run_literature_benchmarks.py` skips
  commented rows.
- The manual said that the CUDA backend computes the chi-squared test only.
- The help of `sexcheck` and of its MCP tool said that it infers environmental sex
  determination. The answer `undifferentiated` means that too few markers follow the groups.
- **The MCP tools have the defaults of the command line (`rsx-cli/src/mcp.rs`)**. Six
  tools had others, so the same analysis gave other results through `rsx mcp`. Calls
  that leave these parameters out change:

  | Tool | Parameter | Before | Now |
  |---|---|---|---|
  | `rsx_run_dosage` | `min_frequency` | 0.5 | 0.25 |
  | `rsx_run_dosage` | `min_abs_log2fc` | 0.5 | 0.65 |
  | `rsx_run_cmh` | `heterogeneity_threshold` | 0.05 | 0.01 |
  | `rsx_run_windows` | `window_size` | 100000 | 500000 |
  | `rsx_run_windows` | `step_size` | 25000 | 100000 |
  | `rsx_run_discover` | `min_phi` | 0.6 | 0.7 |
  | `rsx_run_discover` | `min_cluster_size` | 5 | 3 |
  | `rsx_run_discover` | `max_candidates` | 20000 | 5000 |
  | `rsx_run_sexcheck` | `min_informative` | 5 | 3 |
  | `rsx_run_alleles` | `max_bucket_size` | 64 | 256 |

- **Defaults of the R and the Python package**: `rsx_triage()` of R and
  `TriageParams` of Python have `min_depth` 1 instead of 10, and `rsx_depth()` of R
  has `min_frequency` 0.75 instead of 0.5, as on the command line.
- **`map` on a table from `signif` or `subset` (`rsxcore/src/commands/map.rs`)**:
  `CorrectedP`, `Signif`, and `signif_threshold` use the number of markers
  tested before the rows were chosen, which both commands state in their comment
  line. The number of rows left in the table was used instead, so 100 markers
  chosen from 400,000 were corrected for 100 tests.
- **Help of `map`**: the markers file is a depth table. The help also named
  FASTA, which `map` does not read.
- **`sexcheck` for individuals with few reads (`rsxcore/src/commands/sexcheck.rs`)**:
  an absent marker counts as much as the reads of the individual allow. It
  counted in full before, so a male with few reads was called female with a
  probability near 1.
- **`cmh --strata` with a population map of three columns
  (`rsxcore/src/commands/cmh.rs`)**: the separate file replaces the third column.
  Every line of the map was skipped before, and the command ended with "Found 0
  group(s)".
- The upper tail of the chi-squared distribution in `windows` uses
  the regularized upper incomplete gamma function for more than two
  degrees of freedom. The tests cover large windows near the mean and
  small, representable tails. An infinite statistic has tail probability zero.
- The beta-binomial likelihood uses rising factorial ratios to retain
  precision with large counts or concentrated priors.
- The two-sided Student's t calculation uses the survival function
  directly. An infinite absolute statistic gives the reporting floor.
- **Fisher's exact test counts every table that is as likely as the observed one**: the test
  compares the two probabilities, and in groups of a million the rounding of the logarithms
  could take an equally likely table for a likelier one and leave it out, which was 0.6 % of
  the p-value. The CPU and the CUDA kernel now decide near ties with twice the digits.
- **Documentation of the output columns**: the tables of `dosage`, `cmh`,
  `assoc`, `sexcheck`, `windows`, `alleles`, and `discover` in the README and in the
  command reference name the columns that the commands write.
- `rsx process --kmer-dedup` could keep another tag in each run when several tags of a group
  had equally many reads. It keeps the first of them in the order of the table.
- An empty last column of a row counted as absent at `--min-depth 0`, while an empty column
  before it counted as present. Every column that the row has counts at that depth.
- `process` runs with the number of threads that it is given. In a program that ran another
  command first, such as a Python session, it used the threads of that command.
- `rsx process` ended without an error when the last bytes of the table could not be written.

## [0.5.0] - 2026-12-25

### Added
- **`rsx carriage`** (`rsxcore/src/commands/carriage.rs`, `rsxcore/src/exposure.rs`):
  tests whether two groups differ in who carries a marker when libraries differ
  in depth or in the fragments they keep. It learns the expected depth of a
  carrier from markers that nearly every individual shows, sums the likelihood
  over carriers and others, and reports a likelihood ratio, the expected carriers of
  each group, and a test against complete linkage. Individuals of neither group
  help to tell a marker that a library lost from a missing one. The first line of the
  result has the share of the difference between the groups that the libraries explain
  (`axes_explain`) and how many times as many markers as by chance have a low p-value
  without being hits (`excess`).   The command warns when one of them is high, since
  hits can then come from the library or from a family. Strata, a table of carriers, and
  the learned exposure are optional.
  Also available as the MCP tool `rsx_run_carriage`. The parts of the model come from
  Barnes et al. (2008), GATK-gCNV (2023) and RUV (2014), which `rsx cite` lists.

### Changed
- **Breaking, `rsxcore`:** `HydratedBayesProfile::digest_sha256` returns
  `Result<String, ProfileError>`, like `to_toml`.
- `stats::bayes_factor_2x2` returns NaN for a count above its group total, where it
  stopped the program.
- The packages build on arrow and parquet 60.2, pyo3 0.30 and zip 9.7. The oldest supported
  Rust stays 1.88. With the feature `arrow-input`, `rsxcore` takes `RecordBatch` in
  public functions, so callers need arrow 60 as well.

### Removed
- **Breaking, `rsxcore`:** `MarkersTableStream::iter`, which stopped the program when the
  table could not be read. `try_iter` returns the error.

### Fixed
- Numbers below 1e-308 came out as `infe-316` instead of `1.2e-316`, in every
  command that writes p-values.
- `rsx discover --min-cluster-size 0` stopped with an internal error when no two markers were
  linked.

### Security
- No advisory is known for the locked dependencies. The newer releases of zip, parquet and
  pyo3 correct defects in functions that rsx does not call, such as the extraction of archives.

## [0.4.2] - 2026-12-14

### Added
- **Compensated summation & error-free transformations (`rsxcore/src/eft.rs`)**:
  Knuth `two_sum`, FMA `two_prod_fma`, and Ogita-Rump-Oishi `Sum2` / `Dot2`
  compensated accumulators wired into ACAT, Fisher combination, Fisher exact
  online log-sum-exp, incomplete gamma series, CMH / Breslow-Day, logistic IRLS,
  Rao score tests, Empirical Bayes EM, `sexcheck` EM + parallel LLR fold-reduce,
  and `windows` / Kadane scoring.

### Fixed
- **Windows `STATUS_STACK_OVERFLOW` (`0xc00000fd`) in `rsx-cli` (`rsx-cli/build.rs`)**:
  set an 8 MB executable stack reserve (`/STACK:8388608` on MSVC,
  `-Wl,--stack,8388608` on GNU) matching Linux/macOS so debug and release builds
  of the 20-subcommand CLI never overflow Windows' 1 MB default stack.
- **Cancellation-free `1 - P` and `0.5 - P` numerics (`rsxcore/src/stats.rs`, `sexcheck.rs`, `pca.rs`)**:
  - `cauchy_combination_p` (ACAT): applies the Liu & Xie (2020) upper cap
    `1 - 1/k` to discrete `p == 1.0` entries (preventing a `-3.18e14` pole from
    drowning true signals), evaluates `tan((0.5 - p) * pi)` via `1 / tan(pi * p)`
    for `p < 0.25` and `-1 / tan(pi * (1 - p))` for `p > 0.75` (eliminating up to
    30% relative error near `p = 1e-13..1e-15`), and evaluates the positive tail
    via `atan(1 / t) / pi` instead of `0.5 - atan(t) / pi`.
  - `mann_whitney_u_test`: replaces `1 - sum(t^3 - t) / (n*(n^2 - 1))` with the
    exact non-negative complement `3*t_max^2*r + 3*t_max*r^2 + (r^3 - sum_{k!=max} t_k^3)`
    for sparse depth vectors.
  - `student_t_two_sided_p` / `betai_pair`: passes `(df/(df+t^2), t^2/(df+t^2))`
    directly and uses `ln_1p`.
  - `logistic_regression` & `RaoScoreNullModel`: cancellation-free `sigmoid_pair(eta)`
    for `(mu, 1 - mu)`.
  - `solve_breslow_day_expected_a`: Citardauq's cancellation-free quadratic roots
    near `OR = 1`.
  - `sexcheck`: computes `llr_absent` directly from integer absent counts
    `(total - g + 1) / (n + 2)` rather than `1.0 - p`.
  - `pca::jacobi_eigen`: Drmac-Veselic overflow-safe `jacobi_tangent` and
    scale-relative stopping tolerance `1e-15 * scale`.
- **MPI sequence output (`rsxcore/src/commands/process_mpi.rs`)**: unpacks 2-bit
  `PackedDnaKey` bytes via `unpack_2bit_into` and writes the exact filtered
  marker count to `#Number of markers`.
- **Python bindings (`rsx-python`)**: `batches_to_pyarrow_table` reads all
  `RecordBatch`es via `read_all()` instead of dropping batches 1..N;
  `_arrow_bytes_from` passes `autogenerate_column_names=True` when reading
  headerless popmap TSV paths so row 0 is not consumed as headers; multi-`#`
  comment headers are skipped in both Rust and Python TSV readers.
- **C API & R bindings (`rsxcore/src/c_api/*`, `rsx-r/src/rsxr.c`)**: validates
  `min_depth <= u16::MAX`, rejects invalid UTF-8 in `rsx_popmap_load`, and
  validates non-negative non-NA integers in `rsxr.c` before unsigned casts.
- **CLI, MCP, and parser hardening**: tightens top-level `-v`/`-V`/`--version`
  matching, fixes `--pcs` example flag and multi-`#` header inspection in
  `mcp.rs`, removes temporary zip files on failure in `repro_archive.rs`,
  validates full `DirectionalModel` priors in `distrib`/`signif`/`triage`,
  rejects trailing non-digits after overflow in `fast_parse_u16`, handles
  multi-`#` comments and markers literally named `"id"` in `MarkersTableStream`,
  rejects non-digit depths in `merge`, filters non-finite/out-of-range inputs in
  `assoc` covariates and `windows`, and saturates `Utf8` depths with checked
  individual count in `ArrowMarkerSource`.
- **Test suite**: un-ignored all 6 previously tracked bug tests (all verified
  passing) and added targeted regression tests for every fix.

## [0.4.1] - 2026-12-14

### Fixed
- **`rsx map` minimap2 DP alignment scoring (`rsxcore/src/commands/map.rs`)**:
  enabled `.with_cigar()` on `Aligner::builder().sr()` so minimap2 computes
  Smith-Waterman DP `alignment_score` and DP-based short-read MAPQ on every hit,
  and extracted `select_best_mapping()` with a `match_len` fallback. Previously,
  `mapping.alignment` was `None` for all hits, collapsing every primary and
  secondary score to `0` and causing `best_count != 1` to drop every
  uniquely-mapping marker (`MAPQ = 60`) that also had a lower-scoring secondary
  alignment (such as a diverged paralog or whole-genome duplication homeolog).
  Added unit and full-pipeline minimap2 regression tests verifying that primary hits
  with weaker secondary paralogs are retained while exact score ties remain
  rejected.
- **Rust 1.100 Clippy cleanliness**: resolved `clippy::chunks_exact_to_as_chunks`
  and `clippy::byte_char_slices` in `merge.rs`, `seq_reader.rs`, and
  `examples/benchmark_hpc_wave.rs`.

## [0.4.0] - 2026-12-14

### Added
- **7 novel sex-genomics analytical commands** (CLI + 17-tool `rsx mcp` server):
  - `dosage`: X/Z 2:1 depth-ratio and hemizygosity detector (Welch *t*-test, Mann-Whitney *U*, quasi-Poisson Bayes factor, and posterior classification).
  - `cmh`: population-stratified Cochran-Mantel-Haenszel test across strata (`popmap` 3rd column) with Tarone-corrected Breslow-Day odds-ratio homogeneity test.
  - `assoc`: PC-adjusted Rao efficient score test combining streaming PCA covariates with an IRLS logistic null model to control for cryptic population structure.
  - `sexcheck`: 3-component Directional Empirical Bayes EM inferring `XY`, `ZW`, `ESD`, or `undetermined` sex-determination systems and flagging sample sex swaps.
  - `windows`: `O(M)` sliding-window genomic SDR scanner over `map.tsv` with ACAT Cauchy combination, Fisher's method, and Kadane maximal-subarray peak boundaries.
  - `alleles`: exact Hamming-1 pigeonhole half-key 2-bit DNA gametolog SNP clustering to separate X/Y or Z/W allelic pairs from hemizygous insertions/deletions.
  - `discover`: unsupervised, popmap-free parallel bitset LD sex-cluster discovery (`--markers-out` optional).
- **OokCite-verified citations & Meerkat `citations.toml` stack**:
  - Added root `citations.toml` (`schema_version = 1`, 20 entries) validated via `meerkat check-cite` in CI (`.github/workflows/update_stats.yml`).
  - Audited `docs/source/references.bib` and verified all 10 new method DOIs with [OokCite](https://ookcite.turtletech.us/) (`rsxcore/src/citations.rs`, `rsx cite`, `--write-citations`).
  - Honored Meerkat universal opt-out environment variables (`RSX_NO_CITE`, `NO_CITE`, `RG_NO_CITE`) alongside `--no-cite` across all CLI commands.
- **Full Meerkat + cookieless Antics integration**:
  - Enabled live 30-day [Antics](https://antics.turtletech.us/) documentation metrics, top-pages table, and zero-JS widget in `meerkat.toml` (`[antics]` + `[output] sphinx_design = true`), and added cookieless `Code Copy` + `Outbound Link` event tracking in `docs/source/_templates/partials/extra-head.html`.
- **Built-in MCP server (`rsx mcp`)**: zero-dependency stdio JSON-RPC 2.0
  Model Context Protocol server in `rsx-cli` exposing 17 inspection and analysis
  tools (`rsx_version`, `rsx_inspect_popmap`, `rsx_inspect_markers_header`,
  `rsx_validate_profile`, `rsx_run_freq`, `rsx_run_depth`, `rsx_run_distrib`,
  `rsx_run_signif`, `rsx_run_triage`, `rsx_run_pca`, `rsx_run_dosage`,
  `rsx_run_cmh`, `rsx_run_assoc`, `rsx_run_sexcheck`, `rsx_run_windows`,
  `rsx_run_alleles`, `rsx_run_discover`), documentation resources, guided
  bioinformatics prompts, and documented pairing with `ookcite-mcp`.
- **Project News, Atom feed & live Usage Statistics page**: added
  `docs/orgmode/news.org` (`feed.xml`), `docs/orgmode/stats.org` backed by
  Meerkat (`meerkat.toml`) and a weekly SHA-pinned refresh workflow, documenting
  downloads (crates.io, PyPI, GitHub Releases), citations, Antics docs traffic,
  and HPC distribution.
- **HPC / EESSI & EasyBuild documentation**: documented `rsx` availability in
  the European Environment for Scientific Software Installations (**EESSI
  2026.06**, [`EESSI/software-layer#1681`](https://github.com/EESSI/software-layer/pull/1681),
  merged 2026-09-30) and **EasyBuild**
  ([`easybuilders/easybuild-easyconfigs#26973`](https://github.com/easybuilders/easybuild-easyconfigs/pull/26973),
  merged 2026-09-29), contributed by Ruhila Goswami (`@RuhiRG`) during the
  Trinity College Dublin EESSI hackathon.
- **SEO, LLM discovery & project health**: auto-generated `sitemap.xml`,
  Schema.org JSON-LD (`SoftwareSourceCode` + `ScholarlyArticle`), updated
  `llms.txt` / `llms-full.txt` / `context7.json`, root `codemeta.json`,
  `.github/dependabot.yml`, and `.github/ISSUE_TEMPLATE/config.yml`.

### Performance
- **HPC Wave 1A/1B (100% bit-exact parity across all 250+ tests)**:
  - Rolling 2-bit canonical k-mer minimizer LUT in `seq_reader.rs` (**139.8x** speedup on `kmer_hash`).
  - 256-entry 2-bit DNA unpack LUT (**10.8x** speedup on `unpack_2bit`).
  - Lazy `par_filter_map_presence` + parallel CPU `triage` (**5.16x** speedup on `triage`, **2.05x** on `signif`, **1.92x** on `subset`, **1.66x** on `distrib`, **1.40x** on `freq`).
  - Bulk LZ4 sort-merge in `merge` (**2.48x** speedup).
  - Flat contiguous `Vec<u32>` two-tier histogram in `depth` (**2.30x** speedup).
  - Sharded pre-filtered `process` pipeline (**2.28x** speedup).
  - L1-tiled 4-row-unrolled SYRK Gram accumulation in `pca` (**1.60x** speedup).

## [0.3.1] - 2026-12-13

### Changed
- **Lean `rsxcore` dependency tree (CRAN < 5 MB)**: disabled unused
  bzip2/lzma/zstd C backends in `needletail` (handling plain and gzipped
  FASTQ/FASTA directly via `flate2::read::MultiGzDecoder`) and replaced
  `tempfile` in `merge` with a lightweight RAII temp-dir helper (keeping
  `tempfile` optional for `arrow-input`), shrinking the vendored `rsxr` CRAN
  source tarball well below CRAN's 5 MB limit and removing `-lbz2 -llzma`
  linker requirements.
- **Automated crates.io publishing**: added `.github/workflows/crates.yml`
  (SHA-pinned) to publish `rsxcore` and `rsx-cli` on `v*` tags.

### Fixed
- **`rsx-cli` crates.io packaging**: staged reproducibility archive artifacts
  through `rsx-cli/build.rs` into `OUT_DIR` so standalone `cargo publish` and
  `cargo install rsx-cli` succeed outside the monorepo workspace.
- **CRAN offline vendoring & URLs**: skip monorepo `stage_rsxcore.sh` when
  building from a crates.io-vendored tarball, clean unpacked `vendor/` in
  `Makevars.in`, use `xz -9e` in `tools/vendor.sh`, and update `rsx-r` URLs
  to `https://github.com/rgbiotools/rsx-rs` and `https://rsx.rgoswami.me`.

## [0.3.0] - 2026-12-13

### Added
- **Exact slice arithmetic & Ozaki Scheme II**: `rsxcore::ozaki_exact`,
  `rsxcore::ozaki_ii`, and Sollya-certified panelled `ln(1 + t)` (`rsxcore::ln_reduced`)
  for exact Fisher's exact tests, integer-prior Bayes factors, and modular/SIMD
  Gram kernels, backed by Lean 4, Sollya 8.0, SymPy, and TLA+ proofs in `formal/`
  and `.github/workflows/formal.yml`.
- **PCA broken-stick dimensionality**: `stats::broken_stick_expectations` and
  `stats::broken_stick_significant_pcs` (Frontier 1976 / Jackson 1993), reported
  in `rsx pca` `summary.txt`.
- **R bindings (`rsxr` 0.2.0)**: `pca_markers()` verb on
  `marker_table`, real RAD-seq panel full-pipeline `testthat` tests,
  `RSXR_VENDOR_STAGED=1` CRAN offline vendoring, and updated CRAN/rOpenSci
  metadata (`DESCRIPTION`, `codemeta.json`, `CITATION.cff`, `inst/CITATION`,
  `NEWS.md`, `README.md`, vignette, MSRV `1.88.0`).
- **Property, CLI, and E2E tests**: `proptest` suites, clear CLI error
  messages, and `context7.json` / accurate `llms.txt` & `llms-full.txt`.

### Changed
- **depth**: replaced `Vec<Vec<u16>>` accumulation and external disk sort with
  a single-pass parallel two-tier exact `u16` histogram (`O(n_individuals)` RAM,
  zero temp files, exact mathematical median).
- **signif (FDR)**: replaced `O(n_markers)` p-value vector + `O(M log M)` sort
  with an `O(n_individuals^2)` contingency-lattice count histogram and exact
  `benjamini_hochberg_weighted`, using a presence-only Pass 1 on TSV tables.
- **pca**: upgraded parallel exact `u64` Gram accumulation to a sparse-adaptive
  outer product (`O(nnz^2)` on sparse RAD-seq rows, vectorizable dense path,
  formal overflow guard up to 4e9 markers).
- **stats & compute_backend**: precomputed `OnceLock` `lfact` lookup table and
  hoisted hypergeometric constants in `fisher_exact`; histogrammed LLR
  `empirical_bayes_em`; lazy-populated contingency lattices in CPU batch
  evaluators; zero-allocation presence-only `Marker` and per-thread Rayon
  `.fold().reduce()` in `MarkersTableStream`.
- **process**: deterministic sharded merge (`merge_counts_sharded`, TLA+
  model-checked) replacing `DashMap`, and trimmed unused `dashmap`/`ryu`/
  `env_logger` dependencies from `rsxcore`.
- **MSRV**: workspace and `rsxr` MSRV updated to Rust `1.88`.

### Fixed
- **Correctness audit**: reject malformed non-digit depth fields, guard `u32`
  contingency totals against overflow, reject duplicate sample IDs and tables
  wider than `u16::MAX`, handle `merge` inputs without `#Number of markers`
  comments, and wire `SubsetParams::output_bayes` and `MapParams::output_bayes`
  to emit `Bayes_Factor` and `Posterior_SexLinked`.
- **triage (Arrow)**: cap initial `StringBuilder` capacities so sparse calls do
  not over-allocate proportional to `n_markers`.
- **Docs & metadata**: fixed `docs/source/llms.txt` / `llms-full.txt`, updated
  `pyrsx` paper URL to *BMC Bioinformatics* DOI `10.1186/s12859-026-06628-4`,
  and synced all SHA-pinned GitHub Actions workflows.

## [0.2.10] - 2026-09-25

### Fixed
- **rsx-cli** carries the release version again. Its explicit version stayed
  at 0.2.6 through the 0.2.7, 0.2.8 and 0.2.9 tags, so `rsx --version`
  reported 0.2.6, and cargo-dist, which releases the packages whose version
  matches the tag, published no artifacts for those three tags.
- `Cargo.lock` matches the manifests again: workspace crates at the release
  version, and `hexf`, `hexf-parse` and `syn` 1.x, which nothing depends on
  any more, are gone. A `--locked` build of the 0.2.9 tag failed on the stale
  lock file.
- The committed C header (`rsxcore/include/rsx.h`, `rsx-r/src/rsx.h`) carries
  the release version.
- Python package, pixi manifest, Sphinx configuration and `CITATION.cff` carry
  the release version.

### Changed
- Citation files now point at the BMC Bioinformatics early-access article
  (https://doi.org/10.1186/s12859-026-06628-4). arXiv:2606.06434 remains the
  preprint.

## [0.2.9] - 2026-08-02

A build of the tag prints 0.2.6 for `rsx --version`.

### Added
- **stats**: `erfc_panelled`, a complementary error function on 24 centred
  panels with coefficients that are already doubles, for equal p-values on every
  platform. No command calls it; `chi_squared_p` stays with `libm`.

### Removed


- The single degree-40 Sollya fit across [0, 6], its coefficient table, the
  Horner helper, and the `hexf` dependency. The 8.22e-17 it carried bounds
  the mathematical polynomial. Fitted in the raw variable across the whole
  interval, its Horner intermediates reach 6^40 ~ 1.3e31, so round-off buried
  the approximation: it left the bound at t ~ 0.36 and returned negative values
  from t ~ 4, which a probability cannot be. It had no test and no caller.

### Changed


- `tests/test_precision.rs` asserts the active path tracks `erfc` to 1e-15 and
  stays inside [0, 1] across the same range the polynomial was fitted on.

## [0.2.8] - 2026-07-29

The version that the paper names. Only the tag exists: there are no binaries,
and no packages on crates.io or PyPI. A build of the tag prints 0.2.6 for
`rsx --version`.

### Changed
- **Association tests on the CPU**: choose the test once for each batch and not
  for each marker. Over ten million markers the batch call took 1.94 times as
  long as the scalar test, and now takes 1.10 times as long. Speedups of a
  device that were measured against the batch call of 0.2.7 are therefore too
  high.
- `rsxcore/examples/benchmark_cuda_coverage.rs` adds the times of both transfer
  directions for the kernels of the association tests and of the Bayesian
  columns. For the Gram matrix it measures only the total.

## [0.2.7] - 2026-07-29

Only the tag exists: there are no binaries, and no packages on crates.io or
PyPI. A build of the tag prints 0.2.6 for `rsx --version`.

### Added
- **CUDA backend** (optional `cuda` feature, `--backend cuda`): `signif` with the
  chi-squared, Fisher and G-test and with the columns of `--bayes`, `triage` with
  its p-value, Bayes factor and posterior, and the Gram matrix of `pca`. The
  kernels are compiled for the compute capability of the device that runs them.
  A run without a device stops with an error and does not fall back to the CPU.
  `rsxcore/examples/benchmark_cuda_coverage.rs` prints the times of every
  repetition with the name of the device.
- **Run profiles**: `--profile FILE` reads a whole invocation from TOML, flags on
  the command line win, and `--write-hydrated-profile FILE` writes the resolved
  one before the analysis. `pyrsx` has the same models and their JSON Schema.
- **`--reproducibility-archive FILE`**: a zip archive that is written before the
  analysis and completed after it, also when the run fails. It holds the
  profile, the lock files, a software bill of materials, and the SHA256 of every
  member and of the executable.
- **Bayesian model**: the prior, the prevalences, the direction weight, and the
  Beta shapes of `distrib`, `signif` and `triage` are options on the command
  line, in Python, in R and in the C API. The prevalence of the posterior can be
  fixed or follow a Beta distribution.
- **depth**: `--streaming-mode` and `--streaming-threshold-bytes`.

### Fixed
- **depth**: exact and streaming modes report the mathematical median for even
  sample counts by averaging the two middle depths; half-integer medians are
  preserved in TSV output.
- **distrib**: FDR counts every marker as one test, and no longer every cell of
  the table.
- **triage**: preserve the strongest marker as an explicitly non-call
  `exploratory` row when every marker falls below the configured strict,
  posterior, and Bayes-factor thresholds.
- **pyrsx**: `MarkerTable.triage` uses the `signif_threshold` that it is given,
  and for a table in memory also the `bayes_factor_threshold`. Up to 0.2.6 it
  took 0.05 and 10 in their place, so the same script can call other markers.
  The first package on PyPI with this fix is 0.2.10.

### Changed
- The `mpi` feature takes `mpi` 0.8.2 from crates.io, which knows the status
  fields of OpenMPI 5, in place of a branch of its repository.
- `rsxcore/include/rsx.h` is part of the repository.

## [0.2.6] - 2026-07-06

Correctness and robustness patch (process table metadata and error handling,
`signif` thresholds/FDR streaming, C FFI UTF-8 validation, write-error
propagation, `distrib` flag parity) plus full-suite nextest in CI. The
reproducibility package of the paper (data and workflow) keeps its DOI,
`10.5281/zenodo.20531538`. Its first version (`10.5281/zenodo.20531539`) was
made with 0.2.3, and the fixes of `process`/`min_depth` and FDR below can
change its outputs.

### Fixed
- **process**: `#Number of markers` header matches rows retained after
  `min_depth`; fail the run if any individual input file errors; deterministic
  row order by packed sequence key.
- **signif**: compare p-values in `f64` (no `f32` cast); FDR stores p-values
  only then re-streams (two table passes); reject FASTA+FDR *before* truncating
  the output path; propagate write errors.
- **C API**: reject non-UTF-8 C strings with `RSX_INVALID_PARAMETER` (never map
  to empty path/group).
- **stats**: Fisher documented and tested as two-sided (density method);
  `g_test`/`fisher_exact` return `p=1` on invalid tables; `group_bias` safe on
  empty groups.
- **triage / subset / map**: propagate output write failures instead of
  discarding `io::Result`.

### Added
- **distrib** CLI: `--test`, `--correction`, `--bayes` (parity with Python/R);
  cell-grid FDR and optional Bayes columns; document that Bonferroni still uses
  `n_markers` (RADSex-compatible) while FDR uses the cell grid.
- **pca**: also emit `sample_scores.tsv` (same matrix as legacy `loadings.tsv`).
- **CI / dev**: `cargo-nextest` wired in pixi and GitHub Actions for the full
  `rsxcore` suite (lib + pipeline + precision); `.config/nextest.toml`.
- Docs site: `sphinxcontrib-bibtex` + `docs/source/references.bib`; README
  memory claims and architecture mmap narrative corrected.

### Changed
- Integration tests use unique `tempfile` directories (nextest-safe).
- k-mer dedup wording: min-hash LSH, not "majority".

## [0.2.5] - 2026-07-01

Corrective lockstep cut superseding the broken `0.2.4` publish. crates.io
cannot replace a version once uploaded, so `rsxcore`/`rsx-cli` `0.2.4` are
yanked and this release is the CI-clean source of truth.

### Changed
- **Median**: exact upper-median via `select_nth_unstable_by` (no full sort of
  the depth vector); order-stat identity checked with Lean and an independent
  SymPy/quickselect validator (`proofs/lean/MedianSelect`,
  `scripts/sympy/median_select_proof.py`).
- **Fisher / signif**: online log-sum-exp accumulation (single pass, no second
  materialised log-prob buffer).
- **TSV parse**: `fast_parse_u16` for depth cells on the hot path.
- **Depth**: min/max without an extra full sort before the median selection.
- **PCA**: streaming Gram contraction (`accumulate_gram_streaming`) with a
  sparse rank-1 microbench path; dense panel path kept for typical RAD panels.
- **Bitset**: unrolled popcount on masked words for triage/signif masks.
- **Frequency (Arrow)**: columnar tile histogram path for marker streams.
- **Packaging**: `rsx-cli` depends on `rsxcore` `0.2.5` in lockstep (the
  yanked `rsx-cli` `0.2.4` on crates.io still required `rsxcore` `^0.2.3`
  while `rsxcore` `0.2.4` had already been published from a failing commit).

### Fixed
- Sphinx/Shibuya docs: code-fence whitespace (unwrap `data-line` / force
  inline tokens), single frame on `pre` blocks (override theme `display:grid`),
  and readable token colours on dark backgrounds (custom.css after doxyrest;
  inherit doxyrest keyword styles).
- Docs linkcheck (lychee) and org-to-RST conversion issues for the published site.
- `cargo fmt` and `clippy -D warnings` cleanups that landed after the
  mistaken `v0.2.4` tag (`checked_div` in depth averages, infallible `Ok`
  return in frequency, PCA doc/`GramStreamingAcc` type alias, Arrow source
  formatting).

### Added
- rOpenSci-oriented **rsxr** scaffolding and monorepo-aware pkgcheck CI (package
  remains at 0.1.0 pending software-review submission).
- Language-bindings matrix and readcon-core-aligned docs flourish on the site.

## [0.2.4] - 2026-07-01

YANKED on crates.io and superseded by `0.2.5`. The `v0.2.4` tag pointed at
`db230c6` (`chore(release): 0.2.4`) before the `rustfmt`/`clippy` fixes on
`main`, so CI never passed on that commit; `rsxcore` `0.2.4` was published
from it while `rsx-cli` `0.2.4` still depended on `rsxcore` `^0.2.3`.

## [0.2.3] - 2026-06-04

### Added
- Accompanying preprint: Goswami R, Goswami R. rsx: A high-performance
  streaming toolkit for RAD-seq sex determination. arXiv:2606.06434 (2026).
  https://arxiv.org/abs/2606.06434 (submitted to BMC Bioinformatics).
  Reproducibility package (data and workflow): https://doi.org/10.5281/zenodo.20531538 ,
  first version https://doi.org/10.5281/zenodo.20531539 .

### Fixed
- Prior-sensitivity heatmap now picks the cell annotation colour by value
  (white on the dark high-count cells, near-black on light cells) so the
  counts stay legible across the full fill range.

## [0.2.2] - 2026-06-04

### Fixed
- Retained the `depth` command rows in the literature speedup summary and pairs
  tables, so the reproducibility workflow regenerates all 56 paired command/
  dataset/depth timings reported in the paper instead of dropping the `depth`
  rows.

## [0.2.1] - 2026-06-03

### Fixed
- Hardened TSV result handling so Python bindings preserve core command headers
  and load core TSV outputs through Arrow-compatible readers.
- Guarded Python extension rebuilds against stale artifacts when switching Pixi
  environments.
- Aligned the Python package metadata with the `0.2.1` release version.
- Rejected malformed `--groups` CLI values instead of falling back without notice to
  popmap group auto-detection.
- Made benchmark manifests tolerant of comments and added ENA FASTQ retry logic
  for literature benchmark downloads.

### Added
- Reproducibility package validation for the tracked benchmark payloads,
  including the Python build helper needed by archive users.
- Focused regression coverage for source parity fixtures and Python benchmark
  package layout.

## [0.2.0] - 2026-06-03

### Added
- **`rsx pca` command**: streaming PCA/Tucker mode-2 decomposition of the
  depth matrix. Computes Gram matrix X^T X streaming (O(n_ind^2) memory),
  eigendecomposes for exact Tucker mode-2 factors. Use cases: sex signal
  detection, sample QC, population structure analysis.
  SymPy derivation: `scripts/sympy/tucker_covariance_proof.py`.
- **Sparse external sort for depth**: only non-zero depths sorted (zeros
  tracked by count), 3.3x I/O reduction for 70% sparse RAD-seq data.
  SymPy derivation: `scripts/sympy/sparse_median_proof.py`.
- **Bounded-memory streaming for ALL commands.** No command accumulates
  O(n_markers) data in memory regardless of input size.
  - signif/subset: two-pass streaming with Bonferroni count in pass 1
  - map: two-pass (count then align+write)
  - depth: exact median via external sort for files > 2GB, auto-detected
  - merge: external sort with lz4 temp files + k-way merge
- External sort-merge for `merge` command: bounded-memory (~500MB) merge
  of 75M+ unique sequences using chunked sort + lz4 temp files + k-way merge.
  Fixes OOM on large RAD-seq datasets (25GB+ input).
- `--buffer-size` flag for merge command to tune memory/temp-file tradeoff.
- `--output-parquet` flag for merge: Parquet output with ZSTD compression
  (feature-gated behind `parquet-io`).
- 2-bit DNA packing: 100bp sequences stored as 26 bytes (4x compression).
  Used in both `process` and `merge` commands.
- DashMap concurrent merge in `process` command (for >= 8 individuals).
- Optional MPI support for `process` command (`--features mpi`).
- Feature-gated minimap2: `map` feature (default on) allows Windows builds
  without minimap2 for all other commands.
- Workspace package version inheritance in root Cargo.toml for consistent
  versioning across crates.

### Changed
- Merge command input files are now positional arguments (glob-friendly):
  `rsx merge -o out.tsv file1.tsv file2.tsv` instead of `-i file1 file2`.
- Merge stores depths as `u16` instead of `String` (memory reduction).
- signif/subset are ~30% slower on large data due to two-pass overhead,
  but use O(n_individuals) memory instead of O(n_markers).
- Python package version aligned to 0.2.0 (was 0.1.0); Sphinx release and
  all Cargo crates now consistently 0.2.0 via workspace.package.

## [0.1.0] - 2026-04-06

### Added
- All 7 RADSex commands: process, distrib, signif, depth, freq, map, subset.
- Exact matching TSV output to C++ RADSex (when groups specified explicitly).
- 2.6x faster than C++ RADSex across all benchmarks.
- Bitset + popcount group counting (no HashMap in hot path).
- mmap zero-copy I/O for markers table parsing.
- SymPy-derived erfc identity for chi-squared CDF (eliminates gamma function).
- Sollya degree-40 minimax polynomial for GPU erfc (via `hexf!` macro).
- Three-tier parsing: fast (min_depth=1, skip id+seq), medium, full.
- minimap2 alignment (replaces BWA-MEM).
- Parallel file processing via rayon.
- C API via cbindgen for R/Python/C++ integration.
- Cross-platform releases: Linux (x86_64, aarch64), macOS (x86_64, arm64).
- ASV benchmarks with CI regression detection.
- 49 tests (31 unit + 9 integration + 9 precision).
- Orgmode documentation with Sphinx export.
- SymPy derivation scripts and Sollya minimax scripts.

### Performance (vs C++ RADSex v1.2.0)
- Overall: 2.6x faster
- distrib: 4.0x
- depth: 4.2x
- process: 2.8x (rayon parallel)
- map: 2.1x (minimap2)
