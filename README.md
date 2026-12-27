<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/branding/rsx-logo-dark.svg">
    <img src="assets/branding/rsx-logo.svg" alt="rsx" width="460">
  </picture>
</p>

`rsx` builds a marker depth table from demultiplexed RAD-seq reads and tests markers for association with two groups named in a population map. The commands follow [RADSex](https://github.com/RomainFeron/RADSex) (`process`, `distrib`, `signif`, `freq`, `depth`, `map`, `subset`) and extend them with `merge`, `pca`, `triage`, `dosage`, `cmh`, `carriage`, `assoc`, `sexcheck`, `windows`, `alleles`, `classify`, `discover`, `cite`, and `mcp`. The library crate is `rsxcore`. The binary is `rsx` (`rsx-cli`). Python bindings are the `pyrsx` package; R bindings are `rsxr`.

[![CI](https://github.com/rgbiotools/rsx-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/rgbiotools/rsx-rs/actions/workflows/ci.yml)
[![Formal](https://github.com/rgbiotools/rsx-rs/actions/workflows/formal.yml/badge.svg)](https://github.com/rgbiotools/rsx-rs/actions/workflows/formal.yml)
[![codecov](https://codecov.io/gh/rgbiotools/rsx-rs/graph/badge.svg)](https://app.codecov.io/gh/rgbiotools/rsx-rs)
[![DOI](https://img.shields.io/badge/BMC%20Bioinformatics-10.1186%2Fs12859--026--06628--4-blue.svg)](https://doi.org/10.1186/s12859-026-06628-4)
[![Documentation](https://img.shields.io/badge/docs-rsx.rgoswami.me-blue)](https://rsx.rgoswami.me)
[![Crates.io](https://img.shields.io/crates/v/rsx-cli?label=crates.io)](https://crates.io/crates/rsx-cli)
[![PyPI](https://img.shields.io/pypi/v/pyrsx)](https://pypi.org/project/pyrsx/)
[![EESSI 2026.06](https://img.shields.io/badge/EESSI-2026.06-brightgreen)](https://github.com/EESSI/software-layer/pull/1681)
[![MCP Server](https://img.shields.io/badge/MCP-rsx%20mcp-blueviolet)](https://rsx.rgoswami.me/howto/mcp.html)
[![Usage Stats](https://img.shields.io/badge/stats-live%20dashboard-informational)](https://rsx.rgoswami.me/stats.html)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

Runtime comparisons with C++ RADSex are in the published *BMC Bioinformatics* (2026) paper cited below. Command output matches RADSex when the same groups are given.

## Paper and reproduction

The paper is open access: Goswami and Goswami, *BMC Bioinformatics* (2026), https://doi.org/10.1186/s12859-026-06628-4. The workflow and results are archived at https://doi.org/10.5281/zenodo.20531538 (latest version). See [Reproducing the paper](https://rsx.rgoswami.me/howto/reproduce.html).

## Install

Rust 1.89 or newer (edition 2024). The published binary is 0.6.0.

### HPC (EESSI 2026.06 & EasyBuild)

`rsx` is available on European HPC systems via [EESSI](https://www.eessi.io/) (**2026.06** software stack, contributed by Ruhila Goswami in [`EESSI/software-layer#1681`](https://github.com/EESSI/software-layer/pull/1681) and [`easybuilders/easybuild-easyconfigs#26973`](https://github.com/easybuilders/easybuild-easyconfigs/pull/26973)):

```bash
source /cvmfs/software.eessi.io/versions/2026.06/init/bash
module load rsx/0.2.10-GCCcore-15.2.0
```

### crates.io

```bash
cargo install rsx-cli
```

### GitHub release

Pre-built binaries for Linux (x86_64 and aarch64) and macOS (x86_64 and arm64):

```bash
# https://github.com/rgbiotools/rsx-rs/releases
curl --proto '=https' --tlsv1.2 -LsSf https://github.com/rgbiotools/rsx-rs/releases/latest/download/rsx-cli-installer.sh | sh
```

### From source

```bash
git clone https://github.com/rgbiotools/rsx-rs.git
cd rsx-rs
cargo build --release
# binary: target/release/rsx
```

There is no binary for Windows, because minimap2 does not build with MSVC. Every command but `map` builds from source with:

```bash
cargo install rsx-cli --no-default-features
```

`map` is enabled by default on the CLI. The CUDA backend and parquet output are off unless requested:

```bash
cargo build -p rsx-cli --release --features cuda
cargo build -p rsx-cli --release --features parquet-io
```

A build that does not include the feature returns an error if you pass `--backend cuda` or `--output-parquet`. It does not panic.

### pixi

```bash
pixi run build
# or: pixi run -e dev build-portable
```

### Python

```bash
pip install pyrsx
```

The [Python README](rsx-python/README.md) documents `MarkerTable`, `TriageResult`, narwhals, and plotting. R bindings are in [rsx-r/README.md](rsx-r/README.md).

## Worked example

The commands below use the committed panel in `benchmarks/data/small`: ten gzipped FASTQ files (`ind1` through `ind10`), `popmap.tsv` (`ind1`–`ind5` are `M`, `ind6`–`ind10` are `F`), and `genome.fa`. Individual names are the filenames with the sequence extension removed, sorted lexicographically, so the depth columns are `ind1`, `ind10`, `ind2`, …, `ind9`.

```bash
rsx process -i benchmarks/data/small/reads -o markers.tsv -T 2 -d 5
```

`process` keeps a marker when at least one individual has depth `>= 5`. This panel writes 469 markers:

```text
#Number of markers : 469
id	sequence	ind1	ind10	ind2	ind3	ind4	ind5	ind6	ind7	ind8	ind9
0	AAAAATTCGAGATACCTTTTACCAGGCAGAGACAAAAGTTCGGATGACAGATATTCCAGTGACAAAAGAGACATCACCAAGTTAAAAATGGACTGTTATC	11	0	0	6	4	0	0	0	0	5
1	AAACATGAAGTTAACGTCTGCTCATGACACGCACGACTCGACAACTGGGGGTCGATGCACCAACGCCTCGGAGTGTTAAACGGTCCTACCAAAAAGGTGC	0	8	0	0	0	0	5	10	3	8
```

Frequency histogram (`freq` does not read the popmap). Frequency 0 is omitted:

```bash
rsx freq -t markers.tsv -o freq.tsv -d 5
```

```text
#source:rsx-freq;min_depth:5
Frequency	Count
1	51
2	97
3	131
4	115
5	52
6	20
7	2
8	1
9	0
10	0
```

Distribution of presence counts for groups `M` and `F`. The comment records the Bonferroni threshold `0.05 / 469`:

```bash
rsx distrib -t markers.tsv -p benchmarks/data/small/popmap.tsv \
  -o distrib.tsv -G M,F -d 5
```

```text
#source:rsx-distrib;min_depth:5;signif_threshold:0.00010661;correction:bonferroni;n_markers:469;n_tests:469;smallest_p:0.011412
M	F	Markers	P	CorrectedP	Signif	Bias
0	1	13	1	1	False	-0.2
0	2	18	0.429195	1	False	-0.4
0	3	18	0.167546	1	False	-0.6
0	4	26	0.0528075	1	False	-0.8
0	5	10	0.011412	1	False	-1
1	0	38	1	1	False	0.2
```

The full table has 35 cells (every pair with a defined test, including cells whose marker count is 0). None of them pass Bonferroni on this panel, and none can. `smallest_p` in the first line is the p-value of a perfect marker, in all individuals of one group and in none of the other. When it does not pass the corrected limit, `distrib`, `signif` and `triage` print a warning on stderr:

```text
warning: distrib: 469 markers were tested in 5 M and 5 F. A perfect marker, in all of one group and none of the other, reaches p = 0.011412 in the chi-squared test with Yates' correction, but a marker passes only below 0.00010661 (0.05 divided by 469 markers). No marker can pass, so finding none does not mean that the species has no sex chromosome. One perfect marker passes with at least 10 M and 10 F
```

`signif` with the default correction (`bonferroni`) and `--bayes` writes the header and no data rows:

```bash
rsx signif -t markers.tsv -p benchmarks/data/small/popmap.tsv \
  -o signif.tsv -G M,F -d 5 --bayes
```

```text
#source:rsx-signif;min_depth:5;signif_threshold:0.05;correction:bonferroni;test:chisq;n_markers:469;smallest_p:0.011412
id	sequence	ind1	ind10	ind2	ind3	ind4	ind5	ind6	ind7	ind8	ind9	Bayes_Factor	Posterior_SexLinked
```

`--correction none` keeps markers whose raw p-value is below 0.05. That run writes 10 data rows. The first is:

```bash
rsx signif -t markers.tsv -p benchmarks/data/small/popmap.tsv \
  -o signif-none.tsv -G M,F -d 5 --bayes --correction none
```

```text
#source:rsx-signif;min_depth:5;signif_threshold:0.05;correction:none;test:chisq;n_markers:469;smallest_p:0.011412
id	sequence	ind1	ind10	ind2	ind3	ind4	ind5	ind6	ind7	ind8	ind9	Bayes_Factor	Posterior_SexLinked
144	CAGGGATTGAACCACGGGCCTCCTCCGGAAAACGCATGGCAACGGTTCGCCATCTAGGTTCACGCCTGAGCTGTCTGTGACGCAGATTGCGGCTCGGTCT	0	8	0	0	0	0	6	8	6	6	77.0000	0.6433
```

Per-individual depth summary. `Retained` is the number of markers present in at least 75% of individuals (`--min-frequency`, default 0.75):

```bash
rsx depth -t markers.tsv -p benchmarks/data/small/popmap.tsv \
  -o depth.tsv
```

```text
Sample	Group	Reads	Markers	Retained	Min_depth	Max_depth	Median_depth	Average_depth
ind1	M	1451	299	207	0	17	4	4
ind10	F	1507	290	207	0	18	3	3
ind2	M	1468	296	207	0	25	3	3
ind3	M	1453	290	207	0	14	4	3
ind4	M	1438	303	207	0	13	4	3
ind5	M	1507	296	207	0	18	4	4
ind6	F	1489	293	207	0	22	3	3
ind7	F	1433	291	207	0	14	2	3
ind8	F	1476	282	207	0	16	3	3
ind9	F	1485	296	207	0	18	4	3
```

`triage` writes one row per retained marker (41 lines: comment, header, 39 markers). The first data row on this panel is class `bayes_factor_only`:

```bash
rsx triage -t markers.tsv -p benchmarks/data/small/popmap.tsv \
  -o triage.tsv -G M,F -d 5
```

```text
#source:rsx-triage;min_depth:5;signif_threshold:0.05;posterior_threshold:0.9;bayes_factor_threshold:10;prior_probability:0.01;linked_probability:0.9;n_markers:469;smallest_p:0.011412
id	sequence	Group1	Group1_Present	Group1_Total	Group1_Penetrance	Group2	Group2_Present	Group2_Total	Group2_Penetrance	Bias_Direction	Bias	P	CorrectedP	Bayes_Factor	Posterior_SexLinked	Strict_Call	Posterior_Call	Bayes_Factor_Call	Candidate_Class
1	AAACATGAAGTTAACGTCTGCTCATGACACGCACGACTCGACAACTGGGGGTCGATGCACCAACGCCTCGGAGTGTTAAACGGTCCTACCAAAAAGGTGC	M	0	5	0	F	4	5	0.8	F-biased	-0.8	0.0528075	1	12.8333	0.166919	false	false	true	bayes_factor_only
```

Sample-space PCA of the depth matrix, two components:

```bash
rsx pca -t markers.tsv -o pca/ -d 5 -r 2
```

`pca/summary.txt`:

```text
Streaming PCA of depth matrix
Markers: 469
Individuals: 10
Components: 2
Total variance: 55294.83
Significant PCs (broken-stick): 0

Top components:
  PC1: 0.1890 variance (18.9% cumulative, broken-stick null 0.2929)
  PC2: 0.1187 variance (30.8% cumulative, broken-stick null 0.1929)
```

`pca/eigenvalues.tsv`:

```text
component	eigenvalue	variance_fraction	cumulative
PC1	10451.027234	0.189005	0.189005
PC2	6560.780864	0.118651	0.307656
```

`pca/loadings.tsv` and `pca/sample_scores.tsv` have the same contents (`individual`, `PC1`, `PC2`, …).

Align markers to the bundled genome (`map` needs the `map` feature, which the default CLI build has):

```bash
rsx map -t markers.tsv -p benchmarks/data/small/popmap.tsv \
  -g benchmarks/data/small/genome.fa -o map.tsv -G M,F -d 5
```

```text
#source:rsx-map;min_depth:5;min_qual:20;min_freq:0.1;signif_threshold:0.00010661;bonferroni:true;n_markers:469;n_placed:469;n_identical:469;n_below_min_freq:0;n_no_hit:0;n_tied:0;n_below_min_qual:0
Contig	Position	Length	Marker_id	Bias	P	CorrectedP	Signif
chr3	2300	10000	0	0.2	1	1	False
chr1	8600	10000	1	-0.8	0.0528075	1	False
```

An unknown test name exits 1 and prints the accepted values. It does not panic:

```text
$ rsx signif -t markers.tsv -p benchmarks/data/small/popmap.tsv -o out.tsv -G M,F --test anova
error: signif: test 'anova' is not recognized. Accepted values: chisq (aliases: chi-squared, chi2), fisher (alias: fisher-exact), gtest (aliases: g-test, g)
```

`rsx --help` lists commands. `rsx <command> --help` lists that command's arguments and the columns it writes. `-h` is the short summary. `-V`, `--version`, and `-v` print the version and exit 0.

## Inputs

### Reads (`process -i`)

A directory of demultiplexed FASTA or FASTQ, optionally gzipped. Accepted extensions: `.fq`, `.fq.gz`, `.fastq`, `.fastq.gz`, `.fa`, `.fa.gz`, `.fasta`, `.fasta.gz`, `.fna`, `.fna.gz`. One file is one individual. `--threads` / `-T` must be at least 1. `--kmer-dedup` / `-k`, when set, must be at least 1; omit it to disable k-mer deduplication.

### Population map

One `individual<TAB>group` row per line. Blank lines are ignored. A line that does not have two columns is skipped and a warning is written to stderr. A popmap that names zero individuals is accepted: `depth` then leaves `Group` blank. `--groups` / `-G` takes exactly two non-empty names, for example `--groups M,F`. If the popmap contains exactly two groups, `distrib`, `signif`, `triage`, `subset`, and `map` can omit `--groups`.

### Marker depth table

Written by `process` and read by every later command:

```text
#Number of markers : N
id	sequence	<individual>	<individual>	...
<id>	<sequence>	<depth>	<depth>	...
```

The `#Number of markers` line is optional on input. The header must start with the columns `id` and `sequence`, then one column per individual. Depths are integers. `merge` saturates a summed depth at 65535.

## Outputs

| Command | File | Contents |
| --- | --- | --- |
| `process` | TSV | Marker depth table. Comment `#Number of markers : N`, then `id`, `sequence`, one column per individual. |
| `freq` | TSV | `#source:rsx-freq;min_depth:N`, then `Frequency` and `Count`. Frequency 0 is omitted. |
| `distrib` | TSV | Comment, then `<group1>`, `<group2>`, `Markers`, `P`, `CorrectedP`, `Signif`, `Bias`. `--bayes` appends `Bayes_Factor` and `Posterior_SexLinked` (four decimals). |
| `signif` | TSV or FASTA | The table gives the input header and the hits. `--bayes` appends the same two columns as in `distrib`. FASTA lists group names in sorted order. With `-G M,F` the header is `>id_F:<count>_M:<count>_p:<p>_pcorr:<pcorr>_mindepth:<d>`. Use table output for FDR. |
| `triage` | TSV | One row per retained marker: group counts, penetrance, bias, p, corrected p, Bayes factor, posterior, three boolean calls, and `Candidate_Class` (`strict+posterior`, `strict_only`, `posterior_only`, `bayes_factor_only`, `exploratory`). The strict call uses `signif_threshold / n_markers`. |
| `depth` | TSV | `Sample`, `Group`, `Reads`, `Markers`, `Retained`, `Min_depth`, `Max_depth`, `Median_depth`, `Average_depth`. |
| `subset` | TSV or FASTA | Depth table with a `#source:rsx-subset` comment, or FASTA as for `signif`. The default maxima are 9999, including for the total across all groups. Raise them for larger cohorts. |
| `merge` | TSV or Parquet | Each sample has one column, in order of first appearance. Depths for the same sample and sequence add up to a maximum of 65535. `--output-parquet` needs the `parquet-io` feature. |
| `pca` | directory | `eigenvalues.tsv`, `loadings.tsv`, `sample_scores.tsv` (same rows as `loadings.tsv`), and `summary.txt` (with broken-stick dimensionality). |
| `map` | TSV | Comment with the number of markers tested, placed, identical with the reference, and left out by reason, then `Contig`, `Position`, `Length`, `Marker_id`, `Bias`, `P`, `CorrectedP`, `Signif`. `--differences` appends `Differences`, the number of bases in which marker and reference differ. One row per marker with a single best alignment of mapping quality at least `--min-quality` (default 20). Minimum allele frequency default is 0.1. A table from `signif` or `subset` is corrected for all markers tested before its rows were chosen. |
| `dosage` | TSV | X/Z 2:1 depth-ratio & hemizygosity scan: `id`, `sequence`, `<group>_Present` and `<group>_MeanNormDepth` for both groups, `Log2FC`, `Welch_T`, `Welch_P`, `Welch_Q`, `MWU_P`, `LogBF_2to1`, `Dosage_Class`. |
| `cmh` | TSV | Population-stratified Cochran–Mantel–Haenszel test across strata (3rd column of the popmap, or `--strata`): `id`, `sequence`, `<group>_Present` for both groups, `Informative_Strata`, `CMH_Chi2`, `CMH_P`, `CMH_Q`, `Common_OR`, `BreslowDay_Stat`, `BreslowDay_DF`, `BreslowDay_P`, `Heterogeneous`. |
| `carriage` | TSV | Association with who *carries* a marker, for libraries that differ in depth or lose fragments: `{G}_Present`, `{G}_Carriers`, `Unsure`, `Depth`, `Log_OR`, `LR`, `P`, `CorrectedP`, `Q`, `Signif`, `Complete_LR`, `Complete_P`. |
| `assoc` | TSV | PC-adjusted Rao efficient score test correcting for population structure (`--pcs`): `id`, `sequence`, `<group>_Present` for both groups, `Bias`, `Score_U`, `Score_Var`, `Score_Chi2`, `Score_P`, `Score_Q`, `Unadjusted_P`, `Log10P_Delta`. |
| `sexcheck` | TSV | 3-component Directional Empirical Bayes EM. The system (`XY`, `ZW`, `<group>-heterogametic`, `bidirectional_sex_linked` or `undifferentiated`) goes to stderr and into the first line. `opposite_depths` lists cutoffs where the same samples support the other group. Check those warnings before interpreting `Status`. Each sample has one row with `Sample`, `Reported_Group`, `Inferred_Group`, `Status` (`concordant`, `discordant_swap`, `ambiguous`, `undetermined` or `unassigned`), `<group>_Markers_Present` for both groups, `LogLR_<group1>_vs_<group2>`, `Posterior_<group1>`, `One_Copy_Rate` (how often the individual shows a sequence of which it has one copy). |
| `windows` | TSV | `O(M)` sliding-window genomic SDR scanner over `map.tsv`: `Contig`, `Start`, `End`, `N_Markers`, `Mean_Abs_Bias`, `Max_Abs_Bias`, `Min_P`, `ACAT_P`, `ACAT_Q`, `Fisher_Stat`, `Fisher_P`, `Fisher_Q`, `Sum_Log10BF`, `Signif`. Comment lines hold the Kadane SDR peak of each contig. |
| `alleles` | TSV | Exact Hamming-1 pigeonhole gametolog SNP clustering: `Marker_A`, `Marker_B`, `Length`, `SNP_Pos`, `Allele_A`, `Allele_B`, `<group>_OnlyA`, `<group>_HetAB` and `<group>_OnlyB` for both groups, `Het_Bias`, `Het_P`, `Het_Q`, `Min_Allele_P`, `Pair_Class`. |
| `classify` | TSV | What kind of marker each sex-linked marker is, one row per marker: `id`, `sequence`, `<group>_Present` for both groups, `P`, `CorrectedP`, `Locus`, `Kind` (`YW-only`, `YW-version`, `YW-repeat`, `XZ-shared`, `XZ-linked`, `unlinked` or `unresolved`), `Kind_Posterior` and the probability of every kind, then the shares of the X and the Y that carry the marker, copies elsewhere, the nearest other version, and how many individuals of each group show which version. The [command reference](https://rsx.rgoswami.me/reference/commands.html) names every column. |
| `discover` | TSV | Unsupervised popmap-free parallel bitset LD sex-cluster discovery: `Sample`, `Inferred_Group`, `Score`, `Confidence`, `Cluster_Markers_Present`. `--markers-out` adds a table with `id`, `sequence`, `N_Present`, `Sign`, `Phi_To_Hub`. |
| `cite` | stdout or file | References for one command or `--all`, in `text` or `bibtex` format. The entries come from `citations.toml`. |
| `mcp` | stdio | Zero-dependency JSON-RPC 2.0 Model Context Protocol server exposing 19 tools, 4 docs resources, and 2 guided workflow prompts. |

Tests: `chisq` (aliases `chi-squared`, `chi2`; default), `fisher` (`fisher-exact`), `gtest` (`g-test`, `g`). Corrections: `bonferroni` (`bonf`; default), `fdr` (`bh`, `benjamini-hochberg`), `none` (`disabled`). Backend: `cpu` (default) or `cuda` (`gpu`).

`depth` chooses memory or an external sort from the file size (`--streaming-mode auto|memory|streaming`, `--streaming-threshold-bytes`). The median is the same in both modes. FDR `signif` stores one p-value per marker for Benjamini-Hochberg, then streams the table again. The other default paths stream the depth table.

## Run profiles

A profile is TOML with `schema_version = 1` and one `[run]` command. Flags on the command line override the profile. The hydrated profile is the values the calculation receives, including Bayesian prior shapes and the depth streaming policy.

```bash
rsx --profile examples/profiles/triage.toml \
  --write-hydrated-profile triage.hydrated.toml \
  --reproducibility-archive triage-reproducibility.zip
```

The reproducibility zip is created before input validation. A failed run updates that zip when profile resolution succeeded. The zip holds the input and hydrated TOML, the executable, the lockfile, build and run manifests, JSON Schema, a CycloneDX software bill of materials, citation and license files, and checksums. It does not hold analysis results or input datasets.

## Errors

Failures go to stderr as `error: ...` and exit 1. The message names the command, the path when a file could not be opened, and the accepted values when a flag is wrong. On this panel:

```text
error: process: n_threads must be at least 1 (CLI: --threads / -T)
error: process: kmer_dedup must be at least 1 when set (CLI: --kmer-dedup). Omit it to disable deduplication.
error: cannot open markers table /tmp/no-such-markers.tsv: No such file or directory (os error 2). Expected a TSV with an optional '#Number of markers : N' line and a header row 'id\tsequence\t<individual>...'
error: --groups requires exactly two non-empty group names separated by a comma, for example --groups M,F; got 1 (M)
error: backend cuda was requested, but this build does not include the cuda feature. Rebuild with `cargo build -p rsx-cli --release --features cuda`, or pass --backend cpu
```

When `--reproducibility-archive` is set, these errors are recorded on the archive after the message is printed.

## Documentation

Command reference, tutorials, project news, live adoption stats, and the memory table: https://rsx.rgoswami.me

- **Project News & Atom feed**: https://rsx.rgoswami.me/news.html (`feed.xml`)
- **Usage & Adoption Statistics**: https://rsx.rgoswami.me/stats.html (`_static/stats.json`, aggregated weekly by [Meerkat](https://github.com/TurtleTech-ehf/meerkat) with cookieless [Antics](https://antics.turtletech.us/) docs telemetry)
- **LLM Discovery**: https://rsx.rgoswami.me/llms.txt and https://rsx.rgoswami.me/llms-full.txt
- **MCP Server (`rsx mcp`)**: built-in stdio JSON-RPC 2.0 Model Context Protocol server (`"command": "rsx", "args": ["mcp"]` — 19 tools; pairs with [`ookcite-mcp`](https://ookcite.turtletech.us/) for DOI auditing; see https://rsx.rgoswami.me/howto/mcp.html)

Library docs for the current tree: `cargo doc --open -p rsxcore --no-deps`.

Paper: Goswami R, Goswami R. rsx: a high-performance streaming toolkit for RAD-seq sex determination. *BMC Bioinformatics* (2026). https://doi.org/10.1186/s12859-026-06628-4

Preprint: https://arxiv.org/abs/2606.06434

Reproduction archive, latest version: https://doi.org/10.5281/zenodo.20531538

Downstream of the marker table, [ChromSex](https://github.com/RuhiRG/ChromSex) computes sex-balanced Hudson / Weir and Cockerham FST, sex-specific heterozygosity, and genomic content around sex loci. [SexPCR](https://github.com/RuhiRG/SexPCR) screens sdY PCR primers against dissection sex.

## Citation

Cite the BMC Bioinformatics paper.

> Goswami R, Goswami R. rsx: a high-performance streaming toolkit for RAD-seq
> sex determination. BMC Bioinformatics (2026).
> https://doi.org/10.1186/s12859-026-06628-4

`CITATION.cff` is the machine-readable record (the paper, its reproducibility package on Zenodo, and RADSex). GitHub's "Cite this repository" button reads it and gives the paper.

RADSex: Feron et al., Molecular Ecology Resources 2021. https://doi.org/10.1111/1755-0998.13360

Reproducibility package (data and workflow, not the software), version cited in the paper: https://doi.org/10.5281/zenodo.20531539

### BibTeX

```bibtex
@article{goswamiRsxHighperformanceStreaming2026,
  title         = {rsx: a high-performance streaming toolkit for {RAD-seq} sex determination},
  author        = {Goswami, Rohit and Goswami, Ruhila},
  year          = {2026},
  month         = sep,
  journal       = {BMC Bioinformatics},
  publisher     = {BioMed Central},
  doi           = {10.1186/s12859-026-06628-4},
  url           = {https://doi.org/10.1186/s12859-026-06628-4},
  eprint        = {2606.06434},
  archivePrefix = {arXiv},
  primaryClass  = {q-bio.GN}
}
```

For the software itself (v0.6.0) cite the paper and name the [release tag](https://github.com/rgbiotools/rsx-rs/releases). Method-level citations for every command (24 [OokCite](https://ookcite.turtletech.us/)-verified references) are declared in `citations.toml` and exported via `rsx cite --all --format bibtex` (suppress runtime notices with `--no-cite`, `RSX_NO_CITE=1`, `NO_CITE=1`, or `RG_NO_CITE=1`). The reproducibility package (data and workflow) has its own DOI on Zenodo.

## Contributing

See `CONTRIBUTING.md`. Development uses pixi, conventional commits, and:

```bash
cargo fmt --all
cargo clippy --workspace -- -D warnings
cargo test --workspace
```

## License

GPL-3.0-or-later. See `LICENSE`.
