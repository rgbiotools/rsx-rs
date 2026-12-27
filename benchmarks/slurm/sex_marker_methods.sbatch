#!/usr/bin/env bash
# RADSex and the rsx commands on real fish: one task for each species and design.
#
#   sbatch --export=ALL,RSX_REPO=$PWD benchmarks/slurm/sex_marker_methods.sbatch
#   pixi run -e benchmark summarise-sex-marker-methods  when all tasks are done
#
# The marker tables have to be in RSX_WORKDIR (benchmarks/literature-workdir), as
# literature_prepare_dataset.sbatch leaves them, with the assembly of
# benchmarks/known_sex_chromosomes.tsv as genome.fa. RSX_BIN, RADSEX_BIN and RSX_PYTHON name
# the programs.
#
#SBATCH --job-name=rsx-methods
#SBATCH --output=rsx-methods-%A_%a.out
#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=80G
#SBATCH --time=02:00:00
#SBATCH --array=0-29
#SBATCH --export=ALL

set -euo pipefail

cd "${RSX_REPO:-$PWD}"
if [[ -n "${RSX_PYTHON:-}" ]]; then
    python=("$RSX_PYTHON")
else
    python=("${PIXI_BIN:-$(command -v pixi || echo "$HOME/.pixi/bin/pixi")}" run -e benchmark python)
fi
species=(medaka cod tench notothenia carp ayu)
designs=(recorded shuffled library shallow planted)
task=${SLURM_ARRAY_TASK_ID:?submit as an array}

export OPENBLAS_NUM_THREADS=1
"${python[@]}" benchmarks/compare_sex_marker_methods.py run \
    --species "${species[task / 5]}" \
    --design "${designs[task % 5]}" \
    --workdir "${RSX_WORKDIR:-benchmarks/literature-workdir}" \
    --rsx "${RSX_BIN:-target/release/rsx}" \
    --radsex "${RADSEX_BIN:-benchmarks/tools/radsex-cpp/bin/radsex}" \
    --workers "$((SLURM_CPUS_PER_TASK / 4))" \
    --threads 4
