#!/usr/bin/env bash
# Simulated tables with known carriers: every design and seed, in one job array.
#
#   sbatch --export=ALL,RSX_REPO=$PWD benchmarks/slurm/ground_truth.sbatch
#   pixi run -e benchmark summarise-ground-truth        when all tasks are done
#
# RSX_BIN names the program (target/release/rsx), RSX_PYTHON a Python with numpy instead of the
# Pixi environment, and RSX_SEEDS the number of tables for each design. Any size of the array
# covers the whole work, because each task takes its share by its number. To send some tasks of
# an array again, give their numbers to --array and the size of the first array as RSX_TASKS.
#
#SBATCH --job-name=rsx-ground-truth
#SBATCH --output=rsx-ground-truth-%A_%a.out
#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --array=0-15
#SBATCH --export=ALL

set -euo pipefail

cd "${RSX_REPO:-$PWD}"
rsx=${RSX_BIN:-target/release/rsx}
if [[ -n "${RSX_PYTHON:-}" ]]; then
    python=("$RSX_PYTHON")
else
    python=("${PIXI_BIN:-$(command -v pixi || echo "$HOME/.pixi/bin/pixi")}" run -e benchmark python)
fi
if [[ ! -x "$rsx" ]]; then
    echo "$rsx not found; submit benchmarks/slurm/rsx_release_build.sbatch first" >&2
    exit 2
fi

# Each worker holds one table, and one core is enough for a run of rsx
export OPENBLAS_NUM_THREADS=1
"${python[@]}" benchmarks/simulate_ground_truth.py run \
    --rsx "$rsx" \
    --task "${SLURM_ARRAY_TASK_ID:?submit as an array}" \
    --tasks "${RSX_TASKS:-${SLURM_ARRAY_TASK_COUNT:?}}" \
    --seeds "${RSX_SEEDS:-20}" \
    --workers "$SLURM_CPUS_PER_TASK" \
    --threads 1
