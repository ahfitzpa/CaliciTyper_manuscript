#!/usr/bin/env bash
#SBATCH --job-name=cal_runtime
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=240
#SBATCH --output=logs/runtime_%j.out
set -uo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
# scripts/ below is this repository's; the tool's own scripts are run
# from "$TOOL/scripts/" so the two cannot be confused.
cd "$BENCH/benchmarking"
R=$BENCH/data/rivm_genogroup/rivm_all.fasta
echo "### host $(hostname)  $(date)  cpus=${SLURM_CPUS_PER_TASK:-?}"
# Real, GII-dominated input: what a surveillance user actually submits.
python scripts/benchmark_runtime.py --source "$R" \
    --sizes 1 4 96 --threads 1 4 16 \
    --out "$OUT"/runtime_rivm.tsv
# Bundled references (GI-heavy): reproducible by any user with no extra data.
python scripts/benchmark_runtime.py \
    --sizes 1 4 --threads 1 16 \
    --out "$OUT"/runtime_bundled.tsv
echo "### DONE $(date)"
