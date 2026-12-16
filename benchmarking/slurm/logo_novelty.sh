#!/usr/bin/env bash
#SBATCH --job-name=logo_novel
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=120
#SBATCH --output=logs/logo_novel_%j.out
set -uo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
# scripts/ below is this repository's; the tool's own scripts are run
# from "$TOOL/scripts/" so the two cannot be confused.
cd "$BENCH/benchmarking"
echo "### host $(hostname) $(date) | commit $(git rev-parse --short HEAD)"
python scripts/logo_novelty.py --out "$OUT"/logo_novelty.csv
echo "### DONE $(date)"
