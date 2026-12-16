#!/usr/bin/env bash
#SBATCH --job-name=trunc_sapo
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=120
#SBATCH --output=logs/trunc_sapo_%j.out
# Sapovirus 150-1200 nt truncation leave-one-out benchmark.
set -euo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
cd "$BENCH/benchmarking"
mkdir -p results
echo "### host $(hostname) $(date)"
echo "### commit $(git rev-parse --short HEAD)$(git diff --quiet || echo ' (+uncommitted changes)')"
python scripts/truncation_loo_sapovirus.py \
  --out "$OUT"/truncation_loo_sapovirus.csv \
  --bootstraps 20 --threads "${SLURM_CPUS_PER_TASK:-16}"
echo "### DONE $(date)"
