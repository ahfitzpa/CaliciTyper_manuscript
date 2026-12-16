#!/usr/bin/env bash
#SBATCH --job-name=bench_sapo
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=120
#SBATCH --output=logs/bench_sapo_%j.out
# Sapovirus genotyping benchmark (Zhao 2024 distance ranges + RIVM VP1 comparison).
set -euo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
cd "$BENCH/benchmarking"
mkdir -p "$OUT"/benchmark_sapovirus
echo "### host $(hostname) $(date)"
echo "### commit $(git rev-parse --short HEAD)$(git diff --quiet || echo ' (+uncommitted changes)')"
python scripts/benchmark_sapovirus.py \
  --rivm-fasta $BENCH/data/rivm_genogroup/rivm_all.fasta \
  --out-dir "$OUT"/benchmark_sapovirus \
  --loo "$OUT"/truncation_loo_sapovirus.csv \
  --threads "${SLURM_CPUS_PER_TASK:-16}"
echo "### DONE $(date)"
