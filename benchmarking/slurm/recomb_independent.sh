#!/usr/bin/env bash
#SBATCH --job-name=recomb_indep
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=1-00:00:00
#SBATCH --array=0-19
#SBATCH --output=logs/recomb_indep_%A_%a.out
# Independent 20-control recombination validation (6 NoV + 4 SaV recombinants, 4 concordant, 6 simulated).
# Summarise: python3 benchmarking/scripts/validate_recombination_independent.py --summarise --out-dir "$OUT"
set -uo pipefail

export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export CALICITYPER_OPENRDP="${CALICITYPER_OPENRDP:-openrdp}"
export PYTHONPATH="${CALICITYPER_REPO:-../CaliciTyper}:${PYTHONPATH:-}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
export PYTHONUNBUFFERED=1

TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs/recomb_independent

mkdir -p "$OUT" "$BENCH/logs"
cd "$BENCH/benchmarking"

# Stagger array tasks to stay below NCBI E-utilities rate limits (3 req/s).
sleep $(( ${SLURM_ARRAY_TASK_ID:-0} * 4 ))

python3 scripts/validate_recombination_independent.py \
    --index "${SLURM_ARRAY_TASK_ID}" \
    --out-dir "$OUT" \
    --threads "${SLURM_CPUS_PER_TASK:-8}"
