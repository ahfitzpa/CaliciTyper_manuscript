#!/usr/bin/env bash
#SBATCH --job-name=trunc_short
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=360
#SBATCH --output=logs/trunc_short_%j.out
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
# scripts/ below is this repository's; the tool's own scripts are run
# from "$TOOL/scripts/" so the two cannot be confused.
cd "$BENCH/benchmarking"
mkdir -p results
python scripts/truncation_loo.py \
  --out "$OUT"/truncation_loo_short.csv \
  --bootstraps 100 --min-support 70 --threads 16 --no-input-floor --lengths 80,100,120,140,160,172 --offsets 0
echo "=== DONE ==="
