#!/usr/bin/env bash
#SBATCH --job-name=recomb_t3
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=1-00:00:00
#SBATCH --array=0-12
#SBATCH --output=logs/recomb_t3_%A_%a.out
# Recombination validation on Zhao et al. 2024 Table 3 (12 recombinants + 1 negative control).
# Summarise after completion: python scripts/validate_recombination_table3.py --summarise --out-dir "$OUT"/recomb_table3
set -uo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export CALICITYPER_OPENRDP="${CALICITYPER_OPENRDP:-openrdp}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
export PYTHONUNBUFFERED=1
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
cd "$BENCH/benchmarking"
echo "### host $(hostname) $(date) | task ${SLURM_ARRAY_TASK_ID} | commit $(git rev-parse --short HEAD)"
# stagger the GenBank fetches so thirteen tasks do not hit NCBI at once
sleep $(( SLURM_ARRAY_TASK_ID * 4 ))
python scripts/validate_recombination_table3.py \
    --index "${SLURM_ARRAY_TASK_ID}" \
    --out-dir "$OUT"/recomb_table3 \
    --threads "${SLURM_CPUS_PER_TASK:-8}"
echo "### exit $? $(date)"
