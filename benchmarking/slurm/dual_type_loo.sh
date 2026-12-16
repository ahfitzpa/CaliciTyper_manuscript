#!/usr/bin/env bash
#SBATCH --job-name=dual_loo
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=180
#SBATCH --output=logs/dual_loo_%j.out
#
# End-to-end leave-one-out validation of the sapovirus dual type: each
# reference removed from BOTH regions, typed in both, the dual type composed
# and scored. The components were validated separately; the composed call
# never was.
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
python scripts/dual_type_loo.py --out "$OUT"/dual_type_loo.csv \
    --threads "${SLURM_CPUS_PER_TASK:-16}" --bootstraps 100
echo "### DONE $(date)"
