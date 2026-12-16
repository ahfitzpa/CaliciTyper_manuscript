#!/usr/bin/env bash
#SBATCH --job-name=cal_recomb
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=1-00:00:00
#SBATCH --array=0-12
#SBATCH --output=logs/recomb_%A_%a.out
# One array task per slow test. The previous single job hit its 8 h limit and
# was killed before pytest printed any failure detail, so two failures went
# unexplained; one test per task means a slow dataset cannot starve the others
# and each failure is written to its own log as it happens.
set -uo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export CALICITYPER_OPENRDP="${CALICITYPER_OPENRDP:-openrdp}"
export PYTHONPATH="${CALICITYPER_REPO:-../CaliciTyper}:${PYTHONPATH:-}"
export PYTHONUNBUFFERED=1
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
# scripts/ below is this repository's; the tool's own scripts are run
# from "$TOOL/scripts/" so the two cannot be confused.
cd "$BENCH/benchmarking"
mapfile -t TESTS < <(python -m pytest "$TOOL"/tests/test_recomb.py -m slow -q -p no:cacheprovider --co 2>/dev/null | grep '::')
T="${TESTS[$SLURM_ARRAY_TASK_ID]:-}"
if [ -z "$T" ]; then echo "no test at index $SLURM_ARRAY_TASK_ID"; exit 0; fi
echo "### $(hostname) $(date)"
echo "### task $SLURM_ARRAY_TASK_ID: $T"
python -m pytest "$T" -m slow -v -p no:cacheprovider --tb=long -rA --durations=0
echo "### exit $? $(date)"
