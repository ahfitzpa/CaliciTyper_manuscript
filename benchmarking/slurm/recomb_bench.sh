#!/usr/bin/env bash
#SBATCH --job-name=cal_recomb
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=480
#SBATCH --output=logs/recomb_bench_%j.out
set -uo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export CALICITYPER_OPENRDP="${CALICITYPER_OPENRDP:-openrdp}"
export PYTHONPATH="${CALICITYPER_REPO:-../CaliciTyper}:${PYTHONPATH:-}"
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
# scripts/ below is this repository's; the tool's own scripts are run
# from "$TOOL/scripts/" so the two cannot be confused.
cd "$BENCH/benchmarking"
echo "### host $(hostname)  $(date)  openrdp=$CALICITYPER_OPENRDP"
echo "### sapovirus recombination, end to end over the three sapovirus datasets"
python -m pytest "$TOOL"/tests/test_recomb.py -v -p no:cacheprovider \
    -k "sapovirus and (end_to_end or carries)" --durations=0
rc_sapo=$?
echo "### norovirus recombination, end to end over the six norovirus datasets"
python -m pytest "$TOOL"/tests/test_recomb.py -v -p no:cacheprovider \
    -k "synthetic_dataset or clear_recombinant or orf_mismatch or same_seed or multi_query" \
    --durations=0
rc_noro=$?
echo "### sapovirus exit $rc_sapo | norovirus exit $rc_noro"
echo "### DONE $(date)"
