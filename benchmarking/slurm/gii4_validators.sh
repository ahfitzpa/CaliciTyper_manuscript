#!/usr/bin/env bash
#SBATCH --job-name=gii4_valid
#SBATCH --partition=shared
#SBATCH --cpus-per-task=2
#SBATCH --time=30
#SBATCH --output=logs/gii4_valid_%j.out
#
# Re-run the F1/F2 and F3 validators after the p_distance alphabet fix.
#   sbatch gii4_validators.sh
# 1: pin BLAS to 1 thread (login-node NPROC limit broke OpenBLAS at 48)
# 2: point the scripts at the tool checkout and its reference set
# 3: validate_variant_thresholds.py  -> results/f1_variant_loo.csv  (AA alphabet)
# 4: validate_representatives.py     -> results/f3_representative_loo.csv (NT)
set -uo pipefail
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
G="$BENCH/benchmarking/gii4_epitopes"
PY="${PYTHON:-python3}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export CALICITYPER_REPO="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_DATA="$CALICITYPER_REPO/calicityper/data"
export PYTHONPATH="$CALICITYPER_REPO:${PYTHONPATH:-}"
cd "$G" || exit 1
echo "### host $(hostname) $(date)"
echo "### tool $(git -C "$CALICITYPER_REPO" rev-parse --short HEAD) on $(git -C "$CALICITYPER_REPO" rev-parse --abbrev-ref HEAD)"

rc=0
echo "### F1/F2 validate_variant_thresholds.py"
"$PY" scripts/validate_variant_thresholds.py || rc=1

echo "### F3 validate_representatives.py"
"$PY" scripts/validate_representatives.py || rc=1

echo "### exit $rc $(date)"
exit "$rc"
