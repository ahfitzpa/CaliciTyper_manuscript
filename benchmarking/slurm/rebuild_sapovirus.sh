#!/usr/bin/env bash
#SBATCH --job-name=sapo_rebuild
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=180
#SBATCH --output=logs/sapo_rebuild_%j.out
# Rebuild sapovirus taxonomy, reference sets, BLAST DB, and re-run benchmarks.
# Usage: sbatch rebuild_sapovirus.sh "short reason"
set -uo pipefail
REASON="${1:-no reason given}"
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
cd "$BENCH/benchmarking"
B=$BENCH/data/sapovirus_build
T="${SLURM_CPUS_PER_TASK:-16}"
echo "### host $(hostname) $(date) | commit $(git rev-parse --short HEAD)"
echo "### reason: $REASON"

echo "### 0. regenerate the taxonomy tables from Supplemental Table 1"
python "$TOOL/scripts/build_sapovirus_taxonomy.py"

echo "### 1. rebuild reference sets"
python "$TOOL/scripts/build_sapovirus_refsets.py" --regions "$B/regions" \
    --recovered "$B/recovery/recovered_rdrp.fasta" --threads "$T" | tail -6

echo "### 2. rebuild the genogroup BLAST database"
python "$TOOL/scripts/build_sapovirus_genogroup_db.py" \
    --genbank "$B/sapovirus_with_prototypes.gb" --apply 2>&1 | tail -3

echo "### 3. diagnostics (within-type spread; is one member driving it?)"
python "$TOOL/scripts/diagnose_sapovirus_rdrp.py" 2>&1 | sed -n '/B. WITHIN-TYPE/,/C. WINDOW/p' | head -20

echo "### 4. nearest-neighbour vs cluster-mean"
python scripts/test_cluster_assignment.py 2>&1 | grep -vE "^$"

echo "### 5. truncation leave-one-out"
python scripts/truncation_loo_sapovirus.py --out "$OUT"/truncation_loo_sapovirus.csv \
    --bootstraps 20 --threads "$T" 2>&1 | grep -E "references,|full-length|singletons|floor|^ 0\.|wrote"

echo "### 6. benchmark (published ranges + RIVM)"
python scripts/benchmark_sapovirus.py \
    --rivm-fasta $BENCH/data/rivm_genogroup/rivm_all.fasta \
    --out-dir "$OUT"/benchmark_sapovirus --loo "$OUT"/truncation_loo_sapovirus.csv \
    --threads "$T" 2>&1 | grep -vE "^\[type\]|^Loading"

echo "### 7. cross-check against both published tables"
python "$TOOL/scripts/check_against_zhao_tables.py" 2>&1 | sed -n "/SUMMARY/,999p"

echo "### DONE $(date)"
