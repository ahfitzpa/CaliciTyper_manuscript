#!/bin/bash
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --output=logs/insilico_pcr_par_%x_%j.out
#
# In silico PCR benchmark, split so the four --min-sites floors run at once.
#   STAGE=extract sbatch --job-name=pcr_extract --time=60 insilico_pcr_parallel.sh
#   STAGE=eval MIN_SITES=170 sbatch --job-name=pcr_eval170 --time=480 --dependency=afterok:<extract> ...
#   STAGE=score sbatch --job-name=pcr_score --time=60 --dependency=afterok:<evals> ...
# 1: extract amplicons with insilico_pcr_panel.py
# 2: type each assay at one --min-sites floor with evaluate_amplicon_panel.py
# 3: score every output into outputs/amplicon_accuracy_sweep.tsv
set -euo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export CALICITYPER_TYPE_SAPOVIRUS=1
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
export CALICITYPER_DATA="$TOOL/calicityper/data"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT="$BENCH/outputs"
W="$BENCH/data/insilico_pcr"
PCR_DIR="$BENCH/benchmarking/insilico_pcr"
FA="$BENCH/data/rivm_genogroup/rivm_all.fasta"
TRUTH="$BENCH/data/sapovirus_panel/panel_typed.tsv"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
STAGE="${STAGE:?set STAGE=extract|eval|score}"
mkdir -p "$W/amplicons" "$W/amplicon_eval" "$OUT"
export TMPDIR="/tmp/calicityper_${SLURM_JOB_ID:-$$}"
mkdir -p "$TMPDIR"
trap 'rm -rf "/tmp/calicityper_${SLURM_JOB_ID:-$$}"' EXIT

echo "### $STAGE ${MIN_SITES:-} | host $(hostname) $(date) | cpus=$THREADS | bench commit $(git -C "$BENCH" rev-parse --short HEAD)"
echo "### tool commit $(git -C "$TOOL" rev-parse --short HEAD) ($(git -C "$TOOL" rev-parse --abbrev-ref HEAD))"
[[ -s "$TRUTH" ]] || { echo "truth TSV missing: $TRUTH" >&2; exit 1; }

case "$STAGE" in
extract)
    find "$W/amplicons" -maxdepth 1 -name '*.fasta' -delete
    python "$PCR_DIR/insilico_pcr_panel.py" \
        --fasta "$FA" \
        --primers "$PCR_DIR/primers_caliciviridae.tsv" \
        --exclude-accessions "$CALICITYPER_DATA/reference_accessions.tsv" \
        --max-mismatches 3 \
        --three-prime-clamp 2 \
        --min-genome-len 2000 \
        --outdir "$W/amplicons"
    cp -v "$W/amplicons/insilico_pcr_summary.tsv" "$OUT/insilico_pcr_summary.tsv"
    ;;
eval)
    MIN_SITES="${MIN_SITES:?set MIN_SITES}"
    python "$PCR_DIR/evaluate_amplicon_panel.py" \
        --amplicon-dir "$W/amplicons" \
        --truth-tsv "$TRUTH" \
        --outdir "$W/amplicon_eval" \
        --mode both \
        --min-sites-grid "$MIN_SITES" \
        --threads "$THREADS" \
        --skip-existing
    ;;
score)
    python "$PCR_DIR/evaluate_amplicon_panel.py" \
        --amplicon-dir "$W/amplicons" \
        --truth-tsv "$TRUTH" \
        --outdir "$W/amplicon_eval" \
        --mode both \
        --min-sites-grid 170,200,250,300 \
        --score-only
    cp -v "$W/amplicon_eval/amplicon_accuracy_sweep.tsv" "$OUT/amplicon_accuracy_sweep.tsv"
    echo "=== amplicon accuracy sweep (first 40 rows) ==="
    head -n 40 "$OUT/amplicon_accuracy_sweep.tsv"
    ;;
*) echo "unknown STAGE $STAGE" >&2; exit 1 ;;
esac
echo "### DONE $STAGE $(date)"
