#!/usr/bin/env bash
#SBATCH --job-name=cal_figs
#SBATCH --partition=shared
#SBATCH --cpus-per-task=4
#SBATCH --time=90
#SBATCH --output=logs/cal_figs_%j.out
#
# Regenerate benchmark figures from the current benchmark outputs.
#
# figenv is treated as a cache and recreated here if absent (~1.4 GB).
set -uo pipefail
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT_FIGS="$BENCH/outputs/figures"
ENV="$BENCH/.figenv"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
export MPLCONFIGDIR=$XDG_CACHE_HOME/matplotlib
mkdir -p "$MPLCONFIGDIR" "$OUT_FIGS"
echo "### host $(hostname) $(date)"
if [ ! -x "$ENV/bin/python" ]; then
    echo "### creating the plotting environment (figenv absent)"
    export CONDA_PKGS_DIRS=$XDG_CACHE_HOME/conda_pkgs
    if [ -n "${CONDA_SH:-}" ]; then source "$CONDA_SH"; elif command -v conda >/dev/null 2>&1; then eval "$(conda shell.bash hook)"; fi
    rm -rf "$ENV"
    mamba create -y -p "$ENV" -c conda-forge python=3.12 matplotlib pandas numpy biopython \
        || conda create -y -p "$ENV" -c conda-forge python=3.12 matplotlib pandas numpy biopython \
        || { echo "### could not create figenv"; exit 1; }
fi
"$ENV/bin/python" -c "import matplotlib,pandas,Bio;print('matplotlib',matplotlib.__version__,'| pandas',pandas.__version__)" || exit 1
FA="$BENCH/data/rivm_genogroup/rivm_all.fasta"
TRUTH="$BENCH/data/sapovirus_panel/panel_typed.tsv"
if [ -s "$FA" ] && [ -s "$TRUTH" ]; then
    echo "### running RT-qPCR GI/GII in silico specificity check"
    "$ENV/bin/python" "$BENCH/benchmarking/insilico_pcr/check_rtqpcr_specificity.py" \
        --fasta "$FA" \
        --typed-tsv "$TRUTH" \
        --out-tsv "$BENCH/outputs/rtqpcr_specificity.tsv"
fi
cd "$BENCH/benchmarking"
export PYTHONPATH="${CALICITYPER_REPO:-$BENCH/../calicityper}${PYTHONPATH:+:$PYTHONPATH}"
"$ENV/bin/python" scripts/make_figures.py --out-dir "$OUT_FIGS"
echo "### figures now:"
ls -la "$OUT_FIGS"/*.png | awk '{print $NF, $5"B", $6, $7, $8}'
echo "### DONE $(date)"
