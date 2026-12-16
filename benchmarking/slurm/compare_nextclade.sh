#!/usr/bin/env bash
#SBATCH --job-name=cal_nextclade
#SBATCH --partition=shared
#SBATCH --cpus-per-task=4
#SBATCH --time=60
#SBATCH --output=logs/cal_nextclade_%j.out
#
# Head-to-head offline benchmark: CaliciTyper vs Nextclade CLI using the
# unreleased experimental Nextstrain Norovirus datasets (VP1 and RdRp) from
# https://github.com/nextstrain/norovirus (as Nextclade v3's official catalog
# currently has 0 published norovirus/calicivirus datasets).
set -euo pipefail
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs/nextclade_comparison
TOOLS=$BENCH/tools
NS_REPO=$OUT/nextstrain_norovirus
mkdir -p "$OUT" "$TOOLS"

export PATH="$TOOLS:${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
echo "### host $(hostname) $(date)"

# Install standalone Linux x86_64 Nextclade CLI binary if not already cached
if ! command -v nextclade >/dev/null 2>&1; then
    echo "### downloading official standalone Nextclade CLI (linux x86_64)"
    curl -fsSL "https://github.com/nextstrain/nextclade/releases/latest/download/nextclade-x86_64-unknown-linux-gnu" \
        -o "$TOOLS/nextclade"
    chmod +x "$TOOLS/nextclade"
fi
nextclade --version

# Clone or refresh https://github.com/nextstrain/norovirus (contains nextclade_data/{VP1,RdRp})
if [ ! -d "$NS_REPO/.git" ]; then
    echo "### cloning https://github.com/nextstrain/norovirus.git"
    git clone --depth 1 https://github.com/nextstrain/norovirus.git "$NS_REPO"
else
    echo "### refreshing $NS_REPO"
    git -C "$NS_REPO" pull --ff-only || true
fi
echo "### nextstrain/norovirus commit: $(git -C "$NS_REPO" rev-parse --short HEAD)"

# Locate post-2024 panel directory if present
P24_ARGS=()
for d in "$BENCH/outputs/post2024_validation" "$BENCH/outputs/post2024" "$BENCH/results/post2024" "$BENCH/data/post2024"; do
    if [ -s "$d/post2024_panel.fasta" ]; then
        P24_ARGS=(--post2024-dir "$d")
        break
    fi
done

python3 "$BENCH/benchmarking/scripts/compare_nextclade_nov.py" \
    --nextclade "$(command -v nextclade)" \
    --dataset-dir "nextstrain/norovirus/VP1=$NS_REPO/nextclade_data/VP1" \
    --dataset-dir "nextstrain/norovirus/RdRp=$NS_REPO/nextclade_data/RdRp" \
    --zenodo-dir "$BENCH/outputs/benchmark_zenodo" \
    "${P24_ARGS[@]}" \
    --out-dir "$OUT" \
    --threads "${SLURM_CPUS_PER_TASK:-4}"

echo "### DONE $(date)"
