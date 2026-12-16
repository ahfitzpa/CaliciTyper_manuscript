#!/usr/bin/env bash
#SBATCH --job-name=sapo_diversity
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=240
#SBATCH --output=logs/sapo_diversity_%j.out
# Sapovirus dual-typing diversity survey on the 5,986-sequence Caliciviridae panel.
set -uo pipefail
export PATH="${CALICITYPER_ENV:+${CALICITYPER_ENV}/bin:}$PATH"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/.cache}"
export CALICITYPER_TYPE_SAPOVIRUS=1
TOOL="${CALICITYPER_REPO:-../CaliciTyper}"
export CALICITYPER_REPO="$TOOL"
BENCH="${CALICITYPER_BENCH_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT=$BENCH/outputs
cd "$BENCH/benchmarking"
W=$BENCH/data/sapovirus_panel
mkdir -p "$W"
FA=$BENCH/data/rivm_genogroup/rivm_all.fasta
echo "### host $(hostname) $(date) | commit $(git rev-parse --short HEAD)"

calicityper type "$FA" -o "$W/panel_typed.tsv" --threads "${SLURM_CPUS_PER_TASK:-16}"
echo "### typed $(( $(wc -l < "$W/panel_typed.tsv") - 1 )) sequences"

python3 - "$W/panel_typed.tsv" "$W" <<'PY'
import csv, collections, re, sys
sys.path.insert(0, ".")
from calicityper.typing import dual_type
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
out = sys.argv[2]
ok = lambda v: v and v not in ("unassigned", "untypeable", "")
sap = [x for x in rows if "Sapovirus" in x.get("genogroup", "")]
vp1 = [x for x in sap if ok(x.get("orf2_type"))]
rdrp = [x for x in sap if ok(x.get("orf1_type"))]
dual = [x for x in sap if ok(x.get("orf2_type")) and ok(x.get("orf1_type"))]
print(f"\n=== sapovirus detected: {len(sap)} of {len(rows)}")
print(f"  VP1 genotype  : {len(vp1):4d} ({100*len(vp1)/len(sap):.1f}%)")
print(f"  RdRp P-type   : {len(rdrp):4d} ({100*len(rdrp)/len(sap):.1f}%)")
print(f"  dual type     : {len(dual):4d} ({100*len(dual)/len(sap):.1f}%)")
g = {x["orf2_type"].split("_")[0] for x in vp1}
p = {x["orf1_type"] for x in rdrp}
d = {dual_type(x["orf2_type"], x["orf1_type"]) for x in dual}
print(f"\n=== diversity resolved")
print(f"  distinct VP1 genotypes : {len(g):3d} of 52 in the scheme ({100*len(g)/52:.0f}%)")
print(f"  distinct RdRp P-types  : {len(p):3d} of 45 in the scheme ({100*len(p)/45:.0f}%)")
print(f"  distinct dual types    : {len(d):3d}")
print(f"  sapovirus genogroups   : {len({x['genogroup'] for x in sap})}")
def parts(t):
    m = re.match(r"^(G[IVX]+)\.(P?)(\w+)$", t.split("_")[0])
    return m.groups() if m else None
mm = [x for x in dual
      if (a := parts(x["orf2_type"])) and (b := parts(x["orf1_type"]))
      and a[0] == b[0] and a[2] != b[2]]
print(f"\n=== capsid and polymerase types disagree within a genogroup: "
      f"{len(mm)} of {len(dual)} ({100*len(mm)/len(dual):.1f}%)")
for k, n in collections.Counter(
        dual_type(x["orf2_type"], x["orf1_type"]) for x in mm).most_common(10):
    print(f"    {k:22s} x{n}")
cross = [x for x in dual if str(x.get("dual_type_discordant", "")).lower() in ("true", "1", "yes")]
print(f"  P-group differs from the capsid genogroup: {len(cross)}")
with open(f"{out}/sapovirus_diversity.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["metric", "value"])
    for k, v in (("sapovirus_detected", len(sap)), ("vp1_typed", len(vp1)),
                 ("rdrp_typed", len(rdrp)), ("dual_typed", len(dual)),
                 ("distinct_vp1_genotypes", len(g)), ("distinct_rdrp_ptypes", len(p)),
                 ("distinct_dual_types", len(d)), ("type_mismatch_within_genogroup", len(mm))):
        w.writerow([k, v])
print(f"\nwrote {out}/sapovirus_diversity.csv")
PY
echo "### DONE $(date)"
