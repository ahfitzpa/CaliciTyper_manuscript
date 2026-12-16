#!/usr/bin/env python3
"""Independent multi-control recombination validation for Norovirus and Sapovirus.

Completely disjoint from the 13 Zhao et al. Table 3 calibration strains.
Tests confirmed recombinants AND confirmed non-recombinants across BOTH genera:
  - Norovirus empirical recombinants (6 classic pandemic/epidemic ORF1/ORF2 recombinants)
  - Sapovirus empirical recombinants (4 published recombinants absent from Zhao Table 3)
  - Confirmed non-recombinants: 4 concordant prototype genomes (2 NoV, 2 SaV) plus
    6 independent recombination-free simulated genomes (3 NoV, 3 SaV) generated on
    known evolutionary trees with zero recombination by construction.

Reports sensitivity, specificity, PPV, and FPR separately at `strong`, `likely`,
and `possible` thresholds with 95% Wilson score confidence intervals.

Usage (HPC SLURM array or local):
    python benchmarking/scripts/validate_recombination_independent.py --index 0 --out-dir results/recomb_independent
    python benchmarking/scripts/validate_recombination_independent.py --summarise --out-dir results/recomb_independent
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

from Bio import SeqIO

from calicityper.recomb import STATUSES

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
PANEL_SIZE = 10
MIN_PANEL = 8

# Strictly disjoint from Zhao et al. 2024 Table 3 (13 calibration strains).
INDEPENDENT_PANEL = [
    # (id, virus, kind, expected_recomb, dual_or_desc, evidence_source)
    # --- Norovirus confirmed recombinants (epidemiologically & phylogenetically established) ---
    ("JX459908.1", "norovirus", "empirical", True,  "GII.4_Sydney[P31]", "Eden et al. 2013 / Chhabra 2019 pandemic recombinant"),
    ("KY887601.1", "norovirus", "empirical", True,  "GII.4_Sydney[P16]", "Cannon et al. 2017 / Chhabra 2019 pandemic recombinant"),
    ("KY421121.1", "norovirus", "empirical", True,  "GII.2[P16]",        "Tohma et al. 2017 / Chhabra 2019 epidemic recombinant"),
    ("DQ093066.1", "norovirus", "empirical", True,  "GII.3[P12]",        "Bull et al. 2007 / Chhabra 2019 paediatric recombinant"),
    ("KC576910.1", "norovirus", "empirical", True,  "GII.6[P7]",         "Chhabra et al. 2019 inter-genotype recombinant"),
    ("MK754446.1", "norovirus", "empirical", True,  "GII.12[P16]",       "Barclay et al. 2019 emergent recombinant"),
    # --- Sapovirus confirmed recombinants (disjoint from Zhao et al. Table 3) ---
    ("AY237420.1", "sapovirus", "empirical", True,  "Mc10 GII.2[P1]",    "Katayama et al. 2004 intra-ORF1 NS7/VP1 recombinant"),
    ("AY603425.1", "sapovirus", "empirical", True,  "C12 GII.3[P1]",     "Katayama et al. 2004 intra-ORF1 NS7/VP1 recombinant"),
    ("AY646856.1", "sapovirus", "empirical", True,  "GII recombinant",   "Hansman et al. 2005 sapovirus recombinant"),
    ("DQ125333.1", "sapovirus", "empirical", True,  "Sw278 GIV.1[GII.P10]", "Hansman et al. 2007 inter-genogroup recombinant"),
    # --- Confirmed non-recombinant prototypes (concordant ORF1/ORF2 ancestry) ---
    ("M87661.2",   "norovirus", "empirical", False, "GI.1[P1] Norwalk",  "Prototype concordant GI.1[P1]"),
    ("X86557.1",   "norovirus", "empirical", False, "GII.4[P4] Lordsdale", "Prototype concordant GII.4[P4]"),
    ("X86560.1",   "sapovirus", "empirical", False, "GI.1[P1] Manchester", "Prototype concordant sapovirus GI.1[P1]"),
    ("U65427.1",   "sapovirus", "empirical", False, "GI.1[P1] Sapporo",  "Prototype concordant sapovirus GI.1[P1]"),
    # --- Strictly recombination-free simulated negatives (known ground truth by construction) ---
    ("SIM_NOV_NEG_1", "norovirus", "simulated", False, "NoV sim neg seed=101", "Recombination-free tree simulation"),
    ("SIM_NOV_NEG_2", "norovirus", "simulated", False, "NoV sim neg seed=102", "Recombination-free tree simulation"),
    ("SIM_NOV_NEG_3", "norovirus", "simulated", False, "NoV sim neg seed=103", "Recombination-free tree simulation"),
    ("SIM_SAV_NEG_1", "sapovirus", "simulated", False, "SaV sim neg seed=201", "Recombination-free tree simulation"),
    ("SIM_SAV_NEG_2", "sapovirus", "simulated", False, "SaV sim neg seed=202", "Recombination-free tree simulation"),
    ("SIM_SAV_NEG_3", "sapovirus", "simulated", False, "SaV sim neg seed=203", "Recombination-free tree simulation"),
]

ORDER = list(STATUSES[:5])


def wilson_ci(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def fetch_acc(acc: str, path: Path) -> None:
    if path.exists() and path.stat().st_size > 1000:
        return
    url = f"{EUTILS}?db=nuccore&id={acc}&rettype=fasta&retmode=text"
    req = urllib.request.Request(url, headers={"User-Agent": "calicityper-recomb-validation"})
    for attempt in range(4):
        try:
            time.sleep(0.5)
            with urllib.request.urlopen(req, timeout=120) as r:
                txt = r.read().decode()
            if txt.startswith(">"):
                path.write_text(txt, encoding="utf-8")
                return
        except Exception as e:
            print(f"  fetch {acc} attempt {attempt + 1} failed: {e}", flush=True)
        time.sleep(4 * (attempt + 1))
    raise SystemExit(f"could not fetch {acc}")


def build_simulated_negative(sim_id: str, virus: str, out_fa: Path) -> str:
    """Generate a strictly recombination-free 9-sequence alignment (7,500 nt)."""
    import numpy as np

    seed = int(sim_id.rsplit("_", 1)[-1]) * 37 + (1000 if virus == "sapovirus" else 0)
    rng = np.random.default_rng(seed)
    L = 7400 if virus == "sapovirus" else 7500
    bases = np.array(list("ACGT"))
    root = rng.integers(0, 4, size=L)

    def mutate(seq, rate):
        out = seq.copy()
        mask = rng.random(L) < rate
        out[mask] = (out[mask] + rng.integers(1, 4, size=int(mask.sum()))) % 4
        return out

    # Four major clades, two lineages per clade, plus query branching strictly inside clade 1
    recs = []
    for c in range(4):
        anc = mutate(root, 0.14)
        for m in range(2):
            leaf = mutate(anc, 0.05)
            recs.append((f"{virus}_ref_c{c}_{m}", "".join(bases[leaf])))
        if c == 0:
            q_seq = mutate(anc, 0.04)
    recs.append((sim_id, "".join(bases[q_seq])))
    with out_fa.open("w", encoding="utf-8") as fh:
        for nm, sq in recs:
            fh.write(f">{nm}\n{sq}\n")
    return sim_id


def panel_for_empirical(query_fa: Path, virus: str, workdir: Path) -> list:
    from calicityper import config as cg

    cmd = [cg.exe("blastn"), "-query", str(query_fa), "-subject", str(cg.BLAST_FASTA),
           "-task", "blastn", "-evalue", "1e-5", "-outfmt", "6 sseqid bitscore", "-max_hsps", "1"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    seen, keep = set(), []
    for line in p.stdout.splitlines():
        sid = line.split("\t")[0]
        is_sav = "Sapovirus" in sid
        if (virus == "sapovirus" and not is_sav) or (virus == "norovirus" and is_sav):
            continue
        if sid not in seen:
            seen.add(sid)
            keep.append(sid)
    refs = {r.id: r for r in SeqIO.parse(str(cg.BLAST_FASTA), "fasta")}
    q_acc = next(SeqIO.parse(str(query_fa), "fasta")).id.split(".")[0]
    panel = [refs[i] for i in keep[:PANEL_SIZE] if i in refs and q_acc not in i]
    if len(panel) < MIN_PANEL:
        have = {r.id for r in panel}
        for rid, rec in refs.items():
            if len(panel) >= MIN_PANEL:
                break
            is_sav = "Sapovirus" in rid
            if (virus == "sapovirus" and not is_sav) or (virus == "norovirus" and is_sav):
                continue
            if rid not in have and q_acc not in rid:
                panel.append(rec)
    return panel


def run_one(idx: int, out_dir: Path, threads: int, openrdp_timeout: int) -> int:
    acc, virus, kind, expect, desc, source = INDEPENDENT_PANEL[idx]
    w = out_dir / acc
    w.mkdir(parents=True, exist_ok=True)
    print(f"=== [{idx}] {acc} ({virus}, {kind}, expect={expect}): {desc} ===", flush=True)

    o = w / "recomb"
    if kind == "simulated":
        aln_fa = w / "aligned.fasta"
        qid = build_simulated_negative(acc, virus, aln_fa)
        cmd = [sys.executable, "-m", "calicityper.cli", "recomb",
               "--alignment", str(aln_fa), "--query", qid, "--virus", virus,
               "-o", str(o), "--openrdp-timeout", str(openrdp_timeout)]
    else:
        qfa = w / f"{acc}.fasta"
        fetch_acc(acc, qfa)
        rec = next(SeqIO.parse(str(qfa), "fasta"))
        panel = panel_for_empirical(qfa, virus, w)
        rec.id, rec.description = acc, ""
        comb = w / "panel.fasta"
        SeqIO.write(panel + [rec], str(comb), "fasta")
        cmd = [sys.executable, "-m", "calicityper.cli", "recomb",
               "--input", str(comb), "--query", acc, "--virus", virus,
               "-o", str(o), "--threads", str(threads),
               "--openrdp-timeout", str(openrdp_timeout)]

    p = subprocess.run(cmd, capture_output=True, text=True)
    (w / "recomb.log").write_text(p.stdout + "\n--- stderr ---\n" + p.stderr, encoding="utf-8")
    jf = o / "recombination.json"
    if p.returncode != 0 or not jf.exists():
        json.dump(dict(accession=acc, virus=virus, kind=kind, expect=expect, failed=True),
                  open(w / "result.json", "w"), indent=1)
        return 1
    d = json.loads(jf.read_text(encoding="utf-8"))
    r0 = d["results"][0]["recombination"]
    out = dict(accession=acc, virus=virus, kind=kind, expect=expect, desc=desc, source=source,
               status=r0.get("status"), score=r0.get("score"), n_events=len(r0.get("events", [])),
               notes=r0.get("notes", ""))
    (w / "result.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"  -> status={out['status']} score={out['score']} events={out['n_events']}", flush=True)
    return 0


def summarise(out_dir: Path) -> int:
    rows = []
    for acc, virus, kind, expect, desc, source in INDEPENDENT_PANEL:
        f = out_dir / acc / "result.json"
        if not f.exists():
            continue
        d = json.loads(f.read_text(encoding="utf-8"))
        if d.get("status") in ORDER:
            rows.append(d)
    if not rows:
        print("No assessed results found.")
        return 1

    print(f"\nAssessed {len(rows)}/{len(INDEPENDENT_PANEL)} independent recombination controls")
    metrics = []
    for threshold in ("strong", "likely", "possible"):
        want = ORDER.index(threshold)
        tp = fp = tn = fn = 0
        for r in rows:
            called = ORDER.index(r["status"]) >= want
            if r["expect"] and called:
                tp += 1
            elif r["expect"] and not called:
                fn += 1
            elif not r["expect"] and called:
                fp += 1
            else:
                tn += 1
        sens = tp / (tp + fn) if (tp + fn) else float("nan")
        spec = tn / (tn + fp) if (tn + fp) else float("nan")
        ppv = tp / (tp + fp) if (tp + fp) else float("nan")
        fpr = fp / (fp + tn) if (fp + tn) else float("nan")
        s_lo, s_hi = wilson_ci(tp, tp + fn)
        sp_lo, sp_hi = wilson_ci(tn, tn + fp)
        ppv_lo, ppv_hi = wilson_ci(tp, tp + fp)
        fpr_lo, fpr_hi = wilson_ci(fp, fp + tn)
        print(
            f"  >= {threshold:8s}: TP={tp:2d} FN={fn:2d} TN={tn:2d} FP={fp:2d} | "
            f"Sens={sens:.3f} ({s_lo:.3f}-{s_hi:.3f}) | Spec={spec:.3f} ({sp_lo:.3f}-{sp_hi:.3f}) | "
            f"PPV={ppv:.3f} ({ppv_lo:.3f}-{ppv_hi:.3f}) | FPR={fpr:.3f} ({fpr_lo:.3f}-{fpr_hi:.3f})"
        )
        metrics.append(dict(
            threshold=threshold, tp=tp, fn=fn, tn=tn, fp=fp,
            sensitivity=f"{sens:.4f}", sens_95ci=f"{s_lo:.4f}-{s_hi:.4f}",
            specificity=f"{spec:.4f}", spec_95ci=f"{sp_lo:.4f}-{sp_hi:.4f}",
            ppv=f"{ppv:.4f}" if (tp + fp) else "NA", ppv_95ci=f"{ppv_lo:.4f}-{ppv_hi:.4f}" if (tp + fp) else "NA",
            fpr=f"{fpr:.4f}", fpr_95ci=f"{fpr_lo:.4f}-{fpr_hi:.4f}",
        ))
    out_csv = out_dir / "independent_recomb_metrics.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(metrics[0].keys()))
        w.writeheader()
        w.writerows(metrics)
    print(f"Wrote {out_csv}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--index", type=int, help=f"panel index (0..{len(INDEPENDENT_PANEL) - 1})")
    ap.add_argument("--summarise", action="store_true")
    ap.add_argument("--out-dir", type=Path, default=Path("results/recomb_independent"))
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--openrdp-timeout", type=int, default=7200)
    a = ap.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    if a.summarise:
        return summarise(a.out_dir)
    if a.index is None or not 0 <= a.index < len(INDEPENDENT_PANEL):
        raise SystemExit(f"--index must be 0..{len(INDEPENDENT_PANEL) - 1}")
    return run_one(a.index, a.out_dir, a.threads, a.openrdp_timeout)


if __name__ == "__main__":
    raise SystemExit(main())
