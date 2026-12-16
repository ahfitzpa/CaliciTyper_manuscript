#!/usr/bin/env python3
"""Synthetic HTS consensus perturbation stress test for CaliciTyper.

Evaluates typing accuracy, withheld-call rate, and misassignment rate on
human norovirus GI/GII (ORF1 RdRp + ORF2 VP1) and sapovirus (VP1 + RdRp)
held-out reference sequences under realistic HTS consensus artefacts:
  1. Contiguous internal N-dropout tracts (10%, 20%, 30% of aligned sites),
     simulating tiling-amplicon dropout in clinical or wastewater consensus
     assemblies.
  2. Random IUPAC ambiguity codes (1%, 2%, 5%, 10% R/Y/S/W/K/M substitutions),
     simulating mixed-infection or low-depth consensus degeneracy.
  3. Optional ONT-style homopolymer indels (1-3 bp insertions/deletions at
     homopolymer runs) when ``--with-indels`` is passed (requires ``mafft``).

Outputs a CSV summary table for direct inclusion in Supplementary Material.

Usage:
    python benchmarking/scripts/stress_test_hts_consensus.py \
        --out results/hts_consensus_stress_test.csv --threads 4
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from calicityper import align, config as cg, typing as ty

BASES = np.array(list("ACGT-"))
IUPAC_CODES = list("RYSWKM")


def _apply_n_dropout(aln_seq: str, frac: float, rng: np.random.Generator) -> str:
    """Mask a single contiguous internal block of non-gap bases to 'N'."""
    non_gap = [i for i, ch in enumerate(aln_seq) if ch in "ACGTacgt"]
    n = len(non_gap)
    block = int(round(n * frac))
    if block <= 0 or block >= n:
        return aln_seq
    # Internal dropout (avoid first/last 5% of sequence)
    margin = max(1, int(n * 0.05))
    lo = min(margin, max(0, n - block - 1))
    hi = max(lo, n - block - margin)
    start_idx = int(rng.integers(lo, hi + 1)) if hi > lo else lo
    chars = list(aln_seq)
    for pos in non_gap[start_idx : start_idx + block]:
        chars[pos] = "N"
    return "".join(chars)


def _apply_iupac_noise(aln_seq: str, frac: float, rng: np.random.Generator) -> str:
    """Substitute random unambiguous bases with IUPAC ambiguity codes (R/Y/S/W/K/M)."""
    non_gap = [i for i, ch in enumerate(aln_seq) if ch in "ACGTacgt"]
    n_mut = int(round(len(non_gap) * frac))
    if n_mut <= 0 or not non_gap:
        return aln_seq
    chosen = rng.choice(non_gap, size=min(n_mut, len(non_gap)), replace=False)
    chars = list(aln_seq)
    codes = rng.choice(IUPAC_CODES, size=len(chosen))
    for pos, code in zip(chosen, codes):
        chars[int(pos)] = str(code)
    return "".join(chars)


def _apply_homopolymer_indels(ungapped: str, rate: float, rng: np.random.Generator) -> str:
    """Introduce 1-2 bp indels inside homopolymer runs (len >= 3) at given event rate."""
    runs = [(m.start(), m.end(), m.group(0)[0]) for m in re.finditer(r"([ACGT])\1{2,}", ungapped)]
    if not runs:
        return ungapped
    n_events = max(1, int(round(len(runs) * rate)))
    picked = sorted(rng.choice(len(runs), size=min(n_events, len(runs)), replace=False), reverse=True)
    seq = ungapped
    for idx in picked:
        s, e, base = runs[int(idx)]
        if rng.random() < 0.5 and (e - s) > 1:
            # 1 bp deletion in homopolymer
            seq = seq[:s] + seq[s + 1 :]
        else:
            # 1 bp insertion in homopolymer
            seq = seq[:s] + base + seq[s:]
    return seq


def _eval_nov_job(args):
    region, g, i, acc, truth, scenario, param, seed = args
    rng = np.random.default_rng(seed + i * 31)
    ref = align.refset(region, g)
    orig = "".join(BASES[ref.codes[i]])
    if scenario == "baseline":
        pert = orig
    elif scenario == "n_dropout":
        pert = _apply_n_dropout(orig, param, rng)
    elif scenario == "iupac":
        pert = _apply_iupac_noise(orig, param, rng)
    elif scenario == "ont_indel":
        ungapped = orig.replace("-", "")
        mutated = _apply_homopolymer_indels(ungapped, param, rng)
        pert = align.add_fragments(ref, [("q", mutated)])[0][1]
    else:
        raise ValueError(scenario)

    r = ty.type_aligned(ref, pert, exclude=[acc], nrep=100, seed=1, max_refs_per_type=2, fast_boot=True)
    min_sites = cg.min_sites_for(region)
    accepted = r["type"] is not None and r["n_sites"] >= min_sites
    if not accepted:
        outcome = "withheld"
    elif r["type"] == truth:
        outcome = "correct"
    else:
        outcome = "misassigned"
    return ("norovirus", region, scenario, param, outcome)


def _eval_sav_job(args):
    region, g, i, acc, truth, scenario, param, seed = args
    rng = np.random.default_rng(seed + i * 37)
    gg = f"{cg.SAPOVIRUS_PREFIX}{g}"
    ref = align.refset(region, gg)
    orig = "".join(BASES[ref.codes[i]])
    if scenario == "baseline":
        pert = orig
    elif scenario == "n_dropout":
        pert = _apply_n_dropout(orig, param, rng)
    elif scenario == "iupac":
        pert = _apply_iupac_noise(orig, param, rng)
    elif scenario == "ont_indel":
        ungapped = orig.replace("-", "")
        mutated = _apply_homopolymer_indels(ungapped, param, rng)
        pert = align.add_fragments(ref, [("q", mutated)])[0][1]
    else:
        raise ValueError(scenario)

    r = ty.type_aligned(ref, pert, exclude=[acc], nrep=1, seed=1, max_refs_per_type=2)
    row = {"genogroup": gg, "note": ""}
    ty._apply_sapovirus_result(row, region, r)
    pred = row.get(f"{region}_type")
    if pred in (None, "", "unassigned", "untypeable"):
        outcome = "withheld"
    elif pred == truth:
        outcome = "correct"
    else:
        outcome = "misassigned"
    return ("sapovirus", region, scenario, param, outcome)


def _wilson(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return (round(100.0 * (center - half), 1), round(100.0 * (center + half), 1))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("results/hts_consensus_stress_test.csv"))
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 4))
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--with-indels", action="store_true",
                    help="Also run ONT homopolymer indel perturbations (requires mafft on PATH).")
    args = ap.parse_args()

    scenarios = [
        ("baseline", 0.0),
        ("n_dropout", 0.10),
        ("n_dropout", 0.20),
        ("n_dropout", 0.30),
        ("iupac", 0.01),
        ("iupac", 0.05),
        ("iupac", 0.10),
    ]
    if args.with_indels:
        if not shutil.which(cg.exe("mafft")):
            raise SystemExit("Error: --with-indels requires mafft on PATH or CALICITYPER_MAFFT.")
        scenarios.extend([("ont_indel", 0.02), ("ont_indel", 0.05)])

    nov_jobs = []
    for region in ("orf1", "orf2"):
        for g in ("GI", "GII"):
            ref = align.refset(region, g)
            counts = Counter(ref.types)
            for i, (acc, truth) in enumerate(zip(ref.names, ref.types)):
                if counts[truth] >= 2:
                    for sc, pr in scenarios:
                        nov_jobs.append((region, g, i, acc, truth, sc, pr, args.seed))

    sav_jobs = []
    for region in ("orf1", "orf2"):
        ref_dir = cg.SAPOVIRUS_REF_DIR[region]
        for orf in sorted(ref_dir.glob("*.orf")):
            if orf.stem == "all":
                continue
            g = orf.stem
            ref = align.refset(region, f"{cg.SAPOVIRUS_PREFIX}{g}")
            counts = Counter(ref.types)
            for i, (acc, truth) in enumerate(zip(ref.names, ref.types)):
                if counts[truth] >= 2:
                    for sc, pr in scenarios:
                        sav_jobs.append((region, g, i, acc, truth, sc, pr, args.seed))

    print(f"Running {len(nov_jobs)} norovirus + {len(sav_jobs)} sapovirus stress-test evaluations...", flush=True)
    with ProcessPoolExecutor(max_workers=args.threads) as ex:
        nov_res = list(ex.map(_eval_nov_job, nov_jobs, chunksize=16))
        sav_res = list(ex.map(_eval_sav_job, sav_jobs, chunksize=16))

    all_res = nov_res + sav_res
    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for genus in ("norovirus", "sapovirus"):
        for region in ("orf1", "orf2"):
            for sc, pr in scenarios:
                sub = [r for r in all_res if r[0] == genus and r[1] == region and r[2] == sc and r[3] == pr]
                n = len(sub)
                ok = sum(1 for r in sub if r[4] == "correct")
                wh = sum(1 for r in sub if r[4] == "withheld")
                mis = sum(1 for r in sub if r[4] == "misassigned")
                acc_n = ok + mis
                prec = round(100.0 * ok / acc_n, 2) if acc_n else 0.0
                rec = round(100.0 * ok / n, 2) if n else 0.0
                lo, hi = _wilson(ok, n)
                row = {
                    "genus": genus,
                    "region": "RdRp" if region == "orf1" else "VP1",
                    "scenario": sc,
                    "level": f"{int(round(pr * 100))}%" if pr > 0 else "0%",
                    "n_tested": n,
                    "n_correct": ok,
                    "n_withheld": wh,
                    "n_misassigned": mis,
                    "recovery_pct": rec,
                    "recovery_ci95": f"{lo:.1f}-{hi:.1f}%",
                    "accepted_precision_pct": prec,
                }
                summary_rows.append(row)

    with args.out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    for row in summary_rows:
        print(
            f"{row['genus']:10s} {row['region']:4s} {row['scenario']:10s} {row['level']:4s} | "
            f"{row['n_correct']:3d}/{row['n_tested']:3d} ({row['recovery_pct']:6.2f}%, CI {row['recovery_ci95']}) | "
            f"withheld={row['n_withheld']:2d} mis={row['n_misassigned']:2d} prec={row['accepted_precision_pct']:6.2f}%"
        )
    print(f"\nWrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
