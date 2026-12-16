#!/usr/bin/env python3
"""Evaluate CaliciTyper genotyping accuracy across multi-assay in silico PCR amplicons
and sweep --min-sites (e.g. 150, 170, 200, 250, 300) to benchmark short dual PolCap
(MON431/G2SKR, MON432/G1SKR) and single-region assays against full-sequence truth.

Truth labels can come from:
  (a) CaliciTyper run on the parent full-length sequences (--truth-tsv), OR
  (b) Normalised comparator RIVM/published metadata table (--truth-tsv).

Computes per-assay and per-threshold:
  - Genogroup accuracy
  - ORF1 (RdRp P-type) candidate accuracy, accepted precision, accepted call rate, 95% Wilson CIs
  - ORF2 (VP1 genotype) candidate accuracy, accepted precision, accepted call rate, 95% Wilson CIs
  - Dual Genotype[P-type] recovery (crucial for PolCap 570/579 bp assays!)
  - GII.4 variant call rate & precision
"""
from __future__ import annotations

import argparse
import csv
import math
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple


def wilson_ci(k: int, n: int, z: float = 1.959964) -> Tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


def norm_genotype(val: str) -> Tuple[str, str]:
    """Split 'GII.4_Sydney' -> ('GII.4', 'Sydney'); normalise legacy parentheses."""
    s = (val or "").strip()
    if not s or s.lower() in ("unassigned", "untypeable", "none", "could not assign", "na"):
        return ("", "")
    if "(" in s:
        s = s.split("(")[0].strip()
    if "_" in s and s.startswith("GII.4_"):
        parts = s.split("_", 1)
        return (parts[0], parts[1])
    return (s, "")


def load_calicityper_tsv(path: Path) -> Dict[str, Dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as fh:
        return {
            (r.get("query") or r.get("seq_id") or "").strip(): r
            for r in csv.DictReader(fh, delimiter="\t")
        }


def extract_call(row: Dict[str, str], region: str) -> Tuple[str, str, bool]:
    """Return (base_type, variant, accepted_bool) from a CaliciTyper TSV row."""
    raw = (row.get(f"{region}_type") or "").strip()
    acc_col = row.get(f"{region}_accepted")
    base, var = norm_genotype(raw)
    if acc_col is not None and acc_col != "":
        acc_str = str(acc_col).strip().lower()
        accepted = acc_str in ("accepted", "true", "1", "yes")
    else:
        accepted = bool(base)
    # Candidate fallback when declined (`best_type` or `runner_up` if recorded)
    cand_raw = raw if base else (row.get(f"{region}_best_type") or row.get(f"{region}_candidate") or "")
    cand_base, cand_var = norm_genotype(cand_raw)
    return (cand_base or base, cand_var or var, accepted and bool(base))


def run_calicityper(fasta: Path, out_tsv: Path, min_sites: int, threads: int, exe: str) -> None:
    cmd = [
        exe, "type", str(fasta),
        "-o", str(out_tsv),
        "--min-sites", str(min_sites),
        "--threads", str(threads),
    ]
    subprocess.run(cmd, check=True)


def score_assay(
    assay_id: str,
    mode: str,
    min_sites: int,
    pred_rows: Dict[str, Dict[str, str]],
    truth_rows: Dict[str, Dict[str, str]],
) -> List[Dict[str, object]]:
    metrics = []
    for region in ("orf1", "orf2", "dual", "gii4_variant"):
        n_elig = 0
        n_cand_ok = 0
        n_acc = 0
        n_acc_ok = 0
        for qid, pred in pred_rows.items():
            t_row = truth_rows.get(qid) or truth_rows.get(qid.split(".")[0])
            if not t_row:
                continue
            t1, _, t1_acc = extract_call(t_row, "orf1")
            t2, tvar, t2_acc = extract_call(t_row, "orf2")
            p1, _, p1_acc = extract_call(pred, "orf1")
            p2, pvar, p2_acc = extract_call(pred, "orf2")

            if region == "orf1":
                if not (t1 and t1_acc):
                    continue
                n_elig += 1
                if p1 == t1:
                    n_cand_ok += 1
                if p1_acc:
                    n_acc += 1
                    if p1 == t1:
                        n_acc_ok += 1
            elif region == "orf2":
                if not (t2 and t2_acc):
                    continue
                n_elig += 1
                if p2 == t2:
                    n_cand_ok += 1
                if p2_acc:
                    n_acc += 1
                    if p2 == t2:
                        n_acc_ok += 1
            elif region == "dual":
                if not (t1 and t1_acc and t2 and t2_acc):
                    continue
                n_elig += 1
                if p1 == t1 and p2 == t2:
                    n_cand_ok += 1
                if p1_acc and p2_acc:
                    n_acc += 1
                    if p1 == t1 and p2 == t2:
                        n_acc_ok += 1
            elif region == "gii4_variant":
                if not (t2 == "GII.4" and tvar and t2_acc):
                    continue
                n_elig += 1
                if pvar == tvar:
                    n_cand_ok += 1
                if p2_acc and pvar:
                    n_acc += 1
                    if pvar == tvar:
                        n_acc_ok += 1

        if n_elig == 0:
            continue
        prec = n_acc_ok / n_acc if n_acc else float("nan")
        prec_lo, prec_hi = wilson_ci(n_acc_ok, n_acc)
        call_rate = n_acc / n_elig
        cr_lo, cr_hi = wilson_ci(n_acc, n_elig)
        metrics.append({
            "assay_id": assay_id,
            "amplicon_mode": mode,
            "min_sites": min_sites,
            "level": region,
            "n_eligible": n_elig,
            "n_candidate_correct": n_cand_ok,
            "candidate_accuracy": f"{n_cand_ok / n_elig:.4f}",
            "n_accepted": n_acc,
            "accepted_call_rate": f"{call_rate:.4f}",
            "call_rate_95ci": f"{cr_lo:.4f}-{cr_hi:.4f}",
            "n_accepted_correct": n_acc_ok,
            "accepted_precision": f"{prec:.4f}" if n_acc else "NA",
            "precision_95ci": f"{prec_lo:.4f}-{prec_hi:.4f}" if n_acc else "NA",
        })
    return metrics


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--amplicon-dir", required=True, type=Path, help="Directory written by insilico_pcr_panel.py")
    ap.add_argument("--truth-tsv", required=True, type=Path, help="Full-sequence truth TSV (CaliciTyper format)")
    ap.add_argument("--outdir", required=True, type=Path, help="Output directory for typed TSVs and benchmark metrics")
    ap.add_argument("--min-sites-grid", default="170,200,250,300",
                    help="Comma-separated --min-sites values to sweep [default: 170,200,250,300]")
    ap.add_argument("--mode", choices=["trimmed", "full", "both"], default="trimmed",
                    help="Evaluate primer-trimmed inserts, primer-inclusive amplicons, or both [default: trimmed]")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--calicityper-exe", default="calicityper")
    ap.add_argument("--score-only", action="store_true",
                    help="Skip running calicityper and score pre-existing <assay>.min<N>.tsv files")
    ap.add_argument("--skip-existing", action="store_true",
                    help="Reuse existing non-empty <assay>.<mode>.min<N>.tsv outputs instead of re-running calicityper")
    args = ap.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    truth_rows = load_calicityper_tsv(args.truth_tsv)
    modes = ["trimmed", "full"] if args.mode == "both" else [args.mode]
    grid = [int(x) for x in args.min_sites_grid.split(",") if x.strip()]

    all_metrics: List[Dict[str, object]] = []
    for mode in modes:
        for fa in sorted(args.amplicon_dir.glob(f"*.{mode}.fasta")):
            if fa.stat().st_size == 0:
                continue
            assay_id = fa.name[: -len(f".{mode}.fasta")]
            for ms in grid:
                out_tsv = args.outdir / f"{assay_id}.{mode}.min{ms}.tsv"
                if not args.score_only and not (args.skip_existing and out_tsv.exists() and out_tsv.stat().st_size > 0):
                    run_calicityper(fa, out_tsv, min_sites=ms, threads=args.threads, exe=args.calicityper_exe)
                if out_tsv.exists():
                    preds = load_calicityper_tsv(out_tsv)
                    all_metrics.extend(score_assay(assay_id, mode, ms, preds, truth_rows))

    summary_csv = args.outdir / "amplicon_accuracy_sweep.tsv"
    if all_metrics:
        with open(summary_csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_metrics[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(all_metrics)
        print(f"[evaluate_amplicon_panel] Wrote {len(all_metrics)} metric rows -> {summary_csv}")
    else:
        print("[evaluate_amplicon_panel] No non-empty amplicon runs scored.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
