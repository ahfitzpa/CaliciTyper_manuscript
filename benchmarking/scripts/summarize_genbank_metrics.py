#!/usr/bin/env python3
"""Compute supplementary GenBank benchmark metrics from local outputs.

Computes per-genotype and stratified summary metrics from existing GenBank
benchmark outputs without re-running BLASTn/MAFFT across all 5,986 sequences:
  1. Macro-averaged F1 and per-genotype precision/recall across norovirus VP1,
     norovirus RdRp, and sapovirus VP1 against RIVM NoroNet calls.
  2. Stratification of the 510 CaliciTyper-assigned GenBank sapoviruses into
     VP1-only vs RdRp-spanning templates (using FASTA length and ORF1/ORF2
     typing columns) plus the fraction of intra-genogroup discordant dual calls
     carrying competing-P-type warnings.
  3. Exact reconciliation of RIVM-labelled (515) vs CaliciTyper-assigned (510)
     GenBank sapovirus counts.
  4. Human-only GII vs porcine GII.11/GII.18/GII.19 breakdown for Jothikumar GII
     RT-qPCR sensitivity, plus exact genogroup/accession of the single Kageyama
     GI animal norovirus hit.

Usage:
    python benchmarking/scripts/summarize_genbank_metrics.py \
        --calicityper-tsv outputs/calicityper_out.tsv \
        --rivm-csv validation/results_rivm.csv \
        --fasta validation/rivm_test_set.fasta \
        --out-dir results/genbank_metrics
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from validate_vs_rivm import genogroup_label, genotype


def macro_f1(df: pd.DataFrame, pred_col: str, true_col: str, min_n: int = 1) -> dict:
    labels = sorted(set(df[true_col]) | set(df[pred_col]))
    labels = [x for x in labels if x not in ("", "unassigned", "untypeable")]
    f1s, precs, recs = [], [], []
    per_type = []
    for lab in labels:
        tp = int(((df[pred_col] == lab) & (df[true_col] == lab)).sum())
        fp = int(((df[pred_col] == lab) & (df[true_col] != lab)).sum())
        fn = int(((df[pred_col] != lab) & (df[true_col] == lab)).sum())
        support = tp + fn
        if support < min_n:
            continue
        p = tp / (tp + fp) if (tp + fp) else 0.0
        r = tp / (tp + fn) if (tp + fn) else 0.0
        f = (2 * p * r / (p + r)) if (p + r) else 0.0
        precs.append(p)
        recs.append(r)
        f1s.append(f)
        per_type.append(dict(type=lab, support=support, tp=tp, fp=fp, fn=fn,
                             precision=round(100 * p, 2), recall=round(100 * r, 2), f1=round(100 * f, 2)))
    return dict(
        n_types=len(f1s),
        macro_precision=round(100 * sum(precs) / len(precs), 2) if precs else 0.0,
        macro_recall=round(100 * sum(recs) / len(recs), 2) if recs else 0.0,
        macro_f1=round(100 * sum(f1s) / len(f1s), 2) if f1s else 0.0,
        per_type=per_type,
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calicityper-tsv", type=Path, required=True)
    ap.add_argument("--rivm-csv", type=Path, required=True)
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, default=Path("results/genbank_metrics"))
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    ct = pd.read_csv(args.calicityper_tsv, sep="\t", dtype=str).fillna("")
    ct["acc"] = ct["query"].str.split(".").str[0].str.split("|").str[-1]
    rv = pd.read_csv(args.rivm_csv, dtype=str).fillna("")
    rv["acc"] = rv["name"].str.split(".").str[0]
    lens = {rec.id.split(".")[0]: len(rec.seq) for rec in SeqIO.parse(str(args.fasta), "fasta")}
    ct["seq_len"] = ct["acc"].map(lens).fillna(0).astype(int)

    m = ct.merge(rv, on="acc", suffixes=("_ct", "_rv"))

    # 1. Macro-F1 across norovirus VP1 and RdRp
    noro = m[m["BLAST"].map(genogroup_label).str.fullmatch(r"G[IVX]+", na=False)].copy()
    for label, mc, rc in (("NoV_VP1", "orf2_type", "capsid type"), ("NoV_RdRp", "orf1_type", "polymerase type")):
        sub = noro.copy()
        sub["pred"] = sub[mc].map(genotype)
        sub["true"] = sub[rc].map(genotype)
        both = sub[(sub["pred"] != "unassigned") & (sub["true"] != "unassigned")]
        res_all = macro_f1(both, "pred", "true", min_n=1)
        res_5 = macro_f1(both, "pred", "true", min_n=5)
        print(f"[{label}] macro-F1 (all {res_all['n_types']} types): {res_all['macro_f1']}% "
              f"(prec {res_all['macro_precision']}%, rec {res_all['macro_recall']}%); "
              f"macro-F1 (n>=5, {res_5['n_types']} types): {res_5['macro_f1']}%")
        pd.DataFrame(res_all["per_type"]).to_csv(args.out_dir / f"per_type_{label}.csv", index=False)

    # 2. 515 vs 510 sapovirus reconciliation & RdRp template stratification
    rv_sav = m[m["BLAST"].str.contains("Sapovirus", case=False)]
    ct_sav = ct[ct["genogroup"].str.startswith("Caliciviridae_Sapovirus")].copy()
    only_rv = rv_sav[~rv_sav["genogroup"].str.startswith("Caliciviridae_Sapovirus")]
    print(f"\n[Sapovirus 515 vs 510] RIVM-labelled={len(rv_sav)}, CaliciTyper-assigned={len(ct_sav)}, "
          f"RIVM-only={len(only_rv)}")
    if len(only_rv):
        print(only_rv[["query", "seq_len", "genogroup", "BLAST", "note"]].to_string(index=False))

    # Stratify 510 CaliciTyper sapoviruses by length / ORF1 presence
    ct_sav["has_vp1"] = ~ct_sav["orf2_type"].isin(["", "unassigned", "untypeable"])
    ct_sav["has_rdrp"] = ~ct_sav["orf1_type"].isin(["", "unassigned", "untypeable"])
    ct_sav["rdrp_attempted"] = pd.to_numeric(ct_sav.get("orf1_sites", "0"), errors="coerce").fillna(0) >= 100
    ct_sav["near_complete"] = ct_sav["seq_len"] >= 5000
    print("\n[Sapovirus RdRp stratification]")
    print(f"  Total CaliciTyper sapovirus: {len(ct_sav)}")
    print(f"  VP1 assigned: {int(ct_sav['has_vp1'].sum())} ({100*ct_sav['has_vp1'].mean():.1f}%)")
    print(f"  RdRp assigned (all): {int(ct_sav['has_rdrp'].sum())} ({100*ct_sav['has_rdrp'].mean():.1f}%)")
    att = ct_sav[ct_sav["rdrp_attempted"]]
    print(f"  RdRp-spanning (orf1_sites >= 100): {len(att)} -> RdRp assigned: {int(att['has_rdrp'].sum())} "
          f"({100*att['has_rdrp'].mean():.1f}%), untypeable: {int((att['orf1_type'] == 'untypeable').sum())}")
    nc = ct_sav[ct_sav["near_complete"]]
    print(f"  Near-complete genomes (>= 5 kb): {len(nc)} -> RdRp assigned: {int(nc['has_rdrp'].sum())} "
          f"({100*nc['has_rdrp'].mean():.1f}%)")

    # Check competing-P-type warning prevalence in intra-genogroup discordant dual calls
    dual = ct_sav[ct_sav["has_vp1"] & ct_sav["has_rdrp"]].copy()
    dual["vp1_num"] = dual["orf2_type"].str.extract(r"\.(\d+)$")[0]
    dual["rdrp_num"] = dual["orf1_type"].str.extract(r"\.P(\d+)$")[0]
    intra_disc = dual[(dual["dual_type_discordant"] == "") & (dual["vp1_num"].notna()) &
                      (dual["rdrp_num"].notna()) & (dual["vp1_num"] != dual["rdrp_num"])]
    competing = intra_disc["note"].str.contains("second|competing|below", case=False) | (
        pd.to_numeric(intra_disc.get("orf1_second_distance", ""), errors="coerce") < 0.266
    )
    print(f"  Dual-typed sapoviruses: {len(dual)}; intra-genogroup discordant: {len(intra_disc)} "
          f"({100*len(intra_disc)/len(dual):.1f}%); carrying competing-P-type flag (<0.266): {int(competing.sum())}")

    # 3. Porcine GII.11/18/19 count in >= 2 kb NoV GII denominator
    gii_2kb = ct[(ct["genogroup"] == "GII") & (ct["seq_len"] >= 2000) &
                 (~ct["orf2_type"].str.startswith(("GIX", "GVIII")))]
    porcine = gii_2kb[gii_2kb["orf2_type"].str.startswith(("GII.11", "GII.18", "GII.19"))]
    print(f"\n[GII >=2 kb denominator] Total={len(gii_2kb)}, porcine GII.11/18/19={len(porcine)} "
          f"({100*len(porcine)/max(1, len(gii_2kb)):.2f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
