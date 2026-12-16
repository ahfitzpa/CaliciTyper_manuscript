#!/usr/bin/env python3
"""Print compact side-by-side summaries of the multi-assay in silico PCR sweep."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def target_levels(virus: str, target_region: str) -> list[str]:
    if virus == "sapovirus":
        return ["orf1"] if "RdRp" in target_region else ["orf2"]
    if "dual" in target_region.lower() or ("ORF1" in target_region and "ORF2" in target_region):
        return ["orf1", "orf2", "dual", "gii4_variant"]
    if "ORF1" in target_region:
        return ["orf1"]
    return ["orf2", "gii4_variant"]


def fmt_cell(row: dict[str, str] | None) -> str:
    if row is None:
        return f"{'-':>13}"
    cr = f"{100.0 * float(row['accepted_call_rate']):5.1f}"
    pr = "   NA" if row["accepted_precision"] == "NA" else f"{100.0 * float(row['accepted_precision']):5.1f}"
    return f"{cr}%/{pr}%"


def print_mode_table(meta: dict[str, dict[str, str]], by_key: dict, mode: str, min_sites: list[str]) -> None:
    cols = " | ".join(f"m{ms} CR/Pr".rjust(13) for ms in min_sites)
    hdr = f"{'assay_id':34} {'exp':>4} {'trm':>4} {'lvl':>5} {'n':>4} | {cols}"
    print(f"\n=== {mode.upper()} AMPLICONS (ordered by virus, expected_bp) ===")
    print(hdr)
    print("-" * len(hdr))
    ordered = sorted(meta.items(), key=lambda kv: (kv[1]["virus"], int(kv[1]["expected_bp"]), kv[0]))
    for aid, m in ordered:
        if int(m["n_amplified_all"]) == 0:
            continue
        for lvl in target_levels(m["virus"], m["target_region"]):
            first = by_key.get((aid, mode, min_sites[0], lvl))
            if not first or int(first["n_eligible"]) == 0:
                continue
            if lvl == "gii4_variant":
                any_called = any(
                    (aid, mode, ms, lvl) in by_key
                    and float(by_key[(aid, mode, ms, lvl)]["accepted_call_rate"]) > 0.0
                    for ms in min_sites
                )
                if not any_called:
                    continue
            cells = [fmt_cell(by_key.get((aid, mode, ms, lvl))) for ms in min_sites]
            print(
                f"{aid:34} {m['expected_bp']:>4} {m['median_trimmed_nt']:>4} "
                f"{lvl[:5]:>5} {first['n_eligible']:>4} | " + " | ".join(cells)
            )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary", default="outputs/insilico_pcr_summary.tsv")
    ap.add_argument("--sweep", default="outputs/amplicon_accuracy_sweep.tsv")
    args = ap.parse_args()

    meta: dict[str, dict[str, str]] = {}
    with Path(args.summary).open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meta[row["assay_id"]] = row

    with Path(args.sweep).open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    modes = sorted({r["amplicon_mode"] for r in rows})
    min_sites = sorted({r["min_sites"] for r in rows}, key=int)
    print(f"Modes present: {modes} | min_sites: {min_sites} | Total rows: {len(rows)}")

    by_key = {(r["assay_id"], r["amplicon_mode"], r["min_sites"], r["level"]): r for r in rows}
    for mode in modes:
        print_mode_table(meta, by_key, mode, min_sites)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
