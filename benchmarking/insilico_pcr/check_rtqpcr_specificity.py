#!/usr/bin/env python3
"""In silico genogroup specificity check of classic NoV GI/GII RT-qPCR assays.

Tests five standard ORF1-ORF2 junction RT-qPCR primer/probe sets (ISO 15216,
Kageyama 2003, Jothikumar 2005) against the 5,986-sequence Caliciviridae
GenBank panel, reporting hits both for primers-only and primers+probe stratified
by CaliciTyper genogroup (NoV GI, GII, GIX, GIV, GVIII, other NoV, Sapovirus,
Other/unassigned). Reports counts across all records AND detection percentages
on >= 2,000 nt templates (which typically span the ORF1-ORF2 junction).
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from insilico_pcr_panel import (  # noqa: E402
    _primer_match_matrix,
    find_best_binding,
    read_fasta,
    revcomp,
)

# Verified published 5'->3' sequences for standard NoV GI / GII RT-qPCR assays.
# Probes may bind either strand inside the amplicon; RING1 uses RING1a OR RING1b.
RTQPCR_ASSAYS: List[Dict[str, object]] = [
    {
        "assay_id": "ISO15216_GI_QNIF4_NV1LCR",
        "label": "ISO 15216 GI (QNIF4/NV1LCR)",
        "target_gg": "NoV GI",
        "fwd": "CGCTGGATGCGNTTCCAT",
        "rev": "CCTTAGACGCCATCATCATTTAC",
        "probes": ["TGGACAGGAGAYCGCRATCT"],  # NVGG1p
        "expected_bp": 86,
        "citation": "da Silva et al. 2007 / Svraka et al. 2007 / ISO 15216",
    },
    {
        "assay_id": "Kageyama_GI_COG1F_COG1R",
        "label": "Kageyama GI (COG1F/COG1R)",
        "target_gg": "NoV GI",
        "fwd": "CGYTGGATGCGNTTYCATGA",
        "rev": "CTTAGACGCCATCATCATTYAC",
        "probes": ["AGATYGCGATCYCCTGTCCA", "AGATCGCGGTCTCCTGTCCA"],  # RING1a / RING1b
        "expected_bp": 85,
        "citation": "Kageyama et al. 2003",
    },
    {
        "assay_id": "ISO15216_GII_QNIF2_COG2R",
        "label": "ISO 15216 GII (QNIF2/COG2R)",
        "target_gg": "NoV GII",
        "fwd": "ATGTTCAGRTGGATGAGRTTCTCWGA",
        "rev": "TCGACGCCATCTTCATTCACA",
        "probes": ["AGCACGTGGGAGGGCGATCG"],  # QNIFS
        "expected_bp": 89,
        "citation": "Loisy et al. 2005 / Kageyama et al. 2003 / ISO 15216",
    },
    {
        "assay_id": "Kageyama_GII_COG2F_COG2R",
        "label": "Kageyama GII (COG2F/COG2R)",
        "target_gg": "NoV GII",
        "fwd": "CARGARBCNATGTTYAGRTGGATGAG",
        "rev": "TCGACGCCATCTTCATTCACA",
        "probes": ["TGGGAGGGCGATCGCAATCT"],  # RING2-TP
        "expected_bp": 98,
        "citation": "Kageyama et al. 2003",
    },
    {
        "assay_id": "Jothikumar_GII_JJV2F_COG2R",
        "label": "Jothikumar GII (JJV2F/COG2R)",
        "target_gg": "NoV GII",
        "fwd": "CAAGAGTCAATGTTTAGGTGGATGAG",
        "rev": "TCGACGCCATCTTCATTCACA",
        "probes": ["TGGGAGGGCGATCGCAATCT"],  # RING2-TP
        "expected_bp": 98,
        "citation": "Jothikumar et al. 2005 / Kageyama et al. 2003",
    },
]

GROUP_BUCKETS = [
    "NoV GI",
    "NoV GII",
    "NoV GIX",
    "NoV GVIII",
    "NoV GIV",
    "NoV other (GIII/V-VII/X)",
    "Sapovirus",
    "Other / unassigned",
]


def classify_genogroup_bucket(genogroup: str, orf2_type: str = "") -> str:
    g = (genogroup or "").strip()
    o2 = (orf2_type or "").strip()
    if g.startswith("Caliciviridae_Sapovirus"):
        return "Sapovirus"
    if g == "GI":
        return "NoV GI"
    if g == "GII":
        if o2.startswith("GIX"):
            return "NoV GIX"
        if o2.startswith("GVIII"):
            return "NoV GVIII"
        return "NoV GII"
    if g == "GIX":
        return "NoV GIX"
    if g == "GVIII":
        return "NoV GVIII"
    if g == "GIV":
        return "NoV GIV"
    if g in ("GIII", "GV", "GVI", "GVII", "GX"):
        return "NoV other (GIII/V-VII/X)"
    return "Other / unassigned"


def load_genogroup_map(typed_tsv: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    with open(typed_tsv, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            q = (row.get("query") or "").strip().split()[0]
            if not q:
                continue
            out[q] = classify_genogroup_bucket(
                row.get("genogroup", ""),
                row.get("orf2_type", ""),
            )
    return out


def _probe_binds(amplicon: str, probe_mats: List[Tuple[np.ndarray, np.ndarray]], max_mm: int) -> bool:
    if len(amplicon) < 10:
        return False
    amp_bytes = np.frombuffer(amplicon.encode("ascii", errors="ignore"), dtype=np.uint8)
    for pf, pr in probe_mats:
        if find_best_binding(amp_bytes, pf, max_mm, 0, is_reverse_on_plus=False) is not None:
            return True
        if find_best_binding(amp_bytes, pr, max_mm, 0, is_reverse_on_plus=False) is not None:
            return True
    return False


def _match_amplicon(
    seq: str,
    fwd_mat: np.ndarray,
    rev_rc_mat: np.ndarray,
    min_bp: int,
    max_bp: int,
    max_mm: int,
    clamp: int,
) -> Optional[str]:
    for candidate in (seq, revcomp(seq)):
        sb = np.frombuffer(candidate.encode("ascii", errors="ignore"), dtype=np.uint8)
        f_hit = find_best_binding(sb, fwd_mat, max_mm, clamp, is_reverse_on_plus=False)
        if f_hit is None:
            continue
        r_hit = find_best_binding(sb, rev_rc_mat, max_mm, clamp, is_reverse_on_plus=True)
        if r_hit is None:
            continue
        f_start, _ = f_hit
        r_start, _ = r_hit
        r_end = r_start + rev_rc_mat.shape[0]
        amp_len = r_end - f_start
        if min_bp <= amp_len <= max_bp:
            return candidate[f_start:r_end]
    return None


def evaluate_rtqpcr(
    records: List[Tuple[str, str]],
    gg_map: Dict[str, str],
    max_mm: int = 3,
    probe_max_mm: int = 2,
    clamp: int = 2,
    min_len: int = 80,
    long_len: int = 2000,
) -> List[Dict[str, object]]:
    compiled = []
    for a in RTQPCR_ASSAYS:
        fwd = str(a["fwd"])
        rev = str(a["rev"])
        exp = int(a["expected_bp"])
        probes = [str(p) for p in a["probes"]]  # type: ignore[union-attr]
        compiled.append((
            a,
            _primer_match_matrix(fwd),
            _primer_match_matrix(revcomp(rev)),
            [(_primer_match_matrix(p), _primer_match_matrix(revcomp(p))) for p in probes],
            max(len(fwd) + len(rev) + 5, int(exp * 0.65)),
            int(exp * 1.35) + 40,
        ))

    grp_all: Counter[str] = Counter()
    grp_2kb: Counter[str] = Counter()
    hits_all: Dict[Tuple[str, str, str], int] = defaultdict(int)
    hits_2kb: Dict[Tuple[str, str, str], int] = defaultdict(int)
    tot_all: Dict[Tuple[str, str], int] = defaultdict(int)

    for rec_id, seq in records:
        slen = len(seq)
        if slen < min_len:
            continue
        bucket = gg_map.get(rec_id, "Other / unassigned")
        grp_all[bucket] += 1
        is_long = slen >= long_len
        if is_long:
            grp_2kb[bucket] += 1
        for a, f_mat, r_mat, p_mats, lo, hi in compiled:
            amp = _match_amplicon(seq, f_mat, r_mat, lo, hi, max_mm, clamp)
            if amp is None:
                continue
            aid = str(a["assay_id"])
            hits_all[(aid, "primers_only", bucket)] += 1
            tot_all[(aid, "primers_only")] += 1
            if is_long:
                hits_2kb[(aid, "primers_only", bucket)] += 1
            if _probe_binds(amp, p_mats, probe_max_mm):
                hits_all[(aid, "primers_plus_probe", bucket)] += 1
                tot_all[(aid, "primers_plus_probe")] += 1
                if is_long:
                    hits_2kb[(aid, "primers_plus_probe", bucket)] += 1

    rows: List[Dict[str, object]] = []
    for a, *_ in compiled:
        aid = str(a["assay_id"])
        for mode in ("primers_only", "primers_plus_probe"):
            at = tot_all[(aid, mode)]
            for bucket in GROUP_BUCKETS:
                nh = hits_all[(aid, mode, bucket)]
                ng = grp_all[bucket]
                nh2 = hits_2kb[(aid, mode, bucket)]
                ng2 = grp_2kb[bucket]
                rows.append({
                    "assay_id": aid,
                    "label": a["label"],
                    "target_genogroup": a["target_gg"],
                    "mode": mode,
                    "detected_genogroup": bucket,
                    "n_hits": nh,
                    "n_group_total": ng,
                    "pct_of_group": round(100.0 * nh / ng, 2) if ng else 0.0,
                    "n_hits_2kb": nh2,
                    "n_group_2kb": ng2,
                    "pct_of_2kb": round(100.0 * nh2 / ng2, 2) if ng2 else 0.0,
                    "pct_of_assay_hits": round(100.0 * nh / at, 2) if at else 0.0,
                    "assay_total_hits": at,
                })
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True, type=Path, help="Input Caliciviridae FASTA (e.g. rivm_all.fasta)")
    ap.add_argument("--typed-tsv", required=True, type=Path, help="CaliciTyper typed TSV for genogroup labels")
    ap.add_argument("--out-tsv", required=True, type=Path, help="Output summary TSV path")
    ap.add_argument("--max-mismatches", type=int, default=3)
    ap.add_argument("--probe-max-mismatches", type=int, default=2)
    ap.add_argument("--three-prime-clamp", type=int, default=2)
    args = ap.parse_args()

    records = read_fasta(args.fasta)
    gg_map = load_genogroup_map(args.typed_tsv)
    rows = evaluate_rtqpcr(
        records,
        gg_map,
        max_mm=args.max_mismatches,
        probe_max_mm=args.probe_max_mismatches,
        clamp=args.three_prime_clamp,
    )

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "assay_id", "label", "target_genogroup", "mode", "detected_genogroup",
        "n_hits", "n_group_total", "pct_of_group",
        "n_hits_2kb", "n_group_2kb", "pct_of_2kb",
        "pct_of_assay_hits", "assay_total_hits",
    ]
    with open(args.out_tsv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print(f"Wrote {args.out_tsv} ({len(rows)} rows across {len(records)} sequences)")
    for mode in ("primers_plus_probe", "primers_only"):
        print(f"\n=== RT-qPCR specificity ({mode}, >=2 kb templates) ===")
        for a in RTQPCR_ASSAYS:
            aid = str(a["assay_id"])
            sub = [r for r in rows if r["assay_id"] == aid and r["mode"] == mode and int(r["n_hits"]) > 0]
            parts = [
                f"{r['detected_genogroup']}={r['n_hits_2kb']}/{r['n_group_2kb']} ({r['pct_of_2kb']}%)"
                for r in sub
            ]
            print(f"  {a['label']:32s} | " + (", ".join(parts) if parts else "0 hits"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
