#!/usr/bin/env python3
"""Prospective post-February 2024 validation of CaliciTyper on recently circulating
norovirus GII.4 variants (San Francisco, Wichita, Hong Kong), 2025 GII.17[P17]
resurgence genomes, and 2025-2026 sapovirus genomes absent from both the bundled
reference bundle (v0.8.1) and the February 2024 GenBank benchmark panel.

Usage:
    python benchmarking/scripts/validate_post2024_lineages.py --outdir results/post2024
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

from Bio import SeqIO

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# Prospective panel: strictly absent from reference_accessions.tsv and rivm_accessions.tsv
PANEL = [
    # (accession, lineage_group, expected_description)
    # Unrepresented post-Sydney GII.4 variants
    ("QB208943.1", "GII.4_San_Francisco", "2026 ZA GII.4 San Francisco VP1 (541 aa, Site A ins)"),
    ("QB208944.1", "GII.4_San_Francisco", "2026 ZA GII.4 San Francisco VP1 (541 aa, Site A ins)"),
    ("PZ823416.1", "GII.4_San_Francisco", "2026 ZA GII.4 San Francisco VP1 (541 aa, Site A ins)"),
    ("PQ207944.1", "GII.4_Wichita", "2025 USA GII.4 Wichita[P4] complete genome"),
    ("PQ207945.1", "GII.4_Wichita", "2025 USA GII.4 Wichita[P4] complete genome"),
    ("PQ207946.1", "GII.4_Wichita", "2025 USA GII.4 Wichita[P4] complete genome"),
    ("MW521097.1", "GII.4_Hong_Kong", "GII.4 Hong Kong complete VP1 CDS"),
    ("MW521098.1", "GII.4_Hong_Kong", "GII.4 Hong Kong complete VP1 CDS"),
    # 2025 GII.17[P17] global resurgence genomes
    ("PZ484696.1", "GII.17_2025", "2025 JP GII.17[P17] complete genome"),
    ("PZ484697.1", "GII.17_2025", "2025 JP GII.17[P17] complete genome"),
    ("PZ484698.1", "GII.17_2025", "2025 JP GII.17[P17] complete genome"),
    # 2025-2026 Sapovirus complete genomes
    ("PZ862055.1", "SaV_2026", "2026 human Sapovirus GI.1 complete genome"),
    ("PZ862058.1", "SaV_2026", "2026 human Sapovirus GV.1 complete genome"),
    ("PZ827271.1", "SaV_2025", "2025 Sapovirus GII.3 complete genome"),
    ("PZ827272.1", "SaV_2025", "2025 Sapovirus GII.3 complete genome"),
    ("PZ660279.1", "SaV_2025", "2025 Sapovirus HNZZ2025 complete genome"),
    ("PZ305700.1", "SaV_2025_porcine", "2025 porcine Sapovirus GIII complete genome"),
    ("PZ252754.1", "SaV_2026", "2026 Sapovirus HMU-SaV-1 complete genome"),
    ("PZ252755.1", "SaV_2026", "2026 Sapovirus HMU-SaV-2 complete genome"),
]


def fetch_fasta(accessions: list[str], out_fa: Path) -> None:
    if out_fa.exists() and out_fa.stat().st_size > 1000:
        return
    url = f"{EUTILS}?db=nuccore&id={','.join(accessions)}&rettype=fasta&retmode=text"
    req = urllib.request.Request(url, headers={"User-Agent": "calicityper-prospective-benchmark"})
    time.sleep(0.6)
    with urllib.request.urlopen(req, timeout=60) as r:
        txt = r.read().decode()
    out_fa.write_text(txt, encoding="utf-8")


def extract_gii4_vp1_cds(fasta_in: Path, gii4_accs: set[str], out_fa: Path) -> int:
    """Extract complete ORF2 VP1 CDS for GII.4 records (handles both VP1-only and whole-genome entries)."""
    from calicityper import antigenic as ag

    out_recs = []
    for rec in SeqIO.parse(str(fasta_in), "fasta"):
        if rec.id not in gii4_accs and rec.id.split(".")[0] not in {a.split(".")[0] for a in gii4_accs}:
            continue
        seq = str(rec.seq).upper().replace("U", "T")
        if 1500 <= len(seq) <= 1750:
            out_recs.append((rec.id, seq))
            continue
        # Search all 3 forward frames for longest ATG..stop ORF in VP1 length range (525-560 aa)
        best = None
        for frame in range(3):
            s = seq[frame:]
            i = 0
            while i + 3 <= len(s):
                if s[i:i + 3] == "ATG":
                    j = i + 3
                    while j + 3 <= len(s):
                        cod = s[j:j + 3]
                        if cod in ("TAA", "TAG", "TGA"):
                            nt_len = j + 3 - i
                            if 525 * 3 <= nt_len <= 560 * 3:
                                cand = s[i:j + 3]
                                aa = ag._to_vp1_aa(cand)
                                cont, virus, gg, _ = ag.nearest_vp1_reference(aa)
                                if virus == "norovirus" and gg == "GII":
                                    if best is None or cont > best[0]:
                                        best = (cont, cand)
                            break
                        j += 3
                i += 3
        if best is not None:
            out_recs.append((rec.id, best[1]))
    with out_fa.open("w", encoding="utf-8") as fh:
        for rid, sq in out_recs:
            fh.write(f">{rid}\n{sq}\n")
    return len(out_recs)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", type=Path, default=Path("results/post2024"))
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    accs = [row[0] for row in PANEL]
    meta = {row[0]: (row[1], row[2]) for row in PANEL}
    fa = args.outdir / "post2024_panel.fasta"
    fetch_fasta(accs, fa)

    # 1. Run calicityper type
    typed_tsv = args.outdir / "post2024_typed.tsv"
    subprocess.run(
        [sys.executable, "-m", "calicityper.cli", "type", str(fa), "-o", str(typed_tsv),
         "--threads", str(args.threads)],
        check=True,
    )

    # 2. Extract GII.4 VP1 CDS and run calicityper antigenic --unaligned
    gii4_accs = {row[0] for row in PANEL if row[1].startswith("GII.4")}
    gii4_fa = args.outdir / "post2024_gii4_vp1.fasta"
    n_gii4 = extract_gii4_vp1_cds(fa, gii4_accs, gii4_fa)
    ag_tsv = args.outdir / "post2024_antigenic.tsv"
    pdimer_fa = args.outdir / "post2024_pdimer.faa"
    if n_gii4 > 0:
        subprocess.run(
            [sys.executable, "-m", "calicityper.cli", "antigenic", str(gii4_fa),
             "--unaligned", "-o", str(ag_tsv), "--export-novel-pdimer", str(pdimer_fa),
             "--threads", str(args.threads)],
            check=True,
        )

    print("\n=== PROSPECTIVE POST-FEB 2024 TYPING SUMMARY ===")
    with typed_tsv.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            grp, desc = meta.get(r["query"], ("?", ""))
            print(
                f"{r['query']:12s} | {grp:19s} | gg={r['genogroup']:28s} | "
                f"orf1={r['orf1_type']:10s} ({r.get('orf1_support','') or r.get('orf1_distance','')}) [{r.get('orf1_accepted','')[:18]}] | "
                f"orf2={r['orf2_type']:16s} ({r.get('orf2_support','') or r.get('orf2_distance','')}) [{r.get('orf2_accepted','')[:18]}] | "
                f"ci1={r.get('orf1_distance_ci','')} ci2={r.get('orf2_distance_ci','')} | "
                f"imm={r.get('immunotype','')}/{r.get('evolutionary_regime','')}"
            )

    if ag_tsv.exists():
        print("\n=== PROSPECTIVE GII.4 ANTIGENIC PROFILING (--unaligned) ===")
        with ag_tsv.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                grp, _ = meta.get(r["query"], ("?", ""))
                print(
                    f"{r['query']:12s} | {grp:19s} | ref={r['reference']:20s} | "
                    f"aa_diff={r['aa_differences']:>2s} | sites={r['mutated_site_count']}/5 | "
                    f"alert={r['sequence_antigenic_alert']:5s} | siteA={r['site_A_changes']} | "
                    f"rad={r['site_radicality']}"
                )

    # 3. Prospective out-of-sample evaluation of the 0.30 6-mer GII.4 input guard across all 19 genomes
    from calicityper import antigenic as ag
    print("\n=== PROSPECTIVE 0.30 6-MER GII.4 INPUT GUARD CHECK (n=19) ===")
    guard_pass, guard_refuse = 0, 0
    for rec in SeqIO.parse(str(fa), "fasta"):
        s = str(rec.seq).upper()
        cands = []
        for fr in range(3):
            tr = str(rec.seq[fr:fr + ((len(s) - fr) // 3) * 3].translate())
            for seg in tr.split("*"):
                if len(seg) >= 500:
                    if len(seg) > 1000:
                        cands.append(seg[-565:])
                    else:
                        idx = seg.find("M")
                        cands.append(seg[idx:] if idx >= 0 and len(seg) - idx >= 500 else seg)
        hit = None
        for c in cands:
            try:
                ref_acc, score = ag.check_gii_input(rec.id, c)
                hit = (ref_acc, score)
                break
            except ag.AntigenicError:
                pass
        grp, _ = meta.get(rec.id, ("?", ""))
        if hit:
            guard_pass += 1
            print(f"PASS   {rec.id:12s} ({grp:19s}) nearest={hit[0]} containment={hit[1]:.4f}")
        else:
            guard_refuse += 1
            print(f"REFUSE {rec.id:12s} ({grp:19s}) non-GII.4 rejected cleanly")
    print(f"Prospective guard totals: {guard_pass} accepted, {guard_refuse} refused")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
