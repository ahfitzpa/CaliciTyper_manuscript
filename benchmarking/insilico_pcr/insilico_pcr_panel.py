#!/usr/bin/env python3
"""In silico PCR amplicon generator across a Caliciviridae FASTA panel (Idea 1).

Features:
- Native IUPAC + deoxyinosine ('I' -> A/C/G/T) degenerate primer matching
  (essential for MON431 and MON432 PolCap dual-typing primers).
- Configurable total mismatch tolerance (--max-mismatches, default 3) and
  3'-clamp strictness (--three-prime-clamp, default 2 bases with 0 mismatches)
  so realistic RT-PCR primer binding is modelled rather than exact regex only.
- Separates (a) template span eligibility (via optional coordinate table or
  minimum template length --min-template-len, default 2000 nt for dropout
  accounting) from (b) primer-mismatch dropout on full-span genomes.
- Emits both primer-trimmed (biological insert) and full (primer-inclusive)
  amplicon FASTA files per assay plus a machine-readable summary TSV and a
  per-sequence hit log TSV.

Usage:
  python scripts/insilico_pcr_panel.py \
      --fasta panel_5986.fasta \
      --primers primers_caliciviridae.tsv \
      --exclude-accessions reference_accessions.tsv \
      --outdir results/insilico_pcr
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np

# Complete IUPAC nucleotide ambiguity table + deoxyinosine ('I')
IUPAC_SETS: Dict[str, Set[str]] = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"}, "U": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"},
    "B": {"C", "G", "T"}, "D": {"A", "G", "T"},
    "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
    "I": {"A", "C", "G", "T"},  # deoxyinosine in MON431/MON432
}

COMPLEMENT = str.maketrans("ACGTRYMKWSBDHVNIacgtrymkwsbdhvni",
                           "TGCAYRKMSWVHDBNItgcayrkmswvhdbni")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    chunks: List[str] = []
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper().replace("U", "T")))
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper().replace("U", "T")))
    return records


def _primer_match_matrix(primer: str) -> np.ndarray:
    """Boolean (len(primer), 256) lookup table: True where primer[i] matches ASCII base."""
    mat = np.zeros((len(primer), 256), dtype=np.bool_)
    for i, ch in enumerate(primer.upper()):
        allowed = IUPAC_SETS.get(ch, set())
        for base in allowed:
            mat[i, ord(base)] = True
        # An ambiguous template character matches if all its possibilities are covered,
        # or if it shares at least one base (permissive template ambiguity matching):
        for t_ch, t_set in IUPAC_SETS.items():
            if t_ch != "N" and (t_set & allowed):
                mat[i, ord(t_ch)] = True
    return mat


def find_best_binding(
    seq_bytes: np.ndarray,
    primer_mat: np.ndarray,
    max_mismatches: int,
    three_prime_clamp: int,
    is_reverse_on_plus: bool = False,
) -> Optional[Tuple[int, int]]:
    """Vectorised sliding-window search for the lowest-mismatch primer site.

    For forward primer (5'->3' on + strand): 3' end is the LAST `three_prime_clamp` bases.
    For reverse primer (revcomp searched on + strand): the 3' extensible end of the
    reverse primer sits at the FIRST `three_prime_clamp` bases on the + strand!

    Returns (start_0based, mismatches) or None.
    """
    plen = primer_mat.shape[0]
    slen = seq_bytes.shape[0]
    if slen < plen:
        return None
    windows = np.lib.stride_tricks.sliding_window_view(seq_bytes, plen)  # (slen - plen + 1, plen)
    # Evaluate matches column-by-column across all windows simultaneously
    matches = np.empty(windows.shape, dtype=np.bool_)
    for i in range(plen):
        matches[:, i] = primer_mat[i, windows[:, i]]
    mismatches = plen - matches.sum(axis=1)

    mask = mismatches <= max_mismatches
    if three_prime_clamp > 0 and three_prime_clamp <= plen:
        if is_reverse_on_plus:
            clamp_ok = matches[:, :three_prime_clamp].all(axis=1)
        else:
            clamp_ok = matches[:, -three_prime_clamp:].all(axis=1)
        mask &= clamp_ok

    cand = np.flatnonzero(mask)
    if cand.size == 0:
        return None
    best_idx = int(cand[np.argmin(mismatches[cand])])
    return best_idx, int(mismatches[best_idx])


def extract_amplicon(
    seq: str,
    fwd_mat: np.ndarray,
    rev_rc_mat: np.ndarray,
    fwd_len: int,
    rev_len: int,
    expected_bp: int,
    max_mismatches: int,
    three_prime_clamp: int,
    size_tolerance_frac: float = 0.35,
) -> Optional[Dict[str, object]]:
    """Try + strand then - strand; return amplicon dict if valid product size."""
    min_bp = max(fwd_len + rev_len + 10, int(expected_bp * (1.0 - size_tolerance_frac)))
    max_bp = int(expected_bp * (1.0 + size_tolerance_frac)) + 60

    for strand, s in (("+", seq), ("-", revcomp(seq))):
        arr = np.frombuffer(s.encode("ascii", errors="replace"), dtype=np.uint8)
        f_hit = find_best_binding(arr, fwd_mat, max_mismatches, three_prime_clamp, is_reverse_on_plus=False)
        if f_hit is None:
            continue
        f_pos, f_mm = f_hit
        sub_offset = f_pos + fwd_len
        if sub_offset >= len(s):
            continue
        r_hit = find_best_binding(arr[sub_offset:], rev_rc_mat, max_mismatches, three_prime_clamp, is_reverse_on_plus=True)
        if r_hit is None:
            continue
        r_rel, r_mm = r_hit
        r_pos = sub_offset + r_rel
        r_end = r_pos + rev_len
        full_len = r_end - f_pos
        if not (min_bp <= full_len <= max_bp):
            continue
        full_amp = s[f_pos:r_end]
        trimmed_amp = s[f_pos + fwd_len:r_pos]
        return {
            "strand": strand,
            "start": f_pos + 1,
            "end": r_end,
            "full_len": len(full_amp),
            "trimmed_len": len(trimmed_amp),
            "fwd_mismatches": f_mm,
            "rev_mismatches": r_mm,
            "full_seq": full_amp,
            "trimmed_seq": trimmed_amp,
        }
    return None


def load_excluded_accessions(path: Optional[Path]) -> Set[str]:
    """Accessions to exclude, versioned and unversioned.

    A table with a header naming an accession column (`accession`, `id` or
    `seq_id`) is read from that column -- CaliciTyper's
    reference_accessions.tsv is `virus, region, genogroup, type, accession,
    nt`. Anything else is read as a one-accession-per-line list (first
    tab/comma field). Reading the first column of the reference table used to
    yield virus names, so no reference was ever excluded (2026-11-20).
    """
    if not path or not path.exists():
        return set()
    with open(path, encoding="utf-8") as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    if not lines:
        return set()
    sep = "\t" if "\t" in lines[0] else ","
    header = [h.strip().lower() for h in lines[0].split(sep)]
    col, body = 0, lines
    for name in ("accession", "id", "seq_id"):
        if name in header:
            col, body = header.index(name), lines[1:]
            break
    excl: Set[str] = set()
    for line in body:
        fields = line.split(sep)
        tok = fields[col].strip() if col < len(fields) else ""
        if tok and tok.lower() not in ("accession", "id", "seq_id"):
            excl.add(tok)
            excl.add(tok.split(".")[0])
    return excl


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True, type=Path, help="Input multi-FASTA panel (e.g. 5,986 GenBank sequences)")
    ap.add_argument("--primers", default=Path(__file__).with_name("primers_caliciviridae.tsv"), type=Path,
                    help="TSV defining primer pairs [default: primers_caliciviridae.tsv]")
    ap.add_argument("--exclude-accessions", type=Path, default=None,
                    help="Optional TSV/TXT of bundled reference accessions to exclude from non-circular evaluation")
    ap.add_argument("--max-mismatches", type=int, default=3,
                    help="Maximum mismatches per primer [default: 3]")
    ap.add_argument("--three-prime-clamp", type=int, default=2,
                    help="Number of 3'-terminal primer bases requiring 0 mismatches [default: 2]")
    ap.add_argument("--min-genome-len", type=int, default=2000,
                    help="Minimum parent sequence length counted as long-template for dropout rate reporting [default: 2000]")
    ap.add_argument("--outdir", required=True, type=Path, help="Output directory")
    args = ap.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    excl = load_excluded_accessions(args.exclude_accessions)
    records = read_fasta(args.fasta)

    kept_records = [
        (qid, seq) for qid, seq in records
        if qid not in excl and qid.split(".")[0] not in excl and qid.split("|")[-1].split(".")[0] not in excl
    ]
    print(f"[insilico_pcr] Loaded {len(records)} sequences ({len(kept_records)} after reference exclusion)")

    with open(args.primers, newline="", encoding="utf-8") as fh:
        assays = list(csv.DictReader(fh, delimiter="\t"))

    summary_rows = []
    hit_log_path = args.outdir / "insilico_pcr_hits.tsv"
    with open(hit_log_path, "w", newline="", encoding="utf-8") as log_fh:
        log_writer = csv.DictWriter(
            log_fh,
            fieldnames=["assay_id", "virus", "target_region", "seq_id", "parent_len",
                        "strand", "start", "end", "full_len", "trimmed_len",
                        "fwd_mismatches", "rev_mismatches"],
            delimiter="\t",
        )
        log_writer.writeheader()

        for assay in assays:
            aid = assay["assay_id"]
            fwd_seq = assay["fwd_seq"].strip()
            rev_seq = assay["rev_seq"].strip()
            exp_bp = int(assay["expected_bp"])
            fwd_mat = _primer_match_matrix(fwd_seq)
            rev_rc_mat = _primer_match_matrix(revcomp(rev_seq))

            full_fa = args.outdir / f"{aid}.full.fasta"
            trim_fa = args.outdir / f"{aid}.trimmed.fasta"
            n_amp_all = 0
            n_long = 0
            n_amp_long = 0
            trim_lengths: List[int] = []

            with open(full_fa, "w", encoding="utf-8") as f_full, \
                 open(trim_fa, "w", encoding="utf-8") as f_trim:
                for qid, seq in kept_records:
                    is_long = len(seq) >= args.min_genome_len
                    if is_long:
                        n_long += 1
                    hit = extract_amplicon(
                        seq, fwd_mat, rev_rc_mat, len(fwd_seq), len(rev_seq),
                        expected_bp=exp_bp,
                        max_mismatches=args.max_mismatches,
                        three_prime_clamp=args.three_prime_clamp,
                    )
                    if hit is None:
                        continue
                    n_amp_all += 1
                    if is_long:
                        n_amp_long += 1
                    trim_lengths.append(int(hit["trimmed_len"]))
                    f_full.write(f">{qid}\n{hit['full_seq']}\n")
                    if int(hit["trimmed_len"]) >= 30:
                        f_trim.write(f">{qid}\n{hit['trimmed_seq']}\n")
                    log_writer.writerow({
                        "assay_id": aid,
                        "virus": assay["virus"],
                        "target_region": assay["target_region"],
                        "seq_id": qid,
                        "parent_len": len(seq),
                        "strand": hit["strand"],
                        "start": hit["start"],
                        "end": hit["end"],
                        "full_len": hit["full_len"],
                        "trimmed_len": hit["trimmed_len"],
                        "fwd_mismatches": hit["fwd_mismatches"],
                        "rev_mismatches": hit["rev_mismatches"],
                    })

            med_trim = int(np.median(trim_lengths)) if trim_lengths else 0
            summary_rows.append({
                "assay_id": aid,
                "virus": assay["virus"],
                "target_region": assay["target_region"],
                "expected_bp": exp_bp,
                "n_panel_sequences": len(kept_records),
                "n_amplified_all": n_amp_all,
                "n_long_templates": n_long,
                "n_amplified_long": n_amp_long,
                "median_trimmed_nt": med_trim,
                "full_fasta": str(full_fa.name),
                "trimmed_fasta": str(trim_fa.name),
            })
            print(f"  {aid:30s}: {n_amp_all:5d} amplicons (median insert {med_trim:4d} nt)")

    sum_path = args.outdir / "insilico_pcr_summary.tsv"
    with open(sum_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)
    print(f"[insilico_pcr] Wrote {sum_path} and {hit_log_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
