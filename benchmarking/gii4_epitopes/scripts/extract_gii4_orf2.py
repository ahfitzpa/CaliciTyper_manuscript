#!/usr/bin/env python3
"""Extract real GII.4 ORF2 (VP1) CDS from whole-genome records.

Written for the `calicityper antigenic --unaligned` smoke test. The RIVM panel
holds genomes of 2,000-7,967 nt, not ORF2 CDS, and antigenic._to_vp1_aa
translates frame 1 from position 0 -- on a genome that yields ORF1, not VP1.

Per genome: take every maximal ATG..stop ORF in all three frames, translate,
and keep the one whose translation has the highest 6-mer containment against a
bundled GII.4 VP1 reference. Accept only 520-560 aa at containment >= 0.60.
Both gates are asserted on output, so a wrong extraction fails loudly rather
than producing a plausible-looking FASTA.
"""
import argparse
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3] / "calicityper"
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from Bio.Seq import Seq                                    # noqa: E402
from calicityper import antigenic as ag                    # noqa: E402

MIN_AA, MAX_AA = 520, 560
MIN_CONTAINMENT = 0.60


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.upper())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def candidate_orfs(nt):
    """(nt_start, aa) for every maximal ATG..stop ORF in all three frames."""
    out = []
    for frame in range(3):
        usable = len(nt) - frame
        usable -= usable % 3
        if usable < MIN_AA * 3:
            continue
        prot = str(Seq(nt[frame:frame + usable]).translate(to_stop=False))
        start = 0
        for seg in prot.split("*"):
            m = seg.find("M")
            if m != -1 and len(seg) - m >= MIN_AA:
                out.append((frame + 3 * (start + m), seg[m:]))
            start += len(seg) + 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--typed", required=True)
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    refs = ag.load_gii4_variant_references()
    ref_kmers = [(rid, ag._kmers(rseq)) for rid, rseq in refs]
    print(f"{len(refs)} bundled GII.4 VP1 references")

    with open(a.typed, newline="", encoding="utf-8") as fh:
        wanted = [r["query"] for r in csv.DictReader(fh, delimiter="\t")
                  if (r.get("orf2_type") or "").startswith("GII.4")]
    print(f"{len(wanted)} records typed GII.4 in {Path(a.typed).name}")

    seqs = read_fasta(a.fasta)
    kept = []
    for acc in wanted:
        nt = seqs.get(acc)
        if not nt:
            continue
        best = None
        for nt_start, aa in candidate_orfs(nt):
            if not (MIN_AA <= len(aa) <= MAX_AA):
                continue
            qk = ag._kmers(aa)
            for rid, rk in ref_kmers:
                c = len(qk & rk) / max(1, len(rk))
                if best is None or c > best[0]:
                    best = (c, nt_start, aa, rid)
        if best and best[0] >= MIN_CONTAINMENT:
            c, nt_start, aa, rid = best
            kept.append((acc, nt[nt_start:nt_start + 3 * len(aa)], aa, c, rid))
        if len(kept) >= a.n:
            break

    if not kept:
        raise SystemExit("no GII.4 ORF2 CDS recovered -- extraction gates too strict?")

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as fh:
        for acc, cds, aa, c, rid in kept:
            assert MIN_AA <= len(aa) <= MAX_AA, f"{acc}: {len(aa)} aa"
            assert c >= MIN_CONTAINMENT, f"{acc}: containment {c:.3f}"
            assert len(cds) == 3 * len(aa), f"{acc}: CDS/aa length mismatch"
            fh.write(f">{acc}\n{cds}\n")
            print(f"  {acc:14} {len(aa):3d} aa  containment {c:.3f}  nearest {rid}")
    print(f"wrote {len(kept)} real GII.4 ORF2 CDS -> {a.out}")


if __name__ == "__main__":
    main()
