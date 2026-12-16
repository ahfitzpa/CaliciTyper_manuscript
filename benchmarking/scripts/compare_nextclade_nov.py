#!/usr/bin/env python3
"""Head-to-head comparison of CaliciTyper vs Nextclade CLI (nextstrain/norovirus datasets).

Evaluates both tools offline on:
  1. Simulated NoV Region C amplicons (n = 1,057 with ground-truth genotype; zenodo_7271067)
  2. Prospective post-February 2024 genomes (n = 19: 8 NoV GII.4, 3 NoV GII.17, 8 SaV)

Because Nextclade's official v3 dataset catalog (data.clades.nextstrain.org/v3) contains
no published norovirus or sapovirus datasets as of v3.30.0, this script accepts local
dataset directories via `--dataset-dir LABEL=PATH` (specifically the unreleased
experimental VP1 and RdRp datasets from https://github.com/nextstrain/norovirus under
`nextclade_data/VP1` and `nextclade_data/RdRp`).
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pandas as pd

# Keys removed from Nextclade pathogen.json schema in v3.29+
DEPRECATED_PATHOGEN_KEYS = (
    "enabled",
    "official",
    "deprecated",
    "experimental",
    "compatibility",
    "shortcuts",
    "files",
    "defaultCds",
    "cdsOrderPreference",
)


def run_cmd(cmd: list[str], capture: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, text=True, capture_output=capture, check=True)


def normalize_nov_vp1_genotype(label: str) -> str:
    """Extract canonical NoV VP1 genotype (e.g. 'GII.4', 'GI.3'), excluding genogroup-only calls."""
    if not label:
        return ""
    s = str(label).strip()
    m = re.search(r"\b(G(?:I|II|III|IV|V|VI|VII|VIII|IX|X)\.\d+)\b", s)
    return m.group(1) if m else ""


def normalize_nov_rdrp_type(label: str) -> str:
    """Extract canonical NoV RdRp P-type (e.g. 'GII.P16', 'GI.P3', 'GII.PNA7')."""
    if not label:
        return ""
    s = str(label).strip()
    m = re.search(r"\b(G(?:I|II|III|IV|V|VI|VII|VIII|IX|X)\.P(?:NA)?\d+)\b", s)
    if m:
        return m.group(1)
    m2 = re.search(r"\b(G(?:I|II|III|IV|V|VI|VII|VIII|IX|X)\.\d+)\b", s)
    return m2.group(1) if m2 else ""


def extract_nextclade_call(row: dict, region: str = "vp1") -> tuple[str, str, str]:
    """Return (canonical_type, raw_genotype_or_clade, variant) from a Nextclade TSV row."""
    raw_geno = ""
    for col in ("genotype", "capsid_type", "VP1_genotype", "vp1_genotype", "clade"):
        val = (row.get(col) or "").strip()
        if val and val.lower() not in ("unassigned", "na", "none", "nan"):
            raw_geno = val
            break
    variant = (row.get("variant") or "").strip()
    if variant.lower() in ("unassigned", "na", "none", "nan"):
        variant = ""
    if region == "rdrp":
        canon = normalize_nov_rdrp_type(raw_geno)
    else:
        canon = normalize_nov_vp1_genotype(raw_geno)
    return canon, raw_geno, variant


def _build_sanitized_dataset(dataset_dir: Path, tmp_root: Path) -> Path:
    """Copy dataset files into tmp_root and strip deprecated pathogen.json keys for v3.29+."""
    dst = tmp_root / dataset_dir.name
    shutil.copytree(dataset_dir, dst)
    pj = dst / "pathogen.json"
    if pj.exists():
        data = json.loads(pj.read_text(encoding="utf-8"))
        for k in DEPRECATED_PATHOGEN_KEYS:
            data.pop(k, None)
        pj.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return dst


def run_nextclade_on_fasta(
    nextclade_bin: str,
    dataset_dir: Path,
    fasta: Path,
    out_tsv: Path,
    threads: int = 4,
) -> tuple[pd.DataFrame, float]:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        nextclade_bin, "run",
        "--input-dataset", str(dataset_dir),
        "--output-tsv", str(out_tsv),
        "--jobs", str(threads),
        str(fasta),
    ]
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, text=True, capture_output=True)
    if proc.returncode != 0:
        print(
            f"### Initial nextclade run failed (rc={proc.returncode}); retrying with sanitized v3.29+ pathogen.json\n"
            f"    stderr: {proc.stderr.strip()[:300]}"
        )
        with tempfile.TemporaryDirectory() as td:
            sanitized = _build_sanitized_dataset(dataset_dir, Path(td))
            cmd_retry = [
                nextclade_bin, "run",
                "--input-dataset", str(sanitized),
                "--output-tsv", str(out_tsv),
                "--jobs", str(threads),
                str(fasta),
            ]
            t0 = time.perf_counter()
            proc2 = subprocess.run(cmd_retry, text=True, capture_output=True)
            if proc2.returncode != 0:
                raise RuntimeError(
                    f"nextclade run failed even after pathogen.json sanitization (rc={proc2.returncode}):\n"
                    f"{proc2.stderr}"
                )
    elapsed = time.perf_counter() - t0
    df = pd.read_csv(out_tsv, sep="\t", dtype=str).fillna("")
    return df, elapsed


def parse_dataset_specs(specs: list[str]) -> list[tuple[str, Path]]:
    out: list[tuple[str, Path]] = []
    for s in specs:
        if "=" in s:
            label, p = s.split("=", 1)
        else:
            p = s
            label = Path(p).name
        out.append((label.strip(), Path(p.strip())))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nextclade", default=shutil.which("nextclade") or "nextclade",
                    help="Path to nextclade CLI binary")
    ap.add_argument("--dataset-dir", action="append", default=[],
                    help="Local Nextclade dataset directory as LABEL=PATH (repeatable)")
    ap.add_argument("--zenodo-dir", type=Path, required=True,
                    help="Directory holding zenodo_amplicons.fasta and zenodo_comparison.csv")
    ap.add_argument("--post2024-dir", type=Path, default=None,
                    help="Directory holding post2024_panel.fasta (optional)")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ver = run_cmd([args.nextclade, "--version"]).stdout.strip()
    print(f"### Nextclade CLI version: {ver}")

    datasets = parse_dataset_specs(args.dataset_dir)
    if not datasets:
        print("ERROR: Supply at least one --dataset-dir LABEL=PATH (e.g. nextstrain/norovirus/VP1=/path/to/VP1).",
              file=sys.stderr)
        return 1

    for label, dpath in datasets:
        if not dpath.is_dir():
            print(f"ERROR: Dataset directory not found: {label} -> {dpath}", file=sys.stderr)
            return 1
        print(f"### Dataset: {label} -> {dpath}")

    summary_rows: list[dict] = []

    # 1. Benchmark on simulated Region C VP1 amplicons (n = 1,057 with expected genotype)
    zen_fa = args.zenodo_dir / "zenodo_amplicons.fasta"
    zen_csv = args.zenodo_dir / "zenodo_comparison.csv"
    if zen_fa.exists() and zen_csv.exists():
        cal = pd.read_csv(zen_csv, dtype=str).fillna("")
        cal = cal[cal["expected_genotype"] != ""].copy()
        truth = dict(zip(cal["query"], cal["expected_genotype"]))
        n_total = len(truth)

        cal_acc = cal[cal["accepted"] == "accepted"]
        cal_ok = int((cal_acc["called_genotype"] == cal_acc["expected_genotype"]).sum())
        cal_n_acc = len(cal_acc)
        summary_rows.append({
            "panel": "Simulated NoV Region C (n=1,057)",
            "tool": "CaliciTyper (v0.8.1)",
            "dataset": "bundled v0.8.1 (GI/GII)",
            "n_total": n_total,
            "n_called": cal_n_acc,
            "call_rate_pct": f"{cal_n_acc / n_total * 100:.1f}",
            "n_correct": cal_ok,
            "precision_pct": f"{cal_ok / cal_n_acc * 100:.1f}" if cal_n_acc else "0.0",
            "runtime_s": "see Table 2",
            "notes": "70% bootstrap accepted; GI + GII unified",
        })

        for label, ds_dir in datasets:
            if "rdrp" in label.lower():
                continue  # Region C amplicons are VP1 (ORF2), not RdRp
            safe = label.replace("/", "__")
            out_tsv = args.out_dir / f"zenodo_{safe}.tsv"
            df, elapsed = run_nextclade_on_fasta(args.nextclade, ds_dir, zen_fa, out_tsv, args.threads)

            n_called = 0
            n_correct = 0
            n_gg_only = 0
            n_unaligned = 0
            n_qc_nonbad_called = 0
            n_qc_nonbad_correct = 0
            qc_counts: dict[str, int] = {}

            for _, r in df.iterrows():
                qid = r.get("seqName", "").split()[0]
                if qid not in truth:
                    continue
                row_d = r.to_dict()
                qc = (row_d.get("qc.overallStatus") or "").strip().lower() or "missing"
                qc_counts[qc] = qc_counts.get(qc, 0) + 1
                errors = (row_d.get("errors") or "").strip()
                canon, raw_geno, _ = extract_nextclade_call(row_d, region="vp1")
                if errors and not canon:
                    n_unaligned += 1
                    continue
                if canon:
                    n_called += 1
                    is_ok = (canon == truth[qid])
                    if is_ok:
                        n_correct += 1
                    if qc in ("good", "mediocre"):
                        n_qc_nonbad_called += 1
                        if is_ok:
                            n_qc_nonbad_correct += 1
                elif raw_geno:
                    n_gg_only += 1

            summary_rows.append({
                "panel": "Simulated NoV Region C (n=1,057)",
                "tool": f"Nextclade CLI ({ver})",
                "dataset": f"{label} (all genotype calls)",
                "n_total": n_total,
                "n_called": n_called,
                "call_rate_pct": f"{n_called / n_total * 100:.1f}",
                "n_correct": n_correct,
                "precision_pct": f"{n_correct / n_called * 100:.1f}" if n_called else "0.0",
                "runtime_s": f"{elapsed:.2f}",
                "notes": f"genogroup_only={n_gg_only}; unaligned_err={n_unaligned}; qc={qc_counts}",
            })
            summary_rows.append({
                "panel": "Simulated NoV Region C (n=1,057)",
                "tool": f"Nextclade CLI ({ver})",
                "dataset": f"{label} (QC good/mediocre only)",
                "n_total": n_total,
                "n_called": n_qc_nonbad_called,
                "call_rate_pct": f"{n_qc_nonbad_called / n_total * 100:.1f}",
                "n_correct": n_qc_nonbad_correct,
                "precision_pct": (
                    f"{n_qc_nonbad_correct / n_qc_nonbad_called * 100:.1f}"
                    if n_qc_nonbad_called else "0.0"
                ),
                "runtime_s": f"{elapsed:.2f}",
                "notes": "Excluding qc.overallStatus == bad/missing",
            })

    # 2. Benchmark on prospective 2024-2026 genomes (11 NoV + 8 SaV)
    if args.post2024_dir and (args.post2024_dir / "post2024_panel.fasta").exists():
        p24_fa = args.post2024_dir / "post2024_panel.fasta"
        per_seq: dict[str, dict[str, str]] = {}

        for label, ds_dir in datasets:
            region = "rdrp" if "rdrp" in label.lower() else "vp1"
            safe = label.replace("/", "__")
            out_tsv = args.out_dir / f"post2024_{safe}.tsv"
            df, elapsed = run_nextclade_on_fasta(args.nextclade, ds_dir, p24_fa, out_tsv, args.threads)

            n_total = len(df)
            n_nov_called = 0
            n_sav_called = 0
            for _, r in df.iterrows():
                row_d = r.to_dict()
                sname = (row_d.get("seqName") or "").strip()
                acc = sname.split()[0]
                canon, raw_geno, variant = extract_nextclade_call(row_d, region=region)
                qc = (row_d.get("qc.overallStatus") or "").strip()
                err = (row_d.get("errors") or "").strip()

                rec = per_seq.setdefault(acc, {"seqName": sname})
                rec[f"{region}_genotype"] = canon or raw_geno or "(uncalled)"
                rec[f"{region}_variant"] = variant
                rec[f"{region}_qc"] = qc or ("error" if err else "")

                if not canon:
                    continue
                sl = sname.lower()
                if "sapovirus" in sl or any(
                    sl.startswith(p) for p in ("pz8620", "pz8272", "pz2527", "pz6602", "pz3057")
                ):
                    n_sav_called += 1
                else:
                    n_nov_called += 1

            summary_rows.append({
                "panel": "Prospective 2024-2026 (11 NoV + 8 SaV)",
                "tool": f"Nextclade CLI ({ver})",
                "dataset": label,
                "n_total": n_total,
                "n_called": n_nov_called + n_sav_called,
                "call_rate_pct": f"{(n_nov_called + n_sav_called) / n_total * 100:.1f}" if n_total else "0.0",
                "n_correct": n_nov_called,
                "precision_pct": "inspect post2024_nextclade_calls.tsv",
                "runtime_s": f"{elapsed:.2f}",
                "notes": f"NoV called={n_nov_called}/11; SaV called={n_sav_called}/8 (SaV unsupported)",
            })

        if per_seq:
            p24_out = args.out_dir / "post2024_nextclade_calls.tsv"
            p24_df = pd.DataFrame(list(per_seq.values()))
            p24_df.to_csv(p24_out, sep="\t", index=False)
            print(f"\n### Prospective 2024-2026 per-genome calls written to {p24_out}:")
            print(p24_df.to_string(index=False))

    out_summary = args.out_dir / "nextclade_comparison_summary.tsv"
    if summary_rows:
        with open(out_summary, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(summary_rows)
        print(f"\n### Summary written to {out_summary}:")
        print(pd.DataFrame(summary_rows).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
