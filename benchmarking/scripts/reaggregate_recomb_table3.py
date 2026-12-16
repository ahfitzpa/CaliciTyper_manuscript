#!/usr/bin/env python3
"""Re-rank the deposited Table 3 events after the ordering fix, without rescanning.

Two things have changed since these scans ran, and neither touches the
evidence: `recomb.py` now ranks a sequence's events by (status rank, score)
rather than by score alone, and `strong_require_phylo` is now False. The
number of supporting scanners, the phylogenetic support score and the
parental distinctness are properties of the alignment, not of the rules, so
each event's status can be recomputed from the deposited output exactly, and
the strain-level summary follows. This is a re-aggregation, not a
re-analysis, and it is the honest thing to do while OpenRDP cannot be
installed alongside CaliciTyper (numpy<2 against numpy 2.x; see
docs/INSTALL_TOOLS.md).

Rerun `analysis/slurm/recomb_table3.sh` once the Apptainer image builds, to
confirm end to end. The statuses should not move.

    python scripts/reaggregate_recomb_table3.py [--apply]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys

from paths import OUTPUTS
from calicityper.recomb import (_status_rank, assign_status,     # noqa: E402
                                )
from calicityper.recomb_config import RecombConfig               # noqa: E402

PANEL = OUTPUTS / "recomb_table3"
SUMMARY = PANEL / "table3_summary.csv"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--apply", action="store_true", help="rewrite the summary")
    a = ap.parse_args()

    if not SUMMARY.exists():
        sys.exit(f"missing {SUMMARY}")
    rows = list(csv.DictReader(open(SUMMARY)))
    changed = []
    for r in rows:
        f = PANEL / r["accession"] / "recomb" / "recombination.json"
        if not f.exists():
            print(f"  no per-event output for {r['accession']}; left as deposited")
            continue
        events = json.loads(f.read_text())["results"][0]["recombination"]["events"]
        if not events:
            continue
        # recompute each event's status under the rules in force now, from the
        # evidence stored with it, then rank as recomb.py ranks
        cfg = RecombConfig()
        rescored = [dict(e, status=assign_status(
            len(e["supporting_methods"]),
            float(e.get("phylogenetic_detail", {}).get("score", 0.0)),
            float(e.get("parental_distinctness", 0.0)), cfg)) for e in events]
        top = sorted(rescored, key=lambda e: (-_status_rank(e["status"]), -e["score"]))[0]
        if top["status"] != r["status"]:
            changed.append((r["accession"], r["status"], top["status"]))
        r["status"], r["score"] = top["status"], f"{top['score']:g}"

    print(f"{len(rows)} strains; {len(changed)} change status under the new ranking")
    for acc, old, new in changed:
        print(f"  {acc:11s} {old:9s} -> {new}")

    # the property that matters: re-ranking may only raise a status, and must
    # not raise the negative control to a positive call
    for acc, old, new in changed:
        if _status_rank(new) < _status_rank(old):
            sys.exit(f"{acc} was lowered ({old} -> {new}); re-ranking can only raise")
    control = next((r for r in rows if r["accession"] == "JN420370"), None)
    if control and _status_rank(control["status"]) >= _status_rank("strong"):
        sys.exit(f"the negative control is now {control['status']}: precision is lost")

    if not a.apply:
        print("\nreport only; pass --apply to rewrite the summary")
        return 0
    with open(SUMMARY, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {SUMMARY}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
