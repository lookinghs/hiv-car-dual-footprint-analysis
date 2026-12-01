"""Rebuild outputs/real/entropy_summary.csv from per-site entropy table.

Background: on the other machine, entropy_summary.csv had its m36.4 entropy
range column overwritten with the mD1.22 range. That file is absent on this
machine, but the authoritative per-site source (entropy_by_subtype.csv) is
present. This script regenerates the summary directly from that source so the
values are reproducible rather than hand-edited.

Column order follows the checklist (第2项): column 3 = m36.4 range,
column 4 = mD1.22 range. Verified against 表3.2 of the checklist.
"""
from __future__ import annotations

import argparse
import csv
import os
from collections import defaultdict

SUBTYPES = ["B", "C", "CRF01_AE", "CRF07_BC", "CRF08_BC"]
EPILOGUES = ["m36.4", "mD1.22"]


def fmt(x: float) -> str:
    return "<0.001" if x < 0.0005 else f"{x:.3f}"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", default="outputs/real/epitope/entropy_by_subtype.csv")
    ap.add_argument("--output", default="outputs/real/entropy_summary.csv")
    args = ap.parse_args()

    vals: dict[tuple[str, str], list[float]] = defaultdict(list)
    with open(args.input, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            vals[(r["subtype"], r["epitope"])].append(
                float(r["shannon_entropy_bits"]))

    rows = []
    for st in SUBTYPES:
        m36 = vals.get((st, "m36.4"), [])
        md = vals.get((st, "mD1.22"), [])
        if not m36 or not md:
            continue
        rows.append({
            "subtype": st,
            "n_sites_m36.4": len(m36),
            "m36.4_entropy_range": f"{fmt(min(m36))}–{fmt(max(m36))}",
            "mD1.22_entropy_range": f"{fmt(min(md))}–{fmt(max(md))}",
            "n_sites_mD1.22": len(md),
            "mean_m36.4_entropy": round(sum(m36) / len(m36), 4),
            "mean_mD1.22_entropy": round(sum(md) / len(md), 4),
        })

    with open(args.output, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"wrote {args.output} rows={len(rows)}")


if __name__ == "__main__":
    main()
