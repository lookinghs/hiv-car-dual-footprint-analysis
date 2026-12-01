"""Combine natural frequency, deep-mutational-scanning cost and structural dG.

Natural frequency alone is reported as a lower-evidence tier when DMS or
structural inputs are absent. Higher score means a higher genetic barrier.
"""

from __future__ import annotations

import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, read_csv, root_dir, write_csv  # noqa: E402


def index_by(rows: list[dict], key1: str, key2: str) -> dict:
    out = {}
    for r in rows:
        try:
            out[(int(r[key1]), r[key2])] = float(r.get(next(
                k for k in ("cost", "ddg") if k in r)))
        except (ValueError, TypeError, StopIteration):
            continue
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epitope-dir", default=None)
    parser.add_argument("--dms", default=None)
    parser.add_argument("--ddg", default=None)
    parser.add_argument("--config", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    epitope_dir = args.epitope_dir or os.path.join(root_dir(), "outputs", "epitope")
    outdir = args.outdir or os.path.join(root_dir(), "outputs", "escape")
    os.makedirs(outdir, exist_ok=True)
    esc = cfg["escape_scoring"]
    eps = float(esc["epsilon"])

    dms_path = args.dms or os.path.join(root_dir(), esc["dms_cost_file"])
    ddg_path = args.ddg or os.path.join(root_dir(), esc["ddg_file"])
    dms = index_by(read_csv(dms_path), "site", "mutant")
    ddg = index_by(read_csv(ddg_path), "site", "mutant")

    rows = read_csv(os.path.join(epitope_dir, "key_residue_frequencies.csv"))
    result = []
    for r in rows:
        site = int(r["hxb2_position"])
        mutant = r["amino_acid"]
        ref = r["reference_aa"]
        if mutant == ref:
            continue
        freq = float(r["frequency"] or 0)
        cost = dms.get((site, mutant))
        ddg_v = ddg.get((site, mutant))
        freq_component = -math.log10(freq + eps)
        cost_component = (cost if cost is not None else 0.0) * float(esc["weight_dms"])
        ddg_component = (abs(ddg_v) if ddg_v is not None else 0.0) * float(esc["weight_ddg"])
        score = freq_component + cost_component + ddg_component
        tier = ("frequency+DMS+structure" if cost is not None and ddg_v is not None
                else "frequency+DMS" if cost is not None
                else "frequency+structure" if ddg_v is not None
                else "frequency_only")
        result.append({
            "subtype": r["subtype"], "epitope": r["epitope"],
            "hxb2_position": site, "reference_aa": ref, "mutant_aa": mutant,
            "natural_frequency": round(freq, 4),
            "frequency_component": round(freq_component, 4),
            "dms_cost": "" if cost is None else round(cost, 4),
            "structural_abs_ddg": "" if ddg_v is None else round(abs(ddg_v), 4),
            "barrier_score": round(score, 4),
            "evidence_tier": tier,
            "interpretation": ("high_barrier" if score >= 5 else
                               "intermediate_barrier" if score >= 3 else
                               "plausible_escape"),
        })

    result.sort(key=lambda x: -x["barrier_score"])
    path = os.path.join(outdir, "escape_rank.csv")
    write_csv(path, list(result[0].keys()) if result else ["subtype"], result)
    print(f"escape rows={len(result)}")
    print(f"outputs -> {path}")


if __name__ == "__main__":
    main()
