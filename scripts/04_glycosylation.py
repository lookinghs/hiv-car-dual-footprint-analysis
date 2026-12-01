"""Scan N-linked glycosylation motifs and loop/charge features by subtype."""

from __future__ import annotations

import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (build_hxb2_map, ensure_out, load_config, n_glycosylation_sites,
                    read_fasta, residue_at, subtype_of, write_csv)  # noqa: E402


def net_charge(seq: str) -> int:
    return sum(seq.count(a) for a in "KR") - sum(seq.count(a) for a in "DE")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--config", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = args.outdir or os.path.join(ensure_out(), "glycosylation")
    os.makedirs(outdir, exist_ok=True)
    records = read_fasta(args.input)
    hxb2 = build_hxb2_map(records, cfg)
    positions = sorted(hxb2)
    ref_header = next(h for h in records if h.upper().startswith(cfg["reference_id_prefix"].upper()))

    def projected(seq: str) -> str:
        return "".join(residue_at(seq, p, hxb2) for p in positions)

    ref_proj = projected(records[ref_header])
    ref_pngs = set(n_glycosylation_sites(ref_proj))
    hotspots = cfg["glycosylation"]["hotspot_sites"]
    nearby = set()
    for spec in cfg["epitopes"].values():
        lo, hi = spec["window"]
        nearby.update(range(max(1, lo - 10), min(positions[-1], hi + 10) + 1))
    nearby.update(hotspots)

    per_seq, by_subtype = [], defaultdict(list)
    for header, seq in records.items():
        subtype = subtype_of(header, cfg)
        if not subtype:
            continue
        proj = projected(seq)
        pngs = set(n_glycosylation_sites(proj))
        key = lambda p: positions[p - 1] if 1 <= p <= len(positions) else p  # noqa: E731
        gained = sorted(key(p) for p in (pngs - ref_pngs) if p in nearby or key(p) in nearby)
        lost = sorted(key(p) for p in (ref_pngs - pngs) if p in nearby or key(p) in nearby)
        hotspot_hits = []
        for p in hotspots:
            if (p in pngs and p + 2 < len(proj) and proj[p - 1] == "N"
                    and proj[p] != "P" and proj[p + 1] in "ST"):
                hotspot_hits.append(p)
        window_charges = {}
        for name, (lo, hi) in cfg["glycosylation"]["loop_windows"].items():
            segment = "".join(residue_at(seq, p, hxb2) for p in range(lo, hi + 1) if p in hxb2)
            window_charges[name] = net_charge(segment.replace("-", ""))
        row = {
            "accession": header, "subtype": subtype,
            "pngs_total": len([p for p in pngs if key(p) in positions]),
            "ref_pngs_total": len(ref_pngs),
            "pngs_gained_near_epitope": ";".join(map(str, gained)),
            "pngs_lost_near_epitope": ";".join(map(str, lost)),
            "n_gains_near_epitope": len(gained),
            "n_losses_near_epitope": len(lost),
            "hotspot_pngs": ";".join(map(str, hotspot_hits)),
            "N276_present": int(276 in hotspot_hits),
            "N332_or_N334_present": int(332 in hotspot_hits or 334 in hotspot_hits),
            "gp160_net_charge": net_charge(proj.replace("-", "")),
        }
        for name, charge in window_charges.items():
            row[f"charge_{name}"] = charge
        per_seq.append(row)
        by_subtype[subtype].append(row)

    summary = []
    for subtype in cfg["subtypes"]:
        rows = by_subtype.get(subtype, [])
        if not rows:
            continue
        n = len(rows)
        summary.append({
            "subtype": subtype, "n_sequences": n,
            "mean_pngs_total": round(sum(r["pngs_total"] for r in rows) / n, 3),
            "fraction_with_gain_near_epitope": round(
                sum(bool(r["pngs_gained_near_epitope"]) for r in rows) / n, 4),
            "fraction_with_loss_near_epitope": round(
                sum(bool(r["pngs_lost_near_epitope"]) for r in rows) / n, 4),
            "mean_gains_near_epitope": round(sum(r["n_gains_near_epitope"] for r in rows) / n, 3),
            "mean_losses_near_epitope": round(sum(r["n_losses_near_epitope"] for r in rows) / n, 3),
            "N276_present_rate": round(sum(r["N276_present"] for r in rows) / n, 4),
            "N332_or_N334_present_rate": round(sum(r["N332_or_N334_present"] for r in rows) / n, 4),
            "mean_net_charge": round(sum(r["gp160_net_charge"] for r in rows) / n, 3),
            **{f"mean_charge_{name}": round(
                sum(r[f"charge_{name}"] for r in rows) / n, 3)
               for name in cfg["glycosylation"]["loop_windows"]},
        })

    cols = ["accession", "subtype", "pngs_total", "ref_pngs_total",
            "pngs_gained_near_epitope", "pngs_lost_near_epitope",
            "n_gains_near_epitope", "n_losses_near_epitope", "hotspot_pngs",
            "N276_present", "N332_or_N334_present", "gp160_net_charge"]
    cols += [f"charge_{n}" for n in cfg["glycosylation"]["loop_windows"]]
    write_csv(os.path.join(outdir, "glycosylation_per_sequence.csv"), cols, per_seq)
    write_csv(os.path.join(outdir, "glycosylation_by_subtype.csv"),
              list(summary[0].keys()), summary)
    print(f"per-sequence rows={len(per_seq)} subtype rows={len(summary)}")
    print(f"outputs -> {outdir}")


if __name__ == "__main__":
    main()
