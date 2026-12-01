"""Reviewer-requested sensitivity analyses.

1. China/East-Asia-origin subset of the cleaned LANL gp160 alignment.
2. Key-site frequency and matched-site-count distribution.
3. Consensus-completeness threshold sensitivity (50%, 70%, 90%, exact).
4. Fisher effect sizes (odds ratio, risk difference) with 95% CI.

Only the Python standard library is used. All coordinates are HXB2 gp160.
"""
from __future__ import annotations

import math
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (  # noqa: E402
    bh_adjust, build_hxb2_map, fisher_exact_2x2, load_config, read_fasta,
    residue_at, root_dir, shannon_entropy, split_header, subtype_of,
    write_csv, write_fasta,
)

CHINA_COUNTRIES = {"CN", "TW", "HK"}
THRESHOLDS = [("exact", 1.0), ("90pct", 0.9), ("70pct", 0.7), ("50pct", 0.5)]


def consensus_at(counts: Counter) -> str:
    valid = {aa: n for aa, n in counts.items() if aa != "-" and aa != "X"}
    if not valid:
        return "-"
    return sorted(valid.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]


def wilson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return 0.0, 0.0
    z = 1.96
    p = k / n
    den = 1 + z * z / n
    center = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return center - half, center + half


def main() -> None:
    cfg = load_config()
    recs = read_fasta(os.path.join(root_dir(), "outputs", "real", "clean_alignment.faa"))
    cmap = build_hxb2_map(recs, cfg)
    subtypes = cfg["subtypes"]

    china = {}
    for h, seq in recs.items():
        if h.upper().startswith(cfg["reference_id_prefix"].upper()):
            china[h] = seq
            continue
        if split_header(h)["country"].upper() in CHINA_COUNTRIES:
            china[h] = seq
    china_path = os.path.join(root_dir(), "outputs", "real", "china_subset.faa")
    write_fasta(china, china_path)

    groups = defaultdict(list)
    for h, seq in china.items():
        s = subtype_of(h, cfg)
        if s in subtypes:
            groups[s].append((h, seq))

    out_dir = os.path.join(root_dir(), "outputs", "real", "supplement")
    os.makedirs(out_dir, exist_ok=True)

    site_rows = []
    match_rows = []
    thresh_rows = []
    complete = {}

    for subtype in subtypes:
        seqs = groups.get(subtype, [])
        if not seqs:
            continue
        for epitope, spec in cfg["epitopes"].items():
            sites = spec["key_sites"]
            counts = {p: Counter(residue_at(s, p, cmap) for _, s in seqs) for p in sites}
            consensus = {p: consensus_at(counts[p]) for p in sites}
            for p in sites:
                c = counts[p]
                valid = sum(n for aa, n in c.items() if aa not in "-X")
                dom_aa, dom_n = consensus[p], c.get(consensus[p], 0)
                site_rows.append({
                    "dataset": "china_east_asia", "subtype": subtype, "epitope": epitope,
                    "hxb2_position": p, "n_valid": valid, "consensus_aa": dom_aa,
                    "consensus_frequency": round(dom_n / valid, 4) if valid else "NA",
                    "shannon_entropy_bits": round(shannon_entropy(c), 3),
                })
            matches = []
            for h, seq in seqs:
                m = sum(1 for p in sites if residue_at(seq, p, cmap) == consensus[p])
                matches.append(m)
                match_rows.append({
                    "dataset": "china_east_asia", "subtype": subtype, "epitope": epitope,
                    "accession": split_header(h)["accession"], "n_key_sites": len(sites),
                    "n_matched_sites": m, "matched_fraction": round(m / len(sites), 4),
                })
            complete[(subtype, epitope)] = {}
            for label, t in THRESHOLDS:
                need = len(sites) if label == "exact" else math.ceil(t * len(sites))
                k = sum(m >= need for m in matches)
                lo, hi = wilson(k, len(matches))
                complete[(subtype, epitope)][label] = (k, len(matches))
                thresh_rows.append({
                    "dataset": "china_east_asia", "subtype": subtype, "epitope": epitope,
                    "threshold": label, "required_matched_sites": need, "n_sequences": len(matches),
                    "n_complete": k, "rate": round(k / len(matches), 4),
                    "ci95_low": round(lo, 4), "ci95_high": round(hi, 4),
                })

    dual_rows = []
    for subtype in subtypes:
        first = cfg["epitopes"].get("m36.4", {})
        if not first.get("key_sites"):
            continue
        by_acc = defaultdict(dict)
        for r in match_rows:
            if r["subtype"] == subtype:
                by_acc[r["accession"]][r["epitope"]] = r["matched_fraction"]
        for label, t in THRESHOLDS:
            need36 = math.ceil(t * len(cfg["epitopes"]["m36.4"]["key_sites"])) if label != "exact" else len(cfg["epitopes"]["m36.4"]["key_sites"])
            needmd = math.ceil(t * len(cfg["epitopes"]["mD1.22"]["key_sites"])) if label != "exact" else len(cfg["epitopes"]["mD1.22"]["key_sites"])
            vals = list(by_acc.values())
            k = sum(v.get("m36.4", 0) * len(cfg["epitopes"]["m36.4"]["key_sites"]) >= need36
                    and v.get("mD1.22", 0) * len(cfg["epitopes"]["mD1.22"]["key_sites"]) >= needmd
                    for v in vals)
            lo, hi = wilson(k, len(vals))
            dual_rows.append({
                "dataset": "china_east_asia", "subtype": subtype, "threshold": label,
                "n_sequences": len(vals), "n_dual_complete": k,
                "dual_rate": round(k / len(vals), 4) if vals else "NA",
                "ci95_low": round(lo, 4), "ci95_high": round(hi, 4),
            })

    write_csv(os.path.join(out_dir, "china_key_sites.csv"),
              ["dataset", "subtype", "epitope", "hxb2_position", "n_valid",
               "consensus_aa", "consensus_frequency", "shannon_entropy_bits"], site_rows)
    write_csv(os.path.join(out_dir, "china_match_count_distribution.csv"),
              ["dataset", "subtype", "epitope", "accession", "n_key_sites",
               "n_matched_sites", "matched_fraction"], match_rows)
    write_csv(os.path.join(out_dir, "china_threshold_sensitivity.csv"),
              ["dataset", "subtype", "epitope", "threshold", "required_matched_sites",
               "n_sequences", "n_complete", "rate", "ci95_low", "ci95_high"], thresh_rows)
    write_csv(os.path.join(out_dir, "china_dual_threshold_sensitivity.csv"),
              ["dataset", "subtype", "threshold", "n_sequences", "n_dual_complete",
               "dual_rate", "ci95_low", "ci95_high"], dual_rows)

    # Effect sizes on the full-dataset exact consensus-completeness counts.
    full_csv = os.path.join(root_dir(), "outputs", "real", "epitope", "coverage_by_subtype.csv")
    if os.path.exists(full_csv):
        from common import read_csv
        cov = read_csv(full_csv)
        stats = {(r["subtype"], r["epitope"]): (
            int(r["all_key_sites_match_consensus"]), int(r["n_sequences"])) for r in cov}
        eff = []
        pairs = []
        for i, s1 in enumerate(subtypes):
            for s2 in subtypes[i + 1:]:
                for ep in cfg["epitopes"]:
                    if (s1, ep) not in stats or (s2, ep) not in stats:
                        continue
                    a, n1 = stats[(s1, ep)]
                    c, n2 = stats[(s2, ep)]
                    p = fisher_exact_2x2(a, n1 - a, c, n2 - c)
                    aa, bb, cc, dd = a + 0.5, n1 - a + 0.5, c + 0.5, n2 - c + 0.5
                    logor = math.log((aa * dd) / (bb * cc))
                    se = math.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
                    p1, p2 = a / n1, c / n2
                    se_rd = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
                    pairs.append(p)
                    eff.append({
                        "subtype_1": s1, "subtype_2": s2, "epitope": ep,
                        "rate_1": round(p1, 4), "rate_2": round(p2, 4),
                        "odds_ratio": round(math.exp(logor), 3),
                        "or_ci95_low": round(math.exp(logor - 1.96 * se), 3),
                        "or_ci95_high": round(math.exp(logor + 1.96 * se), 3),
                        "risk_difference": round(p1 - p2, 4),
                        "rd_ci95_low": round(p1 - p2 - 1.96 * se_rd, 4),
                        "rd_ci95_high": round(p1 - p2 + 1.96 * se_rd, 4),
                        "p_value": round(p, 6),
                    })
        qs = bh_adjust(pairs)
        for row, q in zip(eff, qs):
            row["q_value_bh"] = round(q, 6)
        write_csv(os.path.join(out_dir, "fisher_effect_sizes.csv"),
                  ["subtype_1", "subtype_2", "epitope", "rate_1", "rate_2",
                   "odds_ratio", "or_ci95_low", "or_ci95_high", "risk_difference",
                   "rd_ci95_low", "rd_ci95_high", "p_value", "q_value_bh"], eff)

    print(f"china_subset_records={len(china)}")
    for s in subtypes:
        print(f"  {s}: {len(groups.get(s, []))}")
    print(f"wrote supplement tables to {out_dir}")


if __name__ == "__main__":
    main()
