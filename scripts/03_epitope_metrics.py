"""Compute per-site entropy, amino-acid frequencies and epitope coverage.

Coverage is reported against both the HXB2 reference residue and the
subtype-specific consensus, because a CAR designed on a B-subtype scaffold
and the circulating consensus answer different questions.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (bh_adjust, build_hxb2_map, ensure_out, fisher_exact_2x2,
                    load_config, read_fasta, residue_at, shannon_entropy,
                    subtype_of, write_csv)  # noqa: E402


def consensus_at(counts: Counter) -> str:
    valid = {aa: n for aa, n in counts.items() if aa != "-"}
    return max(valid, key=valid.get) if valid else "-"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Clean aligned protein FASTA")
    parser.add_argument("--config", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = args.outdir or os.path.join(ensure_out(), "epitope")
    os.makedirs(outdir, exist_ok=True)

    records = read_fasta(args.input)
    hxb2 = build_hxb2_map(records, cfg)
    ref_header = next(h for h in records if h.upper().startswith(cfg["reference_id_prefix"].upper()))
    ref_seq = records[ref_header]

    groups = defaultdict(list)
    for header, seq in records.items():
        subtype = subtype_of(header, cfg)
        if subtype:
            groups[subtype].append((header, seq))

    entropy_rows, freq_rows, coverage_rows, fisher_rows = [], [], [], []
    completeness = defaultdict(dict)  # subtype -> header -> {epitope: bool}
    mismatch_rows = []  # per-sequence mismatch counts, per footprint

    for subtype in cfg["subtypes"]:
        group = groups.get(subtype, [])
        if not group:
            continue
        headers = [h for h, _ in group]
        seqs = [s for _, s in group]
        n = len(seqs)
        site_counts: dict[int, Counter] = {}

        for epitope, spec in cfg["epitopes"].items():
            sites = sorted(set(spec["key_sites"]))
            for pos in sites:
                counts = Counter(residue_at(seq, pos, hxb2) for seq in seqs)
                site_counts[pos] = counts
                ref_aa = residue_at(ref_seq, pos, hxb2)
                cons = consensus_at(counts)
                valid_total = sum(v for k, v in counts.items() if k != "-")
                top_aa, top_n = (cons, counts.get(cons, 0)) if cons != "-" else ("-", 0)
                entropy_rows.append({
                    "subtype": subtype, "epitope": epitope, "hxb2_position": pos,
                    "reference_aa": ref_aa, "consensus_aa": cons,
                    "n_sequences": n, "n_valid": valid_total,
                    "gap_fraction": round(counts.get("-", 0) / n, 4),
                    "shannon_entropy_bits": round(shannon_entropy(counts), 4),
                    "top_aa": top_aa,
                    "top_aa_frequency": round(top_n / valid_total, 4) if valid_total else "",
                })
                for aa, cnt in sorted(counts.items(), key=lambda kv: -kv[1]):
                    if aa == "-":
                        continue
                    freq_rows.append({
                        "subtype": subtype, "epitope": epitope,
                        "hxb2_position": pos, "reference_aa": ref_aa,
                        "amino_acid": aa, "count": cnt,
                        "frequency": round(cnt / valid_total, 4) if valid_total else "",
                    })

            ref_complete = [all(residue_at(seq, p, hxb2) == residue_at(ref_seq, p, hxb2)
                                for p in sites) for seq in seqs]
            cons_complete = [all(residue_at(seq, p, hxb2) == consensus_at(site_counts[p])
                                 for p in sites) for seq in seqs]
            window_lo, window_hi = spec["window"]
            identity = [sum(residue_at(seq, p, hxb2) == residue_at(ref_seq, p, hxb2)
                            for p in range(window_lo, window_hi + 1)) /
                        (window_hi - window_lo + 1) for seq in seqs]
            coverage_rows.append({
                "subtype": subtype, "n_sequences": n, "epitope": epitope,
                "key_sites": ";".join(str(p) for p in sites),
                "mean_window_identity_to_reference": round(sum(identity) / n, 4),
                "all_key_sites_match_reference": sum(ref_complete),
                "reference_match_rate": round(sum(ref_complete) / n, 4),
                "all_key_sites_match_consensus": sum(cons_complete),
                "consensus_match_rate": round(sum(cons_complete) / n, 4),
                "mean_key_site_entropy_bits": round(
                    sum(r["shannon_entropy_bits"] for r in entropy_rows
                        if r["subtype"] == subtype and r["epitope"] == epitope) / len(sites), 4),
            })
            # Per-sequence mismatch counts: how many key sites differ from the
            # subtype consensus and from the HXB2 reference, respectively.
            cons_by_pos = {p: consensus_at(site_counts[p]) for p in sites}
            ref_by_pos = {p: residue_at(ref_seq, p, hxb2) for p in sites}
            cons_mismatch = [sum(residue_at(seq, p, hxb2) != cons_by_pos[p]
                                 for p in sites) for seq in seqs]
            ref_mismatch = [sum(residue_at(seq, p, hxb2) != ref_by_pos[p]
                                for p in sites) for seq in seqs]
            for hdr, ok_ref, ok_cons, mm_cons, mm_ref in zip(
                    headers, ref_complete, cons_complete, cons_mismatch, ref_mismatch):
                completeness[subtype].setdefault(hdr, {})[epitope] = {
                    "reference": ok_ref, "consensus": ok_cons,
                    "mismatch_consensus": mm_cons, "mismatch_reference": mm_ref,
                }

    # Dual-epitope simultaneous completeness (one row per subtype).
    # Consensus-based completeness is primary; reference-based is secondary.
    dual = []
    names = list(cfg["epitopes"].keys())
    for subtype in cfg["subtypes"]:
        per_seq = completeness.get(subtype, {})
        if not per_seq:
            continue
        both_cons = sum(all(v[e]["consensus"] for e in names) for v in per_seq.values())
        both_ref = sum(all(v[e]["reference"] for e in names) for v in per_seq.values())
        dual.append({
            "subtype": subtype, "n_sequences": len(per_seq),
            "both_epitopes_match_consensus": both_cons,
            "dual_consensus_rate": round(both_cons / len(per_seq), 4),
            "both_epitopes_match_reference": both_ref,
            "dual_reference_rate": round(both_ref / len(per_seq), 4),
        })
    dual_path = os.path.join(outdir, "dual_epitope_completeness.csv")
    write_csv(dual_path, ["subtype", "n_sequences", "both_epitopes_match_consensus",
                          "dual_consensus_rate", "both_epitopes_match_reference",
                          "dual_reference_rate"], dual)

    # Mismatch-count distribution per footprint (m36.4, mD1.22, dual), for both
    # the subtype-consensus and HXB2-reference bases. Dual = sum of the two
    # footprints' mismatches for the same sequence.
    def tally(footprint: str, basis: str, counter) -> None:
        dist = Counter(counter.values()) if isinstance(counter, dict) else Counter(counter)
        total = sum(dist.values())
        if not total:
            return
        for k in sorted(dist):
            mismatch_rows.append({
                "subtype": st, "footprint": footprint, "basis": basis,
                "mismatch_count": k, "n_sequences": dist[k],
                "proportion": round(dist[k] / total, 6),
            })

    for st in cfg["subtypes"]:
        per_seq = completeness.get(st, {})
        if not per_seq:
            continue
        vals = list(per_seq.values())
        for e in names:
            tally(e, "consensus", [v[e]["mismatch_consensus"] for v in vals])
            tally(e, "reference", [v[e]["mismatch_reference"] for v in vals])
        tally("dual", "consensus", [sum(v[e]["mismatch_consensus"] for e in names)
                                    for v in vals])
        tally("dual", "reference", [sum(v[e]["mismatch_reference"] for e in names)
                                    for v in vals])

    write_csv(os.path.join(outdir, "mismatch_distribution.csv"),
              ["subtype", "footprint", "basis", "mismatch_count",
               "n_sequences", "proportion"], mismatch_rows)

    # Pairwise Fisher tests on both reference-match and consensus-match rates.
    stats = {(r["subtype"], r["epitope"]): (
        int(r["all_key_sites_match_reference"]),
        int(r["all_key_sites_match_consensus"]),
        int(r["n_sequences"])) for r in coverage_rows}
    pvals = []
    for i, s1 in enumerate(cfg["subtypes"]):
        for s2 in cfg["subtypes"][i + 1:]:
            for epitope in names:
                if (s1, epitope) not in stats or (s2, epitope) not in stats:
                    continue
                a_ref, a_cons, n1 = stats[(s1, epitope)]
                c_ref, c_cons, n2 = stats[(s2, epitope)]
                pvals.append({
                    "subtype_1": s1, "subtype_2": s2, "epitope": epitope,
                    "n_1": n1, "n_2": n2,
                    "complete_ref_1": a_ref, "complete_ref_2": c_ref,
                    "complete_cons_1": a_cons, "complete_cons_2": c_cons,
                    "p_reference": fisher_exact_2x2(a_ref, n1 - a_ref, c_ref, n2 - c_ref),
                    "p_consensus": fisher_exact_2x2(a_cons, n1 - a_cons, c_cons, n2 - c_cons),
                })
    for key, qkey in [("p_reference", "q_reference_bh"), ("p_consensus", "q_consensus_bh")]:
        for row, q in zip(pvals, bh_adjust([r[key] for r in pvals])):
            row[qkey] = round(q, 6)
        for row in pvals:
            row[key] = round(row[key], 6)

    write_csv(os.path.join(outdir, "entropy_by_subtype.csv"),
              ["subtype", "epitope", "hxb2_position", "reference_aa", "consensus_aa",
               "n_sequences", "n_valid", "gap_fraction", "shannon_entropy_bits",
               "top_aa", "top_aa_frequency"], entropy_rows)
    write_csv(os.path.join(outdir, "key_residue_frequencies.csv"),
              ["subtype", "epitope", "hxb2_position", "reference_aa",
               "amino_acid", "count", "frequency"], freq_rows)
    write_csv(os.path.join(outdir, "coverage_by_subtype.csv"),
              ["subtype", "n_sequences", "epitope", "key_sites",
               "mean_window_identity_to_reference", "all_key_sites_match_reference",
               "reference_match_rate", "all_key_sites_match_consensus",
               "consensus_match_rate", "mean_key_site_entropy_bits"], coverage_rows)
    write_csv(os.path.join(outdir, "fisher_subtype_comparisons.csv"),
              ["subtype_1", "subtype_2", "epitope", "n_1", "n_2",
               "complete_ref_1", "complete_ref_2", "complete_cons_1", "complete_cons_2",
               "p_reference", "q_reference_bh", "p_consensus", "q_consensus_bh"], pvals)

    print(f"entropy sites={len(entropy_rows)} coverage rows={len(coverage_rows)}")
    print(f"outputs -> {outdir}")


if __name__ == "__main__":
    main()
