"""Quality-control an aligned gp160 protein FASTA and produce a clean matrix.

The script enforces length, gap, ambiguity, stop-codon, duplicate and
one-sequence-per-patient filters. It does NOT replace dedicated tools for
hypermutation (Hypermut), recombination (RIP/jpHMM) or codon-aware alignment
(Gene Cutter / MAFFT); see README for the mandatory external prep steps.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (build_hxb2_map, ensure_out, load_config, read_fasta,
                    split_header, subtype_of, write_csv, write_fasta)  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Aligned gapped protein FASTA")
    parser.add_argument("--output", default=None)
    parser.add_argument("--report", default=None)
    parser.add_argument("--config", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    qc = cfg["qc"]
    records = read_fasta(args.input)
    build_hxb2_map(records, cfg)  # fail fast if reference is missing or gapped

    allowed = set(qc["allowed_aa"])
    kept, report = [], []
    seen_seq, seen_patient = {}, {}

    for header, seq in records.items():
        if header.upper().startswith(cfg["reference_id_prefix"].upper()):
            kept.append((header, seq))
            report.append({"accession": header, "subtype": "REFERENCE",
                           "decision": "keep", "reason": "HXB2 reference"})
            continue

        subtype = subtype_of(header, cfg) or "UNKNOWN"
        length = len(seq.replace("-", ""))
        gap_frac = (len(seq) - length) / len(seq) if seq else 1.0
        unknown_frac = seq.count("X") / length if length else 1.0
        bad_aa = sorted(set(seq) - allowed)
        decision, reason = "keep", ""

        if length < qc["min_length"]:
            decision, reason = "drop", "too_short"
        elif gap_frac > qc["max_gap_fraction"]:
            decision, reason = "drop", "too_many_gaps"
        elif unknown_frac > qc["max_unknown_fraction"]:
            decision, reason = "drop", "too_many_unknown"
        elif bad_aa:
            decision, reason = "drop", "invalid_aa:" + "".join(bad_aa)
        elif "*" in seq or "STOP" in seq:
            decision, reason = "drop", "internal_stop"

        if decision == "keep" and qc["dedupe"]:
            if seq in seen_seq:
                decision, reason = "drop", "duplicate_of:" + seen_seq[seq]
            else:
                seen_seq[seq] = header

        patient = split_header(header)["patient"]
        if decision == "keep" and qc["one_sequence_per_patient"] and patient:
            if patient in seen_patient:
                decision, reason = "drop", "second_sequence_for:" + seen_patient[patient]
            else:
                seen_patient[patient] = header

        report.append({
            "accession": header, "subtype": subtype, "decision": decision,
            "reason": reason, "length": length,
            "gap_fraction": round(gap_frac, 4), "unknown_fraction": round(unknown_frac, 4),
        })
        if decision == "keep":
            kept.append((header, seq))

    out_fasta = args.output or ensure_out("clean_alignment.faa")
    out_report = args.report or ensure_out("qc_report.csv")
    write_fasta(dict(kept), out_fasta)
    write_csv(out_report,
              ["accession", "subtype", "decision", "reason", "length",
               "gap_fraction", "unknown_fraction"], report)

    counts = Counter(r["decision"] for r in report)
    print(f"input={len(records)} kept={counts['keep']} dropped={counts['drop']}")
    print(f"alignment -> {out_fasta}")
    print(f"report    -> {out_report}")


if __name__ == "__main__":
    main()
