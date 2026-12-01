"""Convert a LANL filtered ENV protein alignment into pipeline input format.

Source: LANL HIV Sequence Database, curated filtered web alignment
HIV1_FLT_2025_env_PRO.fasta (8,442 sequences; 2025 release).

LANL header: SUBTYPE.COUNTRY.YEAR.NAME.ACCESSION
Output header: SUBTYPE|ACCESSION|YEAR|COUNTRY|ACCESSION
The HXB2 reference is renamed HXB2_REF and keeps its original gaps.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, read_fasta, root_dir, write_csv, write_fasta  # noqa: E402


def normalize_year(token: str) -> str:
    token = token.strip()
    if token.isdigit() and len(token) == 2:
        return ("19" if int(token) > 30 else "20") + token
    if token.isdigit() and len(token) == 4:
        return token
    return "unknown"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="LANL FASTA file")
    parser.add_argument("--output", default=None)
    parser.add_argument("--config", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    records = read_fasta(args.input)
    aliases = cfg.get("subtype_aliases", {})
    targets = set(cfg["subtypes"])

    ref_header = next((h for h in records if "HXB2" in h.upper()), None)
    if ref_header is None:
        raise ValueError("HXB2 reference not found in LANL file")

    out = {"HXB2_REF|LANL|2025|NA|NA": records[ref_header]}
    meta = []
    counts = defaultdict(Counter)

    for header, seq in records.items():
        if header == ref_header:
            continue
        fields = header.split(".")
        raw = fields[0].upper()
        subtype = aliases.get(raw, raw)
        if subtype not in targets:
            continue
        country = fields[1] if len(fields) > 1 else "NA"
        year = normalize_year(fields[2]) if len(fields) > 2 else "unknown"
        accession = fields[-1] if len(fields) > 4 else header.replace("|", "_")
        new_header = f"{subtype}|{accession}|{year}|{country}|{accession}"
        # LANL uses * for stop codons and # for frameshift artifacts.
        # Recode both as X so QC can apply a per-sequence ambiguity threshold.
        seq = seq.replace("*", "X").replace("#", "X")
        out[new_header] = seq
        meta.append({"accession": accession, "subtype": subtype,
                     "country": country, "year": year,
                     "nongap_length": len(seq.replace("-", ""))})
        counts[subtype][country] += 1

    out_path = args.output or os.path.join(root_dir(), "data", "lanl", "real_alignment.faa")
    write_fasta(out, out_path)
    write_csv(os.path.join(root_dir(), "data", "lanl", "dataset_metadata.csv"),
              ["accession", "subtype", "country", "year", "nongap_length"], meta)

    for subtype in cfg["subtypes"]:
        print(f"{subtype}: {sum(counts[subtype].values())} seq; "
              f"top countries {counts[subtype].most_common(4)}")
    print(f"wrote {len(out)} records -> {out_path}")


if __name__ == "__main__":
    main()
