"""Generate a SYNTHETIC aligned gp160-like FASTA for pipeline testing.

This is not biological sequence data. It only exists so that every downstream
script can be executed and its output schema verified offline.
"""

from __future__ import annotations

import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, root_dir, write_csv, write_fasta  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"
LENGTH = 520


def main() -> None:
    cfg = load_config()
    rng = random.Random(20261127)

    ref = list(rng.choice(AA) for _ in range(LENGTH))
    ref_canonical = {123: "T", 124: "P", 369: "P", 370: "E", 371: "I",
                     426: "M", 427: "W"}
    for pos, aa in ref_canonical.items():
        ref[pos - 1] = aa
    for pos in cfg["glycosylation"]["hotspot_sites"]:
        if pos + 3 <= LENGTH:
            ref[pos - 1] = "N"
            ref[pos] = rng.choice("AGST")
            ref[pos + 1] = rng.choice("ST")

    records = {"HXB2_REF|SYNTHETIC|NA|NA|NA": "".join(ref)}
    patient_no = 0
    for subtype in cfg["subtypes"]:
        # Distinct escape propensities by subtype: purely a test fixture.
        mutation_rate = {"B": 0.06, "C": 0.10, "CRF01_AE": 0.16,
                         "CRF07_BC": 0.13, "CRF08_BC": 0.11}[subtype]
        for i in range(1, 7):
            seq = list(ref)
            for j in range(LENGTH):
                if rng.random() < mutation_rate:
                    seq[j] = rng.choice([a for a in AA if a != seq[j]])
            # Force a few recurrent key-site variants so entropy values differ.
            for pos in [123, 124, 369, 370, 371, 426, 427]:
                if rng.random() < 0.35:
                    seq[pos - 1] = rng.choice(AA)
            patient_no += 1
            header = f"{subtype}|SYN_{subtype}_{i:03d}|2020|China|P{patient_no:04d}"
            records[header] = "".join(seq)

    out_fasta = os.path.join(root_dir(), "data", "example_alignment.faa")
    write_fasta(records, out_fasta)

    dms_rows = []
    ddg_rows = []
    for site in sorted(ref_canonical):
        for mutant in "ADEFGHIKLMNPQRSTVWY":
            if mutant == ref_canonical[site]:
                continue
            dms_rows.append({"site": site, "mutant": mutant,
                             "cost": round(rng.uniform(0.05, 0.95), 3),
                             "source": "SYNTHETIC_PLACEHOLDER"})
            ddg_rows.append({"site": site, "mutant": mutant,
                             "ddg": round(rng.uniform(-1.5, 3.0), 3),
                             "source": "SYNTHETIC_PLACEHOLDER"})
    write_csv(os.path.join(root_dir(), "data", "dms_fitness.csv"),
              ["site", "mutant", "cost", "source"], dms_rows)
    write_csv(os.path.join(root_dir(), "data", "ddg_table.csv"),
              ["site", "mutant", "ddg", "source"], ddg_rows)

    print(f"wrote {out_fasta} ({len(records)} records, {LENGTH} columns)")
    print("wrote synthetic dms_fitness.csv and ddg_table.csv")


if __name__ == "__main__":
    main()
