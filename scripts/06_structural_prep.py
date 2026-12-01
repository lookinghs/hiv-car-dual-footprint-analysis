"""Prepare structure-prediction inputs and a docking/template checklist.

The script does not run AlphaFold/ColabFold or docking; it emits the exact
input files and a machine-readable template list so those steps are auditable.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ensure_out, load_config, root_dir  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = args.outdir or os.path.join(ensure_out(), "structural")
    os.makedirs(outdir, exist_ok=True)

    for name, spec in cfg["car_binding_domains"].items():
        with open(os.path.join(outdir, f"{name}_monomer.fasta"), "w", encoding="utf-8") as fh:
            fh.write(f">{name}|{spec['target']}|{spec['length_aa']}aa\n")
            seq = spec["sequence"]
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")

    af3_jobs = []
    for subtype in cfg["subtypes"]:
        templates = [t for t in cfg["structural_templates"]
                     if t["subtype"] == subtype and t["pdb"] != "2NY1"]
        af3_jobs.append({
            "job_name": f"Env_consensus_{subtype}_plus_m36.4_mD1.22",
            "entity_references": [
                {"entity": 1, "type": "protein", "source": f"consensus Env gp160 {subtype}"},
                {"entity": 2, "type": "protein",
                 "sequence": cfg["car_binding_domains"]["m36.4"]["sequence"]},
                {"entity": 3, "type": "protein",
                 "sequence": cfg["car_binding_domains"]["mD1.22"]["sequence"]},
            ],
            "templates": templates,
            "notes": [
                "Remove 8ANC195 chains from 8GPI/8GPJ before docking.",
                "Add glycans at subtype-specific PNGS from outputs/glycosylation.",
                "Map interface residues to HXB2 numbering before comparing with entropy tables.",
            ],
        })
    with open(os.path.join(outdir, "af3_jobs.json"), "w", encoding="utf-8") as fh:
        json.dump(af3_jobs, fh, ensure_ascii=False, indent=2)

    checklist = [
        "1. Build subtype consensus gp160 from outputs/epitope/key_residue_frequencies.csv.",
        "2. Predict m36.4 and mD1.22 monomers (ColabFold/AlphaFold3); annotate IMGT CDR3.",
        "3. Prepare Env trimers from the PDB templates; strip 8ANC195 from 8GPI/8GPJ.",
        "4. Add N-glycans at observed PNGS; run HDOCK/ClusPro for each CAR domain.",
        "5. Compute contact residues, buried surface area and FoldX/Rosetta dG.",
        "6. Feed dG into data/ddg_table.csv and rerun 05_escape_score.py.",
        "7. Check mD1.22 A55V against PDB 2NY1 CD4 numbering, not Table S2 string index.",
    ]
    with open(os.path.join(outdir, "STRUCTURE_CHECKLIST.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(checklist) + "\n")

    print(f"wrote 2 monomer FASTA, af3_jobs.json ({len(af3_jobs)} jobs)")
    print(f"outputs -> {outdir}")


if __name__ == "__main__":
    main()
