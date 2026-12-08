"""Derive real contact footprints from PDB 2NY1 (gp120 + CD4 D1D2 + 17b).

2NY1 contains HXB2-numbered gp120 (chain A), CD4 D1D2 (chain B, residues
1001-1181), and the CD4i antibody 17b (chains C and D). CD4 contacts are used
as a structural proxy for the mD1.22 footprint; 17b contacts are used as a
proxy for the CD4i footprint recognized by m36.4. The script does not model
the CAR constructs themselves, so results are labelled as proxies.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ensure_out, load_config, root_dir, write_csv  # noqa: E402

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def parse_pdb(path: str) -> dict[str, list[tuple[str, int, tuple[float, float, float]]]]:
    chains: dict[str, list] = {}
    for line in open(path, encoding="utf-8", errors="ignore"):
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip().upper()
        if element in ("H", "D"):
            continue
        chain = line[21]
        resname = line[17:20].strip()
        resnum = int(line[22:26])
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        chains.setdefault(chain, []).append((resname, resnum, xyz))
    return chains


def min_dist(res_atoms, partner_atoms) -> float:
    best = 1e9
    for _, _, a in res_atoms:
        ax, ay, az = a
        for _, _, b in partner_atoms:
            dx, dy, dz = ax - b[0], ay - b[1], az - b[2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < best:
                best = d2
    return best ** 0.5


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", default=os.path.join(root_dir(), "data", "structural", "2NY1.pdb"))
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--cutoff", type=float, default=4.5)
    parser.add_argument("--config", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    outdir = args.outdir or os.path.join(ensure_out("real"), "structural")
    os.makedirs(outdir, exist_ok=True)
    chains = parse_pdb(args.pdb)

    gp120 = {}
    for resname, resnum, xyz in chains["A"]:
        gp120.setdefault(resnum, []).append((resname, resnum, xyz))
    cd4_d1 = [a for a in chains["B"] if 1001 <= a[1] <= 1100]
    cd4_all = chains["B"]
    ab17b = chains["C"] + chains["D"]

    rows = []
    for pos in sorted(gp120):
        atoms = gp120[pos]
        d_cd4 = min_dist(atoms, cd4_d1)
        d_17b = min_dist(atoms, ab17b)
        rows.append({
            "hxb2_position": pos,
            "gp120_aa": AA3TO1.get(atoms[0][0], "X"),
            "min_distance_to_CD4_D1_A": round(d_cd4, 2),
            "CD4_D1_contact": int(d_cd4 <= args.cutoff),
            "min_distance_to_17b_A": round(d_17b, 2),
            "CD4i_17b_contact": int(d_17b <= args.cutoff),
        })

    write_csv(os.path.join(outdir, "contacts_2NY1.csv"),
              ["hxb2_position", "gp120_aa", "min_distance_to_CD4_D1_A",
               "CD4_D1_contact", "min_distance_to_17b_A", "CD4i_17b_contact"], rows)

    cd4_set = {r["hxb2_position"] for r in rows if r["CD4_D1_contact"]}
    cd4i_set = {r["hxb2_position"] for r in rows if r["CD4i_17b_contact"]}
    m36_sites = set(cfg["epitopes"]["m36.4"]["key_sites"])
    # Two distinct overlaps must be reported separately:
    #  - CD4 D1 contacts that cover configured m36.4 sites (proxy for the
    #    CD4-induced surface supporting the m36.4 core).
    #  - 17b Fab contacts that cover configured m36.4 sites (the cognate
    #    CD4i structural proxy, which does NOT overlap the m36.4 core).
    overlap_cd4_mD122 = sorted(cd4_set & set(cfg["epitopes"]["mD1.22"]["key_sites"]))
    overlap_cd4_m36 = sorted(cd4_set & m36_sites)
    overlap_17b_m36 = sorted(cd4i_set & m36_sites)
    summary = {
        "pdb": "2NY1",
        "cutoff_A": args.cutoff,
        "gp120_residues_observed": len(rows),
        "CD4_D1_contact_residues": sorted(cd4_set),
        "CD4i_17b_contact_residues": sorted(cd4i_set),
        "CD4_D1_contact_overlap_with_mD1.22_key_sites": overlap_cd4_mD122,
        "CD4_D1_contact_overlap_with_m36.4_key_sites": overlap_cd4_m36,
        "CD4i_17b_contact_overlap_with_m36.4_key_sites": overlap_17b_m36,
        "caveat": "CD4 D1 and 17b footprints are proxies; the CAR domains mD1.22 and m36.4 were not co-crystallized in 2NY1.",
    }
    with open(os.path.join(outdir, "contact_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2)

    print(f"CD4 D1 contacts: {len(cd4_set)} residues; 17b contacts: {len(cd4i_set)} residues")
    print(f"CD4 overlap mD1.22={overlap_cd4_mD122}; CD4 overlap m36.4={overlap_cd4_m36}")
    print(f"17b overlap m36.4={overlap_17b_m36}")
    print(f"outputs -> {outdir}")


if __name__ == "__main__":
    main()
