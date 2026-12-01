"""Convert published LAI-Env amino-acid preferences into mutation costs.

Source: Haddox HK, Dingens AS, Bloom JD. PLoS Pathog 2016;12(12):e1006114,
Supplementary Table S11 (ppat.1006114.s011.txt). Preferences are numbered in
the HXB2 scheme. Cost = max(0, -log2((pi_mut + eps)/(pi_wt + eps))), i.e. the
growth defect of a single amino-acid change relative to wild type.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import root_dir, write_csv  # noqa: E402

AAS = "ACDEFGHIKLMNPQRSTVWY"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", default=None)
    parser.add_argument("--epsilon", type=float, default=1e-6)
    args = parser.parse_args()

    rows = []
    with open(args.input, encoding="utf-8") as fh:
        header = fh.readline().lstrip("#").split()
        idx = {aa: header.index("PI_" + aa) for aa in AAS}
        for line in fh:
            parts = line.split()
            if len(parts) < len(header):
                continue
            match = re.match(r"(\d+)", parts[0])
            if not match:
                continue
            site = int(match.group(1))
            wt = parts[1]
            pi_wt = float(parts[idx[wt]])
            for aa in AAS:
                if aa == wt:
                    continue
                pi_mut = float(parts[idx[aa]])
                cost = max(0.0, -math.log2((pi_mut + args.epsilon) / (pi_wt + args.epsilon)))
                rows.append({
                    "site": site, "mutant": aa, "cost": round(cost, 4),
                    "source": "Haddox2016_LAI_S11",
                })

    out = args.output or os.path.join(root_dir(), "data", "real_dms_fitness.csv")
    write_csv(out, ["site", "mutant", "cost", "source"], rows)
    costs = [r["cost"] for r in rows]
    print(f"rows={len(rows)} mean_cost={sum(costs)/len(costs):.3f} "
          f"max_cost={max(costs):.3f}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
