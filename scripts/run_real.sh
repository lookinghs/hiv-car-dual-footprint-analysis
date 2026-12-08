#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
PY="${PYTHON:-python3}"
OUT="$ROOT/outputs/real"
mkdir -p "$OUT"

# 1) LANL filtered ENV protein alignment -> pipeline input
"$PY" "$HERE/prepare_lanl.py" --input "$ROOT/data/lanl/HIV1_FLT_2025_env_PRO.fasta"

# 2) Quality control
"$PY" "$HERE/02_prepare_alignment.py" \
  --input "$ROOT/data/lanl/real_alignment.faa" \
  --output "$OUT/clean_alignment.faa" \
  --report "$OUT/qc_report.csv"

# 3) Entropy, frequencies, coverage, Fisher tests
"$PY" "$HERE/03_epitope_metrics.py" --input "$OUT/clean_alignment.faa" --outdir "$OUT/epitope"

# 4) Glycosylation and charge
"$PY" "$HERE/04_glycosylation.py" --input "$OUT/clean_alignment.faa" --outdir "$OUT/glycosylation"

# 5) Published DMS preferences -> mutation costs
"$PY" "$HERE/08_prepare_dms.py" --input "$ROOT/data/ppat.1006114.s011.txt" \
  --output "$ROOT/data/real_dms_fitness.csv"

# 6) Escape barrier scoring (no structural dG available)
"$PY" "$HERE/05_escape_score.py" --epitope-dir "$OUT/epitope" \
  --dms "$ROOT/data/real_dms_fitness.csv" \
  --ddg "$ROOT/data/ddg_unavailable.csv" \
  --outdir "$OUT/escape"

# 7) Structural contact proxies from PDB 2NY1
"$PY" "$HERE/07_structural_contacts.py" --outdir "$OUT/structural"

# 8) Figures (exploratory)
"$PY" "$HERE/09_make_figures.py"

# 9) China-origin subset and threshold/sensitivity tables
"$PY" "$HERE/10_sensitivity.py"

# 10) Entropy summary
"$PY" "$HERE/11_entropy_summary.py"

# 11) Submission figures (figures 1-4 used in the manuscript)
"$PY" "$HERE/12_make_submission_figures.py"

echo "REAL_PIPELINE_OK -> $OUT"
