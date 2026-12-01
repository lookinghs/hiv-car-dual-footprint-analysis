#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
PY="${PYTHON:-python3}"

# 1) Optional: regenerate synthetic test data (never used for inference)
"$PY" "$HERE/make_example_data.py"

# 2) QC the alignment
"$PY" "$HERE/02_prepare_alignment.py" \
  --input "$ROOT/data/example_alignment.faa" \
  --output "$ROOT/outputs/clean_alignment.faa" \
  --report "$ROOT/outputs/qc_report.csv"

# 3) Entropy, frequencies, coverage and Fisher comparisons
"$PY" "$HERE/03_epitope_metrics.py" --input "$ROOT/outputs/clean_alignment.faa"

# 4) Glycosylation and charge features
"$PY" "$HERE/04_glycosylation.py" --input "$ROOT/outputs/clean_alignment.faa"

# 5) Escape barrier scoring (synthetic DMS/dG placeholders in example mode)
"$PY" "$HERE/05_escape_score.py"

# 6) Structural modelling inputs
"$PY" "$HERE/06_structural_prep.py"

echo "PIPELINE_OK -> $ROOT/outputs"
