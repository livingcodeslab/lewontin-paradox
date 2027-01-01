#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export PYTHONHASHSEED=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
S=analysis/four_base_plateau_stage1
python3 "$S/analysis.py"
python3 "$S/validation.py"
python3 "$S/checks.py"
python3 "$S/render_stage1_report.py"
python3 "$S/make_manifest.py"
python3 "$S/make_evidence.py"
