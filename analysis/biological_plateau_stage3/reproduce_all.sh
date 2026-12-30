#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
HERE=analysis/biological_plateau_stage3
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export S3_WORKERS="${S3_WORKERS:-64}"
export S3_WORK="${S3_WORK:-/tmp/bioplat_stage3_work}"
bash "$HERE/build_matched_site_stats.sh"
python3 "$HERE/run_empirical.py"
python3 "$HERE/bounds.py"
python3 "$HERE/discrepancy.py"
python3 "$HERE/model_requirements.py"
python3 "$HERE/scaled_neutral_stage3.py"
python3 "$HERE/synthetic_test.py"
python3 "$HERE/validation.py"
python3 "$HERE/checks.py"
Rscript "$HERE/plot_stage3.R"
