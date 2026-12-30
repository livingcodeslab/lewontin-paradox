#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
HERE=analysis/biological_plateau_stage2
export PYTHONPATH="$HERE:${PYTHONPATH:-}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export S2_WORKERS="${S2_WORKERS:-128}"
python3 "$HERE/run.py"
python3 "$HERE/empirical_core_rebuild.py"
python3 "$HERE/empirical_audit.py"
python3 "$HERE/mixture.py"
python3 "$HERE/validation.py"
python3 "$HERE/checks.py"
Rscript "$HERE/plot_stage2.R"
