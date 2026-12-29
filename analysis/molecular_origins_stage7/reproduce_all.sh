#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
HERE=analysis/molecular_origins_stage7
export PYTHONPATH="$HERE:${PYTHONPATH:-}"
export S7_WORKERS="${S7_WORKERS:-24}"
python3 "$HERE/full2d_validation.py"
python3 "$HERE/run.py"
python3 "$HERE/sensitivity_tests.py"
python3 "$HERE/galerkin_validation.py"
python3 "$HERE/validation.py"
python3 "$HERE/checks.py"
Rscript "$HERE/plot_stage7.R"
