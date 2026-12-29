#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
HERE=analysis/biological_plateau_stage1
export PYTHONPATH="$HERE:${PYTHONPATH:-}"
python3 "$HERE/baseline.py"
python3 "$HERE/robustness.py"
python3 "$HERE/context.py"
python3 "$HERE/validation.py"
python3 "$HERE/checks.py"
Rscript "$HERE/plot_stage1.R"
