#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT=analysis/molecular_origins_stage4
g++ -O3 -fopenmp -o "$OUT/wf_mc4_bin" "$OUT/wf_mc4.cpp" -lgsl -lgslcblas
python3 "$OUT/simulate.py" --replicates 128 --workers 48 --threads 4 --n-grid 37 \
  --out stage4_simulation_predictions.tsv --raw-out stage4_simulation_replicates.tsv
python3 "$OUT/simulate_extras4.py" --replicates 64 --workers 16 --threads 8
python3 "$OUT/run.py"
python3 "$OUT/checks.py"
Rscript "$OUT/plot_stage4.R"
