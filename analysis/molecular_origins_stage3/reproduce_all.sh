#!/usr/bin/env bash
# Reproduce Stage 3 simulations, analysis, programmatic checks and figures from source.
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT=analysis/molecular_origins_stage3
g++ -O3 -fopenmp -o "$OUT/wf_mc_bin" "$OUT/wf_mc.cpp" -lgsl -lgslcblas
python3 "$OUT/simulate.py" --replicates 128 --workers 48 --threads 4 --n-grid 37 --out stage3_simulation_predictions.tsv
python3 "$OUT/simulate_extras.py" --replicates 64 --workers 24 --threads 8
python3 "$OUT/simulate_sensitivity_elasticity.py" --replicates 64 --workers 48 --threads 4
python3 "$OUT/simulate_linkage_off.py" --replicates 512 --workers 64 --threads 4
python3 "$OUT/simulate_sensitivity_convergence.py" --replicates 64 --workers 12 --threads 16
python3 "$OUT/run.py"
python3 "$OUT/checks.py"
Rscript "$OUT/plot_stage3.R"
