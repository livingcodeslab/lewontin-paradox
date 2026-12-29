#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
g++ -O3 -fopenmp -o analysis/molecular_origins_stage6/wf_mc6_bin \
  analysis/molecular_origins_stage6/wf_mc6.cpp -lgsl -lgslcblas
python3 analysis/molecular_origins_stage6/simulate.py --part spots --workers 48 --threads 3
python3 analysis/molecular_origins_stage6/simulate.py --part direct --workers 48 --threads 3
python3 analysis/molecular_origins_stage6/simulate.py --part transient --workers 48 --threads 3
python3 analysis/molecular_origins_stage6/simulate.py --part dense --workers 48 --threads 3
python3 analysis/molecular_origins_stage6/simulate.py --part convergence --workers 48 --threads 3
python3 analysis/molecular_origins_stage6/run.py
python3 analysis/molecular_origins_stage6/checks.py
Rscript analysis/molecular_origins_stage6/plot_stage6.R
