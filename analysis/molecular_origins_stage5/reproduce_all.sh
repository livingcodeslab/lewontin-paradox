#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
g++ -O3 -fopenmp -o analysis/molecular_origins_stage5/wf_mc5_bin \
  analysis/molecular_origins_stage5/wf_mc5.cpp -lgsl -lgslcblas
python3 analysis/molecular_origins_stage5/simulate.py --replicates 256 --workers 48 --threads 3 --out-prefix stage5_primary
python3 analysis/molecular_origins_stage5/threshold_scan.py --replicates 64 --workers 48 --threads 2
python3 analysis/molecular_origins_stage5/range_validation.py --replicates 256 --workers 48 --threads 3
python3 analysis/molecular_origins_stage5/crossing_validation.py --replicates 1024 --workers 48 --threads 3
python3 analysis/molecular_origins_stage5/extras.py
python3 analysis/molecular_origins_stage5/run.py
python3 analysis/molecular_origins_stage5/checks.py
Rscript analysis/molecular_origins_stage5/plot_stage5.R
