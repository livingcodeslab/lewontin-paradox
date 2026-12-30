#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export PYTHONHASHSEED=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export S6_NPROC="${S6_NPROC:-180}"

S6=analysis/biological_plateau_stage6
if [ "${S6_REBUILD_GRID:-0}" = "1" ]; then
  python3 $S6/compute_q_grid.py
  python3 $S6/stage6_feasibility.py
  python3 $S6/stage6_optimistic.py
  python3 $S6/stage6_refine.py
  python3 $S6/stage6_fine_q.py
  python3 $S6/stage6_merge_grid.py
  python3 $S6/stage6_make_compact.py
fi
python3 $S6/spectrum_bounds.py
python3 $S6/stage6_feasibility.py
python3 $S6/stage6_optimistic.py
python3 $S6/stage6_refine.py
python3 $S6/stage6_classify.py
python3 $S6/stage6_predictions.py
python3 $S6/stage6_coupling_sensitivity.py
python3 $S6/stage6_direct_checks.py
python3 $S6/validation.py
python3 $S6/checks.py
python3 $S6/render_stage6_report.py
python3 $S6/make_manifest.py
python3 $S6/make_evidence.py
