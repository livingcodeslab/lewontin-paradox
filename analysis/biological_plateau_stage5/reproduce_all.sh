#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage5/evidence_register.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage5/joint_feasibility.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage5/predictions.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage5/validation.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage5/checks.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage5/render_stage5_report.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage5/make_evidence.py
