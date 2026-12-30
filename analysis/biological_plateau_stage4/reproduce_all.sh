#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage4/stage4_stress.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage4/validation.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage4/checks.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage4/render_stage4_report.py
PYTHONHASHSEED=0 python3 analysis/biological_plateau_stage4/make_evidence.py
