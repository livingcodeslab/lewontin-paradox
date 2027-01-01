#!/usr/bin/env python3
"""Hash source and reference inputs for four-base plateau Stage 1."""
from __future__ import annotations
import hashlib, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main():
    files = [
        "DIRECTION.md",
        "docs/molecular-origins-dialectic-charter.md",
        "analysis/molecular_origins_stage5/model.py",
        "analysis/biological_plateau_stage2/model.py",
        "analysis/biological_plateau_stage6/model_q.py",
        "analysis/four_base_plateau_stage1/model.py",
        "analysis/four_base_plateau_stage1/analysis.py",
        "analysis/four_base_plateau_stage1/validation.py",
        "analysis/four_base_plateau_stage1/checks.py",
        "analysis/four_base_plateau_stage1/render_stage1_report.py",
        "analysis/four_base_plateau_stage1/make_manifest.py",
        "analysis/four_base_plateau_stage1/make_evidence.py",
        "analysis/four_base_plateau_stage1/reproduce_all.sh",
    ]
    out = dict(stage="four-base-plateau-stage1",
               dialectic_run="d-20270101T193035-3ff8dd96",
               source_files={f: sha(REPO / f) for f in files})
    with open(HERE / "stage1_source_manifest.json", "w") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps({"source_files": len(files)}))


if __name__ == "__main__":
    main()
