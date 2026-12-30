#!/usr/bin/env python3
"""Write SHA-256 source manifest for Stage 6 inputs and generated artifacts."""
from __future__ import annotations
import os, json, hashlib

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))

SOURCES = [
    'DIRECTION.md',
    'docs/molecular-origins-dialectic-charter.md',
    'analysis/biological_plateau_stage2/model.py',
    'analysis/biological_plateau_stage2/run.py',
    'analysis/biological_plateau_stage2/stage2_stationary.tsv',
    'analysis/biological_plateau_stage3/model_requirements.py',
    'analysis/biological_plateau_stage3/stage3_bounds_summary.json',
    'analysis/biological_plateau_stage3/stage3_case_requirements.tsv',
    'analysis/biological_plateau_stage5/stage5_joint_feasibility.tsv',
    'analysis/biological_plateau_stage5/stage5_evidence_register.tsv',
    'analysis/biological_plateau_stage5/stage5_joint_summary.json',
    'analysis/biological_plateau_stage5/stage5_predictions_vs_observations.tsv',
    'analysis/passenger/passenger_check.py',
    'supplement-content.typ',
    'manuscript-content.typ',
]

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()

def main():
    out = {}
    for rel in SOURCES:
        p = os.path.join(REPO, rel)
        assert os.path.isfile(p), rel
        out[rel] = {'sha256': sha(p), 'bytes': os.path.getsize(p)}
    dest = os.path.join(HERE, 'stage6_source_manifest.json')
    with open(dest, 'w') as fh:
        json.dump({'stage': 'biological_plateau_stage6', 'source_files': out}, fh, indent=2)
        fh.write('\n')
    print(json.dumps({'source_manifest': 'stage6_source_manifest.json', 'source_files': len(out)}, indent=2))

if __name__ == '__main__':
    main()
