#!/usr/bin/env python3
"""Write the committed compact compressed q-grid artifact from the full grid."""
from __future__ import annotations
import os, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ['combo_idx','scenario','q','log10Nc','mu','T','beta','p_mean','T_err_base',
        'beta_err_base','coupling_err','pquad_err','qs_quad_err','solver_ok']
def main():
    qg = pd.read_csv(os.path.join(HERE, 'stage6_q_grid.tsv'), sep='\t')
    missing = [c for c in COLS if c not in qg.columns]
    if missing: raise RuntimeError(f'missing qgrid columns: {missing}')
    qg[COLS].to_csv(os.path.join(HERE, 'stage6_q_grid_compact.tsv.gz'), sep='\t',
                    index=False, float_format='%.15g', compression='gzip')
    print(f'wrote compact q grid rows={len(qg)}')
if __name__ == '__main__': main()
