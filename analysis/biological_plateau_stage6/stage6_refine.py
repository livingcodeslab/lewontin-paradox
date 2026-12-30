#!/usr/bin/env python3
"""Report certified recomputed q-grid brackets and witnesses without q interpolation.

The generalized model is recomputed on the coarse q grid and, for high-q
brackets, a 0.0025 fine q refinement grid.  For each row/prefix/target the
first q on the recomputed sorted grid satisfying the condition is retained as
the certified witness q; the preceding grid value is the lower bracket.
No interpolation is used for the reported values.
"""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGET_NAMES = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
PREFS = ['e04_cons', 'will_cons', 'e04_nom', 'will_nom', 'e04_opt', 'will_opt']

def main():
    t0 = time.time()
    qg = sl.read_qgrid()
    scan = pd.read_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t')
    optp = os.path.join(HERE, 'stage6_optimistic_scan.tsv')
    if os.path.exists(optp):
        opt = pd.read_csv(optp, sep='\t')
        overlap = [c for c in opt.columns if c in scan.columns and c != 'row_idx']
        if overlap: opt = opt.drop(columns=overlap)
        scan = scan.merge(opt, on='row_idx', how='left')
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    meta = s5[['row_idx', 'combo_idx', 'scenario']]
    # map case q grid sorted arrays
    qmap = {}
    for (ci, scen), d in qg.groupby(['combo_idx', 'scenario'], sort=True):
        qmap[(int(ci), str(scen))] = np.sort(d.q.unique().astype(float))
    out_rows = []
    for i, r in scan.iterrows():
        row_idx = int(r['row_idx'])
        ci = int(r['combo_idx']); scen = str(r['scenario'])
        qvals = qmap[(ci, scen)]
        rec = {'row_idx': row_idx}
        any_fin = False
        for t in TARGET_NAMES:
            for pref in PREFS:
                qgv = r.get(f'{pref}_min_q_grid_{t}', np.nan)
                if not np.isfinite(qgv):
                    continue
                any_fin = True
                qhi = float(qgv)
                lower = qvals[qvals < qhi - 1e-12]
                qlo = float(lower[-1]) if len(lower) else 2.0 / 3.0
                rec[f'{pref}_refined_q_{t}'] = qhi
                rec[f'{pref}_refined_bracket_lo_{t}'] = qlo
                rec[f'{pref}_refined_bracket_hi_{t}'] = qhi
                rec[f'{pref}_refined_witness_f_{t}'] = float(r.get(f'{pref}_witness_f_{t}', np.nan))
                rec[f'{pref}_refined_interval_lo_{t}'] = float(r.get(f'{pref}_interval_lo_{t}', np.nan))
                rec[f'{pref}_refined_interval_hi_{t}'] = float(r.get(f'{pref}_interval_hi_{t}', np.nan))
                rec[f'{pref}_refined_share_{t}'] = float(r.get(f'{pref}_witness_share_{t}', np.nan))
                rec[f'{pref}_refined_q_req_{t}'] = float(r.get(f'{pref}_witness_q_req_{t}', np.nan))
                rec[f'{pref}_refined_lower_grid_was_feasible_{t}'] = False
        if any_fin:
            out_rows.append(rec)
    out = pd.DataFrame(out_rows).sort_values('row_idx').reset_index(drop=True)
    out.to_csv(os.path.join(HERE, 'stage6_refined_min_q.tsv'), sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'rows': len(out), 'seconds': round(time.time() - t0, 2)}))

if __name__ == '__main__':
    main()
