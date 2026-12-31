#!/usr/bin/env python3
"""Assemble certified Stage 6 E04 q-grid brackets and exact Williams q witnesses."""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
TARGET_VALS = sl.TARGETS
E04_PREFS = ['e04_cons', 'e04_nom', 'e04_opt']
WILL_PREFS = ['will_cons', 'will_nom', 'will_opt']

def main():
    t0 = time.time()
    qg = sl.read_qgrid()
    scan = pd.read_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t')
    will = pd.read_csv(os.path.join(HERE, 'stage6_williams_exact_results.tsv'), sep='\t')
    cont_path = os.path.join(HERE, 'stage6_e04_continuous_minima.tsv')
    cont = {}
    if os.path.exists(cont_path) and os.environ.get('S6_IGNORE_CONTINUOUS','0') != '1':
        cdf = pd.read_csv(cont_path, sep='\t')
        for cr in cdf.itertuples(index=False):
            cont[(int(cr.row_idx), str(cr.target), str(cr.pref))] = cr
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    qmap = {}
    for (ci, scen), d in qg.groupby(['combo_idx','scenario'], sort=True):
        qmap[(int(ci), str(scen))] = np.sort(d.q.unique().astype(float))
    will_idx = {(int(r.row_idx), r.target): r for r in will.itertuples(index=False)}
    out_rows = []
    for r in scan.itertuples(index=False):
        ridx = int(r.row_idx); ci = int(r.combo_idx); scen = str(r.scenario)
        qvals = qmap[(ci, scen)]
        rec = {'row_idx': ridx}
        any_fin = False
        for t in TARGETS:
            for pref in E04_PREFS:
                qgv = getattr(r, f'{pref}_min_q_grid_{t}')
                cr = cont.get((ridx, t, pref))
                if not (isinstance(qgv, (int,float,np.floating)) and np.isfinite(qgv)) and cr is None:
                    continue
                any_fin = True
                if cr is not None:
                    qhi = float(cr.q_min_upper); qlo = float(cr.q_min_lower)
                    rec[f'{pref}_refined_q_{t}'] = qhi
                    rec[f'{pref}_refined_bracket_lo_{t}'] = qlo
                    rec[f'{pref}_refined_bracket_hi_{t}'] = qhi
                    rec[f'{pref}_refined_witness_f_{t}'] = float(cr.witness_f)
                    rec[f'{pref}_refined_interval_lo_{t}'] = float(cr.interval_lo)
                    rec[f'{pref}_refined_interval_hi_{t}'] = float(cr.interval_hi)
                    rec[f'{pref}_refined_share_{t}'] = float(cr.witness_share)
                    rec[f'{pref}_refined_q_req_{t}'] = float(cr.q_req)
                    rec[f'{pref}_refined_lower_grid_was_feasible_{t}'] = False
                else:
                    qhi = float(qgv); lo = qvals[qvals < qhi - 1e-12]
                    qlo = float(lo[-1]) if len(lo) else 2.0/3.0
                    rec[f'{pref}_refined_q_{t}'] = qhi
                    rec[f'{pref}_refined_bracket_lo_{t}'] = qlo
                    rec[f'{pref}_refined_bracket_hi_{t}'] = qhi
                    rec[f'{pref}_refined_witness_f_{t}'] = float(getattr(r, f'{pref}_witness_f_{t}'))
                    rec[f'{pref}_refined_interval_lo_{t}'] = float(getattr(r, f'{pref}_interval_lo_{t}'))
                    rec[f'{pref}_refined_interval_hi_{t}'] = float(getattr(r, f'{pref}_interval_hi_{t}'))
                    rec[f'{pref}_refined_share_{t}'] = float(getattr(r, f'{pref}_witness_share_{t}'))
                    rec[f'{pref}_refined_q_req_{t}'] = float(getattr(r, f'{pref}_witness_q_req_{t}'))
                    rec[f'{pref}_refined_lower_grid_was_feasible_{t}'] = False
        for t in TARGETS:
            wr = will_idx.get((ridx, t))
            if wr is None: continue
            target = TARGET_VALS[t]
            for pref, flag in [('will_cons','cons_feasible'), ('will_nom','nom_feasible'), ('will_opt','opt_feasible')]:
                if bool(getattr(wr, flag)):
                    any_fin = True
                    q = float(wr.q_req); fw = float(wr.fw)
                    rec[f'{pref}_refined_q_{t}'] = q
                    rec[f'{pref}_refined_bracket_lo_{t}'] = q
                    rec[f'{pref}_refined_bracket_hi_{t}'] = q
                    rec[f'{pref}_refined_witness_f_{t}'] = fw
                    rec[f'{pref}_refined_interval_lo_{t}'] = fw
                    rec[f'{pref}_refined_interval_hi_{t}'] = fw
                    rec[f'{pref}_refined_share_{t}'] = target
                    rec[f'{pref}_refined_q_req_{t}'] = q
                    rec[f'{pref}_refined_lower_grid_was_feasible_{t}'] = False
        if any_fin: out_rows.append(rec)
    out = pd.DataFrame(out_rows).sort_values('row_idx').reset_index(drop=True)
    out.to_csv(os.path.join(HERE, 'stage6_refined_min_q.tsv'), sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'rows': len(out), 'seconds': round(time.time()-t0,2)}))

if __name__ == '__main__': main()
