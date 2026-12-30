#!/usr/bin/env python3
"""Compute a fine-q grid around coarse minimum-q brackets (default q>=0.93).

The coarse 20-point q grid identifies rows with witnesses.  For each coarse
bracket whose upper end is >= S6_FINE_MIN_Q (default 0.93), the generalized
model is recomputed on a 0.0025 q mesh over the bracket neighborhood.
"""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import compute_q_grid as cq
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
STEP = float(os.environ.get('S6_FINE_STEP', '0.0025'))
QMIN = float(os.environ.get('S6_FINE_MIN_Q', '0.85'))

def main():
    t0 = time.time()
    qg = pd.read_csv(os.path.join(HERE, 'stage6_q_grid.tsv'), sep='\t')
    ref = pd.read_csv(os.path.join(HERE, 'stage6_refined_min_q.tsv'), sep='\t')
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    refm = ref.merge(s5[['row_idx', 'combo_idx', 'scenario']], on='row_idx', how='left')
    pairs = []
    for c in ref.columns:
        if '_refined_bracket_lo_' in c:
            hi = c.replace('_refined_bracket_lo_', '_refined_bracket_hi_')
            if hi in ref.columns:
                pairs.append((c, hi))
    qmap = {}
    for _, r in refm.iterrows():
        key = (int(r.combo_idx), str(r.scenario))
        qs = qmap.setdefault(key, set())
        for lo_c, hi_c in pairs:
            lo = r[lo_c]; hi = r[hi_c]
            if pd.isna(lo) or pd.isna(hi) or float(hi) < QMIN - 1e-12:
                continue
            if (float(hi) - float(lo)) <= STEP * 1.2:
                continue
            lo2 = max(2.0 / 3.0, float(lo) - STEP)
            hi2 = min(1.0, float(hi) + STEP)
            n = int(math.ceil((hi2 - lo2) / STEP))
            for k in range(n + 1):
                qs.add(round(lo2 + k * STEP, 12))
    xvals = sorted(qg.log10Nc.unique().tolist())
    case_info = {}
    for (ci, scen), d in qg.groupby(['combo_idx', 'scenario'], sort=True):
        r = d.iloc[0]
        case_info[(int(ci), str(scen))] = (int(ci), str(scen), str(r.kind), float(r.delta), float(r.mu),
                                           float(r.U), float(r.g), float(r.factor), float(r.lambda_rate),
                                           float(r.lambda_unc_rel), float(r.root_quad_err))
    tasks = []; cid = 0
    for key, qs in qmap.items():
        info = case_info.get(key)
        if info is None:
            continue
        existing = set(float(x) for x in qg[(qg.combo_idx == info[0]) & (qg.scenario == info[1])].q.unique())
        for q in sorted(qs):
            if q in existing and abs(q - 2.0 / 3.0) > 1e-12:
                continue
            ci, scen, kind, delta, mu, U, g, factor, lam, rel, rqe = info
            tasks.append((cid, ci, scen, kind, delta, mu, U, g, factor, lam, rel, rqe, float(q), xvals))
            cid += 1
    print('active cases', len(qmap), 'fine tasks', len(tasks), flush=True)
    rows = []
    nproc = int(os.environ.get('S6_NPROC', '160'))
    with Pool(nproc) as pool:
        for i, part in enumerate(pool.imap_unordered(cq.work, tasks, chunksize=1)):
            rows.extend(part)
            if (i + 1) % 500 == 0:
                print('done fine tasks', i + 1, '/', len(tasks), round(time.time() - t0, 1), flush=True)
    df = pd.DataFrame(rows).sort_values(['combo_idx', 'scenario', 'q', 'log10Nc']).reset_index(drop=True)
    if len(df):
        df.to_csv(os.path.join(HERE, 'stage6_q_grid_fine_active.tsv'), sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'fine_rows': len(df), 'fine_tasks': len(tasks), 'active_cases': len(qmap),
                      'solver_failures': int((~df.solver_ok).sum()) if len(df) else 0,
                      'seconds': round(time.time() - t0, 1)}))

if __name__ == '__main__':
    main()
