#!/usr/bin/env python3
"""Sensitivity of Stage 6 conservative q-witness counts to the inherited
conditional-slice coupling transfer allowance (0x, 1x, 2x; 1x is primary).

The 3e-6 T / 1e-6-per-dex slope allowance is an inherited Stage 2/3
conditional-slice coupling-transfer assumption, not derived from the
generalized mutation dynamics.  Recomputed numerical errors (p-quadrature,
switching quadrature/truncation, lambda uncertainty, interpolation and beta
step) are retained unchanged; only the coupling column is scaled.
"""
from __future__ import annotations
import os, sys, json, time
import numpy as np
import pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
import stage6_feasibility as sf
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']

def main():
    t0 = time.time()
    qg = sl.read_qgrid()
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    keep = ['row_idx', 'combo_idx', 'scenario', 'kind', 'g', 'factor', 'lambda_rate', 'delta', 'mu', 'U',
            'background_suppression_label', 'background_suppression_scale', 'background_model_type',
            'p_bg_label', 'p_bg', 'p_bg_role', 'envelope', 'envelope_low', 'envelope_high']
    s5k = s5[keep].copy()
    cols = ['log10Nc', 'T', 'beta', 'p_mean', 'T_err_base', 'beta_err_base', 'coupling_err']
    scales = [0.0, 1.0, 2.0]
    summary = []
    per_scale_rows = {sc: {} for sc in scales}
    for sc in scales:
        tasks = []
        for (ci, scen), s5case in s5k.groupby(['combo_idx', 'scenario'], sort=True):
            qc = qg[(qg.combo_idx == ci) & (qg.scenario == scen)]
            q_data = {}
            for q in sorted(qc.q.unique()):
                d = qc[qc.q == q].sort_values('log10Nc')
                q_data[float(q)] = {c: d[c].to_numpy(float) for c in cols}
                q_data[float(q)]['coupling_err'] = q_data[float(q)]['coupling_err'] * sc
            tasks.append((int(s5case.index[0]), float(s5case.mu.iloc[0]), float(s5case.U.iloc[0]),
                          q_data, s5case.to_dict('records')))
        out = []
        with Pool(int(os.environ.get('S6_NPROC', '160'))) as pool:
            for i, part in enumerate(pool.imap_unordered(sf.case_worker, tasks, chunksize=1)):
                for rec in part:
                    row = {'row_idx': rec['row_idx']}
                    for t in TARGETS:
                        for pref in ['e04_cons', 'will_cons']:
                            row[f'{pref}_min_q_grid_{t}'] = rec.get(f'{pref}_min_q_grid_{t}', np.nan)
                    out.append(row)
                if (i + 1) % 100 == 0:
                    print('scale', sc, 'cases', i + 1, '/', len(tasks), round(time.time() - t0, 1), flush=True)
        df = pd.DataFrame(out).sort_values('row_idx').reset_index(drop=True)
        per_scale_rows[sc] = df
        for t in TARGETS:
            for pref in ['e04_cons', 'will_cons']:
                c = f'{pref}_min_q_grid_{t}'
                fin = df[c].astype(float)
                summary.append(dict(coupling_scale=sc, target=t, screen=pref,
                                    n_rows=len(df), n_grid_witness=int(np.isfinite(fin).sum()),
                                    min_q=float(fin.min()) if fin.notna().any() else np.nan,
                                    median_q=float(fin.median()) if fin.notna().any() else np.nan,
                                    max_q=float(fin.max()) if fin.notna().any() else np.nan))
    pd.DataFrame(summary).to_csv(os.path.join(HERE, 'stage6_coupling_sensitivity.tsv'), sep='\t', index=False, float_format='%.15g')
    # compare shared witnesses with 1x primary
    comp = []
    base = per_scale_rows[1.0]
    for sc in scales:
        df = per_scale_rows[sc]
        for t in TARGETS:
            for pref in ['e04_cons', 'will_cons']:
                c = f'{pref}_min_q_grid_{t}'
                b = base[c].notna().to_numpy(); x = df[c].notna().to_numpy()
                both = b & x
                dq = (df.loc[both, c].astype(float) - base.loc[both, c].astype(float))
                comp.append(dict(coupling_scale=sc, target=t, screen=pref,
                                 primary_witness_n=int(b.sum()), scale_witness_n=int(x.sum()),
                                 overlap_n=int(both.sum()), lost_vs_primary=int((b & ~x).sum()),
                                 gained_vs_primary=int((~b & x).sum()),
                                 max_abs_grid_q_shift=float(np.max(np.abs(dq))) if len(dq) else 0.0,
                                 median_grid_q_shift=float(np.median(dq)) if len(dq) else 0.0))
    cd = pd.DataFrame(comp)
    cd.to_csv(os.path.join(HERE, 'stage6_coupling_sensitivity_comparison.tsv'), sep='\t', index=False, float_format='%.15g')
    with open(os.path.join(HERE, 'stage6_coupling_sensitivity.json'), 'w') as fh:
        json.dump(dict(scales=scales, note='Only inherited coupling allowance scaled; recomputed numerical errors fixed.',
                       summary=summary, comparison=comp), fh, indent=2, default=str); fh.write('\n')
    print(json.dumps({'seconds': round(time.time() - t0, 1), 'rows_summary': len(summary)}))

if __name__ == '__main__':
    main()
