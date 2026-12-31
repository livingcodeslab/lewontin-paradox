#!/usr/bin/env python3
"""Sensitivity to the inherited conditional-slice coupling allowance (0x/1x/2x).

The 3e-6 T and 1e-6/dex slope allowance is an explicit transfer assumption,
not derived from generalized-q dynamics.  Both the T allowance and its slope
allowance are scaled coherently (0x -> 0 slope, 2x -> 2e-6/dex).  E04 exact-f
scans and Williams exact-q feasibility are evaluated separately.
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
import stage6_williams_exact as swe
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
SCALES = [0.0, 1.0, 2.0]
PREFS = ['e04_cons','e04_nom','e04_opt','will_cons','will_nom','will_opt']

def run_e04_scale(qg, s5k, scale):
    cols = ['log10Nc','T','beta','p_mean','T_err_base','beta_err_base','coupling_err']
    tasks = []
    for (ci, scen), s5case in s5k.groupby(['combo_idx','scenario'], sort=True):
        qc = qg[(qg.combo_idx == ci) & (qg.scenario == scen)]
        q_data = {}
        for q in sorted(qc.q.unique()):
            d = qc[qc.q == q].sort_values('log10Nc')
            q_data[float(q)] = {c: d[c].to_numpy(float) for c in cols}
            q_data[float(q)]['coupling_err'] = q_data[float(q)]['coupling_err'] * scale
        tasks.append((float(s5case.mu.iloc[0]), float(s5case.U.iloc[0]), q_data, s5case.to_dict('records')))
    out = []
    with Pool(int(os.environ.get('S6_NPROC','180'))) as pool:
        for i, part in enumerate(pool.imap_unordered(sf.case_worker, tasks, chunksize=1)):
            for rec in part:
                row = {'row_idx': rec['row_idx']}
                for t in TARGETS:
                    for pref in ['e04_cons','e04_nom','e04_opt']:
                        v = rec.get(f'{pref}_min_q_grid_{t}', np.nan)
                        row[f'{pref}_min_q_grid_{t}'] = float(v) if np.isfinite(v) else np.nan
                out.append(row)
    return pd.DataFrame(out).sort_values('row_idx').reset_index(drop=True)

def run_will_scale(qg_exact, base_records, specs_by_case, scale):
    qg = qg_exact.copy()
    qg['coupling_err'] = qg['coupling_err'] * scale
    out = swe.evaluate_cached(qg, base_records, specs_by_case)
    # trim to needed fields
    keep = ['row_idx','target','struct_status','cons_feasible','nom_feasible','opt_feasible','q_req']
    return out[keep].copy()

def main():
    t0=time.time()
    qg = sl.read_qgrid()
    s5 = pd.read_csv(os.path.join(S5,'stage5_joint_feasibility.tsv'),sep='\t'); s5['row_idx']=np.arange(len(s5),dtype=int)
    s2 = pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t')
    keep = ['row_idx','combo_idx','scenario','kind','g','factor','lambda_rate','delta','mu','U',
            'background_suppression_label','background_suppression_scale','background_model_type',
            'p_bg_label','p_bg','p_bg_role','envelope','envelope_low','envelope_high']
    s5k = s5[keep].copy()
    will_compact = os.path.join(HERE,'stage6_williams_exact_qgrid_compact.tsv.gz')
    qg_will = pd.read_csv(will_compact,sep='\t')
    base_records, specs_by_case, xvals = swe.build_specs(s5, s2)
    e04_res = {}; will_res = {}
    for sc in SCALES:
        print('E04 scale',sc,flush=True)
        e04_res[sc] = run_e04_scale(qg, s5k, sc)
        print('Williams scale',sc,flush=True)
        will_res[sc] = run_will_scale(qg_will, base_records, specs_by_case, sc)
    summary=[]; comp=[]
    base_e = e04_res[1.0]; base_w = will_res[1.0]
    for sc in SCALES:
        for t in TARGETS:
            for pref in ['e04_cons','e04_nom','e04_opt']:
                c=f'{pref}_min_q_grid_{t}'; fin=e04_res[sc][c].astype(float)
                summary.append(dict(screen='E04_exact_f', coupling_scale=sc, target=t, basis=pref,
                    n_rows=len(e04_res[sc]), n_witness=int(np.isfinite(fin).sum()),
                    min_q=float(fin.min()) if fin.notna().any() else np.nan,
                    median_q=float(fin.median()) if fin.notna().any() else np.nan,
                    max_q=float(fin.max()) if fin.notna().any() else np.nan))
                b=base_e[c].notna().to_numpy(); x=e04_res[sc][c].notna().to_numpy(); both=b&x
                dq=(e04_res[sc].loc[both,c].astype(float)-base_e.loc[both,c].astype(float))
                lost_ids=[int(v) for v in e04_res[sc].loc[b&~x,'row_idx'].tolist()]
                gained_ids=[int(v) for v in e04_res[sc].loc[~b&x,'row_idx'].tolist()]
                comp.append(dict(screen='E04_exact_f', coupling_scale=sc, target=t, basis=pref,
                    primary_witness_n=int(b.sum()), scale_witness_n=int(x.sum()), overlap_n=int(both.sum()),
                    lost_vs_primary=int((b&~x).sum()), gained_vs_primary=int((~b&x).sum()),
                    lost_row_ids_vs_primary=lost_ids, gained_row_ids_vs_primary=gained_ids,
                    max_abs_grid_coordinate_shift=float(np.max(np.abs(dq))) if len(dq) else 0.0,
                    median_q_shift=float(np.median(dq)) if len(dq) else 0.0))
            for pref, flag in [('will_cons','cons_feasible'),('will_nom','nom_feasible'),('will_opt','opt_feasible')]:
                d=will_res[sc][will_res[sc].target==t]; fin=d[d[flag].astype(bool)]
                summary.append(dict(screen='Williams_exact_q', coupling_scale=sc, target=t, basis=pref,
                    n_rows=len(d), n_witness=int(len(fin)),
                    min_q=float(fin.q_req.min()) if len(fin) else np.nan,
                    median_q=float(fin.q_req.median()) if len(fin) else np.nan,
                    max_q=float(fin.q_req.max()) if len(fin) else np.nan))
                b=base_w[(base_w.target==t)][flag].astype(bool).to_numpy(); x=d[flag].astype(bool).to_numpy(); both=b&x
                dq=(d.loc[both,'q_req'].astype(float)-base_w.loc[base_w.target==t,'q_req'].astype(float).to_numpy()[both])
                comp.append(dict(screen='Williams_exact_q', coupling_scale=sc, target=t, basis=pref,
                    primary_witness_n=int(b.sum()), scale_witness_n=int(x.sum()), overlap_n=int(both.sum()),
                    lost_vs_primary=int((b&~x).sum()), gained_vs_primary=int((~b&x).sum()),
                    max_abs_grid_coordinate_shift=float(np.max(np.abs(dq))) if len(dq) else 0.0,
                    median_q_shift=float(np.median(dq)) if len(dq) else 0.0))
    pd.DataFrame(summary).to_csv(os.path.join(HERE,'stage6_coupling_sensitivity.tsv'),sep='\t',index=False,float_format='%.15g')
    pd.DataFrame(comp).to_csv(os.path.join(HERE,'stage6_coupling_sensitivity_comparison.tsv'),sep='\t',index=False,float_format='%.15g')
    with open(os.path.join(HERE,'stage6_coupling_sensitivity.json'),'w') as fh:
        json.dump(dict(scales=SCALES, slope_allowance_dex=[0.0,1.0e-6,2.0e-6],
                       note='T coupling allowance and its slope allowance scaled coherently; recomputed numerical errors fixed.',
                       summary=summary, comparison=comp),fh,indent=2,default=str); fh.write('\n')
    print(json.dumps({'seconds':round(time.time()-t0,1),'summary_rows':len(summary)}))

if __name__ == '__main__': main()
