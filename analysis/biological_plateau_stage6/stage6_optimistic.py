#!/usr/bin/env python3
"""Stage 6 full-envelope optimistic common-f/common-q witness scan.

For rows without a certified conservative or nominal witness, this scan asks
whether any f in the Stage-5-style pointwise envelope box [Tlo(x),Thi(x)] x
[Blo(x),Bhi(x)] can satisfy empirical GC containment, E04 or Williams coverage,
E05 aggregate mutation range, and each E25 target.  It is deliberately
generous: an empty result is not by itself treated as proof of infeasibility
unless all conservative, nominal and optimistic checks agree.
"""
from __future__ import annotations
import os, sys, math, json, time
import numpy as np
import pandas as pd
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGET_NAMES = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
TARGET_VALS = sl.TARGETS
_BG_CACHE = {}

def get_bg(mu, pb):
    key = (float(mu), round(float(pb), 15))
    if key not in _BG_CACHE:
        _BG_CACHE[key] = sl.mr.background_arrays(float(mu), float(pb))
    return _BG_CACHE[key]

def new_rec(m):
    r = {'row_idx': int(m['row_idx'])}
    for t in TARGET_NAMES:
        for pref in ['e04_opt', 'will_opt']:
            r[f'{pref}_min_q_grid_{t}'] = np.nan
            r[f'{pref}_witness_f_{t}'] = np.nan
            r[f'{pref}_witness_share_{t}'] = np.nan
            r[f'{pref}_witness_q_req_{t}'] = np.nan
            r[f'{pref}_interval_lo_{t}'] = np.nan
            r[f'{pref}_interval_hi_{t}'] = np.nan
            r[f'{pref}_feasible_q1_{t}'] = False
            r[f'{pref}_share_q1_{t}'] = np.nan
            r[f'{pref}_fail_stage_q1_{t}'] = ''
    return r

def case_worker(args):
    mu, U, q_data, row_meta = args
    recs = {int(m['row_idx']): new_rec(m) for m in row_meta}
    groups = {}
    for m in row_meta:
        groups.setdefault((float(m['background_suppression_scale']), float(m['p_bg'])), []).append(m)
    qvals = sorted(q_data.keys())
    for qi, q in enumerate(qvals):
        qd = q_data[q]
        x = np.asarray(qd['log10Nc'], float)
        a = sl.dense_case_arrays(x, qd['T'], qd['beta'], qd['p_mean'],
                                 qd['T_err_base'], qd['beta_err_base'],
                                 float(qd['coupling_err'][0]), scale=1.0)
        pc_min = a['p_min']; pc_max = a['p_max']; cov = sl.e04_coverage_f_interval(U)
        fw = sl.WILLIAMS_RATE / U if U > 0 else np.nan
        for (supp, pb), rows in groups.items():
            Tb, Bb, Eb = get_bg(mu, pb); Tbg = supp * Tb
            e05 = sl.e05_f_interval(mu, pb)
            for m in rows:
                rec = recs[int(m['row_idx'])]
                emp_lo = float(m['envelope_low']); emp_hi = float(m['envelope_high'])
                opt = sl.full_envelope_interval(a, Tb, Bb, pb, supp, pc_min, pc_max, emp_lo, emp_hi)
                # E04 full envelope chain
                if not opt.get('feasible'):
                    e04_int = None; e04_stage = 'full_envelope_interval_empty'
                else:
                    if cov is None:
                        e04_int = None; e04_stage = 'e04_coverage_no_common_f'
                    else:
                        no_e05 = sl.intersect_interval(opt['lo'], opt['hi'], cov[0], cov[1])
                        if no_e05 is None:
                            e04_int = None; e04_stage = 'e04_coverage_no_common_f'
                        elif e05 is None:
                            e04_int = None; e04_stage = 'e05_mu_aggregate_no_common_f'
                        else:
                            e04_int = sl.intersect_interval(no_e05[0], no_e05[1], e05[0], e05[1])
                            e04_stage = 'ok' if e04_int is not None else 'e05_mu_aggregate_no_common_f'
                # Williams full envelope chain
                if not opt.get('feasible'):
                    will_int = None; will_stage = 'full_envelope_interval_empty'
                elif not (np.isfinite(fw) and opt['lo'] - sl.TOL <= fw <= opt['hi'] + sl.TOL):
                    will_int = None; will_stage = 'williams_f_outside_full_envelope'
                else:
                    val, ok, below = sl.e05_range_at_f(mu, fw, pb)
                    if not ok:
                        will_int = None; will_stage = 'williams_e05_mu_aggregate_out_of_range'
                    else:
                        will_int = (fw, fw); will_stage = 'ok'
                for tname in TARGET_NAMES:
                    target = TARGET_VALS[tname]
                    for pref, interval, stage in [('e04_opt', e04_int, e04_stage), ('will_opt', will_int, will_stage)]:
                        if interval is not None:
                            fhi = interval[1]
                            share = sl.mixture_share(fhi, pb, q)
                            qreq = sl.q_required(fhi, pb, target)
                            ok = bool(q >= max(2.0 / 3.0, qreq) - 1e-12)
                            if ok and not np.isfinite(rec[f'{pref}_min_q_grid_{tname}']):
                                rec[f'{pref}_min_q_grid_{tname}'] = float(q)
                                rec[f'{pref}_witness_f_{tname}'] = float(fhi)
                                rec[f'{pref}_witness_share_{tname}'] = float(share)
                                rec[f'{pref}_witness_q_req_{tname}'] = float(qreq)
                                rec[f'{pref}_interval_lo_{tname}'] = float(interval[0])
                                rec[f'{pref}_interval_hi_{tname}'] = float(fhi)
                            if qi == len(qvals) - 1:
                                rec[f'{pref}_feasible_q1_{tname}'] = True
                                rec[f'{pref}_share_q1_{tname}'] = float(share)
                                rec[f'{pref}_fail_stage_q1_{tname}'] = ('ok_target_attained_by_q1' if ok else 'e25_target_above_max_share_at_q1')
                        elif qi == len(qvals) - 1:
                            rec[f'{pref}_feasible_q1_{tname}'] = False
                            rec[f'{pref}_fail_stage_q1_{tname}'] = stage
    return [recs[int(m['row_idx'])] for m in row_meta]

def main():
    t0 = time.time()
    qg = sl.read_qgrid()
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    keep = ['row_idx', 'combo_idx', 'scenario', 'mu', 'U', 'background_suppression_scale', 'p_bg', 'envelope_low', 'envelope_high']
    s5k = s5[keep].copy()
    cols = ['log10Nc', 'T', 'beta', 'p_mean', 'T_err_base', 'beta_err_base', 'coupling_err']
    tasks = []
    for (combo_idx, scenario), s5case in s5k.groupby(['combo_idx', 'scenario'], sort=True):
        qc = qg[(qg.combo_idx == combo_idx) & (qg.scenario == scenario)]
        q_data = {}
        for q in sorted(qc.q.unique()):
            d = qc[qc.q == q].sort_values('log10Nc')
            q_data[float(q)] = {c: d[c].to_numpy(float) for c in cols}
        tasks.append((float(s5case.mu.iloc[0]), float(s5case.U.iloc[0]), q_data, s5case.to_dict('records')))
    out_rows = []
    nproc = int(os.environ.get('S6_NPROC', '160'))
    with Pool(nproc) as pool:
        for i, part in enumerate(pool.imap_unordered(case_worker, tasks, chunksize=1)):
            out_rows.extend(part)
            if (i + 1) % 100 == 0:
                print('done cases', i + 1, '/', len(tasks), round(time.time() - t0, 1), flush=True)
    out = pd.DataFrame(out_rows).sort_values('row_idx').reset_index(drop=True)
    out.to_csv(os.path.join(HERE, 'stage6_optimistic_scan.tsv'), sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'rows': len(out), 'cases': len(tasks), 'seconds': round(time.time() - t0, 2)}))

if __name__ == '__main__':
    main()
