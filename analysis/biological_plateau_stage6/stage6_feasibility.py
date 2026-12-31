#!/usr/bin/env python3
"""Stage 6 exact-target common-f/common-q E04 feasibility scan plus q=2/3 baseline reproduction.

For each Stage 5 row, target and recomputed q grid point, the script intersects
conservative, nominal and full-envelope optimistic common-f intervals with
empirical GC containment, E04 aggregate coverage and E05 aggregate mutation
range.  A target is accepted only when the GC-changing share equals the target
within that feasible f interval (continuous f solved exactly), not merely when
it exceeds the target.  Williams fixed-f is handled separately in
stage6_williams_exact.py at the unique exact q required by each target.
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

def exact_witness(lo, hi, pb, q, target):
    """Return (f*,share) with S(f*,pb,q)=target if target is attainable on [lo,hi]."""
    if not (np.isfinite(lo) and np.isfinite(hi)) or lo > hi + sl.TOL:
        return None
    lo = max(0.0, float(lo)); hi = min(1.0, float(hi))
    if lo > hi + sl.TOL:
        return None
    Slo = sl.mixture_share(lo, pb, q); Shi = sl.mixture_share(hi, pb, q)
    if Slo > target + 1e-12 or Shi < target - 1e-12:
        return None
    t = (2.0 * float(pb) - 1.0) ** 2
    r = 1.0 - t / 3.0
    bg = 2.0 * (1.0 - t) / (3.0 - t) if t < 1.0 - 1e-15 else 0.0
    denom = float(q) - r * bg - float(target) * (1.0 - r)
    f = r * (float(target) - bg) / denom if abs(denom) > 1e-300 else np.nan
    if not (np.isfinite(f) and lo - 1e-10 <= f <= hi + 1e-10):
        # monotone bisection fallback
        a, b = lo, hi
        for _ in range(80):
            mid = 0.5 * (a + b)
            if sl.mixture_share(mid, pb, q) < target: a = mid
            else: b = mid
        f = 0.5 * (a + b)
    f = float(min(max(f, lo), hi))
    share = float(sl.mixture_share(f, pb, q))
    if abs(share - target) > 1e-8:
        return None
    return f, share

def new_rec(meta):
    r = dict(meta)
    r.update(dict(
        base_cons_model_feasible=False, base_nom_model_feasible=False,
        base_cons_model_lo=np.nan, base_cons_model_hi=np.nan, base_cons_gc_req=np.nan,
        base_nom_model_lo=np.nan, base_nom_model_hi=np.nan,
        base_cons_cont_ok=False, base_nom_cont_ok=False,
        base_cons_common_noe05_exists=False, base_common_noe05_lo=np.nan,
        base_common_noe05_hi=np.nan, base_cons_common_e05_exists=False,
        base_common_e05_lo=np.nan, base_common_e05_hi=np.nan,
        base_mu_agg_lo=np.nan, base_mu_agg_hi=np.nan,
        base_mu_agg_below_E05_lower=np.nan, base_mu_agg_E05_compatible=np.nan,
        base_gc_mix_lo=np.nan, base_gc_mix_hi=np.nan,
        base_williams_acc=False, base_williams_fw=np.nan,
        base_williams_mu_agg=np.nan, base_williams_mu_below=np.nan,
        base_williams_mu_compat=np.nan, base_williams_share=np.nan,
    ))
    for t in TARGET_NAMES:
        for pref in ['e04_cons','e04_nom','e04_opt']:
            r[f'{pref}_min_q_grid_{t}'] = np.nan
            r[f'{pref}_witness_f_{t}'] = np.nan
            r[f'{pref}_witness_share_{t}'] = np.nan
            r[f'{pref}_witness_q_req_{t}'] = np.nan
            r[f'{pref}_interval_lo_{t}'] = np.nan
            r[f'{pref}_interval_hi_{t}'] = np.nan
            r[f'{pref}_feasible_q1_{t}'] = False
            r[f'{pref}_share_q1_{t}'] = np.nan
            r[f'{pref}_fail_stage_q1_{t}'] = ''
            r[f'{pref}_structural_reason_{t}'] = ''
            r[f'{pref}_best_share_low_{t}'] = np.nan
            r[f'{pref}_best_share_high_{t}'] = np.nan
            r[f'{pref}_best_share_high_q_{t}'] = np.nan
    return r

def update_target(rec, pref, t, q, lo, hi, pb, target, qi_last):
    res = exact_witness(lo, hi, pb, q, target)
    shi = float(sl.mixture_share(hi, pb, q)); slo = float(sl.mixture_share(lo, pb, q))
    if np.isfinite(rec[f'{pref}_best_share_low_{t}']):
        rec[f'{pref}_best_share_low_{t}'] = min(rec[f'{pref}_best_share_low_{t}'], slo)
        if shi > rec[f'{pref}_best_share_high_{t}']:
            rec[f'{pref}_best_share_high_{t}'] = shi
            rec[f'{pref}_best_share_high_q_{t}'] = float(q)
    else:
        rec[f'{pref}_best_share_low_{t}'] = slo
        rec[f'{pref}_best_share_high_{t}'] = shi
        rec[f'{pref}_best_share_high_q_{t}'] = float(q)
    if res is not None:
        fstar, sh = res
        if not np.isfinite(rec[f'{pref}_min_q_grid_{t}']):
            rec[f'{pref}_min_q_grid_{t}'] = float(q)
            rec[f'{pref}_witness_f_{t}'] = float(fstar)
            rec[f'{pref}_witness_share_{t}'] = float(sh)
            rec[f'{pref}_witness_q_req_{t}'] = float(sl.q_required(fstar, pb, target))
            rec[f'{pref}_interval_lo_{t}'] = float(lo)
            rec[f'{pref}_interval_hi_{t}'] = float(hi)
        if qi_last:
            rec[f'{pref}_feasible_q1_{t}'] = True
            rec[f'{pref}_share_q1_{t}'] = float(sh)
            rec[f'{pref}_fail_stage_q1_{t}'] = 'ok_exact_target_witness'
    elif qi_last:
        rec[f'{pref}_feasible_q1_{t}'] = False
        rec[f'{pref}_fail_stage_q1_{t}'] = 'no_exact_target_in_feasible_share_range_at_q1'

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
        a = sl.dense_case_arrays(x, qd['T'], qd['beta'], qd['p_mean'], qd['T_err_base'],
                                 qd['beta_err_base'], float(qd['coupling_err'][0]), scale=1.0)
        pc_min = a['p_min']; pc_max = a['p_max']; cov = sl.e04_coverage_f_interval(U)
        qi0 = (qi == 0 and abs(q - 2.0/3.0) < 1e-12)
        qi_last = (qi == len(qvals) - 1)
        for (supp, pb), rows in groups.items():
            Tb, Bb, Eb = get_bg(mu, pb); Tbg = supp * Tb
            mcons = sl.model_interval_conservative(a, Tbg, Bb, Eb)
            mnom = sl.model_interval_nominal(a, Tbg, Bb)
            e05 = sl.e05_f_interval(mu, pb)
            # structural E04 bounds independent of q/model
            struct_base = ''
            ce = None
            if cov is None:
                struct_base = 'excluded_structural_e04_coverage_interval_empty'
            elif e05 is None:
                struct_base = 'excluded_structural_e04_e05_interval_empty'
            else:
                ce = sl.intersect_interval(cov[0], cov[1], e05[0], e05[1])
                if ce is None:
                    struct_base = 'excluded_structural_e04_coverage_e05_no_common_f'
            for m in rows:
                ridx = int(m['row_idx']); rec = recs[ridx]
                emp_lo = float(m['envelope_low']); emp_hi = float(m['envelope_high'])
                gc_cons = sl.gc_f_interval(pc_min, pc_max, pb, mcons['lo'], mcons['hi'], emp_lo, emp_hi) if mcons.get('feasible') else dict(ok=False, lo=np.nan, hi=np.nan)
                gc_nom = sl.gc_f_interval(pc_min, pc_max, pb, mnom['lo'], mnom['hi'], emp_lo, emp_hi) if mnom.get('feasible') else dict(ok=False, lo=np.nan, hi=np.nan)
                # E04 finite intervals
                ints = {}
                for pref, m, gc in [('e04_cons', mcons, gc_cons), ('e04_nom', mnom, gc_nom)]:
                    if m.get('feasible') and gc.get('ok') and cov is not None:
                        noe = sl.intersect_interval(gc['lo'], gc['hi'], cov[0], cov[1])
                        if noe is not None and e05 is not None:
                            ints[pref] = sl.intersect_interval(noe[0], noe[1], e05[0], e05[1])
                        else:
                            ints[pref] = None
                    else:
                        ints[pref] = None
                opt = sl.full_envelope_interval(a, Tb, Bb, pb, supp, pc_min, pc_max, emp_lo, emp_hi)
                if opt.get('feasible') and cov is not None and e05 is not None:
                    noe = sl.intersect_interval(opt['lo'], opt['hi'], cov[0], cov[1])
                    ints['e04_opt'] = sl.intersect_interval(noe[0], noe[1], e05[0], e05[1]) if noe is not None else None
                else:
                    ints['e04_opt'] = None
                if qi0:
                    fw = sl.WILLIAMS_RATE / U if U > 0 else np.nan
                    rec['base_cons_model_feasible'] = bool(mcons.get('feasible'))
                    rec['base_nom_model_feasible'] = bool(mnom.get('feasible'))
                    if mcons.get('feasible'):
                        rec['base_cons_model_lo'] = float(mcons['lo']); rec['base_cons_model_hi'] = float(mcons['hi'])
                        rec['base_cons_gc_req'] = float(min(mcons['lo']*pc_max + (1-mcons['lo'])*pb,
                                                            mcons['hi']*pc_max + (1-mcons['hi'])*pb))
                    if mnom.get('feasible'):
                        rec['base_nom_model_lo'] = float(mnom['lo']); rec['base_nom_model_hi'] = float(mnom['hi'])
                    rec['base_cons_cont_ok'] = bool(gc_cons.get('ok'))
                    rec['base_nom_cont_ok'] = bool(gc_nom.get('ok'))
                    # baseline no-E05 common interval
                    if mcons.get('feasible') and gc_cons.get('ok') and cov is not None:
                        noe = sl.intersect_interval(gc_cons['lo'], gc_cons['hi'], cov[0], cov[1])
                    else:
                        noe = None
                    rec['base_cons_common_noe05_exists'] = bool(noe is not None)
                    if noe is not None:
                        rec['base_common_noe05_lo'] = float(noe[0]); rec['base_common_noe05_hi'] = float(noe[1])
                        mu_lo = sl.mu_aggregate(mu, noe[0], pb); mu_hi = sl.mu_aggregate(mu, noe[1], pb)
                        rec['base_mu_agg_lo'] = float(mu_lo); rec['base_mu_agg_hi'] = float(mu_hi)
                        rec['base_mu_agg_below_E05_lower'] = bool(mu_hi < sl.E05_LO - sl.TOL)
                        rec['base_mu_agg_E05_compatible'] = bool(mu_lo <= sl.E05_HI + sl.TOL and mu_hi >= sl.E05_LO - sl.TOL)
                        rec['base_gc_mix_lo'] = float(sl.mixture_share(noe[0], pb, 2.0/3.0))
                        rec['base_gc_mix_hi'] = float(sl.mixture_share(noe[1], pb, 2.0/3.0))
                    rec['base_cons_common_e05_exists'] = bool(ints.get('e04_cons') is not None)
                    if ints.get('e04_cons') is not None:
                        rec['base_common_e05_lo'] = float(ints['e04_cons'][0]); rec['base_common_e05_hi'] = float(ints['e04_cons'][1])
                    rec['base_williams_acc'] = bool(gc_cons.get('ok') and np.isfinite(fw) and 0.0 <= fw <= 1.0 and
                                                    gc_cons['lo'] - sl.TOL <= fw <= gc_cons['hi'] + sl.TOL)
                    rec['base_williams_fw'] = float(fw)
                    if np.isfinite(fw):
                        val = sl.mu_aggregate(mu, fw, pb)
                        rec['base_williams_mu_agg'] = float(val)
                        rec['base_williams_mu_below'] = bool(val < sl.E05_LO - sl.TOL)
                        rec['base_williams_mu_compat'] = bool(sl.E05_LO - sl.TOL <= val <= sl.E05_HI + sl.TOL)
                        rec['base_williams_share'] = float(sl.mixture_share(fw, pb, 2.0/3.0)) if fw <= 1.0 else np.nan
                for t in TARGET_NAMES:
                    target = TARGET_VALS[t]
                    for pref in ['e04_cons', 'e04_nom', 'e04_opt']:
                        inter = ints.get(pref)
                        if inter is not None:
                            update_target(rec, pref, t, q, inter[0], inter[1], pb, target, qi_last)
                        elif qi_last:
                            rec[f'{pref}_feasible_q1_{t}'] = False
                            rec[f'{pref}_fail_stage_q1_{t}'] = 'no_common_f_interval_at_q1'
                        # structural independent bound
                        if struct_base:
                            rec[f'{pref}_structural_reason_{t}'] = struct_base
                        elif ce is not None:
                            smax = sl.mixture_share(ce[1], pb, 1.0)
                            if smax < target - 1e-12:
                                rec[f'{pref}_structural_reason_{t}'] = 'excluded_structural_e04_target_above_q1_share_over_coverage_e05_bounds'
    return [recs[int(m['row_idx'])] for m in row_meta]

def main():
    t0 = time.time()
    qg = sl.read_qgrid()
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    keep = ['row_idx','combo_idx','scenario','kind','g','factor','lambda_rate','delta','mu','U',
            'background_suppression_label','background_suppression_scale','background_model_type',
            'p_bg_label','p_bg','p_bg_role','envelope','envelope_low','envelope_high']
    s5k = s5[keep].copy()
    cols = ['log10Nc','T','beta','p_mean','T_err_base','beta_err_base','coupling_err']
    tasks = []
    for (ci, scen), s5case in s5k.groupby(['combo_idx','scenario'], sort=True):
        qc = qg[(qg.combo_idx == ci) & (qg.scenario == scen)]
        q_data = {}
        for q in sorted(qc.q.unique()):
            d = qc[qc.q == q].sort_values('log10Nc')
            q_data[float(q)] = {c: d[c].to_numpy(float) for c in cols}
        tasks.append((float(s5case.mu.iloc[0]), float(s5case.U.iloc[0]), q_data, s5case.to_dict('records')))
    out_rows = []
    nproc = int(os.environ.get('S6_NPROC','180'))
    with Pool(nproc) as pool:
        for i, part in enumerate(pool.imap_unordered(case_worker, tasks, chunksize=1)):
            out_rows.extend(part)
            if (i+1)%100==0: print('done cases',i+1,'/',len(tasks),round(time.time()-t0,1),flush=True)
    out = pd.DataFrame(out_rows).sort_values('row_idx').reset_index(drop=True)
    out.to_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'rows': len(out), 'cases': len(tasks), 'seconds': round(time.time()-t0,2)}))

if __name__ == '__main__':
    main()
