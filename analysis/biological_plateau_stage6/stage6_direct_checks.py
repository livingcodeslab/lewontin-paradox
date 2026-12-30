#!/usr/bin/env python3
"""Direct recomputation checks for selected Stage 6 refined/grid witnesses."""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
import compute_q_grid as cq
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
TARGET_VALS = sl.TARGETS
_BG = {}

def get_bg(mu, pb):
    key = (float(mu), round(float(pb), 15))
    if key not in _BG: _BG[key] = sl.mr.background_arrays(float(mu), float(pb))
    return _BG[key]

def eval_direct(row, cases, q):
    kind = str(cases['kind']); delta = float(cases['delta']); mu = float(cases['mu']); U = float(cases['U'])
    g = float(cases['g']); factor = float(cases['factor']); lam = float(cases['lambda_rate'])
    rel = float(cases['lambda_unc_rel']); rqe = float(cases['root_quad_err'])
    xvals = cases['xvals']
    rows = cq.work((0, int(row['combo_idx']), row['scenario'], kind, delta, mu, U, g, factor, lam, rel, rqe, float(q), xvals))
    d = pd.DataFrame(rows).sort_values('log10Nc')
    a = sl.dense_case_arrays(d.log10Nc.to_numpy(), d['T'].to_numpy(), d['beta'].to_numpy(),
                             d['p_mean'].to_numpy(), d['T_err_base'].to_numpy(),
                             d['beta_err_base'].to_numpy(), float(d['coupling_err'].iloc[0]), scale=1.0)
    supp = float(row['background_suppression_scale']); pb = float(row['p_bg'])
    emp_lo = float(row['envelope_low']); emp_hi = float(row['envelope_high'])
    Tb, Bb, Eb = get_bg(mu, pb); Tbg = supp * Tb
    m = sl.model_interval_conservative(a, Tbg, Bb, Eb)
    cov = sl.e04_coverage_f_interval(U); e05 = sl.e05_f_interval(mu, pb)
    prefs = {}
    if m.get('feasible'):
        gc = sl.gc_f_interval(a['p_min'], a['p_max'], pb, m['lo'], m['hi'], emp_lo, emp_hi)
        if gc.get('ok') and cov is not None and e05 is not None:
            noe = sl.intersect_interval(gc['lo'], gc['hi'], cov[0], cov[1])
            if noe is not None:
                inte = sl.intersect_interval(noe[0], noe[1], e05[0], e05[1])
                if inte is not None:
                    prefs['e04_cons'] = inte
        fw = sl.WILLIAMS_RATE / U if U > 0 else np.nan
        if (np.isfinite(fw) and 0 <= fw <= 1 and m['lo'] - sl.TOL <= fw <= m['hi'] + sl.TOL and
            fw * a['p_min'] + (1 - fw) * pb >= emp_lo - sl.TOL and
            fw * a['p_max'] + (1 - fw) * pb <= emp_hi + sl.TOL):
            val, ok, _ = sl.e05_range_at_f(mu, fw, pb)
            if ok: prefs['will_cons'] = (fw, fw)
    out = {}
    for pref, inte in prefs.items():
        fw = inte[1]; Tagg = fw * a['Tcentral'] + (1 - fw) * Tbg
        Bagg = (fw * a['Tcentral'] * a['Bcentral'] + (1 - fw) * Tbg * Bb) / Tagg
        pmin = fw * a['p_min'] + (1 - fw) * pb; pmax = fw * a['p_max'] + (1 - fw) * pb
        out[pref] = dict(interval_lo=float(inte[0]), interval_hi=float(inte[1]), witness_f=float(fw),
                         max_T=float(np.max(Tagg)), max_abs_beta=float(np.max(np.abs(Bagg))),
                         gc_min=float(pmin), gc_max=float(pmax))
    return out

def worker(args):
    row, q, cases, targets = args
    res = eval_direct(row, cases, q)
    rows = []
    for t in targets:
        tv = TARGET_VALS[t]
        for pref in ['e04_cons', 'will_cons']:
            if pref in res:
                z = res[pref]; fw = z['witness_f']
                sh = sl.mixture_share(fw, float(row['p_bg']), float(q))
                qreq = sl.q_required(fw, float(row['p_bg']), tv)
                rows.append(dict(row_idx=int(row['row_idx']), combo_idx=int(row['combo_idx']), scenario=row['scenario'],
                                 target=t, pref=pref, q_check=float(q), direct_feasible=True,
                                 direct_witness_f=fw, direct_share=float(sh), target_share=float(tv),
                                 share_margin=float(sh - tv), direct_q_req=float(qreq),
                                 direct_max_T=z['max_T'], direct_max_abs_beta=z['max_abs_beta'],
                                 direct_gc_min=z['gc_min'], direct_gc_max=z['gc_max']))
            else:
                rows.append(dict(row_idx=int(row['row_idx']), combo_idx=int(row['combo_idx']), scenario=row['scenario'],
                                 target=t, pref=pref, q_check=float(q), direct_feasible=False,
                                 direct_witness_f=np.nan, direct_share=np.nan, target_share=float(tv),
                                 share_margin=np.nan, direct_q_req=np.nan, direct_max_T=np.nan,
                                 direct_max_abs_beta=np.nan, direct_gc_min=np.nan, direct_gc_max=np.nan))
    return rows

def main():
    t0 = time.time()
    long = pd.read_csv(os.path.join(HERE, 'stage6_feasibility_classifications.tsv'), sep='\t')
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    s2 = pd.read_csv(os.path.join(S2, 'stage2_stationary.tsv'), sep='\t')
    xvals = sorted(s2.log10Nc.unique().tolist())
    case_cache = {}
    def get_case(ci, sc):
        key = (int(ci), str(sc))
        if key not in case_cache:
            d = s2[(s2.combo_idx == ci) & (s2.scenario == sc)].iloc[0]
            case_cache[key] = dict(kind=str(d.kind), delta=float(d.delta), mu=float(d['mu']), U=float(d.U),
                                   g=float(d.g), factor=float(d.factor), lambda_rate=float(d.lambda_rate),
                                   lambda_unc_rel=float(d.lambda_unc_rel), root_quad_err=float(d.root_quad_err),
                                   xvals=xvals)
        return case_cache[key]
    # select boundary representatives per target x conservative screen
    picks = {}
    for t in TARGETS:
        tv = TARGET_VALS[t]
        for pref in ['e04_cons', 'will_cons']:
            sub = long[(long.target == t) & long[f'{pref}_{t}_min_q_refined'].notna()].copy()
            if len(sub) == 0: continue
            qcol = f'{pref}_{t}_min_q_refined'; scol = f'{pref}_{t}_witness_share'
            sub['resid'] = sub[scol] - tv
            candidates = []
            med_idx = (sub[qcol] - sub[qcol].median()).abs().idxmin()
            for idx in [sub[qcol].idxmin(), sub[qcol].idxmax(), med_idx, sub.resid.abs().idxmax()]:
                candidates.append(int(sub.loc[idx, 'row_idx']))
            for ridx in dict.fromkeys(candidates):
                picks[(ridx, t, pref)] = sub.loc[sub.row_idx == ridx].iloc[0]
    tasks = []
    for (ridx, t, pref), r in picks.items():
        rr = s5[s5.row_idx == ridx].iloc[0]
        rowdict = rr.to_dict(); rowdict['row_idx'] = ridx
        cases = get_case(rr.combo_idx, rr.scenario)
        # check corrected refined q and grid q witness if finite
        qref = float(r[f'{pref}_{t}_min_q_refined'])
        qgrid = float(r[f'{pref}_{t}_min_q_grid'])
        tasks.append((rowdict, qref, cases, [t]))
        if np.isfinite(qgrid) and abs(qgrid - qref) > 1e-12:
            tasks.append((rowdict, qgrid, cases, [t]))
    out = []
    with Pool(min(len(tasks), int(os.environ.get('S6_NPROC', '160')))) as pool:
        for part in pool.imap_unordered(worker, tasks, chunksize=1): out.extend(part)
    df = pd.DataFrame(out).sort_values(['target','pref','row_idx','q_check']).reset_index(drop=True)
    # only keep the pref rows that were selected (worker emits both)
    keep = set((ridx, t, pref) for (ridx, t, pref) in picks.keys())
    df = df[[ (int(r.row_idx), r.target, r.pref) in keep for r in df.itertuples(index=False)]].reset_index(drop=True)
    df.to_csv(os.path.join(HERE, 'stage6_direct_witness_checks.tsv'), sep='\t', index=False, float_format='%.15g')
    summary = dict(n_checks=len(df), n_feasible=int(df.direct_feasible.sum()),
                   all_direct_feasible=bool(df.direct_feasible.all()),
                   min_share_margin=float(df.share_margin.min()) if df.direct_feasible.any() else np.nan,
                   max_direct_max_T=float(df.direct_max_T.max()) if df.direct_feasible.any() else np.nan,
                   max_direct_max_abs_beta=float(df.direct_max_abs_beta.max()) if df.direct_feasible.any() else np.nan,
                   )
    with open(os.path.join(HERE, 'stage6_direct_witness_checks.json'), 'w') as fh:
        json.dump(summary, fh, indent=2); fh.write('\n')
    print(json.dumps(summary, default=str))

if __name__ == '__main__':
    main()
