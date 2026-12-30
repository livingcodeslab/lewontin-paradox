#!/usr/bin/env python3
"""Stage 6 common-f / common-q feasibility and minimum-departure scan.

The symmetric q=2/3 grid is reproduced first.  For each q in the recomputed
grid, the script intersects (for every Stage 5 parameter/background/envelope
row):
  * conservative Stage-2/3-style plateau and beta bounds recomputed from the
    generalized dynamics,
  * empirical GC containment,
  * E04 aggregate-coverage common-f interval (or the conditional Williams
    fixed f=5.9e-6/U sensitivity),
  * E05 aggregate mutation-rate interval, and
  * exact E25 GC-changing-share targets under the nested q mixture.
It records exact-grid minimum q witnesses, nominal central-parameter minimum
q sensitivity, and failure stages.  No historical files are modified.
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


def _new_record(meta):
    r = dict(meta)
    r.update(dict(
        base_cons_model_feasible=False, base_nom_model_feasible=False,
        base_cons_model_lo=np.nan, base_cons_model_hi=np.nan,
        base_cons_gc_req=np.nan, base_nom_model_lo=np.nan, base_nom_model_hi=np.nan,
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
    for tname in TARGET_NAMES:
        for pref in ['e04_cons', 'e04_nom', 'will_cons', 'will_nom']:
            r[f'{pref}_min_q_grid_{tname}'] = np.nan
            r[f'{pref}_witness_f_{tname}'] = np.nan
            r[f'{pref}_witness_share_{tname}'] = np.nan
            r[f'{pref}_witness_q_req_{tname}'] = np.nan
            r[f'{pref}_interval_lo_{tname}'] = np.nan
            r[f'{pref}_interval_hi_{tname}'] = np.nan
            r[f'{pref}_feasible_q1_{tname}'] = False
            r[f'{pref}_share_q1_{tname}'] = np.nan
            r[f'{pref}_fail_stage_q1_{tname}'] = ''
    return r


def _set_min_target(rec, pref, tname, q, fw, share, qreq, lo, hi):
    k = f'{pref}_min_q_grid_{tname}'
    if np.isfinite(rec[k]):
        return
    rec[k] = float(q); rec[f'{pref}_witness_f_{tname}'] = float(fw)
    rec[f'{pref}_witness_share_{tname}'] = float(share)
    rec[f'{pref}_witness_q_req_{tname}'] = float(qreq)
    rec[f'{pref}_interval_lo_{tname}'] = float(lo)
    rec[f'{pref}_interval_hi_{tname}'] = float(hi)


def _e04_chain(model, gc, cov, e05):
    if not model.get('feasible'):
        return 'model_plateau_beta_interval_empty', None, None
    if not gc.get('ok'):
        return 'empirical_gc_containment_empty', None, None
    if cov is None:
        return 'e04_coverage_no_common_f', None, None
    no_e05 = sl.intersect_interval(gc['lo'], gc['hi'], cov[0], cov[1])
    if no_e05 is None:
        return 'e04_coverage_no_common_f', None, None
    if e05 is None:
        return 'e05_mu_aggregate_no_common_f', no_e05, None
    with_e05 = sl.intersect_interval(no_e05[0], no_e05[1], e05[0], e05[1])
    if with_e05 is None:
        return 'e05_mu_aggregate_no_common_f', no_e05, None
    return 'ok', no_e05, with_e05


def _will_chain(model, pc_min, pc_max, pb, emp_lo, emp_hi, fw, mu):
    if not (np.isfinite(fw) and 0.0 <= fw <= 1.0):
        return 'williams_f_outside_unit_interval', None
    if not model.get('feasible'):
        return 'model_plateau_beta_interval_empty', None
    if not (model['lo'] - sl.TOL <= fw <= model['hi'] + sl.TOL):
        return 'williams_f_outside_model_interval', None
    pmin_agg = fw * pc_min + (1.0 - fw) * pb
    pmax_agg = fw * pc_max + (1.0 - fw) * pb
    if pmin_agg < emp_lo - sl.TOL or pmax_agg > emp_hi + sl.TOL:
        return 'williams_f_outside_empirical_gc', None
    val, ok, below = sl.e05_range_at_f(mu, fw, pb)
    if not ok:
        return 'williams_e05_mu_aggregate_out_of_range', None
    return 'ok', (fw, fw)


def case_worker(args):
    case_id, mu, U, q_data, row_meta = args
    recs = {int(m['row_idx']): _new_record(m) for m in row_meta}
    # group row specs by suppression and p_bg once
    groups = {}
    for m in row_meta:
        key = (float(m['background_suppression_scale']), float(m['p_bg']))
        groups.setdefault(key, []).append(m)
    qvals = sorted(q_data.keys())
    for qi, q in enumerate(qvals):
        qd = q_data[q]
        x = np.asarray(qd['log10Nc'], float)
        a = sl.dense_case_arrays(
            x, qd['T'], qd['beta'], qd['p_mean'], qd['T_err_base'],
            qd['beta_err_base'], float(qd['coupling_err'][0]), scale=1.0)
        pc_min = a['p_min']; pc_max = a['p_max']
        cov = sl.e04_coverage_f_interval(U)
        for (supp, pb), rows in groups.items():
            Tb, Bb, Eb = get_bg(mu, pb)
            Tbg = supp * Tb
            mcons = sl.model_interval_conservative(a, Tbg, Bb, Eb)
            mnom = sl.model_interval_nominal(a, Tbg, Bb)
            e05 = sl.e05_f_interval(mu, pb)
            for m in rows:
                ridx = int(m['row_idx']); rec = recs[ridx]
                emp_lo = float(m['envelope_low']); emp_hi = float(m['envelope_high'])
                gc_cons = sl.gc_f_interval(pc_min, pc_max, pb, mcons['lo'], mcons['hi'], emp_lo, emp_hi) if mcons.get('feasible') else dict(ok=False, lo=np.nan, hi=np.nan)
                gc_nom = sl.gc_f_interval(pc_min, pc_max, pb, mnom['lo'], mnom['hi'], emp_lo, emp_hi) if mnom.get('feasible') else dict(ok=False, lo=np.nan, hi=np.nan)
                cons_stage, cons_noe05, cons_e05 = _e04_chain(mcons, gc_cons, cov, e05)
                nom_stage, nom_noe05, nom_e05 = _e04_chain(mnom, gc_nom, cov, e05)
                fw = sl.WILLIAMS_RATE / U if U > 0 else np.nan
                will_cons_stage, will_cons_int = _will_chain(mcons, pc_min, pc_max, pb, emp_lo, emp_hi, fw, mu)
                will_nom_stage, will_nom_int = _will_chain(mnom, pc_min, pc_max, pb, emp_lo, emp_hi, fw, mu)
                # baseline q=2/3 reproduction fields
                if qi == 0 and abs(q - 2.0 / 3.0) < 1e-12:
                    rec['base_cons_model_feasible'] = bool(mcons.get('feasible'))
                    rec['base_nom_model_feasible'] = bool(mnom.get('feasible'))
                    if mcons.get('feasible'):
                        rec['base_cons_model_lo'] = float(mcons['lo']); rec['base_cons_model_hi'] = float(mcons['hi'])
                        rec['base_cons_gc_req'] = float(min(mcons['lo'] * pc_max + (1.0 - mcons['lo']) * pb,
                                                            mcons['hi'] * pc_max + (1.0 - mcons['hi']) * pb))
                    if mnom.get('feasible'):
                        rec['base_nom_model_lo'] = float(mnom['lo']); rec['base_nom_model_hi'] = float(mnom['hi'])
                    rec['base_cons_cont_ok'] = bool(gc_cons.get('ok'))
                    rec['base_nom_cont_ok'] = bool(gc_nom.get('ok'))
                    rec['base_cons_common_noe05_exists'] = bool(cons_noe05 is not None)
                    if cons_noe05 is not None:
                        rec['base_common_noe05_lo'] = float(cons_noe05[0]); rec['base_common_noe05_hi'] = float(cons_noe05[1])
                        mu_lo = sl.mu_aggregate(mu, cons_noe05[0], pb); mu_hi = sl.mu_aggregate(mu, cons_noe05[1], pb)
                        rec['base_mu_agg_lo'] = float(mu_lo); rec['base_mu_agg_hi'] = float(mu_hi)
                        rec['base_mu_agg_below_E05_lower'] = bool(mu_hi < sl.E05_LO - sl.TOL)
                        rec['base_mu_agg_E05_compatible'] = bool(mu_lo <= sl.E05_HI + sl.TOL and mu_hi >= sl.E05_LO - sl.TOL)
                        rec['base_gc_mix_lo'] = float(sl.mixture_share(cons_noe05[0], pb, 2.0 / 3.0))
                        rec['base_gc_mix_hi'] = float(sl.mixture_share(cons_noe05[1], pb, 2.0 / 3.0))
                    rec['base_cons_common_e05_exists'] = bool(cons_e05 is not None)
                    if cons_e05 is not None:
                        rec['base_common_e05_lo'] = float(cons_e05[0]); rec['base_common_e05_hi'] = float(cons_e05[1])
                    rec['base_williams_acc'] = bool(gc_cons.get('ok') and np.isfinite(fw) and 0.0 <= fw <= 1.0 and
                                                      gc_cons['lo'] - sl.TOL <= fw <= gc_cons['hi'] + sl.TOL)
                    rec['base_williams_fw'] = float(fw)
                    if np.isfinite(fw):
                        val = sl.mu_aggregate(mu, fw, pb)
                        rec['base_williams_mu_agg'] = float(val)
                        rec['base_williams_mu_below'] = bool(val < sl.E05_LO - sl.TOL)
                        rec['base_williams_mu_compat'] = bool(sl.E05_LO - sl.TOL <= val <= sl.E05_HI + sl.TOL)
                        rec['base_williams_share'] = float(sl.mixture_share(fw, pb, 2.0 / 3.0)) if fw <= 1.0 else np.nan
                # targets
                for tname in TARGET_NAMES:
                    target = TARGET_VALS[tname]
                    for pref, interval, stage in [('e04_cons', cons_e05, cons_stage), ('e04_nom', nom_e05, nom_stage)]:
                        if interval is not None:
                            flo, fhi = interval
                            share = sl.mixture_share(fhi, pb, q)
                            qreq = sl.q_required(fhi, pb, target)
                            ok = bool(q >= max(2.0 / 3.0, qreq) - 1e-12)
                            if ok:
                                _set_min_target(rec, pref, tname, q, fhi, share, qreq, flo, fhi)
                            if qi == len(qvals) - 1:
                                rec[f'{pref}_feasible_q1_{tname}'] = True
                                rec[f'{pref}_share_q1_{tname}'] = float(share)
                                rec[f'{pref}_fail_stage_q1_{tname}'] = ('ok_target_attained_by_q1' if ok else 'e25_target_above_max_share_at_q1')
                        elif qi == len(qvals) - 1:
                            rec[f'{pref}_feasible_q1_{tname}'] = False
                            rec[f'{pref}_fail_stage_q1_{tname}'] = stage
                    for pref, interval, stage, fwc in [('will_cons', will_cons_int, will_cons_stage, fw),
                                                       ('will_nom', will_nom_int, will_nom_stage, fw)]:
                        if interval is not None:
                            f0 = interval[0]
                            share = sl.mixture_share(f0, pb, q)
                            qreq = sl.q_required(f0, pb, target)
                            ok = bool(q >= max(2.0 / 3.0, qreq) - 1e-12)
                            if ok:
                                _set_min_target(rec, pref, tname, q, f0, share, qreq, f0, f0)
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
    keep = ['row_idx', 'combo_idx', 'scenario', 'kind', 'g', 'factor', 'lambda_rate',
            'delta', 'mu', 'U', 'background_suppression_label', 'background_suppression_scale',
            'background_model_type', 'p_bg_label', 'p_bg', 'p_bg_role', 'envelope',
            'envelope_low', 'envelope_high']
    s5k = s5[keep].copy()
    # group q grid by case_id and q
    cols = ['log10Nc', 'T', 'beta', 'p_mean', 'T_err_base', 'beta_err_base', 'coupling_err']
    tasks = []
    for (combo_idx, scenario), s5case in s5k.groupby(['combo_idx', 'scenario'], sort=True):
        # q grid case_id mapping by (combo_idx, scenario)
        qc = qg[(qg.combo_idx == combo_idx) & (qg.scenario == scenario)]
        if len(qc) == 0:
            raise RuntimeError(f'missing q grid for {(combo_idx, scenario)}')
        q_data = {}
        for q in sorted(qc.q.unique()):
            d = qc[qc.q == q].sort_values('log10Nc')
            q_data[float(q)] = {c: d[c].to_numpy(float) for c in cols}
        row_meta = s5case.to_dict('records')
        mu = float(s5case.mu.iloc[0]); U = float(s5case.U.iloc[0])
        tasks.append((int(s5case.index[0]), mu, U, q_data, row_meta))
    rows_out = []
    nproc = int(os.environ.get('S6_NPROC', '160'))
    with Pool(nproc) as pool:
        for i, part in enumerate(pool.imap_unordered(case_worker, tasks, chunksize=1)):
            rows_out.extend(part)
            if (i + 1) % 50 == 0:
                print('done cases', i + 1, '/', len(tasks), round(time.time() - t0, 1), flush=True)
    out = pd.DataFrame(rows_out).sort_values('row_idx').reset_index(drop=True)
    out.to_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'rows': len(out), 'cases': len(tasks), 'seconds': round(time.time() - t0, 2)}))


if __name__ == '__main__':
    main()
