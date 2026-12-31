#!/usr/bin/env python3
"""Exact-target Williams fixed-f feasibility at q = q_required(f_w, p_bg, target).

At fixed Williams coverage fraction f_w=5.9e-6/U_component and background p_bg,
each E25 target determines a unique copying-component spectrum parameter q_req.
This script evaluates all common-constraint checks at that exact q_req (no
search over q that could overshoot the target).  Invalid structural cases are
flagged independently of the model.  Recomputed model grids at exact q_req are
cached in stage6_williams_exact_qgrid_compact.tsv.gz; set
S6_REBUILD_WILLIAMS=1 to recompute them.
"""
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
COLS = ['combo_idx','scenario','q','log10Nc','mu','T','beta','p_mean','T_err_base',
        'beta_err_base','coupling_err','pquad_err','solver_ok']
_BG = {}

def get_bg(mu, pb):
    key = (float(mu), round(float(pb), 15))
    if key not in _BG:
        _BG[key] = sl.mr.background_arrays(float(mu), float(pb))
    return _BG[key]

def compute_compact(tasks, outpath):
    rows = []
    with Pool(int(os.environ.get('S6_NPROC', '180'))) as pool:
        for i, part in enumerate(pool.imap_unordered(cq.work, tasks, chunksize=1)):
            rows.extend(part)
            if (i + 1) % 200 == 0:
                print('williams exact model tasks', i + 1, '/', len(tasks), flush=True)
    df = pd.DataFrame(rows)
    if 'solver_ok' not in df: df['solver_ok'] = False
    df[COLS].to_csv(outpath, sep='\t', index=False, float_format='%.15g', compression='gzip')
    return df

def eval_worker(args):
    ci, scen, specs, qrows = args
    # qrows dict qkey -> compact DataFrame rows
    acache = {}
    out = []
    mu = float(specs[0]['mu'])
    for spec in specs:
        qkey = spec['qkey']
        if qkey not in acache:
            d = qrows[qkey].sort_values('log10Nc')
            a = sl.dense_case_arrays(d.log10Nc.to_numpy(), d['T'].to_numpy(), d['beta'].to_numpy(),
                                     d['p_mean'].to_numpy(), d['T_err_base'].to_numpy(),
                                     d['beta_err_base'].to_numpy(), float(d['coupling_err'].iloc[0]), scale=1.0)
            acache[qkey] = a
        a = acache[qkey]
        supp = float(spec['supp']); pb = float(spec['pb']); fw = float(spec['fw'])
        emp_lo = float(spec['emp_lo']); emp_hi = float(spec['emp_hi'])
        Tb, Bb, Eb = get_bg(mu, pb); Tbg = supp * Tb
        # conservative
        mcons = sl.model_interval_conservative(a, Tbg, Bb, Eb)
        pmin = fw * a['p_min'] + (1.0 - fw) * pb; pmax = fw * a['p_max'] + (1.0 - fw) * pb
        gc_ok = bool(pmin >= emp_lo - sl.TOL and pmax <= emp_hi + sl.TOL)
        cons_ok = bool(mcons.get('feasible') and fw >= mcons['lo'] - sl.TOL and fw <= mcons['hi'] + sl.TOL and gc_ok)
        if cons_ok:
            cons_reason = 'ok'
        elif not mcons.get('feasible'):
            cons_reason = 'exact_q_model_plateau_beta_interval_empty'
        elif not (fw >= mcons['lo'] - sl.TOL and fw <= mcons['hi'] + sl.TOL):
            cons_reason = 'williams_f_outside_model_interval_at_exact_q'
        elif not gc_ok:
            cons_reason = 'williams_f_outside_empirical_gc_at_exact_q'
        else:
            cons_reason = 'unknown_conservative_failure'
        # nominal
        mnom = sl.model_interval_nominal(a, Tbg, Bb)
        nom_ok = bool(mnom.get('feasible') and fw >= mnom['lo'] - sl.TOL and fw <= mnom['hi'] + sl.TOL and gc_ok)
        if nom_ok:
            nom_reason = 'ok'
        elif not mnom.get('feasible'):
            nom_reason = 'exact_q_model_plateau_beta_interval_empty'
        elif not (fw >= mnom['lo'] - sl.TOL and fw <= mnom['hi'] + sl.TOL):
            nom_reason = 'williams_f_outside_nominal_model_interval_at_exact_q'
        elif not gc_ok:
            nom_reason = 'williams_f_outside_empirical_gc_at_exact_q'
        else:
            nom_reason = 'unknown_nominal_failure'
        # full-envelope optimistic (includes empirical GC)
        opt = sl.full_envelope_interval(a, Tb, Bb, pb, supp, a['p_min'], a['p_max'], emp_lo, emp_hi)
        opt_ok = bool(opt.get('feasible') and fw >= opt['lo'] - sl.TOL and fw <= opt['hi'] + sl.TOL)
        opt_reason = 'ok' if opt_ok else ('full_envelope_interval_empty' if not opt.get('feasible') else 'williams_f_outside_full_envelope_interval')
        # central diagnostics
        Tagg = fw * a['Tcentral'] + (1.0 - fw) * Tbg
        Bagg = (fw * a['Tcentral'] * a['Bcentral'] + (1.0 - fw) * Tbg * Bb) / Tagg
        out.append(dict(row_idx=int(spec['row_idx']), target=spec['target'], q_req=float(spec['q_req']),
                        fw=float(fw), cons_feasible=cons_ok, cons_reason=cons_reason,
                        nom_feasible=nom_ok, nom_reason=nom_reason,
                        opt_feasible=opt_ok, opt_reason=opt_reason,
                        central_max_T=float(np.max(Tagg)), central_max_abs_beta=float(np.max(np.abs(Bagg))),
                        gc_agg_min=float(pmin), gc_agg_max=float(pmax)))
    return out

def build_specs(s5, s2):
    xvals = sorted(s2.log10Nc.unique().tolist())
    base_records = []; specs_by_case = {}; needed_keys = set()
    for r in s5.itertuples(index=False):
        mu = float(r.mu); U = float(r.U); pb = float(r.p_bg); supp = float(r.background_suppression_scale)
        fw = sl.WILLIAMS_RATE / U if U > 0 else np.nan
        for t in TARGETS:
            target = TARGET_VALS[t]
            qreq = sl.q_required(fw, pb, target) if (np.isfinite(fw) and fw > 0) else np.nan
            struct = ''
            if not (np.isfinite(fw) and 0.0 <= fw <= 1.0):
                struct = 'excluded_structural_williams_f_outside_unit_interval'
            else:
                val = sl.mu_aggregate(mu, fw, pb)
                if not (sl.E05_LO - sl.TOL <= val <= sl.E05_HI + sl.TOL):
                    struct = 'excluded_structural_williams_e05_mu_aggregate_out_of_range'
                elif not np.isfinite(qreq) or qreq > 1.0 + sl.TOL:
                    struct = 'excluded_structural_williams_target_above_q1_share'
                elif qreq < 2.0/3.0 - sl.TOL:
                    struct = 'excluded_structural_williams_q_below_symmetry'
            base_records.append(dict(row_idx=int(r.row_idx), target=t, fw=float(fw),
                                     q_req=float(qreq) if np.isfinite(qreq) else np.nan, struct_status=struct))
            if struct == '':
                qkey = round(float(qreq), 12)
                key = (int(r.combo_idx), str(r.scenario), qkey)
                if key not in needed_keys:
                    needed_keys.add(key)
                    d = s2[(s2.combo_idx == r.combo_idx) & (s2.scenario == r.scenario)].iloc[0]
                    specs_by_case.setdefault((int(r.combo_idx), str(r.scenario)), {
                        'params': (str(d.kind), float(d.delta), float(d['mu']), float(d.U), float(d.g),
                                   float(d.factor), float(d.lambda_rate), float(d.lambda_unc_rel), float(d.root_quad_err)),
                        'qkeys': set(), 'rows': []})['qkeys'].add(qkey)
                specs_by_case[(int(r.combo_idx), str(r.scenario))]['rows'].append(dict(
                    row_idx=int(r.row_idx), target=t, qkey=qkey, q_req=float(qreq), fw=float(fw),
                    supp=supp, pb=pb, emp_lo=float(r.envelope_low), emp_hi=float(r.envelope_high), mu=mu))
    return base_records, specs_by_case, xvals

def evaluate_cached(qg, base_records, specs_by_case):
    tasks = []
    for key, info in specs_by_case.items():
        ci, scen = key
        sub = qg[(qg.combo_idx == ci) & (qg.scenario == scen)]
        qrows = {}
        for qkey in info['qkeys']:
            d = sub[(sub.q - qkey).abs() < 1e-9].sort_values('log10Nc')
            if len(d) != 45:
                raise RuntimeError(f'missing exact q rows {key} {qkey} n={len(d)}')
            qrows[qkey] = d
        tasks.append((ci, scen, info['rows'], qrows))
    evalouts = []
    with Pool(min(160, int(os.environ.get('S6_NPROC', '160')))) as pool:
        for i, part in enumerate(pool.imap_unordered(eval_worker, tasks, chunksize=1)):
            evalouts.extend(part)
            if (i + 1) % 100 == 0:
                print('williams eval cases', i + 1, '/', len(tasks), flush=True)
    ev = pd.DataFrame(evalouts)
    base = pd.DataFrame(base_records)
    out = base.merge(ev, on=['row_idx','target','q_req','fw'], how='left')
    cand = out.struct_status == ''
    if cand.any() and out.loc[cand, 'cons_feasible'].isna().any():
        raise RuntimeError('missing williams evaluation rows')
    for c in ['cons_feasible','nom_feasible','opt_feasible']:
        out[c] = out[c].fillna(False).astype(bool)
    for c in ['cons_reason','nom_reason','opt_reason']:
        out[c] = out[c].fillna('')
    return out

def main():
    t0 = time.time()
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    s2 = pd.read_csv(os.path.join(S2, 'stage2_stationary.tsv'), sep='\t')
    base_records, specs_by_case, xvals = build_specs(s5, s2)
    compact_path = os.path.join(HERE, 'stage6_williams_exact_qgrid_compact.tsv.gz')
    rebuild = os.environ.get('S6_REBUILD_WILLIAMS', '0') == '1'
    if rebuild or not os.path.exists(compact_path):
        tasks = []
        for key, info in specs_by_case.items():
            ci, scen = key; kind, delta, mu, U, g, factor, lam, rel, rqe = info['params']
            for qkey in sorted(info['qkeys']):
                qval = next(x['q_req'] for x in info['rows'] if x['qkey'] == qkey)
                tasks.append((0, ci, scen, kind, delta, mu, U, g, factor, lam, rel, rqe, float(qval), xvals))
        print('computing williams exact q grid: tasks', len(tasks), flush=True)
        compute_compact(tasks, compact_path)
    qg = pd.read_csv(compact_path, sep='\t')
    cscale = float(os.environ.get('S6_COUPLING_SCALE', '1'))
    if cscale != 1.0:
        qg['coupling_err'] = qg['coupling_err'] * cscale
    out = evaluate_cached(qg, base_records, specs_by_case)
    suffix = os.environ.get('S6_WILLIAMS_SUFFIX', '')
    out.to_csv(os.path.join(HERE, f'stage6_williams_exact_results{suffix}.tsv'), sep='\t', index=False, float_format='%.15g')
    summary = dict(rows=int(len(out)), candidate_rows=int((out.struct_status=='').sum()),
                   conservative_witnesses=int(out.cons_feasible.sum()),
                   nominal_witnesses=int(out.nom_feasible.sum()),
                   optimistic_witnesses=int(out.opt_feasible.sum()),
                   structural_exclusions=out.loc[out.struct_status != '', 'struct_status'].value_counts().to_dict(),
                   coupling_scale=cscale)
    with open(os.path.join(HERE, f'stage6_williams_exact_summary{suffix}.json'), 'w') as fh:
        json.dump(summary, fh, indent=2); fh.write('\n')
    print(json.dumps(summary, indent=2))

if __name__ == '__main__':
    main()
