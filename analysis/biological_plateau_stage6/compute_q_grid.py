#!/usr/bin/env python3
"""Parallel recomputation of the nested q-extension equilibrium, slope and error grid.

For every Stage 2 (combo, scenario) case and each q in Q_GRID, recompute the
generalized stationary dynamics on the 45-node Stage 2 census grid.  Beta uses
the same exact finite-difference convention as Stage 2 at permanent and low-Nc
switching points and the T-spline derivative convention at high-Nc switching
points.  Numerical error components are recomputed rather than copied from the
symmetric stored table.
"""
from __future__ import annotations
import os, sys, math, time, json
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import model_q as mq
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')

Q_GRID = [2.0 / 3.0, 0.70, 0.74, 0.78, 0.80, 0.82, 0.84, 0.86, 0.88,
          0.90, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.0]
H1 = 1.0e-3
H2 = 5.0e-4


def work(args):
    case_id, ci, scen, kind, delta, mu, U, g, factor, lam, lam_rel, lam_quad_err, q, xvals = args
    rows = []
    Ncs = [10.0 ** x for x in xvals]
    try:
        core = []
        for x, Nc in zip(xvals, Ncs):
            r = mq.stationary_point(Nc, mu, U, delta, g, lam, q, full=True,
                                    root_rel=lam_rel, root_quad_err=lam_quad_err)
            core.append(r)
        Tarr = np.array([r['T'] for r in core], float)
        logN = np.array(xvals, float) * math.log(10.0)
        splT = CubicSpline(logN, Tarr, bc_type='not-a-knot')
        beta = np.zeros(len(xvals)); betastep = np.zeros(len(xvals))
        interpb_pt = np.zeros(len(xvals)); exactflag = np.zeros(len(xvals), bool)
        for i, (x, Nc, r) in enumerate(zip(xvals, Ncs, core)):
            is_exact = (str(kind) == 'permanent') or (str(kind) == 'switching' and x <= mq.LOW_X + 1e-12)
            if is_exact:
                Tp1 = mq.stationary_T_only(Nc * math.exp(H1), mu, U, delta, g, lam, q)
                Tm1 = mq.stationary_T_only(Nc * math.exp(-H1), mu, U, delta, g, lam, q)
                Tp2 = mq.stationary_T_only(Nc * math.exp(H2), mu, U, delta, g, lam, q)
                Tm2 = mq.stationary_T_only(Nc * math.exp(-H2), mu, U, delta, g, lam, q)
                b1 = ((Tp1 - Tm1) / (2.0 * H1)) / r['T']
                b2 = ((Tp2 - Tm2) / (2.0 * H2)) / r['T']
                beta[i] = b1; betastep[i] = abs(b1 - b2) + 1e-12
                exactflag[i] = True; interpb_pt[i] = 0.0
            else:
                bs = float(splT(logN[i], 1) / r['T'])
                win = min(5, len(xvals))
                start = max(0, min(len(xvals) - win, i - win // 2))
                idx = np.arange(start, start + win)
                xc = np.array(xvals, float)[idx] - x
                coef = np.polyfit(xc, Tarr[idx], min(4, win - 1))
                bl = float(coef[-2] / math.log(10.0) / r['T'])
                beta[i] = bs; interpb_pt[i] = abs(bs - bl); betastep[i] = 0.0
        # beta uncertainty envelope exactly following Stage 2 summarize_case at scale=0
        coupling = mq.E_COUPLING
        T_err_base = np.array([r['T_err_base'] for r in core], float)
        root_err = np.array([r['root_err'] for r in core], float)
        interp_b_const = mq.E_INTERP_BETA_EXACT if str(kind) in ('permanent', 'ws_only') else mq.E_INTERP_BETA
        be_base = np.zeros(len(xvals))
        for i in range(len(xvals)):
            slopes = []
            if i > 0:
                slopes.append(abs((T_err_base[i] - T_err_base[i - 1]) / (logN[i] - logN[i - 1])))
            if i + 1 < len(xvals):
                slopes.append(abs((T_err_base[i + 1] - T_err_base[i]) / (logN[i + 1] - logN[i])))
            e_trunc_d = max(slopes) if slopes else 0.0
            e_root_d = root_err[i] / max(Tarr[i], 1e-12)
            extra_beta_interp = 1.0e-3 if (str(kind) == 'switching' and abs(float(q) - 2.0/3.0) > 1e-12) else 0.0
            extra_beta_quad = 1.0e-4 if (float(q) > 0.0 and abs(float(q) - 2.0/3.0) > 1e-12) else 0.0
            be_base[i] = ((e_trunc_d + e_root_d) / max(Tarr[i], 1e-12)
                          + interpb_pt[i] + betastep[i] + interp_b_const + extra_beta_interp + extra_beta_quad)
        for i, (x, Nc, r) in enumerate(zip(xvals, Ncs, core)):
            rows.append(dict(
                case_id=case_id, combo_idx=ci, scenario=scen, kind=kind, delta=delta, mu=mu, U=U,
                g=g, factor=factor, lambda_rate=lam, lambda_unc_rel=lam_rel, root_quad_err=lam_quad_err,
                q=q, log10Nc=x, Nc=Nc,
                T=r['T'], beta=beta[i], beta_exact_flag=bool(exactflag[i]),
                p_mean=r['p_mean'], p_min=r['p_min'], p_max=r['p_max'],
                H=r['H'], QW=r['QW'], QS=r['QS'], beta_class=r['beta_class'],
                pquad_err=r['pquad_err'], H_quad_err=r['H_quad_err'], QW_quad_err=r['QW_quad_err'], qs_quad_err=r.get('qs_quad_err',0.0),
                trunc_err=r['trunc_err'], root_err=r['root_err'],
                dT_dloglambda=r['dT_dloglambda'], interp_T=r['interp_T'],
                coupling_err=coupling, T_err_base=T_err_base[i],
                T_err=T_err_base[i] + coupling,
                beta_step_err=betastep[i], interp_beta_err=interpb_pt[i],
                beta_err_base=be_base[i], beta_err=be_base[i] + mq.E_COUPLING_SLOPE_DEX / math.log(10.0),
                solver_ok=True, error=''))
    except Exception as e:
        for x in xvals:
            rows.append(dict(case_id=case_id, combo_idx=ci, scenario=scen, kind=kind, delta=delta, mu=mu, U=U,
                             g=g, factor=factor, lambda_rate=lam, lambda_unc_rel=lam_rel,
                             root_quad_err=lam_quad_err, q=q, log10Nc=x, Nc=10.0 ** x,
                             T=np.nan, beta=np.nan, solver_ok=False, error=repr(e)))
    return rows


def main():
    st = pd.read_csv(os.path.join(S2, 'stage2_stationary.tsv'), sep='\t')
    cases = []; cid = 0
    for (ci, scen), d in st.groupby(['combo_idx', 'scenario'], sort=True):
        r = d.iloc[0]
        cases.append((cid, int(ci), str(scen), str(r.kind), float(r.delta), float(r.mu), float(r.U),
                      float(r.g), float(r.factor), float(r.lambda_rate), float(r.lambda_unc_rel),
                      float(r.root_quad_err)))
        cid += 1
    xvals = sorted(st.log10Nc.unique().tolist())
    tasks = [(cid, ci, scen, kind, delta, mu, U, g, factor, lam, rel, rqe, q, xvals)
             for (cid, ci, scen, kind, delta, mu, U, g, factor, lam, rel, rqe) in cases for q in Q_GRID]
    t0 = time.time(); rows = []
    nproc = int(os.environ.get('S6_NPROC', '200'))
    with Pool(nproc) as pool:
        for i, part in enumerate(pool.imap_unordered(work, tasks, chunksize=1)):
            rows.extend(part)
            if (i + 1) % 200 == 0:
                print('done tasks', i + 1, '/', len(tasks), round(time.time() - t0, 1), flush=True)
    df = pd.DataFrame(rows).sort_values(['case_id', 'q', 'log10Nc']).reset_index(drop=True)
    out = os.path.join(HERE, 'stage6_q_grid.tsv')
    df.to_csv(out, sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'rows': len(df), 'tasks': len(tasks), 'cases': len(cases),
                      'q_values': len(Q_GRID), 'solver_failures': int((~df.solver_ok).sum()),
                      'seconds': round(time.time() - t0, 1)}))


if __name__ == '__main__':
    main()
