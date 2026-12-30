#!/usr/bin/env python3
"""Automated validation and regression checks for Stage 6."""
from __future__ import annotations
import os, sys, json, math, hashlib
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import model_q as mq
import stage6_lib as sl
import spectrum_bounds as sbm
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
BENCH = 0.9853552148008142
checks = []

def add(name, ok, detail=''):
    checks.append(dict(check=name, passed=bool(ok), detail=str(detail)))
    if not ok:
        print('FAIL', name, detail, flush=True)

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''): h.update(chunk)
    return h.hexdigest()

def main():
    # ---- source manifest / historical preservation ----
    man = json.load(open(os.path.join(HERE, 'stage6_source_manifest.json')))
    add('source_manifest_nonempty', len(man['source_files']) >= 15, f"{len(man['source_files'])} files")
    ok_hash = True; bad = []
    for rel, ent in man['source_files'].items():
        p = os.path.join(REPO, rel)
        if (not os.path.isfile(p)) or sha(p) != ent['sha256']:
            ok_hash = False; bad.append(rel)
    add('source_manifest_sha256_preserved', ok_hash, f"bad={bad}")
    s2 = pd.read_csv(os.path.join(S2, 'stage2_stationary.tsv'), sep='\t')
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')
    s5['row_idx'] = np.arange(len(s5), dtype=int)
    add('historical_stage2_rows_preserved', len(s2) == 27360,
        f"rows={len(s2)} combos={s2.combo_idx.nunique()}")
    add('historical_stage5_rows_preserved', len(s5) == 53504, f"rows={len(s5)}")
    js5 = json.load(open(os.path.join(S5, 'stage5_joint_summary.json')))
    fj5 = json.load(open(os.path.join(S5, 'stage5_focal_boundary_tests.json')))
    add('historical_focal_limitations_preserved',
        fj5.get('focal_annotation_inferred') is False and fj5.get('focal_composition_inferred_from_aggregate') is False,
        'Stage 5 focal non-inference retained')
    add('historical_unmatched_residual_retained',
        'unmatched_residual_limitation' in js5,
        str(js5.get('unmatched_residual_limitation'))[:120])

    # ---- spectrum bounds analytical/numeric ----
    sb = json.load(open(os.path.join(HERE, 'stage6_spectrum_bounds.json')))
    nv = sb['numeric_verification']
    add('spectrum_bounds_numeric_min_error', nv['max_abs_error_min_bound'] < 1e-14, nv['max_abs_error_min_bound'])
    add('spectrum_bounds_numeric_max_error', nv['max_abs_error_max_bound'] < 1e-14, nv['max_abs_error_max_bound'])
    add('symmetric_sharp_ceiling_two_thirds',
        sb['background_formulas']['symmetric_q_two_thirds_bounds'] == '[0, 2/3]', 'derived [0,2/3]')
    tgts = {r['target']: r for r in sb['targets']}
    add('E25_raw_exceeds_symmetric_ceiling', tgts['E25_all_substitutions']['exceeds_symmetric_max'] is True,
        tgts['E25_all_substitutions']['exceedance_above_symmetric_max'])
    add('E25_exclCpG_exceeds_symmetric_ceiling', tgts['E25_excluding_CpG_to_TpG']['exceeds_symmetric_max'] is True,
        tgts['E25_excluding_CpG_to_TpG']['exceedance_above_symmetric_max'])
    # direct identities
    pgrid = np.linspace(0, 1, 101)
    add('mixture_identity_endpoint_p0', abs(sl.mixture_share(0.8, 0.0, 0.9) - 0.9 * 3 * 0.8 / 2.8) < 1e-14, sl.mixture_share(0.8, 0.0, 0.9))
    add('mixture_identity_midpoint_p05', abs(sl.mixture_share(0.8, 0.5, 2/3) - 2/3) < 1e-14, sl.mixture_share(0.8, 0.5, 2/3))
    # monotonicity in t=(2p-1)^2
    q = 0.93; f = 0.7; pv = np.linspace(0.5, 1.0, 200)
    vals = sbm.share_mixture(f, pv, q)
    add('share_decreasing_in_t_away_from_half', bool(np.all(np.diff(vals) <= 1e-14)), float(np.max(np.diff(vals))))
    add('share_monotone_in_q', bool(np.all(np.diff(sbm.share_mixture(f, 0.2, np.linspace(q, 1.0, 50))) > 0)), 'positive')

    # ---- q-grid structure and symmetric recovery ----
    qg = sl.read_qgrid()
    add('q_grid_no_solver_failures', bool(qg.solver_ok.all()), int((~qg.solver_ok).sum()))
    add('q_grid_finite_core', bool(np.isfinite(qg[['T','beta','p_mean','T_err_base','beta_err_base']].to_numpy()).all()), 'finite')
    q23 = qg[np.isclose(qg.q, 2.0/3.0, atol=1e-12)]
    add('q_grid_q2over3_rows', len(q23) == 27360, len(q23))
    s2r = s2.rename(columns={c: c + '_s2' for c in ['T','beta','p_mean','H','QW','QS','T_err_base','beta_err_base']})
    m = q23.merge(s2r, on=['combo_idx','scenario','log10Nc'], how='inner')
    add('q2over3_merge_rows', len(m) == 27360, len(m))
    dT = float(np.max(np.abs(m['T'] - m['T_s2'])))
    dB = float(np.max(np.abs(m['beta'] - m['beta_s2'])))
    dP = float(np.max(np.abs(m['p_mean'] - m['p_mean_s2'])))
    dEt = float(np.max(np.abs(m['T_err_base'] - m['T_err_base_s2'])))
    add('symmetric_recovery_T', dT < 1e-7, f"max_abs_T_diff={dT:.3e}")
    add('symmetric_recovery_beta', dB < 2e-5, f"max_abs_beta_diff={dB:.3e}")
    add('symmetric_recovery_p_mean', dP < 1e-10, f"max_abs_p_diff={dP:.3e}")
    add('symmetric_recovery_T_err_base', dEt < 1e-7, f"max_abs_T_err_diff={dEt:.3e}")

    # ---- exact historical baseline aggregate GC recomputation ----
    bg_cache = {}
    feas = []
    for (ci, scen), g in q23.groupby(['combo_idx', 'scenario'], sort=True):
        g = g.sort_values('log10Nc'); r = g.iloc[0]; mu = float(r['mu'])
        a = sl.dense_case_arrays(g.log10Nc.to_numpy(), g['T'].to_numpy(), g.beta.to_numpy(),
                                 g.p_mean.to_numpy(), g.T_err_base.to_numpy(), g.beta_err_base.to_numpy(),
                                 float(g.coupling_err.iloc[0]), scale=1.0)
        key = (mu, 0.0)
        if key not in bg_cache: bg_cache[key] = sl.mr.background_arrays(mu, 0.0)
        Tb, Bb, Eb = bg_cache[key]
        mi = sl.model_interval_conservative(a, Tb, Bb, Eb)
        if mi['feasible']:
            pmx = a['p_max']
            gc = min(mi['lo'] * pmx, mi['hi'] * pmx)
            feas.append(float(gc))
    min_gc = min(feas) if feas else np.nan
    add('baseline_343_model_feasible_cases', len(feas) == 343, len(feas))
    add('baseline_GC_recomputed_exact', abs(min_gc - BENCH) < 1e-10,
        f"recomputed={min_gc:.16g} BENCH={BENCH:.16g} diff={min_gc-BENCH:.3e}")

    # ---- E04/Williams Stage 5 screen reproduction ----
    scan = pd.read_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t')
    add('scan_rows', len(scan) == 53504, len(scan))
    add('q2over3_model_feasible_count', int(scan.base_cons_model_feasible.sum()) == 37424, int(scan.base_cons_model_feasible.sum()))
    add('q2over3_empirical_containment_count', int(scan.base_cons_cont_ok.sum()) == 10344, int(scan.base_cons_cont_ok.sum()))
    e = scan[scan.base_cons_common_noe05_exists == True]
    below = int(e.base_mu_agg_below_E05_lower.sum())
    comp = e[e.base_mu_agg_below_E05_lower == False]
    add('E04_screen_309_reproduced', len(e) == 309, len(e))
    add('E04_E05_exceptions_42_reproduced', below == 42, below)
    add('E04_E05_compatible_267_reproduced', len(comp) == 267, len(comp))
    mixlo = float(comp.base_gc_mix_lo.min()); mixhi = float(comp.base_gc_mix_hi.max())
    add('E04_spectrum_prediction_57.14_reproduced', abs(mixlo - 0.571428571428571) < 1e-12, mixlo)
    add('E04_spectrum_prediction_59.55_reproduced', abs(mixhi - 0.595541195044575) < 1e-12, mixhi)
    add('Williams_accommodated_3188_reproduced', int(scan.base_williams_acc.sum()) == 3188, int(scan.base_williams_acc.sum()))
    add('Williams_below_E05_339_reproduced',
        int(scan[scan.base_williams_acc == True].base_williams_mu_below.sum()) == 339,
        int(scan[scan.base_williams_acc == True].base_williams_mu_below.sum()))

    # ---- dense grid / endpoint boundary tests ----
    add('dense_grid_4002_points', len(sl.XD) == 4002, len(sl.XD))
    add('empirical_census_mask_969', int(sl.EMP_MASK.sum()) == 969, int(sl.EMP_MASK.sum()))
    add('exact_endpoint_in_dense_grid', bool(np.any(sl.XD == sl.mr.LOG10_EMP_MAX)), sl.mr.LOG10_EMP_MAX)
    g0 = q23.groupby(['combo_idx','scenario']).get_group((int(s5.combo_idx.iloc[0]), str(s5.scenario.iloc[0]))).sort_values('log10Nc')
    a0 = sl.dense_case_arrays(g0.log10Nc.to_numpy(), g0['T'].to_numpy(), g0.beta.to_numpy(),
                              g0.p_mean.to_numpy(), g0.T_err_base.to_numpy(), g0.beta_err_base.to_numpy(),
                              float(g0.coupling_err.iloc[0]), scale=1.0)
    add('dense_case_arrays_4002', len(a0['Tlo']) == 4002 and bool(np.isfinite(a0['Tcentral']).all()), len(a0['Tlo']))

    # ---- solver numerical cross-checks ----
    s2case = s2[(s2.combo_idx == 45) & (s2.scenario == 'sw_g0.05_full')].iloc[0]
    solver_checks = []
    # low-beta factored vs spectral
    for Nc, qv, specN in [(1e8, 2/3, 160), (10**9.5, 0.99, 160), (1e11, 1.0, 400), (10**9.5, 0.9, 160)]:
        M = 0.2 * Nc; p, w, _ = mq.p_quad_q(Nc, s2case['mu'], s2case.U, s2case.delta, qv, 4, 4)
        pp = p[0]; b = M * s2case['mu'] * (2 * pp * (1 - qv) + qv * (1 - pp)); ce = b / (2 * M)
        ggg = s2case.g * pp * pp; lle = s2case.lambda_rate * pp
        qf = mq.switching_Q_fvm_factored(Nc, s2case.U, ce, ggg, lle, Nseg=2048)
        qs = mq.switching_Q_spectral(Nc, s2case.U, ce, ggg, lle, N=specN)
        solver_checks.append((float(abs(qf - qs)), Nc, qv, 'factored_vs_spectral'))
    # high-beta FVM N16k vs N32k/65k sampled
    for Nc, qv in [(1e10, 2/3), (1e13, 1.0)]:
        M = 0.2 * Nc; p, w, _ = mq.p_quad_q(Nc, s2case['mu'], s2case.U, s2case.delta, qv, 4, 4)
        pp = p[0]; b = M * s2case['mu'] * (2 * pp * (1 - qv) + qv * (1 - pp)); ce = b / (2 * M)
        ggg = s2case.g * pp * pp; lle = s2case.lambda_rate * pp
        q16 = mq.switching_Q_fvm_banded(Nc, s2case.U, ce, ggg, lle, Nseg=16384)
        q65 = mq.switching_Q_fvm_banded(Nc, s2case.U, ce, ggg, lle, Nseg=65536)
        solver_checks.append((float(abs(q16 - q65)), Nc, qv, 'banded16k_vs_65k'))
    mx = max(x[0] for x in solver_checks)
    add('solver_crosscheck_max_diff', mx < 2e-6,
        f"max={mx:.6e}; n={len(solver_checks)}; methods=" +
        ','.join(sorted(set(x[3] for x in solver_checks))))

    # p-quadrature convergence check H/QW errors stored
    add('recomputed_pquad_error_nonnegative', bool((qg.pquad_err >= 0).all() and np.isfinite(qg.pquad_err).all()), 'ok')
    # QS quadrature order check on a representative generalized point
    Nc = 1e10; qv = 0.94; M = 0.2 * Nc
    def QS_at(n):
        p, w, _ = mq.p_quad_q(Nc, s2case['mu'], s2case.U, s2case.delta, qv, n_low=n, n_high=max(4, n//2))
        bs = M * s2case['mu'] * (2 * p * (1 - qv) + qv * (1 - p)); out = 0.0
        for pp, ww, b in zip(p, w, bs):
            if b <= 0: Q = 0.0
            else: Q = mq.switching_Q(Nc, s2case.U, b / (2 * M), s2case.g * pp * pp, s2case.lambda_rate * pp)
            out += ww * pp * pp * Q
        return out
    qs4 = QS_at(4); qs8 = QS_at(8)
    add('QS_class_quadrature_convergence', abs(qs4 - qs8) < 1e-6, f"|QS4-QS8|={abs(qs4-qs8):.3e}")

    # ---- classification consistency ----
    long = pd.read_csv(os.path.join(HERE, 'stage6_feasibility_classifications.tsv'), sep='\t')
    add('classification_rows_2targets', len(long) == 107008, len(long))
    tvals = {'E25_all_substitutions': 520763.0/618192.0, 'E25_excluding_CpG_to_TpG': 407157.0/504586.0}
    all_ok = True; badw = []
    for pref in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt']:
        for t, tv in tvals.items():
            col = f'{pref}_{t}_min_q_refined'
            st = f'{pref}_{t}_status'
            sub = long[long.target == t]
            for idx, r in sub[sub[col].notna()].iterrows():
                q = float(r[col]); f = float(r[f'{pref}_{t}_witness_f'])
                if not (2/3 - 1e-12 <= q <= 1.0 + 1e-12 and -1e-12 <= f <= 1 + 1e-12):
                    all_ok = False; badw.append((idx, pref, q, f))
    add('all_refined_witnesses_in_bounds', all_ok, f"bad={badw[:5]}")
    bad_excl = 0
    for p in ['e04_cons','will_cons']:
        for t in tvals:
            m_ex = long[f'{p}_{t}_status'].str.startswith('excluded')
            bad_excl += int((m_ex & long[f'{p}_{t}_min_q_refined'].notna()).sum())
    add('no_witness_classified_excluded', bad_excl == 0, f"bad={bad_excl}")
    add('ordinary_and_representative_no_witness',
        bool((long[(long.background_suppression_scale == 1.0) | (long.envelope == 'representative')][
            [f'{p}_{t}_min_q_refined' for p in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt'] for t in tvals]].notna().sum().sum()) == 0),
        'zero')
    dc = json.load(open(os.path.join(HERE, 'stage6_direct_witness_checks.json')))
    add('direct_recomputed_boundary_witnesses', bool(dc.get('all_direct_feasible')) and dc.get('n_checks', 0) >= 10 and
        dc.get('max_direct_max_T', 9) <= 0.01643 + 1e-12 and dc.get('max_direct_max_abs_beta', 9) <= 0.1 + 1e-12,
        f"n={dc.get('n_checks')} maxT={dc.get('max_direct_max_T')} maxB={dc.get('max_direct_max_abs_beta')}")

    # target monotonic direction
    add('target_order_raw_above_excl', tvals['E25_all_substitutions'] > tvals['E25_excluding_CpG_to_TpG'],
        f"{tvals['E25_all_substitutions']:.6f} > {tvals['E25_excluding_CpG_to_TpG']:.6f}")

    n_pass = sum(c['passed'] for c in checks)
    out = pd.DataFrame(checks)
    out.to_csv(os.path.join(HERE, 'stage6_validation.tsv'), sep='\t', index=False)
    with open(os.path.join(HERE, 'stage6_validation.json'), 'w') as fh:
        json.dump(dict(n_checks=len(checks), n_passed=n_pass, all_validations_passed=bool(n_pass == len(checks)),
                       checks=checks), fh, indent=2); fh.write('\n')
    print(json.dumps(dict(n_checks=len(checks), n_passed=n_pass, all_validations_passed=bool(n_pass == len(checks))), indent=2))

if __name__ == '__main__':
    main()
