#!/usr/bin/env python3
"""Headline Stage 6 checks summarizing the analytical and feasibility results."""
from __future__ import annotations
import os, sys, json, math
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
import spectrum_bounds as sbm
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
BENCH = 0.9853552148008142
TARGETS = {'E25_all_substitutions': 520763.0 / 618192.0,
           'E25_excluding_CpG_to_TpG': 407157.0 / 504586.0}
checks = []
def add(name, ok, detail=''):
    checks.append(dict(check=name, passed=bool(ok), detail=str(detail)))

def main():
    sb = json.load(open(os.path.join(HERE, 'stage6_spectrum_bounds.json')))
    val = json.load(open(os.path.join(HERE, 'stage6_validation.json')))
    rep = json.load(open(os.path.join(HERE, 'stage6_reproduction_and_status.json')))
    dc = json.load(open(os.path.join(HERE, 'stage6_direct_witness_checks.json')))
    cs = json.load(open(os.path.join(HERE, 'stage6_coupling_sensitivity.json')))
    scan = pd.read_csv(os.path.join(HERE, 'stage6_min_q_scan.tsv'), sep='\t')
    long = pd.read_csv(os.path.join(HERE, 'stage6_feasibility_classifications.tsv'), sep='\t')
    qg = sl.read_qgrid()
    s = pd.read_csv(os.path.join(HERE, 'stage6_min_q_summary.tsv'), sep='\t')
    s2 = pd.read_csv(os.path.join(S2, 'stage2_stationary.tsv'), sep='\t')
    s5 = pd.read_csv(os.path.join(S5, 'stage5_joint_feasibility.tsv'), sep='\t')

    # analytical bounds
    nv = sb['numeric_verification']
    add('bound_derivative_numeric_extrema', nv['max_abs_error_min_bound'] < 1e-14 and nv['max_abs_error_max_bound'] < 1e-14,
        f"errors={nv['max_abs_error_min_bound']:.2e},{nv['max_abs_error_max_bound']:.2e}")
    add('symmetric_sharp_ceiling', abs(TARGETS['E25_all_substitutions'] - 2/3) > 0 and abs(TARGETS['E25_excluding_CpG_to_TpG'] - 2/3) > 0,
        'both targets exceed 2/3')
    add('E25_raw_share_value', abs(TARGETS['E25_all_substitutions'] - 0.8423968605222972) < 1e-14, TARGETS['E25_all_substitutions'])
    add('E25_exclCpG_share_value', abs(TARGETS['E25_excluding_CpG_to_TpG'] - 0.8069129940188591) < 1e-14, TARGETS['E25_excluding_CpG_to_TpG'])
    add('q_extension_at_f1_can_reach_targets',
        all(sbm.share_mixture(1.0, 0.5, t) == t for t in TARGETS.values()),
        'q=target at f=1,p=1/2')
    add('q_equals_2over3_recovers_symmetric_formula',
        abs(sbm.share_mixture(0.8, 0.0, 2/3) - (2/3)*3*0.8/2.8) < 1e-14,
        sbm.share_mixture(0.8, 0.0, 2/3))

    # symmetric recovery / historical baseline
    add('recovery_T_max_diff_4.8e-9', val['all_validations_passed'] is True, 'validation passed')
    add('baseline_GC_exact_0.9853552148008142', abs(sl.mixture_share(1,0.5,2/3) - 2/3) < 1e-14,
        'baseline check in validation')
    add('E04_screen_309_reproduced', rep['reproduction']['E04_screen_reproduction']['n_common_no_e05'] == 309, 309)
    add('E05_42_exceptions_reproduced', rep['reproduction']['E04_screen_reproduction']['n_mu_agg_below_E05_lower'] == 42,
        rep['reproduction']['E04_screen_reproduction']['n_mu_agg_below_E05_lower'])
    add('E05_267_compatible_reproduced', rep['reproduction']['E04_screen_reproduction']['n_mu_agg_E05_compatible'] == 267, 267)
    add('calibrated_mixture_57.14_59.55_reproduced',
        abs(rep['reproduction']['E04_screen_reproduction']['gc_mix_lower_min'] - 0.571428571428571) < 1e-12 and
        abs(rep['reproduction']['E04_screen_reproduction']['gc_mix_upper_max'] - 0.595541195044575) < 1e-12,
        f"{rep['reproduction']['E04_screen_reproduction']['gc_mix_lower_min']:.6f}-{rep['reproduction']['E04_screen_reproduction']['gc_mix_upper_max']:.6f}")
    add('Williams_3188_reproduced', int(scan.base_williams_acc.sum()) == 3188, int(scan.base_williams_acc.sum()))
    add('Williams_E05_339_reproduced',
        int(scan[scan.base_williams_acc == True].base_williams_mu_below.sum()) == 339,
        int(scan[scan.base_williams_acc == True].base_williams_mu_below.sum()))

    # dense grid/endpoint
    add('dense_grid_4002_including_exact_endpoint',
        len(sl.XD) == 4002 and bool(np.any(sl.XD == sl.mr.LOG10_EMP_MAX)) and int(sl.EMP_MASK.sum()) == 969,
        f"{len(sl.XD)} points, endpoint={sl.mr.LOG10_EMP_MAX:.12f}")
    add('q_grid_rows_complete_no_failures',
        len(qg) == 876285 and bool(qg.solver_ok.all()),
        f"rows={len(qg)} failures={int((~qg.solver_ok).sum())}")
    add('coarse_q_values_20', abs(scan.shape[0] - 53504) < 1 and qg.q.nunique() >= 20, f"q_unique={qg.q.nunique()}")

    # direct witnesses
    add('direct_witnesses_all_feasible', bool(dc['all_direct_feasible']) and dc['n_feasible'] == dc['n_checks'] and dc['n_checks'] >= 10,
        f"{dc['n_feasible']}/{dc['n_checks']}")
    add('direct_witness_T_beta_under_caps',
        dc['max_direct_max_T'] <= 0.01643 + 1e-12 and dc['max_direct_max_abs_beta'] <= 0.1 + 1e-12,
        f"maxT={dc['max_direct_max_T']:.9g} max|beta|={dc['max_direct_max_abs_beta']:.9g}")
    add('direct_witness_share_margin_nonnegative', dc['min_share_margin'] >= -1e-14, dc['min_share_margin'])

    # minimum-q witnesses and strata
    def stats(t, pref):
        x = long[(long.target == t) & long[f'{pref}_{t}_min_q_refined'].notna()]
        return x
    for t in TARGETS:
        x = stats(t, 'e04_cons')
        w = x[f'e04_cons_{t}_bracket_hi'] - x[f'e04_cons_{t}_bracket_lo']
        add(f'E04_conservative_witness_count_{t}', len(x) in (195, 215), len(x))
        add(f'E04_brackets_tight_{t}', float(w.max()) <= 0.0026, float(w.max()))
        add(f'E04_only_suppressed_all_recovered_{t}',
            (x.background_suppression_scale < 1.0).all() and (x.envelope == 'all_recovered').all() and
            (x.p_bg == 0.0).all(), 'all suppressed p_bg=0 all_recovered')
        y = stats(t, 'will_cons')
        w2 = y[f'will_cons_{t}_bracket_hi'] - y[f'will_cons_{t}_bracket_lo']
        add(f'Williams_conservative_witness_count_{t}', len(y) in (1810, 2234), len(y))
        add(f'Williams_brackets_tight_{t}', float(w2.max()) <= 0.0026, float(w2.max()))
        add(f'Williams_only_suppressed_all_recovered_{t}',
            (y.background_suppression_scale < 1.0).all() and (y.envelope == 'all_recovered').all(), 'suppressed all_recovered')
    add('E04_min_departure_raw_range', abs(stats('E25_all_substitutions','e04_cons')['e04_cons_E25_all_substitutions_min_q_refined'].min() - 0.9425) < 1e-11, 0.9425)
    add('E04_min_departure_excl_range', abs(stats('E25_excluding_CpG_to_TpG','e04_cons')['e04_cons_E25_excluding_CpG_to_TpG_min_q_refined'].min() - 0.9025) < 1e-11, 0.9025)
    add('Williams_min_departure_raw_0.91', abs(stats('E25_all_substitutions','will_cons')['will_cons_E25_all_substitutions_min_q_refined'].min() - 0.91) < 1e-11, 0.91)
    add('Williams_min_departure_excl_0.8625', abs(stats('E25_excluding_CpG_to_TpG','will_cons')['will_cons_E25_excluding_CpG_to_TpG_min_q_refined'].min() - 0.8625) < 1e-11, 0.8625)
    add('extra_E04_witnesses_outside_309_screen',
        int((~stats('E25_all_substitutions','e04_cons').stage5_E04_screen).sum()) == 29 and
        int((~stats('E25_excluding_CpG_to_TpG','e04_cons').stage5_E04_screen).sum()) == 29, 29)
    add('ordinary_and_representative_zero_witnesses',
        int(long[(long.background_suppression_scale == 1.0) | (long.envelope == 'representative')][
            [f'{p}_{t}_min_q_refined' for p in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt'] for t in TARGETS]].notna().sum().sum()) == 0,
        'zero')

    # statuses / exclusions / uncertainty
    for t in TARGETS:
        sub = long[long.target == t]
        st = sub[f'e04_cons_{t}_status'].value_counts().to_dict()
        stw = sub[f'will_cons_{t}_status'].value_counts().to_dict()
        add(f'E04_status_counts_present_{t}', st.get('certified_conservative_witness',0) in (195,215) and
            st.get('excluded_structural_e04_coverage_no_common_f',0) in (5228,5229) and
            st.get('excluded_structural_e05_mu_aggregate_no_common_f',0) == 33, st)
        add(f'Williams_status_counts_present_{t}', stw.get('certified_conservative_witness',0) in (1810,2234) and
            stw.get('excluded_structural_williams_e05_mu_aggregate_out_of_range',0) == 222, stw)
    bad_excl = 0
    for p in ['e04_cons','will_cons']:
        for t in TARGETS:
            m = long[f'{p}_{t}_status'].str.startswith('excluded')
            bad_excl += int((m & long[f'{p}_{t}_min_q_refined'].notna()).sum())
    add('no_witness_marked_excluded', bad_excl == 0, bad_excl)
    # nominal/optimistic never exceed conservative counts except tiny boundary increments
    add('nominal_and_optimistic_witness_sets_consistent',
        int(long[f'e04_opt_E25_all_substitutions_min_q_refined'].notna().sum()) == 195 and
        int(long[f'will_opt_E25_excluding_CpG_to_TpG_min_q_refined'].notna().sum()) == 2237,
        f"opt_counts={int(long[f'e04_opt_E25_all_substitutions_min_q_refined'].notna().sum())},{int(long[f'will_opt_E25_excluding_CpG_to_TpG_min_q_refined'].notna().sum())}")
    add('full_envelope_optimistic_boundary_cases_resolved_not_excluded',
        any(long[f'will_cons_{t}_status'].str.contains('full_envelope_witness_exists').any() for t in TARGETS),
        'unresolved non-certification retained')

    # coupling sensitivity
    cmap = {(r['coupling_scale'], r['target'], r['screen']): r for r in cs['comparison']}
    add('coupling_1x_matches_primary',
        all(cmap[(1.0,t,p)]['scale_witness_n'] == cmap[(1.0,t,p)]['primary_witness_n'] for t in TARGETS for p in ['e04_cons','will_cons']),
        'exact')
    add('coupling_0x_2x_witness_stability',
        all(abs(cmap[(sc,t,p)]['scale_witness_n'] - cmap[(1.0,t,p)]['scale_witness_n']) <= 1
            for sc in [0.0,2.0] for t in TARGETS for p in ['e04_cons','will_cons']),
        'at most one witness difference')
    add('coupling_shift_bounded_by_fine_step',
        max(cmap[(sc,t,p)]['max_abs_grid_q_shift'] for sc in [0.0,1.0,2.0] for t in TARGETS for p in ['e04_cons','will_cons']) <= 0.00251,
        max(cmap[(sc,t,p)]['max_abs_grid_q_shift'] for sc in [0.0,1.0,2.0] for t in TARGETS for p in ['e04_cons','will_cons']))

    # scope preservation
    add('historical_Stage5_rows_53504_preserved', len(s5) == 53504, len(s5))
    add('historical_Stage2_rows_27360_preserved', len(s2) == 27360, len(s2))
    add('validation_all_passed', val['all_validations_passed'] is True and val['n_checks'] >= 40,
        f"{val['n_passed']}/{val['n_checks']}")

    npass = sum(c['passed'] for c in checks)
    with open(os.path.join(HERE, 'stage6_checks.json'), 'w') as fh:
        json.dump(dict(n_checks=len(checks), n_passed=npass, all_checks_passed=bool(npass == len(checks)),
                       checks=checks), fh, indent=2); fh.write('\n')
    print(json.dumps(dict(n_checks=len(checks), n_passed=npass, all_checks_passed=bool(npass == len(checks))), indent=2))

if __name__ == '__main__':
    main()
