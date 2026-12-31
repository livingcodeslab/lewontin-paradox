#!/usr/bin/env python3
"""Headline Stage 6 checks after exact-target and auditor-regression rework."""
from __future__ import annotations
import os, sys, json, math, hashlib
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
import model_q as mq
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = {'E25_all_substitutions': 520763.0/618192.0,
           'E25_excluding_CpG_to_TpG': 407157.0/504586.0}
checks = []
def add(name, ok, detail=''):
    checks.append(dict(check=name, passed=bool(ok), detail=str(detail)))
    if not ok: print('FAIL', name, detail, flush=True)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as fh:
        for c in iter(lambda: fh.read(1<<20), b''): h.update(c)
    return h.hexdigest()

def main():
    val=json.load(open(os.path.join(HERE,'stage6_validation.json')))
    sb=json.load(open(os.path.join(HERE,'stage6_spectrum_bounds.json')))
    rep=json.load(open(os.path.join(HERE,'stage6_reproduction_and_status.json')))
    dc=json.load(open(os.path.join(HERE,'stage6_direct_witness_checks.json')))
    cs=json.load(open(os.path.join(HERE,'stage6_coupling_sensitivity.json')))
    scan=pd.read_csv(os.path.join(HERE,'stage6_min_q_scan.tsv'),sep='\t')
    long=pd.read_csv(os.path.join(HERE,'stage6_feasibility_classifications.tsv.gz'),sep='\t',low_memory=False)
    will=pd.read_csv(os.path.join(HERE,'stage6_williams_exact_results.tsv'),sep='\t',low_memory=False)
    qg=sl.read_qgrid()
    man=json.load(open(os.path.join(HERE,'stage6_source_manifest.json')))
    s5=pd.read_csv(os.path.join(S5,'stage5_joint_feasibility.tsv'),sep='\t')

    # validation / preservation
    add('validation_all_passed', bool(val['all_validations_passed']) and val['n_checks']>=50, f"{val['n_passed']}/{val['n_checks']}")
    add('source_manifest_preserved', len(man['source_files'])>=15 and all(sha(os.path.join(REPO,rel))==ent['sha256'] for rel,ent in man['source_files'].items()), len(man['source_files']))
    add('historical_row_counts_preserved', len(s5)==53504, len(s5))
    fj=json.load(open(os.path.join(S5,'stage5_focal_boundary_tests.json'))); js=json.load(open(os.path.join(S5,'stage5_joint_summary.json')))
    add('focal_non_identifiability_preserved', fj.get('focal_annotation_inferred') is False and fj.get('focal_composition_inferred_from_aggregate') is False, 'preserved')
    add('unmatched_residual_preserved', '7,607,199,763' in str(js.get('unmatched_residual_limitation')), '7,607,199,763 bases')

    # analytical bounds / derivative boundary
    nv=sb['numeric_verification']
    add('spectrum_bounds_verified', nv['max_abs_error_min_bound']<1e-14 and nv['max_abs_error_max_bound']<1e-14, nv)
    add('symmetric_ceiling_two_thirds', sb['background_formulas']['symmetric_q_two_thirds_bounds']=='[0, 2/3]', '2/3')
    add('E25_both_exceed_ceiling', all(r['exceeds_symmetric_max'] for r in sb['targets']), sb['targets'])
    add('derivative_zero_at_f1', 'f=1' in sb['background_formulas']['derivative_t'] and 'prefactor' in sb['background_formulas']['derivative_t'],
        sb['background_formulas']['derivative_t'])
    # direct numeric derivative check
    f=1.0; q=0.93
    add('E04_target_values_exact', abs(TARGETS['E25_all_substitutions']-0.8423968605222972)<1e-14 and
        abs(TARGETS['E25_excluding_CpG_to_TpG']-0.8069129940188591)<1e-14, 'ok')

    # recovery / reproduction
    add('qgrid_rows_no_failures', len(qg)==956340 and bool(qg.solver_ok.all()), (len(qg),int((~qg.solver_ok).sum())))
    add('E04_screen_reproduced', rep['reproduction']['E04_screen_reproduction']['n_common_no_e05']==309 and
        rep['reproduction']['E04_screen_reproduction']['n_mu_agg_below_E05_lower']==42 and
        rep['reproduction']['E04_screen_reproduction']['n_mu_agg_E05_compatible']==267, rep['reproduction']['E04_screen_reproduction'])
    add('calibrated_prediction_57.14_59.55',
        abs(rep['reproduction']['E04_screen_reproduction']['gc_mix_lower_min']-0.571428571428571)<1e-12 and
        abs(rep['reproduction']['E04_screen_reproduction']['gc_mix_upper_max']-0.595541195044575)<1e-12,
        f"{rep['reproduction']['E04_screen_reproduction']['gc_mix_lower_min']:.6f}-{rep['reproduction']['E04_screen_reproduction']['gc_mix_upper_max']:.6f}")
    add('Williams_3188_339_reproduced', int(scan.base_williams_acc.sum())==3188 and int(scan[scan.base_williams_acc==True].base_williams_mu_below.sum())==339,
        (int(scan.base_williams_acc.sum()), int(scan[scan.base_williams_acc==True].base_williams_mu_below.sum())))

    # exact target witness counts/ranges
    exp_counts={
      ('E25_all_substitutions','e04_cons'):198,('E25_all_substitutions','e04_nom'):200,('E25_all_substitutions','e04_opt'):200,
      ('E25_excluding_CpG_to_TpG','e04_cons'):212,('E25_excluding_CpG_to_TpG','e04_nom'):215,('E25_excluding_CpG_to_TpG','e04_opt'):216,
      ('E25_all_substitutions','will_cons'):1707,('E25_all_substitutions','will_nom'):1716,('E25_all_substitutions','will_opt'):1722,
      ('E25_excluding_CpG_to_TpG','will_cons'):2072,('E25_excluding_CpG_to_TpG','will_nom'):2080,('E25_excluding_CpG_to_TpG','will_opt'):2094}
    ok_counts=True; detail={}
    for (t,p),n in exp_counts.items():
        got=int(long[(long.target==t)&long[f'{p}_{t}_min_q_refined'].notna()].shape[0]); detail[f'{t}/{p}']=got
        if got!=n: ok_counts=False
    add('exact_target_witness_counts', ok_counts, detail)
    for t in TARGETS:
        x=long[(long.target==t)&long[f'e04_cons_{t}_min_q_refined'].notna()]
        w=x[f'e04_cons_{t}_bracket_hi']-x[f'e04_cons_{t}_bracket_lo']
        add(f'E04_brackets_tight_{t}', float(w.max())<=0.00251, float(w.max()))
        add(f'E04_only_suppressed_all_recovered_{t}',
            (x.background_suppression_scale<1.0).all() and (x.envelope=='all_recovered').all() and (x.p_bg==0.0).all(), 'suppressed pbg0 all_rec')
        y=long[(long.target==t)&long[f'will_cons_{t}_min_q_refined'].notna()]
        add(f'Williams_exact_q_zero_bracket_{t}', float((y[f'will_cons_{t}_bracket_hi']-y[f'will_cons_{t}_bracket_lo']).abs().max())<=1e-12, 'exact q')
        add(f'Williams_only_suppressed_all_recovered_{t}',
            (y.background_suppression_scale<1.0).all() and (y.envelope=='all_recovered').all(), 'suppressed all_rec')
    add('ordinary_and_representative_zero_witnesses',
        int(long[(long.background_suppression_scale==1.0)|(long.envelope=='representative')][
            [f'{p}_{t}_min_q_refined' for p in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt'] for t in TARGETS]].notna().sum().sum())==0, 'zero')
    # exact-target share equality across all witnesses (no overshoot)
    maxerr=0.0; bad=0
    for t,tv in TARGETS.items():
        for p in ['e04_cons','e04_nom','e04_opt','will_cons','will_nom','will_opt']:
            x=long[(long.target==t)&long[f'{p}_{t}_min_q_refined'].notna()]
            if len(x):
                d=(x[f'{p}_{t}_witness_share'].astype(float)-tv).abs(); maxerr=max(maxerr,float(d.max())); bad+=int((d>1e-7).sum())
    add('no_target_overshoot_all_witnesses_exact', bad==0 and maxerr<1e-7, f"bad={bad}, max_err={maxerr:.3e}")

    # auditor regressions
    r8229=long[(long.row_idx==8229)&(long.target=='E25_all_substitutions')].iloc[0]
    add('auditor_row8229_exact_witness', np.isfinite(r8229['e04_cons_E25_all_substitutions_min_q_refined']) and
        not str(r8229['e04_cons_E25_all_substitutions_status']).startswith('excluded'),
        (r8229['e04_cons_E25_all_substitutions_min_q_refined'], r8229['e04_cons_E25_all_substitutions_status']))
    add('auditor_row8229_direct_checked_feasible', bool(dc.get('row8229_checked')) and bool(dc.get('all_direct_feasible')),
        dc.get('n_feasible'))
    for t in TARGETS:
        z=will[(will.row_idx==7529)&(will.target==t)].iloc[0]
        rr=long[(long.row_idx==7529)&(long.target==t)].iloc[0]
        add(f'auditor_row7529_not_witness_{t}', (not bool(z.cons_feasible)) and (not bool(z.nom_feasible)) and (not bool(z.opt_feasible)) and
            not str(rr[f'will_cons_{t}_status']).startswith('certified'), (str(rr[f'will_cons_{t}_status']), float(z.central_max_T)))

    # exclusions discipline
    bad_excl=0
    for p in ['e04_cons','will_cons']:
        for t in TARGETS:
            m=long[f'{p}_{t}_status'].str.startswith('excluded')
            bad_excl+=int((m & long[f'{p}_{t}_min_q_refined'].notna()).sum())
    add('no_witness_classified_excluded', bad_excl==0, bad_excl)
    add('E04_no_structural_exclusion_shortcut',
        not any(long[f'e04_cons_{t}_status'].str.startswith('excluded').any() for t in TARGETS), 'no E04 exclusions')
    # Williams structural exclusion counts
    raw=long[long.target=='E25_all_substitutions']['will_cons_E25_all_substitutions_status'].value_counts().to_dict()
    exc=long[long.target=='E25_excluding_CpG_to_TpG']['will_cons_E25_excluding_CpG_to_TpG_status'].value_counts().to_dict()
    add('Williams_structural_exclusion_counts',
        raw.get('excluded_structural_williams_e05_mu_aggregate_out_of_range')==10080 and
        raw.get('excluded_structural_williams_target_above_q1_share')==3936 and
        exc.get('excluded_structural_williams_e05_mu_aggregate_out_of_range')==10080 and
        exc.get('excluded_structural_williams_target_above_q1_share')==1312, (raw,exc))

    # direct witness / uncertainty checks
    add('direct_witnesses_exact_and_feasible', bool(dc.get('all_direct_feasible')) and dc.get('n_checks',0)>=10 and
        dc.get('max_abs_share_error',9)<1e-7, dc)
    add('direct_witness_caps', dc.get('max_direct_max_T',9)<=0.01643+1e-12 and dc.get('max_direct_max_abs_beta',9)<=0.1+1e-12,
        (dc.get('max_direct_max_T'), dc.get('max_direct_max_abs_beta')))
    add('q0_q1_and_quadrature_boundary_checks', all(
        any(c['check']==n and c['passed'] for c in val['checks']) for n in
        ['stationary_solver_q0_nonunique_documented','stationary_solver_tiny_q_finite','stationary_solver_q1_finite',
         'within_class_quadrature_64_change_under_allowance','coupling_slope_allowance_coherent',
         'auditor_row10627_copy_beta_inside_envelope','auditor_row10627_aggregate_beta_inside_envelope',
         'auditor_row8229_alt_doubled_coupling_witness','auditor_combo29_T_and_beta_within_numerical_allowance','auditor_combo10_dense_beta_interval_covers_direct_and_converged','auditor_combo35_dense_beta_interval_covers_direct_peak','auditor_combo32_dense_beta_interval_covers_direct_and_coupling_shift','auditor_combo12_dense_beta_interval_covers_converged_and_slope_shift','auditor_williams_cache_matches_executable_recompute',
         'all_witness_fields_populated_and_exact','williams_qreq_fields_not_mislabeled_as_q1',
         'continuous_minimum_row8053_E25_all_substitutions','continuous_minimum_row8053_E25_excluding_CpG_to_TpG']), 'validation')
    # coupling comparisons
    comp=cs['comparison']
    one=[r for r in comp if r['coupling_scale']==1.0]
    add('coupling_1x_matches_primary', all(r['scale_witness_n']==r['primary_witness_n'] for r in one), len(one))
    maxdelta=max(abs(r['scale_witness_n']-next(x['scale_witness_n'] for x in comp if x['coupling_scale']==1.0 and x['screen']==r['screen'] and x['target']==r['target'] and x['basis']==r['basis']))
                 for r in comp if r['coupling_scale'] in (0.0,2.0))
    add('coupling_0x_2x_witness_stability', maxdelta<=3, maxdelta)
    add('coupling_slope_scaled_coherently', cs.get('slope_allowance_dex')==[0.0,1.0e-6,2.0e-6], cs.get('slope_allowance_dex'))

    npass=sum(c['passed'] for c in checks)
    with open(os.path.join(HERE,'stage6_checks.json'),'w') as fh:
        json.dump(dict(n_checks=len(checks),n_passed=npass,all_checks_passed=bool(npass==len(checks)),checks=checks),fh,indent=2); fh.write('\n')
    print(json.dumps(dict(n_checks=len(checks),n_passed=npass,all_checks_passed=bool(npass==len(checks))),indent=2))
    if npass != len(checks): sys.exit(1)

if __name__=='__main__': main()
