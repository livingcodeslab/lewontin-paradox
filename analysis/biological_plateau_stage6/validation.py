#!/usr/bin/env python3
"""Automated validation, boundary and auditor-regression checks for Stage 6."""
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
TARGETS = {'E25_all_substitutions': 520763.0/618192.0,
           'E25_excluding_CpG_to_TpG': 407157.0/504586.0}
checks = []
def add(name, ok, detail=''):
    checks.append(dict(check=name, passed=bool(ok), detail=str(detail)))
    if not ok: print('FAIL', name, detail, flush=True)

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''): h.update(chunk)
    return h.hexdigest()

def main():
    # ---- preservation / manifest ----
    man = json.load(open(os.path.join(HERE, 'stage6_source_manifest.json')))
    bad=[]
    for rel,ent in man['source_files'].items():
        p=os.path.join(REPO,rel)
        if (not os.path.isfile(p)) or sha(p)!=ent['sha256']: bad.append(rel)
    add('source_manifest_sha256_preserved', len(man['source_files'])>=15 and not bad, f"bad={bad}")
    s2=pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t')
    s5=pd.read_csv(os.path.join(S5,'stage5_joint_feasibility.tsv'),sep='\t'); s5['row_idx']=np.arange(len(s5),dtype=int)
    add('historical_stage2_rows_preserved', len(s2)==27360, len(s2))
    add('historical_stage5_rows_preserved', len(s5)==53504, len(s5))
    fj5=json.load(open(os.path.join(S5,'stage5_focal_boundary_tests.json')))
    js5=json.load(open(os.path.join(S5,'stage5_joint_summary.json')))
    add('historical_focal_non_identifiability_preserved',
        fj5.get('focal_annotation_inferred') is False and fj5.get('focal_composition_inferred_from_aggregate') is False, 'preserved')
    add('historical_unmatched_residual_preserved', 'unmatched_residual_limitation' in js5 and
        '7,607,199,763' in str(js5.get('unmatched_residual_limitation')), '7,607,199,763 bases retained')

    # ---- analytic bounds ----
    sb=json.load(open(os.path.join(HERE,'stage6_spectrum_bounds.json')))
    nv=sb['numeric_verification']
    add('spectrum_bounds_numeric_errors', nv['max_abs_error_min_bound']<1e-14 and nv['max_abs_error_max_bound']<1e-14,
        nv)
    add('symmetric_ceiling_two_thirds', sb['background_formulas']['symmetric_q_two_thirds_bounds']=='[0, 2/3]',
        sb['background_formulas']['symmetric_q_two_thirds_bounds'])
    add('E25_values_and_exceedance',
        all(abs(TARGETS[r['target']]-r['target_share'])<1e-14 and r['exceeds_symmetric_max'] for r in sb['targets']),
        sb['targets'])
    # derivative boundary: f=1 zero, 0<=f<1 strictly negative
    tvals=np.linspace(0,1,21)
    def dSdt(f,q,t):
        N=3*f*q+2*(1-f)*(1-t); D=3-(1-f)*t
        Np=-2*(1-f); Dp=-(1-f)
        return (Np*D-N*Dp)/(D*D)
    add('derivative_zero_at_f1', abs(dSdt(1.0,0.9,0.3))<1e-15, dSdt(1.0,0.9,0.3))
    add('derivative_negative_f_lt1', all(dSdt(f,0.9,t)<0 for f in [0.0,0.2,0.8,0.999] for t in tvals),
        'strictly negative for 0<=f<1')
    add('fixed_f_sharp_bounds_formula',
        abs(sbm.share_mixture(0.7,0.5,0.93)-sbm.fixed_f_max(0.7,0.93))<1e-14 and
        abs(sbm.share_mixture(0.7,0.0,0.93)-sbm.fixed_f_min(0.7,0.93))<1e-14, 'ok')

    # ---- q-grid / symmetric recovery ----
    qg=sl.read_qgrid()
    add('q_grid_no_solver_failures', bool(qg.solver_ok.all()), int((~qg.solver_ok).sum()))
    add('q_grid_finite_core', bool(np.isfinite(qg[['T','beta','p_mean','T_err_base','beta_err_base']].to_numpy()).all()), len(qg))
    q23=qg[np.isclose(qg.q,2/3,atol=1e-12)]
    add('q2over3_rows_27360', len(q23)==27360, len(q23))
    s2r=s2.rename(columns={c:c+'_s2' for c in ['T','beta','p_mean','T_err_base','beta_err_base']})
    m=q23.merge(s2r,on=['combo_idx','scenario','log10Nc'],how='inner')
    dT=float(np.max(np.abs(m['T']-m['T_s2']))); dB=float(np.max(np.abs(m['beta']-m['beta_s2'])))
    dP=float(np.max(np.abs(m['p_mean']-m['p_mean_s2']))); dEt=float(np.max(np.abs(m['T_err_base']-m['T_err_base_s2'])))
    add('symmetric_recovery_T', dT<1e-7, f"max={dT:.3e}")
    add('symmetric_recovery_beta', dB<2e-5, f"max={dB:.3e}")
    add('symmetric_recovery_p_mean', dP<1e-10, f"max={dP:.3e}")
    add('symmetric_recovery_Terr', dEt<1e-7, f"max={dEt:.3e}")

    # baseline GC
    bg_cache={}; feas=[]
    for (ci,scen),g in q23.groupby(['combo_idx','scenario'],sort=True):
        g=g.sort_values('log10Nc'); r=g.iloc[0]; mu=float(r['mu'])
        a=sl.dense_case_arrays(g.log10Nc.to_numpy(),g['T'].to_numpy(),g.beta.to_numpy(),g.p_mean.to_numpy(),
                               g.T_err_base.to_numpy(),g.beta_err_base.to_numpy(),float(g.coupling_err.iloc[0]),scale=1.0)
        key=(mu,0.0)
        if key not in bg_cache: bg_cache[key]=sl.mr.background_arrays(mu,0.0)
        Tb,Bb,Eb=bg_cache[key]; mi=sl.model_interval_conservative(a,Tb,Bb,Eb)
        if mi['feasible']:
            pmx=a['p_max']; feas.append(float(min(mi['lo']*pmx, mi['hi']*pmx)))
    min_gc=min(feas) if feas else np.nan
    add('baseline_343_feasible_cases', len(feas)==343, len(feas))
    add('baseline_GC_exact', abs(min_gc-BENCH)<1e-10, f"diff={min_gc-BENCH:.3e}")

    # E04/Williams screen reproduction
    scan=pd.read_csv(os.path.join(HERE,'stage6_min_q_scan.tsv'),sep='\t')
    add('scan_rows', len(scan)==53504, len(scan))
    add('q2over3_model_feasible_37424', int(scan.base_cons_model_feasible.sum())==37424, int(scan.base_cons_model_feasible.sum()))
    add('q2over3_empirical_10344', int(scan.base_cons_cont_ok.sum())==10344, int(scan.base_cons_cont_ok.sum()))
    e=scan[scan.base_cons_common_noe05_exists==True]; comp=e[e.base_mu_agg_below_E05_lower==False]
    add('E04_screen_309_reproduced', len(e)==309, len(e))
    add('E05_42_exceptions_reproduced', int(e.base_mu_agg_below_E05_lower.sum())==42, int(e.base_mu_agg_below_E05_lower.sum()))
    add('E05_267_compatible_reproduced', len(comp)==267, len(comp))
    add('E04_prediction_57.14_59.55_reproduced',
        abs(float(comp.base_gc_mix_lo.min())-0.571428571428571)<1e-12 and
        abs(float(comp.base_gc_mix_hi.max())-0.595541195044575)<1e-12,
        f"{comp.base_gc_mix_lo.min():.12f}-{comp.base_gc_mix_hi.max():.12f}")
    add('Williams_3188_reproduced', int(scan.base_williams_acc.sum())==3188, int(scan.base_williams_acc.sum()))
    add('Williams_339_E05_below_reproduced',
        int(scan[scan.base_williams_acc==True].base_williams_mu_below.sum())==339,
        int(scan[scan.base_williams_acc==True].base_williams_mu_below.sum()))

    # dense grid/endpoint
    add('dense_grid_4002_endpoint_969', len(sl.XD)==4002 and bool(np.any(sl.XD==sl.mr.LOG10_EMP_MAX)) and int(sl.EMP_MASK.sum())==969,
        f"{len(sl.XD)}, {sl.mr.LOG10_EMP_MAX:.12f}, {sl.EMP_MASK.sum()}")
    # q=0 boundary and q=1 finite
    r0=s5.iloc[8229]
    add('stationary_solver_q0_finite', np.isfinite(mq.stationary_point(1e8,float(r0.mu),float(r0.U),float(r0.delta),float(r0.g),float(r0.lambda_rate),0.0,full=True)['T']), 'q=0')
    add('stationary_solver_q1_finite', np.isfinite(mq.stationary_point(1e8,float(r0.mu),float(r0.U),float(r0.delta),float(r0.g),float(r0.lambda_rate),1.0,full=True)['T']), 'q=1')
    # quadrature allowance auditor case combo14 sw_g0.178_full q1 Nc1e8
    out=mq.stationary_point(1e8,float(r0.mu),float(r0.U),float(r0.delta),float(r0.g),float(r0.lambda_rate),1.0,full=True)
    p64,w64,_=mq.p_quad_q(1e8,float(r0.mu),float(r0.U),float(r0.delta),1.0,64,64); M=.2e8
    bs=M*float(r0.mu)*(1-p64); qs64,_=mq._qs_eval_nodes(p64,w64,bs,M,float(r0.U),float(r0.g),float(r0.lambda_rate),1e8,False,{},16384,False)
    T64=out['H']+out['QW']+qs64; qchange=abs(T64-out['T'])
    add('within_class_quadrature_64_change_under_allowance',
        qchange <= out['T_err_base'] + mq.E_COUPLING, f"change={qchange:.3e}, allowance={out['T_err_base']+mq.E_COUPLING:.3e}")
    add('quadrature_error_reported', out['qs_quad_err']>0 and out['pquad_err']>=out['qs_quad_err'], (out['qs_quad_err'],out['pquad_err']))
    add('coupling_slope_allowance_coherent',
        abs(sl.coupling_slope_for(0.0))<1e-20 and abs(sl.coupling_slope_for(3e-6)-1e-6)<1e-20 and abs(sl.coupling_slope_for(6e-6)-2e-6)<1e-20,
        [sl.coupling_slope_for(x) for x in (0,3e-6,6e-6)])

    # solver crosschecks
    s2case=s2[(s2.combo_idx==45)&(s2.scenario=='sw_g0.05_full')].iloc[0]
    scs=[]
    for Nc,qv,specN in [(1e8,2/3,160),(10**9.5,0.99,160),(1e11,1.0,400),(10**9.5,0.9,160)]:
        M=.2*Nc; p,w,_=mq.p_quad_q(Nc,s2case['mu'],s2case.U,s2case.delta,qv,4,4); pp=p[0]
        b=M*s2case['mu']*(2*pp*(1-qv)+qv*(1-pp)); ce=b/(2*M); gg=s2case.g*pp*pp; ll=s2case.lambda_rate*pp
        qf=mq.switching_Q_fvm_factored(Nc,s2case.U,ce,gg,ll,Nseg=2048); qs=mq.switching_Q_spectral(Nc,s2case.U,ce,gg,ll,N=specN)
        scs.append(float(abs(qf-qs)))
    for Nc,qv in [(1e10,2/3),(1e13,1.0)]:
        M=.2*Nc; p,w,_=mq.p_quad_q(Nc,s2case['mu'],s2case.U,s2case.delta,qv,4,4); pp=p[0]
        b=M*s2case['mu']*(2*pp*(1-qv)+qv*(1-pp)); ce=b/(2*M); gg=s2case.g*pp*pp; ll=s2case.lambda_rate*pp
        q16=mq.switching_Q_fvm_banded(Nc,s2case.U,ce,gg,ll,Nseg=16384); q65=mq.switching_Q_fvm_banded(Nc,s2case.U,ce,gg,ll,Nseg=65536)
        scs.append(float(abs(q16-q65)))
    add('solver_crosschecks_under_2e6', max(scs)<2e-6, f"max={max(scs):.3e}")

    # ---- auditor regression cases ----
    long=pd.read_csv(os.path.join(HERE,'stage6_feasibility_classifications.tsv.gz'),sep='\t')
    add('classification_rows_107008', len(long)==107008, len(long))
    r8229=long[(long.row_idx==8229)&(long.target=='E25_all_substitutions')].iloc[0]
    add('auditor_row8229_not_excluded', not str(r8229['e04_cons_E25_all_substitutions_status']).startswith('excluded'),
        r8229['e04_cons_E25_all_substitutions_status'])
    add('auditor_row8229_exact_witness_present', np.isfinite(r8229['e04_cons_E25_all_substitutions_min_q_refined']),
        r8229['e04_cons_E25_all_substitutions_min_q_refined'])
    add('auditor_row8229_witness_exact_target',
        abs(r8229['e04_cons_E25_all_substitutions_witness_share']-TARGETS['E25_all_substitutions'])<1e-8,
        r8229['e04_cons_E25_all_substitutions_witness_share'])
    will=pd.read_csv(os.path.join(HERE,'stage6_williams_exact_results.tsv'),sep='\t')
    for t in TARGETS:
        z=will[(will.row_idx==7529)&(will.target==t)].iloc[0]
        add(f'auditor_row7529_no_witness_{t}', (not bool(z.cons_feasible)) and (not bool(z.nom_feasible)) and (not bool(z.opt_feasible)),
            (z.cons_feasible,z.cons_reason))
        rr=long[(long.row_idx==7529)&(long.target==t)].iloc[0]
        add(f'auditor_row7529_not_certified_{t}',
            not str(rr[f'will_cons_{t}_status']).startswith('certified'), rr[f'will_cons_{t}_status'])
        add(f'auditor_row7529_central_T_exceeds_cap_{t}',
            float(z.central_max_T) > 0.01643, float(z.central_max_T))
    # exact matching: witnesses must not overshoot
    max_overshoot=0.0; bad_exact=0
    for t,tv in TARGETS.items():
        for pref in ['e04_cons','e04_nom','e04_opt','will_cons','will_nom','will_opt']:
            x=long[(long.target==t)&long[f'{pref}_{t}_min_q_refined'].notna()]
            if len(x):
                d=(x[f'{pref}_{t}_witness_share'].astype(float)-tv).abs()
                max_overshoot=max(max_overshoot,float(d.max()))
                bad_exact += int((d>1e-7).sum())
    add('all_witnesses_match_exact_target', bad_exact==0 and max_overshoot<1e-7,
        f"bad={bad_exact}, max_abs_share_error={max_overshoot:.3e}")
    add('ordinary_and_representative_zero_witnesses',
        int(long[(long.background_suppression_scale==1.0)|(long.envelope=='representative')][
            [f'{p}_{t}_min_q_refined' for p in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt'] for t in TARGETS]].notna().sum().sum())==0,
        'zero')
    bad_excl=0
    for p in ['e04_cons','will_cons']:
        for t in TARGETS:
            mask=long[f'{p}_{t}_status'].str.startswith('excluded')
            bad_excl += int((mask & long[f'{p}_{t}_min_q_refined'].notna()).sum())
    add('no_witness_marked_excluded', bad_excl==0, bad_excl)
    # direct witness checks
    dc=json.load(open(os.path.join(HERE,'stage6_direct_witness_checks.json')))
    add('direct_witnesses_all_feasible', bool(dc.get('all_direct_feasible')) and dc.get('n_checks',0)>=10 and dc.get('row8229_checked',False),
        dc)
    add('direct_witness_T_beta_caps', dc.get('max_direct_max_T',9)<=0.01643+1e-12 and dc.get('max_direct_max_abs_beta',9)<=0.1+1e-12,
        (dc.get('max_direct_max_T'),dc.get('max_direct_max_abs_beta')))
    add('direct_witness_exact_target', dc.get('max_abs_share_error',9)<1e-7, dc.get('max_abs_share_error'))

    npass=sum(c['passed'] for c in checks)
    pd.DataFrame(checks).to_csv(os.path.join(HERE,'stage6_validation.tsv'),sep='\t',index=False)
    with open(os.path.join(HERE,'stage6_validation.json'),'w') as fh:
        json.dump(dict(n_checks=len(checks),n_passed=npass,all_validations_passed=bool(npass==len(checks)),checks=checks),fh,indent=2); fh.write('\n')
    print(json.dumps(dict(n_checks=len(checks),n_passed=npass,all_validations_passed=bool(npass==len(checks))),indent=2))

if __name__=='__main__': main()
