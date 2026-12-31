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
    # q=0 boundary and q=1/tiny-q finite
    r0=s5.iloc[8229]
    o0=mq.stationary_point(1e8,float(r0.mu),float(r0.U),float(r0.delta),float(r0.g),float(r0.lambda_rate),0.0,full=True)
    add('stationary_solver_q0_nonunique_documented',
        bool(o0.get('degenerate_q0')) and bool(o0.get('stationary_measure_nonunique')) and
        np.isfinite(o0.get('boundary_T_p0',np.nan)) and np.isfinite(o0.get('boundary_T_p1',np.nan)) and
        np.isfinite(o0.get('T_right_limit_q0plus',np.nan)) and not np.isfinite(o0.get('T',np.nan)), o0)
    add('stationary_solver_q1_finite', np.isfinite(mq.stationary_point(1e8,float(r0.mu),float(r0.U),float(r0.delta),float(r0.g),float(r0.lambda_rate),1.0,full=True)['T']), 'q=1')
    add('stationary_solver_tiny_q_finite',
        np.isfinite(mq.stationary_point(1e8,1.17e-8,8.75e-6,0.08,0.05,0.0,1.0e-18,full=True)['T']), 'q=1e-18')
    # quadrature allowance auditor case combo14 sw_g0.178_full q1 Nc1e8
    out=mq.stationary_point(1e8,float(r0.mu),float(r0.U),float(r0.delta),float(r0.g),float(r0.lambda_rate),1.0,full=True)
    p64,w64,_=mq.p_quad_q(1e8,float(r0.mu),float(r0.U),float(r0.delta),1.0,64,64); M=.2e8
    bs=M*float(r0.mu)*(1-p64); qs64,_=mq._qs_eval_nodes(p64,w64,bs,M,float(r0.U),float(r0.g),float(r0.lambda_rate),1e8,False,{},16384,False)
    T64=out['H']+out['QW']+qs64; qchange=abs(T64-out['T'])
    add('within_class_quadrature_64_change_under_allowance',
        qchange <= out['T_err_base'] + mq.E_COUPLING, f"change={qchange:.3e}, allowance={out['T_err_base']+mq.E_COUPLING:.3e}")
    add('quadrature_error_reported', out['qs_quad_err']>0 and out['pquad_err']>=out['qs_quad_err'], (f"{out['qs_quad_err']:.6e}", f"{out['pquad_err']:.6e}"))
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
    missing_fields=0; n_will_w=0
    for t in TARGETS:
        for p in ['e04_cons','e04_nom','e04_opt','will_cons','will_nom','will_opt']:
            x=long[(long.target==t)&long[f'{p}_{t}_min_q_refined'].notna()]
            for col in ['witness_f','witness_share','witness_q_req']:
                missing_fields += int(x[f'{p}_{t}_{col}'].isna().sum())
            if p.startswith('will'):
                n_will_w += len(x)
                missing_fields += int((x[f'{p}_{t}_witness_share']-TARGETS[t]).abs().gt(1e-12).sum())
    add('all_witness_fields_populated_and_exact', missing_fields==0 and n_will_w>0,
        f"missing_or_wrong={missing_fields}, will_witnesses={n_will_w}")
    bad_q1_cols=[]
    for t in TARGETS:
        for p in ['will_cons','will_nom','will_opt']:
            if f'{p}_{t}_feasible_q1' in long.columns: bad_q1_cols.append(f'{p}_{t}_feasible_q1')
            if f'{p}_{t}_feasible_at_qreq' not in long.columns: bad_q1_cols.append('missing:'+f'{p}_{t}_feasible_at_qreq')
    add('williams_qreq_fields_not_mislabeled_as_q1', not bad_q1_cols, bad_q1_cols)
    cont_path=os.path.join(HERE,'stage6_e04_continuous_minima.tsv')
    cont_json=os.path.join(HERE,'stage6_e04_continuous_minima.json')
    if os.path.exists(cont_path) and os.path.exists(cont_json):
        cdf=pd.read_csv(cont_path,sep='\t'); cj=json.load(open(cont_json))
        for ridx,tv,lim in [(8053,'E25_all_substitutions',0.94161),(8053,'E25_excluding_CpG_to_TpG',0.90211)]:
            z=cdf[(cdf.row_idx==ridx)&(cdf.target==tv)&(cdf.pref=='e04_cons')]
            add(f'continuous_minimum_row8053_{tv}', len(z)==1 and float(z.q_min_upper.iloc[0])<=lim,
                (float(z.q_min_upper.iloc[0]) if len(z) else None))
        # every current witness must have a continuous result; non-witness potential rows may add more witnesses
        missing_cont=0
        for t in TARGETS:
            for pref in ['e04_cons','e04_nom','e04_opt']:
                wv=long[(long.target==t)&long[f'{pref}_{t}_min_q_refined'].notna()][['row_idx']].copy()
                wv['target']=t; wv['pref']=pref
                mg=wv.merge(cdf[['row_idx','target','pref']],on=['row_idx','target','pref'],how='left',indicator=True)
                missing_cont += int((mg._merge!='both').sum())
        add('continuous_minima_cover_all_witnesses', missing_cont==0,
            f"missing={missing_cont}, entries={cj.get('entries')}, refined={cj.get('refined')}")
        add('continuous_global_scan_resolution',
            cj.get('grid_entries')==1240 and cj.get('candidate_entries')==35 and cj.get('zoom_levels')==4 and cj.get('zoom_n')==25 and
            cj.get('refined')==1241 and float(cj.get('bisect_tolerance',0))<=3.0e-6 and float(cj.get('max_last_level_evaluated_spacing',9))<=6.0e-8,
            cj)
    else:
        add('continuous_minima_cover_all_witnesses', False, 'missing')
        add('continuous_global_scan_resolution', False, 'missing')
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
    # auditor beta/slope envelope check row10627 at Nc=1e10
    import warnings
    wq=pd.read_csv(os.path.join(HERE,'stage6_williams_exact_qgrid_compact.tsv.gz'),sep='\t')
    q10627=0.947101555050492
    d10627=wq[(wq.combo_idx==18)&(wq.scenario=='sw_g0.05_half')&(np.abs(wq.q-q10627)<1e-9)].sort_values('log10Nc')
    a10627=sl.dense_case_arrays(d10627.log10Nc.to_numpy(),d10627['T'].to_numpy(),d10627['beta'].to_numpy(),d10627['p_mean'].to_numpy(),d10627['T_err_base'].to_numpy(),d10627['beta_err_base'].to_numpy(),float(d10627['coupling_err'].iloc[0]),scale=1.0)
    idx10=int(np.argmin(np.abs(sl.XD-10.0)))
    s5r=s5.iloc[10627]; mu106=float(s5r.mu); U106=float(s5r.U); delta106=float(s5r.delta); g106=float(s5r.g); lam106=float(s5r.lambda_rate); supp106=float(s5r.background_suppression_scale); pb106=float(s5r.p_bg)
    def T_spec106(Nc,N=300):
        M=.2*Nc; p,w,_=mq.p_quad_q(Nc,mu106,U106,delta106,q10627,4,4)
        ph,wh,_=mq.p_quad_q(Nc,mu106,U106,delta106,q10627,32,24)
        H=float(np.sum(wh*2*ph*(1-ph))); bW=M*mu106*(2*(1-ph)*(1-q10627)+q10627*ph); QW=float(np.sum(wh*(1-ph)**2*(bW/(2*bW+1))))
        bs=M*mu106*(2*p*(1-q10627)+q10627*(1-p)); qs=0.0
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            for pp,ww,b in zip(p,w,bs):
                qs += ww*pp*pp*mq.switching_Q_spectral(Nc,U106,b/(2*M),g106*pp*pp,lam106*pp,N=N)
        return H+QW+qs
    Nc10=1e10; h=1e-3
    tc0=T_spec106(Nc10); tc_p=T_spec106(Nc10*math.exp(h)); tc_m=T_spec106(Nc10*math.exp(-h))
    beta_true=((tc_p-tc_m)/(2*h))/tc0
    add('auditor_row10627_copy_beta_inside_envelope',
        float(a10627['Blo'][idx10]) <= beta_true <= float(a10627['Bhi'][idx10]),
        f"beta_true={beta_true:.9g} Bhi={a10627['Bhi'][idx10]:.9g}")
    Tb106,Bb106,Eb106=sl.mr.background_arrays(mu106,pb106); Tbg=supp106*Tb106; fw106=5.9e-6/U106
    Tagg=tc0*fw106 + Tbg[idx10]*(1-fw106)
    Bagg_true=(fw106*tc0*beta_true + (1-fw106)*Tbg[idx10]*Bb106[idx10])/Tagg
    upper=(fw106*a10627['prod_hi'][idx10] + (1-fw106)*Tbg[idx10]*(Bb106[idx10]+Eb106[idx10]))/(fw106*a10627['Tlo'][idx10]+(1-fw106)*Tbg[idx10])
    lower=(fw106*a10627['prod_lo'][idx10] + (1-fw106)*Tbg[idx10]*(Bb106[idx10]-Eb106[idx10]))/(fw106*a10627['Thi'][idx10]+(1-fw106)*Tbg[idx10])
    add('auditor_row10627_aggregate_beta_inside_envelope', lower <= Bagg_true <= upper,
        f"Bagg_true={Bagg_true:.9g} upper={upper:.9g} lower={lower:.9g}")

    # independent narrow-window witnesses recovered by fresh continuous search
    if os.path.exists(cont_path):
        cdf=pd.read_csv(cont_path,sep='\t')
        z423=cdf[(cdf.row_idx==42373)&(cdf.target=='E25_all_substitutions')&(cdf.pref=='e04_cons')]
        add('fresh_continuous_recovers_narrow_row42373',
            len(z423)==1 and float(z423.q_min_upper.iloc[0])-float(z423.q_min_lower.iloc[0])<4.0e-6 and
            abs(float(z423.witness_share.iloc[0])-TARGETS['E25_all_substitutions'])<1e-12,
            (float(z423.q_min_upper.iloc[0]) if len(z423) else None))
        z531=cdf[(cdf.row_idx==53197)&(cdf.target=='E25_all_substitutions')&(cdf.pref=='e04_nom')]
        r531=long[(long.row_idx==53197)&(long.target=='E25_all_substitutions')].iloc[0]
        add('fresh_continuous_recomputes_narrow_row53197_nominal_and_not_excluded',
            len(z531)==1 and abs(float(z531.witness_share.iloc[0])-TARGETS['E25_all_substitutions'])<1e-12 and
            ('nominal_witness' in str(r531['e04_cons_E25_all_substitutions_status'])) and
            not str(r531['e04_cons_E25_all_substitutions_status']).startswith('excluded'),
            (float(z531.q_min_upper.iloc[0]) if len(z531) else None, str(r531['e04_cons_E25_all_substitutions_status'])))
    # direct witness checks
    dc=json.load(open(os.path.join(HERE,'stage6_direct_witness_checks.json')))
    add('direct_witnesses_all_feasible', bool(dc.get('all_direct_feasible')) and dc.get('n_checks',0)>=10 and dc.get('row8229_checked',False),
        dc)
    add('direct_witness_T_beta_caps', dc.get('max_direct_max_T',9)<=0.01643+1e-12 and dc.get('max_direct_max_abs_beta',9)<=0.1+1e-12,
        (dc.get('max_direct_max_T'),dc.get('max_direct_max_abs_beta')))
    add('direct_witness_exact_target', dc.get('max_abs_share_error',9)<1e-7, dc.get('max_abs_share_error'))

    audit_path=os.path.join(HERE,'stage6_audit_regressions.json')
    if os.path.exists(audit_path):
        au=json.load(open(audit_path))
        c75=au['combo75']
        add('auditor_combo75_T_error_within_numerical_allowance',
            bool(c75['diff_within_numerical_allowance']) and c75['abs_diff_N300']<=c75['T_err_base'],
            f"diff={c75['abs_diff_N300']:.3e}, T_err_base={c75['T_err_base']:.3e}")
        nz=au['near_zero']
        add('auditor_near_zero_H_within_stationary_balance', bool(nz['H_within_balance']),
            f"H={nz['H']:.3e}, balance={nz['stationary_balance_H_upper']:.3e}")
        r8229=au['row8229']
        add('auditor_row8229_nominal_T_actual',
            0.0163 < r8229['max_nominal_T'] <= 0.01643, r8229['max_nominal_T'])
        add('auditor_row8229_conservative_coupling_sensitivity',
            r8229['max_conservative_T_scale_1']<=0.01643+1e-12 and r8229['max_conservative_T_scale_2']>0.01643,
            (r8229['max_conservative_T_scale_1'],r8229['max_conservative_T_scale_2']))
        alt=au.get('row8229_alt',{})
        add('auditor_row8229_alt_doubled_coupling_witness',
            alt.get('max_conservative_T_scale_2',9)<=0.01643+1e-12 and
            alt.get('max_conservative_abs_beta_scale_2',9)<=0.1+1e-12,
            dict(alt,T_conservative_2x=alt.get('max_conservative_T_scale_2'),
                 beta_conservative_2x=alt.get('max_conservative_abs_beta_scale_2')))
        c12=au.get('combo12_dense_beta',{})
        add('auditor_combo12_dense_beta_interval_covers_converged_and_slope_shift',
            bool(c12.get('converged_inside')) and bool(c12.get('coupling_inside')) and
            c12.get('Blo',1)<=c12.get('beta_with_slope_coupling',9)<=c12.get('Bhi',-1), c12)
        wc0=au.get('williams_cache_combo0',{})
        add('auditor_williams_cache_matches_executable_recompute',
            bool(wc0.get('pquad_match')) and bool(wc0.get('T_err_match')), wc0)
        c32=au.get('combo32_dense_beta',{})
        add('auditor_combo32_dense_beta_interval_covers_direct_and_coupling_shift',
            bool(c32.get('direct_inside')) and bool(c32.get('coupling_inside')) and
            c32.get('Blo',1)<=c32.get('beta_with_plus3e6_coupling',9)<=c32.get('Bhi',-1), c32)
        c35=au.get('combo35_dense_beta',{})
        add('auditor_combo35_dense_beta_interval_covers_direct_peak',
            bool(c35.get('direct_inside')) and c35.get('Blo',1)<=c35.get('beta_direct',9)<=c35.get('Bhi',-1), c35)
        c10=au.get('combo10_dense_beta',{})
        add('auditor_combo10_dense_beta_interval_covers_direct_and_converged',
            bool(c10.get('direct_inside')) and bool(c10.get('converged_inside')) and
            c10.get('Blo',1)<=c10.get('beta_direct',9)<=c10.get('Bhi',-1) and
            c10.get('Blo',1)<=c10.get('beta_converged',9)<=c10.get('Bhi',-1), c10)
        c29=au.get('combo29',{})
        add('auditor_combo29_T_and_beta_within_numerical_allowance',
            bool(c29.get('diff_within_numerical_allowance')) and bool(c29.get('beta_diff_within_allowance')),
            c29)
        add('auditor_row8229_q0_boundary_recorded',
            bool(au['q0'].get('degenerate_q0')) and bool(au['q0'].get('stationary_measure_nonunique')),
            au['q0'])
    else:
        add('auditor_regressions_present', False, 'missing stage6_audit_regressions.json')

    npass=sum(c['passed'] for c in checks)
    pd.DataFrame(checks).to_csv(os.path.join(HERE,'stage6_validation.tsv'),sep='\t',index=False)
    with open(os.path.join(HERE,'stage6_validation.json'),'w') as fh:
        json.dump(dict(n_checks=len(checks),n_passed=npass,all_validations_passed=bool(npass==len(checks)),checks=checks),fh,indent=2); fh.write('\n')
    print(json.dumps(dict(n_checks=len(checks),n_passed=npass,all_validations_passed=bool(npass==len(checks))),indent=2))
    if npass != len(checks): sys.exit(1)

if __name__=='__main__': main()
