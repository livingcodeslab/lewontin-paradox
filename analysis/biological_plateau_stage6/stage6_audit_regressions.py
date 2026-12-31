#!/usr/bin/env python3
"""Independent regression measurements for the Stage 6 auditor objections."""
from __future__ import annotations
import os, sys, json, math, warnings
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl, model_q as mq, compute_q_grid as cq
S2=os.path.join(REPO,'analysis','biological_plateau_stage2'); S5=os.path.join(REPO,'analysis','biological_plateau_stage5')
TARGETS={'E25_all_substitutions':520763.0/618192.0,'E25_excluding_CpG_to_TpG':407157.0/504586.0}

def eval_row_at_q(s5r, q):
    s2=pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t')
    d0=s2[(s2.combo_idx==s5r.combo_idx)&(s2.scenario==s5r.scenario)].iloc[0]
    xvals=sorted(s2.log10Nc.unique().tolist())
    rows=cq.work((0,int(s5r.combo_idx),s5r.scenario,str(d0.kind),float(d0.delta),float(d0['mu']),float(d0.U),float(d0.g),
                  float(d0.factor),float(d0.lambda_rate),float(d0.lambda_unc_rel),float(d0.root_quad_err),float(q),xvals))
    d=pd.DataFrame(rows).sort_values('log10Nc')
    return d

def main():
    cont=pd.read_csv(os.path.join(HERE,'stage6_e04_continuous_minima.tsv'),sep='\t')
    s5=pd.read_csv(os.path.join(S5,'stage5_joint_feasibility.tsv'),sep='\t'); s5['row_idx']=np.arange(len(s5),dtype=int)
    s2=pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t')
    out={}
    # row8229 conservative max T at primary and doubled coupling, plus nominal max T
    z=cont[(cont.row_idx==8229)&(cont.target=='E25_all_substitutions')&(cont.pref=='e04_cons')].iloc[0]
    r=s5.iloc[8229]; d=eval_row_at_q(r,float(z.q_min_upper)); f=float(z.witness_f)
    Tb,Bb,Eb=sl.mr.background_arrays(float(r.mu),float(r.p_bg)); Tbg=float(r.background_suppression_scale)*Tb
    vals={}
    for scale in [1.0,2.0]:
        cv=3.0e-6*scale
        a=sl.dense_case_arrays(d.log10Nc.to_numpy(),d['T'].to_numpy(),d['beta'].to_numpy(),d['p_mean'].to_numpy(),d['T_err_base'].to_numpy(),d['beta_err_base'].to_numpy(),cv,scale=1.0)
        vals[f'max_conservative_T_scale_{scale:g}']=float(np.max(f*a['Thi']+(1-f)*Tbg))
        denlo=f*a['Tlo']+(1-f)*Tbg; denhi=f*a['Thi']+(1-f)*Tbg
        bup=(f*a['prod_hi']+(1-f)*Tbg*(Bb+Eb))/denlo
        blo=(f*a['prod_lo']+(1-f)*Tbg*(Bb-Eb))/denhi
        vals[f'max_conservative_abs_beta_scale_{scale:g}']=float(max(np.max(bup),np.max(-blo)))
        if scale==1.0:
            Tagg=f*a['Tcentral']+(1-f)*Tbg
            Bagg=(f*a['Tcentral']*a['Bcentral']+(1-f)*Tbg*Bb)/Tagg
            vals['max_nominal_T']=float(np.max(Tagg)); vals['max_nominal_abs_beta']=float(np.max(np.abs(Bagg)))
    vals.update(dict(q=float(z.q_min_upper),f=f,q_lo=float(z.q_min_lower),q_hi=float(z.q_min_upper)))
    out['row8229']=vals
    # row8053 continuous minima
    out['row8053']={}
    for t in TARGETS:
        z=cont[(cont.row_idx==8053)&(cont.target==t)&(cont.pref=='e04_cons')].iloc[0]
        out['row8053'][t]=dict(q_analytic_lower=float(z.q_analytic_lower),q_min_lower=float(z.q_min_lower),q_min_upper=float(z.q_min_upper),
                               witness_f=float(z.witness_f),witness_share=float(z.witness_share))
    # combo75 numerical T discrepancy vs spectral N=300 and N=400
    qg=pd.read_csv(os.path.join(HERE,'stage6_q_grid_compact.tsv.gz'),sep='\t')
    r75=s5[(s5.combo_idx==75)&(s5.scenario=='sw_g0.05_full')].iloc[0]
    q75=0.93; x75=9.75; stored=qg[(qg.combo_idx==75)&(qg.scenario=='sw_g0.05_full')&(np.abs(qg.q-q75)<1e-12)&(np.abs(qg.log10Nc-x75)<1e-12)].iloc[0]
    Nc=10**x75; mu=float(r75.mu); U=float(r75.U); delta=float(r75.delta); g=float(r75.g); lam=float(r75.lambda_rate); M=.2*Nc
    p,w,_=mq.p_quad_q(Nc,mu,U,delta,q75,4,4); ph,wh,_=mq.p_quad_q(Nc,mu,U,delta,q75,32,24)
    H=float(np.sum(wh*2*ph*(1-ph))); bW=M*mu*(2*(1-ph)*(1-q75)+q75*ph); QW=float(np.sum(wh*(1-ph)**2*(bW/(2*bW+1))))
    bs=M*mu*(2*p*(1-q75)+q75*(1-p)); Ts={}
    for Nord in [300,500]:
        qs=0.0
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            for pp,ww,b in zip(p,w,bs):
                qs+=ww*pp*pp*mq.switching_Q_spectral(Nc,U,b/(2*M),g*pp*pp,lam*pp,N=Nord)
        Ts[Nord]=H+QW+qs
    out['combo75']=dict(stored_T=float(stored['T']),spectral_N300=float(Ts[300]),spectral_N500=float(Ts[500]),
                        abs_diff_N300=abs(float(stored['T'])-Ts[300]),abs_diff_N500=abs(float(stored['T'])-Ts[500]),
                        T_err_base=float(stored['T_err_base']),includes_coupling=False,
                        diff_within_numerical_allowance=bool(max(abs(float(stored['T'])-Ts[300]),abs(float(stored['T'])-Ts[500]))<=float(stored['T_err_base'])))
    # near-zero quadrature balance test from auditor
    Nc0=1e9; mu0=1.17e-8; U0=8.75e-6; delta0=.28; q0=2.5e-13
    o0=mq.stationary_point(Nc0,mu0,U0,delta0,0.05,0.0,q0,full=True)
    M0=.2*Nc0; beta0=2*M0*q0*mu0; c0=4*M0*U0*delta0
    H_balance=2*beta0/c0
    out['near_zero']=dict(q=q0,H=float(o0['H']),p_mean=float(o0['p_mean']),T=float(o0['T']),
                          stationary_balance_H_upper=float(H_balance),H_within_balance=bool(float(o0['H'])<=H_balance*(1+1e-6)+1e-18))
    # q=0 non-unique boundary
    oq0=mq.stationary_point(1e8,1.17e-8,8.75e-6,0.08,0.05,0.0,0.0,full=True)
    out['q0']={k:(bool(v) if isinstance(v,(bool,np.bool_)) else (float(v) if isinstance(v,(int,float,np.floating)) and not (isinstance(v,float) and np.isnan(v)) else None))
               for k,v in oq0.items() if k in ['degenerate_q0','stationary_measure_nonunique','boundary_T_p0','boundary_T_p1','T_right_limit_q0plus']}
    # auditor row8229 alternative doubled-coupling witness at q=.9825, f=.8003378502
    class DummyRow: pass
    dr=DummyRow(); dr.combo_idx=int(r.combo_idx); dr.scenario=str(r.scenario)
    dalt=eval_row_at_q(r,0.9825); falt=0.8003378502
    alt={}
    for scale in [1.0,2.0]:
        cv=3e-6*scale
        aa=sl.dense_case_arrays(dalt.log10Nc.to_numpy(),dalt['T'].to_numpy(),dalt['beta'].to_numpy(),dalt['p_mean'].to_numpy(),dalt['T_err_base'].to_numpy(),dalt['beta_err_base'].to_numpy(),cv,scale=1.0)
        alt[f'max_conservative_T_scale_{scale:g}']=float(np.max(falt*aa['Thi']+(1-falt)*Tbg))
        denlo=falt*aa['Tlo']+(1-falt)*Tbg; denhi=falt*aa['Thi']+(1-falt)*Tbg
        bup=(falt*aa['prod_hi']+(1-falt)*Tbg*(Bb+Eb))/denlo
        blo=(falt*aa['prod_lo']+(1-falt)*Tbg*(Bb-Eb))/denhi
        alt[f'max_conservative_abs_beta_scale_{scale:g}']=float(max(np.max(bup),np.max(-blo)))
        if scale==1.0:
            Ta=falt*aa['Tcentral']+(1-falt)*Tbg
            Ba=(falt*aa['Tcentral']*aa['Bcentral']+(1-falt)*Tbg*Bb)/Ta
            alt['max_nominal_abs_beta']=float(np.max(np.abs(Ba)))
    alt.update(q=0.9825,f=falt)
    out['row8229_alt']=alt
    # auditor combo29 numerical quadrature / slope check
    r29=s5[(s5.combo_idx==29)&(s5.scenario=='sw_g0.178_full')].iloc[0]
    q29=1.0; x29=9.35
    st29=qg[(qg.combo_idx==29)&(qg.scenario=='sw_g0.178_full')&(np.abs(qg.q-q29)<1e-12)&(np.abs(qg.log10Nc-x29)<1e-12)].iloc[0]
    def T_hi29(Nc):
        Mx=.2*Nc; mu29=float(r29.mu); U29=float(r29.U); de29=float(r29.delta); g29=float(r29.g)
        ph,wh,_=mq.p_quad_q(Nc,mu29,U29,de29,q29,32,24)
        H=float(np.sum(wh*2*ph*(1-ph))); bW=Mx*mu29*(2*(1-ph)*(1-q29)+q29*ph); QW=float(np.sum(wh*(1-ph)**2*(bW/(2*bW+1))))
        p,w,_=mq.p_quad_q(Nc,mu29,U29,de29,q29,32,32)
        bs=Mx*mu29*(2*p*(1-q29)+q29*(1-p))
        qs,d=mq._qs_eval_nodes(p,w,bs,Mx,U29,g29,float(r29.lambda_rate),Nc,False,{},16384,False)
        return H+QW+qs
    Nc29=10**x29; th=T_hi29(Nc29); h29=1e-3
    tp=T_hi29(Nc29*math.exp(h29)); tm=T_hi29(Nc29*math.exp(-h29)); beta_true29=((tp-tm)/(2*h29))/th

    # auditor combo10 dense beta interpolation check at q=.9925 x=10.845
    d10=qg[(qg.combo_idx==10)&(qg.scenario=='permanent_g0.014')&(np.abs(qg.q-0.9925)<1e-12)].sort_values('log10Nc')
    a10=sl.dense_case_arrays(d10.log10Nc.to_numpy(float),d10['T'].to_numpy(float),d10['beta'].to_numpy(float),
                             d10['p_mean'].to_numpy(float),d10['T_err_base'].to_numpy(float),d10['beta_err_base'].to_numpy(float),
                             float(d10['coupling_err'].iloc[0]),scale=1.0)
    i10=int(np.argmin(np.abs(sl.XD-10.845))); x10=float(sl.XD[i10])
    r10=s5[(s5.combo_idx==10)&(s5.scenario=='permanent_g0.014')].iloc[0]
    mu10=float(r10.mu); U10=float(r10.U); de10=float(r10.delta); g10=float(r10.g); lam10=float(r10.lambda_rate); q10=0.9925
    def beta10_for(fn):
        Nc=10**x10; hh=1.0e-3; t0=fn(Nc); tp=fn(Nc*math.exp(hh)); tm=fn(Nc*math.exp(-hh))
        return float(((tp-tm)/(2*hh))/t0)
    b10_direct=beta10_for(lambda Nc: mq.stationary_T_only(Nc,mu10,U10,de10,g10,lam10,q10))
    def T10conv(Nc):
        M=.2*Nc
        ph,wh,_=mq.p_quad_q(Nc,mu10,U10,de10,q10,32,24)
        H=float(np.sum(wh*2*ph*(1-ph))); bW=M*mu10*(2*(1-ph)*(1-q10)+q10*ph)
        QW=float(np.sum(wh*(1-ph)**2*(bW/(2*bW+1))))
        p,w,_=mq.p_quad_q(Nc,mu10,U10,de10,q10,32,32)
        bS=M*mu10*(2*p*(1-q10)+q10*(1-p))
        QS=float(sum(ww*pp*pp*mq.qs_exact_b(b,4*M*U10*abs(g10)*pp*pp) for pp,ww,b in zip(p,w,bS)))
        return H+QW+QS
    b10_conv=beta10_for(T10conv)

    # auditor combo35 dense beta interior-peak coverage at q=1 x=9.625
    d35=qg[(qg.combo_idx==35)&(qg.scenario=='sw_g0.178_full')&(np.abs(qg.q-1.0)<1e-12)].sort_values('log10Nc')
    a35=sl.dense_case_arrays(d35.log10Nc.to_numpy(float),d35['T'].to_numpy(float),d35['beta'].to_numpy(float),
                             d35['p_mean'].to_numpy(float),d35['T_err_base'].to_numpy(float),d35['beta_err_base'].to_numpy(float),
                             float(d35['coupling_err'].iloc[0]),scale=1.0)
    i35=int(np.argmin(np.abs(sl.XD-9.625))); x35=float(sl.XD[i35])
    r35=s5[(s5.combo_idx==35)&(s5.scenario=='sw_g0.178_full')].iloc[0]
    o35=mq.stationary_beta_point(10**x35,float(r35.mu),float(r35.U),float(r35.delta),float(r35.g),float(r35.lambda_rate),1.0)
    b35=float(o35['beta'])

    # auditor combo32 dense beta coverage including +3e-6 constant coupling perturb
    d32=qg[(qg.combo_idx==32)&(qg.scenario=='sw_g0.05_full')&(np.abs(qg.q-1.0)<1e-12)].sort_values('log10Nc')
    a32=sl.dense_case_arrays(d32.log10Nc.to_numpy(float),d32['T'].to_numpy(float),d32['beta'].to_numpy(float),
                             d32['p_mean'].to_numpy(float),d32['T_err_base'].to_numpy(float),d32['beta_err_base'].to_numpy(float),
                             float(d32['coupling_err'].iloc[0]),scale=1.0)
    i32=int(np.argmin(np.abs(sl.XD-10.65))); x32=float(sl.XD[i32])
    r32=s5[(s5.combo_idx==32)&(s5.scenario=='sw_g0.05_full')].iloc[0]
    o32=mq.stationary_beta_point(10**x32,float(r32.mu),float(r32.U),float(r32.delta),float(r32.g),float(r32.lambda_rate),1.0)
    b32=float(o32['beta']); T32=float(o32['T']); b32c=b32*T32/(T32+3.0e-6)

    # auditor combo12 high-Nc quadrature-derivative and coupling-slope coverage
    d12=qg[(qg.combo_idx==12)&(qg.scenario=='permanent_g0.014')&(np.abs(qg.q-1.0)<1e-12)].sort_values('log10Nc')
    a12=sl.dense_case_arrays(d12.log10Nc.to_numpy(float),d12['T'].to_numpy(float),d12['beta'].to_numpy(float),
                             d12['p_mean'].to_numpy(float),d12['T_err_base'].to_numpy(float),d12['beta_err_base'].to_numpy(float),
                             float(d12['coupling_err'].iloc[0]),scale=1.0)
    i12=int(np.argmin(np.abs(sl.XD-13.0))); x12=float(sl.XD[i12])
    r12=s5[(s5.combo_idx==12)&(s5.scenario=='permanent_g0.014')].iloc[0]
    mu12=float(r12.mu); U12=float(r12.U); de12=float(r12.delta); g12=float(r12.g); lam12=float(r12.lambda_rate)
    def T12conv(Nc):
        M=.2*Nc
        ph,wh,_=mq.p_quad_q(Nc,mu12,U12,de12,1.0,32,24)
        H=float(np.sum(wh*2*ph*(1-ph))); bW=M*mu12*(2*(1-ph)*0+1.0*ph)
        QW=float(np.sum(wh*(1-ph)**2*(bW/(2*bW+1))))
        p,w,_=mq.p_quad_q(Nc,mu12,U12,de12,1.0,32,32)
        bS=M*mu12*(1.0*(1-p))
        QS=float(sum(ww*pp*pp*mq.qs_exact_b(b,4*M*U12*abs(g12)*pp*pp) for pp,ww,b in zip(p,w,bS)))
        return H+QW+QS
    Nc12=10**x12; h12=1e-3; T12=T12conv(Nc12)
    b12=((T12conv(Nc12*math.exp(h12))-T12conv(Nc12*math.exp(-h12)))/(2*h12))/T12
    b12c=b12 - (1.0e-6/math.log(10.0))/T12
    out['combo12_dense_beta']=dict(x=x12,Bcentral=float(a12['Bcentral'][i12]),
        Blo=float(a12['Blo'][i12]),Bhi=float(a12['Bhi'][i12]),beta_converged=float(b12),
        beta_with_slope_coupling=float(b12c),
        converged_inside=bool(float(a12['Blo'][i12])<=b12<=float(a12['Bhi'][i12])),
        coupling_inside=bool(float(a12['Blo'][i12])<=b12c<=float(a12['Bhi'][i12])))
    # cached Williams error-column consistency at auditor combo0 row
    wc=pd.read_csv(os.path.join(HERE,'stage6_williams_exact_qgrid_compact.tsv.gz'),sep='\t')
    wq0=0.833060614372658
    r0w=wc[(wc.combo_idx==0)&(wc.scenario=='permanent_g0.014')&(np.abs(wc.q-wq0)<1e-9)&(np.abs(wc.log10Nc-11.0)<1e-12)].iloc[0]
    r0s=s2[(s2.combo_idx==0)&(s2.scenario=='permanent_g0.014')].iloc[0]
    o0w=mq.stationary_point(10**float(r0w.log10Nc),float(r0s.mu),float(r0s.U),float(r0s.delta),float(r0s.g),float(r0s.lambda_rate),wq0,full=True)
    out['williams_cache_combo0']=dict(q=wq0,x=float(r0w.log10Nc),
        cached_pquad_err=float(r0w.pquad_err),exec_pquad_err=float(o0w['pquad_err']),
        cached_T_err_base=float(r0w.T_err_base),exec_T_err_base=float(o0w['T_err_base']),
        pquad_match=bool(abs(float(r0w.pquad_err)-float(o0w['pquad_err']))<=1e-12),
        T_err_match=bool(abs(float(r0w.T_err_base)-float(o0w['T_err_base']))<=1e-12))
    out['combo32_dense_beta']=dict(x=x32,Bcentral=float(a32['Bcentral'][i32]),
        Blo=float(a32['Blo'][i32]),Bhi=float(a32['Bhi'][i32]),beta_direct=b32,
        beta_with_plus3e6_coupling=b32c,
        direct_inside=bool(float(a32['Blo'][i32])<=b32<=float(a32['Bhi'][i32])),
        coupling_inside=bool(float(a32['Blo'][i32])<=b32c<=float(a32['Bhi'][i32])))
    out['combo35_dense_beta']=dict(x=x35,Bcentral=float(a35['Bcentral'][i35]),
        Blo=float(a35['Blo'][i35]),Bhi=float(a35['Bhi'][i35]),beta_direct=b35,
        direct_inside=bool(float(a35['Blo'][i35])<=b35<=float(a35['Bhi'][i35])))
    out['combo10_dense_beta']=dict(x=x10,
        Bcentral=float(a10['Bcentral'][i10]), Blo=float(a10['Blo'][i10]), Bhi=float(a10['Bhi'][i10]),
        beta_direct=b10_direct, beta_converged=b10_conv,
        direct_inside=bool(float(a10['Blo'][i10])<=b10_direct<=float(a10['Bhi'][i10])),
        converged_inside=bool(float(a10['Blo'][i10])<=b10_conv<=float(a10['Bhi'][i10])))
    out['combo29']=dict(stored_T=float(st29['T']),converged_quadrature_T=float(th),
                        abs_diff_T=abs(float(st29['T'])-th),T_err_base=float(st29['T_err_base']),
                        diff_within_numerical_allowance=bool(abs(float(st29['T'])-th)<=float(st29['T_err_base'])),
                        beta_true=float(beta_true29),stored_beta=float(st29['beta']),
                        beta_err_base=float(st29['beta_err_base']),
                        beta_diff_within_allowance=bool(abs(float(st29['beta'])-beta_true29)<=float(st29['beta_err_base'])))
    with open(os.path.join(HERE,'stage6_audit_regressions.json'),'w') as fh:
        json.dump(out,fh,indent=2); fh.write('\n')
    print(json.dumps(out,indent=2))
    ok=(bool(out['combo75']['diff_within_numerical_allowance']) and
        bool(out['near_zero']['H_within_balance']) and
        bool(out['combo29']['diff_within_numerical_allowance']) and
        bool(out['combo29']['beta_diff_within_allowance']) and
        out['row8229']['max_conservative_T_scale_1']<=0.01643+1e-12 and
        out['row8229_alt']['max_conservative_T_scale_2']<=0.01643+1e-12 and
        out['row8229_alt']['max_conservative_abs_beta_scale_2']<=0.1+1e-12 and
        bool(out['combo10_dense_beta']['direct_inside']) and bool(out['combo10_dense_beta']['converged_inside']) and bool(out['combo35_dense_beta']['direct_inside']) and bool(out['combo32_dense_beta']['direct_inside']) and bool(out['combo32_dense_beta']['coupling_inside']) and bool(out['combo12_dense_beta']['converged_inside']) and bool(out['combo12_dense_beta']['coupling_inside']) and bool(out['williams_cache_combo0']['pquad_match']) and bool(out['williams_cache_combo0']['T_err_match']))
    if not ok: sys.exit(1)

if __name__=='__main__': main()
