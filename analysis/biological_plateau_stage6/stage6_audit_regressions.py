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
    with open(os.path.join(HERE,'stage6_audit_regressions.json'),'w') as fh:
        json.dump(out,fh,indent=2); fh.write('\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
