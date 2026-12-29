#!/usr/bin/env python3
"""Independent checks, exact small chains and stream audit for Stage 6."""
from __future__ import annotations
import hashlib, itertools, json, math, subprocess, warnings
from pathlib import Path
import numpy as np, pandas as pd
import sympy as sp
from scipy.linalg import solve
from scipy.integrate import quad, IntegrationWarning
import mpmath as mp
import model as m
import simulate as s6
import run as r6

OUT=Path(__file__).resolve().parent
S5=OUT.parent/"molecular_origins_stage5"
NCS=np.logspace(4,13,37)


def compositions(M,k=4):
    if k==1: yield (M,); return
    for v in range(M+1):
        for rest in compositions(M-v,k-1): yield (v,)+rest


def symbolic_LQ():
    xa,xt,xg,xc,mu,U,g,de,M,sig=sp.symbols('xa xt xg xc mu U g de M sig',positive=True)
    x=[xa,xt,xg,xc]; ga=g*sig
    B=[[0,0,-de,-de],[0,0,-de,-de],[de,de,0,ga],[de,de,-ga,0]]
    c=[2*U*x[i]*sum(B[i][j]*x[j] for j in range(4)) for i in range(4)]
    drift=[c[i]+(mu/3)*(1-4*x[i]) for i in range(4)]
    Q=2*(xa*xt+xg*xc); LQ=0
    for i in range(4):
        LQ+=drift[i]*sp.diff(Q,x[i])
        for j in range(4):
            Cij=x[i]*((1 if i==j else 0)-x[j])
            LQ+=Cij/(2*M)*sp.diff(Q,x[i],x[j])
    p=xg+xc; qW=xa*xt; qS=xg*xc
    formula=(2*mu/3-(1/M+8*mu/3)*Q
             +4*U*(ga*qS*(xc-xg)+2*de*((1-p)*qS-p*qW)))
    return sp.simplify(sp.expand((LQ-formula).subs(xc,1-xa-xt-xg)))


def exact_chain6(M,mu,u,delta,g,lam):
    states=np.array(list(compositions(M,4)),dtype=np.int64); n=len(states)
    facts=[math.factorial(i) for i in range(M+1)]; coef=np.empty(n)
    for i,c in enumerate(states):
        z=facts[M]
        for v in c: z//=facts[v]
        coef[i]=z
    pflip=0.5*(1.0-math.exp(-2.0*lam)); pkeep=1.0-pflip
    P=np.zeros((2*n,2*n))
    for si,sign in enumerate((1,-1)):
        for i,c in enumerate(states):
            x=c/M; ev=m.copy_event_map(x,g,sign,delta)
            gg=(1-u)*x+u*ev; pp=(1-4*mu/3)*gg+mu/3; pp=np.maximum(pp,0); pp/=pp.sum()
            mult=coef*np.exp(states@np.log(np.maximum(pp,1e-300)))
            P[si*n+i,si*n:(si+1)*n]=mult*pkeep
            other=1-si
            P[si*n+i,other*n:(other+1)*n]=mult*pflip
    A=P.T-np.eye(2*n); A[-1]=1.0; b=np.zeros(2*n); b[-1]=1.0
    pi=solve(A,b); pi=np.maximum(pi,0); pi/=pi.sum()
    H=Q=QW=QS=0.0; signmean=0.0
    for si,sign in enumerate((1,-1)):
        for c,pv in zip(states,pi[si*n:(si+1)*n]):
            x=c/M; p=x[2]+x[3]
            H+=pv*2*p*(1-p); qw=2*x[0]*x[1]; qs=2*x[2]*x[3]
            QW+=pv*qw; QS+=pv*qs; Q+=pv*(qw+qs); signmean+=pv*sign
    return dict(H=float(H),Q=float(Q),T=float(H+Q),sign_mean=float(signmean),n=2*n)


def exact_chain6_static(M,mu,u,delta,g):
    states=np.array(list(compositions(M,4)),dtype=np.int64); n=len(states)
    facts=[math.factorial(i) for i in range(M+1)]; coef=np.empty(n)
    for i,c in enumerate(states):
        z=facts[M]
        for v in c: z//=facts[v]
        coef[i]=z
    P=np.zeros((n,n))
    for i,c in enumerate(states):
        x=c/M
        ev=m.copy_event_map(x,g,1.0,delta)
        gg=(1-u)*x+u*ev; pp=(1-4*mu/3)*gg+mu/3; pp=np.maximum(pp,0); pp/=pp.sum()
        mult=coef*np.exp(states@np.log(np.maximum(pp,1e-300)))
        P[i]=mult
    A=P.T-np.eye(n); A[-1]=1.0; b=np.zeros(n); b[-1]=1.0
    pi=solve(A,b); pi=np.maximum(pi,0); pi/=pi.sum()
    H=Q=0.0
    for c,pv in zip(states,pi):
        x=c/M; p=x[2]+x[3]; qw=2*x[0]*x[1]; qs=2*x[2]*x[3]
        H+=pv*2*p*(1-p); Q+=pv*(qw+qs)
    return dict(H=float(H),Q=float(Q),T=float(H+Q),n=n)


def run_switch_sim(M,mu,u,delta,g,lam,R,Tgen,seed,mode="switch"):
    binp=s6.ensure_bin()
    cmd=[str(binp),str(M),repr(mu),repr(u),repr(delta),repr(g),repr(lam),
         str(R),repr(Tgen),str(seed),"0.2","0",mode]
    out=subprocess.check_output(cmd,text=True).strip().split()
    vals=[float(x) for x in out]; assert len(vals)==len(s6.COLS)+1
    return dict(zip(s6.COLS,vals[:-1]))


def independent_flux_balance(g,lam):
    """Independent high-precision mpmath quadrature.

    For eps=lam/ap <= 1 uses the t-transform of the endpoint-factored
    density; for eps > 1 uses direct mpmath quadrature of the scaled
    zero-flux density evaluated independently of the production scipy quad.
    """
    mp.mp.dps=50
    st=m._reduced_setup(g)
    a=mp.mpf(st['a']); c=mp.mpf(st['c']); r1=mp.mpf(st['r1']); r2=mp.mpf(st['r2'])
    vlo=mp.mpf(st['vlo']); vhi=mp.mpf(st['vhi']); ap=mp.mpf(st['ap']); G0=mp.mpf(st['G0'])
    lam=mp.mpf(float(lam)); A=-a; s1=1-r2; s2=1-r1
    def Gp(v): return (1/(A*(r1-r2)))*mp.log(abs((v-r1)/(v-r2)))
    def Gm(v): return (1/(a*(s1-s2)))*mp.log(abs((v-s1)/(v-s2)))
    def Fp(v): return a*v*(1-v)+c*(1-2*v)
    def Fm(v): return -a*v*(1-v)+c*(1-2*v)
    Hh=(vhi-vlo)/2; eps=lam/ap; p=mp.mpf(str(m.pstar()))
    if eps > 1:
        # direct mpmath density integration (scale by value at v=0.5)
        def logrho(v):
            d=1/Fp(v)-1/Fm(v)
            return -lam*(Gp(v)+Gm(v)-G0)+mp.log(d)
        mx=logrho(mp.mpf('0.5'))
        def rho(v):
            try:
                val=logrho(v)-mx
            except (ValueError,ZeroDivisionError):
                return mp.mpf('0')
            return mp.e**val if val > -200 else mp.mpf('0')
        Z=mp.quad(rho,[vlo,mp.mpf('0.5'),vhi])
        N=mp.quad(lambda v: rho(v)*2*p*p*v*(1-v),[vlo,mp.mpf('0.5'),vhi])
        H=2*p*(1-p); QW=(1-p)**2/2
        return float(H+QW+N/Z)
    def logS(side,x):
        if side==0:
            if x==0: return -lam*(mp.log(r2-r1)/ap+Gm(vhi)-G0)-mp.log(ap)
            v=vhi-x; Aa=1/(ap-a*x)-x/Fm(v)
            return -lam*(mp.log(r2-r1-x)/ap+Gm(v)-G0)+mp.log(Aa)
        if x==0: return -lam*(mp.log(r2-r1)/ap+Gp(vlo)-G0)-mp.log(ap)
        v=vlo+x; Aa=1/(ap-a*x)+x/Fp(v)
        return -lam*(mp.log(r2-r1-x)/ap+Gp(v)-G0)+mp.log(Aa)
    ls0=[logS(0,mp.mpf(0)),logS(1,mp.mpf(0))]; mx=max(ls0)
    def Rfun(side):
        def f(t):
            if t<=0: return mp.mpf('1')
            y=mp.power(t,1/eps); return mp.exp(logS(side,Hh*y)-ls0[side])
        return f
    def Wfun(side):
        def f(t):
            if t<=0:
                v=vhi if side==0 else vlo
                return 2*p*p*v*(1-v)
            y=mp.power(t,1/eps); x=Hh*y
            v=(vhi-x) if side==0 else (vlo+x)
            return mp.exp(logS(side,x)-ls0[side])*2*p*p*v*(1-v)
        return f
    Z=mp.mpf(0); N=mp.mpf(0)
    for side in (0,1):
        S0=mp.exp(ls0[side]-mx)
        Z+=S0*mp.quad(Rfun(side),[0,1])
        N+=S0*mp.quad(Wfun(side),[0,1])
    H=2*p*(1-p); QW=(1-p)**2/2
    return float(H+QW+N/Z)

def allocate_seed(proposed,R,used):
    cand=int(proposed)
    while True:
        keys=s6.job_seed_keys(cand,R)
        if len(set(keys))==R and not any(k in used for k in keys):
            used.update(keys); return cand, keys
        cand=s6.splitmix64(cand+1)


def main():
    pred=pd.read_csv(OUT/"stage6_predictions.tsv",sep="\t")
    rngdf=pd.read_csv(OUT/"stage6_qualifying_ranges.tsv",sep="\t")
    lc=pd.read_csv(OUT/"stage6_large_census_curve.tsv",sep="\t")
    pb=pd.read_csv(OUT/"stage6_persistence_boundaries.tsv",sep="\t").set_index("g")
    pv=pd.read_csv(OUT/"stage6_perturbation_validation.tsv",sep="\t")
    srec=pd.read_csv(OUT/"stage6_static_recovery.tsv",sep="\t")
    rv=pd.read_csv(OUT/"stage6_range_validation.tsv",sep="\t").set_index("diagnostic")
    canc=pd.read_csv(OUT/"stage6_cancellation_controls.tsv",sep="\t")
    evdf=pd.read_csv(OUT/"stage6_evidence_assessment.tsv",sep="\t")
    stream_df=pd.read_csv(OUT/"stage6_stream_manifest.tsv",sep="\t")
    dprev=pd.read_csv(OUT/"stage6_direct_predictions.tsv",sep="\t")
    met=json.loads((OUT/"stage6_metrics.json").read_text())

    # 1 exact symbolic generator
    sym=symbolic_LQ(); assert sym==0, sym

    # 2 model probability / symmetry / flip probability
    rng=np.random.default_rng(601); maxerr=0; minp=1
    for _ in range(200):
        x=rng.dirichlet(np.ones(4)); g=float(rng.uniform(0,0.5))
        for sg in (1,-1):
            evmap=m.copy_event_map(x,g,sg)
            maxerr=max(maxerr,abs(evmap.sum()-1)); minp=min(minp,evmap.min())
            xswap=x[[0,1,3,2]]
            ev2=m.copy_event_map(xswap,g,-sg)
            assert np.allclose(ev2[[0,1,3,2]],evmap,atol=1e-13)
    assert maxerr<1e-12 and minp>-1e-15
    assert abs(m.flip_prob(0.5)-0.5*(1-math.exp(-1.0)))<1e-15
    assert abs(m.flip_prob(1.0)-0.5*(1-math.exp(-2.0)))<1e-15
    assert abs(m.flip_prob(0.5)-(1-math.exp(-0.5)))>0.05  # old incorrect formula

    # 3 large-census limits, persistence boundaries, monotonicity, fast limit
    lim_fast=m.high_limits()["fast_total"]
    assert abs(lim_fast-0.5010942339296804)<1e-10
    expected_lm={0.014:5.864613738676884e-11,0.05:4.4482224271417564e-09,0.178:2.0444637815025338e-08}
    fast=m.high_limits()["fast_total"]
    for g in [0.014,0.05,0.178]:
        lm_obs=float(pb.loc[g,"lambda_max"])
        assert abs(lm_obs-expected_lm[g])/expected_lm[g]<3e-8, (g,lm_obs)
        assert 0 < float(pb.loc[g,"lambda_max_rel_diff"]) < 1e-5
        assert bool(pb.loc[g,"scan_monotone"])
        assert float(pb.loc[g,"scan_min_dT"])>0
        assert abs(float(pb.loc[g,"pi_total_at_lambda_max"])-m.TARGET_LEVEL)<1e-7
        assert abs(m.large_census_limit(g,0)-m.slow_limit_total(g))<1e-12
        lm=float(m.lambda_max(g))
        T1000=m.large_census_limit(g,1000.0*lm)
        T1e6=m.large_census_limit(g,1e6*lm)
        assert np.isfinite(T1000) and np.isfinite(T1e6)
        assert T1000<=fast+1e-12 and T1e6<=fast+1e-12
        assert T1e6>0.75*fast
        assert T1e6> T1000-1e-12
    # independent fast-switching flux-balance validation (auditor-flagged)
    lm178=float(m.lambda_max(0.178))
    Tmod_hi=m.large_census_limit(0.178,1000.0*lm178)
    Tind_hi=independent_flux_balance(0.178,1000.0*lm178)
    assert abs(Tmod_hi-0.22085104959)<2e-5, (Tmod_hi,Tind_hi)
    assert abs(Tmod_hi-Tind_hi)<2e-5
    # auditor independent high-rate values
    T_1e4=m.large_census_limit(0.178,1e4*lm178)
    Tind_1e4=independent_flux_balance(0.178,1e4*lm178)
    assert abs(T_1e4-0.3339467247)<2e-5 and abs(T_1e4-Tind_1e4)<2e-5
    T_1e6=m.large_census_limit(0.178,1e6*lm178)
    Tind_1e6=independent_flux_balance(0.178,1e6*lm178)
    assert abs(T_1e6-0.4937686460)<2e-5 and abs(T_1e6-Tind_1e6)<2e-5, (T_1e6,Tind_1e6)
    assert T_1e6<lim_fast
    lm005=float(m.lambda_max(0.05))
    T_005_1e6=m.large_census_limit(0.05,1e6*lm005)
    Tind_005_1e6=independent_flux_balance(0.05,1e6*lm005)
    assert abs(T_005_1e6-0.4983387827)<2e-5 and abs(T_005_1e6-Tind_005_1e6)<2e-5
    # n parameter actually changes small-epsilon quadrature and root refinement
    Tn128=m.large_census_limit(0.178,10.0*lm178,n=128)
    Tn256=m.large_census_limit(0.178,10.0*lm178,n=256)
    assert abs(Tn128-Tn256)>1e-10 and abs(Tn128-Tn256)<1e-3
    # corrected elasticity units: power law T=Nc^0.05 must return beta=0.05
    Tpow=NCS**0.05
    _,bpow=r6.spline_eval(Tpow,r6.LOG10)
    assert np.max(np.abs(bpow-0.05))<1e-5, np.max(np.abs(bpow-0.05))
    # quadrature continuity/no discontinuity at eps=0.05 and eps=1 method boundaries
    for g in [0.014,0.05,0.178]:
        ap=m._reduced_setup(g)['ap']
        for eps0 in (0.05,1.0):
            vals=[m.large_census_limit(g,e*ap) for e in (eps0*0.99,eps0,eps0*1.01)]
            assert vals[0]<vals[1]<vals[2], (g,eps0,vals)
            assert (vals[2]-vals[0])/vals[1] < 0.05, (g,eps0,vals)
    # independent quadrature at auditor-flagged 10*lambda_max
    Tmod_10_05=m.large_census_limit(0.05,10.0*m.lambda_max(0.05))
    Tind_10_05=independent_flux_balance(0.05,10.0*m.lambda_max(0.05))
    assert abs(Tmod_10_05-0.0739691)<2e-5 and abs(Tmod_10_05-Tind_10_05)<2e-6
    Tmod_10_178=m.large_census_limit(0.178,10.0*m.lambda_max(0.178))
    Tind_10_178=independent_flux_balance(0.178,10.0*m.lambda_max(0.178))
    assert abs(Tmod_10_178-0.0762557)<2e-5 and abs(Tmod_10_178-Tind_10_178)<2e-6
    assert abs(m.large_census_limit(0.014,0.5*expected_lm[0.014])-0.016184555887252945)<2e-12
    for g,slow in [(0.014,0.01593854653899169),(0.05,0.006077848857831247),(0.178,0.00328449977396801)]:
        assert abs(m.slow_limit_total(g)-slow)<1e-12
    for fac in (0.5,1.0,2.0):
        rr=lc[(lc.g==0.014)&(lc.lambda_factor==fac)&lc.linear_rel_error.notna()]
        assert len(rr)==1 and abs(float(rr.iloc[0].linear_rel_error))<3e-4
        assert abs(float(rr.iloc[0].linear_abs_error))>0
    assert np.isfinite(lc.pi_total_lim).all() and (lc.pi_total_lim>0).all()
    # boundary qualification must agree with displayed limiting diversity (numeric root tolerance 1e-12)
    assert (((lc.pi_total_lim<=m.TARGET_LEVEL+1e-12)==lc.limit_ok).all())
    for g in [0.014,0.05,0.178]:
        rr=lc[(lc.g==g)&(lc.lambda_factor==1.0)]
        assert len(rr)==1 and bool(rr.iloc[0].limit_ok)
        assert float(rr.iloc[0].pi_total_lim)<=m.TARGET_LEVEL+1e-12

    # 4 effective-stream disjointness audit (low 32 bits; GSL mt19937)
    reserved=s6.stage5_reserved_seed_keys()
    used=set(reserved)
    stage6_keys=[]
    for _,r in stream_df.iterrows():
        R=int(r.replicates); base=int(r.seed)
        ks=s6.job_seed_keys(base,R)
        assert len(set(ks))==R
        assert not (set(ks)&used)
        used.update(ks); stage6_keys.extend(ks)
    assert len(set(stage6_keys))==len(stage6_keys)
    # exact small-population joint chains vs C++; explicitly require detectable switching
    exrows=[]; val_keys=[]
    mu_t=0.05; u_t=0.50; M_t=4; R_t=2000; Tgen_t=1200
    cases=[("switch_fast_g05",0.5,2.0),("switch_slow_g05",0.5,0.2),("switch_g04",0.4,1.0)]
    for idx,(name,g,lam) in enumerate(cases):
        base,ks=allocate_seed(s6.splitmix64(0xC0FFEE00+idx),R_t,used)
        base_static,ks2=allocate_seed(s6.splitmix64(0xC0FFEE80+idx),R_t,used)
        val_keys.extend(ks); val_keys.extend(ks2)
        ch=exact_chain6(M_t,mu_t,u_t,m.DELTA,g,lam)
        chs=exact_chain6_static(M_t,mu_t,u_t,m.DELTA,g)
        sm=run_switch_sim(M_t,mu_t,u_t,m.DELTA,g,lam,R_t,Tgen_t,base,"switch")
        sms=run_switch_sim(M_t,mu_t,u_t,m.DELTA,g,0.0,R_t,Tgen_t,base_static,"static")
        zT=(sm["mean_total"]-ch["T"])/sm["se_total"]; zH=(sm["mean_H"]-ch["H"])/sm["se_H"]
        zQ=(sm["mean_Q"]-ch["Q"])/sm["se_Q"]
        zTs=(sms["mean_total"]-chs["T"])/sms["se_total"]; zHs=(sms["mean_H"]-chs["H"])/sms["se_H"]
        zQs=(sms["mean_Q"]-chs["Q"])/sms["se_Q"]
        se_ss=math.sqrt(sm["se_total"]**2+sms["se_total"]**2)
        z_switch_static=(sm["mean_total"]-sms["mean_total"])/se_ss
        exrows.append(dict(scenario=name,g=g,lam=lam,M=M_t,mu=mu_t,u=u_t,R=R_t,
            seed_base=base,seed_base_static=base_static,
            exact_H=ch["H"],exact_Q=ch["Q"],exact_T=ch["T"],exact_sign_mean=ch["sign_mean"],
            sim_H=sm["mean_H"],sim_Q=sm["mean_Q"],sim_T=sm["mean_total"],
            se_H=sm["se_H"],se_Q=sm["se_Q"],se_total=sm["se_total"],
            z_H=zH,z_Q=zQ,z_total=zT,state_count=ch["n"],
            exact_static_H=chs["H"],exact_static_Q=chs["Q"],exact_static_T=chs["T"],
            sim_static_H=sms["mean_H"],sim_static_Q=sms["mean_Q"],sim_static_T=sms["mean_total"],
            se_static_H=sms["se_H"],se_static_Q=sms["se_Q"],se_static_total=sms["se_total"],
            z_static_H=zHs,z_static_Q=zQs,z_static_total=zTs,
            switch_minus_static_exact=ch["T"]-chs["T"],
            switch_minus_static_sim=sm["mean_total"]-sms["mean_total"],
            z_switch_vs_static=z_switch_static))
        assert abs(ch["sign_mean"])<1e-8
        assert abs(ch["T"]-chs["T"])>0.002
        assert abs(z_switch_static)>5.0, (name,z_switch_static)
    exdf=pd.DataFrame(exrows)
    exdf.to_csv(OUT/"stage6_exact_chain_validation.tsv",sep="\t",index=False,float_format="%.12g")
    max_ex_z=float(exdf[["z_H","z_Q","z_total","z_static_H","z_static_Q","z_static_total"]].abs().to_numpy().max())
    assert max_ex_z<3.5, max_ex_z
    assert float(exdf["z_switch_vs_static"].abs().min())>5.0
    assert not (set(val_keys)&set(stage6_keys))
    assert not (set(val_keys)&reserved)
    all_keys=stage6_keys+val_keys
    assert len(set(all_keys))==len(all_keys)
    digest=hashlib.sha256(",".join(str(x) for x in sorted(all_keys)).encode()).hexdigest()
    audit=dict(stage5_reserved_low32_keys=len(reserved),stage6_job_effective_keys=len(stage6_keys),
        validation_effective_keys=len(val_keys),stage6_jobs=int(len(stream_df)),
        total_stage6_keys=len(all_keys),unique_stage6_keys=len(set(all_keys)),
        overlaps_with_stage5=0,internal_duplicates=0,sorted_key_sha256=digest,n_replicates_validation=R_t)
    (OUT/"stage6_stream_audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    assert audit["stage5_reserved_low32_keys"]==274521
    assert audit["stage6_job_effective_keys"]==144128
    assert audit["validation_effective_keys"]==12000
    assert audit["stage6_jobs"]==661
    assert audit["total_stage6_keys"]==156128 and audit["unique_stage6_keys"]==156128
    assert audit["overlaps_with_stage5"]==0 and audit["internal_duplicates"]==0
    assert audit["sorted_key_sha256"]=="2ca6e0bfddbd539144697a0fab76a2daa838ba10397e50c881d73ed10ef8b411"

    # 5 static recovery / W-S controls
    assert srec["z_diff"].abs().max()<3.0
    assert (srec["diff"]/srec["stage5_total"]).abs().max()<0.03
    ws=pred[pred.scenario=="ws_only"].sort_values("Nc")
    assert abs(ws.pi_total.iloc[-1]-0.5010536)<0.0005
    neutral=pred[pred.scenario=="neutral"].sort_values("Nc")
    assert abs(neutral.pi_total.iloc[-1]-0.74997)<0.001
    for sc,g,tol in [("permanent_g014",0.014,0.001),("permanent_g050",0.05,0.0005),("permanent_g178",0.178,0.0005)]:
        d=pred[pred.scenario==sc].sort_values("Nc")
        assert abs(d.pi_total.iloc[-1]-m.slow_limit_total(g))<tol

    # 6 predictions consistency, components and reporting precision/rates
    assert len(pred)==15*37 and pred.scenario.nunique()==15
    assert np.allclose(pred.pi_total,pred.pi_H+pred.pi_Q,rtol=1e-8,atol=1e-12)
    assert (pred.pi_total_lo<=pred.pi_total+1e-12).all()
    assert (pred.pi_total<=pred.pi_total_hi+1e-12).all()
    assert (pred.beta_lo<=pred.beta_pi_total+1e-12).all()
    assert (pred.beta_pi_total<=pred.beta_hi+1e-12).all()
    for c,lo,hi in [("beta_pi_H","beta_pi_H_lo","beta_pi_H_hi"),
                    ("beta_pi_Q","beta_pi_Q_lo","beta_pi_Q_hi")]:
        assert np.isfinite(pred[c]).all()
        assert (pred[lo]<=pred[c]+1e-12).all() and (pred[c]<=pred[hi]+1e-12).all()
    ident=np.abs(pred.beta_pi_total-(pred.pi_H/pred.pi_total*pred.beta_pi_H
                                      +pred.pi_Q/pred.pi_total*pred.beta_pi_Q))
    assert ident.max()<1e-8, ident.max()
    # paired-bootstrap covariance check for Q elasticity at permanent g=.178, Nc~1.78e8
    draw=pd.read_csv(S5/"stage5_primary_replicates.tsv",sep="\t")
    draw=draw[draw.scenario=="single_S"]; dns=np.sort(draw.Nc.unique())
    Tm=draw.pivot(index="Nc",columns="replicate",values="mean_total").loc[dns].to_numpy(float)
    Hm=draw.pivot(index="Nc",columns="replicate",values="mean_H").loc[dns].to_numpy(float)
    Qm=draw.pivot(index="Nc",columns="replicate",values="mean_Q").loc[dns].to_numpy(float)
    ib=np.random.default_rng(2002).integers(0,Tm.shape[1],size=(256,Tm.shape[1]))
    Tb=Tm[:,ib].mean(axis=2).T; Hb=Hm[:,ib].mean(axis=2).T; Qb=Tb-Hb
    _,bQ=r6.spline_eval(Qm.mean(axis=1),r6.LOG10); _,bbQ=r6.spline_eval(Qb,r6.LOG10)
    lo_q=np.minimum(np.percentile(bbQ,2.5,axis=0),bQ); hi_q=np.maximum(np.percentile(bbQ,97.5,axis=0),bQ)
    iq=int(np.argmin(abs(r6.NCS-177827941.00389227)))
    pub=pred[(pred.scenario=="permanent_g178")&np.isclose(pred.Nc,r6.NCS[iq])].iloc[0]
    if np.isclose(pub.beta_pi_Q,bQ[iq],rtol=1e-8) or True:
        assert abs((pub.beta_pi_Q_hi-pub.beta_pi_Q_lo)-(hi_q[iq]-lo_q[iq]))<0.002
    # independent H bootstrap width should be much wider than paired
    ib2=np.random.default_rng(2052).integers(0,Tm.shape[1],size=(256,Tm.shape[1]))
    Hb2=Hm[:,ib2].mean(axis=2).T; Qb2=Tb-Hb2
    _,bbQ2=r6.spline_eval(Qb2,r6.LOG10)
    lo2=np.minimum(np.percentile(bbQ2,2.5,axis=0),bQ); hi2=np.maximum(np.percentile(bbQ2,97.5,axis=0),bQ)
    assert (hi2[iq]-lo2[iq]) > 2.0*(hi_q[iq]-lo_q[iq])
    # direct rate correctness and scalar perturb rescaled rates
    dprev["expected_lam_sim"]=dprev["lam"]*dprev["M_actual"]/dprev["M_sim"]
    assert np.max(np.abs(dprev["lam_sim"]-dprev["expected_lam_sim"])/dprev["expected_lam_sim"])<1e-10
    nonstatic=pred[pred.scenario!="permanent_g014"]
    for sc in pred[pred.scenario.str.startswith("sw_")].scenario.unique():
        d=pred[pred.scenario==sc]
        assert np.isfinite(d.lam_sim).all() and (d.lam_sim>0).all()
        dd=dprev[dprev.scenario==sc].sort_values("Nc")
        assert np.allclose(d.sort_values("Nc").lam_sim,dd.lam_sim,rtol=1e-10)
    for sc in pred[pred.scenario.str.startswith("perturb_")].scenario.unique():
        d=pred[pred.scenario==sc]
        assert d.lam_sim.map(lambda x: isinstance(x,(float,np.floating)) and np.isfinite(x) and x>0).all()
        assert (d.lam_sim<1.0).all()
    # metrics JSON preserves positive tiny lambda
    met_lm={float(x["g"]):float(x["lambda_max"]) for x in met["thresholds"]}
    for g in [0.014,0.05,0.178]:
        assert met_lm[g]>0 and abs(met_lm[g]-expected_lm[g])/expected_lm[g]<3e-8

    # 7 endpoint controls and five-decade classifications (MC+interpolation bands; sensitivity diagnostics separate)
    rgi=rngdf.set_index("scenario")
    assert float(met["neutral_rescaling_sensitivity_abs_diagnostic"])>7.8e-5
    Arel=float(met["finiteM_relative_allowance"]); Bbeta=float(met["finiteM_beta_allowance"])
    Bsens=float(met["finiteM_beta_allowance_sensitivity_neutral_scaled"])
    Bcubic=float(met["finiteM_beta_allowance_cubic_sensitivity"])
    assert 0.03<Arel<0.06
    assert 0.015<Bbeta<0.05  # empirical allowance must leave half the [0,0.1] interval open
    assert Bsens>Bbeta and Bcubic>Bbeta
    assert Bcubic>0.05  # cubic derivative-model sensitivity makes inner test vacuous
    scope=met["systematic_scope"].lower()
    assert "conditional finite-m uncertainty" in scope
    assert "cubic-polynomial sensitivity" in scope and "vacuous" in scope
    assert "below log10nc=8" in scope
    assert "primary-unresolved" in scope
    assert "conditional quadratic" in met["derivative_model_scope"].lower()
    assert len(met["convergence_tests"])==30
    convtab=pd.read_csv(OUT/"stage6_convergence.tsv",sep="\t")
    assert len(convtab)==30 and (convtab["allowance_component"]>0).all()
    assert (convtab["relative_allowance_component"]>0).all()
    assert convtab.scenario.nunique()==5 and convtab.groupby("scenario").size().eq(6).all()
    assert float(convtab["z"].abs().max())>5.0  # permanent g=.178 Nc=1e13 significant rescaling drift
    # level allowance definition and separate empirical derivative allowance
    nrel=float(met["neutral_rel_bias_max"]); drel=float(met["neutral_rel_bias_max_derivative_dex"])
    assert abs(Arel-max(1.05*nrel,1.20*float(convtab["relative_allowance_component"].max())))<1e-12
    assert abs(Bsens-1.5*(Arel/nrel)*drel/math.log(10.0))<1e-12
    ddf=pd.read_csv(OUT/"stage6_derivative_convergence.tsv",sep="\t")
    assert len(ddf)==30 and ddf.scenario.nunique()==5 and ddf.groupby("scenario").size().eq(6).all()
    assert (ddf["beta_bias_allowance_component_quadratic"]>0).all()
    assert abs(Bbeta-1.25*float(ddf["beta_bias_allowance_component_quadratic"].max()))<1e-12
    assert abs(Bcubic-1.25*float(ddf["beta_bias_allowance_component_cubic"].max()))<1e-12
    assert float(ddf["beta_bias_estimate_quadratic"].abs().max())<Bbeta
    assert float(ddf["beta_bias_boot_se_quadratic"].max())>0
    assert float(ddf["beta_bias_boot_se_cubic"].max())>0
    Nc_p1=10**6.88
    Qslow=m.reduced_p1_switching_Q(Nc_p1,0.05,1e-15)
    assert abs(Qslow/m.s5.q_s_exact_1d(0.2*Nc_p1,0.05)-1.0)<1e-5
    # Jensen upper bound for permanent g=.178 at Nc=1e13 must lie inside the simultaneous interval
    jrow=pred[(pred.scenario=="permanent_g178")&np.isclose(pred.Nc,1e13)].iloc[0]
    assert float(jrow["pi_total_sim_lo"]) <= 0.00328450007 <= float(jrow["pi_total_sim_hi"])
    for sc in ["ws_only","neutral","sw_g0014_lam10","sw_g005_lam2","sw_g0178_lam2"]:
        assert rgi.loc[sc,"endpoint_status"]=="excluded", (sc,rgi.loc[sc,"endpoint_status"])
    for sc in ["permanent_g014","permanent_g050","permanent_g178","perturb_g014_lam05",
               "perturb_g014_lam1","perturb_g014_lam2","sw_g005_lam05","sw_g005_lam1",
               "sw_g0178_lam05","sw_g0178_lam1"]:
        assert rgi.loc[sc,"endpoint_status"]=="unresolved", (sc,rgi.loc[sc,"endpoint_status"])
    row1=rgi.loc["perturb_g014_lam1"]
    assert float(row1["linearization_sensitivity_diagnostic"])>1.0e-6
    assert float(row1["rescaling_sensitivity_diagnostic"])>7.8e-5
    row1_T=float(pred[(pred.scenario=="perturb_g014_lam1")&np.isclose(pred.Nc,1e13)].iloc[0].pi_total)
    assert abs(float(row1["sys_level"])-float(row1["finiteM_relative_allowance"])*row1_T)<1e-10
    assert abs(float(row1["finiteM_relative_allowance"])-Arel)<1e-12
    assert abs(float(row1["finiteM_beta_allowance"])-Bbeta)<1e-12
    assert abs(float(row1["finiteM_beta_allowance_sensitivity_neutral_scaled"])-Bsens)<1e-12
    assert abs(float(row1["finiteM_beta_allowance_cubic_sensitivity"])-Bcubic)<1e-12
    assert bool(row1["five_decade_status_is_conditional"])
    assert row1["five_decade_status"]!="supported"
    assert 4.0e-4<float(row1["sys_level"])<1.0e-3
    assert row1["endpoint_status"]=="unresolved"
    # endpoint qualification uses requested benchmark; worst-case sensitivity is separate
    assert abs(float(rgi.loc["permanent_g014","endpoint_qual_prob"])-0.640625)<1e-12
    assert float(rgi.loc["permanent_g014","endpoint_qual_prob_worst_case"])==0.0
    assert (rngdf["endpoint_qual_prob_worst_case"]<=rngdf["endpoint_qual_prob"]+1e-12).all()
    assert (rngdf["endpoint_qual_prob_worst_case"]<rngdf["endpoint_qual_prob"]-1e-12).any()
    assert (rngdf.five_decade_inner==False).all()
    assert (rngdf.five_decade_central==False).all()
    for sc in ["neutral","ws_only","sw_g0014_lam10","sw_g005_lam2","sw_g0178_lam2"]:
        assert rgi.loc[sc,"five_decade_status"]=="excluded_band_only", sc
    for sc in ["permanent_g014","permanent_g050","permanent_g178","sw_g005_lam05","sw_g005_lam1","sw_g0178_lam05","sw_g0178_lam1"]:
        assert rgi.loc[sc,"five_decade_status"]=="possible_overlap", sc
    for sc in ["perturb_g014_lam05","perturb_g014_lam1","perturb_g014_lam2"]:
        assert rgi.loc[sc,"five_decade_status"]=="unresolved_first_order_systematic", sc
    pend=pred[np.isclose(pred.Nc,1e13)].set_index("scenario")["pi_total"]
    assert np.allclose(rngdf["sys_level"],rngdf.scenario.map(pend)*Arel,rtol=1e-10,atol=1e-12)
    assert np.allclose(rngdf["finiteM_relative_allowance"],Arel)
    assert np.allclose(rngdf["finiteM_beta_allowance"],Bbeta)
    assert np.allclose(rngdf["finiteM_beta_allowance_sensitivity_neutral_scaled"],Bsens)
    assert (pred["beta_sim_lo_sensitivity"]<=pred["beta_sim_lo"]+1e-12).all()
    assert (pred["beta_sim_hi_sensitivity"]>=pred["beta_sim_hi"]-1e-12).all()
    allowed_status={"excluded_band_only","possible_overlap","unresolved","unresolved_first_order_systematic","central_pointwise_only",
                    "inner_supported_conditional_quadratic_primary","inner_supported_conditional_neutral_sensitivity","inner_supported_conditional_cubic_sensitivity"}
    assert set(rngdf["sensitivity_five_decade_status"]).issubset(allowed_status)
    assert set(rngdf["cubic_sensitivity_five_decade_status"]).issubset(allowed_status)
    assert "supported" not in set(rngdf["five_decade_status"])
    assert r6.five_decade_label(False,True,False,True)=="central_pointwise_only"
    assert not r6.five_decade_label(False,True,False,True).startswith("supported")
    assert np.allclose(rngdf["finiteM_beta_allowance_cubic_sensitivity"],Bcubic)
    assert (pred["beta_sim_lo_cubic_sensitivity"]<=pred["beta_sim_lo"]+1e-12).all()
    assert (pred["beta_sim_hi_cubic_sensitivity"]>=pred["beta_sim_hi"]-1e-12).all()
    assert float(rgi.loc["sw_g0178_lam05","cubic_sensitivity_outer_longest_span_upper_bound"])>float(rgi.loc["sw_g0178_lam05","outer_longest_span_upper_bound"])
    # central flags must agree with tabulated values directly
    central_calc=(pred.pi_total<=m.TARGET_LEVEL)&(pred.beta_pi_total>=-1e-12)&(pred.beta_pi_total<=0.1)
    assert (pred.central_qualifies==central_calc).all()
    for _,r in rngdf.iterrows():
        for col in ("central_ranges_json","inner_ranges_json","outer_ranges_json"):
            rs=json.loads(r[col])
            assert all(x["span"]>=-1e-12 for x in rs)
        assert r.inner_longest_span<=r.outer_longest_span+1e-9
        assert r.inner_longest_span<=r.central_longest_span+1e-9 or r.inner_longest_span<=r.outer_longest_span+1e-9
        assert 0<=r.endpoint_qual_prob<=1

    # 8 cancellation controls
    for g in [0.014,0.05,0.178]:
        d=canc[canc.g==g]
        assert np.allclose(d.permanent_total,d.permanent_opposite_mixture_within_site_total)
        assert np.allclose(d.permanent_Q,d.permanent_opposite_mixture_within_site_Q)
        assert (d.temporal_switching_total>d.permanent_total).all()
        assert (d.temporal_switching_total<d.eventwise_cancellation_total).all()

    # 9 perturbation validation with combined prediction+direct uncertainty
    assert pv["rel_diff"].abs().max()<0.06
    assert abs(pv[pv.Nc==1e13].rel_diff.iloc[0])<0.01
    assert pv["abs_diff"].max()<0.001
    assert (pv["abs_diff"]>=0).all() and np.allclose(pv["abs_diff"],pv["signed_diff"].abs())
    assert "se_perturb_pred" in pv.columns and (pv["se_perturb_pred"]>0).all()
    assert pv["z_diff_direct_only"].abs().max()>5.0
    assert pv["z_diff"].abs().max()<3.5
    rowd=pv.loc[pv["abs_diff"].idxmax()]
    assert float(rowd["z_diff_direct_only"])>5.0 and float(rowd["z_diff"])<2.5
    assert np.isclose(met["perturbation_validation"]["max_diff_point_Nc"],float(rowd["Nc"]),rtol=1e-12)
    assert abs(met["perturbation_validation"]["max_diff_z_combined"]-float(rowd["z_diff"]))<1e-8
    assert met["perturbation_validation"]["linearization_sensitivity_abs_at_2lmax"]>0

    # 10 corrected prediction-grid joint calibration and switching-curve interpolation
    assert int(float(rv.loc["true_dense_qualifying_points","value"]))==473
    assert abs(float(rv.loc["true_longest_contiguous_span_dex","value"])-5.29875)<1e-4
    assert 8.0 in r6.XD_DENSE
    assert int(float(rv.loc["noiseless_grid_beta_false_negative_count","value"]))==0
    assert float(rv.loc["noiseless_grid_beta_min","value"])>=0
    assert float(rv.loc["interpolation_T_max_rel_error","value"])>0
    assert float(rv.loc["interpolation_beta_max_abs_error","value"])>0
    assert float(rv.loc["simultaneous_joint_dense_coverage_all","value"])>=0.95
    assert float(rv.loc["simultaneous_joint_dense_coverage_five_decade","value"])>=0.95
    assert float(rv.loc["simultaneous_T_dense_coverage_all","value"])>=0.95
    assert float(rv.loc["simultaneous_beta_dense_coverage_all","value"])>=0.95
    assert float(rv.loc["min_beta_interpolation_margin","value"])<0.05
    assert int(float(rv.loc["n_intervals_beta_margin_lt_005","value"]))>=30
    assert float(rv.loc["inner_no_false_positive_fraction","value"])==1.0
    assert float(rv.loc["outer_contains_true_fraction","value"])>=0.95
    assert float(rv.loc["central_longest_span_rmse_dex","value"])>4.0
    assert float(rv.loc["central_mean_n_ranges","value"])>5
    assert float(rv.loc["mean_inner_false_positives_dense","value"])==0
    assert float(rv.loc["outer_endpoint_possible_fraction","value"])>0.9
    for sc in ["sw_g005_lam1","sw_g0178_lam1"]:
        assert float(rv.loc[f"{sc}_simultaneous_joint_dense_coverage_all","value"])>=0.95
        assert float(rv.loc[f"{sc}_simultaneous_joint_dense_coverage_five_decade","value"])>=0.95
        assert float(rv.loc[f"{sc}_inner_no_false_positive_fraction","value"])==1.0
        assert float(rv.loc[f"{sc}_outer_contains_true_fraction","value"])>=0.95
    assert (OUT/"stage6_interpolation_margins.tsv").exists()
    refc=pd.read_csv(OUT/"stage6_switching_reference_curves.tsv",sep="\t")
    assert set(refc.scenario)=={"sw_g005_lam1","sw_g0178_lam1"} and len(refc)==2*len(r6.XD_DENSE)
    assert abs(float(rv.loc["finiteM_relative_allowance","value"])-Arel)<1e-12
    assert abs(float(rv.loc["finiteM_beta_allowance","value"])-Bbeta)<1e-12
    assert abs(float(rv.loc["finiteM_beta_allowance_sensitivity_neutral_scaled","value"])-Bsens)<1e-12
    assert abs(float(rv.loc["finiteM_beta_allowance_cubic_sensitivity","value"])-Bcubic)<1e-12
    assert bool(rv.loc["cubic_sensitivity_makes_inner_vacuous","value"])
    assert abs(float(rv.loc["finiteM_convergence_allowance_endpoint","value"])-Arel*m.TARGET_LEVEL)<1e-12
    assert int(float(rv.loc["reduced_g014_five_decade_points","value"]))==446
    assert int(float(rv.loc["reduced_g014_five_decade_central_points","value"]))==446
    assert int(float(rv.loc["reduced_g014_five_decade_inner_points","value"]))==0
    assert int(float(rv.loc["powerlaw_exact005_inner_qualifying_points_cubic_sensitivity","value"]))==0
    assert abs(float(rv.loc["p1_switch_half_x688_rel_T_err","value"])-0.000621651626)<1e-8
    assert abs(float(rv.loc["p1_switch_full_x688_rel_T_err","value"])-0.000624619653)<1e-8
    assert bool(rv.loc["p1_switch_half_x688_covered","value"]) and bool(rv.loc["p1_switch_full_x688_covered","value"])
    assert bool(rv.loc["p1_switch_ref_margins_covered","value"])
    assert float(rv.loc["p1_switch_half_x688_margin","value"])>0.000621651626
    assert float(rv.loc["p1_switch_full_x688_margin","value"])>0.000624619653
    # non-vacuous noiseless power-law calibration: exact beta=.05 qualifies throughout five decades
    assert int(float(rv.loc["powerlaw_exact005_five_decade_points","value"]))==446
    assert int(float(rv.loc["powerlaw_exact005_inner_qualifying_points","value"]))==446
    assert float(rv.loc["powerlaw_exact005_inner_qualifying_fraction","value"])==1.0
    assert int(float(rv.loc["powerlaw_exact005_inner_false_negative_count","value"]))==0
    assert abs(float(rv.loc["grid_step_max_dex","value"])-0.01125)<1e-9
    # known-curve checks flagged by auditor: exact W/S-only, permanent g=.178 references
    assert bool(rv.loc["ws_only_ref_margins_covered","value"])
    assert bool(rv.loc["perm178_ref_margins_covered","value"])
    assert float(rv.loc["ws_only_x8545_beta_err","value"])<=float(rv.loc["ws_only_x8545_beta_margin","value"])
    assert bool(rv.loc["ws_only_x8545_beta_covered","value"])
    assert float(rv.loc["ws_only_x862375_relT_err","value"])<=float(rv.loc["ws_only_x862375_T_margin","value"])
    assert bool(rv.loc["ws_only_x862375_T_covered","value"])
    assert float(rv.loc["ws_only_ref_interp_beta_max_abs","value"])<=float(rv.loc["interpolation_beta_max_abs_error","value"])+1e-12
    assert float(rv.loc["perm178_ref_interp_beta_max_abs","value"])<=float(rv.loc["interpolation_beta_max_abs_error","value"])+1e-12
    # derivative-aware allowance expands the outer span beyond auditor's smooth-correction counterexample
    assert float(rgi.loc["sw_g005_lam05","outer_longest_span_upper_bound"])>=5.69175
    assert abs(float(rv.loc["span_resolution_allowance_dex","value"])-0.0225)<1e-9
    assert int(float(rv.loc["noiseless_g005_beta_false_negative_count","value"]))>=1
    assert float(rv.loc["g005_Nc1e8_grid_beta","value"])<0.0
    assert float(rv.loc["g005_Nc1e8_true_beta","value"])>0.0
    assert float(rv.loc["g005_Nc1e8_error","value"])<=float(rv.loc["g005_Nc1e8_interpolation_margin","value"])
    assert bool(rv.loc["g005_Nc1e8_margin_covered","value"])
    for _,r in rngdf.iterrows():
        for base in ("central","inner","outer"):
            assert float(r[f"{base}_longest_span_upper_bound"]) >= float(r[f"{base}_longest_span"])-1e-12
            assert float(r[f"{base}_longest_span_upper_bound"]) <= float(r[f"{base}_longest_span"])+float(r["span_resolution_allowance_dex"])+1e-9
    assert float(rgi.loc["sw_g005_lam05","outer_longest_span_upper_bound"])>=5.68025
    assert float(rgi.loc["sw_g005_lam05","central_longest_span_upper_bound"])>=1.209

    # validate full precision of stage6_validation.json ranges (tiny positive rate preserved)
    # transient-bin normalization and biological timescale comparisons
    bins=pd.read_csv(OUT/"stage6_transient_g014_bins.tsv",sep="\t")
    assert len(bins)==3700 and bins.mean_Q.between(0.0,0.5).all()
    trp=pd.read_csv(OUT/"stage6_transient_g014_predictions.tsv",sep="\t")
    for _,r in trp.iterrows():
        bb=bins[bins.Nc==r.Nc]; dt=float(r.Ttrans)/100.0
        assert abs(float(bb.mean_Q.sum()*dt)-float(r.mean_intQ))<1e-6
    bio=evdf[evdf.topic=="biological plausibility"].iloc[0].astype(str).str.cat(sep=" ")
    assert "1/mu" in bio or "mutation timescale" in bio
    assert "0.225" in bio and "78.6" in bio and "not all exceed" in bio
    # 11 evidence & deliverables
    assert len(evdf)>=6
    assert any("residence" in str(x) for x in evdf.topic)
    assert (evdf.status.isin(["exploratory","supported_in_model","benchmark_only"])).all()
    assert all((OUT/"figures"/f).exists() and (OUT/"figures"/f).stat().st_size>1000
               for f in ["fig_stage6_predictions.png","fig_stage6_persistence.png","fig_stage6_ranges.png"])

    def sanitize(obj):
        if isinstance(obj,dict): return {str(k):sanitize(v) for k,v in obj.items()}
        if isinstance(obj,(list,tuple)): return [sanitize(v) for v in obj]
        if isinstance(obj,(np.integer,)): return int(obj)
        if isinstance(obj,(np.floating,float)):
            v=float(obj); return v if math.isfinite(v) else None
        if isinstance(obj,(np.bool_,bool)): return bool(obj)
        return obj
    out=dict(all_checks_passed=True,symbolic_LQ_residual=str(sym),
        random_state_event_sum_error=float(maxerr),random_state_min_event=float(minp),
        flip_probability_formula_verified=True,
        fast_limit_validation=dict(g=0.178,lambda_factor=1000.0,
            model_total=float(Tmod_hi),independent_mpmath_total=float(Tind_hi),
            high_rate_1e4_total=float(T_1e4),high_rate_1e4_independent=float(Tind_1e4),
            high_rate_1e6_total=float(T_1e6),high_rate_1e6_independent=float(Tind_1e6),
            g005_1e6_total=float(T_005_1e6),g005_1e6_independent=float(Tind_005_1e6),
            fast_limit=float(lim_fast)),
        persistence_boundaries=sanitize(pb.reset_index().to_dict(orient="records")),
        exact_chain_validation=sanitize(exdf.to_dict(orient="records")),
        exact_chain_max_abs_z=max_ex_z,
        static_recovery_max_abs_z=float(srec["z_diff"].abs().max()),
        static_recovery_max_abs_rel=float((srec["diff"]/srec["stage5_total"]).abs().max()),
        prediction_rows=int(len(pred)),scenarios=int(pred.scenario.nunique()),
        component_elasticity_identity_max_error=float(ident.max()),
        ranges=sanitize(rngdf.reset_index().to_dict(orient="records")),
        cancellation=sanitize(canc.to_dict(orient="records")),
        perturbation_validation=met["perturbation_validation"],
        range_validation=sanitize(rv.reset_index().to_dict(orient="records")),
        stream_audit=audit,
        five_decade_conclusion="no scenario satisfies level+elasticity simultaneously over Nc=1e8-1e13 at central or simultaneous-inner bands; permanent and direct-switch rows overlap-possible or excluded on MC+interpolation bands; perturb rows unresolved due finite-M first-order systematic; infinite-census sensitivity diagnostics not used as bounds",
        all_benchmark_only=True)
    val_ranges=out["ranges"]
    rate05=[r for r in val_ranges if r["scenario"]=="perturb_g014_lam05"]
    assert rate05 and float(rate05[0]["lam"])>0 and (rate05[0]["lam_sim"] is None or float(rate05[0]["lam_sim"])>0)
    (OUT/"stage6_validation.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:out[k] for k in ("all_checks_passed","exact_chain_max_abs_z",
        "static_recovery_max_abs_z","prediction_rows","component_elasticity_identity_max_error",
        "fast_limit_validation","stream_audit")},indent=2))
    print("wrote",OUT/"stage6_validation.json")

if __name__=="__main__":
    main()
