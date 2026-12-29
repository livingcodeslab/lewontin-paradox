#!/usr/bin/env python3
"""Stage 6 analysis: switching predictions, persistence boundaries, calibrated ranges."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm
from scipy.interpolate import PchipInterpolator, CubicSpline
import model as m

OUT = Path(__file__).resolve().parent
S5 = OUT.parent / "molecular_origins_stage5"
NCS = np.logspace(4, 13, 37)
LOGN = np.log(NCS); LOG10 = np.log10(NCS); DLN = float(LOGN[1]-LOGN[0])
TARGET = float(m.TARGET_LEVEL); BETA_HI = 0.1
LN10 = math.log(10.0)
Z_SIM = float(1.35 * norm.ppf(1.0 - 0.025/(2.0*len(NCS))))  # conservative; validated for joint dense coverage
XD_DENSE = np.unique(np.concatenate([np.linspace(4.0, 13.0, 801), [8.0, 13.0]]))
XD_VAL = np.linspace(4.0, 13.0, 145)


def log_beta_old(vals):
    """5-point grid derivative kept only for diagnostics."""
    W = np.zeros((len(NCS), len(NCS)))
    for i in range(len(NCS)):
        if 2 <= i <= len(NCS)-3: idx = np.arange(i-2, i+3)
        elif i < 2: idx = np.arange(0, 5)
        else: idx = np.arange(len(NCS)-5, len(NCS))
        X = np.vstack([(idx-i)**k for k in range(5)])
        rhs = np.zeros(5); rhs[1] = 1.0
        W[i, idx] = np.linalg.solve(X, rhs)/DLN
    return np.log(np.maximum(vals, 1e-300)) @ W.T


def spline_eval(Tmat, xd):
    """Cubic-spline interpolation of raw T and log elasticity beta=(1/T)dT/dlog10Nc.

    CubicSpline is linear in the interpolated values, so for component curves
    D(T)=D(H)+D(Q) holds numerically and the exact component identity
    beta_T=(H/T)beta_H+(Q/T)beta_Q is preserved.

    Tmat shape (37,) or (B,37). Returns (value, beta) at xd; if 2-D, arrays
    have shape (B, len(xd)).
    """
    arr = np.atleast_2d(np.asarray(Tmat, float))
    sp = CubicSpline(LOG10, arr.T, axis=0)
    val = sp(xd).T
    slope = sp.derivative()(xd).T
    beta = slope / (np.maximum(val, 1e-300) * LN10)
    if np.asarray(Tmat).ndim == 1:
        return val[0], beta[0]
    return val, beta


def boot_curve(arr, B=256, seed=2026):
    rng = np.random.default_rng(seed); R = arr.shape[1]
    idx = rng.integers(0, R, size=(B, R))
    return arr[:, idx].mean(axis=2).T  # (B,37)


def load_raw_matrix(path, scenario, cols=("mean_total","mean_H","mean_Q")):
    d = pd.read_csv(path, sep="\t")
    d = d[d.scenario == scenario].sort_values(["Nc","replicate"]).reset_index(drop=True)
    ncs = np.sort(d.Nc.unique())
    out = {}
    for c in cols:
        out[c] = d.pivot(index="Nc", columns="replicate", values=c).loc[ncs].to_numpy(float)
    return ncs, out


def contiguous_ranges_dense(xlog, mask):
    out=[]; i=0; n=len(mask)
    while i<n:
        if not mask[i]: i+=1; continue
        j=i
        while j+1<n and mask[j+1]: j+=1
        left_gap=(xlog[i]-xlog[i-1]) if i>0 else 0.0
        right_gap=(xlog[j+1]-xlog[j]) if j+1<n else 0.0
        out.append(dict(start_log10Nc=float(xlog[i]),end_log10Nc=float(xlog[j]),
                        span=float(xlog[j]-xlog[i]),
                        start_lower_bound=float(xlog[i]-left_gap),start_upper_bound=float(xlog[i]),
                        end_lower_bound=float(xlog[j]),end_upper_bound=float(xlog[j]+right_gap),
                        span_lower_bound=float(xlog[j]-xlog[i]),
                        span_upper_bound=float((xlog[j]+right_gap)-(xlog[i]-left_gap))))
        i=j+1
    return out

def longest_contiguous_span(xlog, mask):
    rs = contiguous_ranges_dense(xlog, mask)
    return float(max((r["span"] for r in rs), default=0.0)), rs


def summarize_ranges(xlog, mask):
    rs = contiguous_ranges_dense(xlog, mask)
    spans = [r["span"] for r in rs]
    return rs, (float(max(spans)) if spans else 0.0), bool(mask[-1])


def slow_total(g):
    return float(m.slow_limit_total(g))


def compute_rescaling_systematic():
    """Analytic neutral discrete-WF rescaling bias over the census grid.

    The rescaled simulator has M_sim smaller than M_actual and mu_sim scaled
    so M_sim*mu_sim=M_actual*mu.  For neutral symmetric four-allele WF the exact
    discrete stationary heterozygosity is
      H=(1-1/M)*3/4*(1-f^2)/(1-(1-1/M)*f^2), f=1-4 mu_sim/3,
    while the diffusion law uses the Stage2 neutral baseline.  The maximum
    absolute difference over Nc=1e4..1e13 is ~7.94e-5, far larger than the
    gamma-root rescaling shift.  We add the maximum with 5% safety to all
    simultaneous level bounds as a conservative universal rescaling margin.
    """
    ncs=np.logspace(4,13,601); diffs=[]
    for Nc in ncs:
        M_actual=0.2*float(Nc)
        M_sim=max(1000,int(math.ceil(M_actual*2.0*m.U*m.DELTA/0.03)))
        mu_sim=M_actual*m.MU/M_sim
        f=1.0-4.0*mu_sim/3.0
        H=(1.0-1.0/M_sim)*0.75*(1.0-f*f)/(1.0-(1.0-1.0/M_sim)*f*f)
        Hdiff=m.s5.s4.stage2_baseline('neutral',float(Nc))[0]['pi_total']
        diffs.append(abs(H-Hdiff))
    mx=float(max(diffs))
    return float(1.05*mx), mx
def convergence_analysis():
    """Paired M_sim vs doubled-M_sim level and elasticity convergence checks.

    Primary derivative allowance uses a quadratic finite-M bias fit (conditional
    on that smoothing model); cubic polynomial fit is computed as a separate
    sensitivity because six-Nc derivative fits are model-sensitive.
    """
    d=pd.read_csv(OUT/"stage6_convergence_predictions.tsv",sep="\t")
    rows=[]
    for (sc,Nc),g in d.groupby(["scenario","Nc"]):
        b=g[g.variant=="base"].iloc[0]; v=g[g.variant=="double"].iloc[0]
        diff=float(v.mean_total-b.mean_total)
        se=math.sqrt(float(v.se_total)**2+float(b.se_total)**2)
        rows.append(dict(scenario=sc,Nc=float(Nc),
            base_mean=float(b.mean_total),base_se=float(b.se_total),base_Msim=int(b.M_sim),
            double_mean=float(v.mean_total),double_se=float(v.se_total),double_Msim=int(v.M_sim),
            diff=diff,se_diff=float(se),z=float(diff/se) if se>0 else np.nan,
            abs_diff=abs(diff),estimated_first_order_error=2.0*abs(diff),
            allowance_component=2.0*abs(diff)+2.0*se))
    df=pd.DataFrame(rows).sort_values(["scenario","Nc"])
    df["relative_diff"]=df["diff"]/df["base_mean"]
    df["relative_allowance_component"]=2.0*(df["abs_diff"]+df["se_diff"])/df["base_mean"]
    df.to_csv(OUT/"stage6_convergence.tsv",sep="\t",index=False,float_format="%.12g")
    # neutral analytic relative rescaling bias curve (level diagnostic)
    ncs_d=np.logspace(4,13,901); rels=[]
    for Nc in ncs_d:
        M_actual=0.2*float(Nc); M_sim=max(1000,int(math.ceil(M_actual*2.0*m.U*m.DELTA/0.03)))
        mu_sim=M_actual*m.MU/M_sim; f=1.0-4.0*mu_sim/3.0
        H=(1.0-1.0/M_sim)*0.75*(1.0-f*f)/(1.0-(1.0-1.0/M_sim)*f*f)
        Hd=m.s5.s4.stage2_baseline('neutral',float(Nc))[0]['pi_total']
        rels.append(abs(H-Hd)/Hd)
    rels=np.array(rels); neutral_rel_max=float(rels.max())
    deriv_rel_dex=float(np.max(np.abs(np.gradient(rels,np.log10(ncs_d)))))
    max_rel_comp=float(df["relative_allowance_component"].max())
    A_rel=float(max(1.05*neutral_rel_max,1.20*max_rel_comp))
    B_sens=float(1.5*(A_rel/neutral_rel_max)*deriv_rel_dex/LN10)

    # Empirical derivative convergence ladder (five scenarios, x=8..13)
    rep=pd.read_csv(OUT/"stage6_convergence_replicates.tsv",sep="\t")
    xs=np.array([8.0,9.0,10.0,11.0,12.0,13.0])
    ladder_scens=[]
    for sc,g in d.groupby("scenario"):
        if set(g.variant.unique())=={"base","double"} and len(np.unique(np.log10(g.Nc)))==6:
            ladder_scens.append(sc)
    ladder_scens=sorted(ladder_scens)
    def _smooth_beta_bias(Tb,Td,deg):
        E=2.0*(Tb-Td)
        cb=np.polyfit(xs,Tb,deg); ce=np.polyfit(xs,E,deg)
        Tbf=np.polyval(cb,xs); Ef=np.polyval(ce,xs)
        dTb=np.polyval(np.polyder(cb),xs); dE=np.polyval(np.polyder(ce),xs)
        Ttf=Tbf-Ef; dTt=dTb-dE
        bb=dTb/(Tbf*LN10); bt=dTt/(Ttf*LN10)
        return bb-bt, Tbf, Ef, E, bb, bt
    arr={}
    for (sc,Nc,var),g in rep.groupby(["scenario","Nc","variant"]):
        arr[(sc,np.log10(float(Nc)),var)]=g.sort_values("replicate")["mean_total"].to_numpy(float)
    Bboot=256; rng=np.random.default_rng(8842)
    d_rows=[]
    Bbeta_by_deg={2:0.0,3:0.0}
    for sc in ladder_scens:
        g=d[d.scenario==sc]
        piv=g.pivot(index="Nc",columns="variant",values="mean_total").sort_index()
        Tb=piv["base"].to_numpy(float); Td=piv["double"].to_numpy(float)
        est2,Tbf2,Ef2,Edata2,bb2,bt2=_smooth_beta_bias(Tb,Td,2)
        est3,_,_,_,_,_=_smooth_beta_bias(Tb,Td,3)
        boots2=[]; boots3=[]
        for b in range(Bboot):
            Tbl=[]; Tdl=[]
            for x in xs:
                Rb=arr[(sc,x,"base")]; Rd=arr[(sc,x,"double")]
                ib=rng.integers(0,len(Rb),len(Rb)); id=rng.integers(0,len(Rd),len(Rd))
                Tbl.append(Rb[ib].mean()); Tdl.append(Rd[id].mean())
            Tbl=np.array(Tbl); Tdl=np.array(Tdl)
            boots2.append(_smooth_beta_bias(Tbl,Tdl,2)[0])
            boots3.append(_smooth_beta_bias(Tbl,Tdl,3)[0])
        boots2=np.array(boots2); boots3=np.array(boots3)
        se2=boots2.std(axis=0,ddof=1); se3=boots3.std(axis=0,ddof=1)
        for i,x in enumerate(xs):
            comp2=abs(est2[i])+2.5*se2[i]; comp3=abs(est3[i])+2.5*se3[i]
            d_rows.append(dict(scenario=sc,log10Nc=float(x),T_base=float(Tbf2[i]),
                T_double=float(Td[i]),E_bias_data=float(Edata2[i]),E_bias_smooth=float(Ef2[i]),
                E_bias_residual=float(Edata2[i]-Ef2[i]),beta_base=float(bb2[i]),
                beta_true_smooth_quadratic=float(bt2[i]),
                beta_bias_estimate_quadratic=float(est2[i]),
                beta_bias_boot_se_quadratic=float(se2[i]),
                beta_bias_allowance_component_quadratic=float(comp2),
                beta_bias_estimate_cubic=float(est3[i]),
                beta_bias_boot_se_cubic=float(se3[i]),
                beta_bias_allowance_component_cubic=float(comp3)))
            Bbeta_by_deg[2]=max(Bbeta_by_deg[2],comp2)
            Bbeta_by_deg[3]=max(Bbeta_by_deg[3],comp3)
    ddf=pd.DataFrame(d_rows)
    ddf.to_csv(OUT/"stage6_derivative_convergence.tsv",sep="\t",index=False,float_format="%.12g")
    B_beta=float(1.25*Bbeta_by_deg[2])
    B_cubic=float(1.25*Bbeta_by_deg[3])
    neutral_diag,neutral_max=compute_rescaling_systematic()
    return df, A_rel, B_beta, B_sens, B_cubic, neutral_diag, neutral_max, neutral_rel_max, deriv_rel_dex, ddf

def linearization_abs_error(g, fac):
    """Exact reduced M->infinity absolute deviation from first-order lambda approximation."""
    lm = float(m.lambda_max(g)); slow = slow_total(g)
    tiny = 1e-3*lm
    slope = (m.large_census_limit(g, tiny, n=256)-slow)/tiny
    lam = float(fac)*lm
    lin = slow + slope*lam
    ex = m.large_census_limit(g, lam, n=256)
    return float(abs(lin-ex)), float(lin-ex), float(ex), float(lin)


def _isotonic(y, w):
    """Weighted PAVA nondecreasing fit."""
    blocks=[]  # [start,end,mean,weight]
    for i,(yy,ww) in enumerate(zip(y,w)):
        blocks.append([i,i,float(yy),float(ww)])
        while len(blocks)>=2 and blocks[-2][2] > blocks[-1][2]:
            b2=blocks.pop(); b1=blocks.pop()
            ww=b1[3]+b2[3]
            mean=(b1[2]*b1[3]+b2[2]*b2[3])/ww
            blocks.append([b1[0],b2[1],mean,ww])
    out=np.empty(len(y),float)
    for b in blocks: out[b[0]:b[1]+1]=b[2]
    return out


def _smooth_switching_reference(sc):
    """Weighted binned monotone PCHIP smooth reference evaluated on XD_DENSE."""
    d=pd.read_csv(OUT/"stage6_dense_switching_predictions.tsv",sep="\t")
    d=d[d.scenario==sc].sort_values("Nc")
    x=np.log10(d.Nc.to_numpy(float)); T=d.mean_total.to_numpy(float); se=d.se_total.to_numpy(float)
    assert len(x)==145
    nb=12; edges=np.linspace(4.0,13.0,nb+1)
    xc=[]; yc=[]; wc=[]
    for a,b in zip(edges[:-1],edges[1:]):
        mask=(x>=a)&(x<=b if b==13.0 else x<b)
        w=(T[mask]/se[mask])**2
        xc.append(float(np.sum(w*x[mask])/np.sum(w)))
        yc.append(float(np.sum(w*np.log(T[mask]))/np.sum(w)))
        wc.append(float(np.sum(w)))
    xc=np.array(xc); yc=_isotonic(np.array(yc),np.array(wc))
    sp=PchipInterpolator(xc,yc)
    xd=XD_DENSE
    Tref=np.exp(sp(xd)); bref=np.maximum(0.0, sp.derivative()(xd)/LN10)
    Tgrid=np.exp(sp(LOG10))
    sp37=CubicSpline(LOG10,Tgrid)
    Ti=sp37(xd); bi=sp37.derivative()(xd)/(Ti*LN10)
    rT=np.abs(Ti-Tref)/Tref; eB=np.abs(bi-bref)
    return dict(x=xc,logT=yc,Tref=Tref,bref=bref,grid_T=Tgrid,xd=xd,
                T_interp=Ti,beta_interp=bi,rT=rT,eB=eB,Tmax=float(rT.max()),Bmax=float(eB.max()))


_def_cache = {}
def known_curve_data():
    """Known curves for interpolation margins and range calibration.

    Static reference: Stage 5 exact reduced p=1 gamma=.014 curve.
    Switching references: dense 145-point full-WF simulations of sw_g005_lam1
    and sw_g0178_lam1 (both on the 37-point grid subset).  Margins are the
    intervalwise maximum over all three references (plus 10% safety).
    """
    if _def_cache: return _def_cache
    g=0.014
    def Tex(x): return m.s5.class_H_exact(float(x))+m.s5.q_s_exact_1d(0.2*float(x),g)
    Tgrid=np.array([Tex(x) for x in NCS])
    xd=XD_DENSE
    Tdense=np.array([Tex(10.0**float(xx)) for xx in xd])
    sp_true=CubicSpline(xd,Tdense)
    bdense=sp_true.derivative()(xd)/(Tdense*LN10)
    sp37=CubicSpline(LOG10,Tgrid)
    Tinterp=sp37(xd); binterp=sp37.derivative()(xd)/(Tinterp*LN10)
    relT=np.abs(Tinterp-Tdense)/Tdense; errB=np.abs(binterp-bdense)
    kk=np.clip(np.floor((xd-4.0)/0.25).astype(int),0,35)
    maxTrel=np.array([float(relT[kk==k].max()) if np.any(kk==k) else 0.0 for k in range(36)])
    maxB=np.array([float(errB[kk==k].max()) if np.any(kk==k) else 0.0 for k in range(36)])
    # true beta at grid for noiseless false-sign diagnostic
    def beta_exact(x):
        h=1e-4
        vp=[math.log(Tex(x*math.exp(o*h))) for o in (-2,-1,1,2)]
        return float((vp[0]-8*vp[1]+8*vp[2]-vp[3])/(12*h))
    btrue_grid=np.array([beta_exact(float(x)) for x in NCS])
    # g=.05 reduced curve noiseless derivative-sign check (auditor-flagged)
    g05=0.05
    def Tex05(x): return m.s5.class_H_exact(float(x))+m.s5.q_s_exact_1d(0.2*float(x),g05)
    T05=np.array([Tex05(x) for x in NCS]); sp05=CubicSpline(LOG10,T05)
    bp05=sp05.derivative()(LOG10)/(T05*LN10)
    def beta05_exact(x):
        h=1e-4; vp=[math.log(Tex05(x*math.exp(o*h))) for o in (-2,-1,1,2)]
        return float((vp[0]-8*vp[1]+8*vp[2]-vp[3])/(12*h))
    btrue05=np.array([beta05_exact(float(x)) for x in NCS])
    false_neg05=int(np.sum((bp05<0.0)&(btrue05>=0.0)))
    i1e8=int(np.argmin(abs(LOG10-8.0)))
    g05_grid_beta=float(bp05[i1e8]); g05_true_beta=float(btrue05[i1e8])
    g05_err=abs(g05_grid_beta-g05_true_beta)

    switching_diag={}
    # Smooth monotone weighted binned PCHIP references evaluated on the 802-point prediction grid
    for sc in ["sw_g005_lam1","sw_g0178_lam1"]:
        ref=_smooth_switching_reference(sc)
        rT=ref["rT"]; eB=ref["eB"]
        kk_sw=np.clip(np.floor((xd-4.0)/0.25).astype(int),0,35)
        for k in range(36):
            maskk=kk_sw==k
            if np.any(maskk):
                maxTrel[k]=max(maxTrel[k],float(rT[maskk].max()))
                maxB[k]=max(maxB[k],float(eB[maskk].max()))
        switching_diag[sc]=dict(interp_T_max_rel=ref["Tmax"],interp_beta_max_abs=ref["Bmax"],
            grid_T=ref["grid_T"],dense_xd=ref["xd"],dense_T=ref["Tref"],dense_beta=ref["bref"],
            ref_knots_x=ref["x"],ref_knots_logT=ref["logT"])
    # exact W/S-only and reduced permanent g=.178 references (auditor known-curve checks)
    ref_extra={}
    xd_k=XD_DENSE; kk_d=np.clip(np.floor((xd_k-4.0)/0.25).astype(int),0,35)
    for nm,Tfun in [("ws_only",lambda x:m.s5.class_H_exact(float(x))+m.s5.class_Q_ws_exact(float(x))),
                    ("perm178",lambda x:m.s5.class_H_exact(float(x))+m.s5.q_s_exact_1d(0.2*float(x),0.178))]:
        Tdense_r=np.array([Tfun(10.0**float(xx)) for xx in xd_k])
        Tgrid_r=np.array([Tfun(float(xx)) for xx in NCS])
        sp37r=CubicSpline(LOG10,Tgrid_r); spdr=CubicSpline(xd_k,Tdense_r)
        Tir=sp37r(xd_k); bir=sp37r.derivative()(xd_k)/(Tir*LN10)
        bdr=spdr.derivative()(xd_k)/(Tdense_r*LN10)
        rTr=np.abs(Tir-Tdense_r)/Tdense_r; eBr=np.abs(bir-bdr)
        for kk0 in range(36):
            maskk=kk_d==kk0
            if np.any(maskk):
                maxTrel[kk0]=max(maxTrel[kk0],float(rTr[maskk].max()))
                maxB[kk0]=max(maxB[kk0],float(eBr[maskk].max()))
        ref_extra[nm]=dict(Tmax=float(rTr.max()),Bmax=float(eBr.max()),rT=rTr,eB=eBr)
    # Exact reduced p=1 switching references (g=.05, half and full limiting rates)
    # computed by Jacobi-moment solution; fixes auditor x=6.88 underestimate.
    p1_ref={}
    mask_p1=xd_k<=9.5+1e-12
    for nm,fac in [("p1_switch_half",0.5),("p1_switch_full",1.0)]:
        lam=float(fac*m.lambda_max(0.05))
        Tdense_p1=np.array([m.reduced_p1_switching_total(10.0**float(xx),0.05,lam)
                            for xx in xd_k[mask_p1]])
        Tgrid_p1=np.empty(len(NCS)); last=np.nan
        for ii,xx in enumerate(LOG10):
            if xx<=9.5+1e-12:
                last=m.reduced_p1_switching_total(10.0**float(xx),0.05,lam)
            Tgrid_p1[ii]=last
        sp37p=CubicSpline(LOG10,Tgrid_p1)
        spdp=CubicSpline(xd_k[mask_p1],Tdense_p1)
        Tip=sp37p(xd_k[mask_p1]); bip=sp37p.derivative()(xd_k[mask_p1])/(Tip*LN10)
        bdp=spdp.derivative()(xd_k[mask_p1])/(Tdense_p1*LN10)
        rTp=np.abs(Tip-Tdense_p1)/Tdense_p1; eBp=np.abs(bip-bdp)
        kk_dp=np.floor((xd_k[mask_p1]-4.0)/0.25).astype(int)
        for kk0 in range(23):
            mk=kk_dp==kk0
            if np.any(mk):
                maxTrel[kk0]=max(maxTrel[kk0],float(rTp[mk].max()))
                maxB[kk0]=max(maxB[kk0],float(eBp[mk].max()))
        # auditor-flagged x=6.88 check
        xq=6.88; Tq_ex=m.reduced_p1_switching_total(10.0**xq,0.05,lam)
        Tq_in=float(sp37p(xq))
        p1_ref[nm]=dict(rT=rTp,eB=eBp,kk_d=kk_dp,
            x688_rel_T_err=float(abs(Tq_in-Tq_ex)/Tq_ex),
            x688_T_exact=float(Tq_ex),x688_T_interp=float(Tq_in),
            Tmax=float(rTp.max()),Bmax=float(eBp.max()))
    # conservative floor for smooth high-census plateau beyond exact p1 evaluation x=9.5
    for kk0 in range(22,36):
        maxTrel[kk0]=max(maxTrel[kk0],2.0e-5)
        maxB[kk0]=max(maxB[kk0],1.0e-4)
    maxTrel*=1.15; maxB*=1.15
    k1e8=np.clip(int(np.floor((LOG10[i1e8]-4.0)/0.25)),0,35)
    g05_margin=float(maxB[k1e8])
    g05_covered=bool(g05_err<=g05_margin)
    combined_Tmax=float(maxTrel.max()); combined_Bmax=float(maxB.max())
    for nm in ref_extra:
        rr=ref_extra[nm]
        rr["T_margin_covered"]=bool(np.all(rr["rT"]<=maxTrel[kk_d]+1e-15))
        rr["B_margin_covered"]=bool(np.all(rr["eB"]<=maxB[kk_d]+1e-15))
        rr["min_T_margin_ratio"]=float(np.min(maxTrel[kk_d]/np.maximum(rr["rT"],1e-300)))
        rr["min_B_margin_ratio"]=float(np.min(maxB[kk_d]/np.maximum(rr["eB"],1e-300)))
    grid_step_max=float(np.max(np.diff(XD_DENSE))); span_allow=2.0*grid_step_max
    # auditor-flagged known-curve interpolation checks at x=8.545 and 8.62375
    def WSon(xx): return m.s5.class_H_exact(float(xx))+m.s5.class_Q_ws_exact(float(xx))
    k545=np.clip(int(np.floor((8.545-4.0)/0.25)),0,35)
    k623=np.clip(int(np.floor((8.62375-4.0)/0.25)),0,35)
    ws_ref_Tgrid=np.array([WSon(float(xx)) for xx in NCS]); sp_ws=CubicSpline(LOG10,ws_ref_Tgrid)
    def ws_dense_T(xx): return WSon(10.0**float(xx))
    # local dense derivative/reference near audit points
    sp_ws_dense=CubicSpline(xd_k,np.array([ws_dense_T(xx) for xx in xd_k]))
    beta_ws_grid_at545=float(sp_ws.derivative()(8.545)/(sp_ws(8.545)*LN10))
    beta_ws_true_at545=float(sp_ws_dense.derivative()(8.545)/(sp_ws_dense(8.545)*LN10))
    ws_beta_err545=abs(beta_ws_grid_at545-beta_ws_true_at545)
    ws_beta_margin545=float(maxB[k545])
    T_ws_grid_at623=float(sp_ws(8.62375)); T_ws_true_at623=float(sp_ws_dense(8.62375))
    ws_Trel_err623=abs(T_ws_grid_at623-T_ws_true_at623)/T_ws_true_at623
    ws_T_margin623=float(maxTrel[k623])
    for nm,rr in p1_ref.items():
        kkp=rr["kk_d"]
        rr["T_margin_covered"]=bool(np.all(rr["rT"]<=maxTrel[kkp]+1e-15))
        rr["B_margin_covered"]=bool(np.all(rr["eB"]<=maxB[kkp]+1e-15))
        rr["min_T_margin_ratio"]=float(np.min(maxTrel[kkp]/np.maximum(rr["rT"],1e-300)))
        rr["min_B_margin_ratio"]=float(np.min(maxB[kkp]/np.maximum(rr["eB"],1e-300)))
        rr["x688_margin"]=float(maxTrel[11])
        rr["x688_covered"]=bool(rr["x688_rel_T_err"]<=maxTrel[11])
    min_B_margin=float(maxB.min()); n_intervals_B_below_005=int(np.sum(maxB<0.05))
    bp_grid=sp37.derivative()(LOG10)/(Tgrid*LN10)
    true_mask=(Tdense<=TARGET)&(bdense>=-1e-12)&(bdense<=BETA_HI)
    tranges,tspanlong,tend=summarize_ranges(xd,true_mask)
    _def_cache.update(dict(Tgrid=Tgrid,Tdense=Tdense,bdense=bdense,xd=xd,
        maxTrel=maxTrel,maxB=maxB,Tgrid_rel_err=combined_Tmax,Bgrid_abs_err=combined_Bmax,
        static_T_rel_error=float(relT.max()),static_beta_abs_error=float(errB.max()),
        binterp_dense=binterp,bp_grid=bp_grid,btrue_grid=btrue_grid,
        true_mask=true_mask,true_ranges=tranges,true_longest_span=tspanlong,
        true_extends_high=tend,true_n_points=int(true_mask.sum()),
        min_beta_margin=min_B_margin,n_intervals_beta_margin_lt_005=n_intervals_B_below_005,
        g05_grid_beta=g05_grid_beta,g05_true_beta=g05_true_beta,g05_error=g05_err,
        g05_margin=g05_margin,g05_margin_covered=g05_covered,
        false_neg05=false_neg05,bp05=bp05,btrue05=btrue05,
        grid_step_max=grid_step_max,span_resolution_allowance=span_allow,
        ref_extra=ref_extra,p1_ref=p1_ref,ws_beta_err545=ws_beta_err545,ws_beta_margin545=ws_beta_margin545,
        ws_beta_covered545=bool(ws_beta_err545<=ws_beta_margin545),
        ws_Trel_err623=ws_Trel_err623,ws_T_margin623=ws_T_margin623,
        ws_T_covered623=bool(ws_Trel_err623<=ws_T_margin623),
        switching_diag=switching_diag))
    rows_out=[]
    for sc in ["sw_g005_lam1","sw_g0178_lam1"]:
        sw=switching_diag[sc]
        for i,xx in enumerate(sw["dense_xd"]):
            rows_out.append(dict(scenario=sc,log10Nc=float(xx),Nc=float(10.0**xx),
                pi_total_ref=float(sw["dense_T"][i]),beta_ref=float(sw["dense_beta"][i])))
    pd.DataFrame(rows_out).to_csv(OUT/"stage6_switching_reference_curves.tsv",sep="\t",index=False,float_format="%.12g")
    return _def_cache
def interp_margins(xd):
    kd = known_curve_data()
    k = np.clip(np.floor((np.asarray(xd)-4.0)/0.25).astype(int), 0, 35)
    return kd["maxTrel"][k], kd["maxB"][k]


def five_decade_label(five_i,five_c,five_ex,five_p,conditional_tag="quadratic"):
    if five_i: return f"inner_supported_conditional_{conditional_tag}"
    if five_c: return "central_pointwise_only"
    if five_ex: return "excluded_band_only"
    if five_p: return "possible_overlap"
    return "unresolved"


def coarse_mask_from_arrays(Td, bd, Tlo, Thi, blo, bhi):
    central = (Td<=TARGET) & (bd>=-1e-12) & (bd<=BETA_HI)
    inner = (Thi<=TARGET) & (blo>=0.0) & (bhi<=BETA_HI)
    outer = (Tlo<=TARGET) & (blo<=BETA_HI) & (bhi>=0.0)
    return central, inner, outer


def load_static_scenarios():
    paths = {
      "permanent_g014": (S5/"stage5_range_validation_replicates.tsv","gamma_0140"),
      "permanent_g050": (S5/"stage5_range_validation_replicates.tsv","gamma_0500"),
      "permanent_g178": (S5/"stage5_primary_replicates.tsv","single_S"),
      "ws_only": (S5/"stage5_primary_replicates.tsv","ws_only"),
      "neutral": (S5/"stage5_primary_replicates.tsv","neutral"),
    }
    out={}; gmap={"permanent_g014":0.014,"permanent_g050":0.05,"permanent_g178":0.178,"ws_only":0.0,"neutral":0.0}
    for name,(p,sc) in paths.items():
        ncs,raw=load_raw_matrix(p,sc,("mean_total","mean_H","mean_Q","mean_QW","mean_QS","mean_p"))
        assert np.allclose(ncs,NCS,rtol=1e-9)
        out[name]=dict(raw=raw,kind="static",g=gmap[name],lam=0.0,source=f"Stage5 {sc} R{raw['mean_total'].shape[1]}")
    return out


def build_predictions(finiteM_rel, finiteM_beta, finiteM_beta_sens, finiteM_beta_cubic):
    kd=known_curve_data()
    rescale_sys,dTdg=compute_rescaling_systematic()
    scens=load_static_scenarios()
    # direct Stage6 scenarios
    direct=pd.read_csv(OUT/"stage6_direct_replicates.tsv",sep="\t")
    dmeta_all=pd.read_csv(OUT/"stage6_direct_predictions.tsv",sep="\t")
    for name,grp in direct.groupby("scenario"):
        ncs,raw=load_raw_matrix(OUT/"stage6_direct_replicates.tsv",name,("mean_total","mean_H","mean_Q"))
        assert np.allclose(ncs,NCS,rtol=1e-9)
        rows=dmeta_all[dmeta_all.scenario==name].sort_values("Nc")
        meta=rows.iloc[0]
        lam_sim_arr=rows["lam_sim"].to_numpy(float)
        assert np.allclose(rows["Nc"].to_numpy(float),NCS,rtol=1e-9)
        scens[name]=dict(raw=raw,kind="direct_switch",g=float(meta.g),lam=float(meta.lam),
            lam_sim=float(meta.lam_sim),lam_sim_arr=lam_sim_arr,
            source=f"Stage6 wf_mc6 switch R{raw['mean_total'].shape[1]}")
    # transient first-order scenarios g=.014
    tr=pd.read_csv(OUT/"stage6_transient_g014_predictions.tsv",sep="\t").sort_values("Nc").reset_index(drop=True)
    trraw=pd.read_csv(OUT/"stage6_transient_g014_replicates.tsv",sep="\t")
    ncs_tr=np.sort(trraw.Nc.unique())
    assert np.allclose(ncs_tr,NCS,rtol=1e-9)
    intQ=trraw.pivot(index="Nc",columns="replicate",values="intQ").loc[ncs_tr].to_numpy(float)
    intQ_mean=intQ.mean(axis=1); Ttrans=tr.Ttrans.to_numpy(float); c=tr.c.to_numpy(float)
    static_g014=scens["permanent_g014"]["raw"]
    Tst=static_g014["mean_total"].mean(axis=1); Qst=static_g014["mean_Q"].mean(axis=1)
    Rstatic=static_g014["mean_total"].shape[1]; Rtrans=intQ.shape[1]
    lam_max=float(m.lambda_max(0.014))
    for fac,tag in [(0.5,"lam05"),(1.0,"lam1"),(2.0,"lam2")]:
        name=f"perturb_g014_{tag}"
        lam_actual=fac*lam_max; lam_sim=lam_actual*c
        Tpoint=Tst+lam_sim*(intQ_mean-Qst*Ttrans)
        B=256; rng=np.random.default_rng(1200+int(fac*10))
        idxs=rng.integers(0,Rstatic,size=(B,Rstatic)); idxt=rng.integers(0,Rtrans,size=(B,Rtrans))
        Tb_st=static_g014["mean_total"][:,idxs].mean(axis=2).T
        Hb=static_g014["mean_H"][:,idxs].mean(axis=2).T
        Qb_st=static_g014["mean_Q"][:,idxs].mean(axis=2).T
        intQb=intQ[:,idxt].mean(axis=2).T
        Tb=Tb_st + lam_sim[None,:]*(intQb - Qb_st*Ttrans[None,:])
        lin_sys,lin_signed,lin_ex,lin_approx=linearization_abs_error(0.014,fac)
        scens[name]=dict(kind="perturb_first_order",g=0.014,lam=lam_actual,lam_sim=lam_sim,
            Tpoint=Tpoint,Tboot=Tb,Hb=Hb,raw_static=static_g014,raw_transient=intQ,
            source=f"Stage6 first-order transient from Stage5 static + Stage6 transient R{Rtrans}",
            fac=fac,lin_sys=lin_sys,lin_signed=lin_signed)
    rows=[]; rngrows=[]; scen_arrays={}
    for idx,(name,meta) in enumerate(scens.items()):
        if meta["kind"]=="perturb_first_order":
            raw=meta["raw_static"]
            T=meta["Tpoint"]; H=raw["mean_H"].mean(axis=1); Q=T-H
            Tb=meta["Tboot"]; Hb=meta["Hb"]; Qb=Tb-Hb
            seT=Tb.std(axis=0,ddof=1); seH=Hb.std(axis=0,ddof=1); seQ=Qb.std(axis=0,ddof=1)
        else:
            raw=meta["raw"]
            T=raw["mean_total"].mean(axis=1); H=raw["mean_H"].mean(axis=1); Q=raw["mean_Q"].mean(axis=1)
            seT=raw["mean_total"].std(axis=1,ddof=1)/math.sqrt(raw["mean_total"].shape[1])
            seH=raw["mean_H"].std(axis=1,ddof=1)/math.sqrt(raw["mean_H"].shape[1])
            seQ=raw["mean_Q"].std(axis=1,ddof=1)/math.sqrt(raw["mean_Q"].shape[1])
            rngb=np.random.default_rng(2000+idx)
            Rraw=raw["mean_total"].shape[1]
            ib=rngb.integers(0,Rraw,size=(256,Rraw))
            Tb=raw["mean_total"][:,ib].mean(axis=2).T
            Hb=raw["mean_H"][:,ib].mean(axis=2).T
            Qb=Tb-Hb
        # component and total derivatives at grid (PCHIP)
        _,beta=spline_eval(T,LOG10); _,btb=spline_eval(Tb,LOG10)
        _,betaH=spline_eval(H,LOG10); _,btbH=spline_eval(Hb,LOG10)
        _,betaQ=spline_eval(Q,LOG10); _,btbQ=spline_eval(Qb,LOG10)
        beta=np.asarray(beta); betaH=np.asarray(betaH); betaQ=np.asarray(betaQ)
        blo=np.minimum(np.percentile(btb,2.5,axis=0),beta); bhi=np.maximum(np.percentile(btb,97.5,axis=0),beta)
        bloH=np.minimum(np.percentile(btbH,2.5,axis=0),betaH); bhiH=np.maximum(np.percentile(btbH,97.5,axis=0),betaH)
        bloQ=np.minimum(np.percentile(btbQ,2.5,axis=0),betaQ); bhiQ=np.maximum(np.percentile(btbQ,97.5,axis=0),betaQ)
        mB_grid=interp_margins(LOG10)[1]
        bsd=btb.std(axis=0,ddof=1); bsdH=btbH.std(axis=0,ddof=1); bsdQ=btbQ.std(axis=0,ddof=1)
        lin_sys_diag=float(meta["lin_sys"]) if meta["kind"]=="perturb_first_order" else 0.0
        level_rel=float(finiteM_rel); beta_sys=float(finiteM_beta); beta_sens=float(finiteM_beta_sens); beta_cubic=float(finiteM_beta_cubic)
        sys_level=float(level_rel*T[-1])
        # dense interpolation and simultaneous bands with MC + interpolation + derivative-aware finite-M allowances
        Td,bd=spline_eval(T,XD_DENSE)
        Tbd,bbd=spline_eval(Tb,XD_DENSE)
        sdT=Tbd.std(axis=0,ddof=1); sdb=bbd.std(axis=0,ddof=1)
        mTrel,mBabs=interp_margins(XD_DENSE)
        Tlo_d=Td-Z_SIM*sdT-Td*mTrel-level_rel*Td
        Thi_d=Td+Z_SIM*sdT+Td*mTrel+level_rel*Td
        blo_d=bd-Z_SIM*sdb-mBabs-beta_sys
        bhi_d=bd+Z_SIM*sdb+mBabs+beta_sys
        central_d,inner_d,outer_d=coarse_mask_from_arrays(Td,bd,Tlo_d,Thi_d,blo_d,bhi_d)
        cr,cspan,cend=summarize_ranges(XD_DENSE,central_d)
        ir,ispan,iend=summarize_ranges(XD_DENSE,inner_d)
        orr,ospan,oend=summarize_ranges(XD_DENSE,outer_d)
        in5=(XD_DENSE>=8.0-1e-12)&(XD_DENSE<=13.0+1e-12)
        five_c=bool(np.all(central_d[in5])); five_i=bool(np.all(inner_d[in5]))
        five_p=bool(np.all(outer_d[in5])); five_ex=bool(np.any(~outer_d[in5]))
        blo_sd=bd-Z_SIM*sdb-mBabs-beta_sens; bhi_sd=bd+Z_SIM*sdb+mBabs+beta_sens
        central_sd,inner_sd,outer_sd=coarse_mask_from_arrays(Td,bd,Tlo_d,Thi_d,blo_sd,bhi_sd)
        crs,csps,cends=summarize_ranges(XD_DENSE,central_sd)
        irs,isps,iends=summarize_ranges(XD_DENSE,inner_sd)
        ors,osps,oends=summarize_ranges(XD_DENSE,outer_sd)
        five_c_s=bool(np.all(central_sd[in5])); five_i_s=bool(np.all(inner_sd[in5]))
        five_p_s=bool(np.all(outer_sd[in5])); five_ex_s=bool(np.any(~outer_sd[in5]))
        five_status_s=five_decade_label(five_i_s,five_c_s,five_ex_s,five_p_s,"neutral_sensitivity")
        blo_cd=bd-Z_SIM*sdb-mBabs-beta_cubic; bhi_cd=bd+Z_SIM*sdb+mBabs+beta_cubic
        central_cd,inner_cd,outer_cd=coarse_mask_from_arrays(Td,bd,Tlo_d,Thi_d,blo_cd,bhi_cd)
        crc,csps_c,cends_c=summarize_ranges(XD_DENSE,central_cd)
        irc,isps_c,iends_c=summarize_ranges(XD_DENSE,inner_cd)
        orc,osps_c,oends_c=summarize_ranges(XD_DENSE,outer_cd)
        five_c_c=bool(np.all(central_cd[in5])); five_i_c=bool(np.all(inner_cd[in5]))
        five_p_c=bool(np.all(outer_cd[in5])); five_ex_c=bool(np.any(~outer_cd[in5]))
        five_status_c=five_decade_label(five_i_c,five_c_c,five_ex_c,five_p_c,"cubic_sensitivity")
        # endpoint
        ep_hi=float(Thi_d[-1]); ep_lo=float(Tlo_d[-1]); ep_T=float(Td[-1]); ep_b=float(bd[-1])
        ep_blo=float(blo_d[-1]); ep_bhi=float(bhi_d[-1])
        ep_supported=bool(ep_hi<=TARGET and ep_blo>=0 and ep_bhi<=BETA_HI)
        ep_excluded=bool(ep_lo>TARGET or ep_blo>BETA_HI or ep_bhi<0)
        ep_status="supported" if ep_supported else ("excluded" if ep_excluded else "unresolved")
        ep_boot=(Tbd[:,-1]<=TARGET)&(bbd[:,-1]>=-1e-12)&(bbd[:,-1]<=BETA_HI)
        ep_boot_wc=(Tbd[:,-1]*(1.0+level_rel)<=TARGET)&(bbd[:,-1]>=-1e-12)&(bbd[:,-1]<=BETA_HI)
        # simultaneous bands evaluated directly at the 37 grid points (no nearest-index shortcut)
        Tg_g,bg_g=spline_eval(T,LOG10); Tbg_g,bbg_g=spline_eval(Tb,LOG10)
        sdT_g=Tbg_g.std(axis=0,ddof=1); sdb_g=bbg_g.std(axis=0,ddof=1)
        mTrel_g,mBg=interp_margins(LOG10)
        Tlo_g=Tg_g-Z_SIM*sdT_g-Tg_g*mTrel_g-level_rel*Tg_g
        Thi_g=Tg_g+Z_SIM*sdT_g+Tg_g*mTrel_g+level_rel*Tg_g
        blo_g=bg_g-Z_SIM*sdb_g-mBg-beta_sys
        bhi_g=bg_g+Z_SIM*sdb_g+mBg+beta_sys
        blo_g_s=bg_g-Z_SIM*sdb_g-mBg-beta_sens
        bhi_g_s=bg_g+Z_SIM*sdb_g+mBg+beta_sens
        blo_g_c=bg_g-Z_SIM*sdb_g-mBg-beta_cubic
        bhi_g_c=bg_g+Z_SIM*sdb_g+mBg+beta_cubic
        central_g,inner_g,outer_g=coarse_mask_from_arrays(Tg_g,bg_g,Tlo_g,Thi_g,blo_g,bhi_g)
        central_gs,inner_gs,outer_gs=coarse_mask_from_arrays(Tg_g,bg_g,Tlo_g,Thi_g,blo_g_s,bhi_g_s)
        central_gc,inner_gc,outer_gc=coarse_mask_from_arrays(Tg_g,bg_g,Tlo_g,Thi_g,blo_g_c,bhi_g_c)
        T_lo_g=np.minimum(np.percentile(Tb,2.5,axis=0),T)
        T_hi_g=np.maximum(np.percentile(Tb,97.5,axis=0),T)
        meta2=dict(meta); meta2.update(dict(lam_sim_scalar=meta.get("lam_sim",np.nan)))
        scen_arrays[name]=(meta, dict(T=T,H=H,Q=Q,seT=seT,seH=seH,seQ=seQ,Tb=Tb,Hb=Hb,Qb=Qb,
            beta=beta,betaH=betaH,betaQ=betaQ,beta_lo=blo,beta_hi=bhi,
            betaH_lo=bloH,betaH_hi=bhiH,betaQ_lo=bloQ,betaQ_hi=bhiQ,
            T_sim_lo=Tlo_g,T_sim_hi=Thi_g,beta_sim_lo=blo_g,beta_sim_hi=bhi_g))
        ep_status_band="supported" if ep_supported else ("excluded" if ep_excluded else "unresolved")
        if meta["kind"]=="perturb_first_order":
            ep_primary="unresolved"; ep_sup_primary=False; ep_exc_primary=False
            five_status="unresolved_first_order_systematic"
        else:
            ep_primary=ep_status_band; ep_sup_primary=bool(ep_supported); ep_exc_primary=bool(ep_excluded)
            five_status=five_decade_label(five_i,five_c,five_ex,five_p,"quadratic_primary")
        rows.append(dict(scenario=name,kind=meta["kind"],g=meta["g"],lam=meta["lam"],
            sys_level=float(sys_level),finiteM_convergence_allowance=float(sys_level),
            finiteM_relative_allowance=float(level_rel),finiteM_beta_allowance=float(beta_sys),
            finiteM_beta_allowance_sensitivity_neutral_scaled=float(beta_sens),
            finiteM_beta_allowance_cubic_sensitivity=float(beta_cubic),
            derivative_model_scope="conditional_on_quadratic_finiteM_bias_fit_through_log10Nc13; see cubic_sensitivity and neutral_sensitivity columns",
            five_decade_status_is_conditional=True,
            sensitivity_five_decade_status=five_status_s,
            sensitivity_outer_longest_span=float(osps),
            sensitivity_outer_longest_span_upper_bound=float(max((r["span_upper_bound"] for r in ors),default=0.0)),
            sensitivity_inner_longest_span=float(isps),
            sensitivity_inner_longest_span_upper_bound=float(max((r["span_upper_bound"] for r in irs),default=0.0)),
            cubic_sensitivity_five_decade_status=five_status_c,
            cubic_sensitivity_outer_longest_span=float(osps_c),
            cubic_sensitivity_outer_longest_span_upper_bound=float(max((r["span_upper_bound"] for r in orc),default=0.0)),
            cubic_sensitivity_inner_longest_span=float(isps_c),
            cubic_sensitivity_inner_longest_span_upper_bound=float(max((r["span_upper_bound"] for r in irc),default=0.0)),
            rescaling_sensitivity_diagnostic=float(rescale_sys),
            linearization_sensitivity_diagnostic=float(lin_sys_diag),
            grid_step_max_dex=float(kd["grid_step_max"]),
            span_resolution_allowance_dex=float(kd["span_resolution_allowance"]),
            lam_sim=(meta.get("lam_sim",np.nan) if not np.ndim(meta.get("lam_sim",np.nan)) else np.nan),
            source=meta["source"],
            endpoint_central_qualifies=bool(T[-1]<=TARGET and -1e-12<=beta[-1]<=BETA_HI),
            endpoint_qual_prob=float(np.mean(ep_boot)),
            endpoint_qual_prob_worst_case=float(np.mean(ep_boot_wc)),
            endpoint_supported=bool(ep_sup_primary),
            endpoint_excluded=bool(ep_exc_primary),endpoint_status=ep_primary,
            endpoint_status_band_only=ep_status_band,
            endpoint_T_lower=ep_lo,endpoint_T_upper=ep_hi,
            endpoint_T_margin_below_cap=float(TARGET-ep_lo),
            central_longest_span=cspan,inner_longest_span=ispan,outer_longest_span=ospan,
            central_longest_span_upper_bound=float(max((r["span_upper_bound"] for r in cr),default=0.0)),
            inner_longest_span_upper_bound=float(max((r["span_upper_bound"] for r in ir),default=0.0)),
            outer_longest_span_upper_bound=float(max((r["span_upper_bound"] for r in orr),default=0.0)),
            central_extends_high=bool(cend),inner_extends_high=bool(iend),outer_extends_high=bool(oend),
            central_ranges_json=json.dumps(cr,separators=(",",":")),
            inner_ranges_json=json.dumps(ir,separators=(",",":")),
            outer_ranges_json=json.dumps(orr,separators=(",",":")),
            five_decade_central=bool(five_c),five_decade_inner=bool(five_i),
            five_decade_possible=bool(five_p),five_decade_excluded=bool(five_ex),
            five_decade_status=five_status,
            min_T=float(T.min()),max_T=float(T.max()),min_beta=float(beta.min()),max_beta=float(beta.max())))
        for i,Nc in enumerate(NCS):
            if "lam_sim_arr" in meta:
                lam_sim_row=float(meta["lam_sim_arr"][i])
            elif np.ndim(meta.get("lam_sim",np.nan)):
                lam_sim_row=float(meta["lam_sim"][i])
            else:
                lam_sim_row=float(meta.get("lam_sim",np.nan))
            rngrows.append(dict(scenario=name,kind=meta["kind"],g=meta["g"],lam=meta["lam"],
                lam_sim=lam_sim_row,Nc=float(Nc),M=0.2*float(Nc),
                pi_total=float(T[i]),pi_H=float(H[i]),pi_Q=float(Q[i]),
                se_total=float(seT[i]),se_H=float(seH[i]),se_Q=float(seQ[i]),
                pi_total_lo=float(T_lo_g[i]),pi_total_hi=float(T_hi_g[i]),
                pi_total_sim_lo=float(Tlo_g[i]),pi_total_sim_hi=float(Thi_g[i]),
                beta_pi_total=float(beta[i]),beta_lo=float(blo[i]),beta_hi=float(bhi[i]),
                beta_sim_lo=float(blo_g[i]),beta_sim_hi=float(bhi_g[i]),
                beta_pi_H=float(betaH[i]),beta_pi_H_lo=float(bloH[i]),beta_pi_H_hi=float(bhiH[i]),
                beta_pi_Q=float(betaQ[i]),beta_pi_Q_lo=float(bloQ[i]),beta_pi_Q_hi=float(bhiQ[i]),
                level_systematic=float(level_rel*T[i]),finiteM_relative_allowance=float(level_rel),
                finiteM_beta_allowance=float(beta_sys),
                finiteM_beta_allowance_sensitivity_neutral_scaled=float(beta_sens),
                finiteM_beta_allowance_cubic_sensitivity=float(beta_cubic),
                beta_sim_lo_sensitivity=float(blo_g_s[i]),beta_sim_hi_sensitivity=float(bhi_g_s[i]),
                inner_qualifies_sensitivity=bool(inner_gs[i]),
                outer_possible_sensitivity=bool(outer_gs[i]),
                beta_sim_lo_cubic_sensitivity=float(blo_g_c[i]),beta_sim_hi_cubic_sensitivity=float(bhi_g_c[i]),
                inner_qualifies_cubic_sensitivity=bool(inner_gc[i]),
                outer_possible_cubic_sensitivity=bool(outer_gc[i]),
                rescaling_sensitivity_diagnostic=float(rescale_sys),
                linearization_sensitivity_diagnostic=float(lin_sys_diag),
                central_qualifies=bool(central_g[i]),
                inner_qualifies=bool(inner_g[i]),outer_possible=bool(outer_g[i])))
    pdf=pd.DataFrame(rows).sort_values("scenario")
    prdf=pd.DataFrame(rngrows).sort_values(["scenario","Nc"])
    pdf.to_csv(OUT/"stage6_qualifying_ranges.tsv",sep="\t",index=False,float_format="%.12g")
    prdf.to_csv(OUT/"stage6_predictions.tsv",sep="\t",index=False,float_format="%.12g")
    return pdf,prdf,scen_arrays,float(rescale_sys),float(dTdg)


def large_census_analysis():
    gs=[0.014,0.05,0.178]
    factors=[0.0001,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.3,0.5,0.8,0.9,1.0,1.1,1.2,2.0,5.0,10.0,50.0,100.0,1000.0,1e6]
    rows=[]; thresholds=[]
    for g in gs:
        lm=float(m.lambda_max(g)); lm256=float(m.lambda_max(g,n=256))
        slow=slow_total(g); fast=m.high_limits()["fast_total"]
        # monotonicity on fine log scan with direct fallback for large eps
        fine=np.logspace(-4,4,161)*lm
        Ts=np.array([m.large_census_limit(g,x,n=128) for x in fine])
        dT=np.diff(Ts); mono=bool(np.all(dT>=-1e-10))
        tiny=1e-3*lm
        slope_exact=(m.large_census_limit(g,tiny,n=256)-slow)/tiny
        for fac in factors:
            lam=fac*lm; T=m.large_census_limit(g,lam,n=128)
            d=m.large_census_dloglam(g,lam,n=128)
            row=dict(g=g,lambda_factor=fac,lambda_rate=lam,residence_generations=1.0/lam,
                U_over_lambda=m.U/lam,pi_total_lim=T,dT_dloglambda=d,degree=float(np.log10(fac)),
                limit_ok=bool(T<=TARGET),linear_approx=np.nan,linear_rel_error=np.nan,linear_abs_error=np.nan)
            if fac in (0.5,2.0):
                Tex=m.large_census_limit(g,lam,n=256)
                lin=slow+slope_exact*lam
                row.update(pi_total_lim=Tex,limit_ok=bool(Tex<=TARGET),linear_approx=lin,
                    linear_rel_error=(lin-Tex)/Tex,linear_abs_error=abs(lin-Tex))
            elif fac==1.0:
                lin=slow+slope_exact*lam
                row.update(linear_approx=lin,linear_rel_error=(lin-T)/T,linear_abs_error=abs(lin-T),
                           limit_ok=bool(T<=TARGET+1e-12))
            rows.append(row)
        thresholds.append(dict(g=g,lambda_max=lm,lambda_max_n256=lm256,
            lambda_max_rel_diff=abs(lm-lm256)/lm,residence_generations=1.0/lm,
            U_over_lambda=m.U/lm,pi_total_at_lambda_max=m.large_census_limit(g,lm,n=256),
            slow_limit=slow,fast_limit=fast,scan_monotone=mono,
            scan_min_dT=float(np.min(dT)),scan_max_dT=float(np.max(dT)),
            scan_start_factor=1e-4,scan_end_factor=1e4,
            high_rate_1000_T=m.large_census_limit(g,1000.0*lm,n=128),
            high_rate_1e6_T=m.large_census_limit(g,1e6*lm,n=128)))
    cdf=pd.DataFrame(rows); tdf=pd.DataFrame(thresholds)
    cdf.to_csv(OUT/"stage6_large_census_curve.tsv",sep="\t",index=False,float_format="%.12g")
    tdf.to_csv(OUT/"stage6_persistence_boundaries.tsv",sep="\t",index=False,float_format="%.12g")
    return cdf,tdf


def perturbation_validation(scen_arrays,pdf,prdf):
    tr=pd.read_csv(OUT/"stage6_transient_g014_predictions.tsv",sep="\t").sort_values("Nc").reset_index(drop=True)
    trraw=pd.read_csv(OUT/"stage6_transient_g014_replicates.tsv",sep="\t")
    ncs=np.sort(trraw.Nc.unique()); intQ=trraw.pivot(index="Nc",columns="replicate",values="intQ").loc[ncs].to_numpy(float)
    Ttrans=tr.Ttrans.to_numpy(float); c=tr.c.to_numpy(float)
    straw=load_static_scenarios()["permanent_g014"]["raw"]
    Tst_mat=straw["mean_total"]; Qst_mat=straw["mean_Q"]
    Tst=Tst_mat.mean(axis=1); Qst=Qst_mat.mean(axis=1)
    lam10=10.0*float(m.lambda_max(0.014)); lam_sim_arr=lam10*c
    pred=Tst + lam_sim_arr*(intQ.mean(axis=1)-Qst*Ttrans)
    # paired static bootstrap + independent transient bootstrap for prediction uncertainty
    B=256; rng=np.random.default_rng(9191)
    Rstatic=Tst_mat.shape[1]; Rtrans=intQ.shape[1]
    idxs=rng.integers(0,Rstatic,size=(B,Rstatic)); idxt=rng.integers(0,Rtrans,size=(B,Rtrans))
    Tb_st=Tst_mat[:,idxs].mean(axis=2).T; Qb_st=Qst_mat[:,idxs].mean(axis=2).T
    intQb=intQ[:,idxt].mean(axis=2).T
    Tb_pred=Tb_st + lam_sim_arr[None,:]*(intQb - Qb_st*Ttrans[None,:])
    se_pred=Tb_pred.std(axis=0,ddof=1)
    d=prdf[prdf.scenario=="sw_g0014_lam10"].sort_values("Nc")
    direct=d.pi_total.to_numpy(); se_direct=d.se_total.to_numpy()
    se_combined=np.sqrt(se_pred**2+se_direct**2)
    rows=[]
    for i,Nc in enumerate(NCS):
        diff=float(pred[i]-direct[i])
        rows.append(dict(Nc=float(Nc),T_static=float(Tst[i]),T_perturb_pred=float(pred[i]),
            T_direct=float(direct[i]),se_direct=float(se_direct[i]),
            se_perturb_pred=float(se_pred[i]),se_combined=float(se_combined[i]),
            abs_diff=abs(diff),signed_diff=diff,rel_diff=float(diff/direct[i]),
            z_diff_direct_only=float(diff/se_direct[i]) if se_direct[i]>0 else np.nan,
            z_diff=float(diff/se_combined[i]) if se_combined[i]>0 else np.nan))
    df=pd.DataFrame(rows); df.to_csv(OUT/"stage6_perturbation_validation.tsv",sep="\t",index=False,float_format="%.12g")
    return df
def cancellation_table(scen_arrays):
    rows=[]; static_names={0.014:"permanent_g014",0.05:"permanent_g050",0.178:"permanent_g178"}
    switch_names={0.014:"perturb_g014_lam1",0.05:"sw_g005_lam1",0.178:"sw_g0178_lam1"}
    for Nc in [1e8,1e10,1e13]:
        i=int(np.argmin(abs(NCS-Nc)))
        def vals(name):
            if name not in scen_arrays: return (np.nan,np.nan)
            a=scen_arrays[name][1]; return float(a["T"][i]),float(a["Q"][i])
        ws=vals("ws_only")
        for g in [0.014,0.05,0.178]:
            p=vals(static_names[g]); sw=vals(switch_names[g])
            rows.append(dict(Nc=float(NCS[i]),g=g,permanent_total=p[0],permanent_Q=p[1],
                permanent_opposite_mixture_within_site_total=p[0],
                permanent_opposite_mixture_within_site_Q=p[1],
                eventwise_cancellation_total=ws[0],eventwise_cancellation_Q=ws[1],
                temporal_switching_total=sw[0],temporal_switching_Q=sw[1],
                note="event-wise reverse-complement averaging equals W/S-only exactly; permanent opposite-sign site mixture equals static Q(g); finite-lambda temporal switching differs from both"))
    df=pd.DataFrame(rows); df.to_csv(OUT/"stage6_cancellation_controls.tsv",sep="\t",index=False,float_format="%.12g")
    return df


def static_recovery():
    sp=pd.read_csv(OUT/"stage6_static_spots_predictions.tsv",sep="\t"); rows=[]
    scens=load_static_scenarios()
    for _,r in sp.iterrows():
        g=float(r.g); sc={0.014:"permanent_g014",0.05:"permanent_g050",0.178:"permanent_g178"}[g]
        raw=scens[sc]["raw"]; idx=int(np.argmin(abs(NCS-r.Nc)))
        refT=raw["mean_total"][idx].mean(); refSE=raw["mean_total"][idx].std(ddof=1)/math.sqrt(raw["mean_total"].shape[1])
        diff=r.mean_total-refT; se=math.sqrt(r.se_total**2+refSE**2)
        rows.append(dict(g=g,Nc=float(r.Nc),spot_total=float(r.mean_total),spot_se=float(r.se_total),
            stage5_total=float(refT),stage5_se=float(refSE),diff=float(diff),
            z_diff=float(diff/se) if se>0 else np.nan))
    df=pd.DataFrame(rows); df.to_csv(OUT/"stage6_static_recovery.tsv",sep="\t",index=False,float_format="%.12g")
    return df


def _coverage_trial(truth_x, Ttrue, btrue, Tgrid37, dev, Rdev, E, B, seed, z, level_rel=0.0, beta_sys=0.0):
    """Noise-injection calibration of the actual dense cubic-spline range procedure."""
    rng=np.random.default_rng(seed)
    mTrel,mBabs=interp_margins(truth_x)
    true_mask=(Ttrue<=TARGET)&(btrue>=-1e-12)&(btrue<=BETA_HI)
    true_span,true_ranges=longest_contiguous_span(truth_x,true_mask)
    covT=[]; covB=[]; covJ=[]; covT5=[]; covB5=[]; covJ5=[]
    inner_sub=[]; outer_sup=[]; central_eq=[]
    fp_inner=[]; tp_outer=[]; cspan_err=[]; cn_ranges=[]; inner_end=[]; outer_end=[]
    in5=(truth_x>=8.0-1e-12)&(truth_x<=13.0+1e-12)
    for e in range(E):
        idx=rng.integers(0,Rdev,size=Rdev)
        # synthetic raw at 37 grid points (R=number of replicates)
        # dev has shape (37,Rdev); resample Rdev columns
        syn=Tgrid37[:,None]*(1.0+dev[:,idx])
        T=syn.mean(axis=1)
        Tb=boot_curve(syn,B,seed*1000+e)
        Td,bd=spline_eval(T,truth_x); Tbd,bbd=spline_eval(Tb,truth_x)
        sdT=Tbd.std(axis=0,ddof=1); sdb=bbd.std(axis=0,ddof=1)
        Tlo=Td-z*sdT-Td*mTrel-level_rel*Td; Thi=Td+z*sdT+Td*mTrel+level_rel*Td
        blo=bd-z*sdb-mBabs-beta_sys; bhi=bd+z*sdb+mBabs+beta_sys
        central,inner,outer=coarse_mask_from_arrays(Td,bd,Tlo,Thi,blo,bhi)
        covT.append(bool(np.all((Tlo<=Ttrue+1e-15)&(Ttrue<=Thi+1e-15))))
        covB.append(bool(np.all((blo<=btrue+1e-15)&(btrue<=bhi+1e-15))))
        covJ.append(bool(np.all((Tlo<=Ttrue+1e-15)&(Ttrue<=Thi+1e-15)
                                &(blo<=btrue+1e-15)&(btrue<=bhi+1e-15))))
        covT5.append(bool(np.all((Tlo[in5]<=Ttrue[in5]+1e-15)&(Ttrue[in5]<=Thi[in5]+1e-15))))
        covB5.append(bool(np.all((blo[in5]<=btrue[in5]+1e-15)&(btrue[in5]<=bhi[in5]+1e-15))))
        covJ5.append(bool(np.all((Tlo[in5]<=Ttrue[in5]+1e-15)&(Ttrue[in5]<=Thi[in5]+1e-15)
                                 &(blo[in5]<=btrue[in5]+1e-15)&(btrue[in5]<=bhi[in5]+1e-15))))
        inner_sub.append(bool(np.all(~inner | true_mask)))
        outer_sup.append(bool(np.all(~true_mask | outer)))
        central_eq.append(bool(np.all(central==true_mask)))
        fp_inner.append(int(np.sum(inner & ~true_mask)))
        tp_outer.append(int(np.sum(outer & true_mask)))
        cspan,cranges=longest_contiguous_span(truth_x,central)
        cspan_err.append(cspan-true_span); cn_ranges.append(len(cranges))
        _,iranges=longest_contiguous_span(truth_x,inner); _,orranges=longest_contiguous_span(truth_x,outer)
        inner_end.append(any(r["end_log10Nc"]>=true_ranges[-1]["end_log10Nc"]-1e-12 for r in iranges) if true_ranges else True)
        outer_end.append(any(r["end_log10Nc"]>=true_ranges[-1]["end_log10Nc"]-1e-12 for r in orranges) if true_ranges else True)
    return dict(
        true_n_points=int(true_mask.sum()),true_n_ranges=len(true_ranges),true_span=float(true_span),
        covT=float(np.mean(covT)),covB=float(np.mean(covB)),covJ=float(np.mean(covJ)),
        covT5=float(np.mean(covT5)),covB5=float(np.mean(covB5)),covJ5=float(np.mean(covJ5)),
        inner_no_fp=float(np.mean(inner_sub)),outer_contains=float(np.mean(outer_sup)),
        central_match=float(np.mean(central_eq)),mean_inner_fp=float(np.mean(fp_inner)),
        mean_true_in_outer=float(np.mean(tp_outer)),
        cspan_bias=float(np.mean(cspan_err)),cspan_rmse=float(np.sqrt(np.mean(np.array(cspan_err)**2))),
        mean_cranges=float(np.mean(cn_ranges)),inner_end=float(np.mean(inner_end)),
        outer_end=float(np.mean(outer_end)))


def range_validation(pdf,prdf,rescale_sys,finiteM_rel,finiteM_beta,finiteM_beta_sens,finiteM_beta_cubic):
    """Joint dense-grid calibration for static and switching curves."""
    kd=known_curve_data(); xv=kd["xd"]; Ttrue=kd["Tdense"]; btrue=kd["bdense"]
    # Non-vacuous noiseless power-law calibration: exact beta=0.05, below cap.
    Tpow_grid=0.001*10.0**(0.05*(LOG10-8.0))
    Td_p,bd_p=spline_eval(Tpow_grid,xv)
    mTr_p,mB_p=interp_margins(xv)
    Tlo_p=Td_p-Td_p*mTr_p-finiteM_rel*Td_p; Thi_p=Td_p+Td_p*mTr_p+finiteM_rel*Td_p
    blo_p=bd_p-mB_p-finiteM_beta; bhi_p=bd_p+mB_p+finiteM_beta
    cp_p,ip_p,op_p=coarse_mask_from_arrays(Td_p,bd_p,Tlo_p,Thi_p,blo_p,bhi_p)
    in5_p=(xv>=8.0-1e-12)&(xv<=13.0+1e-12)
    n5_p=int(in5_p.sum()); n_inner_p=int(np.sum(ip_p[in5_p]))
    n_central_p=int(np.sum(cp_p[in5_p])); n_outer_p=int(np.sum(op_p[in5_p]))
    # cubic derivative sensitivity makes inner qualification vacuous
    blo_pc=bd_p-mB_p-finiteM_beta_cubic; bhi_pc=bd_p+mB_p+finiteM_beta_cubic
    cp_pc,ip_pc,op_pc=coarse_mask_from_arrays(Td_p,bd_p,Tlo_p,Thi_p,blo_pc,bhi_pc)
    n_inner_p_c=int(np.sum(ip_pc[in5_p]))
    # noiseless reduced g=.014 reference: central can qualify while inner does not
    mTr_g,mB_g=interp_margins(xv)
    Tlo_g=Ttrue-Ttrue*mTr_g-finiteM_rel*Ttrue
    Thi_g=Ttrue+Ttrue*mTr_g+finiteM_rel*Ttrue
    blo_g=btrue-mB_g-finiteM_beta; bhi_g=btrue+mB_g+finiteM_beta
    cp_g,ip_g,op_g=coarse_mask_from_arrays(Ttrue,btrue,Tlo_g,Thi_g,blo_g,bhi_g)
    in5_g=(xv>=8.0-1e-12)&(xv<=13.0+1e-12)
    n5_g=int(in5_g.sum()); n_cen_g14=int(np.sum(cp_g[in5_g])); n_in_g14=int(np.sum(ip_g[in5_g]))
    n_out_g14=int(np.sum(op_g[in5_g]))
    false_neg=int(np.sum((kd["bp_grid"]<0.0)&(kd["btrue_grid"]>=0.0)))
    # static known curve calibration
    ncs_chk,rawmap=load_raw_matrix(S5/"stage5_range_validation_replicates.tsv","gamma_0140",("mean_total",))
    assert np.allclose(ncs_chk,NCS,rtol=1e-9)
    arr=rawmap["mean_total"]; dev=arr/arr.mean(axis=1,keepdims=True)-1.0
    st=_coverage_trial(xv,Ttrue,btrue,kd["Tgrid"],dev,dev.shape[1],300,64,2026,Z_SIM,finiteM_rel,finiteM_beta)
    vals=[
      dict(diagnostic="true_dense_qualifying_points",value=st["true_n_points"],note=f"prediction grid {len(xv)} points log10 step ~0.01125"),
      dict(diagnostic="true_longest_contiguous_span_dex",value=st["true_span"],note=f"{st['true_n_ranges']} contiguous true range(s)"),
      dict(diagnostic="noiseless_grid_beta_min",value=float(np.min(kd["bp_grid"])),note="CubicSpline derivative on exact 37-point reduced curve; corrected units /ln10; no false negative sign"),
      dict(diagnostic="noiseless_grid_beta_false_negative_count",value=false_neg,note="grid CubicSpline derivative negative where continuous beta positive"),
      dict(diagnostic="interpolation_T_max_rel_error",value=float(kd["Tgrid_rel_err"]),note="intervalwise max over static reduced and two dense switching curves after 15% safety"),
      dict(diagnostic="interpolation_beta_max_abs_error",value=float(kd["Bgrid_abs_err"]),note="corrected units; intervalwise max over static and switching dense curves after 15% safety"),
      dict(diagnostic="simultaneous_T_dense_coverage_all",value=st["covT"],note=f"prediction-grid dense points; z={Z_SIM:.4f} includes interpolation margins only; E=300"),
      dict(diagnostic="simultaneous_beta_dense_coverage_all",value=st["covB"],note="marginal beta coverage"),
      dict(diagnostic="simultaneous_joint_dense_coverage_all",value=st["covJ"],note="JOINT T and beta coverage over all prediction-grid dense points; calibration target >=.95"),
      dict(diagnostic="simultaneous_joint_dense_coverage_five_decade",value=st["covJ5"],note="JOINT T and beta coverage over Nc=1e8-1e13 dense points"),
      dict(diagnostic="simultaneous_T_dense_coverage_five_decade",value=st["covT5"],note="marginal T coverage over Nc=1e8-1e13 dense points"),
      dict(diagnostic="simultaneous_beta_dense_coverage_five_decade",value=st["covB5"],note="marginal beta coverage over Nc=1e8-1e13 dense points"),
      dict(diagnostic="min_beta_interpolation_margin",value=float(kd["min_beta_margin"]),note="smallest per-interval beta margin; must be <0.05 to allow inner containment"),
      dict(diagnostic="n_intervals_beta_margin_lt_005",value=int(kd["n_intervals_beta_margin_lt_005"]),note="number of 36 log10Nc intervals with beta margin <0.05"),
      dict(diagnostic="inner_no_false_positive_fraction",value=st["inner_no_fp"],note="conservative inner subset of true dense qualifying set"),
      dict(diagnostic="outer_contains_true_fraction",value=st["outer_contains"],note="true dense qualifying set contained in outer possible band"),
      dict(diagnostic="central_exact_mask_match_fraction",value=st["central_match"],note="pointwise central classification equals true dense mask"),
      dict(diagnostic="mean_inner_false_positives_dense",value=st["mean_inner_fp"],note="dense point count"),
      dict(diagnostic="mean_true_points_contained_outer_dense",value=st["mean_true_in_outer"],note="dense point count"),
      dict(diagnostic="central_longest_span_bias_dex",value=st["cspan_bias"],note="actual longest contiguous central span minus true contiguous span"),
      dict(diagnostic="central_longest_span_rmse_dex",value=st["cspan_rmse"],note="actual contiguous-range statistic on prediction grid; raw pointwise central fragmentation"),
      dict(diagnostic="central_mean_n_ranges",value=st["mean_cranges"],note="number of contiguous central ranges"),
      dict(diagnostic="inner_endpoint_supported_fraction",value=st["inner_end"],note="inner range reaches true high-census endpoint"),
      dict(diagnostic="outer_endpoint_possible_fraction",value=st["outer_end"],note="outer range reaches true high-census endpoint"),
      dict(diagnostic="legacy_five_point_beta_max_abs_error",value=float(np.max(np.abs(log_beta_old(kd["Tgrid"])-kd["btrue_grid"]))),note="old 5-point derivative in corrected units; false negative sign near steep transition; replaced by CubicSpline"),
      dict(diagnostic="finiteM_relative_allowance",value=float(finiteM_rel),note="max(1.05*neutral analytic relative bias,1.2*max relative 2|diff|+2se) over paired convergence runs; relative level allowance applied to every T band"),
      dict(diagnostic="finiteM_beta_allowance",value=float(finiteM_beta),note="empirical derivative allowance from six-point Nc convergence ladder: 1.25*max(|quadratic finite-M bias beta|+2.5*bootstrap se) over five scenarios and x=8..13"),
      dict(diagnostic="finiteM_beta_allowance_sensitivity_neutral_scaled",value=float(finiteM_beta_sens),note="separate neutral-scaled sensitivity only; not used in primary bands"),
      dict(diagnostic="finiteM_beta_allowance_cubic_sensitivity",value=float(finiteM_beta_cubic),note="separate cubic-polynomial derivative-model sensitivity; exceeds half [0,0.1] width so inner qualification becomes vacuous"),
      dict(diagnostic="cubic_sensitivity_makes_inner_vacuous",value=bool(2.0*finiteM_beta_cubic>=0.1),note="cubic derivative allowance sensitivity cannot support inner simultaneous qualification"),
      dict(diagnostic="powerlaw_exact005_inner_qualifying_points_cubic_sensitivity",value=int(n_inner_p_c),note="noiseless exact-beta=.05 inner points under cubic derivative sensitivity"),
      dict(diagnostic="reduced_g014_five_decade_points",value=n5_g,note="noiseless reduced g=.014 reference dense points in five decades"),
      dict(diagnostic="reduced_g014_five_decade_central_points",value=n_cen_g14,note="central pointwise qualification without simultaneous containment"),
      dict(diagnostic="reduced_g014_five_decade_inner_points",value=n_in_g14,note="simultaneous containment count; demonstrates central != supported"),
      dict(diagnostic="reduced_g014_five_decade_outer_points",value=n_out_g14,note="outer possible count"),
      dict(diagnostic="p1_switch_half_x688_rel_T_err",value=float(kd["p1_ref"]["p1_switch_half"]["x688_rel_T_err"]),note="exact reduced p=1 switching reference error at g=.05 x=6.88, half lambda_max"),
      dict(diagnostic="p1_switch_half_x688_margin",value=float(kd["p1_ref"]["p1_switch_half"]["x688_margin"]),note="updated intervalwise interpolation margin covers exact p=1 error"),
      dict(diagnostic="p1_switch_half_x688_covered",value=bool(kd["p1_ref"]["p1_switch_half"]["x688_covered"]),note="auditor point covered"),
      dict(diagnostic="p1_switch_full_x688_rel_T_err",value=float(kd["p1_ref"]["p1_switch_full"]["x688_rel_T_err"]),note="exact reduced p=1 switching reference error at g=.05 x=6.88, full lambda_max"),
      dict(diagnostic="p1_switch_full_x688_margin",value=float(kd["p1_ref"]["p1_switch_full"]["x688_margin"]),note="updated intervalwise interpolation margin covers exact p=1 error"),
      dict(diagnostic="p1_switch_full_x688_covered",value=bool(kd["p1_ref"]["p1_switch_full"]["x688_covered"]),note="auditor point covered"),
      dict(diagnostic="p1_switch_ref_margins_covered",value=bool(all(rr["T_margin_covered"] and rr["B_margin_covered"] for rr in kd["p1_ref"].values())),note="all exact p=1 reference dense errors x<=9.5 within intervals"),
      dict(diagnostic="finiteM_convergence_allowance_endpoint",value=float(finiteM_rel*m.TARGET_LEVEL),note="A_rel*TARGET scale for reporting"),
      dict(diagnostic="powerlaw_exact005_five_decade_points",value=n5_p,note="dense log10Nc 8..13 evaluation points for noiseless exact-beta=0.05 below-cap power law"),
      dict(diagnostic="powerlaw_exact005_inner_qualifying_points",value=n_inner_p,note="inner simultaneous qualification points (non-vacuous calibration check)"),
      dict(diagnostic="powerlaw_exact005_inner_qualifying_fraction",value=float(n_inner_p/n5_p),note="must be 1.0 for non-vacuous procedure"),
      dict(diagnostic="powerlaw_exact005_central_qualifying_points",value=n_central_p,note="central qualification points"),
      dict(diagnostic="powerlaw_exact005_outer_qualifying_points",value=n_outer_p,note="outer possible points"),
      dict(diagnostic="powerlaw_exact005_inner_false_negative_count",value=int(n5_p-n_inner_p),note="noiseless exact-beta=0.05 points failing inner qualification"),
      dict(diagnostic="grid_step_max_dex",value=float(kd["grid_step_max"]),note="maximum spacing of 802-point prediction grid"),
      dict(diagnostic="span_resolution_allowance_dex",value=float(kd["span_resolution_allowance"]),note="2*max grid step; span_upper_bound=observed+neighbor gaps ≤ span+allowance"),
      dict(diagnostic="noiseless_g005_beta_min",value=float(np.min(kd["bp05"])),note="37-grid CubicSpline derivative on exact reduced g=.05 curve; known discrete-grid sign limitation"),
      dict(diagnostic="noiseless_g005_beta_false_negative_count",value=int(kd["false_neg05"]),note="grid derivative negative where continuous g=.05 beta positive"),
      dict(diagnostic="g005_Nc1e8_grid_beta",value=float(kd["g05_grid_beta"]),note="CubicSpline 37-grid derivative at Nc=1e8"),
      dict(diagnostic="g005_Nc1e8_true_beta",value=float(kd["g05_true_beta"]),note="continuous central-difference derivative"),
      dict(diagnostic="g005_Nc1e8_error",value=float(kd["g05_error"]),note="absolute derivative discrepancy"),
      dict(diagnostic="g005_Nc1e8_interpolation_margin",value=float(kd["g05_margin"]),note="combined intervalwise margin covers the noiseless derivative error"),
      dict(diagnostic="g005_Nc1e8_margin_covered",value=bool(kd["g05_margin_covered"]),note="discrete-grid derivative sign error lies inside validated interpolation allowance"),
      dict(diagnostic="ws_only_ref_interp_T_max_rel",value=float(kd["ref_extra"]["ws_only"]["Tmax"]),note="exact W/S-only reference vs 37-grid spline"),
      dict(diagnostic="ws_only_ref_interp_beta_max_abs",value=float(kd["ref_extra"]["ws_only"]["Bmax"]),note="exact W/S-only reference"),
      dict(diagnostic="perm178_ref_interp_T_max_rel",value=float(kd["ref_extra"]["perm178"]["Tmax"]),note="exact reduced permanent g=.178 reference"),
      dict(diagnostic="perm178_ref_interp_beta_max_abs",value=float(kd["ref_extra"]["perm178"]["Bmax"]),note="exact reduced permanent g=.178 reference"),
      dict(diagnostic="ws_only_ref_margins_covered",value=bool(kd["ref_extra"]["ws_only"]["T_margin_covered"] and kd["ref_extra"]["ws_only"]["B_margin_covered"]),note="both T and beta errors within intervalwise margins at all 802 points; min ratios T%.4g/B%.4g"%(kd["ref_extra"]["ws_only"]["min_T_margin_ratio"],kd["ref_extra"]["ws_only"]["min_B_margin_ratio"])),
      dict(diagnostic="perm178_ref_margins_covered",value=bool(kd["ref_extra"]["perm178"]["T_margin_covered"] and kd["ref_extra"]["perm178"]["B_margin_covered"]),note="both T and beta errors within intervalwise margins at all 802 points; min ratios T%.4g/B%.4g"%(kd["ref_extra"]["perm178"]["min_T_margin_ratio"],kd["ref_extra"]["perm178"]["min_B_margin_ratio"])),
      dict(diagnostic="ws_only_x8545_beta_err",value=float(kd["ws_beta_err545"]),note="spline vs dense derivative at log10Nc=8.545"),
      dict(diagnostic="ws_only_x8545_beta_margin",value=float(kd["ws_beta_margin545"]),note="combined interpolation margin covers auditor benchmark"),
      dict(diagnostic="ws_only_x8545_beta_covered",value=bool(kd["ws_beta_covered545"]),note="known-curve check"),
      dict(diagnostic="ws_only_x862375_relT_err",value=float(kd["ws_Trel_err623"]),note="relative diversity interpolation error at log10Nc=8.62375"),
      dict(diagnostic="ws_only_x862375_T_margin",value=float(kd["ws_T_margin623"]),note="combined interpolation margin"),
      dict(diagnostic="ws_only_x862375_T_covered",value=bool(kd["ws_T_covered623"]),note="known-curve check"),
    ]
    # switching curve calibration (dense 145-point references, 37-point grid noise injections)
    dense_rep=pd.read_csv(OUT/"stage6_dense_switching_replicates.tsv",sep="\t")
    for sc in ["sw_g005_lam1","sw_g0178_lam1"]:
        sw=kd["switching_diag"][sc]
        drep=dense_rep[dense_rep.scenario==sc]
        ncs_d=np.sort(drep.Nc.unique())
        rawsub=drep.pivot(index="Nc",columns="replicate",values="mean_total").loc[ncs_d].to_numpy(float)[::4,:]
        dev_sw=rawsub/rawsub.mean(axis=1,keepdims=True)-1.0
        xdsw=sw["dense_xd"]; Tdsw=sw["dense_T"]; bdsw=sw["dense_beta"]
        res=_coverage_trial(xdsw,Tdsw,bdsw,sw["grid_T"],dev_sw,dev_sw.shape[1],150,32,31337 if sc=="sw_g005_lam1" else 31338,Z_SIM,finiteM_rel,finiteM_beta)
        vals += [
          dict(diagnostic=f"{sc}_interpolation_T_max_rel_error",value=float(sw["interp_T_max_rel"]),note="37-grid CubicSpline vs smooth weighted-binned PCHIP switching reference on 802-point prediction grid"),
          dict(diagnostic=f"{sc}_interpolation_beta_max_abs_error",value=float(sw["interp_beta_max_abs"]),note="corrected beta units; smooth PCHIP derivative reference"),
          dict(diagnostic=f"{sc}_simultaneous_joint_dense_coverage_all",value=res["covJ"],note="JOINT T and beta dense coverage on switching reference over full 802-point prediction grid; E=150 B=32"),
          dict(diagnostic=f"{sc}_simultaneous_joint_dense_coverage_five_decade",value=res["covJ5"],note="JOINT T and beta dense coverage over Nc=1e8-1e13 on switching reference"),
          dict(diagnostic=f"{sc}_simultaneous_T_dense_coverage_five_decade",value=res["covT5"],note="marginal T coverage over five decades"),
          dict(diagnostic=f"{sc}_simultaneous_beta_dense_coverage_five_decade",value=res["covB5"],note="marginal beta coverage over five decades"),
          dict(diagnostic=f"{sc}_simultaneous_T_dense_coverage_all",value=res["covT"],note="marginal T dense coverage"),
          dict(diagnostic=f"{sc}_simultaneous_beta_dense_coverage_all",value=res["covB"],note="marginal beta dense coverage"),
          dict(diagnostic=f"{sc}_inner_no_false_positive_fraction",value=res["inner_no_fp"],note="inner subset of true dense set"),
          dict(diagnostic=f"{sc}_outer_contains_true_fraction",value=res["outer_contains"],note="outer contains true dense set"),
          dict(diagnostic=f"{sc}_central_longest_span_rmse_dex",value=res["cspan_rmse"],note="actual contiguous central span RMSE"),
        ]
    df=pd.DataFrame(vals); df.to_csv(OUT/"stage6_range_validation.tsv",sep="\t",index=False,float_format="%.12g")
    mdf=pd.DataFrame({"interval_index":np.arange(36),"log10_lo":4.0+0.25*np.arange(36),
        "log10_hi":4.0+0.25*(np.arange(36)+1),"max_T_rel_error":kd["maxTrel"],
        "max_beta_abs_error":kd["maxB"]})
    mdf.to_csv(OUT/"stage6_interpolation_margins.tsv",sep="\t",index=False,float_format="%.12g")
    return df



def evidence_assessment(tdf):
    ev=[]
    invmu=1.0/m.MU
    for _,r in tdf.iterrows():
        ev.append(dict(topic="required residence time",parameter=f"g={r.g:g}",
            evidence="residence=1/lambda_max=%.6g generations (%.4g x 1/mu, where 1/mu=%.4g generations); U/lambda=%.6g copying units"%(
                r.residence_generations,r.residence_generations/invmu,invmu,r.U_over_lambda),
            empirical_support="none; inferred requirement from limiting benchmark",status="exploratory"))
    ev += [
      dict(topic="within-class preference magnitude",parameter="g=0.014,0.05,0.178",
        evidence="Stage 5 evidence matrix: moderate mismatch-identity/context repair differences (Detloff 1991; Lichten 1990; Brown & Jiricny 1988; Stahl 2016 Table1/Table4 opposite DSB/MMR directions); human W/S marker calibration u=7.875e-6, delta=0.178; no directional within-class transmission estimate near required magnitudes",
        empirical_support="magnitude exploratory; only W/S 0.178 calibrated; b_AT=0,b_GC=g exploratory",status="exploratory"),
      dict(topic="temporal switching vs event-wise orientation",parameter="sigma(t) shared at site",
        evidence="event-wise reverse-complement average sets within-class bias to zero (W/S-only); finite-lambda temporal switching retains sign-correlated drift E[sigma R]; permanent opposite-sign site mixture equals static Q(g) and does not flip during a site's genealogy",
        empirical_support="distinct models; no data distinguish temporal switching from permanent mixture",status="exploratory"),
      dict(topic="biological plausibility",parameter="all g",
        evidence="required sign persistence is 4.891e7, 2.248e8 and 1.705e10 generations for g=.178,.05,.014 (U/lambda 385, 1.77e3, 1.34e5). With 1/mu=2.17e8 generations these are 0.225x, 1.036x and 78.6x the mutation timescale, so not all exceed 1/mu; even the shortest, however, requires tens of millions of generations of coordinated site-wide persistence and the largest requires 1.7e10 generations, with no known molecular mechanism establishing autonomous shared sign flips at these rates",
        empirical_support="unsupported; mechanism speculative",status="exploratory"),
      dict(topic="fast/slow limits and averaging",parameter="lambda->0 / lambda->infinity",
        evidence="slow limit recovers Stage5 static single_S; fast continuous-time lambda->infinity approaches W/S-only with O(1/lambda) corrections; naive event-wise averaging is not equivalent to finite-lambda stationary dynamics",
        empirical_support="mathematical identity/model result",status="supported_in_model"),
      dict(topic="benchmark-only vs conditional anchor",parameter="pi_total<=0.01643 and beta in[0,0.1]",
        evidence="all reported threshold regions are benchmark-only; stronger Stage4-style anchor remains separate and was infeasible for Stage5 within-class bias at 36/37 points",
        empirical_support="model-relative benchmark, not empirical claim",status="benchmark_only")]
    df=pd.DataFrame(ev); df.to_csv(OUT/"stage6_evidence_assessment.tsv",sep="\t",index=False); return df


def stream_manifest():
    parts=[]
    for part,path in [("direct",OUT/"stage6_direct_predictions.tsv"),
                      ("transient",OUT/"stage6_transient_g014_predictions.tsv"),
                      ("spots",OUT/"stage6_static_spots_predictions.tsv"),
                      ("dense",OUT/"stage6_dense_switching_predictions.tsv"),
                      ("convergence",OUT/"stage6_convergence_predictions.tsv")]:
        d=pd.read_csv(path,sep="\t"); d=d[["scenario","Nc","seed","replicates"]].copy(); d["part"]=part
        parts.append(d)
    df=pd.concat(parts,ignore_index=True)
    df.to_csv(OUT/"stage6_stream_manifest.tsv",sep="\t",index=False)
    return df


def main():
    convdf,finiteM_rel,finiteM_beta,finiteM_beta_sens,finiteM_beta_cubic,neutral_diag,neutral_max,neutral_rel_max,deriv_rel_dex,ddf=convergence_analysis()
    pdf,prdf,scen_arrays,rescale_sys,dTdg=build_predictions(finiteM_rel,finiteM_beta,finiteM_beta_sens,finiteM_beta_cubic)
    cdf,tdf=large_census_analysis()
    pv=perturbation_validation(scen_arrays,pdf,prdf)
    canc=cancellation_table(scen_arrays)
    srec=static_recovery()
    rv=range_validation(pdf,prdf,rescale_sys,finiteM_rel,finiteM_beta,finiteM_beta_sens,finiteM_beta_cubic)
    ev=evidence_assessment(tdf)
    sm=stream_manifest()
    def sanitize(obj):
        if isinstance(obj, dict): return {str(k): sanitize(v) for k,v in obj.items()}
        if isinstance(obj, (list, tuple)): return [sanitize(v) for v in obj]
        if isinstance(obj, (np.integer,)): return int(obj)
        if isinstance(obj, (np.floating, float)):
            v=float(obj); return v if math.isfinite(v) else None
        if isinstance(obj, (np.bool_, bool)): return bool(obj)
        return obj
    def rec(df): return sanitize(df.to_dict(orient="records"))
    imax=pv["z_diff"].abs().idxmax(); rowz=pv.loc[imax]
    idiff=pv["abs_diff"].idxmax(); rowd=pv.loc[idiff]
    metrics=dict(all_analysis_completed=True,n_scenarios=int(len(pdf)),
      thresholds=rec(tdf),large_census_curve_rows=int(len(cdf)),
      finiteM_relative_allowance=float(finiteM_rel),
      finiteM_beta_allowance=float(finiteM_beta),
      finiteM_beta_allowance_sensitivity_neutral_scaled=float(finiteM_beta_sens),
      finiteM_beta_allowance_cubic_sensitivity=float(finiteM_beta_cubic),
      derivative_model_scope="conditional quadratic finite-M bias fit at six log10Nc=8..13 points; cubic fit sensitivity B_cubic>.05 makes inner qualification vacuous; neutral-scaled sensitivity reported separately",
      neutral_rel_bias_max=float(neutral_rel_max),
      neutral_rel_bias_max_derivative_dex=float(deriv_rel_dex),
      neutral_rescaling_sensitivity_abs_diagnostic=float(neutral_diag),
      neutral_rescaling_max_neutral_bias_diagnostic=float(neutral_max),
      convergence_tests=rec(convdf),
      derivative_convergence_tests=rec(ddf),
      systematic_scope="conditional finite-M uncertainty: relative level allowance A_rel from paired convergence/neutral levels; primary beta allowance B_beta is conditional on a quadratic finite-M bias model fitted to the six log10Nc=8..13 convergence ladder (paired bootstrap; 1.25 safety); cubic-polynomial sensitivity B_cubic exceeds .05 and makes inner qualification vacuous, so simultaneous claims are explicitly conditional/model-scoped; neutral-scaled B_sens is a separate sensitivity; ranges crossing below log10Nc=8 are outside derivative-convergence calibration and labelled conditional; infinite-census linearization/neutral sensitivity remain diagnostics; perturb rows primary-unresolved",
      static_recovery=dict(max_abs_z=float(srec["z_diff"].abs().max()),
          max_abs_rel=float((srec["diff"]/srec["stage5_total"]).abs().max()),rows=rec(srec)),
      perturbation_validation=dict(max_abs_diff=float(pv["abs_diff"].abs().max()),
          max_rel_diff=float(pv["rel_diff"].abs().max()),
          max_abs_z_direct_only=float(pv["z_diff_direct_only"].abs().max()),
          max_abs_z=float(pv["z_diff"].abs().max()),
          max_abs_z_point_Nc=float(rowz["Nc"]),max_abs_z_point_combined=float(rowz["z_diff"]),
          max_diff_point_Nc=float(rowd["Nc"]),max_diff_z_combined=float(rowd["z_diff"]),
          max_diff_z_direct_only=float(rowd["z_diff_direct_only"]),max_diff_signed=float(rowd["signed_diff"]),
          linearization_sensitivity_abs_at_2lmax=float(cdf[(cdf.g==0.014)&(cdf.lambda_factor==2.0)]["linear_abs_error"].abs().max()),
          note="first-order transient perturbation at g=.014, 10*lambda_max vs direct full WF switching; z_diff uses combined perturb-prediction and direct MC uncertainty; infinite-census linearization and neutral-rescale diagnostics are sensitivity only, not finite-M bounds; perturb rows are primary-unresolved for finite-M systematic"),
      range_validation=rec(rv),qualifying_ranges=rec(pdf),cancellation=rec(canc),
      stream_manifest=dict(n_jobs=int(len(sm)),all_unique_base=bool(sm.seed.nunique()==len(sm))),
      evidence_rows=int(len(ev)),
      chain_scope="benchmark-only model-relative threshold regions; no empirical parameter claim")
    (OUT/"stage6_metrics.json").write_text(json.dumps(metrics,indent=2)+"\n")
    print(json.dumps({k:metrics[k] for k in ("n_scenarios","neutral_rescaling_sensitivity_abs_diagnostic","static_recovery","perturbation_validation","stream_manifest")},indent=2))
    print("wrote stage6_metrics.json")

if __name__=="__main__":
    main()
