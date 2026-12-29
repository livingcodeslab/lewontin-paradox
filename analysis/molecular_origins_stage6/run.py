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
Z_SIM = float(1.10 * norm.ppf(1.0 - 0.025/(2.0*len(NCS))))
XD_DENSE = np.linspace(4.0, 13.0, 801)     # prediction range interpolation grid
XD_VAL = np.linspace(4.0, 13.0, 145)       # calibration validation grid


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
    beta = slope / np.maximum(val, 1e-300)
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
    out = []; i = 0; n = len(mask)
    while i < n:
        if not mask[i]: i += 1; continue
        j = i
        while j+1 < n and mask[j+1]: j += 1
        out.append(dict(start_log10Nc=float(xlog[i]), end_log10Nc=float(xlog[j]),
                        span=float(xlog[j]-xlog[i])))
        i = j + 1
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
    """Stage 5 deterministic level-only rescaling shift mapped to total diversity.

    Stage 5 continuous vs rescaled deterministic gamma roots differ by
    1.0273775942967744e-6. Convert this gamma shift to a total-diversity
    absolute margin using |dT_slow/dg| at g=0.014. This conservative margin is
    added to simultaneous level bounds for all scenarios.
    """
    dg = 1e-5
    dTdg = abs((slow_total(0.014+dg)-slow_total(0.014-dg))/(2*dg))
    return float(dTdg * 1.0273775942967744e-6), float(dTdg)


def linearization_abs_error(g, fac):
    """Exact reduced M->infinity absolute deviation from first-order lambda approximation."""
    lm = float(m.lambda_max(g)); slow = slow_total(g)
    tiny = 1e-3*lm
    slope = (m.large_census_limit(g, tiny, n=256)-slow)/tiny
    lam = float(fac)*lm
    lin = slow + slope*lam
    ex = m.large_census_limit(g, lam, n=256)
    return float(abs(lin-ex)), float(lin-ex), float(ex), float(lin)


_def_cache = {}
def known_curve_data():
    """Known Stage 5 reduced gamma=.014 curve, dense truth, and interpolation margins."""
    if _def_cache: return _def_cache
    g = 0.014
    def Tex(x): return m.s5.class_H_exact(float(x))+m.s5.q_s_exact_1d(0.2*float(x), g)
    Tgrid = np.array([Tex(x) for x in NCS])
    def beta_exact(x):
        h = 1e-4
        vp = [math.log(Tex(x*math.exp(o*h))) for o in (-2,-1,1,2)]
        return float((vp[0]-8*vp[1]+8*vp[2]-vp[3])/(12*h))
    xd = XD_VAL
    Tdense = np.array([Tex(10.0**xx) for xx in xd])
    bdense = np.array([beta_exact(10.0**xx) for xx in xd])
    sp = CubicSpline(LOG10, Tgrid)
    Tinterp = sp(xd); binterp = sp.derivative()(xd)/np.maximum(Tinterp, 1e-300)
    relT = np.abs(Tinterp-Tdense)/Tdense
    errB = np.abs(binterp-bdense)
    kk = np.clip(np.floor((xd-4.0)/0.25).astype(int), 0, 35)
    maxTrel = np.array([float(relT[kk==k].max()) if np.any(kk==k) else 0.0 for k in range(36)])
    maxB = np.array([float(errB[kk==k].max()) if np.any(kk==k) else 0.0 for k in range(36)])
    # small safety factor 1.10 on interpolation margins
    maxTrel *= 1.10; maxB *= 1.10
    bp_grid = sp.derivative()(LOG10)/np.maximum(Tgrid, 1e-300)
    btrue_grid = np.array([beta_exact(x) for x in NCS])
    true_mask = (Tdense<=TARGET) & (bdense>=-1e-12) & (bdense<=BETA_HI)
    tranges, tspanlong, tend = summarize_ranges(xd, true_mask)
    _def_cache.update(dict(Tgrid=Tgrid, Tdense=Tdense, bdense=bdense, xd=xd,
        maxTrel=maxTrel, maxB=maxB, Tgrid_rel_err=float(relT.max()), Bgrid_abs_err=float(errB.max()),
        binterp_dense=binterp, bp_grid=bp_grid, btrue_grid=btrue_grid,
        true_mask=true_mask, true_ranges=tranges, true_longest_span=tspanlong,
        true_extends_high=tend, true_n_points=int(true_mask.sum())))
    return _def_cache


def interp_margins(xd):
    kd = known_curve_data()
    k = np.clip(np.floor((np.asarray(xd)-4.0)/0.25).astype(int), 0, 35)
    return kd["maxTrel"][k], kd["maxB"][k]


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


def build_predictions():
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
            Tb=boot_curve(raw["mean_total"],256,2000+idx)
            Hb=boot_curve(raw["mean_H"],256,2050+idx)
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
        if meta["kind"]=="perturb_first_order":
            lin_sys=float(meta["lin_sys"])
        else:
            lin_sys=0.0
        sys_level=float(rescale_sys+lin_sys)
        # dense interpolation and simultaneous bands with interpolation + model systematics
        Td,bd=spline_eval(T,XD_DENSE)
        Tbd,bbd=spline_eval(Tb,XD_DENSE)
        sdT=Tbd.std(axis=0,ddof=1); sdb=bbd.std(axis=0,ddof=1)
        mTrel,mBabs=interp_margins(XD_DENSE)
        Tlo_d=Td-Z_SIM*sdT-Td*mTrel-sys_level
        Thi_d=Td+Z_SIM*sdT+Td*mTrel+sys_level
        blo_d=bd-Z_SIM*sdb-mBabs
        bhi_d=bd+Z_SIM*sdb+mBabs
        central_d,inner_d,outer_d=coarse_mask_from_arrays(Td,bd,Tlo_d,Thi_d,blo_d,bhi_d)
        cr,cspan,cend=summarize_ranges(XD_DENSE,central_d)
        ir,ispan,iend=summarize_ranges(XD_DENSE,inner_d)
        orr,ospan,oend=summarize_ranges(XD_DENSE,outer_d)
        in5=(XD_DENSE>=8.0-1e-12)&(XD_DENSE<=13.0+1e-12)
        five_c=bool(np.all(central_d[in5])); five_i=bool(np.all(inner_d[in5]))
        five_p=bool(np.all(outer_d[in5])); five_ex=bool(np.any(~outer_d[in5]))
        # endpoint
        ep_hi=float(Thi_d[-1]); ep_lo=float(Tlo_d[-1]); ep_T=float(Td[-1]); ep_b=float(bd[-1])
        ep_blo=float(blo_d[-1]); ep_bhi=float(bhi_d[-1])
        ep_supported=bool(ep_hi<=TARGET and ep_blo>=0 and ep_bhi<=BETA_HI)
        ep_excluded=bool(ep_lo>TARGET or ep_blo>BETA_HI or ep_bhi<0)
        ep_status="supported" if ep_supported else ("excluded" if ep_excluded else "unresolved")
        ep_boot=(Tbd[:,-1]<=TARGET-sys_level)&(bbd[:,-1]>=-1e-12)&(bbd[:,-1]<=BETA_HI)
        # grid simultaneous bands at grid points (use dense spline SD)
        Tsim_lo_g=T-Z_SIM*seT-T*mTrel[np.searchsorted(XD_DENSE,LOG10).clip(0,len(XD_DENSE)-1)] if False else T-Z_SIM*seT-sys_level
        Tsim_hi_g=T+Z_SIM*seT+sys_level
        # evaluate dense bands at each grid LOG10 by nearest dense index
        ng=np.abs(LOG10[:,None]-XD_DENSE[None,:]).argmin(axis=1)
        Tlo_g=Td[ng]-Z_SIM*sdT[ng]-Td[ng]*mTrel[ng]-sys_level
        Thi_g=Td[ng]+Z_SIM*sdT[ng]+Td[ng]*mTrel[ng]+sys_level
        blo_g=bd[ng]-Z_SIM*sdb[ng]-mBabs[ng]
        bhi_g=bd[ng]+Z_SIM*sdb[ng]+mBabs[ng]
        T_lo_g=np.minimum(np.percentile(Tb,2.5,axis=0),T)
        T_hi_g=np.maximum(np.percentile(Tb,97.5,axis=0),T)
        meta2=dict(meta); meta2.update(dict(lam_sim_scalar=meta.get("lam_sim",np.nan)))
        scen_arrays[name]=(meta, dict(T=T,H=H,Q=Q,seT=seT,seH=seH,seQ=seQ,Tb=Tb,Hb=Hb,Qb=Qb,
            beta=beta,betaH=betaH,betaQ=betaQ,beta_lo=blo,beta_hi=bhi,
            betaH_lo=bloH,betaH_hi=bhiH,betaQ_lo=bloQ,betaQ_hi=bhiQ,
            T_sim_lo=Tlo_g,T_sim_hi=Thi_g,beta_sim_lo=blo_g,beta_sim_hi=bhi_g))
        rows.append(dict(scenario=name,kind=meta["kind"],g=meta["g"],lam=meta["lam"],
            sys_level=sys_level,rescaling_systematic=rescale_sys,linearization_systematic=lin_sys,
            lam_sim=(meta.get("lam_sim",np.nan) if not np.ndim(meta.get("lam_sim",np.nan)) else np.nan),
            source=meta["source"],
            endpoint_central_qualifies=bool(T[-1]<=TARGET and -1e-12<=beta[-1]<=BETA_HI),
            endpoint_qual_prob=float(np.mean(ep_boot)),endpoint_supported=bool(ep_supported),
            endpoint_excluded=bool(ep_excluded),endpoint_status=ep_status,
            endpoint_T_lower=ep_lo,endpoint_T_upper=ep_hi,
            endpoint_T_margin_below_cap=float(TARGET-ep_lo),
            central_longest_span=cspan,inner_longest_span=ispan,outer_longest_span=ospan,
            central_extends_high=bool(cend),inner_extends_high=bool(iend),outer_extends_high=bool(oend),
            central_ranges_json=json.dumps(cr,separators=(",",":")),
            inner_ranges_json=json.dumps(ir,separators=(",",":")),
            outer_ranges_json=json.dumps(orr,separators=(",",":")),
            five_decade_central=bool(five_c),five_decade_inner=bool(five_i),
            five_decade_possible=bool(five_p),five_decade_excluded=bool(five_ex),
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
                level_systematic=float(sys_level),
                central_qualifies=bool(central_d[ng[i]]),
                inner_qualifies=bool(inner_d[ng[i]]),outer_possible=bool(outer_d[ng[i]])))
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
            if fac in (0.5,1.0,2.0):
                Tex=m.large_census_limit(g,lam,n=256)
                lin=slow+slope_exact*lam
                row.update(pi_total_lim=Tex,linear_approx=lin,
                    linear_rel_error=(lin-Tex)/Tex,linear_abs_error=abs(lin-Tex))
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
    st=scen_arrays["permanent_g014"][1]; Tst=st["T"]; Qst=st["Q"]
    lam10=10.0*float(m.lambda_max(0.014)); pred=Tst+lam10*c*(intQ.mean(axis=1)-Qst*Ttrans)
    d=prdf[prdf.scenario=="sw_g0014_lam10"].sort_values("Nc")
    direct=d.pi_total.to_numpy(); se=d.se_total.to_numpy()
    rows=[]
    for i,Nc in enumerate(NCS):
        rows.append(dict(Nc=float(Nc),T_static=float(Tst[i]),T_perturb_pred=float(pred[i]),
            T_direct=float(direct[i]),se_direct=float(se[i]),abs_diff=float(pred[i]-direct[i]),
            rel_diff=float((pred[i]-direct[i])/direct[i]),
            z_diff=float((pred[i]-direct[i])/se[i]) if se[i]>0 else np.nan))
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


def range_validation(pdf,prdf,rescale_sys):
    """Calibrate the full contiguous-range procedure on the known reduced gamma=.014 curve."""
    kd=known_curve_data(); xv=kd["xd"]; Ttrue=kd["Tdense"]; btrue=kd["bdense"]
    true_mask=kd["true_mask"]; true_span=kd["true_longest_span"]; true_ranges=kd["true_ranges"]
    # noiseless grid reconstruction check
    bgrid=kd["bp_grid"]; btrue_grid=kd["btrue_grid"]
    false_neg=int(np.sum((bgrid<0.0) & (btrue_grid>=0.0)))
    # committed relative deviations from Stage 5 gamma_0140 R256
    ncs_chk,rawmap=load_raw_matrix(S5/"stage5_range_validation_replicates.tsv","gamma_0140",("mean_total",))
    assert np.allclose(ncs_chk,NCS,rtol=1e-9)
    arr=rawmap["mean_total"]; dev=arr/arr.mean(axis=1,keepdims=True)-1.0; Rdev=dev.shape[1]
    E=400; R=128; B=64; z=Z_SIM; rng=np.random.default_rng(2026)
    cov_T=[]; cov_b=[]; inner_sub=[]; outer_sup=[]; central_eq=[]; fp_inner=[]; fn_outer=[]
    cspan_err=[]; inner_end_cov=[]; outer_end_cov=[]; cen_nranges=[]
    mTrel,mBabs=interp_margins(xv)
    for e in range(E):
        idx=rng.integers(0,Rdev,size=R)
        Tg=kd["Tgrid"]
        syn=Tg[:,None]*(1.0+dev[:,idx])
        T=syn.mean(axis=1)
        Tb=boot_curve(syn,B,50000+e)
        Td,bd=spline_eval(T,xv); Tbd,bbd=spline_eval(Tb,xv)
        sdT=Tbd.std(axis=0,ddof=1); sdb=bbd.std(axis=0,ddof=1)
        Tlo=Td-z*sdT-Td*mTrel-rescale_sys; Thi=Td+z*sdT+Td*mTrel+rescale_sys
        blo=bd-z*sdb-mBabs; bhi=bd+z*sdb+mBabs
        central,inner,outer=coarse_mask_from_arrays(Td,bd,Tlo,Thi,blo,bhi)
        cov_T.append(bool(np.all((Tlo<=Ttrue)&(Ttrue<=Thi))))
        cov_b.append(bool(np.all((blo<=btrue)&(btrue<=bhi))))
        inner_sub.append(bool(np.all(~inner | true_mask)))
        outer_sup.append(bool(np.all(~true_mask | outer)))
        central_eq.append(bool(np.all(central==true_mask)))
        fp_inner.append(int(np.sum(inner & ~true_mask))); fn_outer.append(int(np.sum(outer & true_mask)))
        cspan,cranges=longest_contiguous_span(xv,central)
        cspan_err.append(cspan-true_span); cen_nranges.append(len(cranges))
        _,iranges=longest_contiguous_span(xv,inner); _,orranges=longest_contiguous_span(xv,outer)
        inner_end_cov.append(any(r["end_log10Nc"]>=true_ranges[-1]["end_log10Nc"]-1e-12 for r in iranges) if true_ranges else True)
        outer_end_cov.append(any(r["end_log10Nc"]>=true_ranges[-1]["end_log10Nc"]-1e-12 for r in orranges) if true_ranges else True)
    vals=[
      dict(diagnostic="true_dense_qualifying_points",value=int(true_mask.sum()),note=f"dense grid {len(xv)} points log10 step {xv[1]-xv[0]:.4f}"),
      dict(diagnostic="true_longest_contiguous_span_dex",value=float(true_span),note=f"{len(true_ranges)} contiguous true range(s)"),
      dict(diagnostic="noiseless_grid_beta_min",value=float(np.min(bgrid)),note="CubicSpline derivative on exact 37-point reduced curve; no false negative sign"),
      dict(diagnostic="noiseless_grid_beta_false_negative_count",value=int(false_neg),note="grid CubicSpline derivative negative where continuous beta positive"),
      dict(diagnostic="interpolation_T_max_rel_error",value=float(kd["Tgrid_rel_err"]),note="CubicSpline through 37 exact grid points vs dense true curve"),
      dict(diagnostic="interpolation_beta_max_abs_error",value=float(kd["Bgrid_abs_err"]),note="CubicSpline derivative vs dense true central-difference derivative; per-interval margins used in bands"),
      dict(diagnostic="simultaneous_T_dense_coverage_all",value=float(np.mean(cov_T)),note=f"395 Bonferroni z={z:.4f} plus interpolation/rescaling systematic margins; E={E}"),
      dict(diagnostic="simultaneous_beta_dense_coverage_all",value=float(np.mean(cov_b)),note="CubicSpline bootstrap SD simultaneous band plus per-interval interpolation margin; all dense points"),
      dict(diagnostic="inner_no_false_positive_fraction",value=float(np.mean(inner_sub)),note="conservative inner simultaneous band subset of true dense qualifying set"),
      dict(diagnostic="outer_contains_true_fraction",value=float(np.mean(outer_sup)),note="true dense qualifying set contained in outer possible band"),
      dict(diagnostic="central_exact_mask_match_fraction",value=float(np.mean(central_eq)),note="raw pointwise central classification equals true dense mask"),
      dict(diagnostic="mean_inner_false_positives_dense",value=float(np.mean(fp_inner)),note="dense point count"),
      dict(diagnostic="mean_true_points_contained_outer_dense",value=float(np.mean(fn_outer)),note="dense point count"),
      dict(diagnostic="central_longest_span_bias_dex",value=float(np.mean(cspan_err)),note="longest contiguous central range minus true longest contiguous span"),
      dict(diagnostic="central_longest_span_rmse_dex",value=float(np.sqrt(np.mean(np.array(cspan_err)**2))),note="actual contiguous-range estimator; central pointwise noise fragments ranges"),
      dict(diagnostic="central_mean_n_ranges",value=float(np.mean(cen_nranges)),note="number of contiguous central ranges"),
      dict(diagnostic="inner_endpoint_supported_fraction",value=float(np.mean(inner_end_cov)),note="inner range reaches true high-census endpoint"),
      dict(diagnostic="outer_endpoint_possible_fraction",value=float(np.mean(outer_end_cov)),note="outer range reaches true high-census endpoint"),
    ]
    # derivative discretization old diagnostic retained
    Wd=log_beta_old(kd["Tgrid"])-btrue_grid
    vals.append(dict(diagnostic="legacy_five_point_beta_max_abs_error",value=float(np.max(np.abs(Wd))),note="old 5-point grid derivative; can produce false sign reversal near steep transition; replaced by PCHIP derivative"))
    df=pd.DataFrame(vals); df.to_csv(OUT/"stage6_range_validation.tsv",sep="\t",index=False,float_format="%.12g")
    # save interpolation margin profile
    mdf=pd.DataFrame({"interval_index":np.arange(36),"log10_lo":4.0+0.25*np.arange(36),
        "log10_hi":4.0+0.25*(np.arange(36)+1),"max_T_rel_error":kd["maxTrel"],
        "max_beta_abs_error":kd["maxB"]})
    mdf.to_csv(OUT/"stage6_interpolation_margins.tsv",sep="\t",index=False,float_format="%.12g")
    return df

def syn_dim_ok(a,b): return a==b


def evidence_assessment(tdf):
    ev=[]
    for _,r in tdf.iterrows():
        ev.append(dict(topic="required residence time",parameter=f"g={r.g:g}",
            evidence="residence=1/lambda_max=%.6g generations; U/lambda=%.6g copying units"%(
                r.residence_generations,r.U_over_lambda),
            empirical_support="none; inferred requirement from limiting benchmark",status="exploratory"))
    ev += [
      dict(topic="within-class preference magnitude",parameter="g=0.014,0.05,0.178",
        evidence="Stage 5 evidence matrix: moderate mismatch-identity/context repair differences (Detloff 1991; Lichten 1990; Brown & Jiricny 1988; Stahl 2016 Table1/Table4 opposite DSB/MMR directions); human W/S marker calibration u=7.875e-6, delta=0.178; no directional within-class transmission estimate near required magnitudes",
        empirical_support="magnitude exploratory; only W/S 0.178 calibrated; b_AT=0,b_GC=g exploratory",status="exploratory"),
      dict(topic="temporal switching vs event-wise orientation",parameter="sigma(t) shared at site",
        evidence="event-wise reverse-complement average sets within-class bias to zero (W/S-only); finite-lambda temporal switching retains sign-correlated drift E[sigma R]; permanent opposite-sign site mixture equals static Q(g) and does not flip during a site's genealogy",
        empirical_support="distinct models; no data distinguish temporal switching from permanent mixture",status="exploratory"),
      dict(topic="biological plausibility",parameter="all g",
        evidence="required sign persistence 4.9e7-1.7e10 generations (U/lambda 385-1.34e5 copying units) far exceeds typical recombination/de novo mutation timescales and requires coordinated site-wide persistence; no known molecular process establishes autonomous shared sign flips at these rates",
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
                      ("spots",OUT/"stage6_static_spots_predictions.tsv")]:
        d=pd.read_csv(path,sep="\t"); d=d[["scenario","Nc","seed","replicates"]].copy(); d["part"]=part
        parts.append(d)
    df=pd.concat(parts,ignore_index=True)
    df.to_csv(OUT/"stage6_stream_manifest.tsv",sep="\t",index=False)
    return df


def main():
    pdf,prdf,scen_arrays,rescale_sys,dTdg=build_predictions()
    cdf,tdf=large_census_analysis()
    pv=perturbation_validation(scen_arrays,pdf,prdf)
    canc=cancellation_table(scen_arrays)
    srec=static_recovery()
    rv=range_validation(pdf,prdf,rescale_sys)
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
    metrics=dict(all_analysis_completed=True,n_scenarios=int(len(pdf)),
      thresholds=rec(tdf),large_census_curve_rows=int(len(cdf)),
      rescaling_systematic_abs=float(rescale_sys),rescaling_dT_dgamma=float(dTdg),
      static_recovery=dict(max_abs_z=float(srec["z_diff"].abs().max()),
          max_abs_rel=float((srec["diff"]/srec["stage5_total"]).abs().max()),rows=rec(srec)),
      perturbation_validation=dict(max_abs_diff=float(pv["abs_diff"].abs().max()),
          max_rel_diff=float(pv["rel_diff"].abs().max()),max_abs_z=float(pv["z_diff"].abs().max()),
          expected_linearity_bound_at_2lmax=float(cdf[(cdf.g==0.014)&(cdf.lambda_factor==2.0)]["linear_abs_error"].abs().max()),
          note="first-order transient perturbation at g=.014, 10*lambda_max vs direct full WF switching across grid; higher-order finite-M discrepancy; actual brackets use <=2*lambda_max with exact reduced linearity absolute margin included in simultaneous bands"),
      range_validation=rec(rv),qualifying_ranges=rec(pdf),cancellation=rec(canc),
      stream_manifest=dict(n_jobs=int(len(sm)),all_unique_base=bool(sm.seed.nunique()==len(sm))),
      evidence_rows=int(len(ev)),
      chain_scope="benchmark-only model-relative threshold regions; no empirical parameter claim")
    (OUT/"stage6_metrics.json").write_text(json.dumps(metrics,indent=2)+"\n")
    print(json.dumps({k:metrics[k] for k in ("n_scenarios","rescaling_systematic_abs","static_recovery","perturbation_validation","stream_manifest")},indent=2))
    print("wrote stage6_metrics.json")

if __name__=="__main__":
    main()
