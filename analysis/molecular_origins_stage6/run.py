#!/usr/bin/env python3
"""Stage 6 analysis: switching predictions, persistence boundaries, ranges, validation."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm
import model as m

OUT = Path(__file__).resolve().parent
S5 = OUT.parent / "molecular_origins_stage5"
NCS = np.logspace(4, 13, 37)
LOGN = np.log(NCS); LOG10 = np.log10(NCS); DLN = float(LOGN[1]-LOGN[0])
TARGET = float(m.TARGET_LEVEL); BETA_HI=0.1
Z_SIM = float(norm.ppf(1.0 - 0.025/(2.0*len(NCS))))  # conservative two-parameter grid band


def fd_weights(nodes):
    n=len(nodes); A=np.vstack([np.asarray(nodes,float)**k for k in range(n)])
    rhs=np.zeros(n); rhs[1]=1.0; return np.linalg.solve(A,rhs)


def fd_derivative_matrix(n):
    W=np.zeros((n,n))
    for i in range(n):
        if 2<=i<=n-3: idx=np.arange(i-2,i+3)
        elif i<2: idx=np.arange(0,5)
        else: idx=np.arange(n-5,n)
        W[i,idx]=fd_weights(idx-i)/DLN
    return W
WFD=fd_derivative_matrix(len(NCS))


def log_beta(vals,W=WFD):
    return np.log(np.maximum(vals,1e-300)) @ W.T


def boot_curve(arr,B=256,seed=2026):
    rng=np.random.default_rng(seed); R=arr.shape[1]
    idx=rng.integers(0,R,size=(B,R))
    return arr[:,idx].mean(axis=2).T


def load_raw_matrix(path,scenario,cols=("mean_total","mean_H","mean_Q")):
    d=pd.read_csv(path,sep="\t")
    d=d[d.scenario==scenario].sort_values(["Nc","replicate"]).reset_index(drop=True)
    ncs=np.sort(d.Nc.unique())
    out={}
    for c in cols:
        out[c]=d.pivot(index="Nc",columns="replicate",values=c).loc[ncs].to_numpy(float)
    return ncs,out


def contiguous_ranges_dense(xlog,mask):
    out=[]; i=0; n=len(mask)
    while i<n:
        if not mask[i]: i+=1; continue
        j=i
        while j+1<n and mask[j+1]: j+=1
        out.append(dict(start_log10Nc=float(xlog[i]),end_log10Nc=float(xlog[j]),
                        span=float(xlog[j]-xlog[i])))
        i=j+1
    return out


def dense_mask_from_bands(logn,T,Tlo,Thi,b,blo,bhi,n=4001):
    xd=np.linspace(logn[0],logn[-1],n)
    def ip(y,arr): return np.interp(xd,y,arr)
    Td=ip(logn,T); Tlod=ip(logn,Tlo); Thid=ip(logn,Thi)
    bd=ip(logn,b); blod=ip(logn,blo); bhid=ip(logn,bhi)
    central=(Td<=TARGET)&(bd>=-1e-12)&(bd<=BETA_HI)
    inner=(Thid<=TARGET)&(blod>=0)&(bhid<=BETA_HI)
    outer=(Tlod<=TARGET)&(blod<=BETA_HI)&(bhid>=0)
    return xd,central,inner,outer,Td,bd,Thid,Tlod,blod,bhid


def summarize_ranges(xd,mask):
    rs=contiguous_ranges_dense(xd,mask)
    spans=[r["span"] for r in rs]
    return rs,float(max(spans)) if spans else 0.0, bool(mask[-1])


def load_static_scenarios():
    """Static/permanent controls: reuse audited Stage 5 R256 replicate tables."""
    paths={
      "permanent_g014":(S5/"stage5_range_validation_replicates.tsv","gamma_0140"),
      "permanent_g050":(S5/"stage5_range_validation_replicates.tsv","gamma_0500"),
      "permanent_g178":(S5/"stage5_primary_replicates.tsv","single_S"),
      "ws_only":(S5/"stage5_primary_replicates.tsv","ws_only"),
      "neutral":(S5/"stage5_primary_replicates.tsv","neutral"),
    }
    out={}
    for name,(p,sc) in paths.items():
        ncs,raw=load_raw_matrix(p,sc,("mean_total","mean_H","mean_Q","mean_QW","mean_QS","mean_p"))
        assert np.allclose(ncs,NCS,rtol=1e-9)
        out[name]=dict(raw=raw,kind="static",g={"permanent_g014":0.014,"permanent_g050":0.05,
            "permanent_g178":0.178,"ws_only":0.0,"neutral":0.0}[name],lam=0.0,
            source=f"Stage5 {sc} R{raw['mean_total'].shape[1]}")
    return out


def compute_prediction_arrays(rawtotal,rawH,rawQ,B=256,seed=1000,extra_T=None):
    """Bootstrap curves for one scenario. extra_T is optional matrix BxNc override (already bootstrapped)."""
    R=rawtotal.shape[1]
    T=rawtotal.mean(axis=1); H=rawH.mean(axis=1); Q=rawQ.mean(axis=1)
    seT=rawtotal.std(axis=1,ddof=1)/math.sqrt(R)
    seH=rawH.std(axis=1,ddof=1)/math.sqrt(R)
    seQ=rawQ.std(axis=1,ddof=1)/math.sqrt(R)
    if extra_T is None:
        Tb=boot_curve(rawtotal,B,seed)
    else:
        Tb=extra_T
    # H independent of sign/lam; use own bootstrap of H for consistency
    Hb=boot_curve(rawH,B,seed+1)
    Qb=Tb-Hb
    b=log_beta(T); bt=log_beta(Tb)
    blo=np.minimum(np.percentile(bt,2.5,axis=0),b)
    bhi=np.maximum(np.percentile(bt,97.5,axis=0),b)
    tlo=np.minimum(np.percentile(Tb,2.5,axis=0),T)
    thi=np.maximum(np.percentile(Tb,97.5,axis=0),T)
    sim_beta_sd=bt.std(axis=0,ddof=1)
    sim_T_lo=T-Z_SIM*seT; sim_T_hi=T+Z_SIM*seT
    sim_b_lo=b-Z_SIM*sim_beta_sd; sim_b_hi=b+Z_SIM*sim_beta_sd
    return dict(T=T,H=H,Q=Q,seT=seT,seH=seH,seQ=seQ,Tb=Tb,Hb=Hb,Qb=Qb,
                beta=b,beta_b=bt,T_lo=tlo,T_hi=thi,beta_lo=blo,beta_hi=bhi,
                T_sim_lo=sim_T_lo,T_sim_hi=sim_T_hi,beta_sim_lo=sim_b_lo,beta_sim_hi=sim_b_hi)


def build_predictions():
    scens=load_static_scenarios()
    # direct switching
    direct=pd.read_csv(OUT/"stage6_direct_replicates.tsv",sep="\t")
    dmeta=pd.read_csv(OUT/"stage6_direct_predictions.tsv",sep="\t").drop_duplicates("scenario").set_index("scenario")
    for name,grp in direct.groupby("scenario"):
        ncs,raw=load_raw_matrix(OUT/"stage6_direct_replicates.tsv",name,("mean_total","mean_H","mean_Q"))
        assert np.allclose(ncs,NCS,rtol=1e-9)
        meta=dmeta.loc[name]
        scens[name]=dict(raw=raw,kind="direct_switch",g=float(meta.g),lam=float(meta.lam),
            lam_sim=float(meta.lam_sim),source=f"Stage6 wf_mc6 switch R{raw['mean_total'].shape[1]}")
    # perturbation scenarios for g=.014 at 0.5,1,2 lambda_max
    tr=pd.read_csv(OUT/"stage6_transient_g014_predictions.tsv",sep="\t").sort_values("Nc").reset_index(drop=True)
    trraw=pd.read_csv(OUT/"stage6_transient_g014_replicates.tsv",sep="\t")
    ncs_tr=np.sort(trraw.Nc.unique())
    assert np.allclose(ncs_tr,NCS,rtol=1e-9)
    intQ=trraw.pivot(index="Nc",columns="replicate",values="intQ").loc[ncs_tr].to_numpy(float)
    intQ_mean=intQ.mean(axis=1); Ttrans=tr.Ttrans.to_numpy(float); c=tr.c.to_numpy(float)
    static_g014=scens["permanent_g014"]["raw"]
    Tst=static_g014["mean_total"].mean(axis=1); Qst=static_g014["mean_Q"].mean(axis=1)
    Rstatic=Tst.shape if False else static_g014["mean_total"].shape[1]
    Rtrans=intQ.shape[1]
    lam_max=float(m.lambda_max(0.014))
    for fac,tag in [(0.5,"lam05"),(1.0,"lam1"),(2.0,"lam2")]:
        name=f"perturb_g014_{tag}"
        lam_actual=fac*lam_max; lam_sim=lam_actual*c
        Tpoint=Tst+lam_sim*(intQ_mean-Qst*Ttrans)
        # bootstrap jointly: static R256 and transient R128 independent resampling indices
        B=256; rng=np.random.default_rng(1200+int(fac*10))
        idxs=rng.integers(0,Rstatic,size=(B,Rstatic))
        idxt=rng.integers(0,Rtrans,size=(B,Rtrans))
        Tb_st=static_g014["mean_total"][:,idxs].mean(axis=2).T
        Qb_st=static_g014["mean_Q"][:,idxs].mean(axis=2).T
        intQb=intQ[:,idxt].mean(axis=2).T
        Tb=Tb_st + lam_sim[None,:]*(intQb - Qb_st*Ttrans[None,:])
        # store synthetic raw equivalent not needed; supply bootstrap override
        scens[name]=dict(kind="perturb_first_order",g=0.014,lam=lam_actual,lam_sim=lam_sim,
            Tpoint=Tpoint,Tboot=Tb,raw_static=static_g014,raw_transient=intQ,
            source=f"Stage6 first-order transient perturbation from Stage5 static + Stage6 transient R{Rtrans}",
            fac=fac)
    rows=[]; rngrows=[]
    scen_arrays={}
    for idx,(name,meta) in enumerate(scens.items()):
        if meta["kind"]=="perturb_first_order":
            raw=meta["raw_static"]
            arr=compute_prediction_arrays(raw["mean_total"],raw["mean_H"],raw["mean_Q"],
                                          B=256,seed=2000+idx,extra_T=meta["Tboot"])
            # point T override
            T=meta["Tpoint"]; Q=T-arr["H"]
            arr["T"]=T; arr["Q"]=Q; arr["Tb"]=meta["Tboot"]; arr["Qb"]=arr["Tb"]-arr["Hb"]
            arr["T_lo"]=np.minimum(np.percentile(arr["Tb"],2.5,axis=0),T)
            arr["T_hi"]=np.maximum(np.percentile(arr["Tb"],97.5,axis=0),T)
            arr["T_sim_lo"]=T-Z_SIM*arr["seT"]; arr["T_sim_hi"]=T+Z_SIM*arr["seT"]
            arr["beta"]=log_beta(T); arr["beta_b"]=log_beta(arr["Tb"])
            arr["beta_lo"]=np.minimum(np.percentile(arr["beta_b"],2.5,axis=0),arr["beta"])
            arr["beta_hi"]=np.maximum(np.percentile(arr["beta_b"],97.5,axis=0),arr["beta"])
            arr["sim_beta_sd"]=arr["beta_b"].std(axis=0,ddof=1)
            arr["beta_sim_lo"]=arr["beta"]-Z_SIM*arr["sim_beta_sd"]
            arr["beta_sim_hi"]=arr["beta"]+Z_SIM*arr["sim_beta_sd"]
        else:
            raw=meta["raw"]
            arr=compute_prediction_arrays(raw["mean_total"],raw["mean_H"],raw["mean_Q"],
                                          B=256,seed=2000+idx)
        scen_arrays[name]=(meta,arr)
        T=arr["T"]; H=arr["H"]; Q=arr["Q"]; beta=arr["beta"]; Tb=arr["Tb"]; bb=arr["beta_b"]
        endpoint_ok_boot=(Tb[:,-1]<=TARGET)&(bb[:,-1]>=-1e-12)&(bb[:,-1]<=BETA_HI)
        xd,central,inner,outer,Td,bd,Thid,Tlod,blod,bhid=dense_mask_from_bands(
            LOG10,T,arr["T_sim_lo"],arr["T_sim_hi"],beta,arr["beta_sim_lo"],arr["beta_sim_hi"])
        cr,cmax,cend=summarize_ranges(xd,central)
        ir,imax,iend=summarize_ranges(xd,inner)
        orr,omax,oend=summarize_ranges(xd,outer)
        lo_n=math.log10(1e8); hi_n=math.log10(1e13)
        in5=(xd>=lo_n-1e-12)&(xd<=hi_n+1e-12)
        five_central=bool(np.all(central[in5])); five_inner=bool(np.all(inner[in5]))
        five_possible=bool(np.all(outer[in5]))
        excluded=bool(np.any(~outer[in5]))
        # endpoint classification
        ep_supported=bool(arr["T_sim_hi"][-1]<=TARGET and arr["beta_sim_lo"][-1]>=0 and arr["beta_sim_hi"][-1]<=BETA_HI)
        ep_excluded=bool(arr["T_sim_lo"][-1]>TARGET or arr["beta_sim_lo"][-1]>BETA_HI or arr["beta_sim_hi"][-1]<0)
        ep_status="supported" if ep_supported else ("excluded" if ep_excluded else "unresolved")
        rows.append(dict(scenario=name,kind=meta["kind"],g=meta["g"],lam=meta["lam"],
            lam_sim=meta.get("lam_sim",np.nan),source=meta["source"],
            endpoint_central_qualifies=bool((T[-1]<=TARGET)and(-1e-12<=beta[-1]<=BETA_HI)),
            endpoint_qual_prob=float(np.mean(endpoint_ok_boot)),
            endpoint_supported=bool(ep_supported),endpoint_excluded=bool(ep_excluded),
            endpoint_status=ep_status,
            central_longest_span=cmax,inner_longest_span=imax,outer_longest_span=omax,
            central_extends_high=bool(cend),inner_extends_high=bool(iend),outer_extends_high=bool(oend),
            central_ranges_json=json.dumps(cr,separators=(",",":")),
            inner_ranges_json=json.dumps(ir,separators=(",",":")),
            outer_ranges_json=json.dumps(orr,separators=(",",":")),
            five_decade_central=bool(five_central),five_decade_inner=bool(five_inner),
            five_decade_possible=bool(five_possible),five_decade_excluded=bool(excluded),
            min_T=float(T.min()),max_T=float(T.max()),min_beta=float(beta.min()),max_beta=float(beta.max())))
        for i,Nc in enumerate(NCS):
            rngrows.append(dict(scenario=name,kind=meta["kind"],g=meta["g"],lam=meta["lam"],
                lam_sim=meta.get("lam_sim",np.nan),Nc=float(Nc),M=0.2*float(Nc),
                pi_total=float(T[i]),pi_H=float(H[i]),pi_Q=float(Q[i]),
                se_total=float(arr["seT"][i]),se_H=float(arr["seH"][i]),se_Q=float(arr["seQ"][i]),
                pi_total_lo=float(arr["T_lo"][i]),pi_total_hi=float(arr["T_hi"][i]),
                pi_total_sim_lo=float(arr["T_sim_lo"][i]),pi_total_sim_hi=float(arr["T_sim_hi"][i]),
                beta_pi_total=float(beta[i]),beta_lo=float(arr["beta_lo"][i]),
                beta_hi=float(arr["beta_hi"][i]),beta_sim_lo=float(arr["beta_sim_lo"][i]),
                beta_sim_hi=float(arr["beta_sim_hi"][i]),central_qualifies=bool(central[np.argmin(abs(xd-LOG10[i]))]),
                inner_qualifies=bool(inner[np.argmin(abs(xd-LOG10[i]))]),
                outer_possible=bool(outer[np.argmin(abs(xd-LOG10[i]))])))
    pdf=pd.DataFrame(rows).sort_values("scenario")
    prdf=pd.DataFrame(rngrows).sort_values(["scenario","Nc"])
    pdf.to_csv(OUT/"stage6_qualifying_ranges.tsv",sep="\t",index=False,float_format="%.12g")
    prdf.to_csv(OUT/"stage6_predictions.tsv",sep="\t",index=False,float_format="%.12g")
    return pdf,prdf,scen_arrays


def large_census_analysis():
    gs=[0.014,0.05,0.178]
    factors=[0.0001,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.3,0.5,0.8,0.9,1.0,1.1,1.2,2.0,5.0,10.0,50.0,100.0]
    rows=[]; thresholds=[]
    for g in gs:
        lm=float(m.lambda_max(g))
        lm256=float(m.lambda_max(g,n=256))
        slow=m.slow_limit_total(g); fast=m.high_limits()["fast_total"]
        # monotonicity on a fine multiplicative scan 1e-4..100 x lambda_max
        fine=np.logspace(-4,2,241)*lm
        Ts=np.array([m.large_census_limit(g,x,n=128) for x in fine])
        deriv=np.diff(Ts)
        scan_mono=bool(np.all(deriv>=-1e-12))
        for fac in factors:
            lam=fac*lm; T=m.large_census_limit(g,lam,n=128)
            d=m.large_census_dloglam(g,lam,n=128)
            rows.append(dict(g=g,lambda_factor=fac,lambda_rate=lam,
                residence_generations=1.0/lam,U_over_lambda=m.U/lam,
                pi_total_lim=T,dT_dloglambda=d,degree=float(np.log10(fac)),
                limit_ok=bool(T<=TARGET)))
        # linearity at small lambda using exact derivative from tiny lambda
        tiny=1e-3*lm
        slope_exact=(m.large_census_limit(g,tiny,n=256)-slow)/tiny
        for fac in (0.5,1.0,2.0):
            lam=fac*lm; Tex=m.large_census_limit(g,lam,n=256)
            lin=slow+slope_exact*lam
            rows.append(dict(g=g,lambda_factor=fac,lambda_rate=lam,
                residence_generations=1.0/lam,U_over_lambda=m.U/lam,
                pi_total_lim=Tex,dT_dloglambda=np.nan,degree=float(np.log10(fac)),
                limit_ok=bool(Tex<=TARGET),linear_approx=lin,
                linear_rel_error=(lin-Tex)/Tex))
        thresholds.append(dict(g=g,lambda_max=lm,lambda_max_n256=lm256,
            lambda_max_rel_diff=abs(lm-lm256)/lm,
            residence_generations=1.0/lm,U_over_lambda=m.U/lm,
            pi_total_at_lambda_max=m.large_census_limit(g,lm,n=256),
            slow_limit=slow,fast_limit=fast,
            scan_monotone_1e4_100=scan_mono,
            min_dT_scan=float(np.min(deriv)),max_dT_scan=float(np.max(deriv))))
    cdf=pd.DataFrame(rows); tdf=pd.DataFrame(thresholds)
    cdf.to_csv(OUT/"stage6_large_census_curve.tsv",sep="\t",index=False,float_format="%.12g")
    tdf.to_csv(OUT/"stage6_persistence_boundaries.tsv",sep="\t",index=False,float_format="%.12g")
    return cdf,tdf


def perturbation_validation(scen_arrays,pdf,prdf):
    # compare perturb first-order at g014 lambda=10*lambda_max with direct sw_g0014_lam10 across grid
    if "sw_g0014_lam10" not in scen_arrays or "perturb_g014_lam1" not in scen_arrays:
        return pd.DataFrame()
    # perturb at 10*lambda_max: scale lam_sim from lam1 by factor 10? I_res depends on g only, not lam.
    # reconstruct transient I directly from files
    tr=pd.read_csv(OUT/"stage6_transient_g014_predictions.tsv",sep="\t").sort_values("Nc").reset_index(drop=True)
    trraw=pd.read_csv(OUT/"stage6_transient_g014_replicates.tsv",sep="\t")
    ncs=np.sort(trraw.Nc.unique()); intQ=trraw.pivot(index="Nc",columns="replicate",values="intQ").loc[ncs].to_numpy(float)
    Ttrans=tr.Ttrans.to_numpy(float); c=tr.c.to_numpy(float)
    stat=scen_arrays["permanent_g014"][1]; Tst=stat["T"]; Qst=stat["Q"]
    lam10=10.0*float(m.lambda_max(0.014)); pred=Tst+lam10*c*(intQ.mean(axis=1)-Qst*Ttrans)
    d=prdf[prdf.scenario=="sw_g0014_lam10"].sort_values("Nc")
    direct=d.pi_total.to_numpy(); se=d.se_total.to_numpy()
    rows=[]
    for i,Nc in enumerate(NCS):
        rows.append(dict(Nc=float(Nc),T_static=float(Tst[i]),T_perturb_pred=float(pred[i]),
            T_direct=float(direct[i]),se_direct=float(se[i]),
            abs_diff=float(pred[i]-direct[i]),rel_diff=float((pred[i]-direct[i])/direct[i]),
            z_diff=float((pred[i]-direct[i])/se[i]) if se[i]>0 else np.nan))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/"stage6_perturbation_validation.tsv",sep="\t",index=False,float_format="%.12g")
    return df


def cancellation_table(scen_arrays):
    rows=[]
    static_names={0.014:"permanent_g014",0.05:"permanent_g050",0.178:"permanent_g178"}
    switch_names={0.014:"perturb_g014_lam1",0.05:"sw_g005_lam1",0.178:"sw_g0178_lam1"}
    for Nc in [1e8,1e10,1e13]:
        i=int(np.argmin(abs(NCS-Nc)))
        def vals(name):
            if name not in scen_arrays: return (np.nan,np.nan)
            a=scen_arrays[name][1]; return float(a["T"][i]),float(a["Q"][i])
        ws=vals("ws_only")
        for g in [0.014,0.05,0.178]:
            p=vals(static_names[g]); sw=vals(switch_names[g])
            rows.append(dict(Nc=float(NCS[i]),g=g,
                permanent_total=p[0],permanent_Q=p[1],
                permanent_opposite_mixture_within_site_total=p[0],
                permanent_opposite_mixture_within_site_Q=p[1],
                eventwise_cancellation_total=ws[0],eventwise_cancellation_Q=ws[1],
                temporal_switching_total=sw[0],temporal_switching_Q=sw[1],
                note="event-wise reverse-complement averaging maps within-class bias to zero exactly (W/S-only); permanent opposite-sign site mixture preserves within-site static Q(g); temporal finite-lambda switching differs from both"))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/"stage6_cancellation_controls.tsv",sep="\t",index=False,float_format="%.12g")
    return df

def static_recovery():
    sp=pd.read_csv(OUT/"stage6_static_spots_predictions.tsv",sep="\t")
    rows=[]
    for _,r in sp.iterrows():
        g=float(r.g)
        sc={"0.014":"permanent_g014","0.05":"permanent_g050","0.178":"permanent_g178"}[f"{g:g}"]
        raw=load_static_scenarios()[sc]["raw"]
        i=str(int(np.argmin(abs(NCS-r.Nc)))); idx=int(np.argmin(abs(NCS-r.Nc)))
        refT=raw["mean_total"][idx].mean(); refSE=raw["mean_total"][idx].std(ddof=1)/math.sqrt(raw["mean_total"].shape[1])
        diff=r.mean_total-refT; se=math.sqrt(r.se_total**2+refSE**2)
        rows.append(dict(g=g,Nc=float(r.Nc),spot_total=float(r.mean_total),spot_se=float(r.se_total),
            stage5_total=float(refT),stage5_se=float(refSE),diff=float(diff),
            z_diff=float(diff/se) if se>0 else np.nan))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/"stage6_static_recovery.tsv",sep="\t",index=False,float_format="%.12g")
    return df


def range_validation(pdf,prdf):
    """Known-curve validation of the range/derivative procedure with noise injection."""
    # known curve: Stage 5 exact reduced p=1 curve gamma=.014 (analytic)
    g_known=0.014
    def Texact(x): return m.s5.class_H_exact(float(x))+m.s5.q_s_exact_1d(0.2*float(x),g_known)
    Ttrue=np.array([Texact(x) for x in NCS])
    # continuous beta by fine central difference
    h=1e-4
    def beta_exact(x):
        vp=[math.log(Texact(x*math.exp(o*h))) for o in (-2,-1,1,2)]
        return (vp[0]-8*vp[1]+8*vp[2]-vp[3])/(12*h)
    betatrue=np.array([beta_exact(x) for x in NCS])
    betagrid=log_beta(Ttrue)
    # interpolation/derivative error
    interp=pd.DataFrame([dict(diagnostic="beta_max_abs_grid_minus_exact",value=float(np.max(np.abs(betagrid-betatrue))),
        note="5-point log-log derivative on 37-point grid vs continuous central difference"),
        dict(diagnostic="beta_rmse_grid_minus_exact",value=float(np.sqrt(np.mean((betagrid-betatrue)**2))),
         note="all 37 grid points")])
    # committed relative deviations from Stage 5 gamma_0140 R256
    ncs_chk,rawmap=load_raw_matrix(S5/"stage5_range_validation_replicates.tsv","gamma_0140",("mean_total",))
    assert np.allclose(ncs_chk,NCS,rtol=1e-9)
    arr=rawmap["mean_total"]
    dev=arr/arr.mean(axis=1,keepdims=True)-1.0
    Rdev=dev.shape[1]
    true_mask=(Ttrue<=TARGET)&(betatrue>=-1e-12)&(betatrue<=BETA_HI)
    E=400; R=128; B=64
    rng=np.random.default_rng(2026)
    cov_T=[];cov_b=[];inner_sub=[];outer_sup=[];central_eq=[];fp_inner=[];fn_outer=[];span_err=[];endpoint_ok=[]
    z=float(norm.ppf(1.0-0.025/(2.0*len(NCS))))
    true_span=float(LOG10[true_mask][-1]-LOG10[true_mask][0]) if true_mask.any() else 0.0
    for e in range(E):
        idx=rng.integers(0,Rdev,size=R)
        syn=Ttrue[:,None]*(1.0+dev[:,idx])
        T=syn.mean(axis=1); seT=syn.std(axis=1,ddof=1)/math.sqrt(R)
        # bootstrap beta band
        rngb=np.random.default_rng(50000+e)
        ib=rngb.integers(0,R,size=(B,R))
        Tb=syn[:,ib].mean(axis=2).T; bb=log_beta(Tb)
        b=log_beta(T)
        bsd=bb.std(axis=0,ddof=1)
        blo=b-z*bsd; bhi=b+z*bsd
        Tlo=T-z*seT; Thi=T+z*seT
        cov_T.append(bool(np.all((Tlo<=Ttrue)&(Ttrue<=Thi))))
        cov_b.append(bool(np.all((blo<=betatrue)&(betatrue<=bhi))))
        inner=(Thi<=TARGET)&(blo>=0)&(bhi<=BETA_HI)
        outer=(Tlo<=TARGET)&(blo<=BETA_HI)&(bhi>=0)
        central=(T<=TARGET)&(b>=-1e-12)&(b<=BETA_HI)
        inner_sub.append(bool(np.all(~inner | true_mask)))
        outer_sup.append(bool(np.all(~true_mask | outer)))
        central_eq.append(bool(np.all(central==true_mask)))
        fp_inner.append(int(np.sum(inner & ~true_mask))); fn_outer.append(int(np.sum(outer & true_mask)))
        # interpolated central span on grid
        msk=central
        span=float(LOG10[msk][-1]-LOG10[msk][0]) if msk.any() else 0.0
        span_err.append(span-true_span)
        endpoint_ok.append(bool(central[-1]))
    vdf=pd.DataFrame([
      dict(diagnostic="true_gamma014_n_qualifying_points",value=int(true_mask.sum()),note=f"true grid span {true_span:.6g} dex"),
      dict(diagnostic="simultaneous_T_band_coverage_all_grid",value=float(np.mean(cov_T)),note="Bonferroni z=%.4f; E=400 R=128 noise injections"%z),
      dict(diagnostic="simultaneous_beta_band_coverage_all_grid",value=float(np.mean(cov_b)),note="simultaneous normal beta bands using bootstrap SD; E=400"),
      dict(diagnostic="inner_no_false_positive_fraction",value=float(np.mean(inner_sub)),note="inner simultaneous band subset of true qualifying grid"),
      dict(diagnostic="outer_contains_true_fraction",value=float(np.mean(outer_sup)),note="true qualifying grid contained in outer possible grid"),
      dict(diagnostic="central_exact_mask_match_fraction",value=float(np.mean(central_eq)),note="pointwise central classification equals truth"),
      dict(diagnostic="mean_inner_false_positives",value=float(np.mean(fp_inner)),note="count over 37 grid points"),
      dict(diagnostic="mean_true_points_contained_in_outer",value=float(np.mean(fn_outer)),note="count of true points included in outer"),
      dict(diagnostic="central_span_bias",value=float(np.mean(span_err)),note="synthetic central span minus true grid span"),
      dict(diagnostic="central_span_rmse",value=float(np.sqrt(np.mean(np.array(span_err)**2))),note="noise-induced span error"),
      dict(diagnostic="endpoint_central_qualifies_fraction",value=float(np.mean(endpoint_ok)),note="known curve reaches high-census endpoint"),
    ])
    allv=pd.concat([interp,vdf],ignore_index=True)
    allv.to_csv(OUT/"stage6_range_validation.tsv",sep="\t",index=False,float_format="%.12g")
    return allv


def evidence_assessment(tdf):
    ev=[]
    base="No direct empirical estimate of autonomous population-wide sign-flip rate lambda for within-class transmission preferences; temporal switching is exploratory."
    for _,r in tdf.iterrows():
        ev.append(dict(topic="required residence time",parameter=f"g={r.g:g}",
            evidence="residence=1/lambda_max=%.6g generations; U/lambda=%.6g copying units"%(
                r.residence_generations,r.U_over_lambda),
            empirical_support="none; inferred requirement from limiting benchmark",status="exploratory"))
    ev += [
      dict(topic="within-class preference magnitude",parameter="g=0.014,0.05,0.178",
           evidence="Stage 5 independent evidence matrix: moderate mismatch-identity/context repair differences (Detloff 1991; Lichten 1990; Brown & Jiricny 1988; Stahl 2016 Table1/Table4 opposite DSB/MMR directions); human W/S marker-level calibration u=7.875e-6, delta=0.178; no directional within-class transmission estimate near required magnitudes",
           empirical_support="magnitude exploratory; only W/S 0.178 calibrated; b_AT=0,b_GC=g exploratory",status="exploratory"),
      dict(topic="temporal switching vs event-wise orientation",parameter="sigma(t) shared at site",
           evidence="exact event-wise reverse-complement average sets within-class bias to zero (W/S-only); finite-lambda temporal switching retains sign-correlated drift E[sigma R] because preference persists across many population generations; permanent opposite-sign site mixture averages within-site static Q(g) and does not flip during a site's genealogy",
           empirical_support="distinct models; no data distinguish temporal switching from permanent mixture",status="exploratory"),
      dict(topic="biological plausibility",parameter="all g",
           evidence="required sign persistence 4.9e7-1.7e10 generations (U/lambda 385-1.34e5 copying units) is far longer than typical recombination/de novo mutation timescales and requires site-wide coordinated orientation persistence; no known molecular process establishes autonomous shared sign flips at these rates",
           empirical_support="unsupported; mechanism speculative",status="exploratory"),
      dict(topic="fast/slow limits and averaging",parameter="lambda->0 / lambda->infinity",
           evidence="slow limit recovers Stage 5 static single_S; fast continuous-time limit approaches W/S-only with O(1/lambda) corrections; naive event-wise averaging is not equivalent to finite-lambda stationary dynamics",
           empirical_support="mathematical identity/model result",status="supported_in_model"),
      dict(topic="benchmark-only vs conditional anchor",parameter="pi_total<=0.01643 and beta in[0,0.1]",
           evidence="all reported threshold regions are benchmark-only; stronger Stage4-style anchor remains separate and was infeasible for Stage5 within-class bias at 36/37 points",
           empirical_support="model-relative benchmark, not empirical claim",status="benchmark_only")]
    df=pd.DataFrame(ev)
    df.to_csv(OUT/"stage6_evidence_assessment.tsv",sep="\t",index=False)
    return df


def stream_manifest():
    parts=[]
    for part,path in [("direct",OUT/"stage6_direct_predictions.tsv"),
                      ("transient",OUT/"stage6_transient_g014_predictions.tsv"),
                      ("spots",OUT/"stage6_static_spots_predictions.tsv")]:
        d=pd.read_csv(path,sep="\t"); d=d[["scenario","Nc","seed"]].copy(); d["part"]=part
        parts.append(d)
    df=pd.concat(parts,ignore_index=True)
    df.to_csv(OUT/"stage6_stream_manifest.tsv",sep="\t",index=False)
    return df


def main():
    pdf,prdf,scen_arrays=build_predictions()
    cdf,tdf=large_census_analysis()
    pv=perturbation_validation(scen_arrays,pdf,prdf)
    canc=cancellation_table(scen_arrays)
    srec=static_recovery()
    rv=range_validation(pdf,prdf)
    ev=evidence_assessment(tdf)
    sm=stream_manifest()
    def rec(df): return json.loads(df.to_json(orient="records").replace("Infinity","null"))
    metrics=dict(
      all_analysis_completed=True,
      n_scenarios=int(len(pdf)),
      thresholds=rec(tdf),
      large_census_curve_rows=int(len(cdf)),
      static_recovery=dict(max_abs_z=float(srec["z_diff"].abs().max()),
                           max_abs_rel=float((srec["diff"]/srec["stage5_total"]).abs().max()),
                           rows=rec(srec)),
      perturbation_validation=dict(
        max_abs_diff=float(pv["abs_diff"].abs().max()) if len(pv) else None,
        max_rel_diff=float(pv["rel_diff"].abs().max()) if len(pv) else None,
        max_abs_z=float(pv["z_diff"].abs().max()) if len(pv) else None,
        expected_linearity_bound_at_2lmax=float(cdf[(cdf.g==0.014)&(cdf.lambda_factor==2.0)]["linear_rel_error"].abs().max()),
        note="first-order transient perturbation at g=.014, 10*lambda_max vs direct full WF switching across grid; at 10*lambda_max higher-order finite-M discrepancy reaches several percent, while exact reduced nonlinearity at 2*lambda_max is <3e-4 (brackets use lambda<=2*lambda_max); direct full WF brackets run for g=.05,.178; g=.014 exact brackets are first-order with stated systematic bound"),
      range_validation=rec(rv),
      qualifying_ranges=rec(pdf),
      cancellation=rec(canc),
      stream_manifest=dict(n_jobs=int(len(sm)),n_unique_seeds=int(sm.seed.nunique()),
                           all_unique=bool(sm.seed.nunique()==len(sm))),
      evidence_rows=int(len(ev)),
      chain_scope="benchmark-only model-relative threshold regions; no empirical parameter claim")
    (OUT/"stage6_metrics.json").write_text(json.dumps(metrics,indent=2)+"\n")
    print(json.dumps({k:metrics[k] for k in ("n_scenarios","static_recovery","perturbation_validation","stream_manifest")},indent=2))
    print("wrote stage6_metrics.json")

if __name__=="__main__":
    main()
