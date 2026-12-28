#!/usr/bin/env python3
"""MC sensitivity across Nc to obtain diversity AND elasticity responses at Nc=1e9."""
from __future__ import annotations
import argparse, os, subprocess, math, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m
from simulate_extras import params, run_one, BIN, OUT

NCS_SENS = [1e9 * 10**(-0.25), 1e9, 1e9 * 10**(0.25)]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--replicates", type=int, default=64)
    ap.add_argument("--workers", type=int, default=140); ap.add_argument("--threads", type=int, default=1); args = ap.parse_args()
    if not BIN.exists():
        subprocess.run(["g++", "-O3", "-fopenmp", "-o", str(BIN), str(OUT / "wf_mc.cpp"), "-lgsl", "-lgslcblas"], check=True)
    # production unlinked R128 controls for d/rbp at grid Nc (already includes these 3 Nc)
    prod = pd.read_csv(OUT / "stage3_simulation_predictions.tsv", sep="\t")
    settings = []
    for d in [0.0, 1.0, 20.0, 2000.0]:
        for kind in ("direct", "saturating"):
            settings.append(dict(sweep="separation", bias_kind=kind, d_bp=d, r_bp=1e-8, s_scale=1.0))
    for rb in [0.0, 1e-8, 1e-5]:
        for kind in ("direct", "saturating"):
            settings.append(dict(sweep="r_bp", bias_kind=kind, d_bp=1.0, r_bp=rb, s_scale=1.0))
    for ss in [0.01, 0.1, 0.3, 3.0, 10.0]:
        for kind in ("direct", "saturating"):
            settings.append(dict(sweep="s_scale", bias_kind=kind, d_bp=1.0, r_bp=1e-8, s_scale=ss))
    jobs = []
    for st in settings:
        for Nc in NCS_SENS:
            p = params(st["bias_kind"], Nc, s_scale=st["s_scale"], d=st["d_bp"], r_bp=st["r_bp"])
            seed = 50000 + 1000 * int(round(math.log10(Nc)*4)) + (0 if st["bias_kind"]=="direct" else 100) + {"separation":0,"r_bp":200,"s_scale":400}[st["sweep"]] + int(st["d_bp"])%50
            jobs.append((st, Nc, p, 8, seed))
            if st["sweep"] == "s_scale":
                jobs.append((st, Nc, p, 4, seed + 50))  # matched unlinked scaled control
    rows = []
    def do(job):
        st, Nc, p, mode, seed = job
        res = run_one(mode, p["M_sim"], p["mu_sim"], p["s_sim"], p["r_sim"] if mode==8 else 0.0,
                      args.replicates, p["Tgen"], seed, threads=args.threads)
        return dict(sweep=st["sweep"], bias_kind=st["bias_kind"], Nc=Nc, d_bp=st["d_bp"], r_bp=st["r_bp"], s_scale=st["s_scale"],
                    model="linked" if mode==8 else "unlinked_sim", M_sim=p["M_sim"], mu_sim=p["mu_sim"],
                    s_sim=p["s_sim"], r_sim=p["r_sim"] if mode==8 else 0.0, Tgen=p["Tgen"],
                    exact_unlinked_total=p["exact_total"], exact_unlinked_ch=p["exact_ch"], exact_unlinked_co=p["exact_co"],
                    **res)
    t0=time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        fs=[ex.submit(do,j) for j in jobs]
        for f in as_completed(fs): rows.append(f.result())
    df=pd.DataFrame(rows).sort_values(["sweep","bias_kind","d_bp","r_bp","s_scale","model","Nc"]).reset_index(drop=True)
    # attach matched unlinked total and suppression
    outrows=[]
    for _,r in df[df.model=="linked"].iterrows():
        if r.sweep=="s_scale":
            u=df[(df.model=="unlinked_sim")&(df.sweep==r.sweep)&(df.bias_kind==r.bias_kind)&(df.d_bp==r.d_bp)&(df.r_bp==r.r_bp)&(df.s_scale==r.s_scale)&(np.isclose(df.Nc,r.Nc))].iloc[0]
            U=u.mean_total; seU=u.se_total
        else:
            u=prod[(prod.scenario=="unlinked_"+r.bias_kind)&np.isclose(prod.Nc,r.Nc)].iloc[0]
            U=u.mean_total; seU=u.se_total
        ratio=r.mean_total/U
        se_ratio=ratio*math.sqrt((r.se_total/r.mean_total)**2+(seU/U)**2)
        rr=dict(r); rr["matched_unlinked_total"]=float(U); rr["se_matched_unlinked_total"]=float(seU)
        rr["suppression_total_vs_matched"]=float(1-ratio); rr["se_suppression_total_vs_matched"]=float(se_ratio)
        rr["log_unlinked_ratio"]=float(math.log(ratio)); rr["se_log_unlinked_ratio"]=float(se_ratio/ratio)
        outrows.append(rr)
    out=pd.DataFrame(outrows)
    # central elasticity at Nc=1e9: derivative of log ratio wrt ln Nc from low/center/high points
    elastic=[]
    dz=math.log(NCS_SENS[2])-math.log(1e9)
    for st in settings:
        sub=out[(out.sweep==st["sweep"])&(out.bias_kind==st["bias_kind"])&(out.d_bp==st["d_bp"])&(out.r_bp==st["r_bp"])&(out.s_scale==st["s_scale"])].sort_values("Nc")
        if len(sub)!=3: continue
        lo,mid,hi=sub.iloc[0],sub.iloc[1],sub.iloc[2]
        gprime=(hi.log_unlinked_ratio-lo.log_unlinked_ratio)/(2*dz)
        se_gprime=math.sqrt((hi.se_log_unlinked_ratio**2+lo.se_log_unlinked_ratio**2))/(2*dz)
        # exact unlinked elasticity at 1e9 at the exact Nc scales? model has s_scale support
        uel=m.unlinked_elasticities(st["bias_kind"],1e9,st["s_scale"])
        elastic.append(dict(sweep=st["sweep"],bias_kind=st["bias_kind"],d_bp=st["d_bp"],r_bp=st["r_bp"],s_scale=st["s_scale"],
            Nc=1e9, suppression_total_sim=float(mid.suppression_total_vs_matched), se_suppression=float(mid.se_suppression_total_vs_matched),
            log_suppression_elasticity=float(gprime), se_log_suppression_elasticity=float(se_gprime),
            beta_unlinked_exact=float(uel["beta_pi_total"]), beta_linked_estimate=float(uel["beta_pi_total"]+gprime),
            se_beta_linked_estimate=float(se_gprime)))
    out.to_csv(OUT/"stage3_simulation_sensitivity.tsv",sep="\t",index=False,float_format="%.12g")
    pd.DataFrame(elastic).to_csv(OUT/"stage3_simulation_sensitivity_elasticity.tsv",sep="\t",index=False,float_format="%.12g")
    print("done",len(out),len(elastic),"seconds",round(time.time()-t0,1))
if __name__=="__main__": main()
