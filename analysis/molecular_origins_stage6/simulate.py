#!/usr/bin/env python3
"""Stage 6 GSL rescaled WF driver: direct switching, redraw controls, transient flip."""
from __future__ import annotations
import argparse, math, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m

OUT = Path(__file__).resolve().parent
SRC = OUT / "wf_mc6.cpp"; BIN = OUT / "wf_mc6_bin"
COLS = ["mean_total","mean_H","mean_Q","mean_QW","mean_QS","mean_p",
        "se_total","se_H","se_Q","se_QW","se_QS","se_p"]
G_LIST = [0.014, 0.05, 0.178]


def splitmix64(x):
    x = (int(x) + 0x9e3779b97f4a7c15) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & 0xFFFFFFFFFFFFFFFF
    return (x ^ (x >> 31)) & 0xFFFFFFFFFFFFFFFF


A_SPLIT = 0x9e3779b97f4a7c15
MASK64 = (1 << 64) - 1


def effective_seed(base_seed, rep):
    """Effective 64-bit seed passed to GSL for replicate index rep (0-based)."""
    return splitmix64(int(base_seed) ^ ((A_SPLIT * (int(rep) + 1)) & MASK64))


def gsl_seed_key(base_seed, rep):
    """GSL mt19937 uses the low 32 bits of the supplied unsigned-long seed.

    Disjointness of random streams therefore requires disjoint low-32-bit
    effective seeds, not merely distinct 64-bit values.
    """
    return effective_seed(base_seed, rep) & 0xFFFFFFFF


def job_seed_keys(base_seed, R):
    return [gsl_seed_key(base_seed, r) for r in range(int(R))]


def stage5_reserved_seed_keys():
    """Low-32 effective seed keys of all audited Stage 5 scans we can reconstruct."""
    keys = set()
    def add(base, R):
        keys.update(job_seed_keys(base, R))
    sc6 = ['neutral','ws_only','single_W','single_S','dual','dual_negative']
    for i in range(37):
        for j in range(6):
            add(splitmix64(17 + 1000003 * (1000*i + j + 1)), 256)
    sc4 = ['gamma_0135','gamma_0140','gamma_0200','gamma_0500']
    for i in range(37):
        for j in range(4):
            add(splitmix64(5501 + 1000003 * (1000*i + j + 1)), 256)
    gammas = [0.0,0.002,0.005,0.008,0.010,0.012,0.013,0.0132,0.0134,
              0.0135,0.0136,0.014,0.016,0.020,0.050,0.100,0.178,0.300,0.500]
    nsc = len(gammas) + 12 + 9 + 3
    for i in range(37):
        for j in range(nsc):
            add(splitmix64(17 + 1000003 * (1000*i + j + 1)), 64)
    for i in range(6):
        for j in range(9):
            add(splitmix64(300001 + 1000003 * (1000*i + j + 1) + 551), 1024)
    for i in range(3):
        for j in range(9):
            add(splitmix64(1701 + 1000003 * (1000*i + j + 1)), 512)
    for idx in range(5):
        add(splitmix64(9000 + idx), 4000)
    for v in (7001,7002,7003,8001,8002,8003,9001,9002):
        add(splitmix64(v), 512)
    return keys


def allocate_disjoint_jobs(jobs, reserved_keys, transient=False):
    """Return new job list with base seeds whose low-32 effective keys are disjoint."""
    used = set(reserved_keys)
    out = []
    for job in list(jobs):
        job = list(job)
        si = 5 if transient else 7
        R = int(job[4] if transient else job[6])
        cand = int(job[si])
        while True:
            keys = job_seed_keys(cand, R)
            if len(set(keys)) == len(keys) and not any(k in used for k in keys):
                break
            cand = splitmix64(cand + 1)
        used.update(keys)
        job[si] = cand
        out.append(tuple(job))
    return out


def ensure_bin():
    if not BIN.exists() or BIN.stat().st_mtime < SRC.stat().st_mtime:
        subprocess.run(["g++","-O3","-fopenmp","-o",str(BIN),str(SRC),
                        "-lgsl","-lgslcblas"],check=True)
    return BIN


def params_for(Nc, g, lam=0.0, mode="switch"):
    """Scaled parameters; all generator rates (including lambda) scale with c=M_actual/M_sim."""
    Nc=float(Nc); g=float(g); M_actual=0.2*Nc
    bmax=max(m.DELTA, abs(g))
    M_sim=max(1000, int(math.ceil(M_actual*2.0*m.U*bmax/0.03)))
    mu_sim=M_actual*m.MU/M_sim
    u_sim=M_actual*m.U/M_sim
    c=M_actual/M_sim
    Tgen=max(300000.0, 5000.0/(M_actual*m.MU), 30.0/mu_sim)
    lam_sim=float(lam)*c
    if mode=="switch" and lam_sim>0:
        # require >=20 sign flips per trajectory for stationarity of the slow telegraph
        Tgen=max(Tgen, 20.0/lam_sim)
    return dict(Nc=Nc,g=g,lam=float(lam),lam_sim=lam_sim,mode=mode,
                M_actual=M_actual,M_sim=M_sim,c=c,mu_sim=mu_sim,u_sim=u_sim,Tgen=Tgen)


def run_job_normal(args):
    binp,Nc,name,g,lam,mode,R,seed,threads,params_override=args
    p=params_override if params_override is not None else params_for(Nc,g,lam,mode)
    env=os.environ.copy(); env["OMP_NUM_THREADS"]=str(int(threads))
    cmd=[str(binp),str(p["M_sim"]),repr(p["mu_sim"]),repr(p["u_sim"]),repr(m.DELTA),
         repr(p["g"]),repr(p["lam_sim"]),str(R),repr(p["Tgen"]),str(seed),"0.2","1",mode]
    out=subprocess.check_output(cmd,env=env,text=True).strip().splitlines()
    vals=[float(x) for x in out[0].split()]
    assert len(vals)==len(COLS)+1,(len(vals),out[0])
    assert int(round(vals[-1]))==R
    row=dict(scenario=name,**p,replicates=R,seed=seed)
    row.update(dict(zip(COLS,vals[:-1])))
    raw=[]
    for line in out[1:]:
        toks=line.split()
        if not toks or toks[0]!="RAW": continue
        rr=dict(scenario=name,Nc=p["Nc"],replicate=int(toks[1]),
                mean_total=float(toks[2]),mean_H=float(toks[3]),
                mean_Q=float(toks[4]),mean_QW=float(toks[5]),
                mean_QS=float(toks[6]),mean_p=float(toks[7]))
        if "variant" in p: rr["variant"]=p["variant"]
        raw.append(rr)
    assert len(raw)==R,(name,Nc,len(raw),R)
    return row,raw


def run_job_transient(args):
    binp,Nc,name,g,R,seed,threads=args
    p=params_for(Nc,g,0.0,"switch")
    # transient duration: enough relaxation of copying-mutation dynamics; monomorphic shortcut handles long low-Nc waits
    relax=max(p["u_sim"]*g + p["mu_sim"], 1e-12)
    Ttrans=min(p["Tgen"], max(200000.0, 50.0/relax))
    Tburn=p["Tgen"]
    env=os.environ.copy(); env["OMP_NUM_THREADS"]=str(int(threads))
    cmd=[str(binp),"transient",str(p["M_sim"]),repr(p["mu_sim"]),repr(p["u_sim"]),
         repr(m.DELTA),repr(g),str(R),repr(Tburn),repr(Ttrans),str(seed)]
    out=subprocess.check_output(cmd,env=env,text=True).strip().splitlines()
    vals=[float(x) for x in out[0].split()]
    assert len(vals)==7,(len(vals),out[0])
    mI,seI,mL,mQ,seQ,Rout,Tout=vals
    assert int(round(Rout))==R
    row=dict(scenario=name,**p,Tburn=Tburn,Ttrans=Ttrans,replicates=R,seed=seed,
             mean_intQ=mI,se_intQ=seI,mean_intQ_late=mL,mean_Q_end=mQ,se_Q_end=seQ)
    raw=[]; bins=[]
    for line in out[1:]:
        toks=line.split()
        if not toks: continue
        if toks[0]=="RAW":
            raw.append(dict(scenario=name,Nc=p["Nc"],replicate=int(toks[1]),
                            intQ=float(toks[2]),intQ_late=float(toks[3]),Q_end=float(toks[4])))
        elif toks[0]=="BIN":
            bins.append(dict(scenario=name,Nc=p["Nc"],bin=int(toks[1]),t_start=float(toks[2]),mean_Q=float(toks[3])))
    assert len(raw)==R,(name,Nc,len(raw),R)
    return row,raw,bins


def run_batch(jobs,out_prefix,transient=False,workers=48,threads=3):
    binp=ensure_bin(); rows=[]; raw=[]; bins=[]
    t0=time.time()
    with ThreadPoolExecutor(max_workers=int(workers)) as ex:
        futs=[ex.submit(run_job_transient if transient else run_job_normal,j) for j in jobs]
        for f in as_completed(futs):
            if transient:
                r,rw,b=f.result(); rows.append(r); raw.extend(rw); bins.extend(b)
            else:
                r,rw=f.result(); rows.append(r); raw.extend(rw)
    df=pd.DataFrame(rows).sort_values(["scenario","Nc"])
    rdf=pd.DataFrame(raw).sort_values(["scenario","Nc","replicate"])
    df.to_csv(OUT/(out_prefix+"_predictions.tsv"),sep="\t",index=False,float_format="%.12g")
    rdf.to_csv(OUT/(out_prefix+"_replicates.tsv"),sep="\t",index=False,float_format="%.12g")
    if transient:
        bdf=pd.DataFrame(bins).sort_values(["scenario","Nc","bin"])
        bdf.to_csv(OUT/(out_prefix+"_bins.tsv"),sep="\t",index=False,float_format="%.12g")
    print("wrote",out_prefix,"jobs",len(jobs),"rows",len(df),"raw",len(rdf),"seconds",round(time.time()-t0,1))
    return df,rdf


def switching_scenarios():
    sc=[]
    for g in [0.05,0.178]:
        lm=m.lambda_max(g)
        for fac,tag in [(0.5,"lam05"),(1.0,"lam1"),(2.0,"lam2")]:
            sc.append((f"sw_g{g:g}_{tag}".replace('.',''),  g, fac*lm, "switch", 128))
    lm=m.lambda_max(0.014)
    sc.append(("sw_g0014_lam10",0.014,10.0*lm,"switch",128))
    return sc


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--replicates",type=int,default=None)
    ap.add_argument("--workers",type=int,default=48)
    ap.add_argument("--threads",type=int,default=3)
    ap.add_argument("--n-grid",type=int,default=37)
    ap.add_argument("--part",default="all")
    args=ap.parse_args()
    Ncs=[float(x) for x in np.logspace(4,13,args.n_grid)]
    binp=ensure_bin()
    reserved=stage5_reserved_seed_keys() if args.part in ("all","direct","transient","spots","dense","convergence") else set()
    if args.part in ("all","direct"):
        jobs=[]; idx=0
        for name,g,lam,mode,R0 in switching_scenarios():
            R=args.replicates or R0
            for i,Nc in enumerate(Ncs):
                idx+=1
                seed=splitmix64(810000 + 1000003*(idx) + 97)
                jobs.append((binp,Nc,name,g,lam,mode,R,seed,args.threads,None))
        jobs=allocate_disjoint_jobs(jobs,reserved)
        run_batch(jobs,"stage6_direct",workers=args.workers,threads=args.threads)
    if args.part in ("all","transient"):
        jobs=[]; idx=0
        for i,Nc in enumerate(Ncs):
            idx+=1
            seed=splitmix64(730000 + 1000003*idx + 211)
            jobs.append((binp,Nc,"transient_g014",0.014,args.replicates or 128,seed,args.threads))
        jobs=allocate_disjoint_jobs(jobs,reserved,transient=True)
        run_batch(jobs,"stage6_transient_g014",transient=True,workers=args.workers,threads=args.threads)
    if args.part in ("all","dense"):
        Ndense=[float(x) for x in np.logspace(4,13,145)]
        dense_sc = [("sw_g005_lam1",0.05,float(m.lambda_max(0.05)),"switch",args.replicates or 128),
                    ("sw_g0178_lam1",0.178,float(m.lambda_max(0.178)),"switch",args.replicates or 128)]
        used=set(reserved)
        # include already-generated Stage 6 scans in the low-32-bit reserved set
        for path in [OUT/"stage6_direct_predictions.tsv",OUT/"stage6_transient_g014_predictions.tsv",
                     OUT/"stage6_static_spots_predictions.tsv"]:
            if path.exists():
                d=pd.read_csv(path,sep="\t")
                for _,r in d.iterrows():
                    used.update(job_seed_keys(int(r["seed"]),int(r["replicates"])))
        jobs=[]; idx=0
        for name,g,lam,mode,R0 in dense_sc:
            for Nc in Ndense:
                idx+=1
                seed=splitmix64(660000 + 1000003*idx + 173)
                jobs.append((binp,Nc,name,g,lam,mode,R0,seed,args.threads,None))
        jobs=allocate_disjoint_jobs(jobs,used)
        run_batch(jobs,"stage6_dense_switching",workers=args.workers,threads=args.threads)
    if args.part in ("all","convergence"):
        # paired M_sim vs 2*M_sim convergence checks at selected Nc/scenarios
        conv_specs = []
        conv_ncs = [1e8,1e9,1e10,1e11,1e12,1e13]
        for nm,g,lam,mode in [
            ("permanent_g014",0.014,0.0,"static"),
            ("permanent_g050",0.050,0.0,"static"),
            ("permanent_g178",0.178,0.0,"static"),
            ("sw_g005_lam1",0.050,float(m.lambda_max(0.05)),"switch"),
            ("sw_g0178_lam1",0.178,float(m.lambda_max(0.178)),"switch"),
        ]:
            for Nc in conv_ncs:
                conv_specs.append((nm,g,lam,mode,Nc))
        used=set(reserved)
        for path in [OUT/"stage6_direct_predictions.tsv",OUT/"stage6_transient_g014_predictions.tsv",
                     OUT/"stage6_static_spots_predictions.tsv",OUT/"stage6_dense_switching_predictions.tsv"]:
            if path.exists():
                d=pd.read_csv(path,sep="\t")
                for _,r in d.iterrows():
                    used.update(job_seed_keys(int(r["seed"]),int(r["replicates"])))
        jobs=[]; idx=0
        for name,g,lam,mode,Nc in conv_specs:
            p=params_for(float(Nc),g,lam,mode)
            for variant in ("base","double"):
                if variant=="base":
                    pv=dict(p)
                else:
                    pv=dict(p)
                    pv["M_sim"]=2*p["M_sim"]
                    pv["mu_sim"]=p["mu_sim"]/2.0
                    pv["u_sim"]=p["u_sim"]/2.0
                    pv["lam_sim"]=p["lam_sim"]/2.0
                    pv["c"]=p["c"]/2.0
                    pv["Tgen"]=max(2.0*p["Tgen"],300000.0)
                pv["variant"]=variant
                idx+=1
                seed=splitmix64(770000 + 1000003*idx + 197)
                jobs.append((binp,float(Nc),name,g,lam,mode,args.replicates or 1024,seed,args.threads,pv))
        jobs=allocate_disjoint_jobs(jobs,used)
        run_batch(jobs,"stage6_convergence",workers=args.workers,threads=args.threads)
    if args.part in ("all","spots"):
        # spot static validation against Stage5 R256 at selected Nc
        Ns=[1e4,1e6,1e8,1e10,1e13]; jobs=[]
        for gi,g in enumerate(G_LIST):
            for i,Nc in enumerate(Ns):
                for mode in ("static",):
                    seed=splitmix64(640000 + 1000003*(gi*100+i+1))
                    jobs.append((binp,float(Nc),f"static_spot_g{g:g}".replace('.',''),g,0.0,mode,
                                 512,seed,args.threads,None))
        jobs=allocate_disjoint_jobs(jobs,reserved)
        run_batch(jobs,"stage6_static_spots",workers=args.workers,threads=args.threads)

if __name__=="__main__":
    main()
