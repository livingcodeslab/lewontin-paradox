#!/usr/bin/env python3
"""Controlled convergence and calibrated linkage-sensitivity MC runs."""
from __future__ import annotations
import argparse, os, subprocess, math, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m

OUT = Path(__file__).resolve().parent
BIN = OUT / "wf_mc_bin"
S_CAP_DEFAULT = 0.03


def params(kind, Nc, s_scale=1.0, d=m.D_DEFAULT, r_bp=m.R_BP_DEFAULT):
    u = m.unlinked_prediction(kind, float(Nc), float(s_scale))
    direct = m.unlinked_prediction("direct", float(Nc), float(s_scale))
    sat = m.unlinked_prediction("saturating", float(Nc), float(s_scale))
    M_actual = 0.2 * float(Nc)
    s_eff = u["s_eff"]
    s_max = max(direct["s_eff"], sat["s_eff"])
    r_eff = m.r_effective(d, r_bp)
    # use the same production M_sim for all bias kinds at a given Nc/s_scale
    M_sim = max(1000, int(math.ceil(M_actual * max(s_max, 1e-12) / S_CAP_DEFAULT)))
    # in convergence caller overrides s_cap
    mu_sim = M_actual * m.MU / M_sim
    s_sim = M_actual * s_eff / M_sim
    r_sim = M_actual * r_eff / M_sim
    Tgen = max(300000.0, 5000.0 / (M_actual * m.MU), 30.0 / mu_sim)
    return dict(Nc=float(Nc), kind=kind, M_actual=M_actual, M_sim=M_sim, mu_sim=mu_sim,
                s_sim=s_sim, r_sim=r_sim, Tgen=Tgen, s_eff=s_eff, r_eff=r_eff,
                exact_total=u["pi_total"], exact_ch=u["pi_ch"], exact_co=u["pi_co"])


def run_one(mode, M_sim, mu, s, r, R, Tgen, seed, s_cap=None, threads=1):
    env = os.environ.copy(); env["OMP_NUM_THREADS"] = str(int(threads))
    cmd = [str(BIN), str(mode), str(M_sim), repr(mu), repr(s), repr(r), str(R), repr(Tgen), str(seed), "0.2"]
    out = subprocess.check_output(cmd, env=env, text=True).strip().split()
    v = [float(x) for x in out[:6]]
    return dict(mean_total=v[0], mean_H=v[1], mean_Q=v[2], se_total=v[3], se_H=v[4], se_Q=v[5])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--replicates", type=int, default=64)
    ap.add_argument("--workers", type=int, default=120); ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()
    if not BIN.exists():
        subprocess.run(["g++", "-O3", "-fopenmp", "-o", str(BIN), str(OUT / "wf_mc.cpp"), "-lgsl", "-lgslcblas"], check=True)
    # ---- sensitivity at Nc=1e9 ----
    Nc = 1e9; R = args.replicates
    jobs = []
    # controls (matched)
    for kind in ("neutral", "direct", "saturating"):
        p = params(kind, Nc)
        jobs.append(("control", kind, dict(d=1.0, r_bp=1e-8, s_scale=1.0), p, 4 if kind != "neutral" else 4, 9100 + (0 if kind=="neutral" else 10)*(1 if kind=="direct" else 2)))
    # separation
    for d in [0.0, 1.0, 20.0, 2000.0]:
        for kind in ("direct", "saturating"):
            p = params(kind, Nc, d=d); jobs.append(("separation", kind, dict(d=d, r_bp=1e-8, s_scale=1.0), p, 8, 10000 + int(d) + (0 if kind=="direct" else 5000)))
    # r_bp
    for rb in [0.0, 1e-8, 1e-5]:
        for kind in ("direct", "saturating"):
            p = params(kind, Nc, r_bp=rb); jobs.append(("r_bp", kind, dict(d=1.0, r_bp=rb, s_scale=1.0), p, 8, 20000 + int(-math.log10(rb)) if rb>0 else 20000, ))
    # s_scale matched linked + unlinked controls
    for ss in [0.01, 0.1, 0.3, 3.0, 10.0]:
        for kind in ("direct", "saturating"):
            p = params(kind, Nc, s_scale=ss)
            jobs.append(("s_scale_linked", kind, dict(d=1.0, r_bp=1e-8, s_scale=ss), p, 8, 30000 + int(ss*1000) + (0 if kind=="direct" else 7000)))
            jobs.append(("s_scale_unlinked", kind, dict(d=1.0, r_bp=1e-8, s_scale=ss), p, 8, 31000 + int(ss*1000) + (0 if kind=="direct" else 7000)))
    # convergence runs at selected Nc with halved rate cap (M_sim doubled, rates halved)
    conv_Ncs = [1e4, 1e6, 1e8, 1e10, 1e13]
    conv_jobs = []
    for Nc2 in conv_Ncs:
        for kind in ("neutral", "direct", "saturating"):
            for mode_sc in (["neutral"] if kind == "neutral" else ["unlinked", "linked"]):
                p0 = params(kind, Nc2)
                M_sim2 = max(2000, int(math.ceil(2 * p0["M_sim"])))
                mu2 = p0["M_actual"] * m.MU / M_sim2
                s2 = p0["M_actual"] * (0.0 if kind == "neutral" else p0["s_eff"]) / M_sim2
                r2 = 0.0 if (kind == "neutral" or mode_sc == "unlinked") else p0["M_actual"] * p0["r_eff"] / M_sim2
                mode = 4 if (kind == "neutral" or mode_sc == "unlinked") else 8
                conv_jobs.append(dict(Nc=Nc2, kind=kind, model="neutral" if kind=="neutral" else mode_sc,
                                      mode=mode, M_sim=M_sim2, mu=mu2, s=s2, r=r2,
                                      Tgen=p0["Tgen"] * (M_sim2 / p0["M_sim"])))
    rows = []
    def do_job(job):
        typ, kind, meta, p, mode, seed = job
        res = run_one(mode, p["M_sim"], p["mu_sim"], p["s_sim"], p["r_sim"], R, p["Tgen"], seed, threads=args.threads)
        row = dict(table="sensitivity", sweep=typ, bias_kind=kind, Nc=Nc, d_bp=meta["d"], r_bp=meta["r_bp"],
                   s_scale=meta["s_scale"], M_sim=p["M_sim"], mu_sim=p["mu_sim"], s_sim=p["s_sim"],
                   r_sim=p["r_sim"], Tgen=p["Tgen"], exact_total=p["exact_total"], exact_ch=p["exact_ch"],
                   exact_co=p["exact_co"], s_eff=p["s_eff"], r_eff=p["r_eff"], **res)
        return row
    def do_conv(j):
        seed = 40000 + int(math.log10(j["Nc"])*100) + (0 if j["kind"]=="neutral" else 1000 if j["kind"]=="direct" else 2000) + (0 if j["model"]!="linked" else 500)
        res = run_one(j["mode"], j["M_sim"], j["mu"], j["s"], j["r"], R, j["Tgen"], seed, threads=args.threads)
        row = dict(table="convergence", sweep=j["model"], bias_kind=j["kind"], Nc=j["Nc"],
                   d_bp=1.0, r_bp=1e-8, s_scale=1.0, M_sim=j["M_sim"], mu_sim=j["mu"], s_sim=j["s"],
                   r_sim=j["r"], Tgen=j["Tgen"], exact_total=params(j["kind"],j["Nc"])["exact_total"],
                   exact_ch=params(j["kind"],j["Nc"])["exact_ch"], exact_co=params(j["kind"],j["Nc"])["exact_co"],
                   s_eff=params(j["kind"],j["Nc"])["s_eff"], r_eff=params(j["kind"],j["Nc"])["r_eff"], **res)
        return row
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(do_job, j) for j in jobs] + [ex.submit(do_conv, j) for j in conv_jobs]
        for f in as_completed(futs): rows.append(f.result())
    df = pd.DataFrame(rows)
    sens = df[df.table == "sensitivity"].drop(columns=["table"]).sort_values(["sweep","bias_kind","d_bp","r_bp","s_scale"]).reset_index(drop=True)
    conv = df[df.table == "convergence"].drop(columns=["table"]).sort_values(["Nc","bias_kind","sweep"]).reset_index(drop=True)
    # For sensitivity add suppression relative to matched controls
    # controls keyed by kind (neutral, unlinked) - identify control rows
    ctrl_direct = sens[(sens.sweep == "control") & (sens.bias_kind == "direct")].iloc[0]
    ctrl_sat = sens[(sens.sweep == "control") & (sens.bias_kind == "saturating")].iloc[0]
    ctrl_neutral = sens[(sens.sweep == "control") & (sens.bias_kind == "neutral")].iloc[0]
    # for s_scale_unlinked use paired row; for linked/separation/rbp use direct/sat controls at s_scale=1 (except s_scale linked compare own unlinked row)
    sup_total=[]; se_sup=[]
    for _,r in sens.iterrows():
        if r.sweep in ("separation","r_bp") and r.bias_kind in ("direct","saturating"):
            c = ctrl_direct if r.bias_kind=="direct" else ctrl_sat
        elif r.sweep == "s_scale_linked":
            u = sens[(sens.sweep=="s_scale_unlinked") & (sens.sweep.notna()) & (sens.bias_kind==r.bias_kind) & np.isclose(sens.s_scale,r.s_scale)].iloc[0]
            c = u
        elif r.sweep == "s_scale_unlinked":
            c = None
        elif r.sweep == "control":
            c = None if r.bias_kind=="neutral" else (ctrl_neutral if False else None)
        else:
            c = None
        if c is not None:
            ratio = r.mean_total / c.mean_total
            se_ratio = ratio * math.sqrt((r.se_total/r.mean_total)**2 + (c.se_total/c.mean_total)**2)
            sup_total.append(1.0-ratio); se_sup.append(se_ratio)
        else:
            sup_total.append(np.nan); se_sup.append(np.nan)
    sens["suppression_total_vs_matched"] = sup_total
    sens["se_suppression_total_vs_matched"] = se_sup
    sens.to_csv(OUT / "stage3_simulation_sensitivity.tsv", sep="\t", index=False, float_format="%.12g")
    # convergence suppression ratios vs matched controls
    conv_rows=[]
    for Nc2 in conv_Ncs:
        nrow = conv[(conv.Nc==Nc2)&(conv.bias_kind=="neutral")&(conv.sweep=="neutral")].iloc[0]
        for kind in ("direct","saturating"):
            urow = conv[(conv.Nc==Nc2)&(conv.bias_kind==kind)&(conv.sweep=="unlinked")].iloc[0]
            lrow = conv[(conv.Nc==Nc2)&(conv.bias_kind==kind)&(conv.sweep=="linked")].iloc[0]
            ratio=lrow.mean_total/urow.mean_total
            se_ratio=ratio*math.sqrt((lrow.se_total/lrow.mean_total)**2+(urow.se_total/urow.mean_total)**2)
            conv_rows.append(dict(Nc=Nc2,bias_kind=kind,M_sim=lrow.M_sim,Tgen=lrow.Tgen,
                sim_neutral_total=nrow.mean_total,sim_unlinked_total=urow.mean_total,sim_linked_total=lrow.mean_total,
                suppression_total_vs_unlinked=1-ratio,se_suppression=se_ratio,
                exact_unlinked_total=urow.exact_total))
    pd.DataFrame(conv_rows).to_csv(OUT / "stage3_simulation_convergence.tsv", sep="\t", index=False, float_format="%.12g")
    conv.to_csv(OUT / "stage3_simulation_convergence_raw.tsv", sep="\t", index=False, float_format="%.12g")
    print("done", len(sens), len(conv), "seconds", round(time.time()-t0,1))

if __name__ == "__main__":
    main()
