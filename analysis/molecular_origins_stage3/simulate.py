#!/usr/bin/env python3
"""Run controlled rescaled Wright-Fisher Monte Carlo for Stage 3 primary grid.

The continuous 8-haplotype diffusion depends only on products
alpha=M*mu, gamma=M*s_eff and rho=M*r_eff.  We simulate a matched discrete WF
with population size M_sim and per-generation rates scaled by M_actual/M_sim,
choosing M_sim large and per-generation rates small (s'<=s_cap) so the discrete
chain approximates the diffusion; independent replicates and rates are fixed
seeds so output is deterministic.  A monomorphic-state event-driven shortcut is
used only when per-generation mutation is tiny (mu<1e-3 and event probability
<0.01); it samples the exact geometric waiting time and the exact conditional
multinomial given at least one mutation (including multi-mutant events).
"""
from __future__ import annotations
import argparse, os, subprocess, sys, math, json, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
MODEL = OUT.parent / "molecular_origins_stage3"  # same directory
sys.path.insert(0, str(OUT))
import model as m

SRC = OUT / "wf_mc.cpp"
BIN = OUT / "wf_mc_bin"
SCENARIOS = ["neutral", "unlinked_direct", "linked_direct", "unlinked_saturating", "linked_saturating"]


def splitmix64(x):
    x = (int(x) + 0x9e3779b97f4a7c15) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & 0xFFFFFFFFFFFFFFFF
    return (x ^ (x >> 31)) & 0xFFFFFFFFFFFFFFFF


def ensure_bin():
    if not BIN.exists() or BIN.stat().st_mtime < SRC.stat().st_mtime:
        subprocess.run(["g++", "-O3", "-fopenmp", "-o", str(BIN), str(SRC), "-lgsl", "-lgslcblas"], check=True)
    return BIN


def params_for(Nc, s_cap=0.03, M_min=1000):
    M_actual = 0.2 * float(Nc)
    direct = m.unlinked_prediction("direct", float(Nc), 1.0)
    sat = m.unlinked_prediction("saturating", float(Nc), 1.0)
    neutral = m.unlinked_prediction("neutral", float(Nc), 1.0)
    s_max = max(direct["s_eff"], sat["s_eff"])
    M_sim = max(int(M_min), int(math.ceil(M_actual * s_max / s_cap)))
    mu_sim = M_actual * m.MU / M_sim
    r_eff = m.r_effective(m.D_DEFAULT, m.R_BP_DEFAULT)
    r_sim = M_actual * r_eff / M_sim
    alpha = M_actual * m.MU
    # duration criterion: enough mutation steps at the rescaled rate plus burn-in;
    # 30/mu_sim scales with M_sim and fixes strong-selection-scaled sensitivity runs
    Tgen = max(300000.0, 5000.0 / alpha, 30.0 / mu_sim)
    return dict(Nc=float(Nc), M_actual=M_actual, M_sim=M_sim, mu_sim=mu_sim,
                r_eff=r_eff, r_sim=r_sim, alpha=alpha, Tgen=Tgen,
                s_direct=direct["s_eff"], s_sat=sat["s_eff"],
                H_exact_unlinked_direct=direct["pi_ch"], Q_exact_unlinked_direct=direct["pi_co"],
                H_exact_unlinked_sat=sat["pi_ch"], Q_exact_unlinked_sat=sat["pi_co"],
                H_exact_neutral=neutral["pi_ch"], Q_exact_neutral=neutral["pi_co"])


def run_job(args):
    binp, Nc, scenario, rep, s_cap, seed, threads = args
    p = params_for(Nc, s_cap=s_cap)
    if scenario == "neutral":
        mode = 4; s_sim = 0.0; r_sim = 0.0
    elif scenario == "unlinked_direct":
        mode = 4; s_sim = p["M_actual"] * p["s_direct"] / p["M_sim"]; r_sim = 0.0
    elif scenario == "linked_direct":
        mode = 8; s_sim = p["M_actual"] * p["s_direct"] / p["M_sim"]; r_sim = p["r_sim"]
    elif scenario == "unlinked_saturating":
        mode = 4; s_sim = p["M_actual"] * p["s_sat"] / p["M_sim"]; r_sim = 0.0
    elif scenario == "linked_saturating":
        mode = 8; s_sim = p["M_actual"] * p["s_sat"] / p["M_sim"]; r_sim = p["r_sim"]
    else:
        raise KeyError(scenario)
    env = os.environ.copy(); env["OMP_NUM_THREADS"] = str(int(threads))
    cmd = [str(binp), str(mode), str(p["M_sim"]), repr(p["mu_sim"]), repr(s_sim), repr(r_sim),
           str(rep), repr(p["Tgen"]), str(seed), "0.2"]
    out = subprocess.check_output(cmd, env=env, text=True).strip().split()
    vals = [float(x) for x in out[:6]]
    return dict(Nc=float(Nc), scenario=scenario, M_actual=p["M_actual"], M_sim=p["M_sim"],
                mu_sim=p["mu_sim"], s_sim=s_sim, r_sim=r_sim, Tgen=p["Tgen"],
                mean_total=vals[0], mean_H=vals[1], mean_Q=vals[2],
                se_total=vals[3], se_H=vals[4], se_Q=vals[5],
                H_exact_unlinked_direct=p["H_exact_unlinked_direct"],
                Q_exact_unlinked_direct=p["Q_exact_unlinked_direct"],
                H_exact_unlinked_sat=p["H_exact_unlinked_sat"],
                Q_exact_unlinked_sat=p["Q_exact_unlinked_sat"],
                H_exact_neutral=p["H_exact_neutral"], Q_exact_neutral=p["Q_exact_neutral"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=32)
    ap.add_argument("--workers", type=int, default=160)
    ap.add_argument("--s-cap", type=float, default=0.03)
    ap.add_argument("--n-grid", type=int, default=37)
    ap.add_argument("--out", default="stage3_simulation_predictions.tsv")
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()
    binp = ensure_bin()
    Ncs = np.logspace(4, 13, args.n_grid)
    jobs = []
    for i, Nc in enumerate(Ncs):
        for j, sc in enumerate(SCENARIOS):
            seed = splitmix64(1000003 * (1000 * i + j + 1) + 17)
            jobs.append((binp, float(Nc), sc, args.replicates, args.s_cap, seed, args.threads))
    rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_job, j) for j in jobs]
        for f in as_completed(futs):
            rows.append(f.result())
    df = pd.DataFrame(rows).sort_values(["Nc", "scenario"])
    df.to_csv(OUT / args.out, sep="\t", index=False, float_format="%.12g")
    print("wrote", OUT / args.out, "rows", len(df), "seconds", round(time.time()-t0, 1))


if __name__ == "__main__":
    main()
