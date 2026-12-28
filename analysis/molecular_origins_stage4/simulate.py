#!/usr/bin/env python3
"""Rescaled Wright-Fisher simulation for Stage 4 collective tract model."""
from __future__ import annotations
import argparse, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m

OUT = Path(__file__).resolve().parent
SRC = OUT / "wf_mc4.cpp"; BIN = OUT / "wf_mc4_bin"
SCENARIOS = ["neutral", "unlinked_biased", "single_neighbor", "multi_site", "phase_independent"]
# (kmax, phase_project, delta, u)
SC_FLAGS = {
    "neutral": (2, 0, 0.0, m.U),
    "unlinked_biased": (0, 0, m.DELTA, m.U),
    "single_neighbor": (1, 0, m.DELTA, m.U),
    "multi_site": (2, 0, m.DELTA, m.U),
    "phase_independent": (2, 1, m.DELTA, m.U),
}
COLS = ["mean_total", "mean_H", "mean_Q", "mean_mismatch", "mean_absD", "mean_D2",
        "mean_phase_cov", "mean_phase_corr", "mean_neighbor_corr", "mean_qn", "mean_pS",
        "se_total", "se_H", "se_Q", "se_mismatch", "se_absD", "se_D2",
        "se_phase_cov", "se_phase_corr", "se_neighbor_corr", "se_qn", "se_pS"]


def splitmix64(x):
    x = (int(x) + 0x9e3779b97f4a7c15) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & 0xFFFFFFFFFFFFFFFF
    return (x ^ (x >> 31)) & 0xFFFFFFFFFFFFFFFF


def ensure_bin():
    if not BIN.exists() or BIN.stat().st_mtime < SRC.stat().st_mtime:
        subprocess.run(["g++", "-O3", "-fopenmp", "-o", str(BIN), str(SRC), "-lgsl", "-lgslcblas"], check=True)
    return BIN


def params_for(Nc, d=m.D_DEFAULT, r_bp=m.R_BP_DEFAULT):
    Nc = float(Nc); M_actual = 0.2 * Nc
    M_sim = max(1000, int(math.ceil(M_actual * m.S0 / 0.03)))
    mu_sim = M_actual * m.MU / M_sim
    u_sim = M_actual * m.U / M_sim
    r_eff = m.r_effective(d, r_bp)
    r_sim = M_actual * r_eff / M_sim
    Tgen = max(300000.0, 5000.0 / (M_actual * m.MU), 30.0 / mu_sim)
    return dict(Nc=Nc, M_actual=M_actual, M_sim=M_sim, mu_sim=mu_sim, u_sim=u_sim,
                delta=m.DELTA, r_eff=r_eff, r_sim=r_sim, Tgen=Tgen, d=d, r_bp=r_bp)


def run_job(args):
    binp, Nc, scenario, R, d, r_bp, seed, threads = args
    p = params_for(Nc, d, r_bp)
    kmax, proj, delta, _ = SC_FLAGS[scenario]
    if scenario == "neutral":
        delta_run = 0.0
    else:
        delta_run = float(delta)
    env = os.environ.copy(); env["OMP_NUM_THREADS"] = str(int(threads))
    cmd = [str(binp), str(kmax), str(proj), str(p["M_sim"]), repr(p["mu_sim"]), repr(p["u_sim"]),
           repr(delta_run), repr(p["r_sim"]), str(R), repr(p["Tgen"]), str(seed), "0.2", "1"]
    out = subprocess.check_output(cmd, env=env, text=True).strip().split()
    vals = [float(x) for x in out]
    assert len(vals) == len(COLS), (len(vals), len(COLS), out)
    row = dict(scenario=scenario, Nc=p["Nc"], M_actual=p["M_actual"], M_sim=p["M_sim"],
               mu_sim=p["mu_sim"], u_sim=p["u_sim"], delta=delta_run, r_eff=p["r_eff"],
               r_sim=p["r_sim"], Tgen=p["Tgen"], d_bp=d, r_bp=r_bp, replicates=R)
    row.update(dict(zip(COLS, vals)))
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=128)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--n-grid", type=int, default=37)
    ap.add_argument("--out", default="stage4_simulation_predictions.tsv")
    ap.add_argument("--d", type=float, default=m.D_DEFAULT)
    ap.add_argument("--r-bp", type=float, default=m.R_BP_DEFAULT)
    args = ap.parse_args()
    binp = ensure_bin()
    Ncs = np.logspace(4, 13, args.n_grid)
    jobs = []
    for i, Nc in enumerate(Ncs):
        for j, sc in enumerate(SCENARIOS):
            seed = splitmix64(1000003 * (1000 * i + j + 1) + 17)
            jobs.append((binp, float(Nc), sc, args.replicates, args.d, args.r_bp, seed, args.threads))
    rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_job, j) for j in jobs]
        for f in as_completed(futs): rows.append(f.result())
    df = pd.DataFrame(rows).sort_values(["Nc", "scenario"])
    df.to_csv(OUT / args.out, sep="\t", index=False, float_format="%.12g")
    print("wrote", OUT / args.out, "rows", len(df), "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
