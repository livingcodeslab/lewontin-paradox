#!/usr/bin/env python3
"""Rescaled Wright-Fisher simulation driver for Stage 5 focal four-state model."""
from __future__ import annotations
import argparse, math, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m

OUT = Path(__file__).resolve().parent
SRC = OUT / "wf_mc5.cpp"; BIN = OUT / "wf_mc5_bin"
COLS = ["mean_total", "mean_H", "mean_Q", "mean_QW", "mean_QS", "mean_p",
        "se_total", "se_H", "se_Q", "se_QW", "se_QS", "se_p"]
PRIMARY_SCENARIOS = {
    "neutral": (0.0, 0.0, 0.0),
    "ws_only": (0.0, 0.0, m.DELTA),
    "single_W": (m.DELTA, 0.0, m.DELTA),
    "single_S": (0.0, m.DELTA, m.DELTA),
    "dual": (m.DELTA, m.DELTA, m.DELTA),
    "dual_negative": (-m.DELTA, -m.DELTA, m.DELTA),
}


def splitmix64(x):
    x = (int(x) + 0x9e3779b97f4a7c15) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & 0xFFFFFFFFFFFFFFFF
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & 0xFFFFFFFFFFFFFFFF
    return (x ^ (x >> 31)) & 0xFFFFFFFFFFFFFFFF


def ensure_bin():
    if not BIN.exists() or BIN.stat().st_mtime < SRC.stat().st_mtime:
        subprocess.run(["g++", "-O3", "-fopenmp", "-o", str(BIN), str(SRC),
                        "-lgsl", "-lgslcblas"], check=True)
    return BIN


def params_for(Nc, alpha=0.0, gamma=0.0, delta=m.DELTA):
    Nc = float(Nc); alpha = float(alpha); gamma = float(gamma); delta = float(delta)
    M_actual = 0.2 * Nc
    # matched scaling baseline uses at least DELTA so controls share M_sim where |bias|<=DELTA
    bmax_scale = max(m.DELTA, abs(alpha), abs(gamma), abs(delta))
    M_sim = max(1000, int(math.ceil(M_actual * 2.0 * m.U * bmax_scale / 0.03)))
    mu_sim = M_actual * m.MU / M_sim
    u_sim = M_actual * m.U / M_sim
    Tgen = max(300000.0, 5000.0 / (M_actual * m.MU), 30.0 / mu_sim)
    return dict(Nc=Nc, alpha=alpha, gamma=gamma, delta=delta,
                M_actual=M_actual, M_sim=M_sim, mu_sim=mu_sim, u_sim=u_sim,
                Tgen=Tgen, bmax_scale=bmax_scale)


def run_job(args):
    binp, Nc, name, alpha, gamma, delta, R, seed, threads = args
    p = params_for(Nc, alpha, gamma, delta)
    env = os.environ.copy(); env["OMP_NUM_THREADS"] = str(int(threads))
    cmd = [str(binp), str(p["M_sim"]), repr(p["mu_sim"]), repr(p["u_sim"]),
           repr(delta), repr(alpha), repr(gamma), str(R), repr(p["Tgen"]),
           str(seed), "0.2", "1"]
    out = subprocess.check_output(cmd, env=env, text=True).strip().splitlines()
    vals = [float(x) for x in out[0].split()]
    assert len(vals) == len(COLS) + 1, (len(vals), len(COLS), out[0])
    assert int(round(vals[-1])) == R, (vals[-1], R)
    vals = vals[:-1]
    row = dict(scenario=name, **p, replicates=R)
    row.update(dict(zip(COLS, vals)))
    raw = []
    for line in out[1:]:
        toks = line.split()
        if not toks or toks[0] != "RAW": continue
        raw.append(dict(scenario=name, Nc=p["Nc"], alpha=alpha, gamma=gamma,
                        delta=delta, replicate=int(toks[1]),
                        mean_total=float(toks[2]), mean_H=float(toks[3]),
                        mean_Q=float(toks[4]), mean_QW=float(toks[5]),
                        mean_QS=float(toks[6]), mean_p=float(toks[7])))
    assert len(raw) == R, (name, Nc, len(raw), R)
    return row, raw


def run_scenarios(scenarios, Ncs, replicates, workers, threads, out_prefix, seed_base=17):
    """scenarios: dict name -> (alpha,gamma,delta) or iterable rows."""
    binp = ensure_bin()
    Ncs = [float(x) for x in Ncs]
    jobs = []
    for i, Nc in enumerate(Ncs):
        for j, (name, (alpha, gamma, delta)) in enumerate(scenarios.items()):
            seed = splitmix64(seed_base + 1000003 * (1000 * i + j + 1))
            jobs.append((binp, Nc, name, float(alpha), float(gamma), float(delta),
                         int(replicates), seed, int(threads)))
    rows = []; raw_rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=int(workers)) as ex:
        futs = [ex.submit(run_job, j) for j in jobs]
        for f in as_completed(futs):
            row, raw = f.result(); rows.append(row); raw_rows.extend(raw)
    df = pd.DataFrame(rows).sort_values(["Nc", "scenario"])
    rdf = pd.DataFrame(raw_rows).sort_values(["Nc", "scenario", "replicate"])
    df.to_csv(OUT / (out_prefix + "_predictions.tsv"), sep="\t", index=False, float_format="%.12g")
    rdf.to_csv(OUT / (out_prefix + "_replicates.tsv"), sep="\t", index=False, float_format="%.12g")
    print("wrote", out_prefix, "rows", len(df), "raw", len(rdf), "seconds", round(time.time() - t0, 1))
    return df, rdf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=128)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--n-grid", type=int, default=37)
    ap.add_argument("--out-prefix", default="stage5_primary")
    args = ap.parse_args()
    Ncs = np.logspace(4, 13, args.n_grid)
    run_scenarios(PRIMARY_SCENARIOS, Ncs, args.replicates, args.workers, args.threads,
                  args.out_prefix)


if __name__ == "__main__":
    main()
