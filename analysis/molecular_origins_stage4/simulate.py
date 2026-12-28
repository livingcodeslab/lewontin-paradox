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
SCENARIOS = ["neutral", "neutral_linkage_off", "unlinked_biased", "single_neighbor",
             "multi_site", "phase_independent", "linkage_off"]
# (kmax, phase_project, delta, u, r_fixed_or_None)
# neutral/unlinked/single/multi/phase use the physical recombination r_phys(d);
# explicit coverage masks encode tract uncoupling/partial copying, avoiding
# double counting of the tract uncoupling term. linkage_off and
# neutral_linkage_off use maximal per-generation r_sim=0.5 in the compressed-M
# chain, no post-sampling projection, and are not claimed conservative actual-M.
SC_FLAGS = {
    "neutral": (2, 0, 0.0, m.U, None),
    "neutral_linkage_off": (2, 0, 0.0, m.U, 0.5),
    "unlinked_biased": (0, 0, m.DELTA, m.U, None),
    "single_neighbor": (1, 0, m.DELTA, m.U, None),
    "multi_site": (2, 0, m.DELTA, m.U, None),
    "phase_independent": (2, 1, m.DELTA, m.U, None),
    "linkage_off": (2, 0, m.DELTA, m.U, 0.5),
}
COLS = ["mean_total", "mean_H", "mean_Q", "mean_mismatch", "mean_absD", "mean_D2",
        "mean_phase_cov", "mean_phase_corr", "mean_neighbor_corr", "mean_qn", "mean_pS",
        "mean_phase_cov2", "mean_phase_corr2", "mean_mismatch_covered",
        "se_total", "se_H", "se_Q", "se_mismatch", "se_absD", "se_D2",
        "se_phase_cov", "se_phase_corr", "se_neighbor_corr", "se_qn", "se_pS",
        "se_phase_cov2", "se_phase_corr2", "se_mismatch_covered",
        "mean_absD_covered", "mean_D2_covered", "se_absD_covered", "se_D2_covered"]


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
    r_phys = m.r_physical(d, r_bp)
    r_sim = M_actual * r_phys / M_sim
    Tgen = max(300000.0, 5000.0 / (M_actual * m.MU), 30.0 / mu_sim)
    return dict(Nc=Nc, M_actual=M_actual, M_sim=M_sim, mu_sim=mu_sim, u_sim=u_sim,
                delta=m.DELTA, r_phys=r_phys, r_sim=r_sim, Tgen=Tgen, d=d, r_bp=r_bp)


def params_for_scenario(Nc, scenario, d=m.D_DEFAULT, r_bp=m.R_BP_DEFAULT):
    """Parameter set for a scenario; linkage_off uses a fixed max-recomb r=0.5."""
    p = params_for(Nc, d, r_bp)
    kmax, proj, delta, u, r_fixed = SC_FLAGS[scenario]
    if r_fixed is None:
        p["r_mode"] = "physical_recomb_plus_explicit_coverage"
    else:
        p["r_phys"] = float(r_fixed)
        p["r_sim"] = float(r_fixed)
        p["r_mode"] = "max_physical_0.5_compressed_M"
    p["coverage_weights"] = m.coverage_weights(d, kmax)
    return p


def run_job(args):
    binp, Nc, scenario, R, d, r_bp, seed, threads = args
    p = params_for_scenario(Nc, scenario, d, r_bp)
    kmax, proj, delta, _, _ = SC_FLAGS[scenario]
    if scenario in ("neutral", "neutral_linkage_off"):
        delta_run = 0.0
    else:
        delta_run = float(delta)
    env = os.environ.copy(); env["OMP_NUM_THREADS"] = str(int(threads))
    w0, wL, wR, wB = p["coverage_weights"]
    cmd = [str(binp), str(kmax), str(proj), str(p["M_sim"]), repr(p["mu_sim"]), repr(p["u_sim"]),
           repr(delta_run), repr(p["r_sim"]), str(R), repr(p["Tgen"]), str(seed), "0.2", "1", "1",
           repr(w0), repr(wL), repr(wR), repr(wB)]
    out = subprocess.check_output(cmd, env=env, text=True).strip().splitlines()
    vals = [float(x) for x in out[0].split()]
    assert len(vals) == len(COLS), (len(vals), len(COLS), out[0])
    row = dict(scenario=scenario, Nc=p["Nc"], M_actual=p["M_actual"], M_sim=p["M_sim"],
               mu_sim=p["mu_sim"], u_sim=p["u_sim"], delta=delta_run, r_phys=p["r_phys"],
               r_sim=p["r_sim"], r_mode=p["r_mode"], Tgen=p["Tgen"], d_bp=d, r_bp=r_bp,
               w0=w0, wL=wL, wR=wR, wB=wB, replicates=R)
    row.update(dict(zip(COLS, vals)))
    raw = []
    for line in out[1:]:
        toks = line.split()
        if not toks or toks[0] != "RAW": continue
        assert len(toks) == 5, toks
        raw.append(dict(scenario=scenario, Nc=p["Nc"], replicate=int(toks[1]),
                        mean_total=float(toks[2]), mean_H=float(toks[3]), mean_Q=float(toks[4])))
    assert len(raw) == R, (scenario, Nc, len(raw), R)
    return row, raw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=128)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--n-grid", type=int, default=37)
    ap.add_argument("--out", default="stage4_simulation_predictions.tsv")
    ap.add_argument("--raw-out", default="stage4_simulation_replicates.tsv")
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
    rows = []; raw_rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_job, j) for j in jobs]
        for f in as_completed(futs):
            row, raw = f.result(); rows.append(row); raw_rows.extend(raw)
    df = pd.DataFrame(rows).sort_values(["Nc", "scenario"])
    df.to_csv(OUT / args.out, sep="\t", index=False, float_format="%.12g")
    rdf = pd.DataFrame(raw_rows).sort_values(["Nc", "scenario", "replicate"])
    rdf.to_csv(OUT / args.raw_out, sep="\t", index=False, float_format="%.12g")
    print("wrote", OUT / args.out, "rows", len(df), "raw", len(rdf), "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
