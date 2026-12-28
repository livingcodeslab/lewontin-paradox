#!/usr/bin/env python3
"""Boundary-spot validation, half-rate convergence and duration checks for Stage 5."""
from __future__ import annotations
import math, os, subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m
import simulate as s

OUT = Path(__file__).resolve().parent


def boundary_spot():
    ncs = [3.16227766017e7, 5.62341325192e7, 1.0e8]
    sc = {}
    for g in [0.0128, 0.0130, 0.0132, 0.0134, 0.0135, 0.0140]:
        sc[f"a0_g{g:.4f}"] = (0.0, g, m.DELTA)
    for g in [0.012, 0.013, 0.0135]:
        sc[f"a05_g{g:.4f}"] = (0.5, g, m.DELTA)
    df, raw = s.run_scenarios(sc, ncs, replicates=512, workers=24, threads=8,
                              out_prefix="stage5_boundary", seed_base=1701)
    return df, raw


def run_custom_scenario(Nc, alpha, gamma, delta, M_sim, mu_sim, u_sim, Tgen, R, seed, threads=8):
    binp = s.ensure_bin()
    env = os.environ.copy(); env["OMP_NUM_THREADS"] = str(int(threads))
    cmd = [str(binp), str(int(M_sim)), repr(mu_sim), repr(u_sim), repr(delta),
           repr(alpha), repr(gamma), str(int(R)), repr(Tgen), str(seed), "0.2", "1"]
    out = subprocess.check_output(cmd, env=env, text=True).strip().splitlines()
    vals = [float(x) for x in out[0].split()]
    assert len(vals) == len(s.COLS) + 1
    assert int(round(vals[-1])) == R
    vals = vals[:-1]
    raw = []
    for line in out[1:]:
        toks = line.split()
        if toks and toks[0] == "RAW":
            raw.append((float(toks[2]), float(toks[3]), float(toks[4])))
    assert len(raw) == R
    row = dict(zip(s.COLS, vals))
    row.update(dict(Nc=Nc, alpha=alpha, gamma=gamma, delta=delta,
                    M_sim=M_sim, mu_sim=mu_sim, u_sim=u_sim, Tgen=Tgen, R=R,
                    raw=raw))
    return row


def convergence_checks():
    Nc = 1.0e9
    pairs = []
    for name, alpha, gamma in (("dual_ref", m.DELTA, m.DELTA),
                               ("gamma014", 0.0, 0.014)):
        p = s.params_for(Nc, alpha, gamma, m.DELTA)
        # exactly double M_sim, halve rates, double Tgen
        M_sim2 = 2 * int(p["M_sim"])
        mu2 = p["mu_sim"] * 0.5
        u2 = p["u_sim"] * 0.5
        T2 = p["Tgen"] * 2.0
        seed1 = s.splitmix64(7001 + (1 if name == "dual_ref" else 2))
        seed2 = s.splitmix64(8001 + (1 if name == "dual_ref" else 2))
        r1 = run_custom_scenario(Nc, alpha, gamma, m.DELTA, p["M_sim"], p["mu_sim"],
                                 p["u_sim"], p["Tgen"], 512, seed1)
        r2 = run_custom_scenario(Nc, alpha, gamma, m.DELTA, M_sim2, mu2, u2,
                                 T2, 512, seed2)
        for r, mode in ((r1, "normal"), (r2, "half_rate")):
            r["scenario"] = name; r["mode"] = mode
            r["se_total"] = float(np.std([x[0] for x in r["raw"]], ddof=1) / math.sqrt(r["R"]))
            del r["raw"]
        se = math.sqrt(r1["se_total"] ** 2 + r2["se_total"] ** 2)
        diff = r1["mean_total"] - r2["mean_total"]
        r1["diff_half_minus_normal"] = float(r2["mean_total"] - r1["mean_total"])
        r1["z_diff"] = float((r2["mean_total"] - r1["mean_total"]) / se) if se > 0 else np.nan
        r1["rel_diff"] = float((r2["mean_total"] - r1["mean_total"]) / r1["mean_total"])
        pairs += [r1, r2]
    df = pd.DataFrame(pairs)
    df.to_csv(OUT / "stage5_convergence.tsv", sep="\t", index=False, float_format="%.12g")
    # duration check (double Tgen for dual_ref)
    p = s.params_for(Nc, m.DELTA, m.DELTA, m.DELTA)
    row1 = run_custom_scenario(Nc, m.DELTA, m.DELTA, m.DELTA, p["M_sim"], p["mu_sim"],
                               p["u_sim"], p["Tgen"], 512, s.splitmix64(9001))
    row2 = run_custom_scenario(Nc, m.DELTA, m.DELTA, m.DELTA, p["M_sim"], p["mu_sim"],
                               p["u_sim"], 2.0 * p["Tgen"], 512, s.splitmix64(9002))
    rows = []
    for r, mode in ((row1, "normal"), (row2, "double_duration")):
        r["scenario"] = "dual_ref_duration"; r["mode"] = mode
        r["se_total"] = float(np.std([x[0] for x in r["raw"]], ddof=1) / math.sqrt(r["R"]))
        del r["raw"]; rows.append(r)
    se = math.sqrt(rows[0]["se_total"] ** 2 + rows[1]["se_total"] ** 2)
    rows[0]["diff_double_minus_normal"] = float(rows[1]["mean_total"] - rows[0]["mean_total"])
    rows[0]["z_diff"] = float((rows[1]["mean_total"] - rows[0]["mean_total"]) / se) if se > 0 else np.nan
    rows[0]["rel_diff"] = float((rows[1]["mean_total"] - rows[0]["mean_total"]) / rows[0]["mean_total"])
    pd.DataFrame(rows).to_csv(OUT / "stage5_duration_validation.tsv", sep="\t", index=False, float_format="%.12g")


if __name__ == "__main__":
    boundary_spot()
    convergence_checks()
