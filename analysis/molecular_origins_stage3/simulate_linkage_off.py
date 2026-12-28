#!/usr/bin/env python3
"""Conservative finite-M physical r=0.5 linkage-off control across the calibrated grid.

At each Nc and bias kind, run the eight-haplotype simulator at the production
rescaled M_sim, mu_sim, s_sim and Tgen with the maximum physical per-generation
recombination probability r_sim=0.5 (rather than the calibrated tiny r_eff),
and compare total diversity with the matched four-base unlinked simulation.
Because M_sim <= M_actual, this chain has at least as much drift as the actual-M
physical r=0.5 eight-haplotype chain and thus gives a conservative empirical
measure of finite-M sampling-LD discrepancy from the four-base idealization.
"""
from __future__ import annotations
import argparse, math, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
from simulate import ensure_bin, params_for
from simulate_extras import run_one

OUT = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=64)
    ap.add_argument("--workers", type=int, default=160)
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()
    ensure_bin()
    prod = pd.read_csv(OUT / "stage3_simulation_predictions.tsv", sep="\t")
    Ncs = np.logspace(4, 13, 37)
    jobs = []
    for i, Nc in enumerate(Ncs):
        p = params_for(float(Nc))
        for j, kind in enumerate(("direct", "saturating")):
            s_sim = p["M_actual"] * p["s_" + ("direct" if kind == "direct" else "sat")] / p["M_sim"]
            seed = 7000001 * (1000 * i + 10 * (j + 1) + 1) + 29
            jobs.append((float(Nc), kind, p, s_sim, seed))

    def do(job):
        Nc, kind, p, s_sim, seed = job
        res = run_one(8, int(p["M_sim"]), float(p["mu_sim"]), float(s_sim), 0.5,
                      args.replicates, float(p["Tgen"]), seed, threads=args.threads)
        return dict(Nc=Nc, bias_kind=kind, M_actual=p["M_actual"], M_sim=int(p["M_sim"]),
                    mu_sim=p["mu_sim"], s_sim=s_sim, r_sim=0.5, Tgen=p["Tgen"],
                    replicates=args.replicates, mean_total=res["mean_total"],
                    mean_ch=res["mean_H"], mean_co=res["mean_Q"],
                    se_total=res["se_total"], se_ch=res["se_H"], se_co=res["se_Q"])

    rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(do, j) for j in jobs]
        for f in as_completed(futs): rows.append(f.result())
    df = pd.DataFrame(rows)
    out = []
    for _, r in df.iterrows():
        u = prod[(prod.scenario == "unlinked_" + r.bias_kind) & np.isclose(prod.Nc, r.Nc)].iloc[0]
        diff = float(r.mean_total - u.mean_total)
        se_diff = math.sqrt(float(r.se_total) ** 2 + float(u.se_total) ** 2)
        out.append(dict(Nc=float(r.Nc), bias_kind=r.bias_kind, M_actual=float(r.M_actual),
                        M_sim=int(r.M_sim), mu_sim=float(r.mu_sim), s_sim=float(r.s_sim),
                        r_sim=0.5, Tgen=float(r.Tgen), replicates=int(r.replicates),
                        eight_total=float(r.mean_total), se_eight_total=float(r.se_total),
                        fourbase_total=float(u.mean_total), se_fourbase_total=float(u.se_total),
                        diff_8hap_r05_minus_4base=diff, se_diff=se_diff,
                        relative_diff=diff / float(u.mean_total),
                        abs_relative_diff=abs(diff) / float(u.mean_total),
                        z_diff=diff / se_diff if se_diff > 0 else np.nan))
    res = pd.DataFrame(out).sort_values(["bias_kind", "Nc"]).reset_index(drop=True)
    res.to_csv(OUT / "stage3_simulation_linkage_off_grid.tsv", sep="\t", index=False, float_format="%.12g")
    print("wrote", len(res), "rows; max abs relative diff", float(res.abs_relative_diff.max()), "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
