#!/usr/bin/env python3
"""Stage 4 convergence, duration and recombination sensitivity runs."""
from __future__ import annotations
import argparse, math, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m
from simulate import ensure_bin, params_for, params_for_scenario, SCENARIOS, SC_FLAGS, COLS, splitmix64

OUT = Path(__file__).resolve().parent


def run_one(Nc, scenario, R, Tgen, M_sim, mu_sim, u_sim, r_sim, seed, threads, d=m.D_DEFAULT,
            r_bp=m.R_BP_DEFAULT, weights=None):
    kmax, proj, delta, _, _ = SC_FLAGS[scenario]
    if scenario in ("neutral", "neutral_linkage_off"): delta = 0.0
    if weights is None: weights = m.coverage_weights(d, kmax)
    w0, wL, wR, wB = weights
    env = os.environ.copy(); env["OMP_NUM_THREADS"] = str(int(threads))
    cmd = [str(ensure_bin()), str(kmax), str(proj), str(int(M_sim)), repr(mu_sim), repr(u_sim),
           repr(delta), repr(r_sim), str(R), repr(Tgen), str(seed), "0.2", "1", "0",
           repr(w0), repr(wL), repr(wR), repr(wB)]
    out = subprocess.check_output(cmd, env=env, text=True).strip().split()
    vals = [float(x) for x in out]
    return dict(zip(COLS, vals))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=64)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    ensure_bin()
    prod = pd.read_csv(OUT / "stage4_simulation_predictions.tsv", sep="\t")
    # ---------------- half-rate convergence ----------------
    Ncs_conv = [1e4, 1e6, 1e8, 1e10, 1e13]
    scenarios = list(SCENARIOS)
    jobs = []
    tag = 0
    for Nc in Ncs_conv:
        for sc in scenarios:
            p = params_for_scenario(Nc, sc)
            M2 = max(2000, int(round(2 * p["M_sim"])))
            seed = splitmix64(8000001 + 7919 * tag); tag += 1
            jobs.append(dict(kind="conv", Nc=Nc, scenario=sc, M_sim=M2, mu=p["mu_sim"] * p["M_sim"] / M2,
                             u=p["u_sim"] * p["M_sim"] / M2, r=p["r_sim"] * p["M_sim"] / M2,
                             Tgen=p["Tgen"] * M2 / p["M_sim"], seed=seed, d=p["d"], r_bp=p["r_bp"],
                             weights=p["coverage_weights"]))
    # ---------------- duration validation ----------------
    duration_scenarios = ["unlinked_biased", "single_neighbor", "multi_site", "phase_independent", "linkage_off"]
    for sc in duration_scenarios:
        p = params_for_scenario(1e9, sc)
        for mult in (1.0, 2.0):
            seed = splitmix64(9000001 + 7919 * tag); tag += 1
            jobs.append(dict(kind="duration", Nc=1e9, scenario=sc, M_sim=p["M_sim"], mu=p["mu_sim"],
                             u=p["u_sim"], r=p["r_sim"], Tgen=p["Tgen"] * mult, seed=seed,
                             d=p["d"], r_bp=p["r_bp"], duration=mult,
                             weights=p["coverage_weights"]))
    # ---------------- recombination sensitivity ----------------
    for d in [1.0, 20.0, 2000.0]:
        for sc in ["multi_site", "phase_independent"]:
            p = params_for_scenario(1e9, sc, d=d)
            seed = splitmix64(11000001 + 7919 * tag); tag += 1
            jobs.append(dict(kind="recomb", Nc=1e9, scenario=sc, M_sim=p["M_sim"], mu=p["mu_sim"],
                             u=p["u_sim"], r=p["r_sim"], r_phys=p["r_phys"], r_sim=p["r_sim"],
                             Tgen=p["Tgen"], seed=seed, d=d, r_bp=p["r_bp"],
                             weights=p["coverage_weights"]))

    def do(j):
        res = run_one(j["Nc"], j["scenario"], args.replicates, j["Tgen"], j["M_sim"], j["mu"], j["u"], j["r"],
                      j["seed"], args.threads, j["d"], j["r_bp"], j.get("weights"))
        row = dict(j, **res)
        row["d_bp"] = j["d"]
        return row
    rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(do, j) for j in jobs]
        for f in as_completed(futs): rows.append(f.result())
    df = pd.DataFrame(rows)

    # summarize convergence vs production R128
    crows = []
    for Nc in Ncs_conv:
        for sc in scenarios:
            rr = df[(df.kind == "conv") & np.isclose(df.Nc, Nc) & (df.scenario == sc)].iloc[0]
            pr = prod[(prod.scenario == sc) & np.isclose(prod.Nc, Nc)].iloc[0]
            diff = float(rr.mean_total - pr.mean_total)
            se = math.sqrt(float(rr.se_total) ** 2 + float(pr.se_total) ** 2)
            crows.append(dict(Nc=Nc, scenario=sc, conv_M_sim=int(rr.M_sim), conv_Tgen=float(rr.Tgen),
                              conv_mean_total=float(rr.mean_total), se_conv_total=float(rr.se_total),
                              prod_mean_total=float(pr.mean_total), se_prod_total=float(pr.se_total),
                              diff_conv_minus_prod=diff, se_diff=se, z_diff=diff / se if se > 0 else np.nan,
                              conv_mean_H=float(rr.mean_H), conv_mean_Q=float(rr.mean_Q),
                              se_conv_H=float(rr.se_H), se_conv_Q=float(rr.se_Q)))
    conv_df = pd.DataFrame(crows)
    # suppression comparisons for linked scenarios relative to matched unlinked
    sup_rows = []
    for Nc in Ncs_conv:
        cu = df[(df.kind == "conv") & np.isclose(df.Nc, Nc) & (df.scenario == "unlinked_biased")].iloc[0]
        pu = prod[(prod.scenario == "unlinked_biased") & np.isclose(prod.Nc, Nc)].iloc[0]
        for sc in ["single_neighbor", "multi_site", "phase_independent", "linkage_off"]:
            cl = df[(df.kind == "conv") & np.isclose(df.Nc, Nc) & (df.scenario == sc)].iloc[0]
            pl = prod[(prod.scenario == sc) & np.isclose(prod.Nc, Nc)].iloc[0]
            def sup_ratio(L, U):
                if U <= 0: return np.nan, np.nan
                ratio = float(L / U); se = ratio * math.sqrt((float(L) / L) ** 0 + 0)
                return 1 - ratio, se
            rc = float(cl.mean_total / cu.mean_total); se_c = rc * math.sqrt((cl.se_total / cl.mean_total) ** 2 + (cu.se_total / cu.mean_total) ** 2)
            rp = float(pl.mean_total / pu.mean_total); se_p = rp * math.sqrt((pl.se_total / pl.mean_total) ** 2 + (pu.se_total / pu.mean_total) ** 2)
            diff = (1 - rc) - (1 - rp); se_d = math.sqrt(se_c ** 2 + se_p ** 2)
            sup_rows.append(dict(Nc=Nc, scenario=sc, conv_suppression=float(1 - rc), se_conv_suppression=float(se_c),
                                 prod_suppression=float(1 - rp), se_prod_suppression=float(se_p),
                                 diff_suppression_conv_minus_prod=diff,
                                 z_diff_suppression=diff / se_d if se_d > 0 else np.nan))
    sdf = pd.DataFrame(sup_rows)
    conv_df = conv_df.merge(sdf, on=["Nc", "scenario"], how="left")
    conv_df.to_csv(OUT / "stage4_simulation_convergence.tsv", sep="\t", index=False, float_format="%.12g")

    # duration summary
    drows = []
    for sc in duration_scenarios:
        base = df[(df.kind == "duration") & (df.scenario == sc) & np.isclose(df.duration, 1.0)].iloc[0]
        lng = df[(df.kind == "duration") & (df.scenario == sc) & np.isclose(df.duration, 2.0)].iloc[0]
        diff = float(lng.mean_total - base.mean_total)
        se = math.sqrt(float(lng.se_total) ** 2 + float(base.se_total) ** 2)
        drows.append(dict(scenario=sc, Nc=1e9, Tgen_base=float(base.Tgen), Tgen_long=float(lng.Tgen),
                          total_short=float(base.mean_total), se_short=float(base.se_total),
                          total_long=float(lng.mean_total), se_long=float(lng.se_total),
                          diff_long_minus_short=diff, se_diff=se, z_diff=diff / se if se > 0 else np.nan,
                          rel_change=diff / float(base.mean_total)))
    pd.DataFrame(drows).to_csv(OUT / "stage4_duration_validation.tsv", sep="\t", index=False, float_format="%.12g")

    # recombination summary
    rrows = []
    exu = m.stage2_baseline("direct", 1e9)[0]["pi_total"]
    for _, rr in df[df.kind == "recomb"].sort_values(["d_bp", "scenario"]).iterrows():
        sup = 1.0 - float(rr.mean_total) / exu
        rphys = m.r_physical(float(rr.d_bp), float(rr.r_bp))
        rrows.append(dict(scenario=rr.scenario, Nc=1e9, d_bp=float(rr.d_bp), r_phys=float(rphys),
                          r_sim=float(rr.r_sim), mean_total=float(rr.mean_total), se_total=float(rr.se_total),
                          mean_H=float(rr.mean_H), mean_Q=float(rr.mean_Q),
                          mean_mismatch_all_sites=float(rr.mean_mismatch),
                          mean_mismatch_covered=float(rr.mean_mismatch_covered),
                          mean_absD=float(rr.mean_absD),
                          mean_D2=float(rr.mean_D2),
                          mean_absD_covered=float(rr.mean_absD_covered),
                          mean_D2_covered=float(rr.mean_D2_covered),
                          mean_phase_corr=float(rr.mean_phase_corr),
                          suppression_vs_exact_unlinked=sup, se_suppression=float(rr.se_total / exu),
                          exact_unlinked_total=float(exu)))
    pd.DataFrame(rrows).to_csv(OUT / "stage4_recombination_sensitivity.tsv", sep="\t", index=False, float_format="%.12g")
    print("done", len(df), "jobs", "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
