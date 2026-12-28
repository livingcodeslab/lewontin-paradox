#!/usr/bin/env python3
"""Initialization/duration convergence checks for the sensitivity simulations.

For selected sensitivity settings (including the previously unconverged
s_scale=10, Nc=1.778e9 case), run independent-short and doubled-duration
unlinked/linked simulations with the production rescaled parameters and
independent deterministic streams, and quantify suppression changes.
"""
from __future__ import annotations
import argparse, math, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
from simulate import ensure_bin, splitmix64
from simulate_extras import params, run_one

OUT = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=64)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--threads", type=int, default=16)
    args = ap.parse_args()
    ensure_bin()
    settings = [
        (1.77827941004e9, 10.0, "direct"),
        (1.0e9, 10.0, "direct"),
        (1.0e9, 0.01, "direct"),
    ]
    jobs = []
    job_id = 0
    for (Nc, sc, kind) in settings:
        p = params(kind, Nc, s_scale=sc)
        for model, mode in (("unlinked", 4), ("linked", 8)):
            for dur, mult in (("short", 1.0), ("long", 2.0)):
                seed = splitmix64(9000001 + 7919 * job_id)
                job_id += 1
                jobs.append(dict(Nc=Nc, s_scale=sc, bias_kind=kind, model=model, mode=mode,
                                 duration=dur, mult=mult, Tgen=p["Tgen"] * mult, seed=seed,
                                 p=p))

    def do(j):
        p = j["p"]
        s_run = float(p["s_sim"]) if j["mode"] == 8 else float(p["s_sim"])
        # unlinked matched control uses the same kind selection marginal
        r_run = float(p["r_sim"]) if j["mode"] == 8 else 0.0
        # s_sim is kind marginal selection in either mode
        res = run_one(j["mode"], int(p["M_sim"]), float(p["mu_sim"]), s_run, r_run,
                      args.replicates, float(j["Tgen"]), j["seed"], threads=args.threads)
        return dict(Nc=j["Nc"], s_scale=j["s_scale"], bias_kind=j["bias_kind"],
                    model=j["model"], mode=j["mode"], duration=j["duration"],
                    duration_multiplier=j["mult"], Tgen=j["Tgen"],
                    Tgen_base=p["Tgen"], M_sim=int(p["M_sim"]), mu_sim=p["mu_sim"],
                    s_sim=s_run, r_sim=r_run, replicates=args.replicates, seed=j["seed"],
                    **res)

    rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(do, j) for j in jobs]
        for f in as_completed(futs): rows.append(f.result())
    df = pd.DataFrame(rows)
    out = []
    for (Nc, sc, kind) in settings:
        sub = df[(np.isclose(df.Nc, Nc)) & (np.isclose(df.s_scale, sc)) & (df.bias_kind == kind)]
        def get(model, dur):
            return sub[(sub.model == model) & (sub.duration == dur)].iloc[0]
        us, ul = get("unlinked", "short"), get("unlinked", "long")
        ls, ll = get("linked", "short"), get("linked", "long")
        def sup(L, U):
            ratio = float(L.mean_total / U.mean_total)
            se = ratio * math.sqrt((L.se_total / L.mean_total) ** 2 + (U.se_total / U.mean_total) ** 2)
            return 1.0 - ratio, se
        ss, sse = sup(ls, us); sl, sle = sup(ll, ul)
        diff = sl - ss
        sed = math.sqrt(sse ** 2 + sle ** 2)
        out.append(dict(Nc=Nc, s_scale=sc, bias_kind=kind, Tgen_base=float(us.Tgen_base),
                        Tgen_short=float(us.Tgen), Tgen_long=float(ul.Tgen),
                        unlinked_short=float(us.mean_total), se_unlinked_short=float(us.se_total),
                        unlinked_long=float(ul.mean_total), se_unlinked_long=float(ul.se_total),
                        linked_short=float(ls.mean_total), se_linked_short=float(ls.se_total),
                        linked_long=float(ll.mean_total), se_linked_long=float(ll.se_total),
                        suppression_short=float(ss), se_suppression_short=float(sse),
                        suppression_long=float(sl), se_suppression_long=float(sle),
                        diff_long_minus_short=float(diff), se_diff=float(sed),
                        z_diff=float(diff / sed) if sed > 0 else np.nan,
                        unlinked_rel_change_long_minus_short=(ul.mean_total-us.mean_total)/us.mean_total,
                        linked_rel_change_long_minus_short=(ll.mean_total-ls.mean_total)/ls.mean_total,
                        M_sim=int(us.M_sim), mu_sim=float(us.mu_sim), s_sim=float(us.s_sim),
                        r_sim=float(us.r_sim), replicates=int(args.replicates)))
    res = pd.DataFrame(out)
    res.to_csv(OUT / "stage3_sensitivity_duration_validation.tsv", sep="\t", index=False, float_format="%.12g")
    print("wrote", len(res), "settings; max |z_diff|", float(res.z_diff.abs().max()), "seconds", round(time.time()-t0,1))


if __name__ == "__main__":
    main()
