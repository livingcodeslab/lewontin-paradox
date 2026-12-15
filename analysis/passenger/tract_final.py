#!/usr/bin/env python3
"""Reproducible three-site tract-model experiments (fixture scaling, low-nu
extrapolation, empirical fixed-spacing configurations, matched scaled-rate
with recombination). Fixed seeds; writes results/vgp500/v1/tract_final.tsv."""
import numpy as np, csv, math
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tract_scaling import simulate
from passenger_reference import INTERVALS

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/vgp500/v1/tract_final.tsv"

F = np.array([0.99475, 0.00525]); ML = np.array([16.9, 724.7])
def Kval(d):
    return float(np.sum(F * ML * (1 - 1 / ML) ** d) / np.sum(F * ML))

def mask_law(a, b, u):
    A, B, C = Kval(a), Kval(b), Kval(a + b)
    p = {7: u * C, 6: u * (A - C), 3: u * (B - C), 4: u * (1 - A),
         1: u * (1 - B), 2: u * (1 - A - B + C), 0: 1 - u * (3 - A - B)}
    assert min(p.values()) >= -1e-12 and abs(sum(p.values()) - 1) < 1e-12
    return [(m, v) for m, v in p.items() if v > 0]

def row(**kw):
    kw.setdefault("se", np.nan); kw.setdefault("HL", np.nan); kw.setdefault("HR", np.nan)
    kw.setdefault("T", np.nan); kw.setdefault("T_over_M", np.nan)
    return kw

def main():
    rows = []
    delta, alpha, beta = 0.25, 0.125, 0.0625
    # A. fixture scaling (nu=0.01, corrected SE)
    for M in [4, 8, 16, 32, 64]:
        for name, d, carry in [("neutral", 0.0, True), ("gbgc_ctrl", delta, False),
                               ("linked", delta, True)]:
            r = simulate(M, d, carry, INTERVALS, alpha, beta, 0.01,
                         R=300, burn=100 * M, gens=100 * M, seed=1000 + M)
            rows.append(row(experiment="fixture", M=M, arm=name, nu=0.01,
                            H_center=r["Hcenter"], se=r["se"], HL=r["HL"], HR=r["HR"]))
            print(f"fixture M={M} {name:10s} {r['Hcenter']:.6f} ± {r['se']:.6f}")
    # B. low-nu extrapolation: T(nu)=H*/(2nu); quadratic through nu=.001,.0005,.00025
    for M in [16, 32, 64]:
        for name, d, carry in [("neutral", 0.0, True), ("linked", delta, True)]:
            vals = []
            for nu in [0.001, 0.0005, 0.00025]:
                r = simulate(M, d, carry, INTERVALS, alpha, beta, nu,
                             R=200, burn=150 * M, gens=150 * M, seed=2000 + M)
                vals.append(r["Hcenter"] / (2 * nu))
                rows.append(row(experiment="low_nu", M=M, arm=name, nu=nu,
                                H_center=r["Hcenter"], se=r["se"], T=vals[-1]))
            c = np.polyfit([0.001, 0.0005, 0.00025], vals, 2)
            T0 = float(np.polyval(c, 0))
            rows.append(row(experiment="low_nu_extrap", M=M, arm=name, T=T0,
                            T_over_M=T0 / M))
            print(f"low-nu M={M} {name:8s} T_est={[round(v,2) for v in vals]} -> T0={T0:.2f} T0/M={T0/M:.3f}")
    # C. empirical fixed-(a,b) configurations (weighted aggregation, separate
    # from the mean-mask sensitivity).
    import gzip
    hist = {}
    with gzip.open(ROOT / "results/vgp500/v1/tract_opportunity.tsv.gz", "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != 6 or p[2] != "core_tract": continue
            ia, ib, n = int(p[3]), int(p[4]), int(p[5])
            if ia >= 25 or ib >= 25: continue
            hist[ia, ib] = hist.get((ia, ib), 0) + n
    tot = sum(hist.values())
    # representative configurations: top 6 bins by mass plus a close-spacing bin
    top = sorted(hist.items(), key=lambda kv: -kv[1])[:6]
    reps = [(10 ** ((ia - .5) / 4), 10 ** ((ib - .5) / 4), n / tot) for (ia, ib), n in top]
    print("top empirical bins (a,b,weight):", [(round(a,1), round(b,1), round(w,4)) for a,b,w in reps])
    u = 0.25
    wsum = sum(w for _, _, w in reps)
    agg = {"neutral": 0.0, "linked": 0.0}
    for a, b, w in reps:
        masks = mask_law(a, b, u)
        for name, d, carry in [("neutral", 0.0, True), ("linked", delta, True)]:
            r = simulate(32, d, carry, masks, alpha, beta, 0.01,
                         R=80, burn=100 * 32, gens=100 * 32, seed=3000)
            agg[name] += (w / wsum) * r["Hcenter"]
            rows.append(row(experiment=f"fixed_spacing_{round(a)}_{round(b)}", M=32,
                            arm=name, H_center=r["Hcenter"], se=r["se"]))
            print(f"fixed spacing a={a:.1f} b={b:.1f} w={w/wsum:.3f} {name} H={r['Hcenter']:.6f}")
    rows.append(row(experiment="fixed_spacing_aggregate", M=32, arm="neutral", H_center=agg["neutral"]))
    rows.append(row(experiment="fixed_spacing_aggregate", M=32, arm="linked", H_center=agg["linked"]))
    print("fixed-spacing aggregate:", {k: round(v, 6) for k, v in agg.items()})
    # D. matched scaled-rate families with explicit recombination
    # biological: u*delta=1.4e-6 -> s=2.8e-6; mu=1e-8 (alpha=beta=nu); r=1e-8
    targets = {"Ne1e5": (0.56, 0.002, 0.002), "Ne1e6": (5.6, 0.02, 0.02)}
    for tg, (Ms, Mm, Mr) in targets.items():
        for M in [32, 64, 128]:
            dM = Ms / (2.0 * M); mM = Mm / M; rM = Mr / M
            for name, dd, carry in [("neutral", 0.0, True), ("linked", dM, True)]:
                r = simulate(M, dd, carry, INTERVALS, mM, mM, mM,
                             R=100, burn=60 * M, gens=60 * M, seed=4000 + M, rrec=rM)
                rows.append(row(experiment=f"matched_{tg}", M=M, arm=name,
                                H_center=r["Hcenter"], se=r["se"], nu=mM))
                print(f"matched {tg} M={M} {name:8s} H={r['Hcenter']:.6f} ± {r['se']:.6f}")
    with open(OUT, "w", newline="") as fh:
        keys = ["experiment", "M", "arm", "nu", "H_center", "se", "HL", "HR", "T", "T_over_M"]
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, np.nan) for k in keys})

if __name__ == "__main__":
    main()
