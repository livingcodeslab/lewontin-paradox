#!/usr/bin/env python3
"""Unbiased probability-weighted Monte Carlo over the empirical joint spacing
distribution (core_tract): fixed (a,b) configurations simulated separately,
three arms, aggregated with empirical weights (bootstrap uncertainty)."""
import numpy as np, csv, gzip
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tract_scaling import simulate

ROOT = Path(__file__).resolve().parents[2]
F = np.array([0.99475, 0.00525]); ML = np.array([16.9, 724.7])
def Kval(d): return float(np.sum(F*ML*(1-1/ML)**d)/np.sum(F*ML))
def mask_law(a, b, u):
    A,B,C = Kval(a), Kval(b), Kval(a+b)
    p = {7: u*C, 6: u*(A-C), 3: u*(B-C), 4: u*(1-A), 1: u*(1-B),
         2: u*(1-A-B+C), 0: 1-u*(3-A-B)}
    assert min(p.values()) >= -1e-12 and abs(sum(p.values())-1) < 1e-12
    return [(m, float(v)) for m, v in p.items() if v > 0]

def main():
    hist = {}
    with gzip.open(ROOT/"results/vgp500/v1/tract_opportunity.tsv.gz","rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != 6 or p[2] != "core_tract": continue
            ia, ib, n = int(p[3]), int(p[4]), int(p[5])
            if ia >= 25 or ib >= 25: continue
            hist[(ia, ib)] = hist.get((ia, ib), 0) + n
    keys = list(hist.keys()); w = np.array([hist[k] for k in keys], float); w /= w.sum()
    print("hist total mass kept:", round(sum(hist.values())/1.0, 0), "bins", len(keys))
    mid = lambda b: 10 ** ((b - 0.5)/4.0)
    rng = np.random.default_rng(42)
    K, M, u = 60, 32, 0.25
    delta, alpha, beta, nu = 0.25, 0.125, 0.0625, 0.01
    idx = rng.choice(len(keys), size=K, p=w)
    rows = []
    for di, k_i in enumerate(idx):
        ia, ib = keys[k_i]
        a, b = mid(ia), mid(ib)
        masks = mask_law(a, b, u)
        stream = 10000 + di          # independent stream per draw, shared by all arms
        H = {}
        for name, d, carry in [("neutral", 0.0, True), ("gbgc_ctrl", delta, False),
                               ("linked", delta, True)]:
            r = simulate(M, d, carry, masks, alpha, beta, nu,
                         R=20, burn=100*M, gens=100*M, seed=stream, rrec=0.0)
            H[name] = r["Hcenter"]
        rows.append(dict(draw=di, ia=ia, ib=ib, a=a, b=b,
                         H_neutral=H["neutral"], H_gbgc_ctrl=H["gbgc_ctrl"],
                         H_linked=H["linked"],
                         contrast=H["linked"] - H["neutral"],
                         contrast_gbgc=H["gbgc_ctrl"] - H["neutral"]))
    # Equal average over draws (draws are already in proportion to histogram mass)
    def col(k): return np.array([r[k] for r in rows])
    res = {}
    for nm in ("neutral", "gbgc_ctrl", "linked"):
        res[nm] = float(col("H_"+nm).mean())
        res[nm+"_se"] = float(col("H_"+nm).std(ddof=1)/np.sqrt(K))
    cc = col("contrast")
    res["contrast"] = float(cc.mean()); res["contrast_se"] = float(cc.std(ddof=1)/np.sqrt(K))
    res["contrast_rel_pct"] = float(cc.mean()/col("H_neutral").mean()*100)
    print("empirical MC (K=%d, M=%d, u=%.2f) equal-weight:" % (K, M, u),
          {k: round(v,6) for k,v in res.items()})
    with open(ROOT/"results/vgp500/v1/tract_empirical_mc.tsv","w",newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        wtr.writeheader(); wtr.writerows(rows)
    print("saved", ROOT/"results/vgp500/v1/tract_empirical_mc.tsv")

if __name__ == "__main__":
    main()
