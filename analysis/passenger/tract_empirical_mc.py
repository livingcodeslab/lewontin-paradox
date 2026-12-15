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
    for k_i in idx:
        ia, ib = keys[k_i]
        a, b = mid(ia), mid(ib)
        masks = mask_law(a, b, u)
        H = {}
        for name, d, carry in [("neutral", 0.0, True), ("gbgc_ctrl", delta, False),
                               ("linked", delta, True)]:
            r = simulate(M, d, carry, masks, alpha, beta, nu,
                         R=20, burn=100*M, gens=100*M, seed=9000, rrec=0.0)
            H[name] = r["Hcenter"]
        rows.append(dict(ia=ia, ib=ib, a=a, b=b, H_neutral=H["neutral"],
                         H_gbgc_ctrl=H["gbgc_ctrl"], H_linked=H["linked"]))
    # weight by empirical probability of the sampled bin (importance weights)
    ww = np.array([hist[keys[k_i]] for k_i in idx], float); ww /= ww.sum()
    res = {}
    for nm in ("neutral", "gbgc_ctrl", "linked"):
        col = np.array([r["H_"+nm] for r in rows])
        res[nm] = float(ww @ col)
        # bootstrap over configurations
        boots = []
        for _ in range(500):
            bi = rng.integers(0, K, size=K)
            boots.append(float(ww[bi] @ col[bi] / ww[bi].sum()))
        res[nm+"_se"] = float(np.std(boots, ddof=1))
    print("empirical MC (K=%d, M=%d, u=%.2f):" % (K, M, u), {k: round(v,6) for k,v in res.items()})
    print("linked-neutral diff:", round(res["linked"]-res["neutral"],6),
          "rel", round((res["linked"]-res["neutral"])/res["neutral"]*100,2), "%")
    with open(ROOT/"results/vgp500/v1/tract_empirical_mc.tsv","w",newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        wtr.writeheader(); wtr.writerows(rows)
    print("saved", ROOT/"results/vgp500/v1/tract_empirical_mc.tsv")

if __name__ == "__main__":
    main()
