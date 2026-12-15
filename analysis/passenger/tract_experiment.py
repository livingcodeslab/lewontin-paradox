#!/usr/bin/env python3
"""Three-site tract model: simulation scaling under fixture rates, the
shared-interval mask law, and the empirical joint spacing distribution."""
import sys, math, gzip, csv
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tract_scaling import simulate, C_matrix
from passenger_reference import INTERVALS

ROOT = Path(__file__).resolve().parents[2]
outdir = ROOT / "results/vgp500/v1"

# Human tract-length mixture (tract_opportunity.R)
F = np.array([0.99475, 0.00525]); ML = np.array([16.9, 724.7])

def K(d):
    d = np.atleast_1d(np.asarray(d, float))
    return np.sum(F[None, :] * ML[None, :] * (1 - 1 / ML[None, :]) ** d, axis=1) / np.sum(F * ML)

def mask_law(a, b, u):
    """Inclusion-exclusion mask probabilities for flanks at distances a, b."""
    A = float(K(a)[0]); B = float(K(b)[0]); C = float(K(a + b)[0])
    p = {7: u * C,
         6: u * (A - C), 3: u * (B - C),
         4: u * (1 - A), 1: u * (1 - B),
         2: u * (1 - A - B + C),
         0: 1 - u * (3 - A - B)}
    return p

def mask_list(p):
    return [(m, v) for m, v in p.items() if v > 0]

def check_law():
    for (a, b) in [(1, 1), (10, 30), (100, 100), (1000, 2000)]:
        for u in (0.1, 0.25, 0.3):
            p = mask_law(a, b, u)
            assert min(p.values()) >= -1e-12, (a, b, u, p)
            assert abs(sum(p.values()) - 1) < 1e-12
    print("mask law check ok")

def empirical_spacing():
    """Joint (a,b) histogram of nearest GC-changing neighbours from core_tract."""
    hist = {}
    with gzip.open(outdir / "tract_opportunity.tsv.gz", "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 6 or parts[2] != "core_tract":
                continue
            ia, ib, n = int(parts[3]), int(parts[4]), int(parts[5])
            if ia >= 25 or ib >= 25:
                continue
            hist[(ia, ib)] = hist.get((ia, ib), 0) + n
    tot = sum(hist.values())
    def mid(bin_idx): return 10 ** ((bin_idx - 0.5) / 4.0)
    return hist, tot, mid

def main():
    check_law()
    rows = []
    # 1. Fixture scaling of the original eight-haplotype model
    delta = 0.25; alpha, beta = 0.125, 0.0625
    for M in [4, 8, 16, 32, 64]:
        for name, d, carry in [("neutral", 0.0, True), ("gbgc_ctrl", delta, False),
                               ("linked", delta, True)]:
            r = simulate(M, d, carry, INTERVALS, alpha, beta, 0.01,
                         R=100, burn=120 * M, gens=120 * M, seed=101 + M)
            rows.append(dict(experiment="fixture_scaling", M=M, arm=name,
                             H_center=r["Hcenter"], se=r["se"],
                             H_flankL=r["HL"], H_flankR=r["HR"],
                             split=r["split_diff"]))
            print(f"fixture M={M} {name:10s} H_center={r['Hcenter']:.6f} "
                  f"se={r['se']:.6f} HL={r['HL']:.5f} HR={r['HR']:.5f} "
                  f"split={r['split_diff']:.5f}")
    # 2. Shared-interval law at spacing pairs + empirical joint distribution
    hist, tot, mid = empirical_spacing()
    print(f"empirical core_tract pairs: {tot} counts over {len(hist)} bins")
    u = 0.25
    avg = np.zeros(8)
    for (ia, ib), n in hist.items():
        p = mask_law(mid(ia), mid(ib), u)
        for m, v in p.items():
            avg[m] += n * v
    avg /= tot
    print("empirical-average mask law (u=0.25):", np.round(avg, 4))
    # fraction of mass at short spacings (both <= 10 bp: bins with mid<=10 -> ia<=? )
    short = sum(n for (ia, ib), n in hist.items() if mid(ia) <= 10 and mid(ib) <= 10)
    print(f"fraction with both flank distances <=10 bp: {short/tot:.4f}")
    # simulate empirical-average law at M=32 and 64
    emp_masks = [(m, float(avg[m])) for m in range(8) if avg[m] > 0]
    for M in [32, 64]:
        for name, d, carry in [("neutral", 0.0, True), ("gbgc_ctrl", delta, False),
                               ("linked", delta, True)]:
            r = simulate(M, d, carry, emp_masks, alpha, beta, 0.01,
                         R=100, burn=120 * M, gens=120 * M, seed=202 + M)
            rows.append(dict(experiment="empirical_spacing", M=M, arm=name,
                             H_center=r["Hcenter"], se=r["se"],
                             H_flankL=r["HL"], H_flankR=r["HR"],
                             split=r["split_diff"]))
            print(f"empirical M={M} {name:10s} H_center={r['Hcenter']:.6f} "
                  f"se={r['se']:.6f} split={r['split_diff']:.5f}")
    # 3. Individual spacing examples under the shared-interval law (M=16)
    for (a, b) in [(5, 5), (30, 30), (100, 100)]:
        p = mask_law(a, b, u)
        masks = [(m, float(p[m])) for m in p if p[m] > 0]
        for name, d, carry in [("neutral", 0.0, True), ("linked", delta, True)]:
            r = simulate(16, d, carry, masks, alpha, beta, 0.01,
                         R=60, burn=120 * 16, gens=120 * 16, seed=303)
            rows.append(dict(experiment=f"spacing_{a}_{b}", M=16, arm=name,
                             H_center=r["Hcenter"], se=r["se"],
                             H_flankL=r["HL"], H_flankR=r["HR"],
                             split=r["split_diff"]))
            print(f"spacing ({a},{b}) M=16 {name:8s} H_center={r['Hcenter']:.6f} se={r['se']:.6f}")
    with open(outdir / "tract_scaling.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    main()
