#!/usr/bin/env python3
"""Matched scaled-rate three-site tract experiments with corrected crossover.

Targets from biological rates: u*delta=1.4e-6 (delta=0.178 -> u=7.87e-6),
mu=1e-8, crossover r=1e-8; Ne = M_target/2.
At simulation M, rates are scaled by s = M_target / M keeping delta fixed:
u_s = s*u, alpha_s = beta_s = nu_s = s*mu, r_s = s*r.
Masks use the shared-interval inclusion-exclusion law at the scaled u.
"""
import numpy as np, csv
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
    if min(p.values()) < -1e-12:
        raise ValueError(f"negative mask probability: {p}")
    assert abs(sum(p.values())-1) < 1e-12
    return [(m, float(v)) for m, v in p.items() if v > 0]

def main():
    u_bio, delta, mu_bio, r_bio = 7.87e-6, 0.178, 1e-8, 1e-8
    a = b = 20.0
    rows = []
    for Ne in (1e5, 1e6):
        M_t = 2*Ne
        for M in ([32, 64, 128] if Ne == 1e5 else [64, 128]):
            s = M_t / M
            u_s = s*u_bio; mu_s = s*mu_bio; r_s = s*r_bio
            masks = mask_law(a, b, u_s)
            for name, d, carry in [("neutral", 0.0, True), ("gbgc_ctrl", delta, False), ("linked", delta, True)]:
                r = simulate(M, d, carry, masks, mu_s, mu_s, mu_s,
                             R=150, burn=80*M, gens=80*M, seed=5000+M, rrec=r_s)
                rows.append(dict(Ne=Ne, M=M, arm=name, u_s=u_s, mu_s=mu_s, r_s=r_s,
                                 H_center=r["Hcenter"], se=r["se"], HL=r["HL"], HR=r["HR"]))
                print(f"Ne={Ne:.0e} M={M} {name:10s} H={r['Hcenter']:.6f} ±{r['se']:.6f} "
                      f"(u_s={u_s:.4f})")
    with open(ROOT/"results/vgp500/v1/tract_matched.tsv","w",newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    main()
