#!/usr/bin/env python3
"""Population-size / crossover sweep of the evolving-sequence model with
multiple conversion events and biologically motivated rate ratios.

Ratios: mu/u = r/u = 1e-8/7.87e-6 = 0.00127, delta=0.178.
Sweep Q = 2 M u delta over 0.1..10 by varying u at fixed M=64.
"""
import numpy as np, sys
sys.path.insert(0, "analysis/passenger")
from sequence_sim import draw_tract, gc_mask

RATIO = 1e-8 / 7.87e-6

def metrics(S):
    M = S.shape[1]
    p = (S >= 2).mean(axis=1)
    ws = (2*p*(1-p)).mean()
    total = 1 - sum(np.square((S == a).mean(axis=1)).mean() for a in range(4))
    return np.array([p.mean(), *(h*M/(M-1) for h in (ws, total-ws, total))])

def run(M=64, L=400, Q=1.0, delta=0.178, arm="linked", gens=150, burn=100, seed=0):
    mu = RATIO * (Q/(2*M*delta))          # u = Q/(2 M delta)
    u = Q/(2*M*delta)
    rcross = RATIO * u
    lam = u * L / 20.616                  # mean tract events per offspring
    rng = np.random.default_rng(seed)
    pop = rng.integers(0, 4, size=(M, L)).astype(np.int8)
    stats = []
    for t in range(burn+gens):
        i = rng.integers(0, M, M); j = rng.integers(0, M, M)
        child = pop[i].copy()
        if rcross > 0:
            for k in np.where(rng.random(M) < rcross)[0]:
                bp = rng.integers(0, L); child[k,bp:] = pop[j[k],bp:]
        nev = rng.poisson(lam, size=M)
        for k in np.where(nev > 0)[0]:
            for _ in range(nev[k]):
                a, b = draw_tract(rng, L)
                x1 = pop[i[k], a:b]; x2 = pop[j[k], a:b]
                if arm == "independent":
                    g1 = x1 >= 2; g2 = x2 >= 2
                    m = rng.random(b-a) < 0.5 + delta
                    out = np.where(m, np.where(g2, x2, x1), np.where(g1, x2, x1))
                    out = np.where(g1 == g2, np.where(rng.random(b-a) < 0.5, x1, x2), out)
                    child[k, a:b] = out
                else:
                    G1 = int((x1 >= 2).sum()); G2 = int((x2 >= 2).sum())
                    sgn = (G2 > G1) - (G2 < G1)
                    d = delta if arm == "linked" else 0.0
                    child[k, a:b] = x2 if rng.random() < 0.5 + d*sgn else x1
        mut = rng.random((M, L)) < mu
        if mut.any():
            idx = np.where(mut)
            child[idx] = (child[idx] + rng.integers(1, 4, size=mut.sum())) % 4
        pop = child
        if t >= burn:
            stats.append(pop.copy())
    return np.array(stats)

if __name__ == "__main__":
    import time
    Qs = [0.1, 0.25, 0.5, 1.0, 2.0, 5.6, 10.0]
    print("Q, arm, GCcontent, H_WS, H_conserving, H_total (pct), time")
    for Q in Qs:
        for arm in ("neutral", "linked", "independent"):
            t0 = time.time()
            S = run(Q=Q, arm=arm, seed=1)
            m = metrics(S)
            print(f"{Q:5.2f} {arm:11s} " + " ".join(f"{100*x:7.3f}" for x in m) + f"  {time.time()-t0:.1f}s")
