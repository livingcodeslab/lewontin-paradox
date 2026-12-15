#!/usr/bin/env python3
"""Three-site (two W/S flanks + GC-conserving centre) tract model: forward
simulation scaling and shared-interval masks.

Uses `choose` from passenger_reference.py (the original eight-haplotype rule).
Forward simulation is a multinomial Wright-Fisher chain with the same
mutation matrix as `tract()` (alpha, beta, nu) and the same choice kernel.
"""
import sys, math, argparse
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from passenger_reference import choose, INTERVALS

HAPS = np.arange(8)

def C_matrix(masks, delta, carry):
    C = np.zeros((8, 8, 8))
    for mask, w in masks:
        for i in range(8):
            for j in range(8):
                C[i, j] += w * choose(i, j, mask, delta, carry)
    return C

def mutation_matrix(alpha, beta, nu):
    marker = np.array([[1 - beta, beta], [alpha, 1 - alpha]])
    center = np.array([[1 - nu, nu], [nu, 1 - nu]])
    return np.kron(np.kron(marker, center), marker)

def sample_multinomial(rng, n, P):
    R = P.shape[0]
    counts = np.zeros_like(P, dtype=np.int64)
    rem = np.full(R, n, dtype=np.int64)
    cp = np.cumsum(P, axis=1)
    for k in range(7):
        denom = 1.0 - (cp[:, k - 1] if k > 0 else 0.0)
        q = np.where(denom > 0, P[:, k] / np.maximum(denom, 1e-300), 0.0)
        q = np.clip(q, 0.0, 1.0)
        c = rng.binomial(rem, q)
        counts[:, k] = c
        rem -= c
    counts[:, 7] = rem
    return counts

def recombine_dist(Y, r):
    """Mix with the product of the three locus marginals (unbiased crossover)."""
    if r == 0:
        return Y
    pL = Y[:, [4,5,6,7]].sum(1); pC = Y[:, [2,3,6,7]].sum(1); pR = Y[:, [1,3,5,7]].sum(1)
    prod = np.column_stack([
        (1-pL)*(1-pC)*(1-pR), (1-pL)*(1-pC)*pR,
        (1-pL)*pC*(1-pR), (1-pL)*pC*pR,
        pL*(1-pC)*(1-pR), pL*(1-pC)*pR,
        pL*pC*(1-pR), pL*pC*pR])
    return (1 - r) * Y + r * prod

def simulate(M, delta, carry, masks, alpha, beta, nu, R=200, burn=None, gens=None, seed=1, rrec=0.0):
    if burn is None: burn = 20 * M
    if gens is None: gens = 40 * M
    rng = np.random.default_rng(seed)
    C = C_matrix(masks, delta, carry)
    mut = mutation_matrix(alpha, beta, nu)
    # start at uniform haplotype frequencies (counts as evenly as possible)
    counts = np.full((R, 8), M // 8, dtype=np.int64)
    counts[:, : M % 8] += 1
    X = counts / M
    samples = []
    for t in range(burn + gens):
        Y = np.einsum('ai,aj,ijk->ak', X, X, C) @ mut
        Y = np.clip(Y, 0.0, None)
        Y /= Y.sum(axis=1, keepdims=True)
        Y = recombine_dist(Y, rrec)
        counts = sample_multinomial(rng, M, Y)
        X = counts / M
        if t >= burn:
            samples.append(X.copy())
    S = np.concatenate(samples, axis=0)  # R*gens by 8
    # centre A frequency (bit 1 = value 2)
    p = S[:, [2, 3, 6, 7]].sum(axis=1)
    Hc = 2 * p * (1 - p)
    Hstar = M / (M - 1) * Hc.mean()
    # replicate-level standard error (samples within a replicate are correlated)
    S3 = S.reshape(gens, R, 8).transpose(1, 0, 2)
    p3 = S3[:, :, [2, 3, 6, 7]].sum(axis=2)
    rep_mean = (2 * p3 * (1 - p3)).mean(axis=1)
    se = M / (M - 1) * rep_mean.std(ddof=1) / math.sqrt(R)
    # flank S frequencies (left bit 4, right bit 1)
    qL = S[:, [4, 5, 6, 7]].sum(axis=1)
    qR = S[:, [1, 3, 5, 7]].sum(axis=1)
    HL = M / (M - 1) * (2 * qL * (1 - qL)).mean(); HR = M / (M - 1) * (2 * qR * (1 - qR)).mean()
    # split-half convergence
    n = len(S) // 2
    H1 = M / (M - 1) * (2 * p[:n] * (1 - p[:n])).mean()
    H2 = M / (M - 1) * (2 * p[n:] * (1 - p[n:])).mean()
    return dict(M=M, Hcenter=Hstar, se=se, HL=HL, HR=HR,
                split_diff=abs(H1 - H2), n_samples=len(S))

def test_recombination():
    rng = np.random.default_rng(0)
    for _ in range(100):
        Y = rng.dirichlet(np.ones(8), size=3)
        Z = recombine_dist(Y, 0.3)
        for idxs in ([4,5,6,7], [2,3,6,7], [1,3,5,7]):
            assert np.allclose(Z[:, idxs].sum(1), Y[:, idxs].sum(1))
            assert np.allclose(Z.sum(1), 1.0)
    for k in range(8):
        mono = np.zeros((1, 8)); mono[0, k] = 1.0
        Z = recombine_dist(mono, 0.5)
        assert np.allclose(Z, mono), k

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    delta = 0.25
    alpha, beta, nu = 0.125, 0.0625, 0.01
    Ms = [4, 8, 16] if a.quick else [4, 8, 16, 32, 64]
    for M in Ms:
        for name, d, carry in [("neutral", 0.0, True), ("gbgc_ctrl", delta, False),
                               ("linked", delta, True)]:
            r = simulate(M, d, carry, INTERVALS, alpha, beta, nu,
                         R=50 if a.quick else 200, seed=7 + M)
            print(f"{M} {name:10s} H={r['Hcenter']:.6f} se={r['se']:.6f} "
                  f"HL={r['HL']:.5f} HR={r['HR']:.5f} split={r['split_diff']:.5f}")
