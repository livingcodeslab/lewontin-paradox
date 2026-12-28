#!/usr/bin/env python3
"""Stage 4 collective tract model and analytic bounds.

Minimal tract: four-nucleotide focal site + kmax=0,1,2 neighboring W/S sites
(flanking left/right for kmax=2).  State h=(b,y1,...,yk), score S=F_b+sum y_j
where F_b=I(b in {G,C}).  Copying/transmission event mixture: with probability
u per reproduction an ordered homologue pair (a,b) is drawn and a is copied with
probability 1/2 + delta*sgn(S_a-S_b); expected frequency drift is
    g_h = 2*u*delta*p_h*phi_{S_h},
    phi_s = P(S<s) - P(S>s).
This is exact for the pairwise biased-event mixture.  Mutation: focal JC
(mu/3 to each other base); neighbor symmetric W/S flip a=2mu/3.  Recombination:
interval break probability r_eff(d) from the corrected Stage 1/3 tract mixture;
for kmax=2 left/right breaks independently mix to product marginals across the
broken interval (no double counting of tract saturation).

Calibration fixed to Stage 3: MU=4.608702686559481e-9, U=7.87e-6,
DELTA=0.178, S0=2*U*DELTA=2.80172e-6, Ne=0.1Nc, M=0.2Nc, default d=1 bp.
"""
from __future__ import annotations
import math, importlib.util
from pathlib import Path
import numpy as np

STAGE3 = Path(__file__).resolve().parents[1] / "molecular_origins_stage3"
_spec = importlib.util.spec_from_file_location("stage3_model_for_s4", STAGE3 / "model.py")
s3 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s3)

MU = s3.MU; U = s3.U; DELTA = s3.DELTA; S0 = s3.S0
NE_OVER_NC = s3.NE_OVER_NC
TRACT_FREQ = s3.FREQ; TRACT_LEN = s3.LENS
D_DEFAULT = s3.D_DEFAULT; R_BP_DEFAULT = s3.R_BP_DEFAULT
TARGET_LEVEL = s3.TARGET_LEVEL; TARGET_BETA = s3.TARGET_BETA
DELTA_MAX_PROB = 0.5  # maximum |h(D)| for a binary transmission probability


def tract_kernel(d):
    return s3.tract_kernel(d)


def r_physical(d, r_bp=R_BP_DEFAULT):
    return s3.r_physical(d, r_bp)


def r_effective(d, r_bp=R_BP_DEFAULT, u=U):
    return s3.r_effective(d, r_bp, u)


def stage2_baseline(kind, Nc):
    """Exact Stage 2/3 unlinked-biased or neutral focal predictions."""
    if kind not in ("neutral", "direct"):
        raise KeyError(kind)
    p = s3.unlinked_prediction(kind, float(Nc), 1.0)
    e = s3.unlinked_elasticities(kind, float(Nc), 1.0)
    return p, e


def q_collective_lower_bound(M, u=U, delta_max=DELTA):
    """Rigorous stationary Q_co lower bound for any bounded class-copying rule.

    From stationary balance (1/M+8*mu/3)Q = 2*mu/3 + C_Q and |C_Q| <= 4*u*delta_max*Q:
        Q >= (2*mu/3)/(1/M + 8*mu/3 + 4*u*delta_max).
    Independent of number of neighbor sites and phase coherence.
    """
    if M <= 0 or u < 0 or delta_max < 0:
        raise ValueError("parameters must be nonnegative and M>0")
    return (2.0 * MU / 3.0) / (1.0 / float(M) + 8.0 * MU / 3.0 + 4.0 * float(u) * float(delta_max))


def collective_thresholds(M, T_target, u=U, delta_max=DELTA):
    """Necessary thresholds implied by Q_co lower bound and T >= Q_co."""
    M = float(M); T_target = float(T_target)
    if T_target <= 0:
        return dict(required_u_delta=float("inf"), required_delta_fixed_u=float("inf"),
                    required_u_fixed_delta=float("inf"), q_bound_calibrated=float("inf"))
    req_ud = max(0.0, ((2.0 * MU / 3.0) / T_target - 1.0 / M - 8.0 * MU / 3.0) / 4.0)
    return dict(required_u_delta=req_ud,
                required_delta_fixed_u=(req_ud / u if u > 0 else float("inf")),
                required_u_fixed_delta=(req_ud / delta_max if delta_max > 0 else float("inf")),
                q_bound_calibrated=q_collective_lower_bound(M, u, delta_max),
                q_bound_max_amplitude=q_collective_lower_bound(M, u, DELTA_MAX_PROB))


def phase_factor(k, H):
    """Exact E[sgn(1+sum_{j=1}^k X_j)] for independent neighbor mismatches.

    X_j=0 with prob 1-H (neighbor homozygous/same class), +/-1 with prob H/2.
    H is neighbor class heterozygosity (probability a random homologue pair
    differs at that neighbor).  k=0 -> 1; k=2 -> 1-H+H^2/2.
    """
    k = int(k); H = float(H)
    if k < 0 or H < 0 or H > 1:
        raise ValueError("invalid k or H")
    if k == 0:
        return 1.0
    # convolution of X distribution over [-k,k]
    dist = {0: 1.0}
    for _ in range(k):
        nd = {}
        for s, p in dist.items():
            nd[s] = nd.get(s, 0.0) + p * (1.0 - H)
            nd[s + 1] = nd.get(s + 1, 0.0) + p * H / 2.0
            nd[s - 1] = nd.get(s - 1, 0.0) + p * H / 2.0
        dist = nd
    out = 0.0
    for s, p in dist.items():
        d = 1 + s
        out += p * (1.0 if d > 0 else (-1.0 if d < 0 else 0.0))
    return out


def phase_factor_all_mismatch(k):
    """Exact G_k at H=1 (all k neighbors mismatched): parity binomial formula."""
    k = int(k)
    if k == 0: return 1.0
    import math as _m
    if k % 2 == 0:
        return _m.comb(k, k // 2) / (2 ** k)
    return _m.comb(k, (k + 1) // 2) / (2 ** k)


def deterministic_map(kmax, mu=MU, u=U, delta=DELTA, r=0.0, phase_project=False,
                      tol=1e-14, max_iter=50000, rate_scale=1e4):
    """Deterministic M->infinity equilibrium of the same 16/8/4-state map.

    All per-generation rates are multiplied by a common rate_scale to accelerate
    convergence; copying drift, mutation and recombination are linear in rates
    and fixed points depend only on their ratios.
    """
    mu = float(mu) * rate_scale; u = float(u) * rate_scale; r = float(r) * rate_scale
    kmax = int(kmax); NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    a = 2.0 * mu / 3.0
    Tn = np.zeros((NB, NB))
    for m in range(NB):
        for mp in range(NB):
            diff = bin(m ^ mp).count("1")
            Tn[m, mp] = (a ** diff) * ((1.0 - a) ** (kmax - diff))
    f = np.ones(K) / K
    def idx(b, m): return b * NB + m
    def score(h):
        b = h // NB; m = h % NB
        return (1 if b >= 2 else 0) + bin(m).count("1")
    scores = np.array([score(h) for h in range(K)], int)
    def project(v):
        arr = v.reshape(4, NB)
        xb = arr.sum(axis=1); q = np.zeros(kmax)
        for j in range(kmax):
            for m in range(NB):
                if m & (1 << j):
                    q[j] += arr[:, m].sum()
        out = np.zeros((4, NB))
        for b in range(4):
            for m in range(NB):
                p = 1.0
                for j in range(kmax):
                    p *= q[j] if (m & (1 << j)) else (1.0 - q[j])
                out[b, m] = xb[b] * p
        return out.reshape(K)
    for it in range(max_iter):
        Cs = np.bincount(scores, weights=f, minlength=ns)
        phi = np.zeros(ns)
        for s in range(ns):
            phi[s] = Cs[:s].sum() - Cs[s+1:].sum()
        g = f * (1.0 + 2.0 * u * delta * phi[scores])
        g = np.maximum(g, 0.0); g /= g.sum()
        # focal JC
        g2 = np.zeros_like(g)
        for m in range(NB):
            blk = g.reshape(4, NB)[:, m]
            for b in range(4):
                g2[idx(b, m)] = (1.0 - 4.0 * mu / 3.0) * blk[b] + (mu / 3.0) * blk.sum()
        # neighbor mutation
        g3 = np.zeros_like(g)
        for b in range(4):
            for mp in range(NB):
                g3[idx(b, mp)] = sum(g2[idx(b, m)] * Tn[m, mp] for m in range(NB))
        if kmax == 0 or r <= 0.0:
            out = g3
        else:
            arr = g3.reshape(4, NB); xb = arr.sum(axis=1); q = np.zeros(kmax)
            for j in range(kmax):
                q[j] = sum(arr[:, m].sum() for m in range(NB) if m & (1 << j))
            if kmax == 1:
                q1 = q[0]; out = np.zeros(K)
                for b in range(4):
                    for m in range(2):
                        prod = xb[b] * (q1 if (m & 1) else 1.0 - q1)
                        out[idx(b, m)] = (1.0 - r) * g3[idx(b, m)] + r * prod
            else:
                out = (1.0 - r) ** 2 * g3
                for b in range(4):
                    for y2 in range(2):
                        joint = sum(g3[idx(b, y1 | (y2 << 1))] for y1 in range(2))
                        for y1 in range(2):
                            out[idx(b, y1 | (y2 << 1))] += r * (1.0 - r) * (q[0] if y1 else 1.0 - q[0]) * joint
                    for y1 in range(2):
                        joint = sum(g3[idx(b, y1 | (y2 << 1))] for y2 in range(2))
                        for y2 in range(2):
                            out[idx(b, y1 | (y2 << 1))] += r * (1.0 - r) * (q[1] if y2 else 1.0 - q[1]) * joint
                    for y1 in range(2):
                        for y2 in range(2):
                            out[idx(b, y1 | (y2 << 1))] += r * r * xb[b] * (q[0] if y1 else 1.0 - q[0]) * (q[1] if y2 else 1.0 - q[1])
        if phase_project:
            out = project(out)
        if np.max(np.abs(out - f)) < tol:
            f = out; break
        f = out
    arr = f.reshape(4, NB)
    xb = arr.sum(axis=1); p = xb[2] + xb[3]
    H = 2 * p * (1 - p); Q = 2 * (xb[0] * xb[1] + xb[2] * xb[3])
    return dict(freqs=f, pi_ch=float(H), pi_co=float(Q), pi_total=float(H + Q),
                iterations=it + 1)
