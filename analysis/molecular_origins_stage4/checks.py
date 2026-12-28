#!/usr/bin/env python3
"""Independent checks, exact small chains and assertions for Stage 4."""
from __future__ import annotations
import itertools, json, math, subprocess
from pathlib import Path
import numpy as np, pandas as pd
import mpmath as mp
from scipy.linalg import solve
from scipy.integrate import solve_ivp
import model as m
from simulate import ensure_bin, splitmix64, SC_FLAGS, SCENARIOS, params_for_scenario

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)
ALLSC = ["neutral", "neutral_linkage_off", "unlinked_biased", "single_neighbor",
         "multi_site", "phase_independent", "linkage_off"]
LINED = ["single_neighbor", "multi_site", "phase_independent", "linkage_off"]
DELTA_MAX = m.DELTA_MAX_PROB


def independent_H_logit_quad(M, s_eff):
    alpha = 4.0 * float(M) * m.MU / 3.0; g = 2.0 * float(M) * float(s_eff)
    if g == 0.0: return float(alpha / (2.0 * alpha + 1.0))
    with mp.workdps(30):
        a = mp.mpf(alpha); gg = mp.mpf(g); Z = mp.mpf(50)
        def pfun(z): return 1 / (1 + mp.e ** (-z))
        def w0(z):
            p = pfun(z); return mp.e ** (a * (mp.log(p) + mp.log(1 - p)) + gg * (p - 1))
        def w1(z):
            p = pfun(z); return w0(z) * p * (1 - p)
        br = [-Z, Z]
        if a > mp.mpf('0.1'):
            sa = 1 / mp.sqrt(a); z0 = mp.log(gg / a) if gg > 1 else mp.mpf(0)
            for k in [-12, -4, -1, 0, 1, 4, 12]: br.append(max(-Z, min(Z, z0 + k * sa)))
        else:
            for k in [-10, -1, 0, 1, 10]:
                if -Z < k < Z: br.append(mp.mpf(k))
        br = sorted(set(br))
        I0 = mp.quad(w0, br) + mp.e ** (-gg) * mp.e ** (-a * Z) / a + mp.e ** (-a * Z) / a
        I1 = mp.quad(w1, br) + mp.e ** (-gg) * mp.e ** (-(a + 1) * Z) / (a + 1) + mp.e ** (-(a + 1) * Z) / (a + 1)
        return float(2 * I1 / I0)


def coverage_event_ind(f, kmax, weights, delta):
    """Independent ordered-pair implementation of one coverage-mixture copy event.

    M_C(h)=sum_{a,r} p_a p_r [q_C(a,r) 1_{c=h}+(1-q_C(a,r))1_{r=h}],
    q_C=1/2+delta*sgn(S_C(a)-S_C(r)), including unbiased half replacement flux.
    """
    kmax = int(kmax); NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    arr = np.asarray(f, float).reshape(4, NB); arr = arr / arr.sum()
    M = np.zeros(K)
    for cmask in range(NB):
        if cmask >= len(weights) or weights[cmask] == 0.0: continue
        w = float(weights[cmask]); umask = (NB - 1) ^ cmask
        for ba in range(4):
            for ma in range(NB):
                a = ba * NB + ma; pa = float(arr[ba, ma])
                if pa == 0.0: continue
                sa = (1 if ba >= 2 else 0) + bin(ma & cmask).count("1")
                for br in range(4):
                    for mr in range(NB):
                        r = br * NB + mr; pr = float(arr[br, mr])
                        if pr == 0.0: continue
                        sr = (1 if br >= 2 else 0) + bin(mr & cmask).count("1")
                        sg = 1.0 if sa > sr else (-1.0 if sa < sr else 0.0)
                        q = 0.5 + delta * sg
                        mc = (ma & cmask) | (mr & umask)
                        c = ba * NB + mc
                        ww = w * pa * pr
                        M[c] += ww * q
                        M[r] += ww * (1.0 - q)
    return M


def map_step_py(f, kmax, mu, u, delta, r, weights=None, d=m.D_DEFAULT):
    """Exact deterministic map identical to C++ map_step (coverage-event aware)."""
    kmax = int(kmax); NB = 1 << kmax; K = 4 * NB
    if weights is None: weights = m.coverage_weights(d, kmax)
    f = np.asarray(f, float).reshape(-1); f = f / f.sum()
    ev = coverage_event_ind(f, kmax, weights, delta)
    g = (1.0 - u) * f + u * ev
    if float(np.min(g)) < -1e-13:
        raise RuntimeError(f"negative copy-event frequency {np.min(g)}")
    g = g / g.sum()
    g2 = np.zeros(K); ga = g.reshape(4, NB)
    for mask in range(NB):
        blk = ga[:, mask]
        for b in range(4):
            g2[b * NB + mask] = (1.0 - 4.0 * mu / 3.0) * blk[b] + (mu / 3.0) * blk.sum()
    a = 2.0 * mu / 3.0
    Tn = np.zeros((NB, NB))
    for q in range(NB):
        for qp in range(NB):
            diff = bin(q ^ qp).count('1')
            Tn[q, qp] = a ** diff * (1.0 - a) ** (kmax - diff)
    g3 = np.zeros(K)
    for b in range(4):
        for qp in range(NB):
            g3[b * NB + qp] = sum(g2[b * NB + q] * Tn[q, qp] for q in range(NB))
    if kmax == 0 or r <= 0.0:
        out = g3
    else:
        arr3 = g3.reshape(4, NB); xb = arr3.sum(axis=1); q = np.zeros(kmax)
        for j in range(kmax):
            q[j] = sum(arr3[:, qmask].sum() for qmask in range(NB) if qmask & (1 << j))
        if kmax == 1:
            q1 = q[0]; out = np.zeros(K)
            for b in range(4):
                for mask in range(2):
                    prod = xb[b] * (q1 if mask & 1 else 1.0 - q1)
                    out[b*NB+mask] = (1.0-r)*g3[b*NB+mask] + r*prod
        else:
            q1, q2 = q
            out = (1.0 - r) ** 2 * g3.copy()
            for b in range(4):
                for y2 in range(2):
                    joint = sum(g3[b*NB + (y1 | (y2 << 1))] for y1 in range(2))
                    for y1 in range(2):
                        out[b*NB + (y1 | (y2 << 1))] += r*(1-r)*(q1 if y1 else 1-q1)*joint
                for y1 in range(2):
                    joint = sum(g3[b*NB + (y1 | (y2 << 1))] for y2 in range(2))
                    for y2 in range(2):
                        out[b*NB + (y1 | (y2 << 1))] += r*(1-r)*(q2 if y2 else 1-q2)*joint
                for y1 in range(2):
                    for y2 in range(2):
                        out[b*NB + (y1 | (y2 << 1))] += r*r*xb[b]*(q1 if y1 else 1-q1)*(q2 if y2 else 1-q2)
    if float(np.min(out)) < -1e-13:
        raise RuntimeError(f"negative map frequency {np.min(out)}")
    return out / out.sum()


def _freq_stats(f, kmax, weights=None):
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    if weights is None: weights = m.coverage_weights(m.D_DEFAULT, kmax)
    arr = np.asarray(f, float).reshape(4, NB)
    xb = arr.sum(axis=1); p = xb[2] + xb[3]
    H = 2 * p * (1 - p); Q = 2 * (xb[0] * xb[1] + xb[2] * xb[3])
    q = np.array([sum(arr[:, mask].sum() for mask in range(NB) if mask & (1 << j)) for j in range(kmax)])
    Hn = sum(2 * q[j] * (1 - q[j]) for j in range(kmax))
    mism = H + Hn
    covmism = H
    for j in range(kmax):
        covj = sum(weights[cm] for cm in range(NB) if cm & (1 << j)) if len(weights) > j else 0.0
        covmism += covj * 2 * q[j] * (1 - q[j])
    scores = np.array([(1 if b >= 2 else 0) + bin(mask).count('1')
                       for b in range(4) for mask in range(NB)], int)
    Cs = np.bincount(scores, weights=np.asarray(f, float), minlength=ns)
    absD = sum(Cs[s] * Cs[t] * abs(s - t) for s in range(ns) for t in range(ns))
    D2 = sum(Cs[s] * Cs[t] * (s - t) ** 2 for s in range(ns) for t in range(ns))
    absDcov = 0.0; D2cov = 0.0
    for cm in range(NB):
        cs = np.zeros(ns)
        for b0 in range(4):
            for m0 in range(NB):
                sc = (1 if b0 >= 2 else 0) + bin(m0 & cm).count("1")
                cs[sc] += arr[b0, m0]
        aa = sum(cs[s] * cs[t] * abs(s - t) for s in range(ns) for t in range(ns))
        dd = sum(cs[s] * cs[t] * (s - t) ** 2 for s in range(ns) for t in range(ns))
        absDcov += weights[cm] * aa; D2cov += weights[cm] * dd
    phcov = 0.0
    for j in range(kmax):
        EFy = sum(arr[b, mask] for b in range(2, 4) for mask in range(NB) if mask & (1 << j))
        phcov += EFy - p * q[j]
    if kmax > 0: phcov /= kmax
    EK = EK2 = EFK = 0.0
    for b in range(4):
        for mask in range(NB):
            kk = bin(mask).count('1'); w = arr[b, mask]
            EK += kk * w; EK2 += kk * kk * w
            if b >= 2: EFK += kk * w
    varF = p * (1 - p); varK = EK2 - EK * EK
    phcor = 0.0
    if varF > 1e-14 and varK > 1e-14:
        phcor = max(-1.0, min(1.0, (EFK - p * EK) / math.sqrt(varF * varK)))
    nbrcor = 0.0
    if kmax == 2:
        Eyy = sum(arr[b, 3] for b in range(4))
        varq = q[0] * (1 - q[0]) * q[1] * (1 - q[1])
        if varq > 1e-14:
            nbrcor = max(-1.0, min(1.0, (Eyy - q[0] * q[1]) / math.sqrt(varq)))
    qmean = float(q.mean()) if kmax > 0 else 0.0
    return dict(H=H, Q=Q, T=H + Q, mismatch=mism, mismatch_covered=covmism,
                absD=absD, D2=D2, absD_covered=absDcov, D2_covered=D2cov,
                phase_cov=phcov, phase_corr=phcor,
                neighbor_corr=nbrcor, qn=qmean, pS=p)


def _compositions(total, k):
    if k == 1:
        yield (total,)
        return
    for v in range(total + 1):
        for rest in _compositions(total - v, k - 1):
            yield (v,) + rest


def exact_chain(kmax, M, mu, u, delta, r, weights=None):
    """Exact stationary Wright-Fisher chain for aggregate state space."""
    NB = 1 << kmax; K = 4 * NB
    if weights is None: weights = m.coverage_weights(m.D_DEFAULT, kmax)
    states = np.array(list(_compositions(M, K)), dtype=np.int64)
    n = len(states); facts = [math.factorial(i) for i in range(M + 1)]
    coefs = np.empty(n)
    for i, c in enumerate(states):
        z = facts[M]
        for v in c: z //= facts[v]
        coefs[i] = z
    P = np.zeros((n, n)); min_trans = 1.0; min_offspring = 1.0
    for i, c in enumerate(states):
        f = c / M
        out = map_step_py(f, kmax, mu, u, delta, r, weights=weights)
        min_offspring = min(min_offspring, float(np.min(out)))
        out = out / out.sum()
        logp = np.log(np.maximum(out, 1e-300))
        P[i, :] = coefs * np.exp(states @ logp)
        pos = P[i, P[i] > 0.0]
        if len(pos):
            min_trans = min(min_trans, float(np.min(pos)))
    A = P.T - np.eye(n); A[-1, :] = 1.0; b = np.zeros(n); b[-1] = 1.0
    pi = solve(A, b); pi = np.maximum(pi, 0.0); pi /= pi.sum()
    assert abs(pi.sum() - 1.0) < 1e-9
    stsum = {k: 0.0 for k in ("H","Q","T","mismatch","mismatch_covered","absD","D2",
                              "absD_covered","D2_covered",
                              "phase_cov","phase_corr","neighbor_corr","qn","pS")}
    for c, pv in zip(states, pi):
        if pv == 0: continue
        ss = _freq_stats(c / M, kmax, weights=weights)
        for k in stsum: stsum[k] += pv * ss[k]
    return dict(pi=pi, states=states, n=n,
                min_transition_prob=float(min_trans),
                min_offspring_prob=float(min_offspring), **stsum)


def copying_CQ_Q_bound_check(states_counts, pi, M, kmax, u, delta, weights):
    """Evaluate exact copying drift C_Q from event map and check universal bound."""
    NB = 1 << kmax; K = 4 * NB
    Qs = []; CQs = []
    for c, pv in zip(states_counts, pi):
        if pv == 0: continue
        f = np.asarray(c, float) / M
        ev = coverage_event_ind(f, kmax, weights, delta)
        arr = f.reshape(4, NB); xb = arr.sum(axis=1)
        B = u * (ev.reshape(4, NB).sum(axis=1) - xb)
        partner = np.array([xb[1], xb[0], xb[3], xb[2]])
        CQ = 2.0 * float(np.dot(B, partner))
        Q = 2.0 * (xb[0]*xb[1] + xb[2]*xb[3])
        assert np.all(np.abs(B) <= 2.0 * u * delta * xb + 1e-14)
        assert np.all(np.abs(B) <= 2.0 * u * DELTA_MAX * xb + 1e-14)
        assert abs(CQ) <= 4.0 * u * delta * Q + 1e-14
        assert abs(CQ) <= 4.0 * u * DELTA_MAX * Q + 1e-14
        Qs.append(Q); CQs.append(CQ)
    return float(np.dot(pi, Qs)), float(np.dot(pi, CQs))


def microscopic_pair_drift_bound_check(rng, n_trials=100, n_hap=16):
    """Independent pairwise sum check of |C_Q|<=4*u*deltaMax*Q for random kernels."""
    max_ratio = 0.0
    for _ in range(n_trials):
        bases = np.repeat(np.arange(4), n_hap // 4)
        scores = bases // 2 + rng.integers(0, 3, size=n_hap)
        p = rng.dirichlet(np.ones(n_hap))
        dmax = rng.uniform(0.0, 0.5)
        u = 10 ** rng.uniform(-7, -4)
        h = rng.uniform(-dmax, dmax, size=(n_hap, n_hap))
        q = 0.5 + h
        A = q @ p; B = q.T @ p
        g = u * p * (A - B)
        Bd = np.array([g[bases == b].sum() for b in range(4)])
        xb = np.array([p[bases == b].sum() for b in range(4)])
        Q = 2.0 * (xb[0] * xb[1] + xb[2] * xb[3])
        CQ = 2.0 * (Bd[0] * xb[1] + Bd[1] * xb[0] + Bd[2] * xb[3] + Bd[3] * xb[2])
        assert np.all(np.abs(Bd) <= 2.0 * u * dmax * xb + 1e-14)
        assert abs(CQ) <= 4.0 * u * dmax * Q + 1e-14
        if Q > 1e-12: max_ratio = max(max_ratio, abs(CQ) / (4 * u * dmax * Q))
    return max_ratio


def independent_phase_decomp(f, kmax, u, delta, weights=None):
    """Separately coded coverage-mixture copying drift and focal-neighbour baseline."""
    kmax = int(kmax); NB = 1 << kmax
    if weights is None: weights = m.coverage_weights(m.D_DEFAULT, kmax)
    arr = np.asarray(f, float).reshape(4, NB); arr = arr / arr.sum(); xb = arr.sum(axis=1)
    qmask = arr.sum(axis=0)
    ev = coverage_event_ind(arr.reshape(-1), kmax, weights, delta)
    B = u * (ev.reshape(4, NB).sum(axis=1) - xb)
    p0 = np.array([xb[b] * qmask[m] for b in range(4) for m in range(NB)])
    ev0 = coverage_event_ind(p0, kmax, weights, delta)
    Bind = u * (ev0.reshape(4, NB).sum(axis=1) - xb)
    Qk = np.zeros(kmax + 1)
    for mask in range(NB): Qk[bin(mask).count('1')] += qmask[mask]
    return B, Bind, B - Bind, xb, qmask, Qk, ev, ev0


def independent_generator_operator(f, kmax, mu, u, delta, r, weights=None):
    """Separately written coverage-aware first-order generator including unbiased flux."""
    NB = 1 << kmax; K = 4 * NB
    if weights is None: weights = m.coverage_weights(m.D_DEFAULT, kmax)
    f = np.asarray(f, float).reshape(-1)
    arr = f.reshape(4, NB); out = np.zeros((4, NB))
    ev = coverage_event_ind(f, kmax, weights, delta)
    out += (u * (ev - f)).reshape(4, NB)
    for mask in range(NB):
        col = arr[:, mask].sum()
        out[:, mask] += mu * (col/3.0 - 4.0*arr[:, mask]/3.0)
    for b in range(4):
        for mask in range(NB):
            for j in range(kmax):
                out[b, mask] += (2*mu/3.0)*(arr[b, mask ^ (1 << j)] - arr[b, mask])
    if r > 0 and kmax == 1:
        xb = arr.sum(1); q1 = arr[:, 1].sum()
        for b in range(4):
            for mask in range(2):
                prod = xb[b]*(q1 if mask else 1-q1)
                out[b, mask] += r*(prod - arr[b, mask])
    elif r > 0 and kmax == 2:
        xb = arr.sum(1); q1 = arr[:, 1].sum() + arr[:, 3].sum(); q2 = arr[:, 2].sum() + arr[:, 3].sum()
        for b in range(4):
            for y2 in range(2):
                joint = arr[b, y2 << 1] + arr[b, 1 | (y2 << 1)]
                for y1 in range(2): out[b, y1 | (y2 << 1)] += r*(q1 if y1 else 1-q1)*joint
            for y1 in range(2):
                joint = arr[b, y1] + arr[b, y1 | 2]
                for y2 in range(2): out[b, y1 | (y2 << 1)] += r*(q2 if y2 else 1-q2)*joint
            for y1 in range(2):
                for y2 in range(2): out[b, y1 | (y2 << 1)] -= 2*r*arr[b, y1 | (y2 << 1)]
    return out.reshape(K)


def independent_map_step_mp_full(f, kmax, mu, u, delta, r, weights):
    """Independent mpmath full-state ordered-pair map for high-precision check."""
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    f = [mp.mpf(x) for x in f]
    Etot = [mp.mpf(0)] * K
    for cmask in range(NB):
        wc = mp.mpf(weights[cmask]); umask = (NB - 1) ^ cmask
        for ba in range(4):
            for ma in range(NB):
                a = ba * NB + ma; pa = f[a]
                if pa == 0: continue
                sa = (1 if ba >= 2 else 0) + bin(ma & cmask).count("1")
                for br in range(4):
                    for mr in range(NB):
                        rr = br * NB + mr; pr = f[rr]
                        if pr == 0: continue
                        sr = (1 if br >= 2 else 0) + bin(mr & cmask).count("1")
                        sg = mp.mpf(1) if sa > sr else (mp.mpf(-1) if sa < sr else mp.mpf(0))
                        q = mp.mpf('0.5') + mp.mpf(delta) * sg
                        mc = (ma & cmask) | (mr & umask)
                        c = ba * NB + mc
                        ww = wc * pa * pr
                        Etot[c] += ww * q; Etot[rr] += ww * (1 - q)
    g = [(1 - u) * f[h] + u * Etot[h] for h in range(K)]
    c4 = 1 - 4 * mp.mpf(mu) / 3; mm = mp.mpf(mu) / 3
    g2 = [mp.mpf(0)] * K
    for mask in range(NB):
        col = sum(g[b * NB + mask] for b in range(4))
        for b in range(4):
            g2[b * NB + mask] = c4 * g[b * NB + mask] + mm * col
    a = 2 * mp.mpf(mu) / 3
    g3 = [mp.mpf(0)] * K
    for b in range(4):
        for mp_mask in range(NB):
            z = mp.mpf(0)
            for mask in range(NB):
                diff = bin(mask ^ mp_mask).count("1")
                z += g2[b * NB + mask] * (a ** diff) * ((1 - a) ** (kmax - diff))
            g3[b * NB + mp_mask] = z
    if kmax == 0 or r <= 0:
        return g3
    xb = [sum(g3[b * NB + mask] for mask in range(NB)) for b in range(4)]
    if kmax == 1:
        q1 = sum(g3[b * NB + mask] for b in range(4) for mask in range(2) if mask & 1)
        out = [mp.mpf(0)] * K
        for b in range(4):
            for mask in range(2):
                prod = xb[b] * (q1 if (mask & 1) else (1 - q1))
                out[b * 2 + mask] = (1 - r) * g3[b * 2 + mask] + r * prod
        return out
    qv = [sum(g3[b * NB + mask] for b in range(4) for mask in range(NB) if mask & (1 << j)) for j in range(2)]
    q1, q2 = qv; Pr = (1 - r) ** 2; Pboth = r * r; Pone = r * (1 - r)
    out = [Pr * g3[h] for h in range(K)]
    for b in range(4):
        for y2 in range(2):
            joint = sum(g3[b * 4 + (y1 | (y2 << 1))] for y1 in range(2))
            for y1 in range(2):
                out[b * 4 + (y1 | (y2 << 1))] += Pone * (q1 if y1 else 1 - q1) * joint
        for y1 in range(2):
            joint = sum(g3[b * 4 + (y1 | (y2 << 1))] for y2 in range(2))
            for y2 in range(2):
                out[b * 4 + (y1 | (y2 << 1))] += Pone * (q2 if y2 else 1 - q2) * joint
        for y1 in range(2):
            for y2 in range(2):
                out[b * 4 + (y1 | (y2 << 1))] += Pboth * xb[b] * (q1 if y1 else 1 - q1) * (q2 if y2 else 1 - q2)
    return out


def independent_uncompressed_hp(kmax, mu, u, delta, r, weights, init):
    """Independent full-state mpmath fixed-point solve for uncompressed link check."""
    mp.mp.dps = 50
    K = 4 * (1 << kmax)
    w = [mp.mpf(repr(float(x))) for x in weights]
    mup = mp.mpf(repr(float(mu))); up = mp.mpf(repr(float(u)))
    de = mp.mpf(repr(float(delta))); rp = mp.mpf(repr(float(r)))
    def fun(*z):
        f = list(z) + [mp.mpf(1) - sum(z)]
        out = independent_map_step_mp_full(f, kmax, mup, up, de, rp, w)
        return [out[i] - f[i] for i in range(K - 1)]
    z0 = tuple(mp.mpf(repr(float(x))) for x in init[:-1])
    sol = mp.findroot(fun, z0, tol=mp.mpf('1e-35'), maxsteps=300)
    f = [sol[i] for i in range(K - 1)] + [mp.mpf(1) - sum(sol[i] for i in range(K - 1))]
    out = independent_map_step_mp_full(f, kmax, mup, up, de, rp, w)
    res = max(abs(out[i] - f[i]) for i in range(K))
    NB = 1 << kmax
    arr = [[f[b * NB + m] for m in range(NB)] for b in range(4)]
    xb = [sum(arr[b]) for b in range(4)]; p = xb[2] + xb[3]
    H = 2 * p * (1 - p); Qv = 2 * (xb[0] * xb[1] + xb[2] * xb[3])
    qv = [sum(arr[b][m] for b in range(4) for m in range(NB) if m & (1 << j)) for j in range(kmax)]
    phcov = sum(sum(arr[b][m] for b in range(2, 4) for m in range(NB) if m & (1 << j)) - p * qv[j]
                for j in range(kmax))
    if kmax > 0: phcov /= kmax
    EK = sum(bin(m).count('1') * arr[b][m] for b in range(4) for m in range(NB))
    EK2 = sum(bin(m).count('1') ** 2 * arr[b][m] for b in range(4) for m in range(NB))
    EFK = sum(bin(m).count('1') * arr[b][m] for b in range(2, 4) for m in range(NB))
    varF = p * (1 - p); varK = EK2 - EK * EK
    phcor = mp.mpf(0) if varF <= 0 or varK <= 0 else (EFK - p * EK) / mp.sqrt(varF * varK)
    return dict(freqs=np.array([float(x) for x in f]), pi_total=float(H + Qv),
                phase_cov=float(phcov), phase_corr=float(phcor),
                residual=float(res), success=bool(res < mp.mpf('1e-18')))


def main():
    sim = pd.read_csv(OUT / "stage4_simulation_predictions.tsv", sep="\t")
    pred = pd.read_csv(OUT / "stage4_predictions.tsv", sep="\t")
    budget = pd.read_csv(OUT / "stage4_suppression_budget.tsv", sep="\t")
    th = pd.read_csv(OUT / "stage4_thresholds.tsv", sep="\t")
    el = pd.read_csv(OUT / "stage4_elasticity_validation.tsv", sep="\t")
    conv = pd.read_csv(OUT / "stage4_simulation_convergence.tsv", sep="\t")
    dur = pd.read_csv(OUT / "stage4_duration_validation.tsv", sep="\t")
    rec = pd.read_csv(OUT / "stage4_recombination_sensitivity.tsv", sep="\t")
    det = pd.read_csv(OUT / "stage4_deterministic_limits.tsv", sep="\t")
    sd = pd.read_csv(OUT / "stage4_site_density_bounds.tsv", sep="\t")
    val = pd.read_csv(OUT / "stage4_simulation_validation.tsv", sep="\t")
    mpdf = pd.read_csv(OUT / "stage4_mismatch_phase.tsv", sep="\t")
    raw = pd.read_csv(OUT / "stage4_simulation_replicates.tsv", sep="\t")
    met = json.loads((OUT / "stage4_metrics.json").read_text())
    cw = pd.read_csv(OUT / "stage4_coverage_weights.tsv", sep="\t")
    sld = pd.read_csv(OUT / "stage4_sampling_ld.tsv", sep="\t")
    uncomp = pd.read_csv(OUT / "stage4_deterministic_uncompressed_phase.tsv", sep="\t")
    amp = pd.read_csv(OUT / "stage4_amplification.tsv", sep="\t")
    assert len(sim) == 37 * len(ALLSC) and len(pred) == 37 * len(ALLSC)
    assert len(budget) == 37 * len(LINED) and len(th) == 37 and len(sd) == 21
    assert len(raw) == 37 * len(ALLSC) * 128
    assert len(conv) == 5 * len(ALLSC), len(conv)
    assert len(rec) == 6
    for s in ALLSC:
        sub = pred[pred.scenario == s].sort_values("Nc")
        assert len(sub) == 37 and np.allclose(sub.Nc, NCS, rtol=1e-9)
    assert np.allclose(raw.groupby(["scenario", "Nc"]).size().to_numpy(), 128)

    # prediction consistency and joint bootstrap bands
    assert np.allclose(pred.pi_total, pred.pi_ch + pred.pi_co, rtol=1e-10, atol=1e-15)
    for c in ("pi_ch","pi_co","pi_total","beta_pi_ch","beta_pi_co","beta_pi_total"):
        assert (pred[c+"_lo"] <= pred[c] + 1e-12).all()
        assert (pred[c] <= pred[c+"_hi"] + 1e-12).all()
    assert (pred.pi_ch >= 0).all() and (pred.pi_co >= 0).all() and (pred.pi_total > 0).all()
    sh = pred.pi_ch / pred.pi_total; sco = pred.pi_co / pred.pi_total
    assert (sh * pred.beta_pi_ch + sco * pred.beta_pi_co - pred.beta_pi_total).abs().max() <= 1e-8
    # neutral and unlinked exact recovery
    for sc, kind in (("neutral","neutral"),("neutral_linkage_off","neutral"),("unlinked_biased","direct")):
        sub = pred[pred.scenario == sc].sort_values("Nc")
        for _, rr in sub.iterrows():
            p, e = m.stage2_baseline(kind, float(rr.Nc))
            assert abs(rr.pi_ch - p["pi_ch"]) < 1e-12
            assert abs(rr.pi_co - p["pi_co"]) < 1e-12
            assert abs(rr.pi_total - p["pi_total"]) < 1e-12
            assert abs(rr.beta_pi_total - e["beta_pi_total"]) < 1e-10

    # raw simulation validation vs exact Stage2
    assert val.relative_diff.abs().max() <= 0.10
    assert val.z.abs().max() <= 8.0
    # neutral symmetry checks (correct finite-pop waiting-time averaging)
    for sc in ("neutral", "neutral_linkage_off"):
        sub = pred[pred.scenario == sc]
        assert sub.mean_pS.abs().max() < 1.0
        assert (sub.mean_pS - 0.5).abs().max() < 0.04
        assert (sub.mean_qn - 0.5).abs().max() < 0.04
    # phase correlation bounded and projection zero
    assert mpdf.mean_phase_corr.abs().max() <= 1.0 + 1e-12
    assert mpdf.mean_neighbor_corr.abs().max() <= 1.0 + 1e-12
    ph = pred[pred.scenario == "phase_independent"]
    assert ph.mean_phase_cov.abs().max() < 1e-12
    assert ph.mean_phase_corr.abs().max() < 1e-5
    assert ph.mean_neighbor_corr.abs().max() < 1e-5
    # linkage-off retained-neighbour finite-population control
    lo = pred[pred.scenario == "linkage_off"]
    assert np.allclose(lo.r_phys, 0.5) and np.allclose(lo.r_sim, 0.5)
    assert (lo.r_mode == "max_physical_0.5_compressed_M").all()
    assert (lo.M_sim <= lo.M_actual).all()
    assert SC_FLAGS["linkage_off"][0] == 2 and SC_FLAGS["linkage_off"][1] == 0
    assert (lo.mismatch_density_covered > pred[pred.scenario == "unlinked_biased"].set_index("Nc").loc[lo.Nc].mismatch_density_covered.to_numpy() - 1e-12).mean() > 0.8
    assert (pred.mismatch_density_covered <= pred.mismatch_density_all_sites + 1e-12).all()
    _ms = mpdf[mpdf.scenario == "single_neighbor"].sort_values("Nc")
    _mm = mpdf[mpdf.scenario == "multi_site"].sort_values("Nc")
    _mr = (_mm.mismatch_density_covered.to_numpy() / _ms.mismatch_density_covered.to_numpy())
    assert _mr.min() >= 1.45 and _mr.max() <= 1.53
    nlo = pred[pred.scenario == "neutral_linkage_off"]
    assert np.allclose(nlo.r_phys, 0.5) and np.allclose(nlo.r_sim, 0.5)
    nonlink = pred[~pred.scenario.isin(["linkage_off", "neutral_linkage_off"])]
    assert np.allclose(nonlink.r_phys, m.r_physical(1.0))
    assert (nonlink.r_mode == "physical_recomb_plus_explicit_coverage").all()
    # Phase-independent is not a linkage-off limit; label in metrics
    assert "not a linkage-off limit" in met["model"]["phase_independent_control"]

    # independent Stage2 quadrature check on neutral and unlinked model rows
    ind_rows = []
    for sc, kind in (("neutral","neutral"),("unlinked_biased","direct")):
        sub = sim[sim.scenario == sc].sort_values("Nc")
        for _, rr in sub.iterrows():
            M = 0.2 * float(rr.Nc)
            p_exact, _ = m.stage2_baseline(kind, float(rr.Nc))
            s_eff = 0.0 if kind == "neutral" else m.S0
            H_ind = independent_H_logit_quad(M, s_eff)
            beta = 2.0 * M * m.MU / 3.0
            Q_ind = (1.0 - H_ind) * beta / (2.0 * beta + 1.0)
            T_ind = H_ind + Q_ind
            ind_rows.append(dict(scenario=sc, Nc=float(rr.Nc), H_stored=p_exact["pi_ch"],
                H_independent=H_ind, Q_stored=p_exact["pi_co"], Q_independent=Q_ind,
                total_stored=p_exact["pi_total"], total_independent=T_ind,
                rel_H=(H_ind-p_exact["pi_ch"])/p_exact["pi_ch"],
                rel_Q=(Q_ind-p_exact["pi_co"])/p_exact["pi_co"],
                rel_total=(T_ind-p_exact["pi_total"])/p_exact["pi_total"]))
    inddf = pd.DataFrame(ind_rows)
    inddf.to_csv(OUT / "stage4_independent_stage2_validation.tsv", sep="\t", index=False, float_format="%.12g")
    max_ind = float(inddf[["rel_H","rel_Q","rel_total"]].abs().max().max())
    assert max_ind < 2e-6

    # Exact small-population Markov chains incl. retained-neighbour linkage-off r=0.5
    binp = ensure_bin()
    exact_cases = [
        ("multi_site", 2, 2, .05, .10, m.DELTA, .10, 8101, 4000, 1500),
        ("multi_site", 2, 3, .05, .10, m.DELTA, .10, 8102, 3000, 1500),
        ("single_neighbor", 1, 4, .05, .10, m.DELTA, .10, 8103, 5000, 1500),
        ("linkage_off", 2, 2, .05, .10, m.DELTA, .50, 8104, 5000, 1500),
        ("neutral_linkage_off", 2, 2, .05, .10, 0.0, .50, 8105, 5000, 1500),
    ]
    exrows = []
    exact_chains = {}
    for sc, kmax, M, mu_t, u_t, delta_t, r_t, seed, R, Tgen in exact_cases:
        wloc = m.coverage_weights(1.0, kmax)
        ch = exact_chain(kmax, M, mu_t, u_t, delta_t, r_t, weights=wloc)
        exact_chains[(sc, M)] = (ch, wloc)
        cmd = [str(binp), str(kmax), "0", str(M), repr(mu_t), repr(u_t), repr(delta_t), repr(r_t),
               str(R), repr(Tgen), str(seed), "0.2", "0", "0",
               repr(wloc[0]), repr(wloc[1]), repr(wloc[2]), repr(wloc[3])]
        out = subprocess.check_output(cmd, text=True).strip().splitlines()[0].split()
        vals = [float(x) for x in out]
        st, sh, sq, seT, seH, seQ = vals[0], vals[1], vals[2], vals[14], vals[15], vals[16]
        zT = (st - ch["T"]) / seT; zH = (sh - ch["H"]) / seH; zQ = (sq - ch["Q"]) / seQ
        # means: 0T,1H,2Q,3mism_all,4absD,5D2,6phcov,7phcor,8nbrcor,9qn,10pS,11phcov2,12phcor2,13mism_cov
        # SEs:   14T,15H,16Q,17mism_all,18absD,19D2,20phcov,21phcor,22nbrcor,23qn,24pS,25phcov2,26phcor2,27mism_cov
        zMism = (vals[3] - ch["mismatch"]) / vals[17]
        zMismCov = (vals[13] - ch["mismatch_covered"]) / vals[27]
        zPS = (vals[10] - ch["pS"]) / vals[24]
        zPh = (vals[7] - ch["phase_corr"]) / vals[21] if vals[21] > 0 else 0.0
        zAbsDcov = (vals[28] - ch["absD_covered"]) / vals[30]
        zD2cov = (vals[29] - ch["D2_covered"]) / vals[31]
        exrows.append(dict(scenario=sc, M=M, mu=mu_t, u=u_t, delta=delta_t, r=r_t,
            exact_total=ch["T"], sim_total=st, se_total=seT, z_total=zT,
            exact_H=ch["H"], sim_H=sh, se_H=seH, z_H=zH,
            exact_Q=ch["Q"], sim_Q=sq, se_Q=seQ, z_Q=zQ,
            exact_mismatch=ch["mismatch"], sim_mismatch=vals[3], z_mismatch=zMism,
            exact_mismatch_covered=ch["mismatch_covered"], sim_mismatch_covered=vals[13],
            z_mismatch_covered=zMismCov,
            exact_pS=ch["pS"], sim_pS=vals[10], z_pS=zPS,
            exact_phase_corr=ch["phase_corr"], sim_phase_corr=vals[7], z_phase_corr=zPh,
            exact_absD_covered=ch["absD_covered"], sim_absD_covered=vals[28], z_absD_covered=zAbsDcov,
            exact_D2_covered=ch["D2_covered"], sim_D2_covered=vals[29], z_D2_covered=zD2cov,
            min_transition_prob=ch["min_transition_prob"],
            min_offspring_probability=ch["min_offspring_prob"], n_states=ch["n"]))
        assert abs(zT) <= 2.0 and abs(zH) <= 2.0 and abs(zQ) <= 2.0
        assert abs(zMism) <= 2.0 and abs(zMismCov) <= 2.0 and abs(zPS) <= 2.0
        assert abs(zPh) <= 2.0 and abs(zAbsDcov) <= 2.0 and abs(zD2cov) <= 2.0
        assert 0.0 < ch["min_transition_prob"] <= 1.0
        assert 0.0 < ch["min_offspring_prob"] <= 1.0
        Q_ex, CQ_ex = copying_CQ_Q_bound_check(ch["states"], ch["pi"], M, kmax, u_t, delta_t, wloc)
        assert CQ_ex >= -4.0 * u_t * delta_t * Q_ex - 1e-12
        exrows[-1].update(dict(Q_exact_check=Q_ex, CQ_exact_check=CQ_ex,
                               CQ_bound_margin=CQ_ex + 4.0 * u_t * delta_t * Q_ex))
    exdf = pd.DataFrame(exrows)
    exdf.to_csv(OUT / "stage4_exact_chain_validation.tsv", sep="\t", index=False, float_format="%.12g")
    assert exdf.z_total.abs().max() <= 2.0
    mt_m3 = float(exact_chains[("multi_site", 3)][0]["min_transition_prob"])
    mo_m3 = float(exact_chains[("multi_site", 3)][0]["min_offspring_prob"])
    assert abs(mt_m3 - 6.35065792816137e-15) < 1e-24, mt_m3
    assert abs(mo_m3 - 1.8518518518518505e-5) < 1e-15, mo_m3

    # microscopic pairwise copying-drift bound independent check
    rng = np.random.default_rng(7)
    max_pair_ratio = microscopic_pair_drift_bound_check(rng)

    # phase decomposition: compare model implementation with independent Q_k
    # implementation, check identity B=B_ind+B_assoc, sum B=0; no sign claim.
    decomp_rows = []
    max_res = 0.0; max_sumB = 0.0; max_bassoc = 0.0
    for _ in range(200):
        f = rng.dirichlet(np.ones(16))
        dloc = float(rng.choice([1.0, 20.0, 2000.0]))
        wloc = m.coverage_weights(dloc, 2)
        pdm = m.phase_decomposition(f, 2, u=m.U, delta=m.DELTA, weights=wloc)
        B, Bind, Bassoc, xb, qmask, Qk, ev, ev0 = independent_phase_decomp(f, 2, m.U, m.DELTA, weights=wloc)
        assert np.allclose(pdm["B"], B, atol=1e-14)
        assert np.allclose(pdm["B_ind"], Bind, atol=1e-14)
        assert np.allclose(pdm["B_assoc"], Bassoc, atol=1e-14)
        assert np.allclose(pdm["Qk"], Qk, atol=1e-14)
        assert np.allclose(pdm["event"], ev, atol=1e-14)
        assert np.allclose(pdm["event0"], ev0, atol=1e-14)
        assert min(float(np.min(ev)), float(np.min(ev0))) >= -1e-14
        max_res = max(max_res, float(np.max(np.abs(B - (Bind + Bassoc)))))
        max_sumB = max(max_sumB, abs(float(B.sum())))
        max_bassoc = max(max_bassoc, float(np.max(np.abs(Bassoc))))
    decomp_rows.append(dict(case="random_16state_200_coverage_mixture", n_distributions=200,
        max_abs_identity_residual=max_res, max_abs_sum_B=max_sumB,
        max_abs_B_assoc=max_bassoc, note="coverage-mixture copying; independent ordered-pair implementation; focal-neighbour independent q_y baseline; no sign claim for B_assoc"))
    # phase decomposition on all exact stationary states (pointwise identity)
    exres = 0.0; exsum = 0.0
    for c in exdf.itertuples():
        kmax = int(SC_FLAGS[c.scenario][0]); M = int(c.M)
        ch, wloc = exact_chains[(c.scenario, M)]
        for cc, pv in zip(ch["states"], ch["pi"]):
            if pv == 0: continue
            pdm = m.phase_decomposition(np.asarray(cc, float) / M, kmax, c.u, c.delta, weights=wloc)
            exres = max(exres, abs(pdm["identity_residual"])); exsum = max(exsum, abs(pdm["sum_B"]))
    decomp_rows.append(dict(case="exact_small_chains_all_states", n_distributions=int(sum(exdf.n_states)),
        max_abs_identity_residual=exres, max_abs_sum_B=exsum,
        max_abs_B_assoc=float("nan"), note="pointwise identity on all exact stationary states"))
    # deterministic fixed-point decomposition table
    detdep = []
    for label, kmax, proj, delta in (("neutral_k2",2,0,0.0), ("unlinked_biased",0,0,m.DELTA),
                                     ("single_neighbor",1,0,m.DELTA), ("multi_site",2,0,m.DELTA),
                                     ("phase_independent",2,1,m.DELTA)):
        rr = m.deterministic_generator_fixed_point(kmax, delta=delta, phase_project=bool(proj))
        pdm = m.phase_decomposition(rr["freqs"], kmax, u=m.U, delta=delta,
                                    weights=m.coverage_weights(1.0, kmax))
        for b, nm in enumerate(["A","T","G","C"]):
            detdep.append(dict(scenario=label, base=nm, B=float(pdm["B"][b]),
                B_ind=float(pdm["B_ind"][b]), B_assoc=float(pdm["B_assoc"][b]),
                identity_residual=float(pdm["identity_residual"]), sum_B=float(pdm["sum_B"])))
    pd.DataFrame(decomp_rows).to_csv(OUT / "stage4_phase_decomposition_validation.tsv", sep="\t", index=False, float_format="%.12g")
    pd.DataFrame(detdep).to_csv(OUT / "stage4_phase_decomposition_deterministic.tsv", sep="\t", index=False, float_format="%.12g")
    assert max_res < 1e-13 and max_sumB < 1e-12 and exres < 1e-12
    detdepdf = pd.DataFrame(detdep)
    assert detdepdf[detdepdf.scenario == "neutral_k2"].B.abs().max() < 1e-15

    # Coverage-mixture model definition and conservation/bound checks
    for dloc in (1.0, 20.0, 2000.0):
        wloc = m.coverage_weights(dloc, 2)
        assert abs(sum(wloc) - 1.0) < 1e-14 and min(wloc) >= 0.0
        assert abs(wloc[3] - m.tract_kernel(2.0 * dloc)) < 1e-14
        assert abs(wloc[1] - (m.tract_kernel(dloc) - m.tract_kernel(2.0 * dloc))) < 1e-14
        assert abs(wloc[0] - (1.0 - 2.0 * m.tract_kernel(dloc) + m.tract_kernel(2.0 * dloc))) < 1e-14
    w1 = m.coverage_weights(1.0, 2)
    assert abs(w1[3] - 0.9058432034964455) < 1e-12
    assert abs(m.coverage_weights(20.0, 2)[3] - 0.2457240532034043) < 1e-12
    assert abs(m.coverage_weights(2000.0, 2)[3] - 0.000736816671097987) < 1e-14
    for _ in range(100):
        kmax = int(rng.choice([0, 1, 2])); dloc = float(rng.choice([1.0, 20.0, 2000.0]))
        f = rng.dirichlet(np.ones(4 * (1 << kmax)))
        wloc = m.coverage_weights(dloc, kmax)
        evm = m.coverage_copy_event(f, kmax, wloc, delta=m.DELTA)
        evi = coverage_event_ind(f, kmax, wloc, m.DELTA)
        assert np.allclose(evm, evi, atol=1e-13)
        assert abs(float(evm.sum()) - 1.0) < 1e-12
        assert float(np.min(evm)) >= -1e-14 and float(np.min(evi)) >= -1e-14
        if kmax == 2:
            Mfull = m.copy_event_mask(f, kmax, 3, delta=m.DELTA)
            NB = 4; ns = 4
            scores = np.array([(1 if b >= 2 else 0) + bin(mask).count('1')
                               for b in range(4) for mask in range(NB)], int)
            Cs = np.bincount(scores, weights=f, minlength=ns)
            phi = np.array([Cs[:s].sum() - Cs[s+1:].sum() for s in range(ns)])
            assert np.allclose(Mfull, f * (1.0 + 2.0 * m.DELTA * phi[scores]), atol=1e-13)
    # auditor A00/G11 example: unbiased flux must produce nonnegative A11
    fex = np.zeros(16); fex[0] = 0.5; fex[2 * 4 + 3] = 0.5
    evex = m.coverage_copy_event(fex, 2, m.coverage_weights(1.0, 2), delta=m.DELTA)
    assert float(np.min(evex)) >= 0.0 and evex[0 * 4 + 3] > 0.0
    # coverage-mixture expectation bound on random states
    max_cov_ratio = 0.0
    for _ in range(200):
        f = rng.dirichlet(np.ones(16))
        dloc = float(rng.choice([1.0, 20.0, 2000.0])); wloc = m.coverage_weights(dloc, 2)
        evm = m.coverage_copy_event(f, 2, wloc, delta=m.DELTA)
        arr = f.reshape(4, 4); xb = arr.sum(1); Qr = 2.0 * (xb[0]*xb[1] + xb[2]*xb[3])
        B = m.U * (evm.reshape(4, 4).sum(1) - xb)
        assert np.all(np.abs(B) <= 2.0 * m.U * m.DELTA * xb + 1e-14)
        assert np.all(np.abs(B) <= 2.0 * m.U * DELTA_MAX * xb + 1e-14)
        partner = np.array([xb[1], xb[0], xb[3], xb[2]])
        CQ = 2.0 * float(np.dot(B, partner))
        assert abs(CQ) <= 4.0 * m.U * m.DELTA * Qr + 1e-14
        assert abs(CQ) <= 4.0 * m.U * DELTA_MAX * Qr + 1e-14
        if Qr > 1e-12: max_cov_ratio = max(max_cov_ratio, abs(CQ) / (4*m.U*m.DELTA*Qr))

    # Universal bound on all predictions
    for _, rr in pred.iterrows():
        M = 0.2 * float(rr.Nc)
        assert rr.pi_co >= m.q_collective_lower_bound(M, m.U, DELTA_MAX) - 1e-15
        if rr.scenario not in ("neutral", "neutral_linkage_off"):
            assert rr.pi_co >= m.q_collective_lower_bound(M, m.U, m.DELTA) - 1e-12

    # Phase-independent factor checks
    assert abs(m.phase_factor(0, .3) - 1.0) < 1e-15
    assert abs(m.phase_factor(2, .4) - (1.0 - .4 + .4*.4/2.0)) < 1e-15
    for k in range(1, 10):
        assert abs(m.phase_factor(k, 1.0) - m.phase_factor_all_mismatch(k)) < 1e-12
    assert sd.phase_factor_H1.is_monotonic_decreasing
    assert sd.phase_factor_H1.iloc[-1] < 0.22

    # Universal bound on all predictions and coverage-mixture random states already checked above
    assert max_cov_ratio <= 1.0 + 1e-12

    # Benchmark-level vs conditional anchor-profile threshold assertions
    assert th.benchmark_level_bound_compatible.all()
    assert (~th.anchor_profile_bound_compatible).any()
    # benchmark-only level bound is weak/non-binding
    assert abs(th.benchmark_level_required_u_delta.max() - 4.364e-8) < 2e-10
    assert th.benchmark_level_required_u_fixed_max_delta.max() < m.U * 0.02
    assert th.benchmark_level_required_delta_fixed_u.max() < m.DELTA
    # conditional auxiliary anchor-profile thresholds (explicitly non-universal)
    a1 = th.loc[np.isclose(th.Nc, 1e6)]
    assert abs(a1.anchor_required_delta_fixed_u.iloc[0] - 3.18140362) < 1e-6
    assert abs(a1.anchor_required_u_fixed_max_delta.iloc[0] - 5.0075293e-5) < 1e-10
    assert abs(a1.anchor_required_u_fixed_max_delta_over_calibrated.iloc[0] - 6.36280725) < 1e-5
    assert th.anchor_required_u_delta.max() > 0.0
    assert abs(th.anchor_required_delta_fixed_u.max() - 3.2557332) < 1e-5
    assert abs(th.anchor_required_u_fixed_max_delta_over_calibrated.max() - 6.5114664) < 1e-5
    assert (~th.loc[th.anchor_required_delta_fixed_u > 0, "anchor_required_delta_within_max_bias"]).all()
    assert "NOT benchmark-only" in met["threshold_scope"]

    # Suppression budget assertions
    assert budget.simultaneous_linked.sum() == 0
    req_raw = np.maximum(0.0, 1.0 - m.TARGET_LEVEL / budget.pi_total_unlinked.to_numpy(float))
    assert np.allclose(budget.required_level_suppression.to_numpy(float), req_raw, rtol=1e-10, atol=1e-12)
    b1e6 = budget[np.isclose(budget.Nc, 1e6)]
    raw_unclipped_1e6 = 1.0 - m.TARGET_LEVEL / b1e6.pi_total_unlinked.to_numpy(float)
    assert (raw_unclipped_1e6 < -8.0).all() and (b1e6.required_level_suppression == 0.0).all()
    contained_expected = {"single_neighbor": 13, "multi_site": 12,
                          "phase_independent": 12, "linkage_off": 12}
    interval_counts = {}
    for sc in LINED:
        b = budget[budget.scenario == sc].sort_values("Nc")
        assert b.level_ok_linked.sum() > 0 and b.elasticity_ok_linked.sum() > 0
        assert b.simultaneous_linked.sum() == 0
        assert b.beta_relation_residual.abs().max() <= 3e-4
        assert b.suppression_total_hi.max() < 0.10
        assert (b.anchor_profile_suppression - b.suppression_total).abs().max() > 0.9
        ov = int(b.elasticity_ok_interval.sum())
        cont = int(b.elasticity_contained_interval.sum())
        assert ov == 13
        assert cont == contained_expected[sc]
        assert cont <= ov
        extra = b[b.elasticity_ok_interval & ~b.elasticity_contained_interval]
        assert len(extra) == ov - cont
        if len(extra):
            assert np.allclose(extra.Nc, 1e13)
        interval_counts[sc] = {"overlap": ov, "contained": cont}
    # site density bound independent of k/phase
    assert all(sd.q_bound_independent_of_k)
    # elasticity FD unit check and stored check
    dln = float(np.diff(np.log(NCS))[0])
    for sc in ALLSC:
        sub = el[(el.scenario == sc) & (el.component == "pi_total")].sort_values("Nc")
        assert sub.iloc[2:-2].abs_diff_fd.max() <= 0.05
    assert "z_raw_mc" in el.columns and "raw_mc_is_endpoint" in el.columns
    ert = el[el.component == "pi_total"].copy()
    assert np.isfinite(ert.z_raw_mc).all()
    raw_mc_summary = {}
    for sc in LINED:
        d = ert[ert.scenario == sc].sort_values("Nc").reset_index(drop=True)
        assert np.all(d.raw_mc_is_endpoint.iloc[[0, -1]].to_numpy()) and not np.any(d.raw_mc_is_endpoint.iloc[1:-1].to_numpy())
        z = d.z_raw_mc.to_numpy(float)
        raw_mc_summary[sc] = {"max_abs_z_all": float(np.abs(z).max()),
                              "max_abs_z_interior": float(np.abs(z[2:-2]).max()),
                              "endpoint_first_z": float(z[0]),
                              "endpoint_last_z": float(z[-1])}
    assert abs(raw_mc_summary["single_neighbor"]["max_abs_z_all"] - 3.0338229878645655) < 1e-6
    assert abs(raw_mc_summary["single_neighbor"]["endpoint_last_z"] + 3.0338229878645655) < 1e-6
    assert abs(raw_mc_summary["single_neighbor"]["max_abs_z_interior"] - 2.903251510844375) < 1e-6
    assert raw_mc_summary["multi_site"]["max_abs_z_all"] < 2.5
    assert raw_mc_summary["phase_independent"]["max_abs_z_all"] < 1.8
    assert raw_mc_summary["linkage_off"]["max_abs_z_all"] < 2.3
    assert 3.0 < raw_mc_summary["single_neighbor"]["max_abs_z_all"] < 3.1
    sel13 = ert[(ert.scenario == "single_neighbor") & np.isclose(ert.Nc, 1e13)].iloc[0]
    raw_single_endpoint = {"stored": float(sel13.beta_stored),
                           "raw": float(sel13.beta_raw_mc_fd),
                           "se": float(sel13.se_beta_raw_mc_fd),
                           "z": float(sel13.z_raw_mc)}
    # single-neighbor/neutral recovery as delta=0 deterministic generator limit
    dn1 = m.deterministic_generator_fixed_point(1, delta=0.0)
    assert abs(dn1["pi_ch"] - 0.5) < 1e-10 and abs(dn1["pi_co"] - 0.25) < 1e-10
    # deterministic generator limits with nonzero default recombination
    detd = det.set_index("scenario")
    assert (det.residual < 1e-18).all() and (det.min_prob > 0).all()
    assert (det.marginal_drift_residual < 1e-18).all()
    det_max_residual = float(det.residual.max())
    assert det_max_residual <= 2.21e-21, det_max_residual
    assert abs(det_max_residual - 2.19957020294e-21) < 1e-24, det_max_residual
    assert np.allclose(det.r_used, m.r_physical(1.0))
    assert abs(detd.loc["neutral_k2","pi_total"] - 0.75) < 1e-10
    assert abs(detd.loc["unlinked_biased","pi_total"] - 0.50109423392968) < 1e-10
    assert abs(detd.loc["single_neighbor","pi_total"] - 0.50109542870154) < 1e-9
    assert abs(detd.loc["multi_site","pi_total"] - 0.50109662371742) < 1e-9
    assert abs(detd.loc["phase_independent","pi_total"] - 0.50109663095346) < 1e-9
    phd = detd.loc["phase_independent"]
    assert phd.product_independence_residual < 1e-15
    assert phd.neighbor_drift_residual < 1e-18
    assert phd.full_L_residual < 1e-10

    # Mechanistic per-mask collective decomposition validation
    wdef = m.coverage_weights(1.0, 2)
    fex = np.zeros(16); fex[0 * 4 + 3] = 0.7; fex[2 * 4 + 0] = 0.3
    cdex = m.collective_decomposition(fex, 2, u=m.U, delta=m.DELTA, weights=wdef)
    expected_G = 2.0 * m.U * m.DELTA * 0.3 * 0.7
    assert abs(cdex["B_C"][0][2] - expected_G) < 1e-18
    assert abs(cdex["B_C"][1][2]) < 1e-18 and abs(cdex["B_C"][2][2]) < 1e-18
    assert abs(cdex["B_C"][3][2] + expected_G) < 1e-18
    assert np.allclose(cdex["B"], np.asarray(wdef) @ cdex["B_C"], atol=1e-15)
    assert abs(cdex["B_sum"]) < 1e-15
    # Central d_F=0 (GC-conserving) phase case: A11/T00 both W-class; no class drift
    # but phase-linked within-class identity copying changes Q_co with sign set by
    # which identity carries the higher-neighbour-score phase relative to frequency imbalance.
    fdt = np.zeros(16); fdt[0 * 4 + 3] = 0.7; fdt[1 * 4 + 0] = 0.3   # 70% A11, 30% T00
    cddt = m.collective_decomposition(fdt, 2, u=m.U, delta=m.DELTA, weights=wdef)
    expected_CQ_dt = -4.6934492260872976e-7
    assert np.allclose(cddt["Bp_C"], 0.0, atol=1e-18)
    assert abs(cddt["Bp"]) < 1e-18 and abs(cddt["Bp_direct"]) < 1e-18
    assert abs(cddt["B_C"][0][0]) < 1e-18 and abs(cddt["B_C"][0][1]) < 1e-18
    assert abs(cddt["B_C"][1][0] - expected_G) < 1e-18
    assert abs(cddt["B_C"][1][1] + expected_G) < 1e-18
    assert abs(cddt["CQ_C"][0]) < 1e-18
    expected_CQ_mask = 2.0 * expected_G * (0.3 - 0.7)
    assert np.allclose(cddt["CQ_C"][1:], expected_CQ_mask, atol=1e-18)
    assert abs(cddt["CQ"] - expected_CQ_dt) < 1e-16
    assert abs(cddt["CQ_direct"]) < 1e-18
    assert abs(cddt["CQ_collective"] - expected_CQ_dt) < 1e-16
    # swap phase-associated identity frequencies: B_A direction unchanged, C_Q reverses sign
    fdt2 = np.zeros(16); fdt2[0 * 4 + 3] = 0.3; fdt2[1 * 4 + 0] = 0.7  # 30% A11, 70% T00
    cddt2 = m.collective_decomposition(fdt2, 2, u=m.U, delta=m.DELTA, weights=wdef)
    assert np.allclose(cddt2["Bp_C"], 0.0, atol=1e-18)
    assert abs(cddt2["B_C"][1][0] - expected_G) < 1e-18
    assert abs(cddt2["CQ"] + expected_CQ_dt) < 1e-16
    assert abs(cddt2["CQ_collective"] - cddt2["CQ"]) < 1e-18
    assert cddt["CQ"] < 0 < cddt2["CQ"]
    coll_rows = []
    for cm, nm in enumerate(["focal_only", "left_only", "right_only", "both_flanks"]):
        rel = "direct_positive" if cm == 0 else ("cancel_zero" if abs(cdex["B_C"][cm][2]) < 1e-18 else ("oppose_reverse" if cdex["B_C"][cm][2] < 0 else "reinforce"))
        coll_rows.append(dict(case="example_A11_G00", mask=nm, weight=float(wdef[cm]),
            B_A=float(cdex["B_C"][cm][0]), B_T=float(cdex["B_C"][cm][1]),
            B_G=float(cdex["B_C"][cm][2]), B_C=float(cdex["B_C"][cm][3]),
            B_p=float(cdex["Bp_C"][cm]), C_Q=float(cdex["CQ_C"][cm]),
            absD_mask=float(cdex["absD_C"][cm]), D2_mask=float(cdex["D2_C"][cm]),
            classification_G=rel))
    for case_lab, cdx, cls in (
        ("example_A11_T00_70_30", cddt, "dF0_within_class_loss_A_common"),
        ("example_A11_T00_30_70", cddt2, "dF0_within_class_gain_A_rare")):
        for cm, nm in enumerate(["focal_only", "left_only", "right_only", "both_flanks"]):
            coll_rows.append(dict(case=case_lab, mask=nm, weight=float(wdef[cm]),
                B_A=float(cdx["B_C"][cm][0]), B_T=float(cdx["B_C"][cm][1]),
                B_G=float(cdx["B_C"][cm][2]), B_C=float(cdx["B_C"][cm][3]),
                B_p=float(cdx["Bp_C"][cm]), C_Q=float(cdx["CQ_C"][cm]),
                absD_mask=float(cdx["absD_C"][cm]), D2_mask=float(cdx["D2_C"][cm]),
                classification_G=cls))
    # deterministic multi-site fixed point per-mask table
    rrdet = m.deterministic_generator_fixed_point(2, delta=m.DELTA, phase_project=False)
    cddet = m.collective_decomposition(rrdet["freqs"], 2, u=m.U, delta=m.DELTA, weights=wdef)
    for cm, nm in enumerate(["focal_only", "left_only", "right_only", "both_flanks"]):
        coll_rows.append(dict(case="det_multi_site", mask=nm, weight=float(wdef[cm]),
            B_A=float(cddet["B_C"][cm][0]), B_T=float(cddet["B_C"][cm][1]),
            B_G=float(cddet["B_C"][cm][2]), B_C=float(cddet["B_C"][cm][3]),
            B_p=float(cddet["Bp_C"][cm]), C_Q=float(cddet["CQ_C"][cm]),
            absD_mask=float(cddet["absD_C"][cm]), D2_mask=float(cddet["D2_C"][cm]),
            classification_G="direct_positive" if cm == 0 else "collective_mixture"))
    pd.DataFrame(coll_rows).to_csv(OUT / "stage4_collective_decomposition.tsv", sep="\t", index=False, float_format="%.12g")
    max_coll_res = 0.0; max_cq_res = 0.0
    rngc = np.random.default_rng(11)
    for _ in range(200):
        ff = rngc.dirichlet(np.ones(16)); dd = float(rngc.choice([1.0, 20.0, 2000.0]))
        ww = np.asarray(m.coverage_weights(dd, 2))
        cd = m.collective_decomposition(ff, 2, u=m.U, delta=m.DELTA, weights=ww)
        pdm = m.phase_decomposition(ff, 2, u=m.U, delta=m.DELTA, weights=ww)
        assert np.allclose(cd["B"], ww @ cd["B_C"], atol=1e-14)
        assert np.allclose(cd["B"], pdm["B"], atol=1e-14)
        assert abs(cd["CQ"] - float(ww @ cd["CQ_C"])) < 1e-13
        assert abs(cd["Bp"] - float(ww @ cd["Bp_C"])) < 1e-13
        arr = ff.reshape(4, 4); xb = arr.sum(1); partner = np.array([xb[1], xb[0], xb[3], xb[2]])
        cq_direct = 2.0 * float(np.dot(cd["B"], partner))
        assert abs(cd["CQ"] - cq_direct) < 1e-13
        assert np.allclose(cd["B_collective"], cd["B"] - cd["B_direct"], atol=1e-15)
        max_coll_res = max(max_coll_res, abs(cd["B"] - (cd["B_direct"] + cd["B_collective"])).max())
        max_cq_res = max(max_cq_res, abs(cd["CQ"] - cq_direct))

    # Uncompressed deterministic equilibrium validation at high precision
    assert uncomp["success"].all()
    assert (uncomp["residual"] < 1e-18).all()
    u_lo = uncomp[uncomp.scenario == "linkage_off"].iloc[0]
    assert np.isfinite(u_lo.r_used) and u_lo.r_used == 0.5
    assert abs(u_lo.phase_corr - 4.21933e-9) < 1e-13  # independent auditor value
    # independent full-state mpmath solve from float initial
    init_hp = m.deterministic_map_fixed_point(2, m.MU, m.U, m.DELTA, 0.5, weights=m.coverage_weights(1.0, 2))["freqs"]
    indep_un = independent_uncompressed_hp(2, m.MU, m.U, m.DELTA, 0.5, m.coverage_weights(1.0, 2), init_hp)
    assert indep_un["success"] and indep_un["residual"] < 1e-18
    rel_lo = abs(indep_un["phase_corr"] - u_lo.phase_corr) / max(abs(u_lo.phase_corr), 1e-300)
    assert rel_lo < 1e-9, rel_lo
    assert abs(indep_un["pi_total"] - u_lo.pi_total) / u_lo.pi_total < 1e-9

    # Coverage-class and sampling-LD validation
    assert len(cw) == 9 and len(sld) == 37 * len(ALLSC) and len(uncomp) == 3
    assert np.allclose(cw.K_2d, [m.tract_kernel(2.0 * d) for d in cw.d_bp], rtol=1e-12)
    assert np.allclose(cw.K_d, [m.tract_kernel(d) for d in cw.d_bp], rtol=1e-12)
    assert np.allclose(cw.w0_k2 + 2.0 * cw.wL_k2 + cw.wBoth_k2, 1.0, atol=1e-14)
    assert (cw[["w0_k2", "wL_k2", "wR_k2", "wBoth_k2", "w0_k1", "wOne_k1"]] >= -1e-15).all().all()
    assert (sld.sampling_rms_cov >= -1e-18).all()
    assert (sld.rms_phase_cov + 1e-14 >= sld.mean_phase_cov.abs()).all()
    assert (sld.rms_phase_corr + 1e-14 >= sld.mean_phase_corr.abs()).all()
    for sc in ("neutral", "neutral_linkage_off", "unlinked_biased", "phase_independent"):
        assert sld[sld.scenario == sc].det_phase_cov.abs().max() < 1e-15
        assert sld[sld.scenario == sc].det_phase_corr.abs().max() < 1e-15
    # Retain and validate deterministic compressed-baseline convergence across the whole grid
    assert "det_success" in sld.columns and "det_residual" in sld.columns
    assert sld.det_success.all()
    max_det_residual = float(sld.det_residual.max())
    assert max_det_residual < 1e-16, max_det_residual
    lo4 = sld[(sld.scenario == "linkage_off") & np.isclose(sld.Nc, 1e4)].iloc[0]
    assert lo4.det_success and lo4.det_residual < 1e-16
    assert abs(lo4.det_phase_corr - 8.43861e-9) < 1e-14  # independent auditor value
    pr4 = pred[(pred.scenario == "linkage_off") & np.isclose(pred.Nc, 1e4)].iloc[0]
    w4 = list(m.coverage_weights(1.0, 2))  # exact weights; rounded table columns sum to 1 only to ~4e-13
    init4 = m.deterministic_map_fixed_point(2, float(pr4.mu_sim), float(pr4.u_sim),
        float(pr4.delta), float(pr4.r_sim), weights=w4)["freqs"]
    indep_c4 = independent_uncompressed_hp(2, float(pr4.mu_sim), float(pr4.u_sim),
        float(pr4.delta), float(pr4.r_sim), w4, init4)
    assert indep_c4["success"] and indep_c4["residual"] < 1e-18
    rel_c4 = abs(indep_c4["phase_corr"] - lo4.det_phase_corr) / max(abs(lo4.det_phase_corr), 1e-300)
    assert rel_c4 < 1e-12, rel_c4
    # amplification separation: level benchmark vs conditional auxiliary anchor
    assert len(amp) == 8 and set(amp.scenario) == set(LINED)
    assert np.isfinite(amp[["level_local_ratio","level_global_ratio",
                            "anchor_local_ratio","anchor_global_ratio"]].to_numpy()).all()
    am8 = amp[(amp.scenario == "multi_site") & np.isclose(amp.Nc, 1e8)].iloc[0]
    assert abs(am8.level_local_ratio - 54.6878564379) < 1e-4
    assert abs(am8.anchor_local_ratio - 76.8863898635) < 1e-4
    am6 = amp[np.isclose(amp.Nc, 1e6)]
    assert (am6.required_level_suppression == 0.0).all()
    assert (am6.anchor_profile_suppression > 0.9).all()
    lo13 = sld[(sld.scenario == "linkage_off") & np.isclose(sld.Nc, 1e13)].iloc[0]
    nl13 = sld[(sld.scenario == "neutral_linkage_off") & np.isclose(sld.Nc, 1e13)].iloc[0]
    assert np.isfinite(lo13.det_phase_corr) and np.isfinite(lo13.sampling_rms_cov)
    assert lo13.det_phase_corr > 0 and lo13.sampling_rms_cov > 0
    assert np.isfinite(nl13.rms_phase_cov) and nl13.det_phase_cov == 0.0
    assert abs(u_lo.phase_cov) < 1e-10
    # independent generator root (separately coded operator, least_squares)
    rr_det = m.deterministic_generator_fixed_point(2, delta=m.DELTA, phase_project=False)
    f_ind = rr_det["freqs"]
    ind_resid = float(np.max(np.abs(independent_generator_operator(f_ind, 2, m.MU, m.U, m.DELTA, m.r_physical(1.0)))))
    assert ind_resid < 1e-18
    # independent fixed point via time integration of separately coded generator
    r0 = m.r_physical(1.0)
    def rhs_ode(t, y):
        ff = np.concatenate([y, [1.0 - np.sum(y)]])
        return 1e6 * independent_generator_operator(ff, 2, m.MU, m.U, m.DELTA, r0)[:-1]
    solode = solve_ivp(rhs_ode, [0.0, 1e3], np.ones(15) / 16.0, method="BDF",
                       rtol=1e-10, atol=1e-14)
    assert solode.success
    f_ode = np.concatenate([solode.y[:, -1], [1.0 - np.sum(solode.y[:, -1])]])
    arr_ode = f_ode.reshape(4, 4); xb_ode = arr_ode.sum(1); p_ode = xb_ode[2] + xb_ode[3]
    T_ode = 2*p_ode*(1-p_ode) + 2*(xb_ode[0]*xb_ode[1] + xb_ode[2]*xb_ode[3])
    ode_resid = float(np.max(np.abs(independent_generator_operator(f_ode, 2, m.MU, m.U, m.DELTA, r0))))
    assert ode_resid < 1e-18
    assert abs(T_ode - detd.loc["multi_site","pi_total"]) < 1e-10

    # convergence and duration
    assert conv[conv.z_diff.notna()].z_diff.abs().max() <= 4.0
    assert conv[conv.z_diff_suppression.notna()].z_diff_suppression.abs().max() <= 4.0
    assert dur.z_diff.abs().max() <= 4.0
    assert len(rec) == 6
    # seed audit for primary simulations
    total_streams = 37 * len(ALLSC) * 128; seen = set()
    A = 0x9e3779b97f4a7c15; mask = (1 << 64) - 1
    for i in range(37):
        for j in range(len(ALLSC)):
            base = splitmix64(1000003 * (1000 * i + j + 1) + 17)
            for rr in range(128):
                sd_rep = splitmix64(base ^ ((A * (rr + 1)) & mask))
                seen.add(sd_rep)
    assert len(seen) == total_streams
    out = {
        "all_checks_passed": True,
        "independent_stage2_validation": {"rows": len(inddf), "max_relative_error": max_ind},
        "exact_chain_validation": exdf.to_dict(orient="records"),
        "exact_chain_min_transition": {
            "multi_site_M3_min_transition_probability": mt_m3,
            "multi_site_M3_min_offspring_probability": mo_m3,
            "definition": "min_transition_probability is minimum positive entry of full aggregate Wright-Fisher transition matrix P[i,j] for M=3 multi-site states; min_offspring_probability separately is minimum single-offspring haplotype probability in event map",
            "all_positive_no_clipping": True},
        "deterministic_limits_validation": {
            "max_residual": det_max_residual,
            "stated_bound": "<=2.20e-21",
            "all_positive_min_prob": bool((det.min_prob > 0).all())},
        "budget_required_formula": {
            "formula": "required_level_suppression=max(0, 1 - 0.01643/U_ex(Nc))",
            "Nc1e6_unclipped_values_negative": [float(x) for x in raw_unclipped_1e6],
            "Nc1e6_required_values_zero": True,
            "max_abs_formula_residual": float(np.max(np.abs(budget.required_level_suppression.to_numpy(float) - req_raw)))},
        "elasticity_interval_containment": {
            "counts": interval_counts,
            "note": "elasticity_ok_interval means interval overlaps [0,0.1]; strict containment is 13 single, 12 multi_site, 12 phase_independent, 12 linkage_off; overlap is not containment"},
        "elasticity_raw_mc_validation": {
            "summary": raw_mc_summary,
            "single_neighbor_Nc1e13": raw_single_endpoint,
            "note": "raw MC FD elasticity is noisy; single-neighbor Nc1e13 endpoint differs by 3.03 raw SE; explicitly assessed and asserted, not claimed as raw consistency; calibrated FD agreement separate"},
        "microscopic_pair_drift_bound": {"max_|CQ|/(4*u*deltaMax*Q)": float(max_pair_ratio)},
        "phase_decomposition": {"random_max_identity_residual": max_res,
            "exact_states_max_identity_residual": exres,
            "note": "B_ind uses neighbour-count distribution Q_k and phase-dependent baseline phi0; B_assoc has no universal sign"},
        "collective_decomposition": {"example_G_mask_drifts": [float(cdex["B_C"][i][2]) for i in range(4)],
            "example_expected_G": float(expected_G), "max_identity_residual": float(max_coll_res),
            "max_CQ_residual": float(max_cq_res),
            "example_A11_T00_70_30_CQ": float(cddt["CQ"]),
            "example_A11_T00_30_70_CQ": float(cddt2["CQ"]),
            "example_A11_T00_70_30_Bp_C": [float(x) for x in cddt["Bp_C"]],
            "example_A11_T00_70_30_B_A_masks": [float(x) for x in cddt["B_C"][:,0]],
            "example_A11_T00_70_30_CQ_masks": [float(x) for x in cddt["CQ_C"]],
            "note": "per-mask B_b^C, C_Q^C and collective increments validated; A11/G00 example shows +,0,0,- G class drift; d_F=0 A11/T00 shows zero class drift and negative/positive C_Q depending on frequency imbalance"},
        "uncompressed_linkage_off_hp": {"table_pi_total": float(u_lo.pi_total),
            "table_phase_corr": float(u_lo.phase_corr), "independent_pi_total": float(indep_un["pi_total"]),
            "independent_phase_corr": float(indep_un["phase_corr"]),
            "independent_residual": float(indep_un["residual"]),
            "relative_phase_corr_diff": float(rel_lo)},
        "simulation_validation": met["simulation_validation"],
        "thresholds": met["thresholds"],
        "convergence": {"rows": len(conv), "max_abs_z_total": float(conv[conv.z_diff.notna()].z_diff.abs().max()),
                        "max_abs_z_suppression": float(conv[conv.z_diff_suppression.notna()].z_diff_suppression.abs().max())},
        "duration": {"rows": len(dur), "max_abs_z": float(dur.z_diff.abs().max())},
        "recombination_sensitivity": {"rows": len(rec), "r_phys_min": float(rec.r_phys.min()),
            "r_phys_max": float(rec.r_phys.max()), "suppression_min": float(rec.suppression_vs_exact_unlinked.min()),
            "suppression_max": float(rec.suppression_vs_exact_unlinked.max()),
            "mismatch_all_sites_d2000": float(rec[rec.d_bp == 2000.0].mean_mismatch_all_sites.max()),
            "mismatch_covered_d2000": float(rec[rec.d_bp == 2000.0].mean_mismatch_covered.max())},
        "primary_seed_audit": {"streams": total_streams, "unique": len(seen)},
        "bootstrap": {"draws": 256,
                      "joint_HQ_resample_and_total_elasticity": True},
        "independent_generator_ode": {"method": "solve_ivp_BDF_from_uniform", "T": float(T_ode),
            "residual": ode_resid, "matches_deterministic_multi_within_1e-10": True},
        "sampling_ld_validation": {
            "linkage_off_Nc1e13_mean_phase_cov": float(lo13.mean_phase_cov),
            "linkage_off_Nc1e13_rms_phase_cov": float(lo13.rms_phase_cov),
            "linkage_off_Nc1e13_det_phase_cov_compressed": float(lo13.det_phase_cov),
            "linkage_off_Nc1e13_det_phase_corr_compressed": float(lo13.det_phase_corr),
            "linkage_off_Nc1e13_sampling_rms_cov": float(lo13.sampling_rms_cov),
            "linkage_off_Nc1e13_mean_phase_corr": float(lo13.mean_phase_corr),
            "linkage_off_Nc1e13_rms_phase_corr": float(lo13.rms_phase_corr),
            "linkage_off_uncompressed_phase_cov": float(u_lo.phase_cov),
            "linkage_off_uncompressed_phase_corr": float(u_lo.phase_corr),
            "neutral_linkage_off_Nc1e13_rms_phase_cov_pure_sampling": float(nl13.rms_phase_cov),
            "neutral_linkage_off_Nc1e13_rms_phase_corr_pure_sampling": float(nl13.rms_phase_corr),
            "max_sampling_rms_cov_linkage_off": float(sld[sld.scenario == "linkage_off"].sampling_rms_cov.max()),
            "max_rms_phase_cov_neutral_linkage_off": float(sld[sld.scenario == "neutral_linkage_off"].rms_phase_cov.max()),
            "det_all_success": bool(sld.det_success.all()),
            "max_det_residual": max_det_residual,
            "linkage_off_Nc1e4_det_phase_corr": float(lo4.det_phase_corr),
            "linkage_off_Nc1e4_independent_phase_corr": float(indep_c4["phase_corr"]),
            "linkage_off_Nc1e4_relative_diff": float(rel_c4),
            "linkage_off_Nc1e4_independent_residual": float(indep_c4["residual"]),
            "coverage_weights_d1": m.coverage_weights(1.0, 2)},
        "amplification": {"level_vs_anchor_note": "level ratios use required_level_suppression; anchor ratios use conditional auxiliary anchor_profile_suppression; at Nc=1e8 multi local level ratio is 54.69 vs anchor 76.89; anchor is not necessary for diagnostic benchmarks",
            "multi_Nc1e8_level_local_ratio": float(am8.level_local_ratio),
            "multi_Nc1e8_anchor_local_ratio": float(am8.anchor_local_ratio),
            "Nc1e6_level_requirement_zero": True},
    }
    def san(o):
        if isinstance(o, dict): return {k: san(v) for k, v in o.items()}
        if isinstance(o, (list, tuple, np.ndarray, pd.Series)): return [san(v) for v in o]
        if isinstance(o, (np.floating, float)) and not math.isfinite(float(o)): return None
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    (OUT / "stage4_validation.json").write_text(json.dumps(san(out), indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("exact_chain_validation","simulation_validation","thresholds")}, indent=2))


if __name__ == "__main__":
    main()
