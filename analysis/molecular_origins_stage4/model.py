#!/usr/bin/env python3
"""Stage 4 collective tract model and analytic bounds.

Minimal tract: four-nucleotide focal site + kmax=0,1,2 neighboring W/S sites
(flanking left/right for kmax=2).  State h=(b,y1,...,yk), covered-mask score
S_C=F_b+sum_{j in C} y_j where F_b=I(b in {G,C}).  Conditional on focal
coverage, masks C have weights w0,wL,wR,wB from K(d),K(2d).  In a tract event an
ordered donor/recipient pair (a,r) replaces recipient covered alleles by donor
covered alleles with probability q_C(a,r)=1/2+delta*sgn(S_C(a)-S_C(r)); otherwise
the recipient is unchanged.  The expected event map M_C includes BOTH the
unbiased 1/2 replacement flux and the directional term (the unbiased term does
not cancel for partial coverage); the one-generation map is
    g = (1-u) p + u * sum_C w_C M_C(p),
which is nonnegative for delta<=1/2 without clipping, and the first-order
generator copy term is u*(sum_C w_C M_C(p)-p).  Mutation: focal JC (mu/3 to
each other base); neighbor symmetric W/S flip a=2mu/3.  Recombination uses the
physical crossover probability r_phys(d) only: explicit coverage masks encode
tract uncoupling, avoiding double counting of the Stage 3 tract-mixture
uncoupling term; interval breaks mix to product marginals across broken
intervals.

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
    """Stage 3 tract-mixture recombination/uncoupling (retained for reference only;
    Stage 4 coverage model uses r_physical to avoid double counting)."""
    return s3.r_effective(d, r_bp, u)


def coverage_weights(d=D_DEFAULT, kmax=2):
    """Coverage-class probabilities conditional on a tract event covering focal.

    K(d)=P(tract reaches site at distance d); conditional on focal covered:
      kmax=0: [1,0,0,0]
      kmax=1: [1-K(d), K(d), 0, 0]  (one flank at distance d)
      kmax=2: both flanks +-d covered with probability K(2d);
              exactly one covered with probability K(d)-K(2d) each;
              focal only with probability 1-2K(d)+K(2d).
    Returns [w_none, w_left(bit0 only), w_right(bit1 only), w_both].
    """
    d = float(d); kmax = int(kmax)
    kd = tract_kernel(d)
    if kmax == 0:
        return [1.0, 0.0, 0.0, 0.0]
    if kmax == 1:
        return [1.0 - kd, kd, 0.0, 0.0]
    k2 = tract_kernel(2.0 * d)
    w0 = 1.0 - 2.0 * kd + k2
    w1 = kd - k2
    # numerical guards only (mixture exponential identity keeps these nonneg)
    if w0 < 0 and w0 > -1e-14: w0 = 0.0
    if w1 < 0 and w1 > -1e-14: w1 = 0.0
    if min(w0, w1, k2) < -1e-12:
        raise ValueError(f"negative coverage weight d={d}: {w0},{w1},{k2}")
    ws = [max(0.0, w0), max(0.0, w1), max(0.0, w1), max(0.0, k2)]
    z = sum(ws)
    return [u / z for u in ws]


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
    """Target-specific necessary thresholds from the Q_co lower bound and T>=Q_co.

    The target ``T_target`` must be supplied explicitly.  Applying this to the
    diagnostic level 0.01643 or to an auxiliary control-anchored target profile
    is a conditional necessary condition, not a universal rescue requirement.
    """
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

def project_product(freqs, kmax):
    """Project haplotype frequencies to focal x independent neighbour marginals."""
    kmax = int(kmax); NB = 1 << kmax
    arr = np.asarray(freqs, float).reshape(4, NB)
    xb = arr.sum(axis=1); q = np.zeros(kmax)
    for j in range(kmax):
        q[j] = sum(arr[:, m].sum() for m in range(NB) if m & (1 << j))
    out = np.zeros((4, NB))
    for b in range(4):
        for m in range(NB):
            p = 1.0
            for j in range(kmax):
                p *= q[j] if (m & (1 << j)) else (1.0 - q[j])
            out[b, m] = xb[b] * p
    return out.reshape(-1)


def copy_event_mask(freqs, kmax, cmask, delta=DELTA):
    """Exact expected haplotype distribution after one covered-mask copy event.

    Ordered donor/recipient pair (a,r) replaces recipient covered alleles with
    donor covered alleles with probability q(a,r)=1/2+delta*sgn(S_C(a)-S_C(r));
    otherwise the recipient is unchanged.  This includes BOTH the unbiased
    1/2 replacement flux and the directional term (the unbiased term does not
    cancel for partial coverage).  M_C(h) = sum_{a,r} p_a p_r
    [q(a,r) 1_{c=h} + (1-q(a,r)) 1_{r=h}], evaluated in O(K) grouped form and
    nonnegative for 0<=delta<=1/2, sum_h M_C(h)=1.
    """
    kmax = int(kmax); NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    f = np.asarray(freqs, float).reshape(-1); f = f / f.sum()
    cmask = int(cmask) & (NB - 1); umask = (NB - 1) ^ cmask
    Xcov = np.zeros(K); cond = np.zeros((NB, ns))
    for b in range(4):
        Fb = 1 if b >= 2 else 0
        for m in range(NB):
            h = b * NB + m; pr = f[h]
            ukey = b * NB + (m & cmask); v = m & umask
            sc = Fb + bin(m & cmask).count("1")
            Xcov[ukey] += pr; cond[v, sc] += pr
    Xunc = cond.sum(axis=1)
    tot = cond.sum(axis=0)
    phi = np.array([tot[:s].sum() - tot[s + 1:].sum() for s in range(ns)])
    M = np.zeros(K)
    for b in range(4):
        Fb = 1 if b >= 2 else 0
        for m in range(NB):
            h = b * NB + m; pr = f[h]
            ukey = b * NB + (m & cmask); v = m & umask
            sc = Fb + bin(m & cmask).count("1")
            Q = 0.0
            for s0 in range(ns):
                if sc > s0: Q += cond[v, s0]
                elif sc < s0: Q -= cond[v, s0]
            gain = Xcov[ukey] * (0.5 * Xunc[v] + delta * Q)
            retain = pr * (0.5 + delta * phi[sc])
            M[h] = gain + retain
    return M


def coverage_copy_event(freqs, kmax, weights=None, d=D_DEFAULT, delta=DELTA):
    """Coverage-mixture expected haplotype distribution after one copy event."""
    kmax = int(kmax)
    if weights is None: weights = coverage_weights(d, kmax)
    NB = 1 << kmax
    f = np.asarray(freqs, float).reshape(-1)
    out = np.zeros_like(f)
    for cmask in range(NB):
        if cmask < len(weights) and weights[cmask] != 0.0:
            out += float(weights[cmask]) * copy_event_mask(f, kmax, cmask, delta=delta)
    return out


def phase_decomposition(freqs, kmax, u=U, delta=DELTA, weights=None, d=D_DEFAULT):
    """Exact coverage-mixture copying drift and focal-neighbour baseline split.

    Actual focal drift B_b=u*[sum_C w_C M_C(f)] focal marginal minus x_b,
    using the full microscopic event map including the unbiased half flux.
    Baseline p0_{b,y}=x_b*q_y keeps focal and joint neighbour marginals;
    B_ind uses the same event map at p0.  For fully covered mask this reduces to
    2u*delta*x_b*sum_k Q_k*phi0_{F_b+k} with Q_k the neighbour-count marginal
    and phi0 evaluated from the phase-independent baseline (phi itself depends
    on phase).  B_assoc=B-B_ind has no universal sign.
    """
    kmax = int(kmax); NB = 1 << kmax
    if weights is None: weights = coverage_weights(d, kmax)
    f = np.asarray(freqs, float).reshape(-1); sf = f.sum()
    if sf <= 0: raise ValueError("nonpositive total mass")
    f = f / sf
    arr = f.reshape(4, NB); xb = arr.sum(axis=1); qmask = arr.sum(axis=0)
    ev = coverage_copy_event(f, kmax, weights, delta=delta)
    B = u * (ev.reshape(4, NB).sum(axis=1) - xb)
    p0 = np.array([xb[b] * qmask[m] for b in range(4) for m in range(NB)])
    ev0 = coverage_copy_event(p0, kmax, weights, delta=delta)
    B_ind = u * (ev0.reshape(4, NB).sum(axis=1) - xb)
    B_assoc = B - B_ind
    Qk = np.zeros(kmax + 1)
    for m in range(NB): Qk[bin(m).count("1")] += qmask[m]
    return dict(xb=xb, qmask=qmask, Qk=Qk, weights=np.asarray(weights, float),
                event=ev, event0=ev0, B=B, B_ind=B_ind, B_assoc=B_assoc,
                sum_B=float(B.sum()), identity_residual=float(np.max(np.abs(B - (B_ind + B_assoc)))))


def generator_operator(freqs, kmax, mu=MU, u=U, delta=DELTA, r=0.0, weights=None, d=D_DEFAULT):
    """First-order diffusion-limit generator L f with coverage-dependent copying.

    Copying contribution is u*delta*sum_C w_C D_C(f); focal JC mutation,
    neighbour flips, and first-order interval-break recombination are added.
    Used for exact deterministic fixed points.
    """
    kmax = int(kmax); NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    if weights is None: weights = coverage_weights(d, kmax)
    f = np.asarray(freqs, float).reshape(-1)
    arr = f.reshape(4, NB)
    out = u * (coverage_copy_event(f, kmax, weights, delta=delta) - f)
    o = out.reshape(4, NB)
    for m in range(NB):
        col = arr[:, m].sum()
        o[:, m] += mu * ((1.0 / 3.0) * col - (4.0 / 3.0) * arr[:, m])
    a = 2.0 * mu / 3.0
    for b in range(4):
        for m in range(NB):
            val = 0.0
            for j in range(kmax):
                val += a * (arr[b, m ^ (1 << j)] - arr[b, m])
            o[b, m] += val
    if r > 0 and kmax == 1:
        xb = arr.sum(axis=1); q1 = sum(arr[:, m].sum() for m in range(2) if m & 1)
        for b in range(4):
            for m in range(2):
                prod = xb[b] * (q1 if (m & 1) else (1.0 - q1))
                o[b, m] += r * (prod - arr[b, m])
    elif r > 0 and kmax == 2:
        xb = arr.sum(axis=1)
        q = np.array([sum(arr[:, m].sum() for m in range(4) if m & (1 << j)) for j in range(2)])
        br1 = np.zeros((4, NB)); br2 = np.zeros((4, NB))
        for b in range(4):
            for y2 in range(2):
                joint = sum(arr[b, y1 | (y2 << 1)] for y1 in range(2))
                for y1 in range(2):
                    br1[b, y1 | (y2 << 1)] += (q[0] if y1 else 1.0 - q[0]) * joint
            for y1 in range(2):
                joint = sum(arr[b, y1 | (y2 << 1)] for y2 in range(2))
                for y2 in range(2):
                    br2[b, y1 | (y2 << 1)] += (q[1] if y2 else 1.0 - q[1]) * joint
        o += r * (br1 + br2 - 2.0 * arr)
    return out


def map_step_cov(freqs, kmax, mu=MU, u=U, delta=DELTA, r=0.0, weights=None,
                 d=D_DEFAULT, phase_project=False):
    """Exact deterministic one-generation coverage-aware map (no WF sampling)."""
    kmax = int(kmax); NB = 1 << kmax; K = 4 * NB
    if weights is None: weights = coverage_weights(d, kmax)
    f = np.asarray(freqs, float).reshape(-1); arr = f.reshape(4, NB)
    ev = coverage_copy_event(f, kmax, weights, delta=delta)
    g = (1.0 - u) * f + u * ev
    if float(np.min(g)) < -1e-13:
        raise RuntimeError(f"negative copy-event frequency {np.min(g)}")
    sg = g.sum(); g = g / sg
    ga = g.reshape(4, NB); g2 = np.zeros(K)
    c4 = 1.0 - 4.0 * mu / 3.0; mm = mu / 3.0
    for m in range(NB):
        col = ga[:, m].sum()
        for b in range(4):
            g2[b * NB + m] = c4 * ga[b, m] + mm * col
    a = 2.0 * mu / 3.0
    Tn = np.zeros((NB, NB))
    for m in range(NB):
        for mp in range(NB):
            diff = bin(m ^ mp).count("1")
            Tn[m, mp] = a ** diff * (1.0 - a) ** (kmax - diff)
    g3 = np.zeros(K)
    for b in range(4):
        for mp in range(NB):
            g3[b * NB + mp] = sum(g2[b * NB + m] * Tn[m, mp] for m in range(NB))
    arr3 = g3.reshape(4, NB); xb = arr3.sum(axis=1); q = np.zeros(kmax)
    for j in range(kmax):
        q[j] = sum(arr3[:, m].sum() for m in range(NB) if m & (1 << j))
    if kmax == 0 or r <= 0.0:
        out = g3
    elif kmax == 1:
        q1 = q[0]; out = np.zeros(K)
        for b in range(4):
            for m in range(2):
                prod = xb[b] * (q1 if (m & 1) else (1.0 - q1))
                out[b * NB + m] = (1.0 - r) * g3[b * NB + m] + r * prod
    else:
        q1, q2 = q
        out = (1.0 - r) ** 2 * g3.copy()
        for b in range(4):
            for y2 in range(2):
                joint = sum(g3[b * NB + (y1 | (y2 << 1))] for y1 in range(2))
                for y1 in range(2):
                    out[b * NB + (y1 | (y2 << 1))] += r * (1 - r) * (q1 if y1 else 1 - q1) * joint
            for y1 in range(2):
                joint = sum(g3[b * NB + (y1 | (y2 << 1))] for y2 in range(2))
                for y2 in range(2):
                    out[b * NB + (y1 | (y2 << 1))] += r * (1 - r) * (q2 if y2 else 1 - q2) * joint
            for y1 in range(2):
                for y2 in range(2):
                    out[b * NB + (y1 | (y2 << 1))] += r * r * xb[b] * (q1 if y1 else 1 - q1) * (q2 if y2 else 1 - q2)
    if float(np.min(out)) < -1e-13:
        raise RuntimeError(f"negative map frequency {np.min(out)}")
    if phase_project:
        out = project_product(out, kmax)
    return out / out.sum()


def _analytic_product_initial(kmax, mu=MU, u=U, delta=DELTA):
    """Analytic mutation-selection product initial guess (no iterative map).

    Two-class mutation-selection balance a(1-2p)+s p(1-p)=0 with a=2mu/3 and
    s=2u*delta supplies the near-boundary initial class frequency p; bases split
    evenly within classes and neighbour bits are independent Bernoulli(p).
    """
    kmax = int(kmax); NB = 1 << kmax
    a = 2.0 * float(mu) / 3.0; sel = 2.0 * float(u) * float(delta)
    if sel <= 0.0:
        p = 0.5
    else:
        disc = max(0.0, (2.0 * a + sel) ** 2 - 4.0 * sel * a)
        q = ((2.0 * a + sel) - math.sqrt(disc)) / (2.0 * sel)
        p = max(0.0, min(1.0, 1.0 - q))
    xb = np.array([(1.0 - p) / 2.0, (1.0 - p) / 2.0, p / 2.0, p / 2.0])
    arr = np.zeros((4, NB))
    for b in range(4):
        for m in range(NB):
            pr = xb[b]
            for j in range(kmax):
                pr *= p if (m & (1 << j)) else (1.0 - p)
            arr[b, m] = pr
    return arr.reshape(-1)


def deterministic_generator_fixed_point(kmax, mu=MU, u=U, delta=DELTA, r=None,
                                        phase_project=False, weights=None, d=D_DEFAULT):
    """Solve the exact first-order generator stationary state.

    For phase_project=False solves full L(f)=0 with nonzero default physical
    recombination r_phys, while explicit coverage masks account for tract
    uncoupling without double counting.  For phase_project=True solves the
    projected marginal dynamics on the product manifold
    f_prod(x,q)=x_b*prod_j Bern(q_j) by finding x,q where focal and neighbour
    marginal components of L(f_prod) vanish; this avoids applying the nonlinear
    product projection to a drift vector.
    """
    from scipy.optimize import root
    kmax = int(kmax); NB = 1 << kmax; K = 4 * NB
    if r is None: r = r_physical(D_DEFAULT, R_BP_DEFAULT)
    r = float(r)
    if weights is None: weights = coverage_weights(d, kmax)
    if phase_project:
        # variables: x0,x1,x2 (x3=1-sum), q_j for j=0..kmax-1
        init_full = _analytic_product_initial(kmax, mu=mu, u=u, delta=delta)
        arr0 = init_full.reshape(4, NB)
        x0 = arr0.sum(axis=1); q0 = np.zeros(kmax)
        for j in range(kmax):
            q0[j] = sum(arr0[:, m].sum() for m in range(NB) if m & (1 << j))
        def reconstruct(z):
            x = np.zeros(4); x[:3] = z[:3]; x[3] = 1.0 - x[:3].sum()
            q = np.clip(z[3:], 1e-14, 1 - 1e-14)
            arr = np.zeros((4, NB))
            for b in range(4):
                for m in range(NB):
                    p = 1.0
                    for j in range(kmax):
                        p *= q[j] if (m & (1 << j)) else (1.0 - q[j])
                    arr[b, m] = x[b] * p
            return arr.reshape(-1), x, q
        def marg_fun(z):
            f, x, q = reconstruct(z)
            Larr = generator_operator(f, kmax, mu=mu, u=u, delta=delta, r=r,
                                      weights=weights).reshape(4, NB)
            dx = Larr.sum(axis=1)
            dq = np.array([sum(Larr[:, m].sum() for m in range(NB) if m & (1 << j))
                           for j in range(kmax)])
            return np.concatenate([dx[:3], dq])
        z0 = np.concatenate([x0[:3], q0])
        res = root(marg_fun, z0, method="hybr", options={"xtol": 1e-13})
        if not res.success:
            raise RuntimeError(f"product-manifold generator root failed: {res.message}")
        f, x, q = reconstruct(res.x)
        if float(np.min(f)) < -1e-12 or float(np.min(x)) < -1e-12:
            raise RuntimeError(f"negative product stationary probability {np.min(f)},{np.min(x)}")
        L = generator_operator(f, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights)
        Larr = L.reshape(4, NB)
        dx = Larr.sum(axis=1)
        dq = np.array([sum(Larr[:, m].sum() for m in range(NB) if m & (1 << j)) for j in range(kmax)])
        marginal_res = float(max(np.max(np.abs(dx)), np.max(np.abs(dq)) if kmax > 0 else 0.0))
        prod_res = float(np.max(np.abs(f - project_product(f, kmax))))
        # Check that the full generator has no neighbour drift residual
        nbr_drift = float(np.max(np.abs(dq))) if kmax > 0 else 0.0
        residual = marginal_res
        full_L_residual = float(np.max(np.abs(L)))
    else:
        init = _analytic_product_initial(kmax, mu=mu, u=u, delta=delta)
        def fun(x):
            f = np.append(x, 1.0 - np.sum(x))
            L = generator_operator(f, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights)
            return L[:-1]
        res = root(fun, init[:-1], method="hybr", options={"xtol": 1e-13})
        if not res.success:
            raise RuntimeError(f"generator fixed-point root failed: {res.message}")
        f = np.append(res.x, 1.0 - np.sum(res.x))
        if float(np.min(f)) < -1e-12:
            raise RuntimeError(f"negative stationary probability {np.min(f)}")
        L = generator_operator(f, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights)
        residual = float(np.max(np.abs(L)))
        marginal_res = residual
        prod_res = float(np.max(np.abs(f - project_product(f, kmax)))) if phase_project else float("nan")
        nbr_drift = float("nan")
        full_L_residual = residual
    arr = f.reshape(4, NB)
    xb = arr.sum(axis=1); p = xb[2] + xb[3]
    H = 2 * p * (1 - p); Q = 2 * (xb[0] * xb[1] + xb[2] * xb[3])
    return dict(freqs=f, pi_ch=float(H), pi_co=float(Q), pi_total=float(H + Q),
                residual=float(residual), marginal_drift_residual=float(marginal_res),
                product_independence_residual=float(prod_res),
                full_L_residual=float(full_L_residual), neighbor_drift_residual=float(nbr_drift),
                min_prob=float(np.min(f)), iterations=int(res.nfev),
                r_used=r, phase_project=bool(phase_project), weights=np.asarray(weights, float))


def collective_decomposition(freqs, kmax, u=U, delta=DELTA, weights=None, d=D_DEFAULT):
    """Per-mask focal drift, diversity-generator terms and collective increments.

    For each covered-neighbour mask C (not an averaged mixture), define
      B_b^C = u * [ (M_C(f))_{base b} - x_b ],
    C_Q^C = 2 * sum_b B_b^C * partner_b,  B_p^C = sum_{b in S} B_b^C.
    Then B_b = sum_C w_C B_b^C, C_Q = sum_C w_C C_Q^C and the collective
    cross-site increments relative to the focal-only mask 0 are
      B_b^coll = B_b - B_b^0 = sum_{C!=0} w_C (B_b^C-B_b^0),
    C_Q^coll = C_Q - C_Q^0.  Also returns per-mask all-site and covered-event
    score contrast moments absD_C = E|S_C-S_C'|, D2_C = E[(S_C-S_C')^2].
    """
    kmax = int(kmax); NB = 1 << kmax
    if weights is None: weights = coverage_weights(d, kmax)
    f = np.asarray(freqs, float).reshape(-1); f = f / f.sum()
    arr = f.reshape(4, NB); xb = arr.sum(axis=1)
    partner = np.array([xb[1], xb[0], xb[3], xb[2]])
    B_C = np.zeros((NB, 4)); CQ_C = np.zeros(NB); Bp_C = np.zeros(NB)
    absD_C = np.zeros(NB); D2_C = np.zeros(NB)
    ns = kmax + 2
    for cm in range(NB):
        ev = copy_event_mask(f, kmax, cm, delta=delta)
        fm = ev.reshape(4, NB).sum(axis=1)
        BC = u * (fm - xb)
        B_C[cm] = BC; CQ_C[cm] = 2.0 * float(np.dot(BC, partner))
        Bp_C[cm] = float(BC[2:].sum())
        scores = np.array([(1 if b >= 2 else 0) + bin(m & cm).count("1")
                           for b in range(4) for m in range(NB)], int)
        Cs = np.bincount(scores, weights=f, minlength=ns)
        absD_C[cm] = sum(Cs[s]*Cs[t]*abs(s-t) for s in range(ns) for t in range(ns))
        D2_C[cm] = sum(Cs[s]*Cs[t]*(s-t)**2 for s in range(ns) for t in range(ns))
    wloc = np.asarray(weights[:NB], float)
    B_total = wloc @ B_C; CQ_total = float(wloc @ CQ_C); Bp_total = float(wloc @ Bp_C)
    B0 = B_C[0]; CQ0 = float(CQ_C[0]); Bp0 = float(Bp_C[0])
    return dict(weights=wloc, B_C=B_C, CQ_C=CQ_C, Bp_C=Bp_C,
                absD_C=absD_C, D2_C=D2_C,
                B=B_total, CQ=CQ_total, Bp=Bp_total,
                B_direct=B0, CQ_direct=CQ0, Bp_direct=Bp0,
                B_collective=B_total - B0, CQ_collective=CQ_total - CQ0,
                Bp_collective=Bp_total - Bp0,
                B_sum=float(B_total.sum()),
                covers_identity_residual=float(np.max(np.abs(B_total - (B0 + (B_total - B0))))),
                absD_full=float(sum(np.bincount(np.array([(1 if b >= 2 else 0) + bin(m).count("1")
                    for b in range(4) for m in range(NB)], int), weights=f, minlength=ns)[s] *
                    np.bincount(np.array([(1 if b >= 2 else 0) + bin(m).count("1")
                    for b in range(4) for m in range(NB)], int), weights=f, minlength=ns)[t] * abs(s-t)
                    for s in range(ns) for t in range(ns))),
                D2_full=float(sum(np.bincount(np.array([(1 if b >= 2 else 0) + bin(m).count("1")
                    for b in range(4) for m in range(NB)], int), weights=f, minlength=ns)[s] *
                    np.bincount(np.array([(1 if b >= 2 else 0) + bin(m).count("1")
                    for b in range(4) for m in range(NB)], int), weights=f, minlength=ns)[t] * (s-t)**2
                    for s in range(ns) for t in range(ns))))


def _map_step_mp(f, kmax, mu, u, delta, r, weights):
    """mpmath full 16/8-state deterministic map identical to map_step_cov."""
    import mpmath as mp
    NB = 1 << kmax; K = 4 * NB; ns = kmax + 2
    f = [mp.mpf(x) for x in f]
    etot = [mp.mpf(0)] * K
    for cm in range(NB):
        wc = mp.mpf(weights[cm])
        if wc == 0: continue
        umask = (NB - 1) ^ cm
        Xcov = [mp.mpf(0)] * K; cond = [[mp.mpf(0)] * ns for _ in range(NB)]
        for b in range(4):
            for mask in range(NB):
                pr = f[b * NB + mask]; ukey = b * NB + (mask & cm); v = mask & umask
                sc = (1 if b >= 2 else 0) + bin(mask & cm).count("1")
                Xcov[ukey] += pr; cond[v][sc] += pr
        Xunc = [sum(cond[v]) for v in range(NB)]
        tot = [sum(cond[v][s] for v in range(NB)) for s in range(ns)]
        phi = [sum(tot[:s]) - sum(tot[s + 1:]) for s in range(ns)]
        for b in range(4):
            for mask in range(NB):
                h = b * NB + mask; ukey = b * NB + (mask & cm); v = mask & umask
                sc = (1 if b >= 2 else 0) + bin(mask & cm).count("1")
                Q = mp.mpf(0)
                for s0 in range(ns):
                    if sc > s0: Q += cond[v][s0]
                    elif sc < s0: Q -= cond[v][s0]
                Mh = Xcov[ukey] * (mp.mpf('0.5') * Xunc[v] + delta * Q) + \
                     f[h] * (mp.mpf('0.5') + delta * phi[sc])
                etot[h] += wc * Mh
    g = [(1 - u) * f[h] + u * etot[h] for h in range(K)]
    c4 = 1 - 4 * mu / 3; mm = mu / 3
    g2 = [mp.mpf(0)] * K
    for mask in range(NB):
        col = sum(g[b * NB + mask] for b in range(4))
        for b in range(4):
            g2[b * NB + mask] = c4 * g[b * NB + mask] + mm * col
    a = 2 * mu / 3
    g3 = [mp.mpf(0)] * K
    for b in range(4):
        for mp_mask in range(NB):
            z = mp.mpf(0)
            for mask in range(NB):
                diff = bin(mask ^ mp_mask).count("1")
                z += g2[b * NB + mask] * (a ** diff) * ((1 - a) ** (kmax - diff))
            g3[b * NB + mp_mask] = z
    xb = [sum(g3[b * NB + mask] for mask in range(NB)) for b in range(4)]
    qv = [sum(g3[b * NB + mask] for b in range(4) for mask in range(NB) if mask & (1 << j)) for j in range(kmax)]
    if kmax == 0 or r <= 0:
        return g3
    out = [mp.mpf(0)] * K
    if kmax == 1:
        q1 = qv[0]
        for b in range(4):
            for mask in range(2):
                prod = xb[b] * (q1 if (mask & 1) else (1 - q1))
                out[b * 2 + mask] = (1 - r) * g3[b * 2 + mask] + r * prod
    else:
        q1, q2 = qv; Pr = (1 - r) ** 2; Pboth = r * r; Pone = r * (1 - r)
        for h in range(K): out[h] = Pr * g3[h]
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


def deterministic_map_fixed_point_hp(kmax, mu, u, delta, r, weights=None, d=D_DEFAULT):
    """High-precision symmetric deterministic-map fixed point (mpmath, 60 dps).

    For d=1 the map is symmetric under A<->T, G<->C and left/right neighbour
    exchange.  For kmax=2 solve the 5 independent symmetric variables (six
    categories with unit-sum constraint); for kmax=1 solve 3 independent
    variables.  Returns converged fixed point, tiny residual, and phase metrics
    computed in mpmath.  Used for the uncompressed deterministic validation.
    """
    import mpmath as mp
    mp.mp.dps = 60
    kmax = int(kmax)
    if weights is None: weights = coverage_weights(d, kmax)
    if kmax not in (1, 2):
        raise NotImplementedError("hp symmetric solver supports kmax 1,2")
    wmp = [mp.mpf(repr(float(x))) for x in weights]
    mup = mp.mpf(repr(float(mu))); up = mp.mpf(repr(float(u)))
    deltap = mp.mpf(repr(float(delta))); rp = mp.mpf(repr(float(r)))
    # float initial guess from general solver
    init = deterministic_map_fixed_point(kmax, mu, u, delta, r, weights=weights)["freqs"]
    arr0 = init.reshape(4, 1 << kmax)
    def unpack(z):
        if kmax == 2:
            xW0, xW1, xW2, xS0, xS1 = [mp.mpf(v) for v in z]
            xS2 = (mp.mpf(1) - 2 * (xW0 + 2 * xW1 + xW2 + xS0 + 2 * xS1)) / 2
            f = [mp.mpf(0)] * 16
            for b in (0, 1):
                f[b*4+0]=xW0; f[b*4+1]=xW1; f[b*4+2]=xW1; f[b*4+3]=xW2
            for b in (2, 3):
                f[b*4+0]=xS0; f[b*4+1]=xS1; f[b*4+2]=xS1; f[b*4+3]=xS2
            return f
        else:
            xW0, xW1, xS0 = [mp.mpf(v) for v in z]
            xS1 = mp.mpf('0.5') - xW0 - xW1 - xS0
            f = [mp.mpf(0)] * 8
            for b in (0, 1): f[b*2+0]=xW0; f[b*2+1]=xW1
            for b in (2, 3): f[b*2+0]=xS0; f[b*2+1]=xS1
            return f
    if kmax == 2:
        z0 = [mp.mpf(repr(float((arr0[0,0]+arr0[1,0])/2))),
              mp.mpf(repr(float((arr0[0,1]+arr0[1,1])/2))),
              mp.mpf(repr(float((arr0[0,3]+arr0[1,3])/2))),
              mp.mpf(repr(float((arr0[2,0]+arr0[3,0])/2))),
              mp.mpf(repr(float((arr0[2,1]+arr0[3,1])/2)))]
    else:
        z0 = [mp.mpf(repr(float((arr0[0,0]+arr0[1,0])/2))),
              mp.mpf(repr(float((arr0[0,1]+arr0[1,1])/2))),
              mp.mpf(repr(float((arr0[2,0]+arr0[3,0])/2)))]
    def fun(*z):
        f = unpack(list(z)); out = _map_step_mp(f, kmax, mup, up, deltap, rp, wmp)
        if kmax == 2:
            vals = [(out[0]+out[4])/2,
                    (out[1]+out[2]+out[5]+out[6])/4,
                    (out[3]+out[7])/2,
                    (out[8]+out[12])/2,
                    (out[9]+out[10]+out[13]+out[14])/4]
        else:
            vals = [(out[0]+out[2])/2, (out[1]+out[3])/2, (out[4]+out[6])/2]
        return [vals[i] - mp.mpf(z[i]) for i in range(len(z))]
    sol = mp.findroot(fun, tuple(z0), tol=mp.mpf('1e-45'), maxsteps=300)
    z = [sol[i] for i in range(len(sol))] if not isinstance(sol, tuple) else list(sol)
    f = unpack(z); out = _map_step_mp(f, kmax, mup, up, deltap, rp, wmp)
    res_mp = max(abs(out[i] - f[i]) for i in range(len(f)))
    residual = float(res_mp)
    # mpmath phase metrics
    NB = 1 << kmax; arr = [[f[b*NB+m] for m in range(NB)] for b in range(4)]
    xb = [sum(arr[b]) for b in range(4)]; p = xb[2]+xb[3]
    H = 2*p*(1-p); Qv = 2*(xb[0]*xb[1]+xb[2]*xb[3])
    qv = [sum(arr[b][m] for b in range(4) for m in range(NB) if m & (1 << j)) for j in range(kmax)]
    phcov = sum(sum(arr[b][m] for b in range(2,4) for m in range(NB) if m & (1 << j)) - p*qv[j]
                for j in range(kmax))
    if kmax > 0: phcov /= kmax
    EK = sum(bin(m).count('1')*arr[b][m] for b in range(4) for m in range(NB))
    EK2 = sum(bin(m).count('1')**2*arr[b][m] for b in range(4) for m in range(NB))
    EFK = sum(bin(m).count('1')*arr[b][m] for b in range(2,4) for m in range(NB))
    varF = p*(1-p); varK = EK2-EK*EK
    phcor = 0 if varF <= 0 or varK <= 0 else (EFK-p*EK)/mp.sqrt(varF*varK)
    nbrcor = mp.mpf(0)
    if kmax == 2:
        Eyy = sum(arr[b][3] for b in range(4)); varq = qv[0]*(1-qv[0])*qv[1]*(1-qv[1])
        if varq > 0: nbrcor = (Eyy-qv[0]*qv[1])/mp.sqrt(varq)
    return dict(freqs=np.array([float(x) for x in f]), pi_ch=float(H), pi_co=float(Qv),
                pi_total=float(H+Qv), residual=residual,
                success=bool(res_mp < mp.mpf('1e-20')), method="mpmath_60dps_product_symmetry",
                iterations=int(getattr(sol, 'iterations', 0)) if hasattr(sol, 'iterations') else 0,
                phase_cov=float(phcov), phase_corr=float(phcor), neighbor_corr=float(nbrcor),
                min_prob=float(min(f)), r_used=float(r))


def phase_metrics_from_freq(freqs, kmax):
    """Deterministic phase covariance/correlation and marginal diagnostics."""
    kmax = int(kmax); NB = 1 << kmax
    arr = np.asarray(freqs, float).reshape(4, NB)
    xb = arr.sum(axis=1); p = xb[2] + xb[3]
    q = np.zeros(kmax)
    for j in range(kmax):
        q[j] = sum(arr[:, m].sum() for m in range(NB) if m & (1 << j))
    phcov = 0.0
    for j in range(kmax):
        EFy = sum(arr[b, m] for b in range(2, 4) for m in range(NB) if m & (1 << j))
        phcov += EFy - p * q[j]
    if kmax > 0: phcov /= kmax
    EK = EK2 = EFK = 0.0
    for b in range(4):
        for m in range(NB):
            kk = bin(m).count('1'); w = arr[b, m]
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
    return dict(phase_cov=float(phcov), phase_corr=float(phcor), neighbor_corr=float(nbrcor),
                mean_pS=float(p), mean_qn=float(qmean))


def deterministic_map_fixed_point(kmax, mu, u, delta, r, weights=None, d=D_DEFAULT,
                                  phase_project=False):
    """Solve deterministic one-generation coverage map fixed point (no sampling).

    Uses the exact generator fixed point at the same coverage weights/rates as
    initial guess, then solves the discrete map fixed point with rate-scaled
    residuals for numerical stability at small scaled rates.
    """
    from scipy.optimize import root
    kmax = int(kmax); NB = 1 << kmax
    if weights is None: weights = coverage_weights(d, kmax)
    try:
        dg = deterministic_generator_fixed_point(kmax, mu=mu, u=u, delta=delta, r=r,
                                                phase_project=phase_project, weights=weights)
        init_full = dg["freqs"]
    except Exception:
        init_full = _analytic_product_initial(kmax, mu=mu, u=u, delta=delta)
    rscale = max(abs(float(mu)), abs(float(u)), abs(float(r)), 1e-300)
    if phase_project:
        arr0 = init_full.reshape(4, NB); x0 = arr0.sum(axis=1); q0 = np.zeros(kmax)
        for j in range(kmax):
            q0[j] = sum(arr0[:, m].sum() for m in range(NB) if m & (1 << j))
        def reconstruct(z):
            x = np.zeros(4); x[:3] = z[:3]; x[3] = 1 - x[:3].sum()
            q = np.clip(z[3:], 1e-14, 1 - 1e-14)
            arr = np.zeros((4, NB))
            for b in range(4):
                for m in range(NB):
                    p = 1.0
                    for j in range(kmax):
                        p *= q[j] if (m & (1 << j)) else (1 - q[j])
                    arr[b, m] = x[b] * p
            return arr.reshape(-1)
        def fun(z):
            f = reconstruct(z)
            out = map_step_cov(f, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights, phase_project=True)
            arr = out.reshape(4, NB); x = arr.sum(axis=1)
            q = np.array([sum(arr[:, m].sum() for m in range(NB) if m & (1 << j)) for j in range(kmax)])
            f0 = reconstruct(z); arrf = f0.reshape(4, NB); xf = arrf.sum(axis=1)
            return (np.concatenate([x[:3] - xf[:3], q - z[3:]]) / rscale)
        res = root(fun, np.concatenate([x0[:3], q0]), method="hybr", options={"xtol": 1e-12, "maxfev": 5000})
        f = reconstruct(res.x)
    else:
        def fun(x):
            f = np.append(x, 1 - np.sum(x))
            out = map_step_cov(f, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights)
            return (out[:-1] - f[:-1]) / rscale
        res = root(fun, init_full[:-1], method="hybr", options={"xtol": 1e-12, "maxfev": 5000})
        f = np.append(res.x, 1 - np.sum(res.x))
        out_try = map_step_cov(f, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights)
        if (not res.success) or float(np.max(np.abs(out_try - f))) > 1e-10 or float(np.min(f)) < -1e-10:
            from scipy.optimize import least_squares
            def resid_ls(x):
                ff = np.append(x, 1 - np.sum(x))
                oo = map_step_cov(ff, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights)
                return (oo[:-1] - ff[:-1]) / rscale
            ls = least_squares(resid_ls, init_full[:-1], xtol=1e-14, ftol=1e-14,
                               gtol=1e-14, max_nfev=5000)
            f = np.append(ls.x, 1 - np.sum(ls.x))
            if not ls.success:
                raise RuntimeError(f"deterministic map least_squares failed: {ls.message}")
    f = project_product(f, kmax) if phase_project else f
    out = map_step_cov(f, kmax, mu=mu, u=u, delta=delta, r=r, weights=weights, phase_project=phase_project)
    arr = f.reshape(4, NB); xb = arr.sum(axis=1); p = xb[2] + xb[3]
    H = 2 * p * (1 - p); Q = 2 * (xb[0] * xb[1] + xb[2] * xb[3])
    return dict(freqs=f, pi_ch=float(H), pi_co=float(Q), pi_total=float(H + Q),
                residual=float(np.max(np.abs(out - f))), success=bool(res.success),
                iterations=int(res.nfev))
