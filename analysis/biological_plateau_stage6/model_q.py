#!/usr/bin/env python3
"""Spectrum-aware nested four-base copying/plateau extension (Stage 6).

The copying component has total mutation rate mu fixed.  A fraction q of
copying-component mutations changes GC class (half to each opposite-class
base); 1-q goes to the other same-class base.  The audited mutation-only
background equations are retained unchanged.  At q=2/3 the four-base mutation
spectrum is symmetric JC (mu/3 to each other base) and the Stage 2 dynamics are
recovered.

The generalized class-frequency marginal is proportional to
    p^(beta_q-1) (1-p)^(beta_q-1) exp(c p),
    beta_q = 2 M q mu,   c = 4 M U delta,   M = 0.2 Nc.
Conditional two-allele mutation parameters are
    b_S = M mu [2 p (1-q) + q (1-p)],
    b_W = M mu [2 (1-p)(1-q) + q p].
All affected equilibrium, diversity, slope and composition quantities are
recomputed from this nested model.
"""
from __future__ import annotations
import math, warnings
from functools import lru_cache
import numpy as np
import mpmath as mp
from scipy.special import roots_genlaguerre, roots_hermitenorm, gammaln, roots_jacobi
from scipy.linalg import solve as dense_solve
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq

TARGET = 0.01643
BETA_CAP = 0.1
E05_LO = 3.2532279809856056e-9
E05_HI = 1.17e-8
E25_RAW = (520763, 618192)
E25_EXCL_CPG = (407157, 504586)
TARGETS = {"E25_all_substitutions": E25_RAW[0] / E25_RAW[1],
           "E25_excluding_CpG_to_TpG": E25_EXCL_CPG[0] / E25_EXCL_CPG[1]}
E_COUPLING = 3.0e-6
E_COUPLING_SLOPE_DEX = 1.0e-6
LOW_X = 9.5
E_INTERP_T = 2.0e-7
E_INTERP_BETA = 2.0e-5
E_INTERP_T_EXACT = 2.0e-5
E_INTERP_BETA_EXACT = 5.0e-5


def asym_S(a, k, nmax=5000):
    s = mp.mpf(1); term = mp.mpf(1)
    for n in range(1, nmax):
        term *= -((a - n) / n) * ((a + n - 1) / k)
        s += term
        if abs(term) < mp.mpf('1e-65') * abs(s):
            break
    return s


def qs_exact_b(b, k):
    """Exact 2*v*(1-v) expectation for Beta(b,b)*exp(k*v) two-allele process."""
    b = float(b); k = abs(float(k))
    if b <= 1e-300:
        return 0.0
    if k <= 1e-14:
        return b / (2.0 * b + 1.0)
    a2k = b * b / max(k, 1e-300)
    mp.mp.dps = max(80, int(3.0 * a2k / math.log(10.0)) + 80)
    bm = mp.mpf(b); km = mp.mpf(k)
    if k < 5000.0:
        Z = mp.hyp1f1(bm, 2.0 * bm, km)
        Z2 = mp.hyp1f1(bm + 1.0, 2.0 * bm + 2.0, km)
        return float((bm / (2.0 * bm + 1.0)) * Z2 / Z)
    S1 = asym_S(bm, km); S2 = asym_S(bm + 1.0, km)
    return float(2.0 * (bm / km) * S2 / S1)


def p_quad_q(Nc, mu, U, delta, q, n_low=4, n_high=4):
    """Stationary class-frequency quadrature for the q extension.

    Class p density proportional to p^(beta_q-1)(1-p)^(beta_q-1) exp(c p),
    beta_q = 2 M q mu, c = 4 M U delta.
    """
    M = 0.2 * float(Nc)
    beta = 2.0 * M * float(q) * float(mu)
    c = 4.0 * M * float(U) * float(delta)
    if float(q) <= 0.0:
        # q=0 stationary class measure is non-unique (both boundaries absorb);
        # p=[1] is the q->0+ right-limit convention used only by direct callers
        # of p_quad_q.  stationary_point explicitly reports the non-uniqueness.
        return np.array([1.0], float), np.array([1.0], float), dict(method='q0_right_limit', beta=0.0, c=c)
    if beta < 1.0e-12:
        # gamma( beta ) quadrature is numerically singular below this scale;
        # the q->0+ class marginal is concentrated at p=1 up to O(beta/c).
        return np.array([1.0], float), np.array([1.0], float), dict(method='small_beta_limit', beta=beta, c=c)
    if beta <= 100.0:
        x, w = roots_genlaguerre(n_low, beta - 1.0)
        x = np.asarray(x, float); w = np.asarray(w, float)
        y = x; p = 1.0 - y / c
        ok = (p > 0.0) & (p <= 1.0) & (w > 0.0) & np.isfinite(w)
        y = y[ok]; p = p[ok]; w = w[ok]
        logw = np.log(w) + (beta - 1.0) * np.log(p)
        logw -= np.max(logw); ww = np.exp(logw); ww /= ww.sum()
        return p, ww, dict(method='genlaguerre', beta=beta, c=c)
    z, wh = roots_hermitenorm(n_high)
    z = np.asarray(z, float); wh = np.asarray(wh, float)
    y = beta + math.sqrt(beta) * z
    p = 1.0 - y / c
    ok = (y > 0.0) & (p > 0.0) & (p <= 1.0) & np.isfinite(wh)
    y = y[ok]; p = p[ok]; z = z[ok]; wh = wh[ok]
    logpdf = (beta - 1.0) * np.log(y) - y - gammaln(beta)
    logw = np.log(np.clip(wh, 1e-300, None)) + logpdf + (beta - 1.0) * np.log(p) + 0.5 * z * z
    logw -= np.max(logw); ww = np.exp(logw); ww /= ww.sum()
    return p, ww, dict(method='hermitenorm', beta=beta, c=c)


# ---------------------------------------------------------------------------
# Fast generalized Jacobi spectral solver for the fixed-class telegraph Q.
# ---------------------------------------------------------------------------
def jacobi_symmetric_basis(beta, N=160):
    """Return roots, weights, basis values and derivative products for a=b=beta-1."""
    beta = float(beta); a = beta - 1.0
    N = int(N); K = N + 1; Nq = max(2 * N + 10, 50)
    if a <= -1.0 + 1e-10:
        raise ValueError("beta too small for spectral Jacobi")
    xx, w = roots_jacobi(Nq, a, a)
    P = np.empty((K, Nq), float)
    P[0] = 1.0
    if K > 1:
        P[1] = (a + 1.0) * xx
    for m in range(2, K):
        A = 2.0 * m * (m + 2.0 * a) * (2.0 * m + 2.0 * a - 2.0)
        B = (2.0 * m + 2.0 * a - 1.0) * (2.0 * m + 2.0 * a) * (2.0 * m + 2.0 * a - 2.0)
        C = 2.0 * (m + a - 1.0) ** 2 * (2.0 * m + 2.0 * a)
        P[m] = (B * xx * P[m - 1] - C * P[m - 2]) / A
    norms = np.einsum('ij,j,ij->i', P, w, P)
    # (1-x^2) P_n'(x)/2 = [-n x P_n + (n+a) P_{n-1}]/2
    L1u = np.zeros((K, Nq), float)
    for n in range(1, K):
        L1u[n] = 0.5 * (-n * xx * P[n] + (n + a) * P[n - 1])
    C1_unit = (P * w) @ L1u.T / norms[:, None]
    C0 = np.zeros((K, K), float)
    Mfac = 1.0  # user supplies M through beta; solve uses 1/(2M) scaling below
    for n in range(K):
        C0[n, n] = -n * (n - 1.0 + 2.0 * beta)
    return dict(xx=xx, w=w, P=P, norms=norms, C1_unit=C1_unit, C0=C0,
                beta=beta, a=a, N=N, K=K)


def spectral_Q_from_basis(basis, M, U, g_eff, lam_eff):
    """Solve telegraph linear system using a prepared Jacobi basis."""
    K = basis['K']; xx = basis['xx']; w = basis['w']; P = basis['P']; norms = basis['norms']
    A = 2.0 * float(U) * float(g_eff)
    C1 = A * basis['C1_unit']
    # C0 as prepared omits 1/(2M) factor; apply here.
    C0 = basis['C0'] / (2.0 * float(M))
    L = np.zeros((2 * K, 2 * K), float); rhs = np.zeros(2 * K, float)
    L[0, 0] = 1.0; rhs[0] = 1.0
    for n in range(1, K):
        L[n, :K] = C0[:K, n]; L[n, K:] = C1[:K, n]
    for n in range(K):
        row = K + n
        L[row, :K] = C1[:K, n]; L[row, K:] = C0[:K, n]; L[row, K + n] -= 2.0 * float(lam_eff)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sol = dense_solve(L, rhs, assume_a='gen')
    xm = sol[:K]; f = (1.0 - xx * xx) / 4.0
    cf = (P[:3] * w) @ f / norms[:3]
    return float(2.0 * (cf @ xm[:3]))


def switching_Q_spectral(Nc, U, c_eff, g_eff, lam_eff, N=160, basis=None):
    M = 0.2 * float(Nc)
    beta = 2.0 * M * float(c_eff)
    if basis is None:
        basis = jacobi_symmetric_basis(beta, N=N)
    return spectral_Q_from_basis(basis, M, U, g_eff, lam_eff)


# ---------------------------------------------------------------------------
# Generalized infinite-population/class-large-census telegraph Q (fast high Nc).
# Adapted from the Stage 2 semi-analytic large-census formulas, returning the
# conditional two-allele Q = 2 E[v(1-v)] (without the class H,QW terms).
# ---------------------------------------------------------------------------
def _gl(n):
    x, w = np.polynomial.legendre.leggauss(int(n))
    return x, w


def _large_setup(a, c):
    a = float(a); c = float(c)
    if a <= 0.0:
        return None
    roots = np.sort(np.roots([-a, a - 2.0 * c, c]))
    r1, r2 = map(float, roots)
    if not np.isfinite(r1) or not np.isfinite(r2) or not (r1 < 0.0 < r2 < 1.0):
        return None
    vlo = 1.0 - r2; vhi = r2
    ap = a * (r2 - r1)
    s1 = 1.0 - r2; s2 = 1.0 - r1
    def Gp(v):
        return (1.0 / (a * (r1 - r2))) * math.log(abs((v - r1) / (v - r2)))
    def Gm(v):
        return (1.0 / (a * (s1 - s2))) * math.log(abs((v - s1) / (v - s2)))
    G0 = Gp(0.5) + Gm(0.5)
    return dict(a=a, c=c, r1=r1, r2=r2, vlo=vlo, vhi=vhi, ap=ap,
                s1=s1, s2=s2, G0=G0, Gp=Gp, Gm=Gm)


def _large_small_Q(st, lam, n=128):
    a = st['a']; c = st['c']; r1 = st['r1']; r2 = st['r2']
    vlo = st['vlo']; vhi = st['vhi']; ap = st['ap']; Gp = st['Gp']; Gm = st['Gm']; G0 = st['G0']
    eps = float(lam) / ap; Hh = 0.5 * (vhi - vlo)
    def Fp(v): return a * v * (1.0 - v) + c * (1.0 - 2.0 * v)
    def Fm(v): return -a * v * (1.0 - v) + c * (1.0 - 2.0 * v)
    def logS(side, x):
        if x <= 0:
            if side == 0:
                return -lam * (math.log(r2 - r1) / ap + Gm(vhi) - G0) - math.log(ap)
            return -lam * (math.log(r2 - r1) / ap + Gp(vlo) - G0) - math.log(ap)
        if side == 0:
            v = vhi - x; A = 1.0 / (ap - a * x) - x / Fm(v)
            return -lam * (math.log(r2 - r1 - x) / ap + Gm(v) - G0) + math.log(A)
        v = vlo + x; A = 1.0 / (ap - a * x) + x / Fp(v)
        return -lam * (math.log(r2 - r1 - x) / ap + Gp(v) - G0) + math.log(A)
    ls0 = [logS(0, 0.0), logS(1, 0.0)]
    nodes, weights = _gl(n); yy = (nodes + 1.0) / 2.0; ww = weights / 2.0
    lss = [np.array([logS(side, float(Hh * y)) for y in yy]) for side in (0, 1)]
    mx = max(ls0 + [float(arr.max()) for arr in lss])
    Z = 0.0; N = 0.0
    for side in (0, 1):
        ls = lss[side]
        S0s = math.exp(max(-745.0, min(700.0, ls0[side] - mx)))
        R = np.exp(np.clip(ls - ls0[side], -700.0, 700.0))
        corr = float(np.sum(ww * (yy ** (eps - 1.0)) * (R - 1.0)))
        Zp = (Hh ** eps) * S0s * (1.0 / eps + corr)
        if side == 0:
            vv = vhi - Hh * yy
        else:
            vv = vlo + Hh * yy
        w0 = 2.0 * (vhi * (1.0 - vhi) if side == 0 else vlo * (1.0 - vlo))
        wv = 2.0 * vv * (1.0 - vv)
        corrN = float(np.sum(ww * (yy ** (eps - 1.0)) * (R * wv - w0)))
        Np = (Hh ** eps) * S0s * (w0 / eps + corrN)
        Z += Zp; N += Np
    return N / Z if Z > 0 else 0.0


def _large_direct_Q(st, lam):
    a = st['a']; c = st['c']; r1 = st['r1']; r2 = st['r2']
    vlo = st['vlo']; vhi = st['vhi']; Gp = st['Gp']; Gm = st['Gm']; G0 = st['G0']
    def Fp(v): return a * v * (1.0 - v) + c * (1.0 - 2.0 * v)
    def Fm(v): return -a * v * (1.0 - v) + c * (1.0 - 2.0 * v)
    def logrho(v):
        try:
            d = 1.0 / Fp(v) - 1.0 / Fm(v)
            if d <= 0 or not np.isfinite(d): return -1e300
            return -lam * (Gp(v) + Gm(v) - G0) + math.log(d)
        except (ValueError, ZeroDivisionError, OverflowError):
            return -1e300
    uu = np.linspace(0, 1, 2001); uu = (1.0 - np.cos(math.pi * uu)) / 2.0
    vg = vlo + (vhi - vlo) * uu[1:-1]
    lr = np.array([logrho(float(v)) for v in vg])
    i = int(lr.argmax()); mx = float(lr[i]); vm = float(vg[i])
    if logrho(0.5) > mx: mx = logrho(0.5); vm = 0.5
    span = 0.15 * (vhi - vlo); lo = max(vlo + 1e-13, vm - span); hi = min(vhi - 1e-13, vm + span)
    try:
        res = minimize_scalar(lambda v: -logrho(float(v)), bounds=(lo, hi),
                              method='bounded', options={'xatol': 1e-13})
        if -res.fun > mx: mx = float(-res.fun); vm = float(res.x)
    except Exception:
        pass
    def rho(v):
        val = logrho(float(v)) - mx
        return math.exp(val) if val > -745.0 else 0.0
    pts = sorted(set([vlo, vhi, 0.5, max(vlo + 1e-14, min(vhi - 1e-14, vm))]))
    Z = 0.0; N = 0.0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for l, r0 in zip(pts[:-1], pts[1:]):
            if r0 <= l: continue
            I, _ = quad(rho, l, r0, epsabs=1e-15, epsrel=1e-12, limit=500)
            J, _ = quad(lambda v: rho(v) * 2.0 * v * (1.0 - v), l, r0,
                        epsabs=1e-15, epsrel=1e-12, limit=500)
            Z += I; N += J
    return N / Z if Z > 0 else 0.0


def switching_Q_large(U, c_eff, g_eff, lam_eff, n=128):
    """Infinite-M conditional two-allele telegraph Q for generalized c_eff."""
    a = 2.0 * float(U) * float(g_eff); c = float(c_eff); lam = float(lam_eff)
    if c <= 0.0 or a <= 0.0 or lam <= 0.0:
        if lam <= 0.0:
            return qs_exact_b(2.0 * 0.0 + 0.0, 0.0) if False else 0.0
        return 0.0
    st = _large_setup(a, c)
    if st is None:
        return 0.0
    eps = lam / st['ap']
    if eps <= 1.0:
        return float(_large_small_Q(st, lam, n=int(n)))
    return float(_large_direct_Q(st, lam))


def switching_Q_fvm(Nc, U, c_eff, g_eff, lam_eff, Nseg=512):
    """Generalized fixed-p telegraph Q using fitted finite-volume solver."""
    M = 0.2 * float(Nc)
    g = float(g_eff); c = abs(float(c_eff)); a = 2.0 * float(U) * abs(g)
    if g > 0:
        roots = np.sort(np.roots([-a, a - 2.0 * c, c]))
        r1, r2 = map(float, roots); vlo = 1.0 - r2; vhi = r2
    else:
        vlo, vhi = 0.0, 1.0; r1, r2 = 0.0, 1.0
    Fp = abs(a * (r2 - r1)) if g > 0 else abs(2.0 * c)
    delta = math.sqrt(max(vlo * (1.0 - vlo), 1e-12) / (M * max(Fp, 1e-30))) if Fp > 0 else 0.01
    def seg(x0, x1, N, target_end):
        L = x1 - x0; target = max(delta / 20.0, 1e-10)
        if target >= L / N:
            return np.linspace(x0, x1, N + 1)
        lo, hi = 1e-12, 2.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            val = float('inf') if mid * N > 500 else target * math.expm1(mid * N) / math.expm1(mid)
            if val < L: lo = mid
            else: hi = mid
        aa = 0.5 * (lo + hi); h = target * np.exp(aa * np.arange(N, dtype=float)); h *= L / h.sum()
        if target_end == 'left':
            return x0 + np.concatenate([[0.0], np.cumsum(h)])
        h = h[::-1]
        return x0 + np.concatenate([[0.0], np.cumsum(h)])
    e1 = seg(0.0, vlo, Nseg, 'right') if vlo > 0 else np.array([0.0])
    e2 = seg(vlo, 0.5, Nseg, 'left'); e3 = seg(0.5, vhi, Nseg, 'right')
    e4 = seg(vhi, 1.0, Nseg, 'left') if vhi < 1 else np.array([1.0])
    edges = np.unique(np.concatenate([e1, e2, e3, e4]))
    Nv = len(edges) - 1; cent = 0.5 * (edges[:-1] + edges[1:]); hcell = edges[1:] - edges[:-1]
    xf = edges[1:-1]; xL = cent[:-1]; xR = cent[1:]; hf = xR - xL
    D = xf * (1.0 - xf) / (2.0 * M); Dp = (1.0 - 2.0 * xf) / (2.0 * M); vv = xf * (1.0 - xf)
    CLs = []; CRs = []
    for sgn in (1.0, -1.0):
        bb = 2.0 * float(U) * g * sgn * vv + float(c_eff) * (1.0 - 2.0 * xf)
        cx = bb - Dp
        ca = np.zeros_like(cx); cb = np.zeros_like(cx)
        m0 = D <= 0
        ca[m0] = np.where(cx[m0] >= 0, cx[m0], 0.0); cb[m0] = np.where(cx[m0] >= 0, 0.0, cx[m0])
        mD = ~m0; lm = np.zeros_like(cx); np.divide(cx * hf, D, out=lm, where=mD)
        ms = mD & (np.abs(lm) < 1e-14)
        ca[ms] = D[ms] / hf[ms] + cx[ms] / 2.0; cb[ms] = -D[ms] / hf[ms] + cx[ms] / 2.0
        mp_ = mD & (lm >= 1e-14); e = np.zeros_like(cx); idx = mp_ & (lm < 700.0); e[idx] = np.exp(-lm[idx]); den = 1.0 - e
        ca[mp_] = cx[mp_] / den[mp_]; cb[mp_] = -cx[mp_] * e[mp_] / den[mp_]
        mn = mD & (lm <= -1e-14); e2 = np.zeros_like(cx); idx2 = mn & (lm > -700.0); e2[idx2] = np.exp(lm[idx2]); den2 = e2 - 1.0
        ca[mn] = cx[mn] * e2[mn] / den2[mn]; cb[mn] = -cx[mn] / den2[mn]
        CLs.append(ca); CRs.append(cb)
    rows = []; cols = []; data = []; fidx = np.arange(Nv - 1)
    for si in (0, 1):
        left = si * Nv + fidx; right = left + 1; cl = CLs[si]; cr = CRs[si]
        rows += [left, left, right, right]; cols += [left, right, left, right]; data += [-cl, -cr, cl, cr]
    jidx = np.arange(Nv); row0 = jidx; row1 = Nv + jidx
    for row, col, val in [(row0, row0, -lam_eff * hcell), (row0, row1, lam_eff * hcell),
                          (row1, row1, -lam_eff * hcell), (row1, row0, lam_eff * hcell)]:
        rows.append(row); cols.append(col); data.append(val)
    rows = np.concatenate(rows); cols = np.concatenate(cols); data = np.concatenate(data)
    A = sparse.csr_matrix((data, (rows, cols)), shape=(2 * Nv, 2 * Nv))
    mx = np.zeros(2 * Nv); np.maximum.at(mx, A.indices, np.abs(A.data)); mx[(~np.isfinite(mx)) | (mx == 0)] = 1.0
    A = sparse.diags(1.0 / mx) @ A
    A = A.tolil(); row = 2 * Nv - 1; A[row, :] = 0
    for j in range(Nv): A[row, j] = 1.0; A[row, Nv + j] = 1.0
    rhs = np.zeros(2 * Nv); rhs[row] = 1.0
    sol = spsolve(A.tocsr(), rhs)
    qv = sol.reshape(2, Nv); Z = float(np.sum(qv.sum(axis=0) * hcell))
    return float(2.0 * np.sum(qv.sum(axis=0) * cent * (1.0 - cent) * hcell) / Z)


def switching_Q_fvm_banded(Nc, U, c_eff, g_eff, lam_eff, Nseg=16384):
    """Fast interleaved block-tridiagonal (bandwidth-2) FVM telegraph Q.

    Equivalent to the Stage 2 16,384-segment finite-volume solve, but assembled
    in cell-interleaved ordering so the conservative telegraph system has
    bandwidth 2.  A rank-one diagonal normalization at a central cell fixes the
    additive nullspace scale without destroying the banded structure.  The
    returned Q=2 E[v(1-v)] is independent of the normalization choice.
    """
    from scipy.linalg import solve_banded
    Nc = float(Nc); U = float(U); c_eff = abs(float(c_eff)); g = float(g_eff); lam = float(lam_eff)
    M = 0.2 * Nc; a = 2.0 * U * abs(g)
    if g > 0.0:
        roots = np.sort(np.roots([-a, a - 2.0 * c_eff, c_eff]))
        r1, r2 = map(float, roots); vlo = 1.0 - r2; vhi = r2
    else:
        vlo, vhi = 0.0, 1.0; r1, r2 = 0.0, 1.0
    if not (r1 < 0.0 < r2 < 1.0):
        raise ValueError("invalid telegraph roots")
    Fp = abs(a * (r2 - r1)) if g > 0.0 else abs(2.0 * c_eff)
    delta = math.sqrt(max(vlo * (1.0 - vlo), 1e-12) / (M * max(Fp, 1e-30))) if Fp > 0 else 0.01
    def seg(x0, x1, N, target_end):
        L = x1 - x0; target = max(delta / 20.0, 1e-10)
        if target >= L / N:
            return np.linspace(x0, x1, N + 1)
        lo, hi = 1e-12, 2.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            val = float('inf') if mid * N > 500 else target * math.expm1(mid * N) / math.expm1(mid)
            if val < L: lo = mid
            else: hi = mid
        aa = 0.5 * (lo + hi); h = target * np.exp(aa * np.arange(N, dtype=float)); h *= L / h.sum()
        if target_end == 'left':
            return x0 + np.concatenate([[0.0], np.cumsum(h)])
        h = h[::-1]
        return x0 + np.concatenate([[0.0], np.cumsum(h)])
    e1 = seg(0.0, vlo, Nseg, 'right') if vlo > 0.0 else np.array([0.0])
    e2 = seg(vlo, 0.5, Nseg, 'left'); e3 = seg(0.5, vhi, Nseg, 'right')
    e4 = seg(vhi, 1.0, Nseg, 'left') if vhi < 1.0 else np.array([1.0])
    edges = np.unique(np.concatenate([e1, e2, e3, e4]))
    Nv = len(edges) - 1
    cent = 0.5 * (edges[:-1] + edges[1:]); hcell = edges[1:] - edges[:-1]
    xf = edges[1:-1]; xL = cent[:-1]; xR = cent[1:]; hf = xR - xL
    D = xf * (1.0 - xf) / (2.0 * M); Dp = (1.0 - 2.0 * xf) / (2.0 * M); vv = xf * (1.0 - xf)
    CLs = []; CRs = []
    for sgn in (1.0, -1.0):
        bb = 2.0 * U * g * sgn * vv + float(c_eff) * (1.0 - 2.0 * xf)
        cx = bb - Dp
        ca = np.zeros_like(cx); cb = np.zeros_like(cx)
        m0 = D <= 0
        ca[m0] = np.where(cx[m0] >= 0, cx[m0], 0.0); cb[m0] = np.where(cx[m0] >= 0, 0.0, cx[m0])
        mD = ~m0; lm = np.zeros_like(cx); np.divide(cx * hf, D, out=lm, where=mD)
        ms = mD & (np.abs(lm) < 1e-14)
        ca[ms] = D[ms] / hf[ms] + cx[ms] / 2.0; cb[ms] = -D[ms] / hf[ms] + cx[ms] / 2.0
        mp_ = mD & (lm >= 1e-14); e = np.zeros_like(cx); idx = mp_ & (lm < 700.0); e[idx] = np.exp(-lm[idx]); den = 1.0 - e
        ca[mp_] = cx[mp_] / den[mp_]; cb[mp_] = -cx[mp_] * e[mp_] / den[mp_]
        mn = mD & (lm <= -1e-14); e2 = np.zeros_like(cx); idx2 = mn & (lm > -700.0); e2[idx2] = np.exp(lm[idx2]); den2 = e2 - 1.0
        ca[mn] = cx[mn] * e2[mn] / den2[mn]; cb[mn] = -cx[mn] / den2[mn]
        CLs.append(ca); CRs.append(cb)
    d_sp0 = np.zeros(Nv); d_sp1 = np.zeros(Nv)
    l0 = np.zeros(Nv); l1 = np.zeros(Nv); u0 = np.zeros(Nv); u1 = np.zeros(Nv)
    for si, (cl, cr) in enumerate(zip(CLs, CRs)):
        ds = d_sp0 if si == 0 else d_sp1
        ls = l0 if si == 0 else l1; us = u0 if si == 0 else u1
        ds[:-1] += -cl; ds[1:] += cr
        ls[1:] = cl; us[:-1] = -cr
    N2 = 2 * Nv; j = np.arange(Nv); r0 = 2 * j
    diag = np.zeros(N2); upper1 = np.zeros(N2 - 1); lower1 = np.zeros(N2 - 1)
    upper2 = np.zeros(N2 - 2); lower2 = np.zeros(N2 - 2)
    diag[r0] = d_sp0 - lam * hcell; diag[r0 + 1] = d_sp1 - lam * hcell
    upper1[r0] = lam * hcell; lower1[r0] = lam * hcell
    if Nv > 1:
        j2 = j[:-1]
        upper2[2 * j2] = u0[:-1]; lower2[2 * j2] = l0[1:]
        upper2[2 * j2 + 1] = u1[:-1]; lower2[2 * j2 + 1] = l1[1:]
    rowmax = np.maximum.reduce([
        np.abs(diag), np.r_[np.abs(upper1), 0.0], np.r_[0.0, np.abs(lower1)],
        np.r_[np.abs(upper2), 0.0, 0.0], np.r_[0.0, 0.0, np.abs(lower2)]])
    rowmax[rowmax == 0] = 1.0
    diag /= rowmax; upper1 /= rowmax[:-1]; lower1 /= rowmax[1:]
    upper2 /= rowmax[:-2]; lower2 /= rowmax[2:]
    ab = np.zeros((5, N2))
    ab[2, :] = diag
    ab[1, 1:] = upper1; ab[3, :-1] = lower1
    ab[0, 2:] = upper2; ab[4, :-2] = lower2
    # Rank-one normalization via additive diagonal (keeps bandwidth 2).
    kfix = Nv if Nv < N2 else (N2 // 2)
    ab[2, kfix] += 1.0
    rhs = np.zeros(N2); rhs[kfix] = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sol = solve_banded((2, 2), ab, rhs)
    qv = sol.reshape(Nv, 2).T
    Z = float(np.sum(qv.sum(axis=0) * hcell))
    if not (np.isfinite(Z) and abs(Z) > 0.0):
        raise RuntimeError("banded FVM normalization failed")
    return float(2.0 * np.sum(qv.sum(axis=0) * cent * (1.0 - cent) * hcell) / Z)


def switching_Q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff, Nseg=2048):
    """Factored finite-volume telegraph Q for small within-class mutation beta.

    Factoring the mutation-only stationary weight
    W(v)=v^(beta-1)(1-v)^(beta-1) from P=W Q eliminates the boundary power-law
    singularity for small beta=2 M c_eff.  The Q equation is discretized in
    conservative form with exact cell weights int W dv and face factors
    [v(1-v)]^beta, giving fast convergence where the unfactored FVM is slow.
    """
    from scipy.linalg import solve_banded
    from scipy.special import betainc, beta as betafun
    Nc = float(Nc); U = float(U); c_eff = abs(float(c_eff)); g = float(g_eff); lam = float(lam_eff)
    M = 0.2 * Nc; a = 2.0 * U * abs(g)
    if g > 0.0:
        roots = np.sort(np.roots([-a, a - 2.0 * c_eff, c_eff]))
        r1, r2 = map(float, roots); vlo = 1.0 - r2; vhi = r2
    else:
        vlo, vhi = 0.0, 1.0; r1, r2 = 0.0, 1.0
    if not (r1 < 0.0 < r2 < 1.0):
        raise ValueError("invalid telegraph roots")
    Fp = abs(a * (r2 - r1)) if g > 0.0 else abs(2.0 * c_eff)
    delta = math.sqrt(max(vlo * (1.0 - vlo), 1e-12) / (M * max(Fp, 1e-30))) if Fp > 0 else 0.01
    def seg(x0, x1, N, target_end):
        L = x1 - x0; target = max(delta / 20.0, 1e-10)
        if target >= L / N:
            return np.linspace(x0, x1, N + 1)
        lo, hi = 1e-12, 2.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            val = float('inf') if mid * N > 500 else target * math.expm1(mid * N) / math.expm1(mid)
            if val < L: lo = mid
            else: hi = mid
        aa = 0.5 * (lo + hi); h = target * np.exp(aa * np.arange(N, dtype=float)); h *= L / h.sum()
        if target_end == 'left':
            return x0 + np.concatenate([[0.0], np.cumsum(h)])
        h = h[::-1]
        return x0 + np.concatenate([[0.0], np.cumsum(h)])
    e1 = seg(0.0, vlo, Nseg, 'right') if vlo > 0 else np.array([0.0])
    e2 = seg(vlo, 0.5, Nseg, 'left'); e3 = seg(0.5, vhi, Nseg, 'right')
    e4 = seg(vhi, 1.0, Nseg, 'left') if vhi < 1 else np.array([1.0])
    edges = np.unique(np.concatenate([e1, e2, e3, e4]))
    Nv = len(edges) - 1
    cent = 0.5 * (edges[:-1] + edges[1:]); hf = cent[1:] - cent[:-1]
    vf = edges[1:-1]
    beta = 2.0 * M * c_eff
    Bb = betafun(beta, beta)
    wcell = Bb * (betainc(beta, beta, edges[1:]) - betainc(beta, beta, edges[:-1]))
    B1 = betafun(beta + 1.0, beta + 1.0)
    mcell = 2.0 * B1 * (betainc(beta + 1.0, beta + 1.0, edges[1:]) - betainc(beta + 1.0, beta + 1.0, edges[:-1]))
    gface = np.power(vf * (1.0 - vf), beta)
    N2 = 2 * Nv
    diag = np.zeros(N2); upper1 = np.zeros(N2 - 1); lower1 = np.zeros(N2 - 1)
    upper2 = np.zeros(N2 - 2); lower2 = np.zeros(N2 - 2)
    j = np.arange(Nv); r0 = 2 * j
    diag[r0] += lam * wcell; diag[r0 + 1] += lam * wcell
    upper1[r0] = -lam * wcell; lower1[r0] = -lam * wcell
    jj = np.arange(Nv - 1)
    for si, sgn in [(0, 1.0), (1, -1.0)]:
        cj = gface * (sgn * a / 2.0 + 1.0 / (2.0 * M * hf))
        cjp = gface * (sgn * a / 2.0 - 1.0 / (2.0 * M * hf))
        if si == 0:
            diag[2 * jj] += cj; upper2[2 * jj] += cjp
            lower2[2 * jj] -= cj; diag[2 * jj + 2] -= cjp
        else:
            diag[2 * jj + 1] += cj; upper2[2 * jj + 1] += cjp
            lower2[2 * jj + 1] -= cj; diag[2 * jj + 3] -= cjp
    rowmax = np.maximum.reduce([
        np.abs(diag), np.r_[np.abs(upper1), 0.0], np.r_[0.0, np.abs(lower1)],
        np.r_[np.abs(upper2), 0.0, 0.0], np.r_[0.0, 0.0, np.abs(lower2)]])
    rowmax[rowmax == 0] = 1.0
    diag /= rowmax; upper1 /= rowmax[:-1]; lower1 /= rowmax[1:]
    upper2 /= rowmax[:-2]; lower2 /= rowmax[2:]
    ab = np.zeros((5, N2)); ab[2, :] = diag
    ab[1, 1:] = upper1; ab[3, :-1] = lower1
    ab[0, 2:] = upper2; ab[4, :-2] = lower2
    kfix = 2 * (Nv // 2)
    ab[2, kfix] += 1.0; rhs = np.zeros(N2); rhs[kfix] = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sol = solve_banded((2, 2), ab, rhs)
    Qv = sol.reshape(Nv, 2).T
    Z = float(np.sum((Qv[0] + Qv[1]) * wcell))
    num = float(np.sum((Qv[0] + Qv[1]) * mcell))
    if not (np.isfinite(Z) and abs(Z) > 0.0):
        raise RuntimeError("factored FVM normalization failed")
    return float(num / Z)


def switching_Q(Nc, U, c_eff, g_eff, lam_eff, return_sens=False, basis_cache=None,
                high_nseg=16384, symmetric=False):
    """Hybrid generalized switching Q.

    Low-Nc (x <= 9.5 + beta-derivative margin) uses the generalized Jacobi
    spectral solver matching Stage 2.  At high Nc, the symmetric q=2/3 case
    uses the Stage-2 16,384-segment banded FVM; generalized q with small
    within-class beta (<0.5) uses the factored FVM that removes the boundary
    power-law singularity, and larger beta uses the banded Stage-2 FVM.
    """
    Nc = float(Nc); lam_eff = float(lam_eff); c_eff = float(c_eff)
    M = 0.2 * Nc; beta = 2.0 * M * c_eff
    if lam_eff <= 0.0 or g_eff == 0.0:
        if g_eff == 0.0:
            q0 = beta / (2.0 * beta + 1.0) if beta > 0 else 0.0
            return (q0, 0.0) if return_sens else q0
        q0 = qs_exact_b(beta, 4.0 * M * U * abs(g_eff))
        return (q0, 0.0) if return_sens else q0
    if math.log10(Nc) <= LOW_X + 2.0e-3:
        if beta > 1.0e-8:
            try:
                key = round(beta, 11)
                if basis_cache is not None:
                    basis = basis_cache.get(key)
                    if basis is None:
                        basis = jacobi_symmetric_basis(beta, N=160)
                        basis_cache[key] = basis
                else:
                    basis = jacobi_symmetric_basis(beta, N=160)
                q0 = spectral_Q_from_basis(basis, M, U, g_eff, lam_eff)
                if not return_sens:
                    return q0
                h = 1.0e-3
                qp = spectral_Q_from_basis(basis, M, U, g_eff, lam_eff * math.exp(h))
                qm = spectral_Q_from_basis(basis, M, U, g_eff, lam_eff * math.exp(-h))
                return q0, (qp - qm) / (2.0 * h)
            except Exception:
                pass
        # tiny-beta fallback: singularity-aware factored finite volume
        ns = 2048
        q0 = switching_Q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff, Nseg=ns)
        if not return_sens:
            return q0
        h = 1.0e-3
        qp = switching_Q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff * math.exp(h), Nseg=1024)
        qm = switching_Q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff * math.exp(-h), Nseg=1024)
        return q0, (qp - qm) / (2.0 * h)
    # high-Nc finite-M solver selection
    if (not symmetric) and beta < 0.5:
        q0 = switching_Q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff, Nseg=2048)
        if not return_sens:
            return q0
        h = 1.0e-3
        qp = switching_Q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff * math.exp(h), Nseg=1024)
        qm = switching_Q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff * math.exp(-h), Nseg=1024)
        return q0, (qp - qm) / (2.0 * h)
    q0 = switching_Q_fvm_banded(Nc, U, c_eff, g_eff, lam_eff, Nseg=int(high_nseg))
    if not return_sens:
        return q0
    h = 1.0e-3
    nsens = min(int(high_nseg), 2048)
    qp = switching_Q_fvm_banded(Nc, U, c_eff, g_eff, lam_eff * math.exp(h), Nseg=nsens)
    qm = switching_Q_fvm_banded(Nc, U, c_eff, g_eff, lam_eff * math.exp(-h), Nseg=nsens)
    return q0, (qp - qm) / (2.0 * h)


def _H_QW(Nc, mu, q, n_low, n_high, p_only=None):
    """Return H, QW and p moments at chosen class quadrature order."""
    p, w, meta = p_quad_q(Nc, mu, 0.0, 0.0, q, n_low=n_low, n_high=n_high) if p_only is None else p_only
    M = 0.2 * float(Nc)
    H = float(np.sum(w * 2.0 * p * (1.0 - p)))
    bW = M * float(mu) * (2.0 * (1.0 - p) * (1.0 - q) + q * p)
    QW = float(np.sum(w * (1.0 - p) ** 2 * (bW / (2.0 * bW + 1.0))))
    return H, QW, p, w, meta


def _qs_eval_nodes(p, w, bS, M, U, g, lam, Nc, full, basis_cache, high_nseg, symmetric_q):
    QS = 0.0; dT_dloglam = 0.0
    for pp, ww, b in zip(p, w, bS):
        if b <= 0.0:
            Q = 0.0; dQ = 0.0
        elif g == 0.0:
            Q = b / (2.0 * b + 1.0); dQ = 0.0
        elif lam <= 0.0:
            Q = qs_exact_b(b, 4.0 * M * U * abs(g) * pp * pp); dQ = 0.0
        else:
            c_eff = b / (2.0 * M)
            if full:
                Q, dQ = switching_Q(Nc, U, c_eff, g * pp * pp, lam * pp,
                                    return_sens=True, basis_cache=basis_cache,
                                    high_nseg=high_nseg, symmetric=symmetric_q)
            else:
                Q = switching_Q(Nc, U, c_eff, g * pp * pp, lam * pp,
                                return_sens=False, basis_cache=basis_cache,
                                high_nseg=high_nseg, symmetric=symmetric_q)
                dQ = 0.0
        QS += ww * pp * pp * Q
        if full:
            dT_dloglam += ww * pp * pp * dQ
    return float(QS), float(dT_dloglam)


def _T_core(Nc, mu, U, delta, g, lam, q, full=False, basis_cache=None, root_rel=0.0,
            root_quad_err=0.0):
    """Core generalized stationary point; optional diagnostics and lambda sensitivity."""
    Nc = float(Nc); mu = float(mu); U = float(U); delta = float(delta)
    q = float(q); g = float(g); lam = float(lam)
    if q == 0.0:
        M = 0.2 * Nc
        b0 = 2.0 * M * mu
        if g == 0.0:
            QS1 = b0 / (2.0 * b0 + 1.0)
        elif lam <= 0.0:
            QS1 = qs_exact_b(b0, 4.0 * M * U * abs(g))
        else:
            QS1 = switching_Q(Nc, U, b0 / (2.0 * M), g, lam, return_sens=False,
                              basis_cache={}, high_nseg=16384, symmetric=False)
        T_p1 = float(QS1)
        QW0 = b0 / (2.0 * b0 + 1.0) if b0 > 0.0 else 0.0
        T_p0 = float(QW0)
        c = 4.0 * M * U * delta
        if c >= 0.0:
            e = math.exp(-c) if c < 745.0 else 0.0
            w1 = 1.0 / (1.0 + e); w0 = 1.0 - w1
        else:
            e = math.exp(c) if c > -745.0 else 0.0
            w0 = 1.0 / (1.0 + e); w1 = 1.0 - w0
        return dict(T=float('nan'), H=float('nan'), QW=float('nan'), QS=float('nan'),
                    p_mean=float('nan'), p_min=0.0, p_max=1.0, beta_class=0.0, c_class=float(c),
                    pquad_err=1.0e-9, H_quad_err=0.0, QW_quad_err=0.0, qs_quad_err=0.0,
                    trunc_err=0.0, root_err=0.0, interp_T=0.0, T_err_base=float('nan'),
                    dT_dloglambda=0.0, degenerate_q0=True, stationary_measure_nonunique=True,
                    boundary_T_p0=T_p0, boundary_T_p1=T_p1,
                    boundary_weights=[float(w0), float(w1)],
                    T_right_limit_q0plus=float(w0 * T_p0 + w1 * T_p1))
    symmetric_q = abs(q - 2.0 / 3.0) < 1e-12
    high_nseg = 16384
    if basis_cache is None:
        basis_cache = {}
    M = 0.2 * Nc
    p_hi, w_hi, meta_hi = p_quad_q(Nc, mu, U, delta, q, n_low=32, n_high=24)
    H = float(np.sum(w_hi * 2.0 * p_hi * (1.0 - p_hi)))
    bW_hi = M * mu * (2.0 * (1.0 - p_hi) * (1.0 - q) + q * p_hi)
    QW = float(np.sum(w_hi * (1.0 - p_hi) ** 2 * (bW_hi / (2.0 * bW_hi + 1.0))))
    if q <= 0.0:
        H = 0.0; QW = 0.0
    if full:
        p_lo, w_lo, meta_lo = p_quad_q(Nc, mu, U, delta, q, n_low=16, n_high=12)
        H_lo = float(np.sum(w_lo * 2.0 * p_lo * (1.0 - p_lo)))
        bW_lo = M * mu * (2.0 * (1.0 - p_lo) * (1.0 - q) + q * p_lo)
        QW_lo = float(np.sum(w_lo * (1.0 - p_lo) ** 2 * (bW_lo / (2.0 * bW_lo + 1.0))))
        if q <= 0.0:
            H_lo = 0.0; QW_lo = 0.0
        H_quad_err = abs(H - H_lo); QW_quad_err = abs(QW - QW_lo)
    else:
        H_quad_err = QW_quad_err = 0.0
    # QS class quadrature: retain Stage-2 4/4 convention at q=2/3 and q=0;
    # for generalized q use adaptive order whenever within-class beta is small.
    p, w, meta = p_quad_q(Nc, mu, U, delta, q, n_low=4, n_high=4)
    bS = M * mu * (2.0 * p * (1.0 - q) + q * (1.0 - p))
    QS, dT_dloglam = _qs_eval_nodes(p, w, bS, M, U, g, lam, Nc, full, basis_cache, high_nseg, symmetric_q)
    qs_quad_err = 0.0
    if q > 0.0 and not symmetric_q:
        if float(np.min(bS)) < 0.02:
            prev = QS; qs_quad_err = 1.0e-9
            for nord in (8, 16, 32, 64, 128):
                pn, wn, _ = p_quad_q(Nc, mu, U, delta, q, n_low=nord, n_high=nord)
                bn = M * mu * (2.0 * pn * (1.0 - q) + q * (1.0 - pn))
                val, dval = _qs_eval_nodes(pn, wn, bn, M, U, g, lam, Nc, full,
                                           basis_cache, high_nseg, symmetric_q)
                diff = abs(val - prev)
                prev = val; QS = val; dT_dloglam = dval
                qs_quad_err = max(1.0e-9, 5.0 * diff)
                if diff <= 5.0e-8:
                    break
        else:
            # validated unpinned-order allowance (sample max |QS16-QS4| 5.1e-9)
            qs_quad_err = 2.0e-8
    T = H + QW + QS
    if full:
        extra_quad = 2.0e-6 if (q > 0.0 and not symmetric_q) else 0.0
        pquad_err = max(1.0e-9, 0.01 * H_quad_err + QW_quad_err + qs_quad_err) + extra_quad
        if extra_quad > 0.0:
            qs_quad_err = max(qs_quad_err, extra_quad)
        x = math.log10(Nc)
        trunc_err = 0.0
        if g > 0.0 and lam > 0.0:
            if x > LOW_X + 1e-12:
                trunc_err = float(1.0e-6 * np.sum(w * p * p))
                if not symmetric_q:
                    trunc_err += 4.0e-6
            elif not symmetric_q:
                trunc_err = float(1.0e-8 * np.sum(w * p * p) + 1.0e-6)
        root_err = float(abs(dT_dloglam) * root_rel + root_quad_err) if lam > 0.0 else 0.0
        interp_T = E_INTERP_T_EXACT if (g > 0.0 and lam <= 0.0) else E_INTERP_T
        T_err_base = trunc_err + pquad_err + root_err + interp_T
    else:
        pquad_err = trunc_err = root_err = interp_T = T_err_base = 0.0
        dT_dloglam = 0.0
    return dict(T=float(T), H=float(H), QW=float(QW), QS=float(QS),
                p_mean=float(np.sum(w_hi * p_hi)),
                p_min=float(np.min(p_hi)), p_max=float(np.max(p_hi)),
                beta_class=float(meta_hi['beta']), c_class=float(meta_hi['c']),
                pquad_err=float(pquad_err), H_quad_err=float(H_quad_err),
                QW_quad_err=float(QW_quad_err), qs_quad_err=float(qs_quad_err),
                trunc_err=float(trunc_err), root_err=float(root_err),
                interp_T=float(interp_T), T_err_base=float(T_err_base),
                dT_dloglambda=float(dT_dloglam))


def stationary_point(Nc, mu, U, delta, g, lam, q, full=False, root_rel=0.0,
                     root_quad_err=0.0):
    """Return generalized stationary T, H, QW, QS, p moments at one Nc."""
    return _T_core(Nc, mu, U, delta, g, lam, q, full=full, root_rel=root_rel,
                   root_quad_err=root_quad_err)


def stationary_T_only(Nc, mu, U, delta, g, lam, q):
    """Fast generalized T evaluation (no diagnostics)."""
    return _T_core(Nc, mu, U, delta, g, lam, q, full=False)['T']


def stationary_beta_point(Nc, mu, U, delta, g, lam, q, h=1e-3):
    Nc = float(Nc)
    Tp = stationary_T_only(Nc * math.exp(h), mu, U, delta, g, lam, q)
    Tm = stationary_T_only(Nc * math.exp(-h), mu, U, delta, g, lam, q)
    t0 = stationary_point(Nc, mu, U, delta, g, lam, q)
    beta = (math.log(Tp) - math.log(Tm)) / (2.0 * h)
    t0['beta'] = float(beta); t0['T_plus'] = float(Tp); t0['T_minus'] = float(Tm)
    return t0
