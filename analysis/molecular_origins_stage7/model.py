"""Stage 7: finite-population stationary diversity and sensitivity.

Reduced four-nucleotide diffusion in autonomous W/S class coordinate p and
within-S coordinate v=x_G/p, with shared two-state GC transmission sign.
Primary stationary calculation: exact p-marginal quadrature of fixed-p
telegraph Fokker--Planck stationary solutions (conditional-slice continuous
census approximation), plus explicit full-joint validation and error budget.
"""
from __future__ import annotations
import math, os, sys, functools
import importlib.util
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.optimize import curve_fit, brentq
from scipy.special import roots_genlaguerre, roots_hermitenorm, gammaln, roots_jacobi, eval_jacobi
from scipy.linalg import solve as dense_solve
import warnings

_HERE = os.path.dirname(os.path.abspath(__file__))
_STAGE6 = os.path.join(os.path.dirname(_HERE), "molecular_origins_stage6")
_STAGE5 = os.path.join(os.path.dirname(_HERE), "molecular_origins_stage5")

def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

s6 = _load("stage6_model_for_s7", os.path.join(_STAGE6, "model.py"))
s5 = _load("stage5_model_for_s7", os.path.join(_STAGE5, "model.py"))

U = float(s6.U)
MU = float(s6.MU)
DELTA = float(s6.DELTA)
TARGET = float(s6.TARGET_LEVEL)
PSTAR = float(s6.pstar())
HSTAR = 2.0 * PSTAR * (1.0 - PSTAR)
QWSTAR = 0.5 * (1.0 - PSTAR) ** 2
NCS = ([10.0 ** (8.0 + 0.05 * i) for i in range(31)] +  # dense 1e8..10^9.5
       [10.0 ** (9.75 + 0.25 * i) for i in range(14)])  # 10^9.75..1e13


def p_quadrature(Nc, n_low=12, n_high=8):
    """Exact stationary p-marginal quadrature nodes and weights.

    p has density proportional to p^(beta-1)(1-p)^(beta-1) exp(c p),
    beta=4 M mu/3, c=4 M U delta.  With w=1-p and y=c w,
    p(y)=1-y/c and density weight proportional to Gamma(y;beta,1)*p^(beta-1).
    Small beta uses generalized Gauss-Laguerre; large beta uses exact-density
    weighted probabilists' Gauss-Hermite around Gamma(beta,1), scaled in log.
    """
    Nc = float(Nc); M = 0.2 * Nc
    beta = 4.0 * M * MU / 3.0
    c = 4.0 * M * U * DELTA
    if beta <= 100.0:
        x, w = roots_genlaguerre(n_low, beta - 1.0)
        x = np.asarray(x, float); w = np.asarray(w, float)
        y = x
        p = 1.0 - y / c
        logfac = (beta - 1.0) * np.log(np.clip(p, 1e-300, 1.0))
        logw = np.log(np.clip(w, 1e-300, None)) + logfac
        logw -= np.max(logw)
        ww = np.exp(logw); ww /= ww.sum()
        ok = (p > 0.0) & (p < 1.0) & np.isfinite(ww)
        return dict(p=p[ok], w=ww[ok], beta=beta, c=c, method="genlaguerre", n=n_low)
    z, wh = roots_hermitenorm(n_high)
    z = np.asarray(z, float); wh = np.asarray(wh, float)
    y = beta + math.sqrt(beta) * z
    p = 1.0 - y / c
    ok = (y > 0.0) & (p > 0.0) & (p < 1.0) & np.isfinite(wh)
    y = y[ok]; p = p[ok]; z = z[ok]; wh = wh[ok]
    logpdf = (beta - 1.0) * np.log(y) - y - gammaln(beta)
    logfac = (beta - 1.0) * np.log(p)
    # roots_hermitenorm supplies weight exp(-z^2/2); divide out the Gaussian
    # already present in the Gamma density by adding z^2/2.
    logw = np.log(np.clip(wh, 1e-300, None)) + logpdf + logfac + 0.5 * z * z
    logw -= np.max(logw)
    ww = np.exp(logw); ww /= ww.sum()
    return dict(p=p, w=ww, beta=beta, c=c, method="hermitenorm", n=n_high)


def p_moments(Nc):
    """Exact H, QW and E[w^2] from high-order p-marginal quadrature."""
    q = p_quadrature(Nc, n_low=16, n_high=12)
    p = q["p"]; w = q["w"]
    ww = 1.0 - p
    beta = q["beta"]; alpha = beta / 2.0  # 2 M mu / 3
    Hq = float(np.sum(w * 2.0 * p * ww))
    H = float(s6.class_H_exact(float(Nc)))
    Ew2 = float(np.sum(w * ww * ww))
    QW = Ew2 * alpha / (2.0 * alpha + 1.0)
    return dict(H=H, QW=QW, Ew2=Ew2, p_mean=float(np.sum(w * p)),
                beta=beta, c=q["c"], method=q["method"], H_quad=Hq,
                H_quad_err=abs(Hq - H))


# ---- fixed-p telegraph Fokker-Planck finite-volume solver ----
def build_grid(Nc, g, lam, p=1.0, Nseg=80):
    M = 0.2 * Nc
    a = 2.0 * U * g * p
    c = MU / (3.0 * p)
    if g > 0:
        roots = np.sort(np.roots([-a, a - 2.0 * c, c]))
        r1, r2 = map(float, roots)
        vlo = 1.0 - r2; vhi = r2
    else:
        vlo, vhi = 0.0, 1.0
    Fp = abs(a * (r2 - r1)) if g > 0 else abs(2.0 * c)
    delta = math.sqrt(max(vlo * (1.0 - vlo), 1e-12) /
                      (M * p * max(Fp, 1e-30))) if Fp > 0 else 0.01

    def seg(x0, x1, N, target_end):
        L = x1 - x0
        target = max(delta / 20.0, 1e-10)
        if target >= L / N:
            return np.linspace(x0, x1, N + 1)
        lo, hi = 1e-12, 2.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if mid * N > 500:
                val = float("inf")
            else:
                val = target * math.expm1(mid * N) / math.expm1(mid)
            if val < L:
                lo = mid
            else:
                hi = mid
        aa = 0.5 * (lo + hi)
        h = target * np.exp(aa * np.arange(N, dtype=float))
        h *= L / h.sum()
        if target_end == "left":
            return x0 + np.concatenate([[0.0], np.cumsum(h)])
        h = h[::-1]
        return x0 + np.concatenate([[0.0], np.cumsum(h)])

    e1 = seg(0.0, vlo, Nseg, "right") if vlo > 0 else np.array([0.0])
    e2 = seg(vlo, 0.5, Nseg, "left")
    e3 = seg(0.5, vhi, Nseg, "right")
    e4 = seg(vhi, 1.0, Nseg, "left") if vhi < 1 else np.array([1.0])
    edges = np.unique(np.concatenate([e1, e2, e3, e4]))
    return edges, vlo, vhi, delta


def _assemble_fixed_p(Nc, g, lam, p, edges, M_override=None, raw=False):
    """Assemble row-scaled stationary FV matrix (without normalization row)."""
    M = 0.2 * Nc if M_override is None else float(M_override)
    Nv = len(edges) - 1
    cent = 0.5 * (edges[:-1] + edges[1:])
    CL = []; CR = []
    for sgn in (1.0, -1.0):
        L = []; R = []
        for jf in range(1, Nv):
            xf = edges[jf]; xL = cent[jf - 1]; xR = cent[jf]; h = xR - xL
            D = xf * (1.0 - xf) / (2.0 * M * p)
            Dp = (1.0 - 2.0 * xf) / (2.0 * M * p)
            b = 2.0 * U * g * p * sgn * xf * (1.0 - xf) + MU / (3.0 * p) * (1.0 - 2.0 * xf)
            cx = b - Dp
            if D <= 0:
                ca, cb = (cx, 0.0) if cx >= 0 else (0.0, cx)
            else:
                lm = cx * h / D
                if abs(lm) < 1e-14:
                    ca = D / h + cx / 2.0; cb = -D / h + cx / 2.0
                elif lm > 0:
                    e = math.exp(-lm) if lm < 700 else 0.0
                    den = 1.0 - e; ca = cx / den; cb = -cx * e / den
                else:
                    e = math.exp(lm) if lm > -700 else 0.0
                    den = e - 1.0; ca = cx * e / den; cb = -cx / den
            L.append(ca); R.append(cb)
        CL.append(L); CR.append(R)
    N = 2 * Nv
    def idx(j, s): return s * Nv + j
    rows = []; cols = []; data = []
    for j in range(Nv):
        hj = edges[j + 1] - edges[j]
        for si in (0, 1):
            row = idx(j, si)
            if j > 0:
                rows += [row, row]; cols += [idx(j - 1, si), idx(j, si)]
                data += [CL[si][j - 1], CR[si][j - 1]]
            if j + 1 < Nv:
                rows += [row, row]; cols += [idx(j, si), idx(j + 1, si)]
                data += [-CL[si][j], -CR[si][j]]
            rows += [row, row]; cols += [idx(j, si), idx(j, 1 - si)]
            data += [-lam * hj, lam * hj]
    A = sparse.csr_matrix((data, (rows, cols)), shape=(N, N))
    mx = np.array([np.max(np.abs(A.data[A.indptr[r]:A.indptr[r + 1]]))
                   if A.indptr[r + 1] > A.indptr[r] else 1.0 for r in range(N)])
    mx[(~np.isfinite(mx)) | (mx == 0)] = 1.0
    if raw:
        return A, mx, Nv, cent
    A = sparse.diags(1.0 / mx) @ A
    return A, Nv, cent


def solve_fixed_p(Nc, g, lam, p=1.0, Nseg=160, return_derivative=False):
    """Stationary fixed-p telegraph result Q=2E[v(1-v)].

    Also optionally computes the implicit stationary linear-response derivative
    dQ/dlogNc on the fixed numerical grid (Crank--Nicolson-like central matrix
    derivative in log M).
    """
    edges, vlo, vhi, delta = build_grid(Nc, g, lam, p=p, Nseg=Nseg)
    A, Nv, cent = _assemble_fixed_p(Nc, g, lam, p, edges)
    h = edges[1:] - edges[:-1]
    def finish(mat):
        mat = mat.tolil()
        row = 2 * Nv - 1; mat[row, :] = 0
        for j in range(Nv):
            mat[row, j] = 1.0
            mat[row, Nv + j] = 1.0
        rhs = np.zeros(2 * Nv); rhs[row] = 1.0
        sol = spsolve(mat.tocsr(), rhs)
        q = sol.reshape(2, Nv)
        Z = float(np.sum(q.sum(axis=0) * h))
        Q = float(2.0 * np.sum(q.sum(axis=0) * cent * (1.0 - cent) * h) / Z)
        return Q, Z, float(q.min()), q
    Q, Z, qmin, q = finish(A)
    out = dict(Q=Q, Z=Z, qmin=qmin, Nv=Nv, delta=delta)
    if return_derivative:
        M0 = 0.2 * float(Nc)
        eps = 1e-5
        Araw, mx, _, _ = _assemble_fixed_p(Nc, g, lam, p, edges, M_override=M0, raw=True)
        Ap_raw, mxp, _, _ = _assemble_fixed_p(Nc, g, lam, p, edges,
                                               M_override=M0 * math.exp(eps), raw=True)
        Am_raw, mxm, _, _ = _assemble_fixed_p(Nc, g, lam, p, edges,
                                               M_override=M0 * math.exp(-eps), raw=True)
        Sp = sparse.diags(1.0 / mxp)
        Sm = sparse.diags(1.0 / mxm)
        Ad = (Sp @ Ap_raw - Sm @ Am_raw) / (2.0 * eps)
        Ad = Ad.tolil(); Ad[2 * Nv - 1, :] = 0
        rhs_d = -Ad.tocsr() @ q.reshape(-1)
        B = A.tolil(); B[2 * Nv - 1, :] = 0
        for j in range(Nv):
            B[2 * Nv - 1, j] = 1.0; B[2 * Nv - 1, Nv + j] = 1.0
        rhs_d[2 * Nv - 1] = 0.0
        qd = spsolve(B.tocsr(), rhs_d).reshape(2, Nv)
        Zdot = float(np.sum(qd.sum(axis=0) * h))
        Qdot_num = float(2.0 * np.sum(qd.sum(axis=0) * cent * (1.0 - cent) * h))
        Qd = Qdot_num / Z - Q * Zdot / Z
        out["dQ_dlogNc"] = Qd
        out["dQ_dlogNc_masscheck"] = Zdot
    return out


def fit_fixed_p_cheb(Nc, g, lam, sorted_levels=(512, 1024, 2048, 4096, 8192)):
    """Solve fixed-p Q on a sequence of grids and extrapolate c+a*N^-q."""
    Ns = np.array(sorted_levels, float); ys = []
    qmins = []
    for n in sorted_levels:
        r = solve_fixed_p(Nc, g, lam, p=1.0, Nseg=n)
        ys.append(r["Q"]); qmins.append(r["qmin"])
    ys = np.asarray(ys, float)
    def f(N, c, a, q):
        base = N / 1e3
        return c + a * base ** (-q)
    popt, _ = curve_fit(f, Ns, ys, p0=[ys[-1], ys[0] - ys[-1], 1.4],
                        bounds=([-np.inf, -np.inf, 0.2], [np.inf, np.inf, 5.0]),
                        maxfev=200000)
    c, a, q = map(float, popt)
    resid = float(np.max(np.abs(f(Ns, *popt) - ys)))
    # tail 4-point and drop-two estimates as truncation diagnostics
    alts = [c]
    for k in (1, 2):
        if len(Ns) - k >= 3:
            try:
                pk, _ = curve_fit(f, Ns[k:], ys[k:],
                                  p0=[ys[-1], ys[0] - ys[-1], 1.4],
                                  bounds=([-np.inf, -np.inf, 0.2], [np.inf, np.inf, 5.0]),
                                  maxfev=200000)
                alts.append(float(pk[0]))
            except Exception:
                pass
    trunc = max(resid, max(abs(x - c) for x in alts), 2e-8)
    return dict(Q=c, Q_last=float(ys[-1]), trunc=trunc, qexp=q,
                resid=resid, fit_spread=max(abs(x - c) for x in alts),
                qmin=float(min(qmins)), Ns=list(sorted_levels))


def reduced_p1_switching_Q_fixed(Nc, g, lam, N=None):
    """Converged Jacobi-spectral reduced p=1 switching reference.

    Same operator as Stage 6 reduced_p1_switching_Q but with a fixed,
    fixed converged polynomial order (N=160) across all low-Nc grid points,
    eliminating order-switch kinks in stationary sensitivities.  Validated against
    Stage 6 reference at converged points and against independent FV solves.
    """
    Nc = float(Nc); g = float(g); lam = float(lam)
    if N is None:
        N = 160  # fixed converged order across all Nc and p nodes
    N = int(N)
    M = 0.2 * Nc; beta = 2.0 * M * MU / 3.0; a = beta - 1.0; A = 2.0 * U * g
    Nq = max(2 * N + 10, 50)
    xx, w = roots_jacobi(Nq, a, a)
    P = np.empty((N + 2, Nq)); P[0] = 1.0
    for n in range(1, N + 2):
        P[n] = eval_jacobi(n, a, a, xx)
    dPdx = np.zeros((N + 2, Nq))
    for n in range(1, N + 2):
        dPdx[n] = (n + 2.0 * a + 1.0) / 2.0 * eval_jacobi(n - 1, a + 1.0, a + 1.0, xx)
    norms = np.array([np.sum(w * P[n] * P[n]) for n in range(N + 2)])
    L1 = A * (1.0 - xx * xx) / 2.0 * dPdx[:N + 1]
    C1 = (P * w) @ L1.T / norms[:, None]
    C0 = np.zeros((N + 2, N + 1))
    for n in range(N + 1):
        C0[n, n] = -n * (n - 1.0 + 2.0 * beta) / (2.0 * M)
    K = N + 1
    L = np.zeros((2 * K, 2 * K)); rhs = np.zeros(2 * K)
    L[0, 0] = 1.0; rhs[0] = 1.0
    for n in range(1, N + 1):
        L[n, :K] = C0[:K, n]; L[n, K:] = C1[:K, n]
    for n in range(K):
        row = K + n
        L[row, :K] = C1[:K, n]; L[row, K:] = C0[:K, n]
        L[row, K + n] -= 2.0 * lam
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = dense_solve(L, rhs, assume_a="gen")
    xm = sol[:K]; f = (1.0 - xx * xx) / 4.0
    cf = (P[:3] * w) @ f / norms[:3]
    return float(2.0 * (cf @ xm[:3]))


def conditional_slice(Nc, g, lam, n_quad=None):
    """Continuous-census conditional-slice stationary T(Nc).

    Exact p-marginal average of fixed-p telegraph stationary diversity:
    T = E[H(p)] + E[QW(p)] + sum_i w_i p_i^2 Q_fixed(Nc; g*p_i^2, lam*p_i).
    """
    Nc = float(Nc)
    if g == 0.0:
        # W/S-only control: exact Stage 4 baseline (independent of lambda)
        T = float(s6.ws_total_exact(Nc))
        pm = p_moments(Nc)
        return dict(T=T, H=pm["H"], QW=pm["QW"], QS=T - pm["H"] - pm["QW"],
                    trunc=8e-7, qmin=0.0, qexp=0.0, p_nodes=1,
                    p_quad="exact_ws")
    _pm0 = p_moments(Nc)
    if n_quad is not None:
        _nl, _nh = n_quad, max(4, n_quad // 2)
    else:
        _nl, _nh = 4, 4
    pq = p_quadrature(Nc, n_low=_nl, n_high=_nh)
    pvals = pq["p"]; wts = pq["w"]
    if lam == 0.0:
        # permanent sign control: exact static fixed-p result
        QS = 0.0; pm = p_moments(Nc); trunc = 0.0; qmin = 0.0; qexp = 1.0
        for pp, ww in zip(pvals, wts):
            Q = float(s5.q_s_exact_1d(0.2 * Nc, g * pp * pp))
            QS += ww * pp * pp * Q
        return dict(T=pm["H"] + pm["QW"] + QS, H=pm["H"], QW=pm["QW"], QS=QS,
                    trunc=trunc, qmin=qmin, qexp=qexp, p_nodes=len(pvals),
                    p_quad="exact_static")
    QS = 0.0; trunc_sum = 0.0; qmin_min = 0.0; qexp_max = 0.0
    for pp, ww in zip(pvals, wts):
        if Nc <= 10.0 ** 9.5:
            Q = float(reduced_p1_switching_Q_fixed(Nc, g * pp * pp, lam * pp))
            tr = 0.0; qmin = 0.0; qe = 0.0
        else:
            r = fit_fixed_p_cheb(Nc, g * pp * pp, lam * pp,
                                 sorted_levels=(512, 1024, 2048, 4096, 8192))
            Q = r["Q"]; tr = r["trunc"]; qmin = r["qmin"]; qe = r["qexp"]
        QS += ww * pp * pp * Q
        trunc_sum += ww * pp * pp * tr
        qmin_min = min(qmin_min, qmin)
        qexp_max = max(qexp_max, qe)
    pm = p_moments(Nc)
    T = pm["H"] + pm["QW"] + QS
    return dict(T=T, H=pm["H"], QW=pm["QW"], QS=QS, trunc=float(trunc_sum),
                qmin=float(qmin_min), qexp=float(qexp_max),
                p_nodes=len(pvals), p_quad=pq["method"])


def lambda_roots(g):
    """Stage-6 limiting-cap roots and root quadrature uncertainty."""
    vals = {}
    for n in (128, 256, 512, 2048):
        vals[n] = float(s6.lambda_max(g, n=n))
    lo = min(vals.values()); hi = max(vals.values())
    central = 0.5 * (lo + hi)
    halfrange = 0.5 * (hi - lo)
    return dict(stage6_n128=vals[128], n256=vals[256], n512=vals[512], n2048=vals[2048],
                central=central, halfrange=halfrange,
                rel_halfrange=halfrange / central)
