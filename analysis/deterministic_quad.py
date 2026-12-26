"""Robust deterministic component-CDF quadrature for the Stage 3 joint model.

Component CDFs condition on the logit-share factor Z_p.  A fast Gauss-Hermite
rule is used in the smooth regime, with a per-element convergence guard; any
element whose low- and high-order rules disagree is recomputed with a
multi-panel adaptive Gauss-Legendre rule that splits at the saturation
boundary and at all detected 50% conditional-probability transitions.
"""
from __future__ import annotations
import numpy as np
from scipy.special import expit, ndtr
from scipy.stats import norm

BASE_EDGES = np.array([-10.0, -5.0, -2.0, 0.0, 2.0, 5.0, 10.0])
ZGRID = np.linspace(-10.0, 10.0, 61)
MAX_ROOTS = 2


def gh_nodes(n: int):
    x, w = np.polynomial.hermite.hermgauss(int(n))
    return np.sqrt(2.0) * x, w / np.sqrt(np.pi)


def cdf_gh(c: np.ndarray, muT, sigT, muP, sigP, rho: float,
           component: str, k: float, order: int) -> np.ndarray:
    c = np.asarray(c, float)
    if c.ndim == 1:
        c = c[:, None]
    n, nq = c.shape
    c3 = c[:, :, None]
    pos = c3 > 0.0
    z, w = gh_nodes(order)
    Lp = muP[:, None, None] + sigP[:, None, None] * z[None, None, :]
    p = expit(np.clip(Lp, -700.0, 700.0))
    r = p if component == "pi_ch" else 1.0 - p
    if k > 0.0:
        not_capped = pos & (r > k * c3)
        ratio = np.where(not_capped, c3 / np.maximum(r - k * c3, 1e-300), 1.0)
    else:
        not_capped = pos & (r > 0.0)
        ratio = np.where(not_capped, c3 / np.maximum(r, 1e-300), 1.0)
    logYt = np.log10(np.clip(ratio, 1e-300, 1e300))
    cond_mean = muT[:, None, None] + sigT[:, None, None] * rho * z[None, None, :]
    sd = np.maximum(sigT * np.sqrt(max(0.0, 1.0 - rho * rho)), 1e-12)[:, None, None]
    P = ndtr((logYt - cond_mean) / sd)
    P = np.where(pos & ~not_capped, 1.0, P)
    P = np.where(~pos, 0.0, P)
    return np.sum(P * w[None, None, :], axis=2)


def _eval_A(z, mup, sigp, mut, sigt, rho, component, k, C):
    """Conditional normal argument A(z); +inf when conditionally saturated,
    -inf for nonpositive c, so Phi(A) is the conditional CDF."""
    p = expit(np.clip(mup + sigp * z, -700.0, 700.0))
    r = p if component == "pi_ch" else 1.0 - p
    if k > 0.0:
        sat = r <= k * C
        denom = r - k * C
    else:
        sat = r <= 0.0
        denom = r
    with np.errstate(divide="ignore", invalid="ignore"):
        A = (np.log10(np.maximum(C, 1e-300) / np.maximum(denom, 1e-300)) -
             (mut + sigt * rho * z)) / (
            sigt * np.sqrt(max(0.0, 1.0 - rho * rho)))
    A = np.where(C <= 0.0, -np.inf, A)
    A = np.where((C > 0.0) & sat, np.inf, A)
    return A


def cdf_robust_flat(C, mut, sigt, mup, sigp, rho: float, component: str,
                    k: float, gln: int = 8, root_iters: int = 20,
                    L: float = 10.0) -> np.ndarray:
    """Adaptive composite Gauss-Legendre component CDF for flattened elements."""
    C = np.asarray(C, float)
    E = C.shape[0]
    rho = float(rho)
    k = float(k)
    g = np.sqrt(max(0.0, 1.0 - rho * rho))
    sd = np.maximum(sigt * g, 1e-12)

    # Saturation boundary r(z) = k c, when it lies in the central domain.
    zsat = np.full(E, np.nan)
    if k > 0.0:
        kc = k * C
        inside = (kc > 0.0) & (kc < 1.0)
        if component == "pi_ch":
            zsat = np.where(inside, (np.log(kc / (1.0 - kc)) - mup) / sigp, np.nan)
        else:
            zsat = np.where(inside, (np.log((1.0 - kc) / kc) - mup) / sigp, np.nan)

    # Detect sign changes of A on a fixed probe grid.
    ZG = ZGRID[None, :]
    A = _eval_A(ZG, mup[:, None], sigp[:, None], mut[:, None], sigt[:, None],
                rho, component, k, C[:, None])
    sgn = A > 0.0
    cross = sgn[:, :-1] != sgn[:, 1:]
    cr = cross.copy()
    root_z = np.full((E, MAX_ROOTS), np.nan)
    root_valid = np.zeros((E, MAX_ROOTS), bool)
    for slot in range(MAX_ROOTS):
        has = cr.any(axis=1)
        idx = np.argmax(cr, axis=1)
        root_valid[:, slot] = has
        lo = ZGRID[idx].copy()
        hi = ZGRID[idx + 1].copy()
        active = has.copy()
        A_lo = _eval_A(lo, mup, sigp, mut, sigt, rho, component, k, C)
        slo = A_lo > 0.0
        for _ in range(root_iters):
            mid = 0.5 * (lo + hi)
            Am = _eval_A(mid, mup, sigp, mut, sigt, rho, component, k, C)
            pos_m = Am > 0.0
            flip = pos_m != slo
            hi = np.where(active & flip, mid, hi)
            lo = np.where(active & ~flip, mid, lo)
        root_z[:, slot] = np.where(has, 0.5 * (lo + hi), np.nan)
        cr[np.arange(E), idx] = False

    # Build common edge array per element (duplicates allowed, zero span).
    ncol = len(BASE_EDGES) + 1 + 3 * MAX_ROOTS
    Earr = np.full((E, ncol), -10.0)
    Earr[:, :len(BASE_EDGES)] = BASE_EDGES[None, :]
    sat_in = np.isfinite(zsat) & (zsat > -10.0) & (zsat < 10.0)
    Earr[:, len(BASE_EDGES)] = np.where(sat_in, zsat, -10.0)
    for slot in range(MAX_ROOTS):
        has = root_valid[:, slot]
        zr = np.where(has, root_z[:, slot], 0.0)
        p = expit(np.clip(mup + sigp * zr, -700.0, 700.0))
        dpdz = p * (1.0 - p) * sigp
        r = p if component == "pi_ch" else 1.0 - p
        drdz = dpdz if component == "pi_ch" else -dpdz
        den = r - k * C if k > 0.0 else r
        dlogY = -(drdz / np.maximum(den, 1e-300)) / np.log(10.0)
        slope = np.abs((dlogY - sigt * rho) / sd)
        width = np.clip(1.0 / np.maximum(slope, 1e-6), 1e-3, 20.0)
        bb = len(BASE_EDGES) + 1 + 3 * slot
        Earr[:, bb] = np.where(has, np.clip(zr - L * width, -10.0, 10.0), -10.0)
        Earr[:, bb + 1] = np.where(has, np.clip(zr, -10.0, 10.0), -10.0)
        Earr[:, bb + 2] = np.where(has, np.clip(zr + L * width, -10.0, 10.0), -10.0)
    Earr = np.sort(Earr, axis=1)
    nint = Earr.shape[1] - 1
    xg, wg = np.polynomial.legendre.leggauss(int(gln))
    ug = (xg + 1.0) / 2.0
    wg = wg / 2.0
    spans = np.maximum(Earr[:, 1:] - Earr[:, :-1], 0.0)
    Z = Earr[:, :-1, None] + spans[:, :, None] * ug[None, None, :]
    W = spans[:, :, None] * wg[None, None, :]
    A3 = _eval_A(Z, mup[:, None, None], sigp[:, None, None],
                 mut[:, None, None], sigt[:, None, None], rho, component, k,
                 C[:, None, None])
    P = np.where(C[:, None, None] > 0.0, ndtr(A3), 0.0)
    phi = np.exp(-0.5 * Z * Z) / np.sqrt(2.0 * np.pi)
    return np.sum(phi * P * W, axis=(1, 2))


def cdf_robust(c: np.ndarray, muT, sigT, muP, sigP, rho: float,
               component: str, k: float, gln: int = 8) -> np.ndarray:
    c = np.asarray(c, float)
    if c.ndim == 1:
        c = c[:, None]
    n, nq = c.shape
    C = c.reshape(n * nq)
    mut = np.repeat(muT, nq)
    sigt = np.repeat(sigT, nq)
    mup = np.repeat(muP, nq)
    sigp = np.repeat(sigP, nq)
    out = cdf_robust_flat(C, mut, sigt, mup, sigp, rho, component, float(k),
                          gln=gln)
    return out.reshape(n, nq)


def cdf_hybrid(c: np.ndarray, muT, sigT, muP, sigP, rho: float,
               component: str, k: float, gh_order: int = 48,
               gh_check_order: int = 80, gh_tol: float = 1e-7,
               robust_order: int = 8, force_robust_k: float = 1000.0) -> np.ndarray:
    """Fast GH rule with per-element convergence guard and robust fallback."""
    c = np.asarray(c, float)
    if c.ndim == 1:
        c = c[:, None]
    n, nq = c.shape
    if float(k) >= force_robust_k:
        return cdf_robust(c, muT, sigT, muP, sigP, rho, component, float(k),
                          gln=robust_order)
    fast = cdf_gh(c, muT, sigT, muP, sigP, rho, component, k, gh_order)
    check = cdf_gh(c, muT, sigT, muP, sigP, rho, component, k, gh_check_order)
    bad = np.abs(check - fast) > gh_tol
    out = check.copy()
    if np.any(bad):
        ii, jj = np.where(bad)
        C = c[ii, jj]
        mut = muT[ii]; sigt = sigT[ii]
        mup = muP[ii]; sigp = sigP[ii]
        rb = cdf_robust_flat(C, mut, sigt, mup, sigp, rho, component, k,
                             gln=robust_order)
        out[ii, jj] = rb
    return out
