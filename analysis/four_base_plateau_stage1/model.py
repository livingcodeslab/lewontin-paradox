#!/usr/bin/env python3
"""Unified four-nucleotide copying, mutation and finite-population model (Stage 1).

Basis order is ``A, T, G, C``; W = {A,T} and S = {G,C}.  The copying preference
is an antisymmetric donor/recipient matrix ``B`` with ``q(a,r)=1/2+B[a,r]``,
``B[r,a]=-B[a,r]`` and physical bound ``|B[a,r]| <= 1/2``.  The expected
one-copy-event map is exact::

    M_i(x) = x_i * (1 + 2 * (B x)_i).

For conversion coverage ``U`` the first-order copy drift is
``2 U x_i (Bx)_i``.  Mutation is specified by a non-negative off-diagonal rate
matrix ``R`` with rows = target base and columns = source base (rates per
generation).  Its one-generation transition matrix is
``P = I + R - diag(sum(R, axis=0))``, giving mutation drift ``(P-I)x``.
This keeps copying preference distinct from mutation asymmetry.

The Wright-Fisher diffusion generator (``M = 2 Ne``) is

    L f(x) = sum_i b_i(x) df/dx_i
             + (1/(2 M)) sum_{i,j} x_i (delta_ij - x_j) d2f/dx_i dx_j,

with ``b_i = 2 U x_i (Bx)_i + (P-I)x_i``.  This module also builds the exact
discrete Wright-Fisher transition matrix on integer compositions for small M.
"""
from __future__ import annotations

import itertools
import math
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import gammaln

BASES: Tuple[str, ...] = ("A", "T", "G", "C")
BASE_INDEX: Dict[str, int] = {b: i for i, b in enumerate(BASES)}
W_INDICES: Tuple[int, ...] = (0, 1)
S_INDICES: Tuple[int, ...] = (2, 3)
CLASS_OF: Tuple[str, ...] = ("W", "W", "S", "S")
BMAX = 0.5
TARGET = 0.01643
MU = 4.608702686559481e-9
U_COPY = 7.87e-6
DELTA = 0.178
NE_OVER_NC = 0.1
M_OVER_NC = 0.2
REVCOMP_PERM = (1, 0, 3, 2)  # A<->T, G<->C


# ---------------------------------------------------------------------------
# Copying preference matrices
# ---------------------------------------------------------------------------
def _check_pair_bound(value: float, name: str) -> float:
    v = float(value)
    if not np.isfinite(v) or abs(v) > BMAX + 1e-15:
        raise ValueError(f"{name}={v} outside physical bound |b| <= 1/2")
    return v


def bias_matrix_structured(alpha: float = 0.0, gamma: float = 0.0,
                           delta: float = DELTA) -> np.ndarray:
    """Three-contrast class-symmetric four-base bias matrix.

    ``B[A,T]=alpha`` (A over T), ``B[G,C]=gamma`` (G over C), and all four
    cross-class ``B[S,W]=delta`` (S/G,C over W/A,T), with antisymmetric
    counterparts.
    """
    al = _check_pair_bound(alpha, "alpha")
    ga = _check_pair_bound(gamma, "gamma")
    de = _check_pair_bound(delta, "delta")
    B = np.zeros((4, 4), float)
    B[0, 1] = al; B[1, 0] = -al
    B[2, 3] = ga; B[3, 2] = -ga
    for s in S_INDICES:
        for w in W_INDICES:
            B[s, w] = de; B[w, s] = -de
    return B


def bias_matrix_general(b_AT: float = 0.0, b_AG: float = 0.0,
                        b_AC: float = 0.0, b_TG: float = 0.0,
                        b_TC: float = 0.0, b_GC: float = 0.0) -> np.ndarray:
    """General antisymmetric four-base copying-bias matrix (six contrasts).

    Upper-triangular entries in basis order A,T,G,C:
    ``B[A,T]=b_AT``, ``B[A,G]=b_AG``, ``B[A,C]=b_AC``, ``B[T,G]=b_TG``,
    ``B[T,C]=b_TC``, ``B[G,C]=b_GC``; lower entries are negatives.
    """
    vals = {
        (0, 1): _check_pair_bound(b_AT, "b_AT"),
        (0, 2): _check_pair_bound(b_AG, "b_AG"),
        (0, 3): _check_pair_bound(b_AC, "b_AC"),
        (1, 2): _check_pair_bound(b_TG, "b_TG"),
        (1, 3): _check_pair_bound(b_TC, "b_TC"),
        (2, 3): _check_pair_bound(b_GC, "b_GC"),
    }
    B = np.zeros((4, 4), float)
    for (i, j), v in vals.items():
        B[i, j] = v; B[j, i] = -v
    return B


def general_from_structured(alpha: float = 0.0, gamma: float = 0.0,
                            delta: float = DELTA) -> np.ndarray:
    """Embed the structured three-contrast matrix in the six-contrast basis."""
    return bias_matrix_general(b_AT=alpha, b_AG=-delta, b_AC=-delta,
                               b_TG=-delta, b_TC=-delta, b_GC=gamma)


def bias_parameter_vector(B: np.ndarray) -> np.ndarray:
    """Return the six upper-triangular contrasts [AT, AG, AC, TG, TC, GC]."""
    return np.array([B[0, 1], B[0, 2], B[0, 3], B[1, 2], B[1, 3], B[2, 3]], float)


def validate_bias_matrix(B: np.ndarray) -> Dict[str, float]:
    B = np.asarray(B, float)
    if B.shape != (4, 4):
        raise ValueError("bias matrix must be 4x4")
    if not np.allclose(B, -B.T, atol=1e-15, rtol=0.0):
        raise ValueError("copying bias matrix must be antisymmetric")
    m = float(np.max(np.abs(B)))
    if m > BMAX + 1e-15:
        raise ValueError(f"max |b|={m} exceeds 1/2")
    q = 0.5 + B
    return dict(max_abs_bias=m, min_copy_prob=float(q.min()),
                max_copy_prob=float(q.max()))


def is_structured_bias(B: np.ndarray, tol: float = 1e-12) -> bool:
    B = np.asarray(B, float)
    if B.shape != (4, 4) or not np.allclose(B, -B.T, atol=tol, rtol=0.0):
        return False
    cross = np.array([B[s, w] for s in S_INDICES for w in W_INDICES])
    return bool(np.max(np.abs(cross - cross[0])) <= tol)


def reverse_complement_bias(B: np.ndarray) -> np.ndarray:
    """Map preferences under A<->T and G<->C complementation of both copies."""
    B = np.asarray(B, float)
    out = np.zeros_like(B)
    for i in range(4):
        for j in range(4):
            out[REVCOMP_PERM[i], REVCOMP_PERM[j]] = B[i, j]
    return out


def orientation_event_average(B: np.ndarray) -> np.ndarray:
    """Event-wise reverse-complement orientation average of the bias matrix."""
    B = np.asarray(B, float)
    return 0.5 * (B + reverse_complement_bias(B))


def copy_probability_matrix(B: np.ndarray) -> np.ndarray:
    B = np.asarray(B, float)
    validate_bias_matrix(B)
    return 0.5 + B

def _check_U(U: float) -> float:
    u = float(U)
    if not np.isfinite(u) or u < 0.0 or u > 1.0:
        raise ValueError("copying coverage U must lie in [0,1]")
    return u


def check_switching_rate(lam: float) -> float:
    l = float(lam)
    if not np.isfinite(l) or l < 0.0:
        raise ValueError("switching rate lambda must be finite and non-negative")
    return l


# ---------------------------------------------------------------------------
# Mutation rate matrices and generators
# ---------------------------------------------------------------------------
def _validate_rate_matrix(R: np.ndarray) -> np.ndarray:
    R = np.asarray(R, float)
    if R.shape != (4, 4):
        raise ValueError("mutation rate matrix must be 4x4")
    if np.any(R < -1e-18):
        raise ValueError("mutation rates must be non-negative")
    if np.max(np.abs(np.diag(R))) > 1e-18:
        raise ValueError("mutation rate matrix diagonal must be zero")
    out = R.sum(axis=0)
    if np.any(out > 1.0 + 1e-12):
        raise ValueError("mutation outgoing rate exceeds 1; transition matrix would have negative probabilities")
    return R


def mutation_matrix_general(R: np.ndarray) -> np.ndarray:
    """Validate an arbitrary directed 4x4 substitution-rate matrix.

    Rows are target bases and columns are source bases; diagonal entries are
    zero and off-diagonal entries are non-negative rates per generation.
    """
    return _validate_rate_matrix(R.copy())


def mutation_matrix_target_rates(theta: Sequence[float]) -> np.ndarray:
    """Parent-independent target-rate matrix R[target,source] = theta[target]."""
    th = np.asarray(theta, float)
    if th.shape != (4,) or np.any(th < 0):
        raise ValueError("four non-negative target rates required")
    R = np.zeros((4, 4), float)
    for i in range(4):
        for j in range(4):
            if i != j:
                R[i, j] = th[i]
    return _validate_rate_matrix(R)


def mutation_matrix_jc(mu: float = MU) -> np.ndarray:
    """Symmetric Jukes-Cantor mutation: rate mu/3 to each other base."""
    if mu < 0:
        raise ValueError("mu must be non-negative")
    return mutation_matrix_target_rates([mu / 3.0] * 4)


def mutation_matrix_q(mu: float, q: float) -> np.ndarray:
    """Stage-6 q mutation spectrum in four-base copying form.

    A mutation changes GC class with probability ``q`` and is split equally
    between the two opposite-class bases; with probability ``1-q`` it changes
    to the other same-class base.  At ``q=2/3`` this is symmetric JC.
    """
    if not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must lie in [0,1]")
    if mu < 0:
        raise ValueError("mu must be non-negative")
    R = np.zeros((4, 4), float)
    for j in range(4):
        for i in range(4):
            if i == j:
                continue
            if CLASS_OF[i] == CLASS_OF[j]:
                R[i, j] = float(mu) * (1.0 - float(q))
            else:
                R[i, j] = float(mu) * float(q) / 2.0
    return _validate_rate_matrix(R)


def mutation_matrix_class_target(mu: float = MU, p_bg: float = 0.5) -> np.ndarray:
    """Parent-independent class-target mutation with GC background p_bg.

    Target rates are ``theta_S = 2 mu/3 * p_bg`` for G/C and
    ``theta_W = 2 mu/3 * (1-p_bg)`` for A/T.  At ``p_bg=1/2`` this reduces to
    symmetric JC (``mu/3`` to each target base).
    """
    p = float(p_bg)
    if not (0.0 <= p <= 1.0):
        raise ValueError("p_bg must lie in [0,1]")
    theta = [2.0 * float(mu) / 3.0 * (1.0 - p),
             2.0 * float(mu) / 3.0 * (1.0 - p),
             2.0 * float(mu) / 3.0 * p,
             2.0 * float(mu) / 3.0 * p]
    return mutation_matrix_target_rates(theta)


def mutation_transition_matrix(R: np.ndarray) -> np.ndarray:
    """One-generation mutation transition matrix P = I + R - diag(col sums R)."""
    R = _validate_rate_matrix(np.asarray(R, float))
    out = R.sum(axis=0)
    P = np.eye(4) + R - np.diag(out)
    if np.min(P) < -1e-15:
        raise ValueError("mutation transition matrix has negative entries; rates too large")
    return P


def mutation_drift(R: np.ndarray, x: Sequence[float]) -> np.ndarray:
    """Instantaneous mutation drift m(x) = (P-I)x = R x - out*x."""
    R = _validate_rate_matrix(np.asarray(R, float))
    xv = np.asarray(x, float)
    out = R.sum(axis=0)
    return R @ xv - out * xv


def mutation_total_rates(R: np.ndarray) -> np.ndarray:
    """Outgoing total mutation rate from each source base."""
    R = _validate_rate_matrix(np.asarray(R, float))
    return R.sum(axis=0)


# ---------------------------------------------------------------------------
# Copying and deterministic dynamics
# ---------------------------------------------------------------------------
def copy_event_map(x: Sequence[float], B: np.ndarray) -> np.ndarray:
    """Exact expected allele frequencies after one copy event."""
    B = np.asarray(B, float)
    validate_bias_matrix(B)
    xv = np.asarray(x, float).reshape(4)
    if np.any(xv < -1e-14) or abs(float(xv.sum()) - 1.0) > 1e-12:
        raise ValueError("x must be a probability vector on four bases")
    M = xv * (1.0 + 2.0 * (B @ xv))
    if np.min(M) < -1e-13:
        raise RuntimeError(f"negative copy-event map {np.min(M)}")
    M = np.maximum(M, 0.0)
    return M / M.sum()


def copy_drift(x: Sequence[float], B: np.ndarray, U: float) -> np.ndarray:
    """First-order copying drift U*(M(x)-x)=2U x_i (Bx)_i."""
    u = _check_U(U)
    xv = np.asarray(x, float)
    return u * (copy_event_map(xv, B) - xv)


def deterministic_map(x: Sequence[float], B: np.ndarray, R: np.ndarray,
                      U: float) -> np.ndarray:
    """One-generation deterministic map: copy coverage U, then mutation P."""
    u = _check_U(U)
    xv = np.asarray(x, float)
    M = copy_event_map(xv, B)
    g = (1.0 - u) * xv + u * M
    P = mutation_transition_matrix(R)
    out = P @ g
    if np.min(out) < -1e-14:
        raise RuntimeError("negative deterministic map output")
    out = np.maximum(out, 0.0)
    return out / out.sum()


def drift(x: Sequence[float], B: np.ndarray, R: np.ndarray, U: float) -> np.ndarray:
    """First-order deterministic drift: copy drift plus mutation drift."""
    xv = np.asarray(x, float)
    return copy_drift(xv, B, U) + mutation_drift(R, xv)


def diffusion_covariance(x: Sequence[float], M: float) -> np.ndarray:
    """Wright-Fisher covariance matrix a_ij=(x_i delta_ij-x_i x_j)/M."""
    xv = np.asarray(x, float)
    return (np.diag(xv) - np.outer(xv, xv)) / float(M)


# ---------------------------------------------------------------------------
# Observables and exact generator identities
# ---------------------------------------------------------------------------
def within_coords(x: Sequence[float]) -> Dict[str, float]:
    xv = np.asarray(x, float).reshape(4)
    p = float(xv[2] + xv[3])
    w = float(1.0 - p)
    return dict(p=p, w=w,
                v_S=float(xv[2] / p) if p > 0 else float("nan"),
                u_W=float(xv[0] / w) if w > 0 else float("nan"))


def diversity_metrics(x: Sequence[float]) -> Dict[str, float]:
    xv = np.asarray(x, float).reshape(4)
    p = float(xv[2] + xv[3])
    w = 1.0 - p
    H = float(2.0 * p * w)
    qW = float(xv[0] * xv[1])
    qS = float(xv[2] * xv[3])
    Q = float(2.0 * (qW + qS))
    T = float(H + Q)
    u = within_coords(xv)
    return dict(p=p, w=w, x_A=float(xv[0]), x_T=float(xv[1]),
                x_G=float(xv[2]), x_C=float(xv[3]),
                u_W=u["u_W"], v_S=u["v_S"], q_W=qW, q_S=qS,
                H=H, Q=Q, T=T,
                total_check=float(1.0 - np.sum(xv * xv)),
                T_minus_check=float(T - (1.0 - np.sum(xv * xv))))


def class_drift_copy(x: Sequence[float], B: np.ndarray, U: float) -> float:
    """Exact GC-class copy drift for a general antisymmetric matrix B."""
    u = _check_U(U)
    validate_bias_matrix(B)
    x0, x1, x2, x3 = np.asarray(x, float)
    return float(2.0 * u * (
        x0 * (x2 * B[2, 0] + x3 * B[3, 0]) +
        x1 * (x2 * B[2, 1] + x3 * B[3, 1])
    ))


def class_drift_mutation(x: Sequence[float], R: np.ndarray) -> float:
    m = mutation_drift(R, x)
    return float(m[2] + m[3])


def class_drift(x: Sequence[float], B: np.ndarray, R: np.ndarray,
                U: float) -> float:
    return class_drift_copy(x, B, U) + class_drift_mutation(x, R)


def drift_coords(x: Sequence[float], B: np.ndarray, R: np.ndarray,
                 U: float) -> np.ndarray:
    """Coordinate drift (dp/dt, du_W/dt, dv_S/dt)."""
    xv = np.asarray(x, float).reshape(4)
    dx = drift(xv, B, R, U)
    p = xv[2] + xv[3]
    w = 1.0 - p
    dp = dx[2] + dx[3]
    vS = xv[2] / p if p > 0 else np.nan
    uW = xv[0] / w if w > 0 else np.nan
    dv = (dx[2] - vS * dp) / p if p > 0 else np.nan
    du = (dx[0] + uW * dp) / w if w > 0 else np.nan
    return np.array([dp, du, dv], float)


def generator_Q(x: Sequence[float], B: np.ndarray, R: np.ndarray,
                U: float, M: float) -> float:
    """Exact diffusion generator applied to Q=2(x_A x_T+x_G x_C)."""
    u = _check_U(U)
    xv = np.asarray(x, float).reshape(4)
    m = diversity_metrics(xv)
    grad = np.array([2.0 * xv[1], 2.0 * xv[0], 2.0 * xv[3], 2.0 * xv[2]])
    copy_part = float(np.dot(2.0 * u * xv * (B @ xv), grad))
    mut_part = float(np.dot(mutation_drift(R, xv), grad))
    sampling_part = -m["Q"] / float(M)
    return copy_part + mut_part + sampling_part


def generator_Q_components(x: Sequence[float], B: np.ndarray, R: np.ndarray,
                           U: float, M: float) -> Dict[str, float]:
    u = _check_U(U)
    xv = np.asarray(x, float).reshape(4)
    grad = np.array([2.0 * xv[1], 2.0 * xv[0], 2.0 * xv[3], 2.0 * xv[2]])
    copy_part = float(np.dot(2.0 * u * xv * (B @ xv), grad))
    mut_part = float(np.dot(mutation_drift(R, xv), grad))
    sampling_part = -float(diversity_metrics(xv)["Q"]) / float(M)
    return dict(copy=copy_part, mutation=mut_part, sampling=sampling_part)


def generator_Q_q_mutation_closed(x: Sequence[float], q: float, mu: float,
                                  M: float) -> float:
    """Closed-form mutation part of LQ for the q-spectrum mutation matrix."""
    xv = np.asarray(x, float)
    p = xv[2] + xv[3]; w = 1.0 - p
    Q = 2.0 * (xv[0] * xv[1] + xv[2] * xv[3])
    return float(2.0 * mu * ((1.0 - q) * (p * p + w * w) + q * p * w - (2.0 - q) * Q))


def generator_Q_class_target_closed(x: Sequence[float], mu: float, p_bg: float,
                                    M: float) -> float:
    """Closed-form mutation part of LQ for parent-independent class-target rates."""
    xv = np.asarray(x, float)
    p = xv[2] + xv[3]; w = 1.0 - p
    theta_W = 2.0 * mu / 3.0 * (1.0 - p_bg)
    theta_S = 2.0 * mu / 3.0 * p_bg
    S_theta = 2.0 * (theta_W + theta_S)
    Q = 2.0 * (xv[0] * xv[1] + xv[2] * xv[3])
    return float(2.0 * (theta_W * w + theta_S * p) - 2.0 * S_theta * Q)


# ---------------------------------------------------------------------------
# Deterministic equilibria and nested cases
# ---------------------------------------------------------------------------
def x_from_coords(p: float, u_W: float = 0.5, v_S: float = 0.5) -> np.ndarray:
    p = float(p); u = float(u_W); v = float(v_S)
    return np.array([(1.0 - p) * u, (1.0 - p) * (1.0 - u),
                     p * v, p * (1.0 - v)], float)


def _decoupled_solver_allowed(B: np.ndarray, R: np.ndarray, U: float,
                              tol: float | None = None) -> bool:
    """Return True only if class and both within-class coordinates decouple.

    Class autonomy alone is insufficient: a general directed mutation matrix can
    leave class drift independent of within-class frequencies while coupling
    u_W and v_S.  Tolerances are relative to the drift-rate scale so very weak
    cross-class rates cannot be mistaken for exact decoupling.
    """
    if not is_structured_bias(B):
        return False
    rate_scale = max(float(U) * max(float(np.max(np.abs(B))), 0.0),
                     float(np.max(R.sum(axis=0))) if R.size else 0.0, 1e-18)
    if tol is None:
        tol = 1e-10 * rate_scale
    for p in (0.2, 0.5, 0.8):
        vals = [class_drift(x_from_coords(p, u, v), B, R, U)
                for (u, v) in ((0.2, 0.2), (0.8, 0.8), (0.3, 0.7))]
        if max(abs(vals[i] - vals[0]) for i in range(1, len(vals))) > tol:
            return False
        for u in (0.2, 0.8):
            du1 = drift_coords(x_from_coords(p, u, 0.2), B, R, U)[1]
            du2 = drift_coords(x_from_coords(p, u, 0.8), B, R, U)[1]
            if not (np.isfinite(du1) and np.isfinite(du2)) or abs(du1 - du2) > tol:
                return False
        for v in (0.2, 0.8):
            dv1 = drift_coords(x_from_coords(p, 0.2, v), B, R, U)[2]
            dv2 = drift_coords(x_from_coords(p, 0.8, v), B, R, U)[2]
            if not (np.isfinite(dv1) and np.isfinite(dv2)) or abs(dv1 - dv2) > tol:
                return False
    return True


def _find_scalar_roots(f, rate_scale: float, grid_n: int = 201):
    base = np.linspace(0.0, 1.0, grid_n)
    geo = np.concatenate([np.geomspace(1e-14, 0.02, 80),
                          1.0 - np.geomspace(1e-14, 0.02, 80)[::-1]])
    grid = np.unique(np.concatenate([base, geo, [0.0, 1.0]]))
    vals = np.array([float(f(float(z))) for z in grid], float)
    finite = np.isfinite(vals)
    if not np.all(finite):
        # evaluate nan only at degenerate endpoints; ignore unsafe points
        vals = np.where(finite, vals, np.nan)
        maxabs = float(np.nanmax(np.abs(vals))) if np.any(finite) else 0.0
        rtol = 0.0
    else:
        maxabs = float(np.max(np.abs(vals)))
        rtol = 0.0
    scale = max(float(rate_scale), 1e-18)
    if maxabs <= 1e-14 * scale:
        return [], dict(nonunique=True)
    tol = 1e-13 * scale
    roots = []
    if finite[0] and abs(vals[0]) <= tol:
        roots.append(0.0)
    if finite[-1] and abs(vals[-1]) <= tol:
        roots.append(1.0)
    for i in range(1, len(grid) - 1):
        if finite[i] and abs(vals[i]) <= tol:
            roots.append(float(grid[i]))
    for i in range(len(grid) - 1):
        if not (finite[i] and finite[i + 1]):
            continue
        vi, vj = vals[i], vals[i + 1]
        if abs(vi) <= tol or abs(vj) <= tol:
            continue
        if vi * vj < 0:
            try:
                r = float(brentq(f, float(grid[i]), float(grid[i + 1]),
                                 xtol=1e-14, rtol=1e-14))
                roots.append(r)
            except ValueError:
                pass
    # deduplicate close roots
    roots = sorted(roots)
    dedup = []
    for r in roots:
        if not dedup or abs(r - dedup[-1]) > 1e-10:
            dedup.append(r)
    return dedup, dict(nonunique=False)


def _choose_stable_root(roots, f, nonunique=False):
    if nonunique or not roots:
        return 0.5, dict(nonunique=bool(nonunique), root_count=len(roots))
    if len(roots) == 1:
        return float(roots[0]), dict(nonunique=False, root_count=1)
    derivatives = []
    for r in roots:
        h = 1e-7
        a = max(0.0, r - h); b = min(1.0, r + h)
        if b <= a:
            deriv = 0.0
        else:
            deriv = (float(f(b)) - float(f(a))) / (b - a)
        derivatives.append(deriv)
    # Prefer a locally stable deterministic root (negative derivative); if none,
    # choose the most negative slope, breaking ties toward the interior.
    best_idx = min(range(len(roots)), key=lambda i: (derivatives[i], abs(roots[i] - 0.5)))
    r = float(roots[best_idx])
    if r <= 1e-12:
        r = 0.0
    elif r >= 1.0 - 1e-12:
        r = 1.0
    return r, dict(nonunique=False, root_count=len(roots), derivatives=derivatives)


def _root_unit_interval(f, rate_scale: float = 1e-9, prefer_stable: bool = True):
    roots, info = _find_scalar_roots(f, rate_scale)
    if prefer_stable:
        return _choose_stable_root(roots, f, info.get("nonunique", False))
    if info.get("nonunique") or not roots:
        return (0.5 if info.get("nonunique") else 0.0), info
    return float(roots[0]), info


def _linear_mutation_stationary(R: np.ndarray) -> np.ndarray:
    """High-precision stationary distribution of mutation-only dynamics (B=0).

    Solves (R - diag(out)) x = 0, sum x = 1 in arbitrary precision so nearly
    reducible rate matrices (e.g. components coupled at 1e-17 while internal
    rates are 4e-9) do not collapse to an artificial uniform solution.
    """
    import mpmath as mp
    R = _validate_rate_matrix(np.asarray(R, float))
    try:
        mp.mp.dps = 100
        A = mp.matrix(4, 4)
        for i in range(4):
            for j in range(4):
                v = mp.mpf(repr(float(R[i, j])))
                if i == j:
                    v -= mp.fsum(mp.mpf(repr(float(R[k, j]))) for k in range(4))
                A[i, j] = v
        # replace last equation by sum x = 1
        for j in range(4):
            A[3, j] = mp.mpf(1)
        b = mp.matrix([0, 0, 0, 1])
        sol = mp.lu_solve(A, b)
        x = np.array([float(sol[i]) for i in range(4)], float)
        if np.all(np.isfinite(x)) and np.min(x) >= -1e-25 and abs(float(x.sum()) - 1.0) < 1e-12:
            x = np.maximum(x, 0.0)
            return x / x.sum()
    except Exception:
        pass
    # Fallback for singular/reducible systems: non-negative least squares.
    P = mutation_transition_matrix(R)
    A = P - np.eye(4)
    M = np.vstack([A[:3, :], np.ones((1, 4))])
    b = np.array([0.0, 0.0, 0.0, 1.0])
    from scipy.optimize import nnls
    A_aug = np.vstack([np.eye(4), 10.0 * M])
    b_aug = np.concatenate([np.zeros(4), 10.0 * b])
    x, _ = nnls(A_aug, b_aug)
    x = np.maximum(x, 0.0)
    return x / x.sum()


def deterministic_fixed_point(B: np.ndarray, R: np.ndarray, U: float,
                              x0: Sequence[float] | None = None,
                              tol: float = 1e-12) -> Dict[str, object]:
    """Deterministic four-base equilibrium with safe boundary handling.

    The analytic class/within sequential solver is used only when the drift
    truly decouples (class drift independent of u,v and du/dv independent of the
    other within coordinate).  With B=0, arbitrary directed mutation is solved
    by the exact linear stationary system; otherwise a full three-coordinate
    nonlinear solve is used.  Convergence is judged relative to the drift-rate
    scale, never by an absolute residual alone.
    """
    B = np.asarray(B, float)
    validate_bias_matrix(B)
    R = _validate_rate_matrix(np.asarray(R, float))
    ucov = _check_U(U)
    out_rates = R.sum(axis=0)
    rate_scale = max(ucov * max(float(np.max(np.abs(B))), 0.0),
                     float(np.max(out_rates)) if out_rates.size else 0.0,
                     1e-18)
    flags = dict(boundary_class=False, class_stationary_nonunique=False,
                 u_W_undefined=False, v_S_undefined=False)

    if _decoupled_solver_allowed(B, R, ucov):
        f_p = lambda pp: class_drift(x_from_coords(pp), B, R, ucov)
        p, pinfo = _root_unit_interval(f_p, rate_scale, prefer_stable=True)
        if pinfo.get("nonunique"):
            flags["class_stationary_nonunique"] = True
        # If there are no cross-class mutation transitions, both p=0 and p=1
        # are absorbing (q=0 spectrum): the class stationary measure is nonunique
        # even when a stable deterministic boundary is selected.
        cross_rates = [R[s_idx, w_idx] for s_idx in S_INDICES for w_idx in W_INDICES] + \
                      [R[w_idx, s_idx] for s_idx in S_INDICES for w_idx in W_INDICES]
        if float(sum(cross_rates)) == 0.0:
            flags["class_stationary_nonunique"] = True
        if p <= 1e-12:
            p = 0.0; flags["boundary_class"] = True
        elif p >= 1.0 - 1e-12:
            p = 1.0; flags["boundary_class"] = True
        if p <= 0.0:
            u, _ = _root_unit_interval(
                lambda uu: drift_coords(x_from_coords(0.0, uu, 0.5), B, R, ucov)[1],
                rate_scale, prefer_stable=True)
            flags["v_S_undefined"] = True
            v = 0.5
        elif p >= 1.0:
            v, _ = _root_unit_interval(
                lambda vv: drift_coords(x_from_coords(1.0, 0.5, vv), B, R, ucov)[2],
                rate_scale, prefer_stable=True)
            flags["u_W_undefined"] = True
            u = 0.5
        else:
            u, _ = _root_unit_interval(
                lambda uu: drift_coords(x_from_coords(p, uu, 0.5), B, R, ucov)[1],
                rate_scale, prefer_stable=True)
            v, _ = _root_unit_interval(
                lambda vv: drift_coords(x_from_coords(p, 0.5, vv), B, R, ucov)[2],
                rate_scale, prefer_stable=True)
        x = x_from_coords(p, u, v)
        residual = float(np.max(np.abs(drift(x, B, R, ucov))))
        if residual > 1e-8 * rate_scale:
            x = _fixed_point_numeric(B, R, ucov, x)
            residual = float(np.max(np.abs(drift(x, B, R, ucov))))
            method = "structured_autonomous_then_numeric_polish"
        else:
            method = "structured_decoupled"
        m = diversity_metrics(x)
        u_ret = 0.5 if flags["u_W_undefined"] else float(m["u_W"])
        v_ret = 0.5 if flags["v_S_undefined"] else float(m["v_S"])
        return dict(x=x, p=float(m["p"]), u_W=u_ret, v_S=v_ret,
                    residual=residual, rate_scale=rate_scale,
                    relative_residual=float(residual / rate_scale),
                    converged=bool(residual <= 1e-8 * rate_scale),
                    method=method, flags=flags)

    if float(np.max(np.abs(B))) <= 1e-15:
        x = _linear_mutation_stationary(R)
        residual = float(np.max(np.abs(drift(x, B, R, ucov))))
        m = diversity_metrics(x)
        return dict(x=x, p=float(m["p"]), u_W=float(m["u_W"]), v_S=float(m["v_S"]),
                    residual=residual, rate_scale=rate_scale,
                    relative_residual=float(residual / rate_scale),
                    converged=bool(residual <= 1e-9 * rate_scale),
                    method="mutation_linear_stationary", flags=flags)

    x = _fixed_point_numeric(B, R, ucov, None if x0 is None else np.asarray(x0, float))
    residual = float(np.max(np.abs(drift(x, B, R, ucov))))
    m = diversity_metrics(x)
    return dict(x=x, p=float(m["p"]), u_W=float(m["u_W"]), v_S=float(m["v_S"]),
                residual=residual, rate_scale=rate_scale,
                relative_residual=float(residual / rate_scale),
                converged=bool(residual <= 1e-8 * rate_scale),
                method="numeric_full", flags=flags)


def _fixed_point_numeric(B: np.ndarray, R: np.ndarray, U: float,
                         x0: np.ndarray | None = None) -> np.ndarray:
    starts = []
    if x0 is not None:
        starts.append(np.asarray(x0, float))
    starts += [np.array([0.25, 0.25, 0.25, 0.25]),
               np.array([0.01, 0.01, 0.49, 0.49]),
               np.array([0.49, 0.49, 0.01, 0.01]),
               np.array([0.1, 0.2, 0.3, 0.4])]
    best = None; bestres = np.inf
    out_rate = float(np.max(R.sum(axis=0))) if R.size else 0.0
    scale = max(float(U) * max(float(np.max(np.abs(B))), 1e-3), out_rate, 1e-18)
    for st in starts:
        w = within_coords(st)
        if not np.isfinite(w["u_W"]) or not np.isfinite(w["v_S"]):
            z0 = np.array([w["p"], 0.5, 0.5])
        else:
            z0 = np.array([w["p"], w["u_W"], w["v_S"]])
        def fun(z):
            p, u, v = z
            return drift_coords(x_from_coords(p, u, v), B, R, U) / scale
        res = least_squares(fun, z0,
                            bounds=([1e-12, 1e-12, 1e-12], [1.0 - 1e-12, 1.0 - 1e-12, 1.0 - 1e-12]),
                            xtol=1e-15, ftol=1e-15, gtol=1e-15, diff_step=1e-6, max_nfev=8000)
        x = x_from_coords(*res.x)
        r = float(np.max(np.abs(drift(x, B, R, U))))
        if r < bestres:
            bestres = r; best = x
        if r <= 1e-12 * scale + 1e-18:
            break
    assert best is not None
    return best


def structured_implicit_jacobian(delta: float, alpha: float, gamma: float,
                                 mutation: str = "jc", p_bg: float = 0.5,
                                 mu: float = MU, U: float = U_COPY) -> Dict[str, np.ndarray]:
    """Implicit-differentiation Jacobian of the structured deterministic equilibrium.

    Columns are derivatives wrt (delta, alpha, gamma); rows of J_state are
    (p,u_W,v_S), rows of J_agg are (p,H,Q,T).  This avoids the cancellation of
    finite differences for tiny A/T leverage at high GC.
    """
    U = _check_U(U)
    if mutation == "jc":
        thS = mu / 3.0; thW = mu / 3.0
        Fp = lambda pp: (2.0 * mu / 3.0) * (1.0 - 2.0 * pp) + 2.0 * U * delta * pp * (1.0 - pp)
    elif mutation == "class_target":
        thS = 2.0 * mu / 3.0 * p_bg
        thW = 2.0 * mu / 3.0 * (1.0 - p_bg)
        Fp = lambda pp: (4.0 * mu / 3.0) * (p_bg - pp) + 2.0 * U * delta * pp * (1.0 - pp)
    else:
        raise ValueError("structured_implicit_jacobian supports jc or class_target")
    # equilibrium state from robust solver
    R = mutation_matrix_jc(mu) if mutation == "jc" else mutation_matrix_class_target(mu, p_bg)
    B = bias_matrix_structured(alpha, gamma, delta)
    res = deterministic_fixed_point(B, R, U)
    p = float(res["p"]); u = float(res["u_W"]); v = float(res["v_S"]); w = 1.0 - p
    # partial derivatives of the three scalar equations
    Fp_p = (-4.0 * mu / 3.0 + 2.0 * U * delta * (1.0 - 2.0 * p)
            if mutation == "jc" else
            -4.0 * mu / 3.0 + 2.0 * U * delta * (1.0 - 2.0 * p))
    dFp_ddelta = 2.0 * U * p * w
    dp_ddelta = -dFp_ddelta / Fp_p
    Fu_u = 2.0 * U * alpha * w * (1.0 - 2.0 * u) - 2.0 * thW / w
    Fu_p = -2.0 * U * alpha * u * (1.0 - u) + thW * (1.0 - 2.0 * u) / (w * w)
    Fu_a = 2.0 * U * w * u * (1.0 - u)
    du_dp = -Fu_p / Fu_u
    du_dalpha = -Fu_a / Fu_u
    Fv_v = 2.0 * U * gamma * p * (1.0 - 2.0 * v) - 2.0 * thS / p
    Fv_p = 2.0 * U * gamma * v * (1.0 - v) - thS * (1.0 - 2.0 * v) / (p * p)
    Fv_g = 2.0 * U * p * v * (1.0 - v)
    dv_dp = -Fv_p / Fv_v
    dv_dgamma = -Fv_g / Fv_v
    dp = np.array([dp_ddelta, 0.0, 0.0])
    du = np.array([du_dp * dp_ddelta, du_dalpha, 0.0])
    dv = np.array([dv_dp * dp_ddelta, 0.0, dv_dgamma])
    H = 2.0 * p * w; Hp = 2.0 * (1.0 - 2.0 * p)
    Q = 2.0 * (w * w * u * (1.0 - u) + p * p * v * (1.0 - v))
    Qp = 2.0 * (-2.0 * w * u * (1.0 - u) + 2.0 * p * v * (1.0 - v))
    Qu = 2.0 * w * w * (1.0 - 2.0 * u)
    Qv = 2.0 * p * p * (1.0 - 2.0 * v)
    dH = Hp * dp
    dQ = Qp * dp + Qu * du + Qv * dv
    dT = dH + dQ
    return dict(p=p, u_W=u, v_S=v, Fp_p=Fp_p,
                J_state=np.vstack([dp, du, dv]),
                J_agg=np.vstack([dp, dH, dQ, dT]),
                columns=["delta", "alpha", "gamma"],
                state_rows=["p", "u_W", "v_S"],
                aggregate_rows=["p", "H", "Q", "T"],
                method="implicit_chain_rule")


def class_target_stationary_exponents(M: float, mu: float, p_bg: float,
                                      U: float = 0.0, delta: float = 0.0) -> Dict[str, float]:
    U = _check_U(U)
    if not (0.0 <= float(p_bg) <= 1.0):
        raise ValueError("p_bg must lie in [0,1]")
    alpha_S = 4.0 * float(M) * float(mu) / 3.0 * float(p_bg)
    alpha_W = 4.0 * float(M) * float(mu) / 3.0 * (1.0 - float(p_bg))
    return dict(a_S=2.0 * alpha_S, a_W=2.0 * alpha_W,
                c=4.0 * float(M) * float(U) * float(delta),
                alpha_S=alpha_S, alpha_W=alpha_W)


def q_class_stationary_exponents(M: float, mu: float, q: float,
                                 U: float = 0.0, delta: float = 0.0) -> Dict[str, float]:
    U = _check_U(U)
    if not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must lie in [0,1]")
    return dict(beta=2.0 * float(M) * float(q) * float(mu),
                c=4.0 * float(M) * float(U) * float(delta))


# ---------------------------------------------------------------------------
# Exact finite-state Wright-Fisher chain
# ---------------------------------------------------------------------------
def enumerate_compositions(M: int) -> List[Tuple[int, int, int, int]]:
    M = int(M)
    if M <= 0:
        raise ValueError("M must be positive integer")
    states = []
    for a in range(M + 1):
        for t in range(M - a + 1):
            for g in range(M - a - t + 1):
                c = M - a - t - g
                states.append((a, t, g, c))
    return states


def _multinomial_pmf(state: Sequence[int], M: int, p: Sequence[float]) -> float:
    state = np.asarray(state, int); p = np.asarray(p, float)
    if np.any(state < 0) or int(state.sum()) != int(M) or np.any(p < -1e-15):
        return 0.0
    p = np.maximum(p, 0.0)
    s = p.sum()
    if s <= 0:
        return 0.0
    p = p / s
    logp = float(gammaln(M + 1) - np.sum(gammaln(state + 1)))
    for n, pr in zip(state, p):
        if n > 0:
            if pr <= 0.0:
                return 0.0
            logp += n * math.log(pr)
    return float(math.exp(logp))


def exact_wf_transition(M: int, B: np.ndarray, R: np.ndarray, U: float) -> Tuple[List[Tuple[int, int, int, int]], np.ndarray]:
    """Exact row-stochastic one-generation WF transition matrix on count states."""
    u = _check_U(U)
    states = enumerate_compositions(M)
    P = np.zeros((len(states), len(states)), float)
    for i, st in enumerate(states):
        x = np.asarray(st, float) / float(M)
        xnext = deterministic_map(x, B, R, u)
        probs = np.array([_multinomial_pmf(t, M, xnext) for t in states], float)
        s = probs.sum()
        if s <= 0:
            # Fall back to nearest lattice point for extreme roundoff.
            probs[int(np.argmin(np.abs(np.asarray(states) / M - xnext).sum(axis=1)))] = 1.0
        else:
            probs /= s
        P[i, :] = probs
    return states, P


def stationary_distribution(P: np.ndarray) -> np.ndarray:
    """Solve P^T pi = pi and sum(pi)=1 for a row-stochastic matrix."""
    P = np.asarray(P, float)
    n = P.shape[0]
    A = P.T - np.eye(n)
    A[-1, :] = 1.0
    b = np.zeros(n); b[-1] = 1.0
    try:
        pi = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        pi, *_ = np.linalg.lstsq(A, b, rcond=None)
    pi = np.where(pi < 0, 0.0, pi)
    return pi / pi.sum()


# ---------------------------------------------------------------------------
# Finite-rate switching / temporal discrimination (Stages 6–7 nesting)
# ---------------------------------------------------------------------------
def switching_transition_probability(lam: float) -> float:
    """Exact one-generation two-state sign flip probability (1-exp(-2 lam))/2."""
    l = check_switching_rate(lam)
    return float(0.5 * (1.0 - math.exp(-2.0 * l))) if l > 0.0 else 0.0


def switching_bias_pair_stage6(g: float, delta: float = DELTA,
                               alpha: float = 0.0,
                               switch_alpha: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    """Bias matrices B_+,B_- for a shared symmetric two-state sign process.

    Historical molecular-origins Stages 6–7 and biological Stage 6 use
    alpha=0, b_GC=g*sigma(t), b[S,W]=delta, with a shared sign flip rate
    lambda per generation.  Optional switch_alpha allows A/T sign switching as
    a strict four-base generalization.
    """
    Bp = bias_matrix_structured(alpha=alpha, gamma=float(g), delta=delta)
    Bm = bias_matrix_structured(alpha=(-float(alpha) if switch_alpha else alpha),
                                gamma=-float(g), delta=delta)
    return Bp, Bm


def switching_drift(x: Sequence[float], sign: int,
                    B_plus: np.ndarray, B_minus: np.ndarray,
                    R: np.ndarray, U: float) -> np.ndarray:
    B = B_plus if int(sign) >= 0 else B_minus
    return drift(x, B, R, U)


def switching_generator_Q(x: Sequence[float], sign: int,
                          B_plus: np.ndarray, B_minus: np.ndarray,
                          R: np.ndarray, U: float, M: float,
                          lam: float) -> float:
    """Two-state generator on Q; switching term cancels because Q is sign-free."""
    check_switching_rate(lam)
    B = B_plus if int(sign) >= 0 else B_minus
    return generator_Q(x, B, R, U, M)


def _telegraph_fixed_p_fv_matrix(Nc: float, B_plus: np.ndarray, B_minus: np.ndarray,
                                 R: np.ndarray, U: float, p: float, lam: float,
                                 Nseg: int = 1024):
    """Stationary matrix for fixed-p two-state telegraph diffusion.

    This implements the coupled Fokker-Planck equations
      0 = -d[b_s(v) rho_s]/dv + d[D(v) drho_s/dv]/dv + lam(rho_-s-rho_s),
    with D(v)=v(1-v)/(2 M p) and b_s(v) from the full four-base drift.  The
    finite-volume formula is the same Scharfetter-Gummel/exponential fitting
    used in molecular-origins Stage 7; uniform edges are used here as an
    independent implementation and convergence is checked against Stage 7.
    """
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    check_switching_rate(lam)
    U = _check_U(U)
    M = M_OVER_NC * float(Nc)
    Nv = int(Nseg)
    # Adaptive boundary-layer grid following the Stage 6/7 fixed-p reduction.
    g_eff = 0.5 * (abs(B_plus[2, 3]) + abs(B_minus[2, 3]))
    off = np.array([R[i, j] for i in range(4) for j in range(4) if i != j], float)
    mu_eff = float(np.mean(off)) * 3.0 if off.size else 0.0
    a_sel = 2.0 * U * g_eff * float(p)
    c_mut = mu_eff / (3.0 * float(p))
    if g_eff > 0.0 and c_mut > 0.0:
        roots = np.sort(np.roots([-a_sel, a_sel - 2.0 * c_mut, c_mut]))
        r1, r2 = map(float, roots)
        vlo = 1.0 - r2; vhi = r2
        Fp = abs(a_sel * (r2 - r1))
        delta = math.sqrt(max(vlo * (1.0 - vlo), 1e-12) /
                          (M * float(p) * max(Fp, 1e-30)))
    else:
        vlo, vhi = 0.0, 1.0
        delta = 0.01
    def seg(x0, x1, N, target_end):
        L = x1 - x0
        target = max(delta / 20.0, 1e-10)
        if target >= L / N:
            return np.linspace(x0, x1, N + 1)
        lo, hi = 1e-12, 2.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            val = float('inf') if mid * N > 500 else target * math.expm1(mid * N) / math.expm1(mid)
            if val < L:
                lo = mid
            else:
                hi = mid
        aa = 0.5 * (lo + hi)
        h = target * np.exp(aa * np.arange(N, dtype=float))
        h *= L / h.sum()
        if target_end == 'left':
            return x0 + np.concatenate([[0.0], np.cumsum(h)])
        h = h[::-1]
        return x0 + np.concatenate([[0.0], np.cumsum(h)])
    e1 = seg(0.0, vlo, Nv, 'right') if vlo > 0 else np.array([0.0])
    e2 = seg(vlo, 0.5, Nv, 'left')
    e3 = seg(0.5, vhi, Nv, 'right')
    e4 = seg(vhi, 1.0, Nv, 'left') if vhi < 1 else np.array([1.0])
    edges = np.unique(np.concatenate([e1, e2, e3, e4]))
    Nv = len(edges) - 1
    cent = 0.5 * (edges[:-1] + edges[1:])
    xf = edges[1:-1]
    if p <= 0.0:
        raise ValueError("fixed-p telegraph requires p>0")
    D = xf * (1.0 - xf) / (2.0 * M * float(p))
    Dp = (1.0 - 2.0 * xf) / (2.0 * M * float(p))
    CLs, CRs = [], []
    for B in (B_plus, B_minus):
        b = np.array([drift_coords(x_from_coords(p, 0.5, float(v)), B, R, U)[2]
                      for v in xf], float)
        cx = b - Dp
        ca = np.zeros_like(cx); cb = np.zeros_like(cx)
        m0 = D <= 0
        ca[m0] = np.where(cx[m0] >= 0, cx[m0], 0.0)
        cb[m0] = np.where(cx[m0] >= 0, 0.0, cx[m0])
        mD = ~m0
        lm = np.zeros_like(cx); np.divide(cx * (cent[1:] - cent[:-1]), D, out=lm, where=mD)
        ms = mD & (np.abs(lm) < 1e-14)
        ca[ms] = D[ms] / (cent[1:] - cent[:-1])[ms] + cx[ms] / 2.0
        cb[ms] = -D[ms] / (cent[1:] - cent[:-1])[ms] + cx[ms] / 2.0
        mp_ = mD & (lm >= 1e-14)
        e = np.zeros_like(cx); idx = mp_ & (lm < 700.0); e[idx] = np.exp(-lm[idx])
        den = 1.0 - e
        ca[mp_] = cx[mp_] / den[mp_]; cb[mp_] = -cx[mp_] * e[mp_] / den[mp_]
        mn = mD & (lm <= -1e-14)
        e2 = np.zeros_like(cx); idx2 = mn & (lm > -700.0); e2[idx2] = np.exp(lm[idx2])
        den2 = e2 - 1.0
        ca[mn] = cx[mn] * e2[mn] / den2[mn]; cb[mn] = -cx[mn] / den2[mn]
        CLs.append(ca); CRs.append(cb)
    N2 = 2 * Nv; rows = []; cols = []; data = []
    for j in range(Nv):
        hj = edges[j + 1] - edges[j]
        for si in (0, 1):
            row = si * Nv + j
            if j > 0:
                rows += [row, row]; cols += [si * Nv + j - 1, si * Nv + j]
                data += [CLs[si][j - 1], CRs[si][j - 1]]
            if j + 1 < Nv:
                rows += [row, row]; cols += [si * Nv + j, si * Nv + j + 1]
                data += [-CLs[si][j], -CRs[si][j]]
            rows += [row, row]; cols += [si * Nv + j, (1 - si) * Nv + j]
            data += [-lam * hj, lam * hj]
    A = sparse.csr_matrix((data, (rows, cols)), shape=(N2, N2))
    mx = np.zeros(N2)
    np.maximum.at(mx, A.indices, np.abs(A.data))
    mx[(~np.isfinite(mx)) | (mx == 0)] = 1.0
    A = sparse.diags(1.0 / mx) @ A
    A = A.tolil()
    if lam == 0.0:
        # Two uncoupled sign layers each have a one-dimensional nullspace.
        row_plus = Nv - 1; row_minus = N2 - 1
        A[row_plus, :] = 0.0; A[row_minus, :] = 0.0
        for j in range(Nv):
            A[row_plus, j] = 1.0
            A[row_minus, Nv + j] = 1.0
        rhs = np.zeros(N2); rhs[row_plus] = 0.5; rhs[row_minus] = 0.5
    else:
        row = N2 - 1; A[row, :] = 0.0
        for j in range(Nv):
            A[row, j] = 1.0; A[row, Nv + j] = 1.0
        rhs = np.zeros(N2); rhs[row] = 1.0
    sol = spsolve(A.tocsr(), rhs)
    if not np.all(np.isfinite(sol)):
        raise RuntimeError("telegraph FV solve produced non-finite state")
    rho = sol.reshape(2, Nv)
    h = edges[1:] - edges[:-1]
    Z = float(np.sum(rho.sum(axis=0) * h))
    residual = float(np.max(np.abs((A.tocsr() @ sol)[:-1])))
    return dict(rho_plus=rho[0], rho_minus=rho[1], cent=cent, h=h, Z=Z,
                solver_residual=residual, min_probability=float(rho.min()),
                Nseg=Nv)


_STAGE6_Q_MODULE = None


def _stage6_q_reference_module():
    global _STAGE6_Q_MODULE
    if _STAGE6_Q_MODULE is None:
        import importlib.util
        from pathlib import Path
        path = Path(__file__).resolve().parents[1] / "biological_plateau_stage6" / "model_q.py"
        spec = importlib.util.spec_from_file_location("stage6_q_reference_for_four_base_s1", str(path))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _STAGE6_Q_MODULE = mod
    return _STAGE6_Q_MODULE


def _high_nc_stage6_switching_Q(Nc: float, U: float, c_eff: float,
                                g_eff: float, lam_eff: float) -> float:
    """Preserved biological Stage-6 high-Nc FVM telegraph reference."""
    mq = _stage6_q_reference_module()
    return float(mq.switching_Q(float(Nc), float(U), float(c_eff), float(g_eff),
                                float(lam_eff), return_sens=False, basis_cache={},
                                symmetric=False))


def _extract_q_mutation_params(R: np.ndarray):
    """Return (mu, q) if R is a Stage-6 q-spectrum/JC matrix, else raise."""
    R = _validate_rate_matrix(np.asarray(R, float))
    within = []
    cross = []
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            if CLASS_OF[i] == CLASS_OF[j]:
                within.append(float(R[i, j]))
            else:
                cross.append(float(R[i, j]))
    if not within or not cross:
        raise ValueError("rate matrix lacks within/cross class entries")
    if max(within) - min(within) > 1e-18 or max(cross) - min(cross) > 1e-18:
        raise ValueError("reduced fixed-p telegraph requires a class-symmetric q-spectrum/JC mutation matrix")
    same = float(np.mean(within)); opp = float(np.mean(cross))
    mu = same + 2.0 * opp
    if mu <= 0.0:
        raise ValueError("zero total mutation rate")
    q = 2.0 * opp / mu
    return float(mu), float(q)


def _extract_switching_gamma(B_plus: np.ndarray, B_minus: np.ndarray) -> float:
    Bp = np.asarray(B_plus, float); Bm = np.asarray(B_minus, float)
    validate_bias_matrix(Bp); validate_bias_matrix(Bm)
    if not (is_structured_bias(Bp) and is_structured_bias(Bm)):
        raise ValueError("reduced fixed-p telegraph requires structured bias matrices")
    if np.max(np.abs(Bp[:, 0:2] - Bm[:, 0:2])) > 1e-14:
        raise ValueError("cross-class bias must be sign-invariant for reduced fixed-p switching")
    gp = float(Bp[2, 3]); gm = float(Bm[2, 3])
    if abs(gp + gm) <= 1e-14:
        return 0.5 * (gp - gm)
    if abs(gp - gm) <= 1e-14:
        return gp
    raise ValueError("B_plus and B_minus must be opposite or equal gamma")


def static_fixed_p_q_Q_exact(Nc: float, g: float, p: float, q: float,
                             mu: float = MU, U: float = U_COPY) -> float:
    """Exact static fixed-p q-spectrum within-class Q=2E[v(1-v)]."""
    import mpmath as mp
    U = _check_U(U)
    if not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must lie in [0,1]")
    M = M_OVER_NC * float(Nc)
    bS = M * float(mu) * (2.0 * float(p) * (1.0 - float(q)) + float(q) * (1.0 - float(p)))
    if bS <= 0.0:
        return 0.0
    if g == 0.0 or float(U) == 0.0:
        return float(bS / (2.0 * bS + 1.0))
    k = 4.0 * M * float(U) * abs(float(g)) * float(p) * float(p)
    if k <= 1e-14:
        return float(bS / (2.0 * bS + 1.0))
    mp.mp.dps = max(80, int(3.0 * bS * bS / max(k, 1e-300) / math.log(10.0)) + 80)
    b = mp.mpf(bS); km = mp.mpf(k)
    Z = mp.hyp1f1(b, 2.0 * b, km)
    Z2 = mp.hyp1f1(b + 1.0, 2.0 * b + 2.0, km)
    return float((b / (2.0 * b + 1.0)) * Z2 / Z)


def reduced_fixed_p_telegraph_Q(Nc: float, B_plus: np.ndarray, B_minus: np.ndarray,
                                R: np.ndarray, U: float, p: float = 1.0,
                                lam: float = 0.0, Nseg: int = 1024) -> Dict[str, float]:
    """Spectral reduced fixed-p within-class Q for q/JC switching models.

    This is the faithful Stage 6/7 reduced conditional-slice solver for the
    class-symmetric switching family.  B_plus/B_minus must have opposite (or
    equal static) gamma and sign-invariant cross-class delta; R must be a JC or
    Stage-6 q-spectrum mutation matrix.  It matches molecular-origins Stage 6
    switching_Q (after the p-dependent coordinate mapping) and exact static
    limiting expressions; general asymmetric switching is handled by the exact
    two-layer WF transition matrix and full four-base generator.
    """
    U = _check_U(U); l = check_switching_rate(lam)
    p = float(p)
    if p <= 0.0:
        raise ValueError("p must be positive")
    g = _extract_switching_gamma(B_plus, B_minus)
    mu, q = _extract_q_mutation_params(R)
    equal_sign = bool(np.max(np.abs(np.asarray(B_plus, float) - np.asarray(B_minus, float))) <= 1e-14)
    if equal_sign or l == 0.0 or U == 0.0:
        Q = static_fixed_p_q_Q_exact(Nc, g, p, q, mu=mu, U=U)
        return dict(Q=float(Q), mean_v=float("nan"),
                    method="static_equal_sign" if equal_sign else "static_zero_switching",
                    p=p, gamma=g, q=q, mu=mu, lambda_rate=l, N=0)
    Q = reduced_p1_switching_Q_spectral(Nc, g, l, p=p, mu=mu, U=U, N=160, q=q)
    return dict(Q=float(Q), mean_v=float("nan"), method="spectral_lowNc_or_stage6_FVM_highNc",
                p=p, gamma=g, q=q, mu=mu, lambda_rate=l, N=160)


def static_p1_Q_exact(Nc: float, g: float, mu: float = MU,
                      U: float = U_COPY) -> float:
    """Exact fixed-p=1 static JC two-allele Q (Stage 5 formula)."""
    U = _check_U(U)
    return static_fixed_p_q_Q_exact(Nc, g, 1.0, 2.0 / 3.0, mu=mu, U=U)


def reduced_p1_switching_Q_spectral(Nc: float, g: float, lam: float,
                                    p: float = 1.0, mu: float = MU,
                                    U: float = U_COPY, N: int = 160,
                                    q: float = 2.0 / 3.0) -> float:
    """Spectral Jacobi-moment stationary Q for the Stage 6/7 fixed-p telegraph.

    Uses the historical Stage-6 coordinate mapping for q-spectrum mutation:
    beta = M mu [2p(1-q)+q(1-p)], selection amplitude g*p^2, and
    switching rate lambda*p in the full-M generator; this is equivalent to the
    conditional v generator with effective M*p.  q=2/3 is JC; at p=1 this
    reproduces molecular-origins Stage 6 switching_Q and Stage 5 static Q.
    """
    from scipy.special import roots_jacobi, eval_jacobi
    from scipy.linalg import solve as dense_solve
    U = _check_U(U)
    l = check_switching_rate(lam)
    if not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must lie in [0,1]")
    mu = float(mu); p = float(p); g = float(g)
    if p <= 0.0:
        raise ValueError("p must be positive")
    if l == 0.0 or U == 0.0:
        return static_fixed_p_q_Q_exact(Nc, g, p, q, mu=mu, U=U)
    M = M_OVER_NC * float(Nc)
    bS = M * mu * (2.0 * p * (1.0 - float(q)) + float(q) * (1.0 - p))
    if bS <= 0.0:
        return 0.0
    c_eff = bS / (2.0 * M)
    g_eff = g * p * p
    lam_eff = l * p
    # Preserve the historical Stage 6 hybrid choice: Jacobi spectral below
    # log10 Nc=9.5, Stage-6 banded/factored FVM above.
    if math.log10(float(Nc)) > 9.502:
        return _high_nc_stage6_switching_Q(Nc, U, c_eff, g_eff, lam_eff)
    beta = bS
    a = beta - 1.0
    A = 2.0 * U * g_eff
    N = int(N)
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
        L[row, K + n] -= 2.0 * lam_eff
    with np.errstate(all="ignore"):
        sol = dense_solve(L, rhs, assume_a="gen")
    xm = sol[:K]
    f = (1.0 - xx * xx) / 4.0
    cf = (P[:3] * w) @ f / norms[:3]
    return float(2.0 * (cf @ xm[:3]))


def switching_p1_limits(Nc: float, g: float, delta: float = DELTA,
                        lam: float = 0.0, U: float = U_COPY,
                        mu: float = MU, Nseg: int = 1024) -> Dict[str, float]:
    """Nested limiting tests for the Stage 6/7 switching reduction at p=1.

    Returns finite-rate Q, slow (lambda=0) fixed-p Q, fast-average W/S-only
    neutral Q, the Stage-6 flip probability, and the Stage-7-formula drift via
    the full four-base reduced operator.
    """
    Bp, Bm = switching_bias_pair_stage6(g, delta=delta)
    finite_Q = reduced_p1_switching_Q_spectral(Nc, g, lam, p=1.0, mu=mu, U=U)
    static_Q = static_p1_Q_exact(Nc, g, mu=mu, U=U)
    beta = 2.0 * M_OVER_NC * float(Nc) * mu / 3.0
    neutral_Q = float(beta / (2.0 * beta + 1.0))
    return dict(Q_finite=finite_Q, Q_static_plus=static_Q,
                Q_fast_limit_exact=neutral_Q,
                flipping_probability=switching_transition_probability(lam),
                generator_note="two-state telegraph operator L_sigma + lambda(f_- - f_+)")


def exact_wf_switching_transition(M: int, B_plus: np.ndarray, B_minus: np.ndarray,
                                  R: np.ndarray, U: float, lam: float):
    """Exact two-sign-layer discrete WF transition matrix for small M."""
    U = _check_U(U); flip = switching_transition_probability(lam)
    states = enumerate_compositions(int(M))
    n = len(states); P = np.zeros((2 * n, 2 * n), float)
    for si, B in enumerate((B_plus, B_minus)):
        for i, st in enumerate(states):
            x = np.asarray(st, float) / float(M)
            xnext = deterministic_map(x, B, R, U)
            for j, to in enumerate(states):
                pr = _multinomial_pmf(to, int(M), xnext)
                if pr <= 0:
                    continue
                P[si * n + i, si * n + j] += (1.0 - flip) * pr
                P[si * n + i, (1 - si) * n + j] += flip * pr
    return states, P


# ---------------------------------------------------------------------------
# Orientation and symmetry helpers
# ---------------------------------------------------------------------------
def reverse_complement_metrics(x: Sequence[float]) -> Dict[str, float]:
    xv = np.asarray(x, float)
    xrc = xv[np.array(REVCOMP_PERM)]
    return diversity_metrics(xrc)


def orientation_persistent_vs_event(B: np.ndarray, R: np.ndarray, U: float,
                                    x: Sequence[float]) -> Dict[str, float]:
    """Compare event-wise orientation averaging with persistent-site averaging."""
    _check_U(U)
    xv = np.asarray(x, float)
    B_event = orientation_event_average(B)
    B_rc = reverse_complement_bias(B)
    res_event = deterministic_fixed_point(B_event, R, U)
    res_persist = deterministic_fixed_point(B, R, U)
    res_rc = deterministic_fixed_point(B_rc, R, U)
    # Equal mixture of a site with B and its reverse-complement partner:
    # average within-site diversity, and also report the pooled-frequency value.
    x_bar = 0.5 * (np.asarray(res_persist["x"]) + np.asarray(res_rc["x"]))
    m1 = diversity_metrics(res_persist["x"])
    m2 = diversity_metrics(res_rc["x"])
    return dict(T_eventwise=float(diversity_metrics(res_event["x"])["T"]),
                T_persistent_within_site_avg=0.5 * (float(m1["T"]) + float(m2["T"])),
                T_pooled_frequencies=float(diversity_metrics(x_bar)["T"]),
                Q_eventwise=float(diversity_metrics(res_event["x"])["Q"]),
                Q_persistent_within_site_avg=0.5 * (float(m1["Q"]) + float(m2["Q"])),
                Q_pooled_frequencies=float(diversity_metrics(x_bar)["Q"]))


# ---------------------------------------------------------------------------
# Local identifiability helpers
# ---------------------------------------------------------------------------
def numeric_jacobian(func, params: Sequence[float], rel_step: float = 1e-5) -> np.ndarray:
    params = np.asarray(params, float)
    f0 = np.asarray(func(params), float)
    J = np.zeros((len(f0), len(params)), float)
    for j in range(len(params)):
        av = abs(float(params[j]))
        h = rel_step * av if av > 1e-12 else rel_step
        if h == 0:
            h = rel_step
        pp = params.copy(); pm = params.copy()
        pp[j] += h; pm[j] -= h
        J[:, j] = (np.asarray(func(pp), float) - np.asarray(func(pm), float)) / (2.0 * h)
    return J


def observable_vector(x: Sequence[float]) -> np.ndarray:
    m = diversity_metrics(x)
    return np.array([m["p"], m["u_W"], m["v_S"], m["H"], m["Q"], m["T"]], float)
