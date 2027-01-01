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
    return R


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
    return R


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
    xv = np.asarray(x, float)
    return float(U) * (copy_event_map(xv, B) - xv)


def deterministic_map(x: Sequence[float], B: np.ndarray, R: np.ndarray,
                      U: float) -> np.ndarray:
    """One-generation deterministic map: copy coverage U, then mutation P."""
    xv = np.asarray(x, float)
    M = copy_event_map(xv, B)
    g = (1.0 - float(U)) * xv + float(U) * M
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
    x0, x1, x2, x3 = np.asarray(x, float)
    return float(2.0 * float(U) * (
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
    xv = np.asarray(x, float).reshape(4)
    m = diversity_metrics(xv)
    grad = np.array([2.0 * xv[1], 2.0 * xv[0], 2.0 * xv[3], 2.0 * xv[2]])
    copy_part = float(np.dot(2.0 * float(U) * xv * (B @ xv), grad))
    mut_part = float(np.dot(mutation_drift(R, xv), grad))
    sampling_part = -m["Q"] / float(M)
    return copy_part + mut_part + sampling_part


def generator_Q_components(x: Sequence[float], B: np.ndarray, R: np.ndarray,
                           U: float, M: float) -> Dict[str, float]:
    xv = np.asarray(x, float).reshape(4)
    grad = np.array([2.0 * xv[1], 2.0 * xv[0], 2.0 * xv[3], 2.0 * xv[2]])
    copy_part = float(np.dot(2.0 * float(U) * xv * (B @ xv), grad))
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


def _class_autonomous(B: np.ndarray, R: np.ndarray, U: float,
                      tol: float = 1e-13) -> bool:
    if not is_structured_bias(B):
        return False
    for p in (0.2, 0.5, 0.8):
        vals = [class_drift(x_from_coords(p, u, v), B, R, U)
                for (u, v) in ((0.2, 0.2), (0.8, 0.8), (0.3, 0.7))]
        if max(abs(vals[i] - vals[0]) for i in range(1, len(vals))) > tol:
            return False
    return True


def _root_unit_interval(f, xtol: float = 1e-14) -> float:
    a = 1e-14; b = 1.0 - 1e-14
    fa = float(f(a)); fb = float(f(b))
    if abs(fa) <= 1e-15:
        return 0.0
    if abs(fb) <= 1e-15:
        return 1.0
    if fa * fb > 0:
        # Find a sign change on a small grid before failing.
        grid = np.linspace(0.0, 1.0, 257)
        vals = [float(f(float(z))) for z in grid]
        for i in range(len(grid) - 1):
            if vals[i] == 0.0:
                return float(grid[i])
            if vals[i] * vals[i + 1] < 0:
                return float(brentq(f, float(grid[i]), float(grid[i + 1]), xtol=xtol))
        return float(grid[int(np.argmin(np.abs(vals)))])
    return float(brentq(f, a, b, xtol=xtol, rtol=1e-14))


def deterministic_fixed_point(B: np.ndarray, R: np.ndarray, U: float,
                              x0: Sequence[float] | None = None,
                              tol: float = 1e-12) -> Dict[str, object]:
    """Deterministic four-base equilibrium, with analytic structured reduction."""
    B = np.asarray(B, float); R = _validate_rate_matrix(np.asarray(R, float))
    if _class_autonomous(B, R, U):
        # Class frequency p is autonomous.  Solve it first, then each within-class
        # coordinate given p.
        f_p = lambda pp: class_drift(x_from_coords(pp), B, R, U)
        p = _root_unit_interval(f_p)
        # Within-class coordinates (u_W and v_S) are also autonomous given p
        # for class-symmetric mutation matrices; solve sequentially and verify.
        f_u = lambda uu: drift_coords(x_from_coords(p, uu, 0.5), B, R, U)[1]
        f_v = lambda vv: drift_coords(x_from_coords(p, 0.5, vv), B, R, U)[2]
        u = _root_unit_interval(f_u)
        v = _root_unit_interval(f_v)
        x = x_from_coords(p, u, v)
        # Polish with unconstrained least squares only if residual is above tol.
        residual = float(np.max(np.abs(drift(x, B, R, U))))
        if residual > tol:
            x = _fixed_point_numeric(B, R, U, x)
            residual = float(np.max(np.abs(drift(x, B, R, U))))
        return dict(x=x, p=float(x[2] + x[3]), u_W=float(x[0] / (1.0 - x[2] - x[3])),
                    v_S=float(x[2] / (x[2] + x[3])) if (x[2] + x[3]) > 0 else np.nan,
                    residual=residual, converged=bool(residual <= max(tol, 1e-11)),
                    method="structured_class_autonomous")
    x = _fixed_point_numeric(B, R, U, None if x0 is None else np.asarray(x0, float))
    residual = float(np.max(np.abs(drift(x, B, R, U))))
    u = within_coords(x)
    return dict(x=x, p=float(u["p"]), u_W=float(u["u_W"]), v_S=float(u["v_S"]),
                residual=residual, converged=bool(residual <= max(tol, 1e-10)),
                method="numeric_general")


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
        if not np.isfinite(w["u_W"]):
            z0 = np.array([w["p"], 0.5, 0.5])
        elif not np.isfinite(w["v_S"]):
            z0 = np.array([w["p"], 0.5, 0.5])
        else:
            z0 = np.array([w["p"], w["u_W"], w["v_S"]])
        def fun(z):
            p, u, v = z
            return drift_coords(x_from_coords(p, u, v), B, R, U) / scale
        res = least_squares(fun, z0, bounds=([1e-12, 1e-12, 1e-12], [1.0 - 1e-12, 1.0 - 1e-12, 1.0 - 1e-12]),
                            xtol=1e-15, ftol=1e-15, gtol=1e-15, diff_step=1e-6, max_nfev=5000)
        x = x_from_coords(*res.x)
        r = float(np.max(np.abs(drift(x, B, R, U))))
        if r < bestres:
            bestres = r; best = x
        if r <= 1e-15 * scale + 1e-18:
            break
    assert best is not None
    return best


def class_target_stationary_exponents(M: float, mu: float, p_bg: float,
                                      U: float = 0.0, delta: float = 0.0) -> Dict[str, float]:
    alpha_S = 4.0 * float(M) * float(mu) / 3.0 * float(p_bg)
    alpha_W = 4.0 * float(M) * float(mu) / 3.0 * (1.0 - float(p_bg))
    return dict(a_S=2.0 * alpha_S, a_W=2.0 * alpha_W,
                c=4.0 * float(M) * float(U) * float(delta),
                alpha_S=alpha_S, alpha_W=alpha_W)


def q_class_stationary_exponents(M: float, mu: float, q: float,
                                 U: float = 0.0, delta: float = 0.0) -> Dict[str, float]:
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
    states = enumerate_compositions(M)
    P = np.zeros((len(states), len(states)), float)
    for i, st in enumerate(states):
        x = np.asarray(st, float) / float(M)
        xnext = deterministic_map(x, B, R, U)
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
# Orientation and symmetry helpers
# ---------------------------------------------------------------------------
def reverse_complement_metrics(x: Sequence[float]) -> Dict[str, float]:
    xv = np.asarray(x, float)
    xrc = xv[np.array(REVCOMP_PERM)]
    return diversity_metrics(xrc)


def orientation_persistent_vs_event(B: np.ndarray, R: np.ndarray, U: float,
                                    x: Sequence[float]) -> Dict[str, float]:
    """Compare event-wise orientation averaging with persistent-site averaging."""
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
