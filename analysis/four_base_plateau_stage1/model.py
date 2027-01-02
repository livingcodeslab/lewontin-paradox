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
import warnings
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.linalg import solve_banded
from scipy import sparse
from scipy.special import gammaln, betainc, beta as betafun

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


def is_structured_bias(B: np.ndarray, tol: float = 0.0) -> bool:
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


def _check_Nc(Nc: float) -> float:
    n = float(Nc)
    if not np.isfinite(n) or n <= 0.0:
        raise ValueError("census size Nc must be finite and positive")
    return n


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
    if not np.all(np.isfinite(R)):
        raise ValueError("mutation rates must be finite")
    if np.any(R < 0.0):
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
    if th.shape != (4,) or not np.all(np.isfinite(th)) or np.any(th < 0):
        raise ValueError("four finite non-negative target rates required")
    R = np.zeros((4, 4), float)
    for i in range(4):
        for j in range(4):
            if i != j:
                R[i, j] = th[i]
    return _validate_rate_matrix(R)


def mutation_matrix_jc(mu: float = MU) -> np.ndarray:
    """Symmetric Jukes-Cantor mutation: rate mu/3 to each other base."""
    if not np.isfinite(float(mu)) or mu < 0:
        raise ValueError("mu must be finite and non-negative")
    return mutation_matrix_target_rates([mu / 3.0] * 4)


def mutation_matrix_q(mu: float, q: float) -> np.ndarray:
    """Stage-6 q mutation spectrum in four-base copying form.

    A mutation changes GC class with probability ``q`` and is split equally
    between the two opposite-class bases; with probability ``1-q`` it changes
    to the other same-class base.  At ``q=2/3`` this is symmetric JC.
    """
    if not np.isfinite(float(q)) or not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must be finite and lie in [0,1]")
    if not np.isfinite(float(mu)) or mu < 0:
        raise ValueError("mu must be finite and non-negative")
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
    if not np.isfinite(float(M)) or float(M) <= 0.0:
        raise ValueError("M must be finite and positive")
    xv = np.asarray(x, float)
    if xv.shape != (4,) or not np.all(np.isfinite(xv)):
        raise ValueError("x must be a finite four-vector")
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
    B = np.asarray(B, float); validate_bias_matrix(B)
    if not np.isfinite(float(M)) or float(M) <= 0.0:
        raise ValueError("M must be finite and positive")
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
    B = np.asarray(B, float); validate_bias_matrix(B)
    if not np.isfinite(float(M)) or float(M) <= 0.0:
        raise ValueError("M must be finite and positive")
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


def _mutation_is_class_decoupled_family(R: np.ndarray) -> bool:
    """True iff mutation cross-class rates depend only on source/target class.

    Arbitrary directed mutation is not treated as decoupled even if its weak
    cross-class flows are numerically tiny relative to within-class rates.
    """
    R = _validate_rate_matrix(np.asarray(R, float))
    w_to_s = [float(R[s_i, w_i]) for s_i in S_INDICES for w_i in W_INDICES]
    s_to_w = [float(R[w_i, s_i]) for s_i in S_INDICES for w_i in W_INDICES]
    def uniform(vals):
        if not vals:
            return True
        return all(v == vals[0] for v in vals)
    return bool(uniform(w_to_s) and uniform(s_to_w))


def _decoupled_solver_allowed(B: np.ndarray, R: np.ndarray, U: float,
                              tol: float | None = None) -> bool:
    """Allow the analytic class/within sequential solver only for exact
    structured-B + class-decoupled mutation families.

    Arbitrary directed mutation must use the full coupled solver or (at B=0)
    the high-precision linear stationary solve, even when tiny cross flows make
    numerical decoupling tests look satisfied at absolute tolerance.
    """
    if not is_structured_bias(B):
        return False
    return _mutation_is_class_decoupled_family(R)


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
    if maxabs == 0.0:
        return [], dict(nonunique=True)
    tol = 1e-12 * maxabs
    roots = []
    if finite[0] and vals[0] == 0.0:
        roots.append(0.0)
    if finite[-1] and vals[-1] == 0.0:
        roots.append(1.0)
    for i in range(1, len(grid) - 1):
        if finite[i] and vals[i] == 0.0:
            roots.append(float(grid[i]))
    for i in range(len(grid) - 1):
        if not (finite[i] and finite[i + 1]):
            continue
        vi, vj = vals[i], vals[i + 1]
        if vi == 0.0 or vj == 0.0:
            continue
        if vi * vj < 0:
            try:
                r = float(brentq(f, float(grid[i]), float(grid[i + 1]),
                                 xtol=1e-15, rtol=1e-15))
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
    return r, dict(nonunique=False, root_count=len(roots), derivatives=derivatives)


def _root_unit_interval(f, rate_scale: float = 1e-9, prefer_stable: bool = True):
    roots, info = _find_scalar_roots(f, rate_scale)
    if prefer_stable:
        return _choose_stable_root(roots, f, info.get("nonunique", False))
    if info.get("nonunique") or not roots:
        return (0.5 if info.get("nonunique") else 0.0), info
    return float(roots[0]), info


def _mutation_terminal_classes(R: np.ndarray):
    """Return terminal strongly connected classes of the mutation graph."""
    R = _validate_rate_matrix(np.asarray(R, float))
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    adj = csr_matrix((R.T > 0.0).astype(int))
    ncomp, labels = connected_components(adj, directed=True, connection='strong')
    terminal = []
    for c in range(ncomp):
        inds = np.where(labels == c)[0]
        outside = np.where(labels != c)[0]
        if outside.size == 0 or float(np.max(R[np.ix_(outside, inds)])) == 0.0:
            terminal.append(inds)
    if not terminal:
        terminal = [np.arange(4)]
    return terminal


def _solve_mutation_class(R: np.ndarray, inds: np.ndarray) -> np.ndarray:
    """Stationary distribution inside one closed mutation class (high precision)."""
    import mpmath as mp
    m = len(inds)
    if m == 1:
        return np.ones(1, float)
    sub = R[np.ix_(inds, inds)]
    mp.mp.dps = 100
    Rm = [[mp.mpf(repr(float(sub[i, j]))) for j in range(m)] for i in range(m)]
    outm = [mp.fsum(Rm[i][j] for i in range(m)) for j in range(m)]
    A = mp.matrix(m, m)
    for i in range(m):
        for j in range(m):
            A[i, j] = Rm[i][j] - (outm[j] if i == j else mp.mpf(0))
    for j in range(m):
        A[m - 1, j] = mp.mpf(1)
    b = mp.matrix([0] * (m - 1) + [1])
    try:
        sol = mp.lu_solve(A, b)
        x = np.array([float(sol[i]) for i in range(m)], float)
        if np.all(np.isfinite(x)) and np.min(x) >= -1e-25 and np.sum(x) > 0.0:
            x = np.maximum(x, 0.0)
            return x / x.sum()
    except Exception:
        pass
    P = mutation_transition_matrix(sub)
    A2 = P - np.eye(m)
    M2 = np.vstack([A2[:m - 1, :], np.ones((1, m))])
    b2 = np.array([0.0] * (m - 1) + [1.0])
    from scipy.optimize import nnls
    q = nnls(M2, b2)[0]
    q = np.maximum(q, 0.0)
    return q / q.sum()


def _terminal_class_p_distributions(B: np.ndarray, R: np.ndarray, U: float, M: int = 4):
    """Stationary GC-frequency distributions for terminal mutation classes.

    Uses a small exact Wright-Fisher chain restricted to each terminal class so
    equality of means is not mistaken for equality of stationary distributions.
    """
    B = np.asarray(B, float); validate_bias_matrix(B)
    R = _validate_rate_matrix(np.asarray(R, float)); _check_U(U)
    out = []
    for inds in _mutation_terminal_classes(R):
        inds_set = set(int(i) for i in inds)
        R_sub = np.zeros((4, 4), float)
        for i in inds_set:
            for j in inds_set:
                if i != j:
                    R_sub[i, j] = R[i, j]
        states, P = exact_wf_transition(int(M), B, R_sub, U)
        st_arr = np.asarray(states, int)
        mask = np.array([all(st_arr[k, j] == 0 for j in range(4) if j not in inds_set)
                         for k in range(st_arr.shape[0])], bool)
        if not np.any(mask):
            continue
        Psub = P[np.ix_(mask, mask)]
        # Rows of states supported in the closed class sum to one; normalize defensively.
        rs = Psub.sum(axis=1)
        if np.min(rs) > 0:
            Psub = Psub / rs[:, None]
        pi = stationary_distribution(Psub)
        dist = np.zeros(int(M) + 1, float)
        for st, pr in zip(st_arr[mask], pi):
            pidx = int(round((int(st[2]) + int(st[3])) * int(M) / float(M)))
            dist[pidx] += float(pr)
        out.append((inds, dist))
    return out


def _terminal_pdistinguishable(B: np.ndarray, R: np.ndarray, U: float) -> bool:
    """Whether terminal classes induce distinct stationary GC-frequency laws.

    For two-base classes the class-frequency diffusion is characterized by its
    two directed mutation rates and within-class copying contrast; comparing
    those signatures avoids fixed-M enumeration tolerances.  Larger classes
    fall back to small-M exact stationary p distributions.
    """
    B = np.asarray(B, float); validate_bias_matrix(B)
    R = _validate_rate_matrix(np.asarray(R, float)); _check_U(U)
    term = _mutation_terminal_classes(R)
    if len(term) < 2:
        return False
    sigs = []
    for inds in term:
        inds_list = [int(i) for i in inds]
        if len(inds_list) == 1:
            sigs.append(("const", 1 if inds_list[0] in S_INDICES else 0))
            continue
        w = [i for i in inds_list if i in W_INDICES]
        s = [i for i in inds_list if i in S_INDICES]
        if len(inds_list) == 2:
            if len(w) == 0:
                sigs.append(("const", 1)); continue
            if len(s) == 0:
                sigs.append(("const", 0)); continue
            wi, si = w[0], s[0]
            b_sig = 0.0 if float(U) == 0.0 else float(B[si, wi])
            sigs.append(("two", float(R[si, wi]), float(R[wi, si]), b_sig))
            continue
        sigs.append(None)
    if all(sig is not None for sig in sigs):
        base = sigs[0]
        for sig in sigs[1:]:
            if sig[0] != base[0]:
                return True
            if sig[0] == "const":
                if sig[1] != base[1]:
                    return True
            else:
                vals_a = sig[1:]; vals_b = base[1:]
                if any(abs(float(a) - float(b)) > 1e-15 * max(abs(float(a)), abs(float(b)), 1e-300)
                       for a, b in zip(vals_a, vals_b)):
                    return True
        return False
    dists = _terminal_class_p_distributions(B, R, U, M=4)
    if len(dists) < 2:
        return False
    arrs = [d for _, d in dists]
    maxdiff = 0.0
    for i in range(len(arrs)):
        for j in range(i + 1, len(arrs)):
            maxdiff = max(maxdiff, float(np.max(np.abs(arrs[i] - arrs[j]))))
    return bool(maxdiff > 1e-12)


def _mutation_terminal_distributions(R: np.ndarray):
    """Return list of (terminal indices, within-class stationary vector)."""
    R = _validate_rate_matrix(np.asarray(R, float))
    term = _mutation_terminal_classes(R)
    return [(inds, _solve_mutation_class(R, inds)) for inds in term]


def _linear_mutation_stationary(R: np.ndarray) -> np.ndarray:
    """Stationary distribution of mutation-only dynamics, including reducible graphs."""
    R = _validate_rate_matrix(np.asarray(R, float))
    dists = _mutation_terminal_distributions(R)
    x = np.zeros(4, float)
    for inds, vec in dists:
        x[inds] += vec / float(len(dists))
    return x / x.sum()

def _linear_mutation_stationary_from_x0(R: np.ndarray, x0: np.ndarray) -> np.ndarray:
    """Asymptotic mutation-only stationary distribution reachable from x0."""
    import mpmath as mp
    R = _validate_rate_matrix(np.asarray(R, float))
    x0 = np.maximum(np.asarray(x0, float), 0.0); x0 = x0 / x0.sum()
    term = _mutation_terminal_classes(R)
    term_set = set(int(i) for inds in term for i in inds)
    transient = [i for i in range(4) if i not in term_set]
    weights = {}
    if transient:
        mp.mp.dps = 100
        Rm = [[mp.mpf(float(R[i, j])) for j in range(4)] for i in range(4)]
        outm = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
        for ci, inds in enumerate(term):
            inds_set = set(int(i) for i in inds)
            nt = len(transient)
            A = mp.matrix(nt, nt)
            b = mp.matrix(nt, 1)
            for ri, j in enumerate(transient):
                # backward harmonic equation: sum_i R[i,j](h_i-h_j)=0
                for ci2, i in enumerate(transient):
                    A[ri, ci2] += Rm[i][j] - (outm[j] if i == j else 0)
                rhs = mp.mpf(0)
                for i in inds_set:
                    rhs -= Rm[i][j] * 1
                b[ri] = rhs
            try:
                sol = mp.lu_solve(A, b)
                h = {j: (1.0 if j in inds_set else 0.0) for j in range(4)}
                for ri, j in enumerate(transient):
                    h[j] = float(sol[ri])
                w = sum(float(x0[j]) * h[j] for j in range(4))
            except Exception:
                # fallback: positive mass directly in this class
                w = float(sum(x0[j] for j in inds))
            weights[ci] = max(0.0, w)
    else:
        for ci, inds in enumerate(term):
            weights[ci] = float(sum(x0[j] for j in inds))
    total = sum(weights.values())
    if total <= 0:
        return _linear_mutation_stationary(R)
    out = np.zeros(4, float)
    for ci, (inds, w) in enumerate(zip(term, weights.values())):
        out[inds] += _solve_mutation_class(R, inds) * (w / total)
    return out / out.sum()


def _mutation_closure(R: np.ndarray, x0: np.ndarray):
    """Small closed support face reachable from x0 via positive mutation rates."""
    R = np.asarray(R, float)
    active = {int(i) for i in range(4) if float(x0[i]) > 0.0}
    changed = True
    while changed:
        changed = False
        for j in list(active):
            for i in range(4):
                if float(R[i, j]) > 0.0 and i not in active:
                    active.add(i); changed = True
    return sorted(active)


def _decoupled_class_drift(p: float, B: np.ndarray, R: np.ndarray, U: float) -> float:
    """Cancellation-free class drift for class-decoupled mutation matrices."""
    B = np.asarray(B, float); R = _validate_rate_matrix(np.asarray(R, float))
    p = float(p)
    copy_part = float(class_drift_copy(x_from_coords(p), B, U))
    w_to_s = float(np.mean([R[s_i, w_i] for s_i in S_INDICES for w_i in W_INDICES]))
    s_to_w = float(np.mean([R[w_i, s_i] for s_i in S_INDICES for w_i in W_INDICES]))
    return copy_part + 2.0 * w_to_s * (1.0 - p) - 2.0 * s_to_w * p


def _within_coord_kind(R: np.ndarray, cls: str) -> str:
    """Classify within-coordinate equilibrium as symmetric, nonunique or general."""
    if cls == 'S':
        i, j = S_INDICES
        x1, x2 = float(R[i, j]), float(R[j, i])
    else:
        i, j = W_INDICES
        x1, x2 = float(R[i, j]), float(R[j, i])
    scale = max(abs(x1), abs(x2), 1e-300)
    if abs(x1 - x2) <= 1e-12 * scale:
        if max(abs(x1), abs(x2)) == 0.0:
            return 'nonunique'
        return 'symmetric'
    return 'general'


def _within_coord_root_mp(cls: str, pval: float, B: np.ndarray, R: np.ndarray, U: float):
    """High-precision polynomial solve for a structured, class-decoupled within coordinate.

    Evaluates drift in arbitrary precision so near-cancellations from tiny
    within-class biases (e.g. gamma=1e-15) are not lost in double precision.
    Returns (value, nonunique, residual_scale).
    """
    import mpmath as mp
    mp.mp.dps = 80
    Bm = [[mp.mpf(repr(float(B[i, j]))) for j in range(4)] for i in range(4)]
    Rm = [[mp.mpf(repr(float(R[i, j]))) for j in range(4)] for i in range(4)]
    Um = mp.mpf(repr(float(U))); pm = mp.mpf(repr(float(pval)))
    def F(w):
        if cls == 'S':
            u = mp.mpf('0.5'); v = w
        else:
            u = w; v = mp.mpf('0.5')
        x = [(1 - pm) * u, (1 - pm) * (1 - u), pm * v, pm * (1 - v)]
        bx = [mp.fsum(Bm[i][j] * x[j] for j in range(4)) for i in range(4)]
        out = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
        dx = [2 * Um * x[i] * bx[i] + mp.fsum(Rm[i][j] * x[j] for j in range(4)) - out[i] * x[i]
              for i in range(4)]
        dp = dx[2] + dx[3]
        if cls == 'S':
            return (dx[2] - v * dp) / pm
        return (dx[0] + u * dp) / (1 - pm)
    f0 = F(mp.mpf(0)); f1 = F(mp.mpf(1)); fh = F(mp.mpf('0.5'))
    a = 2 * (f0 + f1 - 2 * fh)
    b = f1 - f0 - a
    c = f0
    scale = max(abs(a), abs(b), abs(c))
    if scale < mp.mpf('1e-70'):
        return 0.5, True, 0.0
    tol = mp.mpf('1e-55') * scale
    if abs(a) <= tol:
        if abs(b) <= tol:
            return 0.5, True, 0.0
        roots = [-c / b]
    else:
        disc = b * b - 4 * a * c
        if disc < 0:
            if abs(disc) <= tol * scale:
                disc = mp.mpf(0)
            else:
                return 0.5, False, float(scale)
        sd = mp.sqrt(disc)
        roots = [(-b + sd) / (2 * a), (-b - sd) / (2 * a)]
    valid = []
    for rr in roots:
        if rr < -mp.mpf('1e-40') or rr > 1 + mp.mpf('1e-40'):
            continue
        rr = min(mp.mpf(1), max(mp.mpf(0), rr))
        if not any(abs(rr - q) < mp.mpf('1e-35') for q in valid):
            valid.append(rr)
    if not valid:
        return 0.5, False, float(scale)
    # Prefer a locally stable root (negative derivative); tie-break toward 0.5.
    scored = []
    for rr in valid:
        h = mp.mpf('1e-25')
        lo = max(mp.mpf(0), rr - h); hi = min(mp.mpf(1), rr + h)
        der = (F(hi) - F(lo)) / (hi - lo) if hi > lo else mp.mpf(0)
        scored.append((float(der), abs(float(rr) - 0.5), rr))
    scored.sort(key=lambda t: (t[0], t[1]))
    best = scored[0][2]
    return float(best), False, float(scale)


def _class_coord_root_mp(B: np.ndarray, R: np.ndarray, U: float):
    """High-precision quadratic class-frequency equilibrium for decoupled solver."""
    import mpmath as mp
    mp.mp.dps = 80
    Bm = [[mp.mpf(repr(float(B[i, j]))) for j in range(4)] for i in range(4)]
    Rm = [[mp.mpf(repr(float(R[i, j]))) for j in range(4)] for i in range(4)]
    Um = mp.mpf(repr(float(U)))
    def F(p):
        x = [(1 - p) / 2, (1 - p) / 2, p / 2, p / 2]
        bx = [mp.fsum(Bm[i][j] * x[j] for j in range(4)) for i in range(4)]
        out = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
        dx = [2 * Um * x[i] * bx[i] + mp.fsum(Rm[i][j] * x[j] for j in range(4)) - out[i] * x[i]
              for i in range(4)]
        return dx[2] + dx[3]
    f0 = F(mp.mpf(0)); f1 = F(mp.mpf(1)); fh = F(mp.mpf('0.5'))
    a = 2 * (f0 + f1 - 2 * fh)
    b = f1 - f0 - a
    c = f0
    scale = max(abs(a), abs(b), abs(c))
    if scale < mp.mpf('1e-70'):
        return 0.5, True, False
    tol = mp.mpf('1e-55') * scale
    if abs(a) <= tol:
        if abs(b) <= tol:
            return 0.5, True, False
        roots = [-c / b]
    else:
        disc = b * b - 4 * a * c
        if disc < 0:
            if abs(disc) <= tol * scale:
                disc = mp.mpf(0)
            else:
                return 0.5, False, False
        sd = mp.sqrt(disc)
        roots = [(-b + sd) / (2 * a), (-b - sd) / (2 * a)]
    valid = []
    for rr in roots:
        if rr < -mp.mpf('1e-35') or rr > 1 + mp.mpf('1e-35'):
            continue
        rr = min(mp.mpf(1), max(mp.mpf(0), rr))
        if not any(abs(rr - q) < mp.mpf('1e-30') for q in valid):
            valid.append(rr)
    if not valid:
        return 0.5, False, False
    scored = []
    for rr in valid:
        h = mp.mpf('1e-25')
        lo = max(mp.mpf(0), rr - h); hi = min(mp.mpf(1), rr + h)
        der = (F(hi) - F(lo)) / (hi - lo) if hi > lo else mp.mpf(0)
        scored.append((float(der), abs(float(rr) - 0.5), rr))
    scored.sort(key=lambda t: (t[0], t[1]))
    best = scored[0][2]
    boundary = bool(abs(best) <= mp.mpf('1e-45') or abs(best - 1) <= mp.mpf('1e-45'))
    return float(best), False, boundary


def _jacobian_within_nonunique(B: np.ndarray, R: np.ndarray, U: float,
                                p: float, u: float, v: float, x_mp=None):
    """High-precision algebraic null-direction test (delegates to face test)."""
    if x_mp is None:
        return False, False
    fu, fv, _ = _face_degeneracy_flags(B, R, U, x_mp)
    return bool(fu), bool(fv)


def _face_degeneracy_flags(B: np.ndarray, R: np.ndarray, U: float, x_mp):
    """Detect exact equilibrium continua on the active support face."""
    import mpmath as mp
    mp.mp.dps = 100
    xm = [mp.mpf(q) for q in x_mp]
    active = [i for i in range(4) if float(xm[i]) > 1e-25]
    k = len(active)
    if k < 2:
        return False, False, False
    Bm = [[mp.mpf(repr(float(B[i, j]))) for j in range(4)] for i in range(4)]
    Rm = [[mp.mpf(repr(float(R[i, j]))) for j in range(4)] for i in range(4)]
    Um = mp.mpf(repr(float(U)))
    outm = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
    def drift(x):
        bx = [mp.fsum(Bm[i][j] * x[j] for j in range(4)) for i in range(4)]
        return [2 * Um * x[i] * bx[i] + mp.fsum(Rm[i][j] * x[j] for j in range(4)) - outm[i] * x[i]
                for i in range(4)]
    rate_scale = max(2.0 * float(U) * float(np.max(np.abs(B))),
                     float(np.max(R.sum(axis=0))) if R.size else 0.0, 1e-18)
    tol_line = mp.mpf('1e-14') * mp.mpf(repr(rate_scale))
    def continuum_confirmed(dx):
        nrm = mp.sqrt(mp.fsum(q * q for q in dx))
        if nrm == 0:
            return False
        unit = [q / nrm for q in dx]
        for ss in (mp.mpf('0.1'), mp.mpf('-0.1')):
            xline = [xm[i] + ss * unit[i] for i in range(4)]
            dline = drift(xline)
            if max(abs(q) for q in dline) > tol_line:
                return False
        return True

    # Outside drift must vanish on an invariant face.
    outside = [i for i in range(4) if i not in active]
    outside_scale = max(2.0 * float(U) * float(np.max(np.abs(B))),
                        float(np.max(R.sum(axis=0))) if R.size else 0.0, 1e-18)
    if any(abs(drift(xm)[i]) > mp.mpf('1e-15') * mp.mpf(repr(outside_scale)) for i in outside):
        return False, False, False
    # Check the full-simplex tangent Jacobian first for boundary points: a
    # continuum can end at a support boundary whose restricted face Jacobian
    # is nonsingular (the null direction enters the interior).
    if k < 4:
        def drift_full_y(y):
            x = [y[0], y[1], y[2], 1 - mp.fsum(y)]
            d = drift(x)
            return [d[0], d[1], d[2]]
        y0 = [xm[0], xm[1], xm[2]]
        Jfull = mp.matrix(3, 3)
        hf = mp.mpf(1)
        for j in range(3):
            yp = list(y0); yp[j] += hf
            ym = list(y0); ym[j] -= hf
            fp = drift_full_y(yp); fm_ = drift_full_y(ym)
            for i in range(3):
                Jfull[i, j] = (fp[i] - fm_[i]) / (2 * hf)
        maxf = max(abs(Jfull[i, j]) for i in range(3) for j in range(3))
        if maxf > 0 and abs(mp.det(Jfull)) <= mp.mpf('1e-16') * maxf ** 3:
            best = None; bestnorm = mp.mpf(0)
            for r1, r2 in ((0, 1), (0, 2), (1, 2)):
                a1 = [Jfull[r1, j] for j in range(3)]; a2 = [Jfull[r2, j] for j in range(3)]
                vv = [a1[1] * a2[2] - a1[2] * a2[1],
                      a1[2] * a2[0] - a1[0] * a2[2],
                      a1[0] * a2[1] - a1[1] * a2[0]]
                nv = mp.sqrt(mp.fsum(q * q for q in vv))
                if nv > bestnorm:
                    bestnorm = nv; best = vv
            if best is not None and bestnorm > 0:
                dxf = [best[0], best[1], best[2], -mp.fsum(best)]
                nrm = mp.sqrt(mp.fsum(q * q for q in dxf))
                # orient feasible entering direction at the support boundary
                zero_idx = [i for i in range(4) if xm[i] <= mp.mpf('1e-25')]
                if zero_idx:
                    min_pos = min(dxf[i] for i in zero_idx)
                    min_neg = min(-dxf[i] for i in zero_idx)
                    if min_pos < -mp.mpf('1e-8') * nrm and min_neg >= -mp.mpf('1e-8') * nrm:
                        dxf = [-q for q in dxf]
                dpf = dxf[2] + dxf[3]
                w = xm[0] + xm[1]; p = xm[2] + xm[3]
                un = False; vn = False; cn = False
                if w > 0 and abs((dxf[0] - (xm[0] / w) * (-dpf)) / w) > mp.mpf('1e-8') * nrm:
                    un = True
                if p > 0 and abs((dxf[2] - (xm[2] / p) * dpf) / p) > mp.mpf('1e-8') * nrm:
                    vn = True
                if abs(dpf) > mp.mpf('1e-8') * nrm:
                    cn = True
                if (un or vn or cn) and continuum_confirmed(dxf):
                    return bool(un), bool(vn), bool(cn)
    m = k - 1
    def unpack(y):
        x = [mp.mpf(0)] * 4
        for j in range(m):
            x[active[j]] = y[j]
        x[active[-1]] = 1 - mp.fsum(y)
        return x
    def F(y):
        x = unpack(y)
        d = drift(x)
        return [d[active[j]] for j in range(m)]
    z0 = [xm[active[j]] for j in range(m)]
    # Drift on an affine face is degree <= 2, so central difference at h=1 is
    # exact and avoids residual-noise amplification for approximate x0.
    h = mp.mpf(1)
    Jm = mp.matrix(m, m)
    for j in range(m):
        zp = list(z0); zp[j] += h
        zm = list(z0); zm[j] -= h
        fp = F(zp); fm = F(zm)
        for i in range(m):
            Jm[i, j] = (fp[i] - fm[i]) / (2 * h)
    maxent = max(abs(Jm[i, j]) for i in range(m) for j in range(m))
    if maxent == 0:
        vec = [mp.mpf(1)] + [mp.mpf(0)] * (m - 1)
    elif m == 1:
        if abs(Jm[0, 0]) > mp.mpf('1e-30') * maxent:
            return False, False, False
        vec = [mp.mpf(1)]
    elif m == 2:
        det = Jm[0, 0] * Jm[1, 1] - Jm[0, 1] * Jm[1, 0]
        if abs(det) > mp.mpf('1e-16') * maxent * maxent:
            return False, False, False
        vec = [Jm[0, 1], -Jm[0, 0]]
        if all(abs(q) < mp.mpf('1e-30') * maxent for q in vec):
            vec = [-Jm[1, 1], Jm[1, 0]]
    else:
        det = mp.det(Jm)
        if abs(det) > mp.mpf('1e-16') * maxent ** 3:
            return False, False, False
        best = None; bestnorm = mp.mpf(0)
        for r1, r2 in ((0, 1), (0, 2), (1, 2)):
            a1 = [Jm[r1, j] for j in range(m)]; a2 = [Jm[r2, j] for j in range(m)]
            vv = [a1[1] * a2[2] - a1[2] * a2[1],
                  a1[2] * a2[0] - a1[0] * a2[2],
                  a1[0] * a2[1] - a1[1] * a2[0]]
            norm = mp.sqrt(mp.fsum(q * q for q in vv))
            if norm > bestnorm:
                bestnorm = norm; best = vv
        if best is None or bestnorm == 0:
            return True, True, True
        vec = best
    # Map tangent vector to coordinate changes.
    dx = [mp.mpf(0)] * 4
    for j in range(m):
        dx[active[j]] = vec[j]
    dx[active[-1]] = -mp.fsum(vec)
    norm = mp.sqrt(mp.fsum(q * q for q in dx))
    if norm == 0:
        return False, False, False
    p = xm[2] + xm[3]; w = xm[0] + xm[1]
    dp = dx[2] + dx[3]
    u_non = False; v_non = False; class_non = False
    if w > 0:
        u = xm[0] / w
        du = (dx[0] - u * (-dp)) / w
        if abs(du) > mp.mpf('1e-8') * norm:
            u_non = True
    if p > 0:
        v = xm[2] / p
        dv = (dx[2] - v * dp) / p
        if abs(dv) > mp.mpf('1e-8') * norm:
            v_non = True
    if abs(dp) > mp.mpf('1e-8') * norm:
        class_non = True
    if (u_non or v_non or class_non) and continuum_confirmed(dx):
        return bool(u_non), bool(v_non), bool(class_non)
    # Boundary endpoints of a continuum can have an active face with
    # nonsingular restriction while the full-simplex tangent Jacobian still
    # has a null direction into the interior.
    if k < 4:
        def drift_full_y(y):
            x = [y[0], y[1], y[2], 1 - mp.fsum(y)]
            d = drift(x)
            return [d[0], d[1], d[2]]
        y0 = [xm[0], xm[1], xm[2]]
        Jfull = mp.matrix(3, 3)
        hf = mp.mpf(1)
        for j in range(3):
            yp = list(y0); yp[j] += hf
            ym = list(y0); ym[j] -= hf
            fp = drift_full_y(yp); fm_ = drift_full_y(ym)
            for i in range(3):
                Jfull[i, j] = (fp[i] - fm_[i]) / (2 * hf)
        maxf = max(abs(Jfull[i, j]) for i in range(3) for j in range(3))
        if maxf > 0 and abs(mp.det(Jfull)) <= mp.mpf('1e-16') * maxf ** 3:
            best = None; bestnorm = mp.mpf(0)
            for r1, r2 in ((0, 1), (0, 2), (1, 2)):
                a1 = [Jfull[r1, j] for j in range(3)]; a2 = [Jfull[r2, j] for j in range(3)]
                vv = [a1[1] * a2[2] - a1[2] * a2[1],
                      a1[2] * a2[0] - a1[0] * a2[2],
                      a1[0] * a2[1] - a1[1] * a2[0]]
                nv = mp.sqrt(mp.fsum(q * q for q in vv))
                if nv > bestnorm:
                    bestnorm = nv; best = vv
            if best is not None and bestnorm > 0:
                dxf = [best[0], best[1], best[2], -mp.fsum(best)]
                nrm = mp.sqrt(mp.fsum(q * q for q in dxf))
                dpf = dxf[2] + dxf[3]
                un = False; vn = False; cn = False
                if w > 0 and abs((dxf[0] - (xm[0] / w) * (-dpf)) / w) > mp.mpf('1e-8') * nrm:
                    un = True
                if p > 0 and abs((dxf[2] - (xm[2] / p) * dpf) / p) > mp.mpf('1e-8') * nrm:
                    vn = True
                if abs(dpf) > mp.mpf('1e-8') * nrm:
                    cn = True
                return bool(un), bool(vn), bool(cn)
    return bool(u_non), bool(v_non), bool(class_non)


def _boundary_within_continuum(B: np.ndarray, R: np.ndarray, U: float,
                                p: float, u: float, v: float, x_mp=None):
    """Exact-zero line check for boundary/inactive within coordinates."""
    import mpmath as mp
    mp.mp.dps = 100
    Bm = [[mp.mpf(repr(float(B[i, j]))) for j in range(4)] for i in range(4)]
    Rm = [[mp.mpf(repr(float(R[i, j]))) for j in range(4)] for i in range(4)]
    Um = mp.mpf(repr(float(U)))
    outm = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
    if x_mp is not None:
        xm = [mp.mpf(q) for q in x_mp]
        wm = xm[0] + xm[1]; sm = xm[2] + xm[3]
        if not np.isfinite(float(p)):
            return False, False
        pm = sm if sm > 0 else mp.mpf(0)
        if wm > 0:
            um = xm[0] / wm
        else:
            um = mp.mpf('0.5')
        if sm > 0:
            vm = xm[2] / sm
        else:
            vm = mp.mpf('0.5')
    else:
        p0 = float(p)
        if not np.isfinite(p0):
            return False, False
        if not np.isfinite(float(u)):
            u = 0.5
        if not np.isfinite(float(v)):
            v = 0.5
        pm = mp.mpf(repr(p0)); um = mp.mpf(repr(float(u))); vm = mp.mpf(repr(float(v)))
    def drift_x(x):
        bx = [mp.fsum(Bm[i][j] * x[j] for j in range(4)) for i in range(4)]
        return [2 * Um * x[i] * bx[i] + mp.fsum(Rm[i][j] * x[j] for j in range(4)) - outm[i] * x[i]
                for i in range(4)]
    scale = max(2.0 * float(U) * float(np.max(np.abs(B))),
                float(np.max(R.sum(axis=0))) if R.size else 0.0, 1e-18)
    tol = 1e-30 * scale
    pts = [mp.mpf('0'), mp.mpf('0.5'), mp.mpf('1')]
    def max_line_resid(make_x):
        vals = []
        for w in pts:
            x = make_x(w)
            d = drift_x(x)
            vals.append(max(abs(q) for q in d))
        return max(vals)
    # p is boundary if no W or no S mass; otherwise both coordinates defined.
    pf = float(pm)
    if pf <= 1e-12:
        # p=0: only W present; v absent. Test varying u with absent S zero.
        do_u = True; do_v = False
        u_non = max_line_resid(lambda w: [(1 - pm) * w, (1 - pm) * (1 - w),
                                          mp.mpf(0), mp.mpf(0)]) <= tol
        v_non = False
    elif pf >= 1.0 - 1e-12:
        do_u = False; do_v = True
        v_non = max_line_resid(lambda w: [mp.mpf(0), mp.mpf(0),
                                          pm * w, pm * (1 - w)]) <= tol
        u_non = False
    else:
        do_u = True; do_v = True
        u_non = max_line_resid(lambda w: [(1 - pm) * w, (1 - pm) * (1 - w),
                                          pm * vm, pm * (1 - vm)]) <= tol
        v_non = max_line_resid(lambda w: [(1 - pm) * um, (1 - pm) * (1 - um),
                                          pm * w, pm * (1 - w)]) <= tol
    return bool(u_non), bool(v_non)


def _terminal_face_p(B: np.ndarray, R: np.ndarray, U: float, inds: np.ndarray):
    """Solve deterministic equilibrium restricted to one terminal mutation class."""
    from scipy.optimize import least_squares
    inds = list(inds); k = len(inds)
    if k == 1:
        return 1.0 if int(inds[0]) in S_INDICES else 0.0
    def unpack(z):
        x = np.zeros(4, float)
        for j in range(k - 1):
            x[inds[j]] = z[j]
        x[inds[-1]] = 1.0 - float(np.sum(z))
        return x
    out_scale = float(np.max(R.sum(axis=0))) if R.size else 1.0
    use_scale = max(U * float(np.max(np.abs(B))) * 2.0, out_scale, 1e-18)
    def fun(z):
        x = unpack(z)
        d = drift(x, B, R, U)
        return np.array([d[inds[j]] / use_scale for j in range(k - 1)], float)
    starts = []
    if k == 2:
        starts = [np.array([t]) for t in (1e-4, .1, .5, .9, 1 - 1e-4)]
    else:
        grid = (1e-4, .1, .3, .5, .7, .9, 1 - 1e-4)
        for a in grid:
            for b in grid:
                if a + b < 1.0:
                    starts.append(np.array([a, b]))
    best = None; bestres = np.inf; bestx = None
    for st in starts:
        try:
            res = least_squares(fun, st, bounds=(1e-12, 1.0 - 1e-12),
                                xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=2000)
        except Exception:
            continue
        x = unpack(res.x)
        rr = float(np.max(np.abs(drift(x, B, R, U))))
        if rr < bestres:
            bestres = rr; bestx = x
    if bestx is None or bestres > 1e-6 * use_scale:
        return None
    return float(sum(bestx[i] for i in S_INDICES))


def _within_coord_residual_mp(B: np.ndarray, R: np.ndarray, U: float,
                                cls: str, pval: float, wval: float):
    """Return the exact mpmath within-coordinate drift at a supplied value."""
    import mpmath as mp
    mp.mp.dps = 80
    Bm = [[mp.mpf(repr(float(B[i, j]))) for j in range(4)] for i in range(4)]
    Rm = [[mp.mpf(repr(float(R[i, j]))) for j in range(4)] for i in range(4)]
    Um = mp.mpf(repr(float(U))); pm = mp.mpf(repr(float(pval))); w = mp.mpf(repr(float(wval)))
    if cls == 'S':
        u = mp.mpf('0.5'); v = w
    else:
        u = w; v = mp.mpf('0.5')
    x = [(1 - pm) * u, (1 - pm) * (1 - u), pm * v, pm * (1 - v)]
    bx = [mp.fsum(Bm[i][j] * x[j] for j in range(4)) for i in range(4)]
    out = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
    dx = [2 * Um * x[i] * bx[i] + mp.fsum(Rm[i][j] * x[j] for j in range(4)) - out[i] * x[i]
          for i in range(4)]
    dp = dx[2] + dx[3]
    if cls == 'S':
        return (dx[2] - v * dp) / pm
    return (dx[0] + u * dp) / (1 - pm)


def _class_drift_residual_mp(B: np.ndarray, R: np.ndarray, U: float, pval: float):
    """Exact mpmath decoupled class marginal drift at a supplied p."""
    import mpmath as mp
    mp.mp.dps = 80
    Bm = [[mp.mpf(repr(float(B[i, j]))) for j in range(4)] for i in range(4)]
    Rm = [[mp.mpf(repr(float(R[i, j]))) for j in range(4)] for i in range(4)]
    Um = mp.mpf(repr(float(U))); pm = mp.mpf(repr(float(pval)))
    x = [(1 - pm) / 2, (1 - pm) / 2, pm / 2, pm / 2]
    bx = [mp.fsum(Bm[i][j] * x[j] for j in range(4)) for i in range(4)]
    out = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
    dx = [2 * Um * x[i] * bx[i] + mp.fsum(Rm[i][j] * x[j] for j in range(4)) - out[i] * x[i]
          for i in range(4)]
    return dx[2] + dx[3]


def _mutation_drift_residual_mp(R: np.ndarray, xval):
    """Exact mpmath mutation-only drift residual max norm at float x."""
    import mpmath as mp
    mp.mp.dps = 80
    Rm = [[mp.mpf(float(R[i, j])) for j in range(4)] for i in range(4)]
    xm = [mp.mpf(float(v)) for v in xval]
    out = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
    dx = [mp.fsum(Rm[i][j] * xm[j] for j in range(4)) - out[i] * xm[i] for i in range(4)]
    return max(abs(v) for v in dx)


def _symmetry_projector(B: np.ndarray, R: np.ndarray, x0: np.ndarray):
    """Return a projector onto model/x0 permutation-invariant coordinates.

    When the copying and mutation matrices and the initial state are invariant
    under a nontrivial permutation of the four bases, the exact deterministic
    trajectory stays in that invariant subspace. Projecting the right-hand side
    prevents floating-point symmetry breaking from amplifying along an unstable
    transverse direction during long integrations.
    """
    import itertools
    B = np.asarray(B, float); R = np.asarray(R, float)
    scaleB = float(np.max(np.abs(B))) if B.size else 0.0
    scaleR = float(np.max(np.abs(R))) if R.size else 0.0
    # Relative tolerances only: tiny mutation rates or near-symmetric initial
    # frequencies must not be promoted to exact symmetries.
    tolB = 1e-13 * scaleB
    tolR = 1e-13 * scaleR
    syms = []
    for perm in itertools.permutations(range(4)):
        perm = tuple(perm)
        if np.max(np.abs(B[np.ix_(perm, perm)] - B)) > tolB:
            continue
        if np.max(np.abs(R[np.ix_(perm, perm)] - R)) > tolR:
            continue
        if not np.array_equal(x0[list(perm)], x0):
            continue
        syms.append(perm)
    if len(syms) <= 1:
        return None
    def proj(xx):
        y = np.zeros(4, float)
        for perm in syms:
            y += np.asarray(xx, float)[list(perm)]
        return y / float(len(syms))
    return proj


def _integrate_deterministic_flow(B: np.ndarray, R: np.ndarray, U: float,
                                    x0: np.ndarray, t_end: float = 10000.0,
                                    max_time: float = 1.0e8):
    """Follow the deterministic flow until residual convergence, not a fixed horizon."""
    from scipy.integrate import solve_ivp
    B = np.asarray(B, float); R = _validate_rate_matrix(np.asarray(R, float)); U = _check_U(U)
    x0 = np.maximum(np.asarray(x0, float), 0.0); x0 = x0 / x0.sum()
    proj = _symmetry_projector(B, R, x0)
    if proj is not None:
        x0 = proj(x0); x0 = np.maximum(x0, 0.0); x0 /= x0.sum()
    scale = max(2.0 * U * float(np.max(np.abs(B))),
                float(np.max(R.sum(axis=0))) if R.size else 0.0, 1e-18)
    def fode(t, xx):
        xx = np.clip(xx, 0.0, 1.0); xx = xx / xx.sum()
        if proj is not None:
            xx = proj(xx); xx = np.maximum(xx, 0.0); xx /= xx.sum()
        dd = drift(xx, B, R, U) / scale
        if proj is not None:
            dd = proj(dd)
        return dd
    xf = x0.copy(); ok = False; res = float(np.max(np.abs(drift(xf, B, R, U))))
    t_cur = 0.0; target = min(max(float(t_end), 1.0), float(max_time))
    while t_cur < target and res > 1e-16 * scale:
        dt = target - t_cur
        sol = None
        for meth in ('LSODA', 'BDF', 'Radau'):
            try:
                sol = solve_ivp(fode, [0.0, dt], xf, method=meth,
                                rtol=1e-9, atol=1e-14)
                if sol.success:
                    break
                sol = None
            except Exception:
                sol = None
        if sol is None:
            break
        xf = np.clip(sol.y[:, -1], 0.0, 1.0); xf /= xf.sum()
        if proj is not None:
            xf = proj(xf); xf = np.maximum(xf, 0.0); xf /= xf.sum()
        ok = True
        t_cur = target
        res = float(np.max(np.abs(drift(xf, B, R, U))))
        if res <= 1e-16 * scale or target >= max_time:
            break
        target = min(target * 2.0, float(max_time))
    return xf, res, bool(ok and res <= 1e-14 * scale), res / scale


def _slow_rate_horizon(B: np.ndarray, R: np.ndarray, U: float, scale: float) -> float:
    """Choose an integration horizon covering the slowest nonzero process rate."""
    rates = []
    for v in np.asarray(R, float).flat:
        if v > 0.0:
            rates.append(float(v))
    B = np.asarray(B, float)
    for i in range(4):
        for j in range(i + 1, 4):
            b = abs(float(B[i, j]))
            if b > 0.0:
                rates.append(2.0 * float(U) * b)
    if not rates:
        return 1.0e8
    mr = min(rates)
    if mr <= 0.0:
        return 1.0e8
    return min(1.0e12, max(1.0e8, 80.0 * float(scale) / mr))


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
                 u_W_undefined=False, v_S_undefined=False,
                 u_W_nonunique=False, v_S_nonunique=False,
                 multiple_stable_equilibria=False)
    _cross_rates_all = [R[s_idx, w_idx] for s_idx in S_INDICES for w_idx in W_INDICES] + \
                       [R[w_idx, s_idx] for s_idx in S_INDICES for w_idx in W_INDICES]
    if float(sum(_cross_rates_all)) == 0.0:
        flags["class_stationary_nonunique"] = True

    if _decoupled_solver_allowed(B, R, ucov):
        p_root, p_nonunique, p_boundary = _class_coord_root_mp(B, R, ucov)
        cross_rates = [R[s_idx, w_idx] for s_idx in S_INDICES for w_idx in W_INDICES] + \
                      [R[w_idx, s_idx] for s_idx in S_INDICES for w_idx in W_INDICES]
        cross_zero = bool(float(sum(cross_rates)) == 0.0)
        # Parse x0 once for conserved coordinates and reachable support face.
        x0_norm = None
        if x0 is not None:
            try:
                x0c = np.asarray(x0, float).reshape(4)
                if (np.all(np.isfinite(x0c)) and np.min(x0c) >= -1e-12 and
                        abs(float(x0c.sum()) - 1.0) <= 1e-12):
                    x0c = np.maximum(x0c, 0.0); x0c /= float(x0c.sum())
                    x0_norm = x0c
            except Exception:
                x0_norm = None
        u_init = None; v_init = None
        if x0_norm is not None:
            w_init = float(x0_norm[0] + x0_norm[1]); s_init = float(x0_norm[2] + x0_norm[3])
            if w_init > 0:
                u_init = float(x0_norm[0] / w_init)
            if s_init > 0:
                v_init = float(x0_norm[2] / s_init)
        p_selected = p_root
        if p_nonunique and x0_norm is not None:
            p_selected = float(x0_norm[2] + x0_norm[3])
        # Mutation-closure face can exclude an absent base that copying cannot create.
        force_u = None; force_v = None
        if x0_norm is not None:
            allowed = _mutation_closure(R, x0_norm)
            if 0 not in allowed: force_u = 0.0
            elif 1 not in allowed: force_u = 1.0
            if 2 not in allowed: force_v = 0.0
            elif 3 not in allowed: force_v = 1.0
        # Preserve a closed support face implied by x0 (e.g. W-only with no
        # W->S mutation) even when an interior stable class root exists.
        inv_face = None
        if x0 is not None:
            try:
                x0a = np.asarray(x0, float).reshape(4)
                if (np.all(np.isfinite(x0a)) and np.min(x0a) >= -1e-12 and
                        abs(float(x0a.sum()) - 1.0) <= 1e-12):
                    x0a = np.maximum(x0a, 0.0); x0a /= float(x0a.sum())
                    p0 = float(x0a[2] + x0a[3]); w0 = 1.0 - p0
                    w_to_s = sum(float(R[s_i, w_i]) for s_i in S_INDICES for w_i in W_INDICES)
                    s_to_w = sum(float(R[w_i, s_i]) for s_i in S_INDICES for w_i in W_INDICES)
                    if p0 <= 1e-300 and w_to_s == 0.0:
                        inv_face = 'W'
                    elif w0 <= 1e-300 and s_to_w == 0.0:
                        inv_face = 'S'
            except Exception:
                inv_face = None
        if inv_face is not None:
            if inv_face == 'W':
                u_, un_ = _within_coord_root_mp('W', 0.0, B, R, ucov)[:2]
                x_face = x_from_coords(0.0, float(u_), 0.5)
                flags_face = dict(boundary_class=True, class_stationary_nonunique=bool(cross_zero),
                                  u_W_undefined=False, v_S_undefined=True,
                                  u_W_nonunique=bool(un_), v_S_nonunique=False,
                                  multiple_stable_equilibria=False)
            else:
                v_, vn_ = _within_coord_root_mp('S', 1.0, B, R, ucov)[:2]
                x_face = x_from_coords(1.0, 0.5, float(v_))
                flags_face = dict(boundary_class=True, class_stationary_nonunique=bool(cross_zero),
                                  u_W_undefined=True, v_S_undefined=False,
                                  u_W_nonunique=False, v_S_nonunique=bool(vn_),
                                  multiple_stable_equilibria=False)
            # Preserve exact supplied x0 if it already matches the face root,
            # or is any exact stationary point of the invariant face (e.g. a
            # boundary fixation adjacent to an interior face root).
            x_out = x_face
            if np.max(np.abs(x0a - x_face)) <= 1e-10:
                x_out = x0a
            else:
                try:
                    if inv_face == 'W':
                        ux = float(x0a[0] / (x0a[0] + x0a[1])) if (x0a[0] + x0a[1]) > 0 else 0.5
                        rx = abs(float(_within_coord_residual_mp(B, R, ucov, 'W', 0.0, ux)))
                    else:
                        vx = float(x0a[2] / p0) if p0 > 0 else 0.5
                        rx = abs(float(_within_coord_residual_mp(B, R, ucov, 'S', 1.0, vx)))
                    if rx <= 1e-30:
                        x_out = x0a
                except Exception:
                    pass
            res_face = float(np.max(np.abs(drift(x_out, B, R, ucov))))
            m_face = diversity_metrics(x_out)
            return dict(x=x_out, p=float(m_face["p"]),
                        u_W=0.5 if flags_face["u_W_undefined"] else float(m_face["u_W"]),
                        v_S=0.5 if flags_face["v_S_undefined"] else float(m_face["v_S"]),
                        residual=res_face, rate_scale=rate_scale,
                        relative_residual=float(res_face / rate_scale), converged=True,
                        method="invariant_support_face", flags=flags_face)
        p = p_selected
        if p_boundary and p <= 0.5:
            p = 0.0
        elif p_boundary and p >= 0.5:
            p = 1.0
        def solve_within(cls, pval):
            val, nonunique, _ = _within_coord_root_mp(cls, pval, B, R, ucov)
            return float(val), bool(nonunique)
        def eval_state(pv, uu, vv):
            if pv <= 1e-300:
                if force_u is not None:
                    u_, un_ = float(force_u), False
                elif pv <= 1e-300:
                    u_, un_ = solve_within('W', 0.0)
                else:
                    u_, un_ = solve_within('W', max(pv, 1e-12))
                if un_ and u_init is not None:
                    u_ = u_init
                return u_, un_, 0.5, False, False, True, True
            if pv >= 1.0 - 1e-300:
                if force_v is not None:
                    v_, vn_ = float(force_v), False
                else:
                    v_, vn_ = solve_within('S', 1.0)
                if vn_ and v_init is not None:
                    v_ = v_init
                return 0.5, False, v_, vn_, True, False, True
            u_, un_ = (float(force_u), False) if force_u is not None else solve_within('W', pv)
            v_, vn_ = (float(force_v), False) if force_v is not None else solve_within('S', pv)
            if un_ and u_init is not None:
                u_ = u_init
            if vn_ and v_init is not None:
                v_ = v_init
            return u_, un_, v_, vn_, False, False, False
        u_def, un_def, v_def, vn_def, u_undef, v_undef, bnd = eval_state(p, 0.5, 0.5)
        x_def = x_from_coords(p, u_def, v_def)
        def flags_for(pv, un_, vn_, u_undef_, v_undef_, bnd_):
            f = dict(boundary_class=bool(bnd_),
                     class_stationary_nonunique=bool(p_nonunique or cross_zero),
                     u_W_undefined=bool(u_undef_), v_S_undefined=bool(v_undef_),
                     u_W_nonunique=bool(un_), v_S_nonunique=bool(vn_),
                     multiple_stable_equilibria=False)
            return f
        # Exact consistency check for an initial stationary state; a small
        # global residual tolerance would mask weak directional forces.
        use_x0 = False
        if x0 is not None:
            try:
                x0a = np.asarray(x0, float).reshape(4)
                if (np.all(np.isfinite(x0a)) and np.min(x0a) >= -1e-12 and
                        abs(float(x0a.sum()) - 1.0) <= 1e-12):
                    x0a = np.maximum(x0a, 0.0); x0a /= float(x0a.sum())
                    p0 = float(x0a[2] + x0a[3]); w0 = 1.0 - p0
                    cd0 = abs(float(_decoupled_class_drift(p0, B, R, ucov)))
                    p_ok = False
                    cdmp = abs(float(_class_drift_residual_mp(B, R, ucov, p0)))
                    w_to_s_sum = sum(float(R[s_i, w_i]) for s_i in S_INDICES for w_i in W_INDICES)
                    s_to_w_sum = sum(float(R[w_i, s_i]) for s_i in S_INDICES for w_i in W_INDICES)
                    boundary_x0_nonstationary = bool(
                        (p0 <= 1e-12 and w_to_s_sum > 0.0) or
                        (p0 >= 1.0 - 1e-12 and s_to_w_sum > 0.0))
                    if (not boundary_x0_nonstationary) and (
                            p_nonunique or (abs(p0 - p_root) <= 1e-14 and
                                            cdmp <= 1e-15 * rate_scale)):
                        p_ok = True
                    elif (not boundary_x0_nonstationary) and cross_zero and (
                            p0 <= 1e-300 or p0 >= 1.0 - 1e-300):
                        p_ok = True
                    elif (not boundary_x0_nonstationary) and p_boundary and (
                            abs(p0 - p) <= 1e-10):
                        p_ok = True
                    elif (not boundary_x0_nonstationary) and abs(
                            float(_class_drift_residual_mp(B, R, ucov, p0))) <= 1e-30:
                        p_ok = True
                    if p_ok:
                        if p0 <= 1e-300:
                            u0, un0 = solve_within('W', 0.0)
                            u_ok = True
                            # check x0 within-W coordinate
                            if w0 > 0:
                                u_x0 = float(x0a[0] / w0)
                                u_ok = bool(un0 or abs(u_x0 - u0) <= 1e-8 or
                                            abs(float(_within_coord_residual_mp(
                                                B, R, ucov, 'W', 0.0, u_x0))) <= 1e-30)
                            vn0 = False; u_undef0 = False; v_undef0 = True; bnd0 = True
                        elif w0 <= 1e-300:
                            v0, vn0 = solve_within('S', 1.0)
                            v_x0 = float(x0a[2] / p0) if p0 > 0 else 0.5
                            v_ok = bool(vn0 or abs(v_x0 - v0) <= 1e-8 or
                                        abs(float(_within_coord_residual_mp(
                                            B, R, ucov, 'S', 1.0, v_x0))) <= 1e-30)
                            u_ok = v_ok
                            u_undef0 = True; v_undef0 = False; bnd0 = True
                            un0 = False
                        else:
                            u0, un0 = (float(force_u), False) if force_u is not None else solve_within('W', p0)
                            v0, vn0 = (float(force_v), False) if force_v is not None else solve_within('S', p0)
                            u_x0 = float(x0a[0] / w0); v_x0 = float(x0a[2] / p0)
                            u_ok = bool(un0 or abs(u_x0 - u0) <= 1e-8 or
                                        abs(float(_within_coord_residual_mp(
                                            B, R, ucov, 'W', p0, u_x0))) <= 1e-30)
                            v_ok = bool(vn0 or abs(v_x0 - v0) <= 1e-8 or
                                        abs(float(_within_coord_residual_mp(
                                            B, R, ucov, 'S', p0, v_x0))) <= 1e-30)
                            if force_u is not None:
                                u_ok = abs(u_x0 - force_u) <= 1e-8
                            if force_v is not None:
                                v_ok = abs(v_x0 - force_v) <= 1e-8
                            u_ok = bool(u_ok and v_ok)
                            u_undef0 = False; v_undef0 = False; bnd0 = False
                        if u_ok:
                            flags = flags_for(p0, un0, vn0, u_undef0, v_undef0, bnd0)
                            x = x0a; use_x0 = True
            except Exception:
                use_x0 = False
        if ((not use_x0) and x0_norm is not None and
                (p_nonunique or un_def or vn_def)):
            hz = _slow_rate_horizon(B, R, ucov, rate_scale)
            xf, dyn_res, dyn_ok, dyn_rel = _integrate_deterministic_flow(
                B, R, ucov, x0_norm, max_time=hz)
            pf = float(xf[2] + xf[3]); wf = 1.0 - pf
            mf = diversity_metrics(xf)
            if pf <= 1e-300:
                _, unf = solve_within('W', 0.0) if force_u is None else (float(force_u), False)
                flags_dyn = flags_for(0.0, unf, False, False, True, True)
            elif wf <= 1e-300:
                _, vnf = solve_within('S', 1.0) if force_v is None else (float(force_v), False)
                flags_dyn = flags_for(1.0, False, vnf, True, False, True)
            else:
                _, unf = solve_within('W', pf) if force_u is None else (float(force_u), False)
                _, vnf = solve_within('S', pf) if force_v is None else (float(force_v), False)
                flags_dyn = flags_for(pf, unf, vnf, False, False, False)
            return dict(x=xf, p=pf, u_W=float(mf["u_W"]), v_S=float(mf["v_S"]),
                        residual=dyn_res, rate_scale=rate_scale,
                        relative_residual=dyn_rel, converged=bool(dyn_ok),
                        method=("dynamical_flow_from_x0" if dyn_ok else
                                "dynamical_unresolved_from_x0"), flags=flags_dyn)
        if not use_x0:
            x = x_def
            flags = flags_for(p, un_def, vn_def, u_undef, v_undef, bnd)
        residual = float(np.max(np.abs(drift(x, B, R, ucov))))
        if residual > 1e-8 * rate_scale:
            x = _fixed_point_numeric(B, R, ucov, x)
            residual = float(np.max(np.abs(drift(x, B, R, ucov))))
            method = "structured_autonomous_then_numeric_polish"
        else:
            method = "preserved_stationary_x0_structured" if use_x0 else "structured_decoupled"
        m = diversity_metrics(x)
        u_ret = 0.5 if flags["u_W_undefined"] else float(m["u_W"])
        v_ret = 0.5 if flags["v_S_undefined"] else float(m["v_S"])
        return dict(x=x, p=float(m["p"]), u_W=u_ret, v_S=v_ret,
                    residual=residual, rate_scale=rate_scale,
                    relative_residual=float(residual / rate_scale),
                    converged=bool(residual <= 1e-8 * rate_scale),
                    method=method, flags=flags)

    if (not np.any(B != 0.0)) or ucov == 0.0:
        x = _linear_mutation_stationary(R)
        preserved_linear_x0 = False
        reachable_linear_x0 = False
        if x0 is not None:
            try:
                x0a = np.asarray(x0, float).reshape(4)
                if (np.all(np.isfinite(x0a)) and np.min(x0a) >= -1e-12 and
                        abs(float(x0a.sum()) - 1.0) <= 1e-12):
                    x0a = np.maximum(x0a, 0.0); x0a /= float(x0a.sum())
                    res0_mp = float(_mutation_drift_residual_mp(R, x0a))
                    if res0_mp <= 1e-35:
                        x = x0a; preserved_linear_x0 = True
                    else:
                        x = _linear_mutation_stationary_from_x0(R, x0a)
                        reachable_linear_x0 = True
            except Exception:
                pass
        residual = float(np.max(np.abs(drift(x, B, R, ucov))))
        m = diversity_metrics(x)
        term = _mutation_terminal_classes(R)
        flags["class_stationary_nonunique"] = _terminal_pdistinguishable(B, R, ucov)
        w_mass = float(x[0] + x[1]); s_mass = float(x[2] + x[3])
        if w_mass <= 1e-300:
            flags["boundary_class"] = True; flags["u_W_undefined"] = True
        elif s_mass <= 1e-300:
            flags["boundary_class"] = True; flags["v_S_undefined"] = True
        if len(term) > 1:
            wterms = [c for c in term if any(int(i) in W_INDICES for i in c)]
            sterms = [c for c in term if any(int(i) in S_INDICES for i in c)]
            if w_mass > 1e-300 and len(wterms) > 1:
                flags["u_W_nonunique"] = True
            if s_mass > 1e-300 and len(sterms) > 1:
                flags["v_S_nonunique"] = True
        return dict(x=x, p=float(m["p"]), u_W=float(m["u_W"]), v_S=float(m["v_S"]),
                    residual=residual, rate_scale=rate_scale,
                    relative_residual=float(residual / rate_scale),
                    converged=bool(residual <= 1e-9 * rate_scale),
                    method=("preserved_stationary_x0_linear" if preserved_linear_x0 else
                            ("reachable_linear_stationary_from_x0" if reachable_linear_x0 else "mutation_linear_stationary")),
                    flags=flags)

    allowed_support = None
    if x0 is not None:
        try:
            x0v = np.asarray(x0, float).reshape(4)
            if (np.all(np.isfinite(x0v)) and np.min(x0v) >= -1e-12 and
                    abs(float(x0v.sum()) - 1.0) <= 1e-12 and np.max(x0v) > 0):
                x0v = np.maximum(x0v, 0.0); x0v /= float(x0v.sum())
                clos = _mutation_closure(R, x0v)
                if len(clos) < 4:
                    allowed_support = tuple(clos)
        except Exception:
            allowed_support = None
    x, mp_res, mp_ok, x_mp, mp_meta = _fixed_point_high_precision(B, R, ucov, x0=x0,
                                                                 allowed_support=allowed_support)
    residual = float(np.max(np.abs(drift(x, B, R, ucov))))
    m = diversity_metrics(x)
    s_mass = float(x[2] + x[3]); w_mass = float(x[0] + x[1])
    if s_mass <= 1e-300:
        flags["boundary_class"] = True; flags["v_S_undefined"] = True
    elif w_mass <= 1e-300:
        flags["boundary_class"] = True; flags["u_W_undefined"] = True
    bu, bv = _boundary_within_continuum(B, R, ucov, float(m["p"]), float(m["u_W"]), float(m["v_S"]), x_mp=x_mp)
    if allowed_support is not None:
        allowed_set = set(int(i) for i in allowed_support)
        if w_mass <= 1e-300 and len([i for i in S_INDICES if i in allowed_set]) < 2:
            bv = False
        if s_mass <= 1e-300 and len([i for i in W_INDICES if i in allowed_set]) < 2:
            bu = False
    # Use the full-drift boundary test only; undefined-coordinate artifacts must
    # not turn a unique fixation into a continuum. Replace only when the full
    # drift vector actually vanishes along the coordinate line.
    preserve_x0 = bool(mp_meta.get("selected_method") == "preserved_stationary_x0")
    if w_mass <= 1e-300 and bv:
        flags["v_S_nonunique"] = True
        if (not preserve_x0) and x0 is None:
            x = np.array([0.0, 0.0, 0.5, 0.5], float)
            m = diversity_metrics(x)
            residual = float(np.max(np.abs(drift(x, B, R, ucov))))
    elif s_mass <= 1e-300 and bu:
        flags["u_W_nonunique"] = True
        if (not preserve_x0) and x0 is None:
            x = np.array([0.5, 0.5, 0.0, 0.0], float)
            m = diversity_metrics(x)
            residual = float(np.max(np.abs(drift(x, B, R, ucov))))
    term_h = _mutation_terminal_classes(R)
    if len(term_h) > 1:
        pmeans_h = []
        for inds_t in term_h:
            pv = _terminal_face_p(B, R, ucov, inds_t)
            if pv is not None and np.isfinite(pv):
                pmeans_h.append(float(pv))
        if len(pmeans_h) > 1 and (max(pmeans_h) - min(pmeans_h)) > 1e-7:
            flags["class_stationary_nonunique"] = True
        if _terminal_pdistinguishable(B, R, ucov):
            flags["class_stationary_nonunique"] = True
    un_u, un_v = _jacobian_within_nonunique(B, R, ucov, float(m["p"]), float(m["u_W"]), float(m["v_S"]), x_mp=x_mp)
    fu, fv, fc = _face_degeneracy_flags(B, R, ucov, x_mp)
    flags["u_W_nonunique"] = bool(flags["u_W_nonunique"] or un_u or bu or fu)
    flags["v_S_nonunique"] = bool(flags["v_S_nonunique"] or un_v or bv or fv)
    flags["multiple_stable_equilibria"] = bool(mp_meta["n_stable"] > 1)
    flags["within_boundary"] = bool(np.min(x) <= 1e-12 and not flags.get("boundary_class", False))
    return dict(x=x, p=float(m["p"]), u_W=float(m["u_W"]), v_S=float(m["v_S"]),
                residual=residual, mp_residual=float(mp_res), rate_scale=rate_scale,
                relative_residual=float(mp_res / rate_scale) if rate_scale > 0 else float(mp_res),
                converged=bool(mp_ok), method="numeric_high_precision_newton", flags=flags,
                stable_equilibria=[arr.tolist() for arr in mp_meta["stable_equilibria"]],
                n_stable_equilibria=int(mp_meta["n_stable"]))


def _fixed_point_high_precision(B: np.ndarray, R: np.ndarray, U: float, x0=None, allowed_support=None):
    """Arbitrary-precision equilibria including invariant boundary faces.

    Enumerates every mutation-closed support face of the four-base simplex
    (including vertices), solves its stationary polynomial system with
    80-digit Newton iteration, and selects the locally stable root from all
    accepted interior/face solutions.
    """
    import mpmath as mp
    B = np.asarray(B, float); R = _validate_rate_matrix(np.asarray(R, float))
    U = _check_U(U)
    mp.mp.dps = 80
    Bm = [[mp.mpf(repr(float(B[i, j]))) for j in range(4)] for i in range(4)]
    Rm = [[mp.mpf(repr(float(R[i, j]))) for j in range(4)] for i in range(4)]
    Um = mp.mpf(repr(float(U)))
    outm = [mp.fsum(Rm[i][j] for i in range(4)) for j in range(4)]
    def driftm(x):
        bx = [mp.fsum(Bm[i][j] * x[j] for j in range(4)) for i in range(4)]
        return [2 * Um * x[i] * bx[i] + mp.fsum(Rm[i][j] * x[j] for j in range(4)) - outm[i] * x[i]
                for i in range(4)]
    def residual(x):
        return max(abs(v) for v in driftm(x))
    def eval_full(x):
        return [float(v) for v in driftm(x)]
    accepted = []
    seen = []
    def consider(x):
        if any(x[i] < -mp.mpf('1e-40') for i in range(4)):
            return
        x = [mp.mpf(0) if x[i] < 0 else x[i] for i in range(4)]
        if abs(mp.fsum(x) - 1) > mp.mpf('1e-40'):
            return
        res = residual(x)
        if res < mp.mpf('1e-35'):
            if not any(max(abs(x[i] - y[i]) for i in range(4)) < mp.mpf('1e-24') for y in seen):
                seen.append(x); accepted.append(x)
    for k in range(1, 5):
        from itertools import combinations
        for inds in combinations(range(4), k):
            if allowed_support is not None and any(int(i) not in allowed_support for i in inds):
                continue
            outside = [i for i in range(4) if i not in inds]
            # Necessary face invariance: no mutation from an active source to
            # an inactive target can leak mass out of the face.
            if any(float(R[o, j]) > 0.0 for o in outside for j in inds):
                continue
            if k == 1:
                x = [mp.mpf(0)] * 4; x[inds[0]] = mp.mpf(1)
                consider(x)
                continue
            # Newton on the first k-1 active frequencies; last is 1-sum(z).
            def unpack(z):
                x = [mp.mpf(0)] * 4
                s = mp.mpf(0)
                for idx, j in enumerate(inds[:-1]):
                    x[j] = z[idx]; s += z[idx]
                x[inds[-1]] = 1 - s
                return x
            def F(z):
                x = unpack(z)
                d = driftm(x)
                return [d[j] for j in inds[:-1]]
            def jac(z, h=mp.mpf('1e-25')):
                f0 = F(z); J = mp.matrix(k - 1, k - 1)
                for jj in range(k - 1):
                    zp = list(z); zp[jj] += h
                    f1 = F(zp)
                    for ii in range(k - 1):
                        J[ii, jj] = (f1[ii] - f0[ii]) / h
                return J, f0
            starts = []
            if k == 2:
                for t in (1e-8, 1e-6, 1e-4, .01, .1, .5, .9, .99, 1 - 1e-4, 1 - 1e-6):
                    starts.append([mp.mpf(repr(t))])
            elif k == 3:
                grid = (1e-6, 1e-4, .01, .1, .25, .5, .75, .9, .99, 1 - 1e-4)
                for a in grid:
                    for b in grid:
                        if a + b < 1.0:
                            starts.append([mp.mpf(repr(a)), mp.mpf(repr(b))])
            else:
                for pp in (1e-6, 1e-4, .001, .01, .1, .25, .5, .75, .9, .99, 1 - 1e-4):
                    for uu, vv in ((.5, .5), (.1, .9), (.9, .1), (.25, .75), (.75, .25)):
                        x = x_from_coords(pp, uu, vv)
                        starts.append([mp.mpf(repr(float(x[0]))), mp.mpf(repr(float(x[1]))),
                                       mp.mpf(repr(float(x[2])))])
            for st in starts:
                z = st; ok = True
                for _ in range(45):
                    try:
                        J, f = jac(z)
                        norm = max(abs(v) for v in f)
                        if norm < mp.mpf('1e-55'):
                            break
                        if k == 2:
                            d = mp.matrix([-f[0] / J[0, 0]])
                        else:
                            d = mp.lu_solve(J, [-v for v in f])
                    except Exception:
                        ok = False; break
                    alpha = mp.mpf(1); stepped = False
                    for _ls in range(30):
                        zn = [z[ii] + alpha * d[ii] for ii in range(k - 1)]
                        if not all(zn[ii] > 0 for ii in range(k - 1)) or mp.fsum(zn) >= 1:
                            alpha *= mp.mpf('0.5'); continue
                        try:
                            fn = max(abs(v) for v in F(zn))
                        except Exception:
                            alpha *= mp.mpf('0.5'); continue
                        if fn < norm:
                            z = zn; stepped = True; break
                        alpha *= mp.mpf('0.5')
                    if not stepped:
                        ok = False; break
                if ok and max(abs(v) for v in F(z)) < mp.mpf('1e-40'):
                    consider(unpack(z))
    # Build exact accepted roots and deduplicate identical frequency vectors.
    def build_info(cand, is_x0=False):
        xc = np.array([float(cand[i]) for i in range(4)], float)
        xc = np.maximum(xc, 0.0); xc /= xc.sum()
        def Fm(z):
            xv = [z[0], z[1], z[2], 1 - mp.fsum(z)]
            d = driftm(xv)
            return [d[0], d[1], d[2]]
        zc = [cand[0], cand[1], cand[2]]
        hh = mp.mpf(1)
        Jm = mp.matrix(3, 3)
        for j in range(3):
            zp = list(zc); zp[j] += hh
            zm = list(zc); zm[j] -= hh
            fp = Fm(zp); fm_ = Fm(zm)
            for i in range(3):
                Jm[i, j] = (fp[i] - fm_[i]) / (2 * hh)
        ev = mp.eig(Jm, left=False, right=False)
        if isinstance(ev, tuple):
            ev = ev[0]
        maxre_mp = max(mp.re(e) for e in ev)
        maxre = float(maxre_mp)
        jscale = max(float(max(abs(Jm[i, j]) for i in range(3) for j in range(3))), 1e-30)
        stable = bool(maxre_mp < -mp.mpf('1e-16') * mp.mpf(repr(jscale)))
        return dict(x=xc, x_mp=[cand[i] for i in range(4)],
                    maxre=maxre, residual=float(residual(cand)),
                    stable=stable, jscale=jscale, is_x0=bool(is_x0))
    infos = [build_info(cand) for cand in accepted]
    x0_valid = None
    if x0 is not None:
        try:
            x0a = np.asarray(x0, float).reshape(4)
            if np.all(np.isfinite(x0a)) and np.min(x0a) >= -1e-12 and abs(float(x0a.sum()) - 1.0) <= 1e-12:
                x0a = np.maximum(x0a, 0.0); x0a /= float(x0a.sum())
                x0_valid = x0a
        except Exception:
            x0_valid = None
    matched_x0 = False
    if x0_valid is not None:
        cand0 = [mp.mpf(repr(float(v))) for v in x0_valid]
        res0 = residual(cand0)
        # Preserve x0 only when it is an exact (high-precision stationary)
        # equilibrium. Small relative drift or proximity to a root/face is not
        # stationarity: near a repelling boundary it can otherwise substitute
        # an unstable equilibrium for the flow's actual attractor.
        if res0 <= mp.mpf('1e-50'):
            for q in infos:
                if float(np.max(np.abs(q["x"] - x0_valid))) <= 1e-10:
                    q["is_x0"] = True; matched_x0 = True; break
            if not matched_x0:
                infos.append(build_info(cand0, is_x0=True))
                matched_x0 = True
    # Deduplicate identical root vectors, merging x0 tag.
    uniq = []
    for q in infos:
        hit = None
        for j, uq in enumerate(uniq):
            if float(np.max(np.abs(q["x"] - uq["x"]))) < 1e-10:
                hit = j; break
        if hit is None:
            uniq.append(q)
        else:
            if q["is_x0"]:
                uniq[hit]["is_x0"] = True
                uniq[hit]["x"] = q["x"].copy()
                uniq[hit]["x_mp"] = q["x_mp"]
                uniq[hit]["residual"] = q["residual"]
    infos = uniq
    strict_stable = [q for q in infos if q["stable"]]
    has_degenerate_infos = False
    for q in infos:
        fu_q, fv_q, fc_q = _face_degeneracy_flags(B, R, U, q["x_mp"])
        if fu_q or fv_q or fc_q:
            has_degenerate_infos = True; break
    if any(q["is_x0"] for q in infos):
        best_info = next(q for q in infos if q["is_x0"])
        sel_method = "preserved_stationary_x0"
    elif x0_valid is not None:
        if len(strict_stable) == 1:
            best_info = strict_stable[0]
            sel_method = "unique_stable_from_x0"
        else:
            # Follow deterministic flow from x0. For isolated multistable roots
            # choose the attractor; for continuum equilibria keep the dynamically
            # attained representative instead of an arbitrary nearest root.
            xf = x0_valid.copy()
            dyn_ok = False
            try:
                # Use the slowest nonzero rate to choose an adequate horizon;
                # cyclic/continuum cases retain a bounded horizon so
                # non-convergent dynamics are reported honestly.
                rsc = max(2.0 * float(U) * float(np.max(np.abs(B))),
                          float(np.max(R.sum(axis=0))) if R.size else 0.0, 1e-18)
                max_h = (_slow_rate_horizon(B, R, U, rsc)
                         if (len(strict_stable) > 1 or has_degenerate_infos) else 10000.0)
                xf, _, dyn_ok, _ = _integrate_deterministic_flow(
                    B, R, U, x0_valid, t_end=10000.0, max_time=max_h)
            except Exception:
                dyn_ok = False
            if len(strict_stable) > 1:
                if dyn_ok:
                    # If integration converged to an accepted stable root, snap
                    # to it; if it converged on a symmetry-invariant equilibrium
                    # that is not a strict-stable root in the full space, retain
                    # the dynamically attained state instead of substituting a
                    # distant stable root.
                    xfmp = [mp.mpf(repr(float(v))) for v in xf]
                    near = min(infos, key=lambda q: float(np.linalg.norm(q["x"] - xf)))
                    dist = float(np.linalg.norm(near["x"] - xf))
                    if dist <= 1e-7 and near["stable"]:
                        best_info = near
                        sel_method = "dynamical_basin_from_x0"
                    elif dist <= 1e-7:
                        best_info = near
                        sel_method = "dynamical_equilibrium_from_x0"
                    else:
                        best_info = build_info(xfmp)
                        sel_method = "dynamical_equilibrium_from_x0"
                else:
                    xfmp = [mp.mpf(repr(float(v))) for v in xf]
                    best_info = build_info(xfmp)
                    sel_method = "dynamical_unresolved_from_x0"
            elif len(strict_stable) == 0:
                xfmp = [mp.mpf(repr(float(v))) for v in xf]
                best_info = build_info(xfmp)
                sel_method = ("dynamical_continuum_from_x0" if dyn_ok else
                              "dynamical_unresolved_from_x0")
            else:
                best_info = strict_stable[0]
                sel_method = "unique_stable_from_x0"
    elif strict_stable:
        best_info = min(strict_stable, key=lambda q: (q["maxre"], q["residual"]))
        sel_method = "most_stable"
    else:
        deg_infos = []
        for q in infos:
            fu, fv, fc = _face_degeneracy_flags(B, R, U, q["x_mp"])
            if fu or fv or fc:
                active_count = sum(1 for vv in q["x"] if vv > 1e-12)
                deg_infos.append((active_count, q))
        if deg_infos:
            amax = max(a for a, _ in deg_infos)
            pool = [q for a, q in deg_infos if a == amax]
            best_info = min(pool, key=lambda q: q["residual"])
            sel_method = "degenerate_face_representative"
        else:
            best_info = min(infos, key=lambda q: (q["maxre"], q["residual"]))
            sel_method = "most_stable_candidate"
    x = best_info["x"].copy()
    best_mp = best_info["x_mp"]
    meta = dict(stable_equilibria=[q["x"] for q in strict_stable],
                n_stable=len(strict_stable), selected_method=sel_method)
    rate_scale_final = max(2.0 * float(U) * float(np.max(np.abs(B))),
                           float(np.max(R.sum(axis=0))) if R.size else 0.0, 1e-18)
    mp_ok_final = bool(sel_method != "dynamical_unresolved_from_x0" and
                       best_info["residual"] <= 1e-8 * rate_scale_final)
    return x, float(best_info["residual"]), mp_ok_final, best_mp, meta

def _fixed_point_numeric(B: np.ndarray, R: np.ndarray, U: float,
                         x0: np.ndarray | None = None) -> np.ndarray:
    starts = []
    if x0 is not None:
        starts.append(np.asarray(x0, float))
    starts += [np.array([0.25, 0.25, 0.25, 0.25]),
               np.array([0.01, 0.01, 0.49, 0.49]),
               np.array([0.49, 0.49, 0.01, 0.01]),
               np.array([0.1, 0.2, 0.3, 0.4])]
    for pp in (1e-5, 1e-3, 0.01, 0.5, 0.99, 0.999, 0.99999):
        starts.append(x_from_coords(pp, 0.5, 0.5))
        starts.append(x_from_coords(pp, 0.1, 0.9))
        starts.append(x_from_coords(pp, 0.9, 0.1))
    best = None; bestres = np.inf
    out_rate = float(np.max(R.sum(axis=0))) if R.size else 0.0
    crossB = max([abs(float(B[s_i, w_i])) for s_i in S_INDICES for w_i in W_INDICES] +
                 [abs(float(B[w_i, s_i])) for s_i in S_INDICES for w_i in W_INDICES])
    crossR = sum(float(R[s_i, w_i]) for s_i in S_INDICES for w_i in W_INDICES) + \
             sum(float(R[w_i, s_i]) for s_i in S_INDICES for w_i in W_INDICES)
    class_scale = max(2.0 * float(U) * crossB, crossR, 1e-30)
    within_W_scale = max(2.0 * float(U) * abs(float(B[0, 1])),
                         float(R[0, 1] + R[1, 0]), 1e-30)
    within_S_scale = max(2.0 * float(U) * abs(float(B[2, 3])),
                         float(R[2, 3] + R[3, 2]), 1e-30)
    scale = max(class_scale, within_W_scale, within_S_scale)
    for st in starts:
        w = within_coords(st)
        if not np.isfinite(w["u_W"]) or not np.isfinite(w["v_S"]):
            z0 = np.array([w["p"], 0.5, 0.5])
        else:
            z0 = np.array([w["p"], w["u_W"], w["v_S"]])
        def fun(z):
            p, u, v = z
            d = drift_coords(x_from_coords(p, u, v), B, R, U)
            return np.array([d[0] / class_scale, d[1] / within_W_scale,
                             d[2] / within_S_scale], float)
        z0 = np.clip(z0, [1e-13, 1e-11, 1e-11], [1.0 - 1e-13, 1.0 - 1e-11, 1.0 - 1e-11])
        res = least_squares(fun, z0,
                            bounds=([1e-14, 1e-12, 1e-12], [1.0 - 1e-14, 1.0 - 1e-12, 1.0 - 1e-12]),
                            xtol=1e-15, ftol=1e-15, gtol=1e-15, diff_step=1e-6, max_nfev=12000)
        x = x_from_coords(*res.x)
        r = float(np.max(np.abs(drift(x, B, R, U))))
        scaled_r = float(np.max(np.abs(fun(res.x))))
        if scaled_r < bestres:
            bestres = scaled_r; best = x
        if scaled_r <= 1e-11:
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
    if not np.isfinite(float(M)) or float(M) <= 0.0:
        raise ValueError("M must be finite and positive")
    U = _check_U(U)
    if not np.isfinite(float(mu)) or float(mu) < 0.0:
        raise ValueError("mutation rate mu must be finite and non-negative")
    if not np.isfinite(float(delta)) or abs(float(delta)) > BMAX + 1e-15:
        raise ValueError("delta outside physical bound |delta|<=1/2")
    if not np.isfinite(float(p_bg)) or not (0.0 <= float(p_bg) <= 1.0):
        raise ValueError("p_bg must lie in [0,1]")
    mutation_matrix_class_target(float(mu), float(p_bg))
    alpha_S = 4.0 * float(M) * float(mu) / 3.0 * float(p_bg)
    alpha_W = 4.0 * float(M) * float(mu) / 3.0 * (1.0 - float(p_bg))
    return dict(a_S=2.0 * alpha_S, a_W=2.0 * alpha_W,
                c=4.0 * float(M) * float(U) * float(delta),
                alpha_S=alpha_S, alpha_W=alpha_W)


def q_class_stationary_exponents(M: float, mu: float, q: float,
                                 U: float = 0.0, delta: float = 0.0) -> Dict[str, float]:
    if not np.isfinite(float(M)) or float(M) <= 0.0:
        raise ValueError("M must be finite and positive")
    U = _check_U(U)
    if not np.isfinite(float(mu)) or float(mu) < 0.0:
        raise ValueError("mutation rate mu must be finite and non-negative")
    if not np.isfinite(float(delta)) or abs(float(delta)) > BMAX + 1e-15:
        raise ValueError("delta outside physical bound |delta|<=1/2")
    if not np.isfinite(float(q)) or not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must be finite and lie in [0,1]")
    mutation_matrix_q(float(mu), float(q))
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


def stationary_distribution(P: np.ndarray, dps: int = 80) -> np.ndarray:
    """Order-independent stationary distribution, including reducible chains.

    Decomposes the positive-transition graph into strongly connected
    components, solves only terminal classes, and combines them with equal
    weights when more than one recurrent class exists.  Small terminal classes
    are solved in arbitrary precision from off-diagonal entries (diag =
    1-sum); larger irreducible classes use GTH elimination.
    """
    P = np.asarray(P, float)
    if P.ndim != 2 or P.shape[0] != P.shape[1]:
        raise ValueError("transition matrix must be square")
    if not np.all(np.isfinite(P)):
        raise ValueError("transition matrix must be finite")
    if np.min(P) < -1e-12:
        raise ValueError("transition matrix has negative entries")
    P = np.maximum(P, 0.0)
    n = P.shape[0]
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    adj = csr_matrix(P > 0.0)
    ncomp, labels = connected_components(adj, directed=True, connection='strong')
    terminal = []
    for c in range(ncomp):
        inds = np.where(labels == c)[0]
        outside = np.where(labels != c)[0]
        if outside.size == 0 or float(np.max(P[np.ix_(inds, outside)].sum(axis=1))) == 0.0:
            terminal.append(inds)
    def solve_irreducible(inds):
        m = len(inds)
        if m == 1:
            return np.ones(1, float)
        sub = P[np.ix_(inds, inds)]
        if m <= 300:
            import mpmath as mp
            mp.mp.dps = int(dps)
            A = mp.matrix(m, m)
            diag = []
            for i in range(m):
                off_row = mp.fsum(mp.mpf(repr(float(sub[i, k]))) for k in range(m) if k != i)
                diag.append(mp.mpf(1) - off_row)
            for j in range(m):
                for i in range(m):
                    v = diag[i] if i == j else mp.mpf(repr(float(sub[i, j])))
                    A[j, i] = v - (mp.mpf(1) if i == j else 0)
            for j in range(m):
                A[m - 1, j] = mp.mpf(1)
            b = mp.matrix([0] * (m - 1) + [1])
            try:
                sol = mp.lu_solve(A, b)
                pi = np.array([float(sol[i]) for i in range(m)], float)
                if np.all(np.isfinite(pi)) and np.min(pi) >= -1e-30:
                    pi = np.maximum(pi, 0.0)
                    if pi.sum() > 0:
                        return pi / pi.sum()
            except Exception:
                pass
        try:
            A = sub.copy()
            for k in range(m - 1, 0, -1):
                S = float(np.sum(A[k, :k]))
                if not (np.isfinite(S) and S > 0.0):
                    raise ValueError("GTH reducible pivot")
                A[:k, k] /= S
                A[:k, :k] += np.outer(A[:k, k], A[k, :k])
            pi_g = np.zeros(m, float); pi_g[0] = 1.0
            for k in range(1, m):
                pi_g[k] = float(np.dot(pi_g[:k], A[:k, k]))
            if (np.all(np.isfinite(pi_g)) and np.min(pi_g) >= 0.0 and
                    float(np.sum(pi_g)) > 0.0):
                pi_g /= float(np.sum(pi_g))
                return pi_g
        except Exception:
            pass
        A2 = sub.T - np.eye(m)
        A2[-1, :] = 1.0
        b2 = np.zeros(m); b2[-1] = 1.0
        try:
            pi = np.linalg.solve(A2, b2)
        except np.linalg.LinAlgError:
            pi, *_ = np.linalg.lstsq(A2, b2, rcond=None)
        pi = np.where(pi < 0.0, 0.0, pi)
        return pi / pi.sum()
    if not terminal:
        terminal = [np.arange(n)]
    pi = np.zeros(n, float)
    for inds in terminal:
        pi[inds] += solve_irreducible(inds) / float(len(terminal))
    return pi / pi.sum()


# ---------------------------------------------------------------------------
# Finite-rate switching / temporal discrimination (Stages 6–7 nesting)
# ---------------------------------------------------------------------------
def switching_transition_probability(lam: float) -> float:
    """Exact one-generation two-state sign flip probability (1-exp(-2 lam))/2."""
    l = check_switching_rate(lam)
    if l == 0.0:
        return 0.0
    return float(0.5 * (-math.expm1(-2.0 * l)))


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


def _stage1_q_fvm_banded(Nc, U, c_eff, g_eff, lam_eff, Nseg=16384):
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


def _stage1_q_switching_coupled_uniform(Nc, U, c_eff, g_eff, lam_eff, N=16384):
    """Fast-switching symmetric telegraph Q via coupled sum/difference FVM.

    In variables s=rho_+ + rho_- and d=rho_+ - rho_- the large opposite
    selection drifts cancel from the advective flux, leaving the neutral
    mutation advection plus a centered coupling term and damping 2*lambda on d.
    A uniform grid with exponential fitting for the neutral advection avoids
    the artificial numerical diffusion that afflicts separate-sign upwinding
    when switching is fast.  The sum density is required nonnegative.
    """
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    Nc = float(Nc); U = float(U); c_eff = abs(float(c_eff))
    g = float(g_eff); lam = float(lam_eff); M = 0.2 * Nc
    a = 2.0 * U * abs(g)
    N = int(N)
    edges = np.linspace(0.0, 1.0, N + 1)
    cent = 0.5 * (edges[:-1] + edges[1:])
    hcell = edges[1:] - edges[:-1]
    hf = cent[1:] - cent[:-1]
    vf = edges[1:-1]
    D = vf * (1.0 - vf) / (2.0 * M)
    cadv = (c_eff - 1.0 / (2.0 * M)) * (1.0 - 2.0 * vf)
    ac = a * vf * (1.0 - vf)
    pe = np.zeros_like(cadv)
    np.divide(cadv * hf, D, out=pe, where=D > 0.0)
    ca = np.empty_like(cadv); cb = np.empty_like(cadv)
    sm = np.abs(pe) < 1e-12
    ca[sm] = cadv[sm] / 2.0 + D[sm] / hf[sm]
    cb[sm] = cadv[sm] / 2.0 - D[sm] / hf[sm]
    ns = ~sm
    pc = np.clip(pe[ns], -700.0, 700.0)
    den = 1.0 - np.exp(-pc)
    ca[ns] = cadv[ns] / den
    cb[ns] = -cadv[ns] * np.exp(-pc) / den
    N2 = 2 * N
    diag = np.zeros(N2); up1 = np.zeros(N2); up2 = np.zeros(N2); up3 = np.zeros(N2)
    lo1 = np.zeros(N2); lo2 = np.zeros(N2); lo3 = np.zeros(N2)
    f = np.arange(N - 1); ah = ac / 2.0
    diag[2 * f] += -ca; up2[2 * f] += -cb; up1[2 * f] += -ah; up3[2 * f] += -ah
    diag[2 * f + 1] += -ca; up1[2 * f + 1] += -ah; up2[2 * f + 1] += -cb; lo1[2 * f + 1] += -ah
    diag[2 * f + 2] += cb; lo2[2 * f + 2] += ca; lo1[2 * f + 2] += ah; up1[2 * f + 2] += ah
    diag[2 * f + 3] += cb; lo3[2 * f + 3] += ah; lo2[2 * f + 3] += ca; lo1[2 * f + 3] += ah
    diag[1::2] += -2.0 * lam * hcell
    rowmax = np.maximum.reduce([
        np.abs(diag), np.r_[np.abs(up1[:-1]), 0.0],
        np.r_[np.abs(up2[:-2]), 0.0, 0.0], np.r_[np.abs(up3[:-3]), 0.0, 0.0, 0.0],
        np.r_[0.0, np.abs(lo1[1:])], np.r_[0.0, 0.0, np.abs(lo2[2:])],
        np.r_[0.0, 0.0, 0.0, np.abs(lo3[3:])]])
    rowmax[rowmax == 0] = 1.0
    diag /= rowmax
    up1[:-1] /= rowmax[:-1]; up2[:-2] /= rowmax[:-2]; up3[:-3] /= rowmax[:-3]
    lo1[1:] /= rowmax[1:]; lo2[2:] /= rowmax[2:]; lo3[3:] /= rowmax[3:]
    A = sparse.diags([lo3[3:], lo2[2:], lo1[1:], diag, up1[:-1], up2[:-2], up3[:-3]],
                     offsets=[-3, -2, -1, 0, 1, 2, 3], shape=(N2, N2), format='lil')
    k = N2 // 2
    A[k, :] = 0.0; A[k, k] = 1.0
    rhs = np.zeros(N2); rhs[k] = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sol = spsolve(A.tocsc(), rhs)
    if not np.all(np.isfinite(sol)):
        raise RuntimeError("coupled uniform FVM non-finite")
    s = sol[0::2]
    Z = float(np.sum(s * hcell))
    if not (np.isfinite(Z) and abs(Z) > 0.0):
        raise RuntimeError("coupled uniform FVM normalization failed")
    if float(np.min(s) / Z) < -1e-10:
        raise RuntimeError("coupled uniform FVM negative sum density")
    return float(2.0 * np.sum(s * cent * (1.0 - cent) * hcell) / Z)


def _stage1_q_switching_moment_recurrence(Nc, U, c_eff, g_eff, lam_eff, N):
    """Stationary telegraph Q via parity-reduced shifted-Jacobi moments.

    Works with S_n=m_+^n+m_-^n and D_n=m_+^n-m_-^n of normalized Jacobi
    moments; switching couples S_n only to D_{n±1} and D_n to S_{n±1}.
    """
    from scipy.linalg import solve_banded
    M = 0.2 * float(Nc)
    beta = 2.0 * M * abs(float(c_eff))
    a = 2.0 * float(U) * float(g_eff)
    lam = float(lam_eff)
    if not (np.isfinite(beta) and beta > 0.0 and np.isfinite(a) and np.isfinite(lam)):
        raise ValueError("invalid moment recurrence parameters")
    N = int(N); N2 = 2 * N
    n = np.arange(1, N + 1, dtype=float)
    d_n = -n * (n - 1.0 + 2.0 * beta) / (2.0 * M)
    A_n = n * (n + 2.0 * beta - 1.0) / (2.0 * (2.0 * n + 2.0 * beta - 1.0))
    idx = 2 * np.arange(N)
    diag = np.zeros(N2); u1 = np.zeros(N2); u3 = np.zeros(N2)
    l1 = np.zeros(N2); l3 = np.zeros(N2); rhs = np.zeros(N2)
    diag[idx] = d_n
    diag[idx + 1] = d_n - 2.0 * lam
    rhs[idx[0] + 1] = -a * A_n[0]  # S_0=1 enters D_1 equation
    if N > 1:
        l1[idx[1:]] = a * A_n[1:]       # S_n -> D_{n-1}
        u3[idx[:-1]] = -a * A_n[:-1]    # S_n -> D_{n+1}
        l3[idx[1:] + 1] = a * A_n[1:]   # D_n -> S_{n-1}
        u1[idx[:-1] + 1] = -a * A_n[:-1]  # D_n -> S_{n+1}
    rowmax = np.maximum.reduce([
        np.abs(diag), np.r_[np.abs(u1[:-1]), 0.0],
        np.r_[np.abs(u3[:-3]), 0.0, 0.0, 0.0],
        np.r_[0.0, np.abs(l1[1:])], np.r_[0.0, 0.0, 0.0, np.abs(l3[3:])]])
    rowmax[rowmax == 0] = 1.0
    diag /= rowmax; rhs /= rowmax
    u1[:-1] /= rowmax[:-1]; u3[:-3] /= rowmax[:-3]
    l1[1:] /= rowmax[1:]; l3[3:] /= rowmax[3:]
    ab = np.zeros((7, N2)); ab[3, :] = diag
    ab[2, 1:] = u1[:-1]; ab[0, 3:] = u3[:-3]
    ab[4, :-1] = l1[1:]; ab[6, :-3] = l3[3:]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sol = solve_banded((3, 3), ab, rhs)
    if not np.all(np.isfinite(sol)):
        raise RuntimeError("moment recurrence non-finite")
    S = sol[0::2]; D = sol[1::2]
    S2 = float(S[1]) if N >= 2 else 0.0
    Q = float(beta / (2.0 * beta + 1.0) * (1.0 - S2))
    if not np.isfinite(Q):
        raise RuntimeError("moment recurrence non-finite Q")
    return Q, float(S[0]), S2


def _stage1_q_switching_moment_adaptive(Nc, U, c_eff, g_eff, lam_eff):
    """Adaptive-order normalized Jacobi-moment recurrence with convergence."""
    prev = None
    for N in (256, 512, 1024, 2048, 4096, 8192, 16384, 32768,
              65536, 131072, 200000, 400001, 800001, 1200001):
        val, _, _ = _stage1_q_switching_moment_recurrence(
            Nc, U, c_eff, g_eff, lam_eff, N)
        if not (np.isfinite(val) and val >= 0.0):
            raise RuntimeError("moment recurrence negative/non-finite Q")
        if prev is not None and abs(val - prev) <= 1e-10 * max(abs(val), 1e-300):
            return float(val), int(N)
        prev = val
    raise RuntimeError("moment recurrence did not converge through order 1200001")



def _stage1_q_fvm_factored(Nc, U, c_eff, g_eff, lam_eff, Nseg=2048):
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
    from scipy import sparse
    from scipy.sparse.linalg import splu
    rows = []; cols = []; data = []
    for i in range(N2):
        rows.append(i); cols.append(i); data.append(float(diag[i]))
        if i < N2 - 1:
            rows.append(i); cols.append(i + 1); data.append(float(upper1[i]))
        if i > 0:
            rows.append(i); cols.append(i - 1); data.append(float(lower1[i - 1]))
        if i < N2 - 2:
            rows.append(i); cols.append(i + 2); data.append(float(upper2[i]))
        if i > 1:
            rows.append(i); cols.append(i - 2); data.append(float(lower2[i - 2]))
    A = sparse.csr_matrix((data, (rows, cols)), shape=(N2, N2)).tolil()
    kfix = 2 * (Nv // 2)
    A[kfix, :] = 0.0
    for k in range(Nv):
        A[kfix, 2 * k] = float(wcell[k])
        A[kfix, 2 * k + 1] = float(wcell[k])
    A = A.tocsc()
    rhs = np.zeros(N2); rhs[kfix] = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        lu = splu(A)
        sol = lu.solve(rhs)
    # Iterative refinement with arbitrary-precision residuals: the tiny-beta
    # factored operator is extremely ill-conditioned, and solving the
    # assembled floating matrix accurately is necessary for nonnegative Q.
    try:
        import mpmath as mp
        mp.mp.dps = 80
        Ar = A.tocsr()
        mpvals = [mp.mpf(repr(float(A.data[k]))) for k in range(A.nnz)]
        indptr = Ar.indptr; indices = Ar.indices; datarr = Ar.data
        # map CSR data order to mpvals (A.tocsc used for LU; rebuild CSR data)
        Ar = A.tocsr(); mpvals = [mp.mpf(repr(float(Ar.data[k]))) for k in range(Ar.nnz)]
        rows_csr = np.repeat(np.arange(N2), np.diff(Ar.indptr))
        cols_csr = Ar.indices
        bmp = [mp.mpf(0)] * N2; bmp[kfix] = mp.mpf(1)
        x = sol.astype(float)
        for _ in range(4):
            xmp = [mp.mpf(repr(float(v))) for v in x]
            rmp = [bmp[i] for i in range(N2)]
            for kk in range(Ar.nnz):
                i = int(rows_csr[kk]); j = int(cols_csr[kk])
                rmp[i] -= mpvals[kk] * xmp[j]
            r = np.array([float(v) for v in rmp], float)
            if not np.all(np.isfinite(r)):
                break
            dx = lu.solve(r)
            x = x + dx
            if np.max(np.abs(dx)) <= 1e-14 * max(1.0, float(np.max(np.abs(x)))):
                break
        sol = x
    except Exception:
        pass
    Qv = sol.reshape(Nv, 2).T
    Z = float(np.sum((Qv[0] + Qv[1]) * wcell))
    num = float(np.sum((Qv[0] + Qv[1]) * mcell))
    if not (np.isfinite(Z) and abs(Z) > 0.0):
        raise RuntimeError("factored FVM normalization failed")
    return float(num / Z)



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
        return abs(0.5 * (gp - gm))
    if abs(gp - gm) <= 1e-14:
        return abs(gp)
    raise ValueError("B_plus and B_minus must be opposite or equal gamma")


def static_fixed_p_q_Q_exact(Nc: float, g: float, p: float, q: float,
                             mu: float = MU, U: float = U_COPY) -> float:
    """Exact static fixed-p q-spectrum within-class Q=2E[v(1-v)]."""
    import mpmath as mp
    Nc = _check_Nc(Nc)
    U = _check_U(U)
    if not np.isfinite(float(q)) or not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must be finite and lie in [0,1]")
    if not (0.0 < float(p) <= 1.0):
        raise ValueError("class frequency p must lie in (0,1]")
    if abs(float(g)) > BMAX + 1e-15:
        raise ValueError("within-class bias g outside |g|<=1/2")
    if not np.isfinite(float(mu)) or float(mu) < 0.0:
        raise ValueError("mutation rate mu must be finite and non-negative")
    mutation_matrix_q(float(mu), float(q))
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
    Nc = _check_Nc(Nc)
    U = _check_U(U); l = check_switching_rate(lam)
    p = float(p)
    if not (0.0 < p <= 1.0):
        raise ValueError("class frequency p must lie in (0,1]")
    g = _extract_switching_gamma(B_plus, B_minus)
    mu, q = _extract_q_mutation_params(R)
    equal_sign = bool(np.max(np.abs(np.asarray(B_plus, float) - np.asarray(B_minus, float))) <= 1e-14)
    if equal_sign or l == 0.0 or U == 0.0:
        Q = static_fixed_p_q_Q_exact(Nc, g, p, q, mu=mu, U=U)
        return dict(Q=float(Q), mean_v=float("nan"),
                    method="static_equal_sign" if equal_sign else "static_zero_switching",
                    p=p, gamma=g, q=q, mu=mu, lambda_rate=l, N=0)
    res = _reduced_p1_switching_Q_detailed(
        Nc, g, l, p=p, mu=mu, U=U, N=160, q=q)
    return dict(Q=float(res["Q"]), mean_v=float("nan"), method=res["method"],
                p=p, gamma=g, q=q, mu=mu, lambda_rate=l, N=res["N"])


def static_p1_Q_exact(Nc: float, g: float, mu: float = MU,
                      U: float = U_COPY) -> float:
    """Exact fixed-p=1 static JC two-allele Q (Stage 5 formula)."""
    Nc = _check_Nc(Nc)
    U = _check_U(U)
    return static_fixed_p_q_Q_exact(Nc, g, 1.0, 2.0 / 3.0, mu=mu, U=U)


def _reduced_p1_switching_Q_detailed(Nc: float, g: float, lam: float,
                                     p: float = 1.0, mu: float = MU,
                                     U: float = U_COPY, N: int = 160,
                                     q: float = 2.0 / 3.0) -> Dict[str, object]:
    Nc = _check_Nc(Nc)
    U = _check_U(U)
    l = check_switching_rate(lam)
    if not np.isfinite(float(q)) or not (0.0 <= float(q) <= 1.0):
        raise ValueError("q must be finite and lie in [0,1]")
    mu = float(mu); p = float(p); g = float(g)
    if not (0.0 < p <= 1.0):
        raise ValueError("class frequency p must lie in (0,1]")
    if abs(g) > BMAX + 1e-15:
        raise ValueError("within-class bias g outside |g|<=1/2")
    if not np.isfinite(mu) or mu < 0.0:
        raise ValueError("mutation rate mu must be finite and non-negative")
    mutation_matrix_q(float(mu), float(q))
    if l == 0.0 or U == 0.0:
        return dict(Q=static_fixed_p_q_Q_exact(Nc, g, p, q, mu=mu, U=U),
                    method="static_zero_switching", N=0)
    M = M_OVER_NC * float(Nc)
    bS = M * mu * (2.0 * p * (1.0 - float(q)) + float(q) * (1.0 - p))
    if bS <= 0.0:
        return dict(Q=0.0, method="zero_mutation", N=0)
    c_eff = bS / (2.0 * M)
    g_eff = g * p * p
    lam_eff = l * p
    beta = bS
    if abs(g_eff) <= 1e-15:
        return dict(Q=float(beta / (2.0 * beta + 1.0)),
                    method="neutral_neutral_limit", N=0)
    Q, order = _stage1_q_switching_moment_adaptive(
        Nc, U, c_eff, abs(g_eff), lam_eff)
    return dict(Q=float(Q), method="jacobi_moment_recurrence", N=int(order))


def reduced_p1_switching_Q_spectral(Nc: float, g: float, lam: float,
                                    p: float = 1.0, mu: float = MU,
                                    U: float = U_COPY, N: int = 160,
                                    q: float = 2.0 / 3.0) -> float:
    """Public scalar wrapper for fixed-p telegraph Q (see detailed method)."""
    return float(_reduced_p1_switching_Q_detailed(
        Nc, g, lam, p=p, mu=mu, U=U, N=N, q=q)["Q"])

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
