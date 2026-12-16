#!/usr/bin/env python3
"""Check the assumptions of the two-locus coalescence-time bound.

The Lean theorem in lean/src/LewontinParadox/TwoLocusCoalescence.lean is
conditional on two one-step absorption bounds for the pair process of
passenger_reference.pair_system.  This script verifies those bounds, the
underlying structural inequalities for the conditional parental-S
probabilities a[i,x], and the final expected-coalescence-time bound on
deterministic and random parameter sets.  It also checks the GC-class
lumping used by the symmetric four-nucleotide extension.

All calculators here use new parameters, not the survey's biological
parameters; they are consistency checks, not new estimates.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import passenger_reference as pr


def a_values(M, s, k, r, alpha, beta):
    """Same algebra as pair_system, before its 0/M endpoint assignment."""
    i = np.arange(M + 1, dtype=float)
    q = i / M
    v = q * (1.0 - q)
    qg = q + s * v
    c = q + (s * k) * v
    joint = (1.0 - r) * c + r * c * qg
    h = beta + (1.0 - alpha - beta) * qg
    joint = (1.0 - alpha) * joint + beta * (c - joint)
    a0 = np.empty(M + 1)
    a1 = np.empty(M + 1)
    a0[1:] = joint[1:] / h[1:]
    a1[1:] = (c[1:] - joint[1:]) / (1.0 - h[1:])
    a0[0] = 0.0
    a1[0] = 0.0
    a0[M] = 1.0
    a1[M] = 1.0
    return np.column_stack([a0, a1]), q, h, c


def check_structural(M, s, k, r, alpha, beta, tol=2e-10):
    """Check the a-polymorphism inequalities used by the Lean algebra."""
    eps = min(alpha, beta, 1.0 - alpha, 1.0 - beta)
    assert eps > 0.0
    a, q, h, c = a_values(M, s, k, r, alpha, beta)
    assert np.all(a >= -tol) and np.all(a <= 1.0 + tol)
    assert np.all(h >= eps - tol) and np.all(h <= 1.0 - eps + tol)
    assert np.all(np.abs(a[:, 0] - a[:, 1]) <= 1.0 - 2.0 * eps + tol)
    v = q * (1.0 - q)
    rhs = v * (1.0 - eps) / eps
    dev = (a - q[:, None]) ** 2
    # At q=0 or 1 both sides vanish by the endpoint convention.
    assert np.all(dev <= rhs[:, None] + tol)
    return float(np.max(np.abs(a[:, 0] - a[:, 1]) / np.maximum(1.0 - 2.0 * eps, 1e-30)))


def check_solver_case(M, s, k, r, alpha, beta):
    """Check row absorption bounds, structural inequalities and final T."""
    eps = min(alpha, beta, 1.0 - alpha, 1.0 - beta)
    Q, rho, pi = pr.pair_system(M, s, k, r, alpha, beta)
    rowsum = Q.sum(axis=1)
    coal = 1.0 - rowsum
    lo = eps * eps / M
    hi = (1.0 + s * k) / (eps * M)
    assert np.all(coal >= lo - 2e-12), (M, s, k, r, alpha, beta, coal.min(), lo)
    assert np.all(coal <= hi + 2e-12), (M, s, k, r, alpha, beta, coal.max(), hi)
    T, H, _ = pr.reduced(M, s, k, r, alpha, beta, 0.01)
    T_lo = eps * M / (1.0 + s * k)
    T_hi = M / (eps * eps)
    assert T >= T_lo - 2e-8 * max(1.0, M), (M, s, k, r, alpha, beta, T, T_lo)
    assert T <= T_hi + 2e-8 * max(1.0, M), (M, s, k, r, alpha, beta, T, T_hi)
    check_structural(M, s, k, r, alpha, beta)
    return float(np.min(coal / lo)), float(np.max(coal / hi)), T / M


def check_four_nucleotide_lumping():
    """Symmetric 4-state mutation, no within-class tract effect.

    With mutation probability theta to each of the three other bases, the
    S={G,C}/W={A,T} class transition has S->W probability 2*theta/3 and
    W->S probability 2*theta/3.  This is a binary mutation matrix with
    alpha=beta=2*theta/3; hence the pair process is the binary pair
    process with that symmetric mutation rate.
    """
    for theta in [0.0, 1e-4, 0.01, 0.1, 0.3, 0.5, 0.75]:
        # rows/columns A,C,G,T; symmetric mutation to either other class
        M4 = np.full((4, 4), theta / 3.0)
        np.fill_diagonal(M4, 1.0 - theta)
        # Order A,T (W) then C,G (S) by permutation [0,3,1,2].
        perm = [0, 3, 1, 2]
        P = M4[np.ix_(perm, perm)]
        class1 = P[:2, 2:].sum(axis=1).mean()   # W -> S
        class2 = P[2:, :2].sum(axis=1).mean()   # S -> W
        alpha = beta = 2.0 * theta / 3.0
        assert abs(class1 - alpha) < 1e-12 and abs(class2 - beta) < 1e-12
        # The class transition is exactly [[1-alpha, alpha], [beta, 1-beta]].
        assert abs(P[:2, :2].sum(axis=1).mean() - (1.0 - alpha)) < 1e-12
        assert abs(P[2:, 2:].sum(axis=1).mean() - (1.0 - beta)) < 1e-12


def main():
    rng = np.random.default_rng(20261216)
    # Deterministic corner/grid checks.  Keep M small where eps is tiny so
    # the stationary matrix remains numerically well conditioned.
    M_list = [2, 3, 4, 6, 8, 16, 32]
    ab_list = [0.01, 0.0625, 0.125, 0.25, 0.49, 0.75, 0.99]
    skr_list = [0.0, 0.25, 0.5, 1.0]
    n_struct = 0
    for M in M_list:
        for s, k, r in itertools.product(skr_list, repeat=3):
            for alpha, beta in itertools.product(ab_list, repeat=2):
                check_structural(M, s, k, r, alpha, beta)
                n_struct += 1

    # Solver-level checks on a smaller deterministic grid plus random draws.
    n_solver = 0
    max_tm = 0.0
    grid_M = [2, 3, 4, 8, 16]
    for M in grid_M:
        for s, k, r in [(0.0, 0.0, 0.0), (0.25, 1.0, 0.0),
                        (0.5, 0.5, 0.5), (1.0, 1.0, 0.0),
                        (1.0, 1.0, 1.0)]:
            for alpha, beta in [(0.125, 0.0625), (0.01, 0.01),
                                (0.25, 0.25), (0.49, 0.49),
                                (0.01, 0.5), (0.01, 0.99)]:
                if min(alpha, beta, 1-alpha, 1-beta) < 0.01 and M > 8:
                    continue
                _, _, tm = check_solver_case(M, s, k, r, alpha, beta)
                max_tm = max(max_tm, tm)
                n_solver += 1

    for _ in range(250):
        M = int(rng.integers(2, 33))
        s = float(rng.choice([0.0, 1.0, rng.random()]))
        k = float(rng.choice([0.0, 1.0, rng.random()]))
        r = float(rng.choice([0.0, 1.0, rng.random()]))
        alpha = float(10 ** rng.uniform(-2.0, -0.02))
        beta = float(10 ** rng.uniform(-2.0, -0.02))
        if rng.random() < 0.5:
            alpha = 1.0 - alpha
        if rng.random() < 0.5:
            beta = 1.0 - beta
        alpha = min(max(alpha, 1e-3), 1.0 - 1e-3)
        beta = min(max(beta, 1e-3), 1.0 - 1e-3)
        _, _, tm = check_solver_case(M, s, k, r, alpha, beta)
        max_tm = max(max_tm, tm)
        n_solver += 1

    # Four-nucleotide symmetric mutation projects onto the binary class
    # process with alpha=beta=2*theta/3. Check those symmetric cases too.
    n_four_solver = 0
    for theta in [0.01, 0.1, 0.3, 0.5, 0.75, 0.99]:
        alpha = beta = 2.0 * theta / 3.0
        for M in [2, 4, 8, 16]:
            check_solver_case(M, 0.25, 1.0, 0.0, alpha, beta)
            n_four_solver += 1
    check_four_nucleotide_lumping()

    print(json.dumps({
        "structural_cases": n_struct,
        "solver_cases": n_solver,
        "four_nucleotide_solver_cases": n_four_solver,
        "max_T_over_M": round(max_tm, 6),
        "four_nucleotide_lumping": "passed",
    }, indent=2))


if __name__ == "__main__":
    main()
