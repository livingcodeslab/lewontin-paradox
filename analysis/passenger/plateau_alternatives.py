#!/usr/bin/env python3
"""Toy models in docs/plateau-alternatives.md. Run directly for checks and tables.

All parameters are scenarios, not fitted rates. M counts gene copies. The
stationary chains and the record-lineage subchain use floating-point arithmetic.
"""
from itertools import permutations, product
from math import ceil, log, log1p, perm

import numpy as np
from scipy.special import gammaln, hyp1f1
from scipy.stats import binom

from passenger_reference import INTERVALS, choose, compositions, reduced, stationary


def count_kernel(M, probabilities):
    P = binom.pmf(np.arange(M + 1), M, probabilities[:, None])
    np.testing.assert_allclose(P.sum(axis=1), 1, rtol=0, atol=2e-12)
    return P


def clock(nu, hazard):
    """Binary distinct-copy mismatch under a geometric pair time."""
    return 2 * nu * (1 - nu) / (4 * nu * (1 - nu) + (1 - 2 * nu)**2 * hazard)


def shock_chain(M, nu, omega, share):
    """A shared random parent gets fraction share of the gamete mass on a pulse."""
    p = np.arange(M + 1) / M

    def offspring(q):
        return count_kernel(M, nu + (1 - 2 * nu) * q)

    P = (1 - omega) * offspring(p)
    P += omega * ((1 - p[:, None]) * offspring((1 - share) * p)
                  + p[:, None] * offspring((1 - share) * p + share))
    H = (stationary(P) @ (2 * p * (1 - p))) * M / (M - 1)
    hazard = 1 / M + (1 - 1 / M) * omega * share**2
    np.testing.assert_allclose(H, clock(nu, hazard), rtol=1e-10)
    weights = np.full(M, (1 - share) / M)
    weights[0] += share
    triple = (1 - omega) / M**2 + omega * sum(weights**3)
    np.testing.assert_allclose(triple, 1 / M**2 + (1 - 1 / M) * omega * share**2
                               * (3 / M + (1 - 2 / M) * share))
    return H


def compatibility_chain(M, nu, cost):
    """Heterozygote contribution 1-cost, fair gametes, independent mutation."""
    p = np.arange(M + 1) / M
    h = 2 * p * (1 - p)
    q = p * (1 - cost * (1 - p)) / (1 - cost * h)
    P = count_kernel(M, nu + (1 - 2 * nu) * q)
    law = stationary(P)
    H = (law @ h) * M / (M - 1)
    shift = q - p
    linear = 2 * (law @ ((2 * p - 1) * shift)) / H
    square = 2 * (law @ shift**2) / H
    np.testing.assert_allclose(H, clock(nu, 1 / M + linear + square), rtol=1e-10)
    return H, linear, square


def compatibility_diffusion(M, nu, cost):
    """Mean 2p(1-p), not the finite-chain distinct-copy correction."""
    a, z = 2 * M * nu, -M * cost / 2
    return a / (2 * a + 1) * hyp1f1(a + 1, a + 1.5, z) / hyp1f1(a, a + .5, z)


def record_bound(M, s=1., refresh=.1, theta=.97, nu=.001, fraction=.3, growth=1.4):
    """Lower bound P(T<=t) via one exceptionally long inherited timer.

    This is a finite-horizon subevent, not an estimate of stationary C_M.
    The dominated founder count follows a homogeneous binomial chain. Also
    propagate its exact conditional law given the record event as a check.
    """
    assert 1 < growth < (1 - refresh) * (1 + s * (1 - fraction))
    exponent = -(log(theta) + 2 * log1p(-2 * nu)) / log(growth)
    assert 0 < exponent < 1
    K = ceil(log(2 * M * refresh / (1 - theta)) / -log(theta))
    t = ceil(log(fraction * M) / log(growth))
    assert K >= 1 and t >= 1 and M * refresh * theta**K / (1 - theta) <= .5
    event_lower = .5 * M * refresh * theta**(K + t)
    n = np.arange(M + 1)
    x = n / M
    win = x * (1 + s * (1 - x))
    P = count_kernel(M, (1 - refresh) * win)
    lower = np.zeros(M + 1)
    lower[1] = 1.
    conditional = lower.copy()
    for step in range(1, t + 1):
        lower = lower @ P
        no_refresh = (1 - refresh) / (1 - refresh * theta**(K + t - step))
        conditional = conditional @ count_kernel(M, no_refresh * win)
    pair = n * (n - 1) / (M * (M - 1))
    assert np.all(np.cumsum(conditional) <= np.cumsum(lower) + 1e-12)
    return exponent, K, t, event_lower, lower @ pair, event_lower * (lower @ pair)


def check_class_switching(M, s, transition, changing_tv, conserving):
    """Four-nucleotide stationary chain vs. the binary tree bound in §1."""
    # A,T,G,C: XOR 1 flips the label, 2 the GC class, 3 both.
    switch = transition + changing_tv
    mutation = np.array([1 - switch - conserving, conserving, transition, changing_tv])
    mutation = mutation[np.bitwise_xor.outer(np.arange(4), np.arange(4))]
    counts = np.array(list(compositions(M, 4)))
    x = counts / M
    strong = np.array([0, 0, 1, 1])
    q = x @ strong
    gametes = x * (1 + s * (strong - q[:, None]))
    coef = gammaln(M + 1) - gammaln(counts + 1).sum(axis=1)
    law = stationary(np.exp(np.log(gametes @ mutation) @ counts.T + coef))
    ch = (law @ (2 * q * (1 - q))) * M / (M - 1)
    co = (law @ (2 * (x[:, 0] * x[:, 1] + x[:, 2] * x[:, 3]))) * M / (M - 1)
    r = max(abs(1 - 2 * conserving / (1 - switch)), abs(1 - 2 * changing_tv / switch))
    # An independent binary tag on this very tree gives E[r^(2T)] = 1-2H.
    _, H, marker = reduced(M, s, 1, 0, switch, switch, (1 - r) / 2)
    grid = np.arange(M + 1) / M
    np.testing.assert_allclose(ch, (marker @ (2 * grid * (1 - grid))) * M / (M - 1))
    assert abs(co - (1 - ch) / 2) <= .5 - H + 1e-12


def check_phase_moments():
    """Check without-replacement third/fourth-copy estimators against the tract rule."""
    copies = [0, 1, 2, 2, 7, 7, 6]
    M, delta = len(copies), .25
    label = np.array([int(bool(i & 2)) for i in range(8)])
    p = label[copies].mean()
    # Enumerate the actual gamete law without using the exposure formula.
    q = sum(w * (choose(i, j, mask, delta, True) @ label)
            for i, j in product(copies, repeat=2) for mask, w in INTERVALS) / M**2
    g = {}
    for i, j in product(copies, repeat=2):
        exposure = sum(w * np.sign((j & mask & 5).bit_count() - (i & mask & 5).bit_count())
                       for mask, w in INTERVALS if mask & 2)
        g[i, j] = (label[j] - label[i]) * delta * exposure
    # permutations samples distinct positions, not necessarily different haplotypes.
    triples = np.mean([(2 * label[k] - 1) * g[i, j] for i, j, k in permutations(copies, 3)])
    corrected = triples * (M - 1) * (M - 2) / M**2
    assert corrected != 0
    np.testing.assert_allclose(corrected, (2 * p - 1) * (q - p), atol=1e-14)
    four = np.mean([g[i, j] * g[k, m] for i, j, k, m in permutations(copies, 4)])
    three = np.mean([g[i, j] * g[i, k] for i, j, k in permutations(copies, 3)])
    two = np.mean([g[i, j]**2 for i, j in permutations(copies, 2)])
    square = (perm(M, 4) * four + 4 * perm(M, 3) * three + 2 * perm(M, 2) * two) / M**4
    np.testing.assert_allclose(square, (q - p)**2, atol=1e-14)


def main():
    check_phase_moments()
    for M in (3, 6):
        check_class_switching(M, .5, .04, .04, .04)
        check_class_switching(M, .8, .15, .01, .08)
    for M in (3, 12, 32):
        for omega, share in [(0, .5), (.2, .4), (.6, 1.), (1., 0.)]:
            shock_chain(M, .01, omega, share)
        np.testing.assert_allclose(compatibility_chain(M, .01, 0)[0], clock(.01, 1 / M))
    print('Compatibility: M H* linear square diffusion, cost=.04, nu=.0001')
    for M in (16, 64, 128, 256, 512):
        H, linear, square = compatibility_chain(M, .0001, .04)
        approx = compatibility_diffusion(M, .0001, .04)
        print(M, *[f'{a:.9g}' for a in (H, linear, square, approx)])
    assert abs(H - .005) < .0005 and abs(approx - H) < .0001
    print('Illustrative binary: M neutral shock compatibility-diffusion, nu=2e-9')
    nu, target = 2e-9, .0038
    cost = 2 * nu / target
    hazard = 2 * nu * (1 - nu) * (1 / target - 2) / (1 - 2 * nu)**2
    for M in (200_000, 1_000_000, 2_000_000, 4_000_000, 10_000_000, 100_000_000):
        print(M, *(f'{a:.8g}' for a in (clock(nu, 1 / M), clock(nu, hazard + (1 - hazard) / M),
                                        compatibility_diffusion(M, nu, cost))))
    print('Timer: M exponent K t P(record) lower, conditional pair lower, P(T<=t) lower')
    for M in (16, 64, 256, 512):
        print(M, *(f'{a:.8g}' for a in record_bound(M)))
    print('Passed phase moments, class switching, shock pair/triple, compatibility and timer checks.')


if __name__ == '__main__':
    main()
