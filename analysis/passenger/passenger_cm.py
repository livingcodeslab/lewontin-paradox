#!/usr/bin/env python3
"""Stationary passenger flux split and large-M coefficients (docs/passenger-c-m.md).

Run with OPENBLAS_NUM_THREADS=1. Default: self-tests and deterministic tables.
--paths also runs the three-site conditional-mismatch Monte Carlo tables.
All rates are model inputs, not fitted values. M is the number of gene copies.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement

import numpy as np
from scipy.linalg import solve, solve_discrete_lyapunov
from scipy.optimize import brentq, root
from scipy.special import gammaln

import passenger_reference as pr
from tract_matched import Kval, mask_law
from tract_scaling import C_matrix


U, DELTA, MU, NU = 7.87e-6, 0.178, 1e-8, 2e-9
FIXTURE = (.25, pr.INTERVALS, .125, .0625, 0., .01)
PAIRS = np.array(list(combinations_with_replacement(range(4), 2))).T


def scaled_tract(target, M, distance=20):
    scale = target / M
    mu = MU * scale
    return DELTA, mask_law(distance, distance, U * scale), mu, mu, mu, NU * scale


def two_locus(M, s, k, r, alpha, beta, nu):
    """Exact state space. Contract the conditional mismatches *directly* with
    the signed weights d/x; do not infer tiny C by subtracting two large rates.
    """
    Q, rho, _ = pr.pair_system(M, s, k, r, alpha, beta)
    n = np.arange(M + 1)
    valid = np.column_stack([n >= 2, (n > 0) & (n < M), n <= M-2])
    g = s*k * (np.array([1., 0.]) - n[:, None]/M)
    i, j = np.array([[0, 0, 1], [0, 1, 1]])
    return solve_pair(M, nu, Q, rho, g[:, i][valid], g[:, j][valid])


def solve_pair(M, nu, Q, rho, gi, gj):
    """Return H*, M times systematic and quadratic rates, and E[T]/M."""
    lam = (1 - 2*nu)**2
    eye = np.eye(len(Q))
    rhs = np.full(len(Q), 1/M)
    y = solve(eye - lam*Q, rhs)
    t = solve(eye - Q, rhs)
    assert np.max(abs(y - lam*(Q @ y) - rhs)) < 1e-10
    assert np.max(abs(t - Q @ t - rhs)) < 1e-10
    m = rho*y
    H = 2*nu*(1-nu)*M*m.sum()
    linear, square = -(M-1)*np.array([m @ (gi+gj), m @ (gi*gj)])/m.sum()
    assert abs((4*M*nu*(1-nu) + lam*(1 + linear + square))*m.sum() - 1) < 2e-9
    return H, linear, square, rho @ t


class Tract:
    """Autonomous marker transition, retaining the passenger parent's class."""

    def __init__(self, delta, masks, alpha, beta, r, nu):
        assert min(w for _, w in masks) >= 0 and abs(sum(w for _, w in masks)-1) < 1e-13
        assert 0 < alpha < 1 and 0 < beta < 1 and 0 <= r <= 1 and 0 < nu < .5
        # Baseline centre tagged 1, alternative tagged 0. Read the tag and
        # the two child flanks from the actual shared-tract reference rule.
        z = np.array([0, 1, 4, 5])
        C = C_matrix(masks, delta, True)[(z+2)[:, None], z[None, :]]
        tagged = C[:, :, z+2] + C[:, :, z].swapaxes(0, 1)
        # Rows of inherit index the other parent, columns (passenger parent, child).
        self.inherit = tagged.transpose(1, 0, 2).reshape(4, 16)
        self.gain = self.inherit.reshape(4, 4, 4).sum(2)-1
        assert np.max(abs(self.gain + self.gain.T)) < 1e-14
        self.gain = (self.gain-self.gain.T)/2
        marker = np.array([[1-beta, beta], [alpha, 1-alpha]])
        self.mutation = np.kron(marker, marker)
        self.r, self.nu = r, nu

    def law(self, x):
        """Rows are independent populations. A[child, parent] is conditional
        on the child's post-mutation marker. Parents within a class are uniform.
        """
        joint = (x @ self.inherit).reshape(-1, 4, 4) * x[:, :, None]
        if self.r:
            markers = joint.sum(1).reshape(-1, 2, 2)
            prod = (markers.sum(2)[:, :, None] * markers.sum(1)[:, None, :]).reshape(-1, 4)
            joint = (1-self.r)*joint + self.r*joint.sum(2)[:, :, None]*prod[:, None, :]
        joint = joint @ self.mutation
        h = joint.sum(1)
        A = joint.swapaxes(1, 2)/h[:, :, None]
        return h, A, x @ self.gain


def exact_tract(M, params):
    """Reduced stationary chain: four marker counts and an unordered pair."""
    model = Tract(*params)
    counts = np.array(list(pr.compositions(M, 4)))
    h, A, g = model.law(counts/M)
    log_coef = gammaln(M+1) - gammaln(counts+1).sum(1)
    P = np.exp(np.log(h) @ counts.T + log_coef)
    pi = pr.stationary(P)
    rev = P.T*pi[None, :]/pi[:, None]
    assert np.max(abs(rev.sum(1)-1)) < 1e-9
    i, j = PAIRS
    weights = counts[:, i]*(counts[:, j]-(i == j))*(1+(i != j))/(M*(M-1))
    valid = weights > 0
    # Given child classes i,j, sum the two assignments of different parent
    # classes. In the same class exclude an identical parent (coalescence).
    B = A[:, i[:, None], i]*A[:, j[:, None], j]
    B += (i != j)*A[:, i[:, None], j]*A[:, j[:, None], i]
    B *= (1-(i == j)/np.maximum(counts[:, i], 1))[:, None, :]
    states, types = np.nonzero(valid)
    Q = rev[states[:, None], states] * B[states, types[:, None], types]
    rho = (pi[:, None]*weights)[valid]
    return solve_pair(M, model.nu, Q, rho, g[:, i][valid], g[:, j][valid])


def two_limit(s, k, r, alpha, beta, nu):
    """M→infinity at fixed marker rates. nu=0 includes any nu_M→0."""
    m = 1-alpha-beta
    assert m >= 0
    q = brentq(lambda z: beta-(alpha+beta)*z + m*s*z*(1-z), 0., 1., xtol=1e-16)
    b = s*k
    g = (1-r)*m*(1 + b*(1-q))*(1-s*q)
    lam = (1-2*nu)**2
    square = b*b*q*(1-q)/(1-lam*g*g)
    linear = 2*lam*g/(1-lam*g)*square
    return q, linear, square, 1/(1+b*b*q*(1-q)/(1-g)**2)


def tract_limit(params):
    """Symmetric flank spacing. Solve the deterministic p,t equations and
    sum the geometric series on the zero-sum subspace by a Lyapunov solve.
    """
    delta, masks, alpha, beta, r, nu = params
    u = sum(w for mask, w in masks if mask & 4)
    assert np.isclose(u, sum(w for mask, w in masks if mask & 1))
    s, f, m = 2*u*delta, dict(masks).get(7, 0.)/u, 1-alpha-beta

    def residual(pt):
        p, t = pt
        v = p*(1-p)
        drive = s*(v-f*t*t)
        pg = p+drive
        dt = u*(1-f)*(v-t) + s*t*(1-2*p)
        return np.array([beta-(alpha+beta)*p + m*drive,
                         beta*(1-beta) + m*(alpha-beta)*pg + m*m*r*pg*(1-pg)
                         - ((alpha+beta)*(1+m)+m*m*r)*t + m*m*(1-r)*dt])/u

    p, t = root(residual, [.99, .005], tol=1e-12).x
    assert max(abs(residual((p, t)))) < 1e-11
    x = np.array([1-p-t, t, t, p-t])
    assert min(x) > 0
    h, A, g = Tract(*params).law(x[None, :])
    assert max(abs(h[0]-x)) < 1e-12
    R, d = A[0]-x, g[0]*x
    I, W, lam = np.eye(4), np.diag(1/x), (1-2*nu)**2
    shift = solve(I-R.T, d)
    V = solve_discrete_lyapunov(np.sqrt(lam)*R, W)
    square = d @ V @ d
    linear = 2*shift @ (W @ solve(I-lam*R.T, d) - V @ d)
    return p, linear, square, 1/(1 + shift @ W @ shift)


def paths(M, params, reps, burn, blocks, seed):
    """Independent marker paths; integrate out passenger sampling AND mutation.

    Burn and collection lengths count blocks of M generations. Alternate all-W
    and all-S starts. Accumulate raw numerators before taking ratios. K is the
    conditional mismatch divided by 2 nu (1-nu) M; no 1/nu subtraction.
    """
    rng = np.random.default_rng(seed)
    model = Tract(*params)
    assert reps % 2 == 0 and blocks % 2 == 0
    nu = model.nu
    lam = (1-2*nu)**2
    counts = np.zeros((reps, 4), dtype=int)
    counts[::2, 0] = counts[1::2, 3] = M
    K = np.full((reps, 4, 4), 1/(4*M*nu*(1-nu)+lam))
    idx = np.arange(4)
    sums = np.zeros((2, 3, reps))
    for step in range(-burn*M, blocks*M):
        x = counts/M
        h, A, gain = model.law(x)
        # Exclude copying the identical individual. A missing class has no
        # incoming weight; a singleton has zero same-class distinct mass.
        K[:, idx, idx] *= 1-1/np.maximum(counts, 1)
        if step >= 0:
            d = gain*x
            half = int(step >= blocks*M//2)
            Kx = (K @ x[:, :, None])[:, :, 0]
            Kd = (K @ d[:, :, None])[:, :, 0]
            sums[half, 0] += (M/(M-1))*(x*Kx).sum(1)
            sums[half, 1] -= 2*M*(d*Kx).sum(1)
            sums[half, 2] -= M*(d*Kd).sum(1)
        K = 1/M + lam*(A @ K @ A.swapaxes(1, 2))
        counts = rng.multinomial(M, h)
    sums *= 2/(blocks*M)

    def estimate(rows):
        y, l, b = rows
        values = np.array([y*2*nu*(1-nu)*M, l/y.mean(), b/y.mean(), (l+b)/y.mean()])
        means = values.mean(1)
        values[1:] -= means[1:, None]*(y/y.mean())
        return means, values.std(1, ddof=1)/np.sqrt(len(y))

    rows = sums.mean(0)
    est, se = estimate(rows)
    first, second = [estimate(z)[0][-1] for z in sums]
    weak, strong = [estimate(rows[:, i::2])[0][-1] for i in (0, 1)]
    return est, se, first-second, weak-strong


# target M (0 means fixture), distance, simulation M, burn/M, collection/M
PATH_CASES = [
    (0, 0, 4, 20, 300), (0, 0, 16, 20, 150), (0, 0, 64, 20, 100),
    (0, 0, 256, 20, 80), (0, 0, 512, 20, 60),
    (200_000, 20, 64, 2000, 1600),
    (1_000_000, 20, 128, 350, 800),
    (2_000_000, 20, 64, 140, 500), (2_000_000, 20, 128, 140, 500),
    (2_000_000, 20, 256, 140, 500), (2_000_000, 1, 128, 140, 500),
    (4_000_000, 20, 256, 70, 250),
    (10_000_000, 20, 256, 60, 180), (10_000_000, 20, 512, 60, 180),
]


def path_case(case):
    target, distance, M, burn, blocks = case
    params = scaled_tract(target, M, distance) if target else FIXTURE
    est, se, split, starts = paths(M, params, 512, burn, blocks, [913, target, distance, M])
    return (target, distance, M, *est, *se, split, starts)


def check_tilt(M, s, k, r, alpha, beta, nu):
    """Recover U_i and V_i from the pair solver and check the *forward*
    cross-moment equation, including the sign at zero coupling.
    """
    from scipy.stats import binom

    Q, rho, _ = pr.pair_system(M, s, k, r, alpha, beta)
    lam, b = (1-2*nu)**2, s*k
    H = solve(np.eye(len(Q))-lam*Q, np.full(len(Q), 2*nu*(1-nu)))
    n = np.arange(1, M)
    q = n/M
    v = q*(1-q)
    score = np.array([1., 0.])-q[:, None]
    i, j = np.array([[0, 0, 1], [0, 1, 1]])
    mass = np.zeros((M-1, 3))
    valid = np.column_stack([n >= 2, n > 0, n <= M-2])
    mass[valid] = -(M-1)/(2*M)*(rho*H)[1:-1]
    Uq = (mass*(score[:, i]+score[:, j])).sum(1)
    Vq = (mass*score[:, i]*score[:, j]).sum(1)
    y = q+s*v
    h = beta + (1-alpha-beta)*y
    ell = (1-r)*(1-alpha-beta)*(1+b*(1-q))*(1-s*q)
    gap = ell*v/(h*(1-h))
    P = binom.pmf(n[None, :], M, h[:, None])
    tilt = P*v[None, :]
    K = (lam*(1-2/M)*gap/v)[:, None]*tilt
    F = (2*lam*Vq*(gap/v)**2) @ (tilt*(q[None, :] - ((1+(M-2)*h)/M)[:, None]))
    np.testing.assert_allclose(Uq, (Uq+2*b*Vq) @ K + F, atol=1e-15)
    f = solve(np.eye(M-1)-K, np.ones(M-1))
    assert max(np.diff(f)) < 0 and max(s*q*f) <= 1
    assert F @ f < 0 and (k != 0 or Uq.sum() < 0)


def test():
    for M in (2, 3, 4):
        for delta, masks, a, b, r, nu in [FIXTURE, (.17, mask_law(3, 7, .25), .05, .13, 0, .02)]:
            H, L, B, _ = exact_tract(M, (delta, masks, a, b, r, nu))
            ref, _, _, lin, quad = pr.tract(M, delta, True, a, b, nu, masks)
            np.testing.assert_allclose([H, L, B], [ref, -M*lin/ref, M*quad/ref], atol=1e-12, rtol=0)
    for M in (3, 8, 32):
        for k in (0., .001, .5, 1.):
            check_tilt(M, .9, k, .05, .2, .1, .01)
    _, L, B, _ = two_locus(4, .9, .001, 0., .2, .1, .01)
    assert L+B < 0
    for H, L, B, T in (two_locus(12, .25, 0., .125, .125, .0625, .01),
                       exact_tract(6, (0., pr.INTERVALS, .125, .0625, .2, .01))):
        assert H > 0 and abs(L)+abs(B) < 1e-13 and abs(T-1) < 1e-12
    est, se, _, _ = paths(4, FIXTURE, 256, 20, 100, 12)
    H, L, B, _ = exact_tract(4, FIXTURE)
    assert np.all(abs(est-[H, L, B, L+B]) < 6*se)
    print('Passed full-chain flux, tilted cross moment, sign, neutral and path checks')


def table(name, rows):
    print(name)
    for row in rows:
        print(' '.join('%.10g' % x for x in row), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paths', action='store_true')
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    test()
    table('two fixture M H ML MB T/M',
          ((M, *two_locus(M, .25, 1., 0., .125, .0625, .01))
           for M in (4, 8, 32, 128, 256, 512)))
    table('three fixture M H ML MB T/M', ((M, *exact_tract(M, FIXTURE)) for M in (4, 8, 12)))
    table('three matched 200000, 20 bp: M H ML MB T/M',
          ((M, *exact_tract(M, scaled_tract(200_000, M))) for M in (4, 8, 12)))
    table('limits: loci distance (0=fixture) q ML MB T/M', [
        (2, 0, *two_limit(.25, 1., 0., .125, .0625, .01)), (3, 0, *tract_limit(FIXTURE)),
        *((2, d, *two_limit(2*U*DELTA, Kval(d), MU, MU, MU, NU)) for d in (1, 20)),
        *((3, d, *tract_limit(scaled_tract(1, 1, d))) for d in (1, 20)),
    ])
    print('two matched target k M H ML MB T/M')
    for target in (200_000, 1_000_000, 2_000_000, 4_000_000, 10_000_000):
        for k in (Kval(20), 1.):
            for M in (64, 128, 256, 512):
                scale = target/M
                if U*scale > 1:
                    continue
                mu = MU*scale
                row = two_locus(M, 2*DELTA*U*scale, k, mu, mu, mu, NU*scale)
                print(target, k, M, *('%.10g' % x for x in row))
    if args.paths:
        with ProcessPoolExecutor(args.jobs) as pool:
            table('paths target distance M H ML MB MC seH seML seMB seMC first-last W-S',
                  pool.map(path_case, PATH_CASES))


if __name__ == '__main__':
    main()
