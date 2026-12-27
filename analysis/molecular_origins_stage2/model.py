#!/usr/bin/env python3
"""Four-nucleotide finite-population model for Stage 2.

Model
-----
A haploid Wright-Fisher diffusion of M gene copies at a focal site with four
nucleotides A,T (W class) and G,C (S class). Mutation is symmetric to each of
the three other bases at rate mu/3 per copy per generation (class flip rate
a=2*mu/3; within-class identity flip rate nu=mu/3). Copying/transmission bias
favours the S class at every W/S site through an effective genic selection
coefficient s_eff=2*u*delta*F, where F is 1 for the direct-bias model and the
corrected Stage 1 event-weighted tract-saturation factor F(pi_ch) for the
tract-saturating model. The neutral model has s_eff=0.

Stationary class diffusion for p=x_G+x_C has density
    f(p) proportional to p^(alpha-1)(1-p)^(alpha-1) exp(gamma p),
    alpha=4*M*mu/3=2*M*a, gamma=2*M*s_eff.

The GC-conserving diversity Q=pi_co=2*E[x_A x_T+x_G x_C] obeys the exact
stationary moment balance
    Q*(1/M + 8*mu/3) = 2*mu/3 + 4*s_eff*Delta,
    Delta=E[(1-p)*q_S - p*q_W], q_W=x_A x_T, q_S=x_G x_C,
derived from the full four-allele diffusion generator.

For this symmetric four-allele mutation + genic class-selection diffusion, the
stationary density on the simplex is exactly proportional to
    exp(2*M*s_eff*p) * (x_A*x_T*x_G*x_C)^(beta-1),  beta=2*M*mu/3.
Integrating out within-class proportions gives the class density
p^(alpha-1)(1-p)^(alpha-1)exp(gamma p) with alpha=2*beta=4*M*mu/3 and
gamma=2*M*s_eff. Conditional on p, the within-class proportions are independent
Beta(beta,beta), with k=E[u(1-u)]=beta/[2*(2*beta+1)]. This exact conditional
law gives
    Q = 2*k*(1 - E[H]),       H=2p(1-p),
and
    Delta = -(k/2)*E[H*(1-2p)],
equivalently Q=[2*mu/3 - 2*s_eff*k*E[H*(1-2p)]]/(1/M+8*mu/3).
At s_eff=0 this is exactly the symmetric four-allele neutral expectation
2*M*mu/(3+8*M*mu), and pi_ch=4*M*mu/(3+8*M*mu), total=6*M*mu/(3+8*M*mu).

Exact bounds on the identity-class association term are
    Delta_min = -E[p*(1-p)^2]/4, Delta_max = E[(1-p)*p^2]/4,
which convert to rigorous algebraic bounds on Q for any identity-class
association under the four-state diffusion.
"""
from __future__ import annotations
import math
import mpmath as mp
import numpy as np
from scipy.special import ive

MU = 4.608702686559481e-9       # Birds/Fish geometric mean, Stage 1 neutral calibration
U = 7.87e-6                     # human conversion coverage proxy
DELTA = 0.178                   # human GC bias proxy
S0 = 2.0 * U * DELTA            # genic gBGC selection coefficient = 2*u*delta
NE_OVER_NC = 0.1                # proportional population-size mapping; imposes no shallow slope
TRACT_FREQ = np.array([0.99475, 0.00525])
TRACT_LEN = np.array([16.9, 724.7])
ELASTICITY_H = 1e-3             # log-Nc step for converged five-point derivative


def _e_abs_poisson(lam):
    lam = np.asarray(lam, float)
    return lam * (ive(0, lam) + ive(1, lam))


def saturation_factor(rho):
    """Corrected Stage 1 event-frequency tract saturation factor F(rho).

    A random event selects component i with frequency f_i and carries
    m~Poisson(rho*len_i) W/S mismatches; E[m]=rho*sum_i f_i len_i.  The
    Bessel factor is E|D_lambda|=lambda exp(-lambda)(I0(lambda)+I1(lambda))
    = lambda*(ive0(lambda)+ive1(lambda)); coverage
    weights are NOT applied here (they belong only to spatial reach kernels).
    """
    rho = float(rho)
    if rho <= 0.0:
        return 1.0
    lam = rho * TRACT_LEN
    num = float(np.sum(TRACT_FREQ * _e_abs_poisson(lam)))
    den = float(np.sum(TRACT_FREQ * lam))
    return num / den if den > 0.0 else 1.0


def class_heterozygosity(M, s_eff):
    """Exact stationary E[H]=E[2p(1-p)] for the W/S class diffusion."""
    alpha = 4.0 * M * MU / 3.0
    gamma = 2.0 * M * s_eff
    if gamma == 0.0:
        return alpha / (2.0 * alpha + 1.0)
    with mp.workdps(50):
        a = mp.mpf(alpha); g = mp.mpf(gamma)
        return float(a / (2 * a + 1) * mp.hyp1f1(a + 1, 2 * a + 2, g) / mp.hyp1f1(a, 2 * a, g))


def class_moments(M, s_eff):
    """Exact stationary p moments and derived class/identity expectations.

    Returns dict with E[p], E[p^2], E[p^3], H=E[2p(1-p)], H1=E[H(1-2p)].
    """
    alpha = 4.0 * M * MU / 3.0
    gamma = 2.0 * M * s_eff
    with mp.workdps(50):
        a = mp.mpf(alpha)
        if gamma == 0.0:
            vals = [mp.rf(a, j) / mp.rf(2 * a, j) for j in (1, 2, 3)]
        else:
            g = mp.mpf(gamma)
            base = mp.hyp1f1(a, 2 * a, g)
            vals = [mp.rf(a, j) / mp.rf(2 * a, j) * mp.hyp1f1(a + j, 2 * a + j, g) / base
                    for j in (1, 2, 3)]
        m1, m2, m3 = vals
        # Keep cancellation-prone combinations in high precision before float conversion.
        H = 2 * (m1 - m2)
        H1 = 2 * m1 - 6 * m2 + 4 * m3
        pA2 = m1 - 2 * m2 + m3
        Ap2 = m2 - m3
        return dict(Ep=float(m1), Ep2=float(m2), Ep3=float(m3),
                    pA2=float(pA2), Ap2=float(Ap2), H=float(H), H1=float(H1))


def identity_k(M):
    beta = 2.0 * M * MU / 3.0
    return beta / (2.0 * (2.0 * beta + 1.0))


def solve_saturating(M):
    """Solve H = class_H(M, S0*F(H)) self-consistently."""
    H = class_heterozygosity(M, S0)
    F = saturation_factor(H)
    for _ in range(120):
        F_new = saturation_factor(H)
        H_new = class_heterozygosity(M, S0 * F_new)
        if abs(H_new - H) <= 2e-15 * max(abs(H), 1e-300) and abs(F_new - F) <= 2e-15:
            return float(H_new), float(F_new), _
        H, F = H_new, F_new
    raise RuntimeError("saturation fixed point did not converge")


def predict_scenario(kind, Nc):
    """Evaluate one scenario at arbitrary census Nc.

    Mapping is proportional: Ne=0.1*Nc, M=2*Ne=0.2*Nc.  This mapping cannot
    impose a shallow total-diversity slope by construction.
    """
    if kind not in ("neutral", "direct", "saturating"):
        raise KeyError(kind)
    Nc = float(Nc)
    Ne = NE_OVER_NC * Nc
    M = 2.0 * Ne
    if kind == "neutral":
        s_eff = 0.0; F = 1.0
    elif kind == "direct":
        s_eff = S0; F = 1.0
    else:
        H_fixed, F, _ = solve_saturating(M)
        s_eff = S0 * F
    cm = class_moments(M, s_eff)
    H = cm["H"]
    if kind == "saturating":
        # use the converged fixed-point H; moments agree to high precision
        H = H_fixed
    k = identity_k(M)
    den = 1.0 / M + 8.0 * MU / 3.0
    Q = (2.0 * MU / 3.0 - 2.0 * s_eff * k * cm["H1"]) / den
    # Exact algebraic bounds for arbitrary identity-class association.
    pA2 = cm["pA2"]
    Ap2 = cm["Ap2"]
    dmin = -pA2 / 4.0
    dmax = Ap2 / 4.0
    Q_lower = max(0.0, (2.0 * MU / 3.0 + 4.0 * s_eff * dmin) / den)
    Q_upper = min(1.0, (2.0 * MU / 3.0 + 4.0 * s_eff * dmax) / den)
    delta_closure = -(k / 2.0) * cm["H1"]
    Q_neutral = 2.0 * M * MU / (3.0 + 8.0 * M * MU)
    total = H + Q
    return dict(
        scenario=kind, Nc=Nc, Ne=Ne, M=M,
        pi_ch=float(H), pi_co=float(Q), pi_total=float(total),
        F_saturation=float(F), s_eff=float(s_eff),
        delta_closure=float(delta_closure),
        pi_co_neutral_same_M=float(Q_neutral),
        pi_co_over_neutral_same_M=float(Q / Q_neutral) if Q_neutral > 0 else np.nan,
        pi_co_association_lower=float(Q_lower), pi_co_association_upper=float(Q_upper),
        share_ch=float(H / total), share_co=float(Q / total),
        k_identity=float(k),
    )


def local_elasticities(kind, Nc, h=ELASTICITY_H):
    """Converged five-point central log-Nc derivatives on the continuous model."""
    fields = ("pi_ch", "pi_co", "pi_total")
    vals = {f: [] for f in fields}
    for off in (-2, -1, 1, 2):
        r = predict_scenario(kind, float(Nc) * math.exp(off * h))
        for f in fields:
            vals[f].append(math.log(r[f]))
    out = {}
    for f in fields:
        ym2, ym1, yp1, yp2 = vals[f]
        out["beta_" + f] = (ym2 - 8.0 * ym1 + 8.0 * yp1 - yp2) / (12.0 * h)
    return out


def interval_diagnostics(pi_ch, pi_co, beta_ch, beta_co):
    """Admissible beta_co interval and departures for beta_total in [0, 0.1]."""
    total = pi_ch + pi_co
    f_ch = pi_ch / total
    f_co = pi_co / total
    if f_co <= 0:
        return dict(
            share_ch=f_ch, share_co=f_co,
            admissible_beta_co_lower=np.nan, admissible_beta_co_upper=np.nan,
            beta_co_minus_lower=np.nan, beta_co_minus_upper=np.nan,
            beta_co_distance_outside=np.nan, beta_co_side="undefined",
            admissible_beta_co_contains_model=False,
            beta_total_in_diagnostic_range=False,
        )
    lower = (0.0 - f_ch * beta_ch) / f_co
    upper = (0.1 - f_ch * beta_ch) / f_co
    below = beta_co < lower
    above = beta_co > upper
    if below:
        side = "below"; dist = lower - beta_co
    elif above:
        side = "above"; dist = beta_co - upper
    else:
        side = "inside"; dist = 0.0
    beta_total = f_ch * beta_ch + f_co * beta_co
    return dict(
        share_ch=f_ch, share_co=f_co,
        admissible_beta_co_lower=float(lower), admissible_beta_co_upper=float(upper),
        beta_co_minus_lower=float(beta_co - lower),
        beta_co_minus_upper=float(beta_co - upper),
        beta_co_distance_outside=float(dist), beta_co_side=side,
        admissible_beta_co_contains_model=bool(not below and not above),
        beta_total_in_diagnostic_range=bool(-1e-12 <= beta_total <= 0.1 + 1e-12),
    )
