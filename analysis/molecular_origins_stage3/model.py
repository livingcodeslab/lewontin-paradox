#!/usr/bin/env python3
"""Stage 3 joint eight-haplotype model and conservative linkage uncertainty envelope.

Model
-----
Eight haplotypes (b,y): focal base b in {A,T,G,C} and one neighboring W/S
polymorphism y in {W,S}.  Mutation is symmetric four-base Jukes-Cantor at the
focal site (each other base mu/3; class flip a=2mu/3, within-class nu=mu/3) and
symmetric class flip a=2mu/3 at the neighbor.  Copying/transmission drift is the
additive class-only genic term
    b_h = s_eff * p_h * [(I_c(b)-p) + (I_y(y)-y)]
with s_eff=2*u*delta*F(pi_ch) evaluated once (no direct within-class
preference; F enters only s_eff).  Recombination/shared-tract uncoupling uses
the corrected event-weighted tract mixture:
    K(d)=sum_i w_i exp(-q_i d), w_i=f_i m_i/sum f m, q_i=-log(1-1/m_i)
    r_phys(d)=min(1/2,1-(1-r_bp)^d)
    r_eff(d)=min(1/2,1-(1-r_phys)(1-u(1-K(d)))).
The joint diffusion generator is specified in exact_model.py and report §2.
For any focal-only observable f(x) it decomposes exactly as
    L_full f(x) = L_Stage2^(s_eff,mu) f(x) + s_eff * sum_b d_b ∂f/∂x_b,
where d_b=p_{b,S}-x_b y is the focal-base/neighbor covariance (see checks.py,
which verifies this identity symbolically and against exact 8-haplotype joint
stationary distributions).  No scalar exact-covariance balance is asserted.

Exact finite-M linked chains are computed where feasible (M=4,5) and the
exact infinite-population deterministic product fixed point is solved
separately.  No multiplicative uncertainty envelope is used: pointwise
envelopes do not bound elasticity and are not an adequate basis for a
simultaneous level/elasticity conclusion.  Across intermediate finite
populations the linked diffusion is not solved in closed form here; the
conclusion is explicitly limited to the exact accessible regimes and the
diagnostic suppression requirements computed from the matched Stage 2 model.
"""
from __future__ import annotations
import math, importlib.util
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq

STAGE2 = Path(__file__).resolve().parents[1] / "molecular_origins_stage2"
_spec = importlib.util.spec_from_file_location("stage2_model", STAGE2 / "model.py")
stage2 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(stage2)

MU = stage2.MU; U = stage2.U; DELTA = stage2.DELTA; S0 = stage2.S0
NE_OVER_NC = stage2.NE_OVER_NC; A_CLASS = 2.0 * MU / 3.0; NU_IDENTITY = MU / 3.0
FREQ = np.array([0.99475, 0.00525]); LENS = np.array([16.9, 724.7])
W_COV = FREQ * LENS / np.sum(FREQ * LENS); Q_KERNEL = -np.log1p(-1.0 / LENS)
R_BP_DEFAULT = 1e-8; D_DEFAULT = 1.0; ELASTICITY_H = 1e-3
TARGET_LEVEL = 0.01643; TARGET_BETA = (0.0, 0.1)


def tract_kernel(d):
    d = float(d)
    if d < 0: raise ValueError("d must be nonnegative")
    return float(np.sum(W_COV * np.exp(-d * Q_KERNEL)))


def r_physical(d, r_bp=R_BP_DEFAULT):
    if float(d) <= 0 or float(r_bp) <= 0: return 0.0
    return min(0.5, max(0.0, 1.0 - math.exp(float(d) * math.log1p(-float(r_bp)))))


def r_effective(d, r_bp=R_BP_DEFAULT, u=U):
    kd = tract_kernel(d); rp = r_physical(d, r_bp)
    return min(0.5, 1.0 - (1.0 - rp) * (1.0 - float(u) * (1.0 - kd)))


def _s_eff_saturating_scaled(M, s_scale):
    """Stage2 event-saturated s_eff with optional scale, fixed point in H."""
    H = float(stage2.class_heterozygosity(M, S0 * float(s_scale)))
    F = float(stage2.saturation_factor(H))
    for _ in range(120):
        Fn = float(stage2.saturation_factor(H))
        Hn = float(stage2.class_heterozygosity(M, S0 * float(s_scale) * Fn))
        if abs(Hn - H) <= 2e-15 * max(abs(H), 1e-300) and abs(Fn - F) <= 2e-15:
            return float(Hn), float(Fn), S0 * float(s_scale) * float(Fn)
        H, F = Hn, Fn
    raise RuntimeError("scaled saturation fixed point did not converge")


@lru_cache(maxsize=None)
def unlinked_prediction(kind, Nc, s_scale=1.0):
    if kind not in ("neutral", "direct", "saturating"): raise KeyError(kind)
    Nc = float(Nc); s_scale = float(s_scale)
    Ne = NE_OVER_NC * Nc; M = 2.0 * Ne
    if kind == "neutral" or s_scale == 0.0:
        kind_eval = "neutral"; s_eff = 0.0; F = 1.0
    elif kind == "direct":
        kind_eval = "direct"; s_eff = S0 * s_scale; F = 1.0
    else:
        kind_eval = "saturating"
        H, F, s_eff = _s_eff_saturating_scaled(M, s_scale)
    H = float(stage2.class_heterozygosity(M, s_eff))
    beta = 2.0 * M * MU / 3.0
    qid = beta / (2.0 * beta + 1.0)
    Q = (1.0 - H) * qid
    return dict(kind=kind, Nc=Nc, Ne=Ne, M=M, s_eff=float(s_eff),
                F_saturation=float(F), pi_ch=float(H), pi_co=float(Q),
                pi_total=float(H + Q), qid=float(qid), beta_param=float(beta))


def unlinked_elasticities(kind, Nc, s_scale=1.0, h=ELASTICITY_H):
    vals = {f: [] for f in ("pi_ch", "pi_co", "pi_total")}
    for off in (-2, -1, 1, 2):
        p = unlinked_prediction(kind, float(Nc) * math.exp(off * h), float(s_scale))
        for f in vals: vals[f].append(math.log(p[f]))
    return {"beta_" + f: (vals[f][0] - 8*vals[f][1] + 8*vals[f][2] - vals[f][3]) / (12*h)
            for f in vals}


def q_lower_bound(M, s_eff):
    """Rigorous generator-based lower bound on pi_co from coordinatewise drift bound.

    For focal base frequencies x_b, selection drift s_eff*x_b*(F_b-p + E[Y|b]-y)
    is at least -2*s_eff*x_b. Applying the full generator to Q_co and using the
    stationary moment inequality gives the lower bound recorded by the auditor:
        Q_co >= (2*mu/3) / (1/M + 8*mu/3 + 4*s_eff).
    """
    return (2.0 * MU / 3.0) / (1.0 / float(M) + 8.0 * MU / 3.0 + 4.0 * float(s_eff))


def continuous_level_root(kind, s_scale=1.0):
    """Root in log Nc where unlinked Stage2 total diversity equals target."""
    def T(logN):
        return unlinked_prediction(kind, math.exp(logN), s_scale)["pi_total"]
    lo, hi = math.log(1e2), math.log(1e13)
    if T(lo) >= TARGET_LEVEL or T(hi) <= TARGET_LEVEL:
        return float("nan")
    return math.exp(brentq(lambda x: T(x) - TARGET_LEVEL, lo, hi, xtol=1e-12, rtol=1e-12))


def continuous_beta_root(kind, s_scale=1.0, h=1e-5):
    """Root in log Nc where unlinked Stage2 total elasticity crosses 0.1."""
    def beta(logN):
        return unlinked_elasticities(kind, math.exp(logN), s_scale, h=h)["beta_pi_total"]
    lo, hi = math.log(1e2), math.log(1e13)
    if (beta(lo) - 0.1) * (beta(hi) - 0.1) > 0:
        return float("nan")
    return math.exp(brentq(lambda x: beta(x) - 0.1, lo, hi, xtol=1e-10, rtol=1e-10))
