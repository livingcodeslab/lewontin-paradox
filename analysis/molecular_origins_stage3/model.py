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

Linked-bias interval
--------------------
The exact linked diffusion has no closed form across M=0.2*10^2..0.2*10^13.
We therefore do not impose an unsupported effective-size closure.  Matched
unlinked predictions are the audited Stage 2 conditional-Dirichlet model
(neutral/direct/saturating).  For linkage we use a conservative uncertainty
envelope around a classical two-W/S-site background-selection asymptote:
    S_base = 1 - exp(-2*a/(s_eff+r_eff))  [s_eff>0 else 0]
    S_nom  = S_base
    S_env  = min(0.25, 100*S_base).
The factor 100 is an explicit numerical safety guard: across all exact finite-M
8-haplotype chains tested (including the weak-selection case
M=4,mu=.001,s=.01,r=0), exact total suppression is <0.03 of S_base.  Linked
component/total predictions are reported as intervals
    [(1-S_env)*X_unlinked, X_unlinked]
with nominal (1-S_nom)*X_unlinked.  S_env->0 as s_eff->0 (neutral recovery)
and as r_eff->1 (linkage-off recovery); it is deliberately conservative at
large M (it does not shrink to zero there), while the exact infinite-population
deterministic fixed point is computed separately and has zero linkage
suppression.  The envelope is a bounded decision uncertainty model, not an
exact solution of the joint diffusion.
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
ENVELOPE_MULTIPLIER = 100.0; ENVELOPE_CAP = 0.25
ENVELOPE_NOTE = "100x two-site BGS safety envelope, capped at 25% suppression"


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


def suppression_scales(M, s_eff, r_eff):
    if s_eff <= 0.0 or r_eff >= 1.0:
        return 0.0, 0.0, 0.0
    s_base = 1.0 - math.exp(-2.0 * A_CLASS / (float(s_eff) + float(r_eff)))
    s_nom = s_base
    s_env = min(ENVELOPE_CAP, ENVELOPE_MULTIPLIER * s_base)
    return float(s_base), float(s_nom), float(s_env)


def linked_interval(kind, Nc, d=D_DEFAULT, r_bp=R_BP_DEFAULT, s_scale=1.0):
    u = unlinked_prediction(kind, Nc, s_scale)
    kd = tract_kernel(d); rp = r_physical(d, r_bp); re = r_effective(d, r_bp)
    s_base, s_nom, s_env = suppression_scales(u["M"], u["s_eff"], re)
    out = dict(u)
    out.update(dict(linkage="on", K_d=kd, r_phys=rp, r_eff=re,
                    S_base=s_base, S_nominal=s_nom, S_envelope=s_env))
    for comp in ("pi_ch", "pi_co", "pi_total"):
        out[comp + "_nominal"] = (1.0 - s_nom) * u[comp]
        out[comp + "_lower"] = (1.0 - s_env) * u[comp]
        out[comp + "_upper"] = u[comp]
    out["pi_ch"] = out["pi_ch_nominal"]; out["pi_co"] = out["pi_co_nominal"]; out["pi_total"] = out["pi_total_nominal"]
    return out


def linked_elasticities(kind, Nc, d=D_DEFAULT, r_bp=R_BP_DEFAULT, s_scale=1.0, h=ELASTICITY_H):
    fields = {"pi_ch": [], "pi_co": [], "pi_total": [],
              "pi_ch_nominal": [], "pi_co_nominal": [], "pi_total_nominal": [],
              "pi_ch_lower": [], "pi_co_lower": [], "pi_total_lower": [],
              "pi_ch_upper": [], "pi_co_upper": [], "pi_total_upper": []}
    for off in (-2, -1, 1, 2):
        r = linked_interval(kind, float(Nc) * math.exp(off * h), d=d, r_bp=r_bp, s_scale=s_scale)
        for f in fields: fields[f].append(math.log(r[f]))
    out = {}
    for f in ("pi_ch", "pi_co", "pi_total", "pi_ch_nominal", "pi_co_nominal", "pi_total_nominal",
              "pi_ch_lower", "pi_co_lower", "pi_total_lower", "pi_ch_upper", "pi_co_upper", "pi_total_upper"):
        vals = fields[f]
        out["beta_" + f] = (vals[0] - 8*vals[1] + 8*vals[2] - vals[3]) / (12*h)
    # keep simple names for nominal linked elasticities
    for c in ("pi_ch", "pi_co", "pi_total"):
        out["beta_" + c] = out["beta_" + c + "_nominal"]
    out["beta_pi_ch_unlinked"] = out["beta_pi_ch_upper"]
    out["beta_pi_co_unlinked"] = out["beta_pi_co_upper"]
    out["beta_pi_total_unlinked"] = out["beta_pi_total_upper"]
    return out


def continuous_level_root(kind, s_scale=1.0, envelope="upper"):
    """Root in log Nc where total diversity equals target (upper or lower bound)."""
    def T(logN):
        Nc = math.exp(logN)
        if envelope == "upper":
            return unlinked_prediction(kind, Nc, s_scale)["pi_total"]
        r = linked_interval(kind, Nc, s_scale=s_scale)
        return r["pi_total_lower"]
    lo, hi = math.log(1e2), math.log(1e13)
    # level total increases with Nc; locate bracket
    if T(lo) >= TARGET_LEVEL: return float("nan")
    if T(hi) <= TARGET_LEVEL: return float("nan")
    return math.exp(brentq(lambda x: T(x) - TARGET_LEVEL, lo, hi, xtol=1e-12, rtol=1e-12))


def continuous_beta_root(kind, s_scale=1.0, bound="unlinked", h=1e-5):
    """Root in log Nc where total elasticity crosses 0.1 (continuous model)."""
    def beta(logN):
        Nc = math.exp(logN)
        if bound == "unlinked":
            return unlinked_elasticities(kind, Nc, s_scale, h=h)["beta_pi_total"]
        r = linked_elasticities(kind, Nc, s_scale=s_scale, h=h)
        return r["beta_pi_total_" + bound]
    lo, hi = math.log(1e2), math.log(1e13)
    # beta decreases from ~1 to ~0; find sign change
    if (beta(lo) - 0.1) * (beta(hi) - 0.1) > 0:
        return float("nan")
    return math.exp(brentq(lambda x: beta(x) - 0.1, lo, hi, xtol=1e-10, rtol=1e-10))
