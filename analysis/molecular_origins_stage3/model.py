#!/usr/bin/env python3
"""Stage 3 minimal linked two-locus extension of the Stage 2 model.

The focal GC-conserving identity factor is a neutral two-state marker (mutation
rate nu=mu/3) linked to one neighboring W/S polymorphism (class mutation rate
a=2*mu/3, genic copying bias s_eff from Stage 2).  Physical recombination and
neighbor-only conversion tracts uncouple the two sites according to separation
d using the corrected Stage 1 event-weighted tract mixture.

Tract coverage kernel (covered-base weights w_i=f_i*m_i/sum f*m):
    K(d)=sum_i w_i exp(-q_i d), q_i=-log(1-1/m_i).
Physical recombination: r_phys(d)=min(1/2, 1-(1-r_bp)^d).
Effective uncoupling: r_eff(d)=min(1/2, 1-(1-r_phys(d))*(1-u*(1-K(d)))).
Background-selection closure for a neutral marker linked to one selected
background locus (s_eff >> a) gives M_eff=B*M:
    B = exp[-a/(s_eff+r_eff)].
The conditional identity factor is Q_id = B*beta/(2*B*beta+1), beta=2*M*mu/3,
and pi_co=(1-pi_ch)*Q_id.  At B=1 this exactly recovers the Stage 2 unlinked
conditional-Dirichlet model; at s_eff=0 B=1 (neutral recovery); at r_eff->1/2
or no linkage B->1.  Stage 2 association bounds are NOT reused for linked Q.
The exact focal identity moment balance is
    Q_id*(1/M+4*nu)=2*nu+2*s_eff*C_link,
with C_link=E[(1-2q)D]; the implied covariance is recorded for every linked row.
"""
from __future__ import annotations
import math
import importlib.util
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

STAGE2 = Path(__file__).resolve().parents[1] / "molecular_origins_stage2"
_spec = importlib.util.spec_from_file_location("stage2_model", STAGE2 / "model.py")
stage2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(stage2)

MU = stage2.MU
U = stage2.U
DELTA = stage2.DELTA
S0 = stage2.S0
NE_OVER_NC = stage2.NE_OVER_NC
A_CLASS = 2.0 * MU / 3.0
NU_IDENTITY = MU / 3.0
FREQ = np.array([0.99475, 0.00525])
LENS = np.array([16.9, 724.7])
W_COV = FREQ * LENS / np.sum(FREQ * LENS)
Q_KERNEL = -np.log1p(-1.0 / LENS)
R_BP_DEFAULT = 1e-8
D_DEFAULT = 1.0
ELASTICITY_H = 1e-3
TARGET_LEVEL = 0.01643
TARGET_BETA = (0.0, 0.1)


def tract_kernel(d):
    d = float(d)
    if d < 0:
        raise ValueError("separation must be nonnegative")
    return float(np.sum(W_COV * np.exp(-d * Q_KERNEL)))


def r_physical(d, r_bp=R_BP_DEFAULT):
    d = float(d)
    if d <= 0 or r_bp <= 0:
        return 0.0
    # cap at free recombination 1/2
    val = 1.0 - math.exp(d * math.log1p(-float(r_bp)))
    return min(0.5, max(0.0, val))


def r_effective(d, r_bp=R_BP_DEFAULT, u=U):
    kd = tract_kernel(d)
    rp = r_physical(d, r_bp)
    return min(0.5, 1.0 - (1.0 - rp) * (1.0 - float(u) * (1.0 - kd)))


def bgs_factor(s_eff, r_eff, a_class=A_CLASS, mode="exp"):
    if s_eff <= 0.0:
        return 1.0
    x = float(a_class) / (float(s_eff) + float(r_eff))
    if mode == "exp":
        return math.exp(-x)
    if mode == "rational":
        return 1.0 / (1.0 + x)
    raise KeyError(mode)


def linked_from_base(base, d=D_DEFAULT, r_bp=R_BP_DEFAULT, b_mode="exp", s_scale=1.0, B_override=None):
    """Construct linked quantities from a Stage2 base prediction dict."""
    H = float(base["pi_ch"])
    M = float(base["M"])
    beta = 2.0 * M * MU / 3.0
    Q_unlinked = (1.0 - H) * beta / (2.0 * beta + 1.0)
    kd = tract_kernel(d)
    rp = r_physical(d, r_bp)
    re = r_effective(d, r_bp)
    s_eff = float(base["s_eff"]) * float(s_scale)
    if B_override is None:
        B = bgs_factor(s_eff, re, mode=b_mode)
    else:
        B = float(B_override)
    z = B * beta
    qid = z / (2.0 * z + 1.0)
    Q_linked = (1.0 - H) * qid
    # Implied covariance in exact focal-identity balance
    if s_eff > 0:
        C_link = (qid * (1.0 / M + 4.0 * NU_IDENTITY) - 2.0 * NU_IDENTITY) / (2.0 * s_eff)
    else:
        C_link = np.nan
    return dict(
        pi_ch=H, pi_co=Q_linked, pi_total=H + Q_linked,
        pi_co_unlinked=Q_unlinked, pi_total_unlinked=H + Q_unlinked,
        beta_param=beta, B_link=B, K_d=kd, r_phys=rp, r_eff=re,
        s_eff=s_eff, F_saturation=float(base["F_saturation"]),
        identity_covariance_C=C_link,
        suppression_pi_co=1.0 - Q_linked / Q_unlinked if Q_unlinked > 0 else 0.0,
        suppression_total=1.0 - (H + Q_linked) / (H + Q_unlinked) if (H + Q_unlinked) > 0 else 0.0,
    )


def predict_scenario(scenario, Nc, d=D_DEFAULT, r_bp=R_BP_DEFAULT, b_mode="exp", s_scale=1.0):
    """Predict neutral/unlinked_direct/unlinked_saturating/linked_direct/linked_saturating."""
    mapping = {
        "neutral": ("neutral", False),
        "unlinked_direct": ("direct", False),
        "unlinked_saturating": ("saturating", False),
        "linked_direct": ("direct", True),
        "linked_saturating": ("saturating", True),
    }
    if scenario not in mapping:
        raise KeyError(scenario)
    base_name, linked = mapping[scenario]
    base = stage2.predict_scenario(base_name, Nc)
    H = float(base["pi_ch"]); M = float(base["M"]); beta = 2.0 * M * MU / 3.0
    if not linked:
        Q = float(base["pi_co"])
        out = dict(
            scenario=scenario, linkage="off", bias_mode=base_name,
            Nc=float(Nc), Ne=float(base["Ne"]), M=M,
            pi_ch=H, pi_co=Q, pi_total=H + Q,
            pi_co_unlinked=Q, pi_total_unlinked=H + Q,
            beta_param=beta, B_link=1.0,
            K_d=np.nan, r_phys=np.nan, r_eff=np.nan,
            s_eff=float(base["s_eff"]), F_saturation=float(base["F_saturation"]),
            identity_covariance_C=np.nan,
            suppression_pi_co=0.0, suppression_total=0.0,
        )
    else:
        out = dict(scenario=scenario, linkage="on", bias_mode=base_name,
                   Nc=float(Nc), Ne=float(base["Ne"]), M=M)
        out.update(linked_from_base(base, d=d, r_bp=r_bp, b_mode=b_mode, s_scale=s_scale))
    return out


def local_elasticities(scenario, Nc, d=D_DEFAULT, r_bp=R_BP_DEFAULT, b_mode="exp", s_scale=1.0, h=ELASTICITY_H):
    if scenario in ("neutral", "unlinked_direct", "unlinked_saturating"):
        base = scenario.replace("unlinked_", "")
        el = stage2.local_elasticities(base, Nc)
        return {"beta_pi_ch": el["beta_pi_ch"], "beta_pi_co": el["beta_pi_co"], "beta_pi_total": el["beta_pi_total"]}
    fields = ("pi_ch", "pi_co", "pi_total")
    vals = {f: [] for f in fields}
    for off in (-2, -1, 1, 2):
        r = predict_scenario(scenario, float(Nc) * math.exp(off * h), d=d, r_bp=r_bp, b_mode=b_mode, s_scale=s_scale)
        for f in fields:
            vals[f].append(math.log(r[f]))
    out = {}
    for f in fields:
        ym2, ym1, yp1, yp2 = vals[f]
        out["beta_" + f] = (ym2 - 8.0 * ym1 + 8.0 * yp1 - yp2) / (12.0 * h)
    return out


def beta_total_constant_B_from_cache(H, beta, bch, B):
    """Analytic local total elasticity for fixed B from cached Stage2 H,beta,bch."""
    Q = (1.0 - H) * (B * beta) / (2.0 * B * beta + 1.0)
    T = H + Q
    bco = 1.0 / (1.0 + 2.0 * B * beta) - (H / (1.0 - H)) * bch
    return (H / T) * bch + (Q / T) * bco, Q, T


def beta_total_constant_B(scenario, Nc, B):
    base_name = scenario.replace("unlinked_", "").replace("linked_", "")
    base = stage2.predict_scenario(base_name, Nc)
    H = float(base["pi_ch"]); M = float(base["M"]); beta = 2.0 * M * MU / 3.0
    el = stage2.local_elasticities(base_name, Nc)
    bt, Q, T = beta_total_constant_B_from_cache(H, beta, el["beta_pi_ch"], B)
    return bt, H, Q, T, el["beta_pi_ch"]


def required_B_for_level(H, beta, Q_unlinked, target=TARGET_LEVEL):
    """Maximum B (<=1) allowing total <= target; nan if H>target or Q_u<=allow."""
    if H > target:
        return np.nan
    q_req = target - H
    q_u = Q_unlinked
    if q_u <= q_req + 1e-18:
        return 1.0
    r = q_req / (1.0 - H)
    if r >= 0.5:
        return np.nan
    z_req = r / (1.0 - 2.0 * r)
    return float(min(1.0, z_req / beta)) if beta > 0 else np.nan


def required_B_for_simultaneous(scenario, Nc, target=TARGET_LEVEL, beta_lo=0.0, beta_hi=0.1):
    """Largest constant B at this Nc satisfying level<=target and beta_total in [lo,hi]."""
    base_name = scenario.replace("unlinked_", "").replace("linked_", "")
    base = stage2.predict_scenario(base_name, Nc)
    H = float(base["pi_ch"]); M = float(base["M"]); beta = 2.0 * M * MU / 3.0
    Q_u = float(base["pi_co"])
    bch = stage2.local_elasticities(base_name, Nc)["beta_pi_ch"]
    B_level = required_B_for_level(H, beta, Q_u, target)
    if np.isnan(B_level):
        return np.nan
    grid = np.unique(np.concatenate(([0.0], np.logspace(-14, 0, 600), [B_level])))
    ok_max = None
    for B in grid:
        bt, Q, T = beta_total_constant_B_from_cache(H, beta, bch, B)
        if T <= target + 1e-15 and beta_lo - 1e-12 <= bt <= beta_hi + 1e-12:
            ok_max = max(B, ok_max) if ok_max is not None else B
    if ok_max is None:
        return np.nan
    return float(min(ok_max, B_level))
