#!/usr/bin/env python3
"""Stage 3 explicit linked four-nucleotide/neighbor model and controlled closure.

Joint haplotypes are (b,y), b in {A,T,G,C}, y in {W,S} at a neighboring W/S
polymorphism.  Mutation is symmetric four-base Jukes-Cantor at the focal site
(mu/3 to each other base) and symmetric class mutation a=2*mu/3 at the neighbor.
Copying bias is additive genic selection favouring S at both W/S sites with the
Stage 2 marginal coefficient s_eff=2*u*delta*F(pi_ch) (F evaluated once; no
second saturation factor).  Joint transmission/recombination/uncoupling uses
coverage kernel K(d) from the corrected event-weighted tract mixture:
    r_phys(d)=min(1/2,1-(1-r_bp)^d)
    r_eff(d)=min(1/2,1-(1-r_phys)*(1-u*(1-K(d)))).
A finite-N selection-efficacy closure for linkage is
    g(u)=u^2/(8+u^2),  u=M*s_eff,
    B_N=exp[-(a/(s_eff+r_eff))*g(M*s_eff)]   (s_eff>0; B=1 if s_eff=0),
    M_eff=B_N*M.
The focal four-allele conditional-Dirichlet law is evaluated at M_eff with the
same s_eff: H=pi_ch(M_eff,s_eff), Q_id=beta_eff/(2 beta_eff+1) with
beta_eff=2 M_eff mu/3, pi_co=(1-H)Q_id.  At B_N=1 and s_eff>0 this recovers the
matched Stage 2 unlinked conditional-Dirichlet model exactly; s_eff=0 gives
neutral recovery; B_N->1 as r_eff->1/2 or s_eff->0.  The closure matches the
weak-selection second-order limit (g ~ (M s)^2/8), approaches standard BGS
(g->1) when M s >> 1, satisfies the covariance bound |C|<=Q_id/2 (checked),
and is validated against exact finite-M 8-haplotype Wright-Fisher
chains at matched additive genic selection conventions.  It is a controlled closure,
not an exact solution of the full 8-haplotype diffusion.
"""
from __future__ import annotations
import math
import importlib.util
from functools import lru_cache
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
EFFICACY_C = 8.0


def tract_kernel(d):
    d = float(d)
    if d < 0:
        raise ValueError("separation must be nonnegative")
    return float(np.sum(W_COV * np.exp(-d * Q_KERNEL)))


def r_physical(d, r_bp=R_BP_DEFAULT):
    d = float(d)
    if d <= 0 or r_bp <= 0:
        return 0.0
    val = 1.0 - math.exp(d * math.log1p(-float(r_bp)))
    return min(0.5, max(0.0, val))


def r_effective(d, r_bp=R_BP_DEFAULT, u=U):
    kd = tract_kernel(d)
    rp = r_physical(d, r_bp)
    return min(0.5, 1.0 - (1.0 - rp) * (1.0 - float(u) * (1.0 - kd)))


def finite_n_efficacy(M, s_eff):
    u = float(M) * float(s_eff)
    if u <= 0:
        return 0.0
    return u * u / (EFFICACY_C + u * u)


def linkage_factor(M, s_eff, r_eff, mode="finite_n"):
    if s_eff <= 0.0:
        return 1.0
    if mode == "finite_n":
        g = finite_n_efficacy(M, s_eff)
    elif mode == "bgs":
        g = 1.0
    elif mode == "rational":
        g = finite_n_efficacy(M, s_eff)
        x = A_CLASS / (s_eff + r_eff) * g
        return 1.0 / (1.0 + x)
    else:
        raise KeyError(mode)
    return math.exp(-(A_CLASS / (s_eff + r_eff)) * g)


def focal_at_Meff(M_eff, s_eff):
    H = float(stage2.class_heterozygosity(float(M_eff), float(s_eff)))
    beta = 2.0 * float(M_eff) * MU / 3.0
    qid = beta / (2.0 * beta + 1.0)
    return H, qid, (1.0 - H) * qid


def linked_from_base(base, M_eff, B_link, d=D_DEFAULT, r_bp=R_BP_DEFAULT):
    s_eff = float(base["s_eff"])
    H, qid, Q = focal_at_Meff(M_eff, s_eff)
    H_u = float(base["pi_ch"])
    Q_u = float(base["pi_co"])
    beta_eff = 2.0 * M_eff * MU / 3.0
    # Covariance in conditional-identity balance (actual M, nu=mu/3, s_eff)
    M = float(base["M"])
    if s_eff > 0:
        C = (qid * (1.0 / M + 4.0 * NU_IDENTITY) - 2.0 * NU_IDENTITY) / (2.0 * s_eff)
    else:
        C = 0.0
    return dict(
        pi_ch=H, pi_co=Q, pi_total=H + Q,
        pi_co_unlinked=Q_u, pi_total_unlinked=H_u + Q_u,
        beta_param=beta_eff, B_link=B_link, M_eff=M_eff,
        qid=qid, identity_covariance_C=C,
        K_d=tract_kernel(d), r_phys=r_physical(d, r_bp),
        r_eff=r_effective(d, r_bp), s_eff=s_eff,
        F_saturation=float(base["F_saturation"]),
        suppression_pi_co=(1.0 - Q / Q_u) if Q_u > 0 else 0.0,
        suppression_total=(1.0 - (H + Q) / (H_u + Q_u)) if (H_u + Q_u) > 0 else 0.0,
    )


def predict_scenario(scenario, Nc, d=D_DEFAULT, r_bp=R_BP_DEFAULT, b_mode="finite_n", s_scale=1.0, B_override=None):
    mapping = {
        "neutral": ("neutral", False), "unlinked_direct": ("direct", False),
        "unlinked_saturating": ("saturating", False),
        "linked_direct": ("direct", True), "linked_saturating": ("saturating", True),
    }
    if scenario not in mapping:
        raise KeyError(scenario)
    base_name, linked = mapping[scenario]
    base = stage2.predict_scenario(base_name, Nc)
    M = float(base["M"])
    s_eff_base = float(base["s_eff"]) * float(s_scale)
    if not linked:
        B = 1.0
        H, qid, Q = focal_at_Meff(M, s_eff_base)
        out = dict(
            scenario=scenario, linkage="off", bias_mode=base_name,
            Nc=float(Nc), Ne=float(base["Ne"]), M=M, M_eff=M,
            pi_ch=H, pi_co=Q, pi_total=H + Q,
            pi_co_unlinked=float(base["pi_co"]),
            pi_total_unlinked=float(base["pi_total"]),
            beta_param=2.0 * M * MU / 3.0, B_link=1.0,
            qid=qid, K_d=np.nan, r_phys=np.nan, r_eff=np.nan,
            s_eff=s_eff_base, F_saturation=float(base["F_saturation"]),
            identity_covariance_C=0.0,
            suppression_pi_co=0.0, suppression_total=0.0,
        )
    else:
        kd = tract_kernel(d); rp = r_physical(d, r_bp); re = r_effective(d, r_bp)
        if B_override is None:
            B = linkage_factor(M, s_eff_base, re, mode=b_mode)
        else:
            B = float(B_override)
        M_eff = B * M
        H, qid, Q = focal_at_Meff(M_eff, s_eff_base)
        H_u = float(base["pi_ch"]); Q_u = float(base["pi_co"]); T_u = H_u + Q_u
        C = 0.0
        if s_eff_base > 0:
            C = (qid * (1.0 / M + 4.0 * NU_IDENTITY) - 2.0 * NU_IDENTITY) / (2.0 * s_eff_base)
        out = dict(
            scenario=scenario, linkage="on", bias_mode=base_name,
            Nc=float(Nc), Ne=float(base["Ne"]), M=M, M_eff=M_eff,
            pi_ch=H, pi_co=Q, pi_total=H + Q,
            pi_co_unlinked=Q_u, pi_total_unlinked=T_u,
            beta_param=2.0 * M_eff * MU / 3.0, B_link=B,
            qid=qid, K_d=kd, r_phys=rp, r_eff=re,
            s_eff=s_eff_base, F_saturation=float(base["F_saturation"]),
            identity_covariance_C=C,
            suppression_pi_co=(1.0 - Q / Q_u) if Q_u > 0 else 0.0,
            suppression_total=(1.0 - (H + Q) / T_u) if T_u > 0 else 0.0,
        )
    return out


def local_elasticities(scenario, Nc, d=D_DEFAULT, r_bp=R_BP_DEFAULT, b_mode="finite_n", s_scale=1.0, h=ELASTICITY_H):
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


@lru_cache(maxsize=None)
def _base_stage2_cached(base_name, Nc):
    return stage2.predict_scenario(base_name, Nc)

def _base_stage2(base_name, Nc):
    return _base_stage2_cached(base_name, float(Nc))


def focal_fixed_B(base_name, Nc, B):
    base = _base_stage2(base_name, Nc)
    M_eff = float(B) * float(base["M"])
    H, qid, Q = focal_at_Meff(M_eff, float(base["s_eff"]))
    return H, Q, H + Q, qid, base


def local_elasticity_fixed_B(base_name, Nc, B, h=ELASTICITY_H):
    vals = {"pi_ch": [], "pi_co": [], "pi_total": []}
    for off in (-2, -1, 1, 2):
        H, Q, T, _, _ = focal_fixed_B(base_name, float(Nc) * math.exp(off * h), B)
        for k, v in zip(("pi_ch", "pi_co", "pi_total"), (H, Q, T)):
            vals[k].append(math.log(v))
    return {"beta_" + k: (vals[k][0] - 8 * vals[k][1] + 8 * vals[k][2] - vals[k][3]) / (12 * h)
            for k in vals}


def required_B_for_level(base_name, Nc, target=TARGET_LEVEL):
    """Continuous root: maximum B<=1 with linked pi_total(B)<=target."""
    base = _base_stage2(base_name, Nc)
    H1, Q1, T1, _, _ = focal_fixed_B(base_name, Nc, 1.0)
    if T1 <= target:
        return 1.0
    def f(logB):
        H, Q, T, _, _ = focal_fixed_B(base_name, Nc, math.exp(logB))
        return T - target
    # bracket between extremely tiny B and 0
    lo = -40.0
    # ensure lo has T<target (if not, no positive B qualifies)
    if f(lo) > 0.0:
        # as B->0 T->0; should not happen unless underflow; fallback
        return np.nan
    return math.exp(brentq(f, lo, 0.0, xtol=1e-13, rtol=1e-13))


def beta_total_fixed_B_at(base_name, Nc, B):
    H, Q, T, qid, _ = focal_fixed_B(base_name, Nc, B)
    el = local_elasticity_fixed_B(base_name, Nc, B)
    return el["beta_pi_total"], T, el


def required_B_for_simultaneous(base_name, Nc, target=TARGET_LEVEL, beta_lo=0.0, beta_hi=0.1):
    """Continuous root for largest B<=1 satisfying level and elasticity together."""
    def feasible(B):
        bt, T, _ = beta_total_fixed_B_at(base_name, Nc, B)
        return (T <= target + 1e-15) and (beta_lo - 1e-12 <= bt <= beta_hi + 1e-12), T - target, bt
    ok1, _, _ = feasible(1.0)
    if ok1:
        return 1.0
    # log-B scan only to bracket continuous boundaries; final value is a root
    grid = np.linspace(-18.0, 0.0, 361)
    vals = []
    for lb in grid:
        ok, gt, gb = feasible(math.exp(lb))
        vals.append((lb, ok, gt, gb))
    # collect feasible intervals, find highest feasible boundary
    best = None
    for i in range(len(vals) - 1):
        lb0, ok0, gt0, gb0 = vals[i]
        lb1, ok1, gt1, gb1 = vals[i + 1]
        if ok0:
            best = max(best, lb0) if best is not None else lb0
            if not ok1:
                # boundary between lb0 and lb1; choose constraint with sign change
                def g(lb):
                    ok, gt, gb = feasible(math.exp(lb))
                    # continuous violation metric: max(0 constraints)
                    return max(gt, gb - beta_hi, beta_lo - gb)
                # only bracket if g crosses zero
                if g(lb0) <= 0 < g(lb1):
                    root = brentq(g, lb0, lb1, xtol=1e-13, rtol=1e-13)
                    best = max(best, root)
    if best is None:
        return np.nan
    return math.exp(best)
