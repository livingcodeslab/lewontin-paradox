#!/usr/bin/env python3
"""Analyze Stage 3 controlled rescaled-Wright-Fisher Monte Carlo results."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import UnivariateSpline
from model import (
    unlinked_prediction, unlinked_elasticities, tract_kernel, r_physical, r_effective,
    MU, U as U_PARAM, DELTA, S0 as S0_PARAM, A_CLASS, D_DEFAULT, R_BP_DEFAULT, TARGET_LEVEL, TARGET_BETA,
)

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)
LOGNC = np.log(NCS)
B_BOOT = 256
BOOT_SEED = 20261228


def derivative_values(vals, h):
    """5-point local Lagrange derivative on uniform lnN grid."""
    n = len(vals); out = np.zeros(n); vals = np.asarray(vals, float)
    for i in range(n):
        if i < 2: idx = list(range(0, min(5, n)))
        elif i > n - 3: idx = list(range(max(0, n - 5), n))
        else: idx = list(range(i - 2, i + 3))
        x = np.array(idx, float); x0 = float(i); w = np.zeros(len(idx))
        for j in range(len(idx)):
            denom = 1.0
            for k in range(len(idx)):
                if k != j: denom *= (x[j] - x[k])
            num = 0.0
            for k in range(len(idx)):
                if k == j: continue
                prod = 1.0
                for m in range(len(idx)):
                    if m != j and m != k: prod *= (x0 - x[m])
                num += prod
            w[j] = num / denom
        out[i] = float(np.sum(w * vals[idx])) / h
    return out


def fit_smooth(x, y, se, s_mult=1.0):
    n = len(x)
    return UnivariateSpline(x, y, w=1.0/np.maximum(se, 1e-12), k=3, s=float(n)*s_mult)


def fd_weights(nodes):
    """First-derivative finite-difference weights on nodes (in spacing units)."""
    n = len(nodes)
    A = np.vstack([np.array(nodes, dtype=float) ** k for k in range(n)])
    rhs = np.zeros(n); rhs[1] = 1.0
    return np.linalg.solve(A, rhs)


def log_fd_derivative(vals, ses, dln):
    """Derivative of log(vals) wrt ln Nc on a uniform grid; return val,se.

    Uses 5-point weights expressed in local grid-spacing coordinates relative
    to the evaluation point i, so endpoint and near-endpoint stencils are
    ordered consistently (left-sided for i=0,1; right-sided for i=n-2,n-1;
    central for interior i).  A unit-elasticity check is asserted in checks.py.
    """
    vals = np.asarray(vals, float); ses = np.asarray(ses, float)
    n = len(vals); out = np.zeros(n); outp = np.zeros(n)
    for i in range(n):
        if i >= 2 and i <= n - 3:
            idx = np.arange(i - 2, i + 3)
        elif i < 2:
            idx = np.arange(0, 5)
        else:
            idx = np.arange(n - 5, n)
        nodes = (idx - i).astype(float)
        w = fd_weights(nodes) / dln
        deriv = float(np.dot(w, np.log(vals[idx])))
        variance = float(np.sum((w * ses[idx] / vals[idx]) ** 2))
        out[i] = deriv; outp[i] = math.sqrt(max(variance, 0.0))
    return out, outp


def contig(sub, col):
    sub = sub.sort_values("Nc").reset_index(drop=True); fl = sub[col].to_numpy(bool)
    out = []; i = 0
    while i < len(sub):
        if not fl[i]: i += 1; continue
        j = i
        while j + 1 < len(sub) and fl[j + 1]: j += 1
        out.append({"start_Nc": float(sub.loc[i, "Nc"]), "end_Nc": float(sub.loc[j, "Nc"]),
                    "start_log10Nc": float(math.log10(sub.loc[i, "Nc"])),
                    "end_log10Nc": float(math.log10(sub.loc[j, "Nc"])), "n_points": int(j - i + 1)})
        i = j + 1
    return out


def main():
    sim = pd.read_csv(OUT / "stage3_simulation_predictions.tsv", sep="\t")
    sim = sim.sort_values(["Nc", "scenario"]).reset_index(drop=True)
    assert len(sim) == 37 * 5
    mom = {s: sim[sim.scenario == s].sort_values("Nc").reset_index(drop=True) for s in sim.scenario.unique()}
    for s, sub in mom.items(): assert np.allclose(sub.Nc.to_numpy(), NCS, rtol=1e-9)
    # exact Stage2 baseline for each scenario kind
    exact = {}
    for kind in ("neutral", "direct", "saturating"):
        exact[kind] = {}
        for Nc in NCS:
            u = unlinked_prediction(kind, float(Nc), 1.0); el = unlinked_elasticities(kind, float(Nc), 1.0)
            exact[kind][round(float(Nc), 6)] = (u, el)
    # Raw simulation means/se matrix; calibrated spline predictions for linked scenarios
    calibrated = {}
    rng = np.random.default_rng(BOOT_SEED)
    for kind in ("direct", "saturating"):
        U = mom["unlinked_" + kind]; L = mom["linked_" + kind]
        # smooth component log ratios relative simulated unlinked; baseline exact unlinked
        fits = {}
        for comp, col, secol, e_kind in [("H", "mean_H", "se_H", "pi_ch"), ("Q", "mean_Q", "se_Q", "pi_co")]:
            y = np.log(L[col].to_numpy() / U[col].to_numpy())
            sig = np.sqrt((L[secol].to_numpy() / L[col].to_numpy())**2 + (U[secol].to_numpy() / U[col].to_numpy())**2)
            spl = fit_smooth(LOGNC, y, sig)
            fits[comp] = (y, sig, spl)
        # bootstrap spline fits (same smoothing parameter, independent H/Q noise draws)
        boot_H = []; boot_Q = []; boot_bH = []; boot_bQ = []
        for _ in range(B_BOOT):
            fits_b = {}
            for comp in ("H", "Q"):
                y, sig, spl = fits[comp]
                yb = y + rng.normal(0.0, sig)
                spb = fit_smooth(LOGNC, yb, sig)
                fits_b[comp] = spb
            # exact Stage2 unlinked component baselines and elasticities
            H_u = np.array([exact[kind][round(float(Nc), 6)][0]["pi_ch"] for Nc in NCS])
            Q_u = np.array([exact[kind][round(float(Nc), 6)][0]["pi_co"] for Nc in NCS])
            eH_u = np.array([exact[kind][round(float(Nc), 6)][1]["beta_pi_ch"] for Nc in NCS])
            eQ_u = np.array([exact[kind][round(float(Nc), 6)][1]["beta_pi_co"] for Nc in NCS])
            Hb = H_u * np.exp(fits_b["H"](LOGNC)); Qb = Q_u * np.exp(fits_b["Q"](LOGNC))
            Tb = Hb + Qb
            dgH = fits_b["H"].derivative()(LOGNC); dgQ = fits_b["Q"].derivative()(LOGNC)
            bH = eH_u + dgH; bQ = eQ_u + dgQ
            bT = (Hb * bH + Qb * bQ) / Tb
            boot_H.append(Hb); boot_Q.append(Qb); boot_bH.append(bH); boot_bQ.append(bQ)
        boot_H = np.array(boot_H); boot_Q = np.array(boot_Q)
        boot_bH = np.array(boot_bH); boot_bQ = np.array(boot_bQ)
        H_u = np.array([exact[kind][round(float(Nc), 6)][0]["pi_ch"] for Nc in NCS])
        Q_u = np.array([exact[kind][round(float(Nc), 6)][0]["pi_co"] for Nc in NCS])
        eH_u = np.array([exact[kind][round(float(Nc), 6)][1]["beta_pi_ch"] for Nc in NCS])
        eQ_u = np.array([exact[kind][round(float(Nc), 6)][1]["beta_pi_co"] for Nc in NCS])
        H_cal = H_u * np.exp(fits["H"][2](LOGNC)); Q_cal = Q_u * np.exp(fits["Q"][2](LOGNC))
        T_cal = H_cal + Q_cal
        bH = eH_u + fits["H"][2].derivative()(LOGNC); bQ = eQ_u + fits["Q"][2].derivative()(LOGNC)
        bT = (H_cal * bH + Q_cal * bQ) / T_cal
        bT_boot = (boot_H * boot_bH + boot_Q * boot_bQ) / (boot_H + boot_Q)
        def ci_contain(est, boot):
            lo = np.percentile(boot, 2.5, axis=0); hi = np.percentile(boot, 97.5, axis=0)
            return np.minimum(lo, est), np.maximum(hi, est)
        H_lo, H_hi = ci_contain(H_cal, boot_H)
        Q_lo, Q_hi = ci_contain(Q_cal, boot_Q)
        T_lo, T_hi = ci_contain(T_cal, boot_H + boot_Q)
        bH_lo, bH_hi = ci_contain(bH, boot_bH)
        bQ_lo, bQ_hi = ci_contain(bQ, boot_bQ)
        bT_lo, bT_hi = ci_contain(bT, bT_boot)
        calibrated[kind] = dict(H=H_cal, Q=Q_cal, T=T_cal, bH=bH, bQ=bQ, bT=bT,
            H_lo=H_lo, H_hi=H_hi, Q_lo=Q_lo, Q_hi=Q_hi, T_lo=T_lo, T_hi=T_hi,
            bH_lo=bH_lo, bH_hi=bH_hi, bQ_lo=bQ_lo, bQ_hi=bQ_hi, bT_lo=bT_lo, bT_hi=bT_hi,
            fits_H=fits["H"], fits_Q=fits["Q"])
        # store spline residuals
        calibrated[kind]["resid_H"] = float(np.sum(((fits["H"][0] - fits["H"][2](LOGNC)) / fits["H"][1])**2))
        calibrated[kind]["resid_Q"] = float(np.sum(((fits["Q"][0] - fits["Q"][2](LOGNC)) / fits["Q"][1])**2))
    # Build primary prediction rows
    rows = []
    for i, Nc in enumerate(NCS):
        for scenario in ["neutral", "unlinked_direct", "linked_direct", "unlinked_saturating", "linked_saturating"]:
            sub = mom[scenario]; r = sub.iloc[i]
            kind = "neutral" if scenario == "neutral" else ("direct" if "direct" in scenario else "saturating")
            u, uel = exact[kind][round(float(Nc), 6)]
            un, unel = exact["neutral"][round(float(Nc), 6)]
            base = {
                "scenario": scenario, "bias_kind": kind, "linkage": "on" if scenario.startswith("linked") else "off",
                "Nc": float(Nc), "M_actual": float(r.M_actual), "M_sim": float(r.M_sim),
                "mu_sim": float(r.mu_sim), "s_sim": float(r.s_sim), "r_sim": float(r.r_sim), "Tgen": float(r.Tgen),
                "sim_pi_ch": float(r.mean_H), "sim_pi_co": float(r.mean_Q), "sim_pi_total": float(r.mean_total),
                "se_sim_pi_ch": float(r.se_H), "se_sim_pi_co": float(r.se_Q), "se_sim_pi_total": float(r.se_total),
                "stage2_unlinked_pi_ch": float(u["pi_ch"]), "stage2_unlinked_pi_co": float(u["pi_co"]),
                "stage2_unlinked_pi_total": float(u["pi_total"]),
                "stage2_unlinked_beta_ch": float(uel["beta_pi_ch"]),
                "stage2_unlinked_beta_co": float(uel["beta_pi_co"]),
                "stage2_unlinked_beta_total": float(uel["beta_pi_total"]),
                "stage2_neutral_pi_ch": float(un["pi_ch"]), "stage2_neutral_pi_co": float(un["pi_co"]),
                "stage2_neutral_pi_total": float(un["pi_total"]),
                "stage2_neutral_beta_total": float(unel["beta_pi_total"]),
            }
            if scenario.startswith("linked"):
                c = calibrated[kind]
                base.update({
                    "pi_ch": float(c["H"][i]), "pi_co": float(c["Q"][i]), "pi_total": float(c["T"][i]),
                    "pi_ch_lo": float(c["H_lo"][i]), "pi_ch_hi": float(c["H_hi"][i]),
                    "pi_co_lo": float(c["Q_lo"][i]), "pi_co_hi": float(c["Q_hi"][i]),
                    "pi_total_lo": float(c["T_lo"][i]), "pi_total_hi": float(c["T_hi"][i]),
                    "beta_pi_ch": float(c["bH"][i]), "beta_pi_co": float(c["bQ"][i]),
                    "beta_pi_total": float(c["bT"][i]),
                    "beta_pi_ch_lo": float(c["bH_lo"][i]), "beta_pi_ch_hi": float(c["bH_hi"][i]),
                    "beta_pi_co_lo": float(c["bQ_lo"][i]), "beta_pi_co_hi": float(c["bQ_hi"][i]),
                    "beta_pi_total_lo": float(c["bT_lo"][i]), "beta_pi_total_hi": float(c["bT_hi"][i]),
                    "suppression_ch_unlinked": float(1.0 - c["H"][i] / u["pi_ch"]),
                    "suppression_co_unlinked": float(1.0 - c["Q"][i] / u["pi_co"]),
                    "suppression_total_unlinked": float(1.0 - c["T"][i] / u["pi_total"]),
                    "suppression_total_unlinked_lo": float(1.0 - c["T_hi"][i] / u["pi_total"]),
                    "suppression_total_unlinked_hi": float(1.0 - c["T_lo"][i] / u["pi_total"]),
                    "suppression_ch_neutral": float(1.0 - c["H"][i] / un["pi_ch"]),
                    "suppression_co_neutral": float(1.0 - c["Q"][i] / un["pi_co"]),
                    "suppression_total_neutral": float(1.0 - c["T"][i] / un["pi_total"]),
                    "suppression_total_neutral_lo": float(1.0 - c["T_hi"][i] / un["pi_total"]),
                    "suppression_total_neutral_hi": float(1.0 - c["T_lo"][i] / un["pi_total"]),
                    "suppression_total_vs_unlinked_sim": float(1.0 - r.mean_total / mom["unlinked_" + kind].iloc[i].mean_total),
                })
            else:
                base.update({
                    "pi_ch": float(u["pi_ch"]), "pi_co": float(u["pi_co"]), "pi_total": float(u["pi_total"]),
                    "pi_ch_lo": float(u["pi_ch"]), "pi_ch_hi": float(u["pi_ch"]),
                    "pi_co_lo": float(u["pi_co"]), "pi_co_hi": float(u["pi_co"]),
                    "pi_total_lo": float(u["pi_total"]), "pi_total_hi": float(u["pi_total"]),
                    "beta_pi_ch": float(uel["beta_pi_ch"]), "beta_pi_co": float(uel["beta_pi_co"]),
                    "beta_pi_total": float(uel["beta_pi_total"]),
                    "beta_pi_ch_lo": float(uel["beta_pi_ch"]), "beta_pi_ch_hi": float(uel["beta_pi_ch"]),
                    "beta_pi_co_lo": float(uel["beta_pi_co"]), "beta_pi_co_hi": float(uel["beta_pi_co"]),
                    "beta_pi_total_lo": float(uel["beta_pi_total"]), "beta_pi_total_hi": float(uel["beta_pi_total"]),
                    "suppression_ch_unlinked": 0.0, "suppression_co_unlinked": 0.0,
                    "suppression_total_unlinked": 0.0,
                    "suppression_ch_neutral": float(1.0 - u["pi_ch"] / un["pi_ch"]),
                    "suppression_co_neutral": float(1.0 - u["pi_co"] / un["pi_co"]),
                    "suppression_total_neutral": float(1.0 - u["pi_total"] / un["pi_total"]),
                    "suppression_total_neutral_lo": float(1.0 - u["pi_total"] / un["pi_total"]),
                    "suppression_total_neutral_hi": float(1.0 - u["pi_total"] / un["pi_total"]),
                })
            rows.append(base)
    pred = pd.DataFrame(rows).sort_values(["Nc", "scenario"]).reset_index(drop=True)
    pred.to_csv(OUT / "stage3_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    # Summary
    srows = []
    for sc in pred.scenario.unique():
        sub = pred[pred.scenario == sc]
        for target in [1e4, 1e6, 1e8, 1e9, 1e10, 1e13]:
            rr = sub.iloc[(sub.Nc - target).abs().argmin()]
            if abs(float(rr.Nc)-target) > 0.35*target: continue
            row = {"scenario": sc, "census_label": f"Nc{target:.0e}".replace("e+0","e").replace("e+","e"),
                   "Nc": float(rr.Nc), "pi_ch": float(rr.pi_ch), "pi_co": float(rr.pi_co),
                   "pi_total": float(rr.pi_total), "beta_total": float(rr.beta_pi_total),
                   "pi_total_lo": float(rr.pi_total_lo), "pi_total_hi": float(rr.pi_total_hi),
                   "beta_total_lo": float(rr.beta_pi_total_lo), "beta_total_hi": float(rr.beta_pi_total_hi)}
            if sc.startswith("linked"):
                row.update({"suppression_total_unlinked": float(rr.suppression_total_unlinked),
                            "suppression_total_neutral": float(rr.suppression_total_neutral),
                            "sim_pi_total": float(rr.sim_pi_total), "se_sim_pi_total": float(rr.se_sim_pi_total)})
            srows.append(row)
    pd.DataFrame(srows).to_csv(OUT / "stage3_summary.tsv", sep="\t", index=False, float_format="%.12g")

    # Budget and population-dependent suppression
    brows = []
    for kind in ("direct", "saturating"):
        L = pred[pred.scenario == "linked_" + kind].sort_values("Nc").reset_index(drop=True)
        Uex = np.array([exact[kind][round(float(Nc), 6)][0]["pi_total"] for Nc in NCS])
        Bex = np.array([exact[kind][round(float(Nc), 6)][1]["beta_pi_total"] for Nc in NCS])
        Tl = L.pi_total.to_numpy(); Tl_lo = L.pi_total_lo.to_numpy(); Tl_hi = L.pi_total_hi.to_numpy()
        bL = L.beta_pi_total.to_numpy(); bL_lo = L.beta_pi_total_lo.to_numpy(); bL_hi = L.beta_pi_total_hi.to_numpy()
        S_act = 1.0 - Tl / Uex; S_lo = 1.0 - Tl_hi / Uex; S_hi = 1.0 - Tl_lo / Uex
        S_deriv = derivative_values(S_act, LOGNC[1]-LOGNC[0])
        beta_relation = Bex - S_deriv / np.maximum(1.0 - S_act, 1e-300)
        # minimal suppression profile satisfying level and local elasticity<=0.1 across grid
        dz = np.diff(LOGNC); Tprof = np.empty_like(Uex); Tprof[0] = Uex[0]
        for i in range(1, len(NCS)):
            Tprof[i] = min(Uex[i], TARGET_LEVEL, Tprof[i-1] * math.exp(0.1 * dz[i-1]))
        Sprof = 1.0 - Tprof / Uex
        Tprof_deriv = derivative_values(np.log(Tprof), LOGNC[1]-LOGNC[0])
        prof_beta = Tprof_deriv
        req_level = np.maximum(0.0, 1.0 - TARGET_LEVEL / Uex)
        # exact derivative-relation admissible interval at S=0 and at S_level:
        # dS/dlogNc in [(1-S)(beta_U-0.1), (1-S)beta_U]; lower can be negative
        # when beta_U<0.1.  An additional monotonicity assumption S' >= 0
        # would clip the lower end at zero; report both explicitly.
        req_dS_low_S0 = Bex - 0.1
        req_dS_high_S0 = Bex
        req_dS_low_level = (1.0 - req_level) * (Bex - 0.1)
        req_dS_high_level = (1.0 - req_level) * Bex
        req_dS_low_S0_monotone = np.maximum(0.0, req_dS_low_S0)
        req_dS_low_level_monotone = np.maximum(0.0, req_dS_low_level)
        # Necessary mechanistic threshold from rigorous coordinatewise π_co bound
        # π_co >= (2μ/3)/(1/M + 8μ/3 + 4 s_eff), and T = π_ch + π_co >= π_co.
        # Requiring T <= T_target gives a necessary lower bound on s_eff.
        cA = 2.0 * MU / 3.0; cB = 8.0 * MU / 3.0
        Mact = L.M_actual.to_numpy()
        s_thresh_profile = np.maximum(0.0, (cA / Tprof - 1.0 / Mact - cB) / 4.0)
        s_thresh_level = np.maximum(0.0, (cA / TARGET_LEVEL - 1.0 / Mact - cB) / 4.0)
        for i, Nc in enumerate(NCS):
            level_ok = bool(Tl[i] <= TARGET_LEVEL)
            elasticity_ok = bool(0.0 <= bL[i] <= 0.1)
            brows.append(dict(
                bias_kind=kind, Nc=float(Nc), M_actual=float(L.M_actual.iloc[i]), M_sim=float(L.M_sim.iloc[i]),
                pi_total_unlinked_exact=float(Uex[i]), beta_total_unlinked_exact=float(Bex[i]),
                pi_total_linked=float(Tl[i]), pi_total_linked_lo=float(Tl_lo[i]), pi_total_linked_hi=float(Tl_hi[i]),
                beta_total_linked=float(bL[i]), beta_total_linked_lo=float(bL_lo[i]), beta_total_linked_hi=float(bL_hi[i]),
                suppression_total=float(S_act[i]), suppression_total_lo=float(S_lo[i]), suppression_total_hi=float(S_hi[i]),
                dS_dlogN=float(S_deriv[i]), beta_total_from_relation=float(beta_relation[i]),
                beta_relation_residual=float(beta_relation[i] - bL[i]),
                required_level_suppression=float(req_level[i]),
                required_profile_suppression=float(Sprof[i]),
                required_profile_target=float(Tprof[i]), required_profile_beta=float(prof_beta[i]),
                required_dS_dlogN_low_at_S0=float(req_dS_low_S0[i]),
                required_dS_dlogN_high_at_S0=float(req_dS_high_S0[i]),
                required_dS_dlogN_low_at_level=float(req_dS_low_level[i]),
                required_dS_dlogN_high_at_level=float(req_dS_high_level[i]),
                required_dS_dlogN_low_at_S0_monotone=float(req_dS_low_S0_monotone[i]),
                required_dS_dlogN_low_at_level_monotone=float(req_dS_low_level_monotone[i]),
                necessary_s_eff_pi_co_bound_profile=float(s_thresh_profile[i]),
                necessary_s_eff_pi_co_bound_level=float(s_thresh_level[i]),
                necessary_s_eff_pi_co_bound_profile_ratio_direct=float(s_thresh_profile[i] / S0_PARAM),
                necessary_s_eff_pi_co_bound_level_ratio_direct=float(s_thresh_level[i] / S0_PARAM),
                level_ok_linked=level_ok, elasticity_ok_linked=elasticity_ok,
                simultaneous_linked=bool(level_ok and elasticity_ok),
                level_ok_upper95=bool(Tl_hi[i] <= TARGET_LEVEL),
                elasticity_ok_interval=bool(bL_lo[i] >= 0.0 and bL_hi[i] <= 0.1),
                unlinked_exact_level_ok=bool(Uex[i] <= TARGET_LEVEL),
                unlinked_exact_elasticity_ok=bool(0.0 <= Bex[i] <= 0.1),
            ))
    budget = pd.DataFrame(brows).sort_values(["bias_kind", "Nc"]).reset_index(drop=True)
    budget.to_csv(OUT / "stage3_suppression_budget.tsv", sep="\t", index=False, float_format="%.12g")

    # deterministic M->infinity product fixed point
    det_rows = []
    for kind in ("direct", "saturating"):
        a = A_CLASS
        if kind == "direct":
            s_eff = S0_PARAM; F = 1.0
            disc = (s_eff - 2*a)**2 + 4*s_eff*a
            pS = ((s_eff - 2*a) + math.sqrt(disc)) / (2*s_eff)
        else:
            pS = 0.9989; F = 1.0
            for _ in range(100):
                H = 2*pS*(1-pS); F = float(__import__('model').stage2.saturation_factor(H)); s_eff = S0_PARAM*F
                disc = (s_eff - 2*a)**2 + 4*s_eff*a
                pSn = ((s_eff - 2*a) + math.sqrt(disc)) / (2*s_eff)
                if abs(pSn - pS) < 1e-16: pS = pSn; break
                pS = pSn
        H = 2*pS*(1-pS); xW = (1-pS)/2; xS = pS/2; Q = 2*(xW*xW + xS*xS)
        det_rows.append(dict(bias_kind=kind, s_eff=float(s_eff), F_saturation=float(F),
            focal_S_frequency=float(pS), neighbor_S_frequency=float(pS), D_f_y=0.0,
            pi_ch=float(H), pi_co=float(Q), pi_total=float(H+Q),
            note="exact deterministic product fixed point M->infinity; linked=unlinked"))
    det = pd.DataFrame(det_rows)
    det.to_csv(OUT / "stage3_deterministic_limits.tsv", sep="\t", index=False, float_format="%.12g")

    # Simulation validation of raw unlinked/neutral against exact Stage2 diffusion
    val_rows = []
    for sc, kind in [("neutral","neutral"),("unlinked_direct","direct"),("unlinked_saturating","saturating")]:
        sub = pred[pred.scenario == sc].sort_values("Nc")
        ex = sub.stage2_unlinked_pi_total.to_numpy()
        simv = sub.sim_pi_total.to_numpy(); sev = sub.se_sim_pi_total.to_numpy()
        simH = sub.sim_pi_ch.to_numpy(); simQ = sub.sim_pi_co.to_numpy()
        seH = sub.se_sim_pi_ch.to_numpy(); seQ = sub.se_sim_pi_co.to_numpy()
        exH = sub.stage2_unlinked_pi_ch.to_numpy(); exQ = sub.stage2_unlinked_pi_co.to_numpy()
        for Nc, sv, exv, sev_, sh, sq, seh, seq, eh, eqv in zip(sub.Nc, simv, ex, sev, simH, simQ, seH, seQ, exH, exQ):
            val_rows.append(dict(scenario=sc, Nc=float(Nc), sim_total=float(sv), se_sim=float(sev_),
                                 exact_stage2_total=float(exv), relative_diff=float((sv-exv)/exv),
                                 z_score=float((sv-exv)/max(sev_,1e-300)),
                                 sim_H=float(sh), se_H=float(seh), exact_H=float(eh),
                                 relative_diff_H=float((sh-eh)/eh), z_H=float((sh-eh)/max(seh,1e-300)),
                                 sim_Q=float(sq), se_Q=float(seq), exact_Q=float(eqv),
                                 relative_diff_Q=float((sq-eqv)/eqv), z_Q=float((sq-eqv)/max(seq,1e-300))))
    vdf = pd.DataFrame(val_rows); vdf.to_csv(OUT / "stage3_simulation_validation.tsv", sep="\t", index=False, float_format="%.12g")

    # convergence merging production suppression ratio
    conv_path = OUT / "stage3_simulation_convergence.tsv"
    conv_summary = {}
    if conv_path.exists():
        cv = pd.read_csv(conv_path, sep="\t")
        if "conv_suppression" in cv.columns and "diff_conv_minus_prod" in cv.columns:
            conv_df = cv.sort_values(["Nc","bias_kind"]).reset_index(drop=True)
        else:
            crows = []
            for _, rr in cv.iterrows():
                U = pred[(pred.Nc==rr.Nc)&(pred.scenario=="unlinked_"+rr.bias_kind)].iloc[0]
                L = pred[(pred.Nc==rr.Nc)&(pred.scenario=="linked_"+rr.bias_kind)].iloc[0]
                prod_sup = float(1.0 - L.sim_pi_total / U.sim_pi_total)
                ratio_prod = float(L.sim_pi_total / U.sim_pi_total)
                prod_se = float(ratio_prod * math.sqrt((L.se_sim_pi_total/L.sim_pi_total)**2 + (U.se_sim_pi_total/U.sim_pi_total)**2))
                se_diff = math.sqrt(float(rr.se_suppression)**2 + prod_se**2)
                diff = float(rr.suppression_total_vs_unlinked) - prod_sup
                crows.append(dict(Nc=float(rr.Nc), bias_kind=rr.bias_kind,
                    conv_M_sim=float(rr.M_sim), conv_Tgen=float(rr.Tgen),
                    conv_rate_scale="halved per-generation s,mu,r (M_sim doubled); Tgen doubled to preserve diffusion time",
                    conv_suppression=float(rr.suppression_total_vs_unlinked), conv_se=float(rr.se_suppression),
                    production_R128_suppression=prod_sup, production_R128_se=prod_se,
                    diff_conv_minus_prod=diff, z_diff=(diff/se_diff if se_diff>0 else np.nan),
                    conv_unlinked_total=float(rr.sim_unlinked_total), exact_unlinked_total=float(rr.exact_unlinked_total),
                    conv_unlinked_relative_diff=float((rr.sim_unlinked_total-rr.exact_unlinked_total)/rr.exact_unlinked_total)))
            conv_df = pd.DataFrame(crows).sort_values(["Nc","bias_kind"]).reset_index(drop=True)
            conv_df.to_csv(conv_path, sep="\t", index=False, float_format="%.12g")
        conv_summary = {"rows": int(len(conv_df)),
                        "max_abs_diff_prod_vs_conv_suppression": float(f"{conv_df.diff_conv_minus_prod.abs().max():.12g}"),
                        "max_abs_z_diff": float(f"{conv_df.z_diff.abs().max():.12g}"),
                        "rows_within_2se": int((conv_df.z_diff.abs()<=2.0).sum()),
                        "convergence_note": "half-rate runs double M_sim and halve per-generation s,mu,r, with Tgen doubled to preserve diffusion time; statistical uncertainty at low/mid Nc is large"}
    # sensitivity merge and kernel values
    sens_path = OUT / "stage3_simulation_sensitivity.tsv"
    elast_path = OUT / "stage3_simulation_sensitivity_elasticity.tsv"
    sens_summary = {}
    if sens_path.exists():
        sdf = pd.read_csv(sens_path, sep="\t")
        sdf["K_d"] = [tract_kernel(x) for x in sdf.d_bp]
        sdf["r_phys"] = [r_physical(x, y) for x, y in zip(sdf.d_bp, sdf.r_bp)]
        sdf["r_eff"] = [r_effective(x, y) for x, y in zip(sdf.d_bp, sdf.r_bp)]
        if elast_path.exists():
            edf = pd.read_csv(elast_path, sep="\t")
            # merge elasticity at Nc=1e9 by keys
            keycols = ["sweep","bias_kind","Nc","d_bp","r_bp","s_scale"]
            sdf = sdf.merge(edf[keycols + ["log_suppression_elasticity","se_log_suppression_elasticity",
                                           "beta_unlinked_exact","beta_linked_estimate","se_beta_linked_estimate"]],
                            on=keycols, how="left")
        sdf.to_csv(OUT / "stage3_linkage_sensitivity.tsv", sep="\t", index=False, float_format="%.12g")
        sens_summary = {"rows": int(len(sdf)), "source": "stage3_simulation_sensitivity.tsv + elasticity",
            "separation_suppression_min": float(sdf[sdf.sweep=="separation"].suppression_total_vs_matched.min()),
            "separation_suppression_max": float(sdf[sdf.sweep=="separation"].suppression_total_vs_matched.max()),
            "r_bp_suppression_min": float(sdf[sdf.sweep=="r_bp"].suppression_total_vs_matched.min()),
            "r_bp_suppression_max": float(sdf[sdf.sweep=="r_bp"].suppression_total_vs_matched.max()),
            "s_scale_suppression_min": float(sdf[sdf.sweep=="s_scale"].suppression_total_vs_matched.min()),
            "s_scale_suppression_max": float(sdf[sdf.sweep=="s_scale"].suppression_total_vs_matched.max()),
            "elasticity_rows": int(sdf.beta_linked_estimate.notna().sum()),
            "beta_linked_estimate_min": float(sdf.beta_linked_estimate.min()),
            "beta_linked_estimate_max": float(sdf.beta_linked_estimate.max())}
        # also write elasticity summary file unchanged
    else:
        sens_summary = {"rows": 0, "source": "missing"}
    # Independent elasticity validation: finite differences of final calibrated/exact curves
    # and raw-MC finite differences (distinct from the spline analytical derivative).
    el_rows = []
    dln = float(np.diff(np.log(NCS))[0])
    for sc in pred.scenario.unique():
        sub = pred[pred.scenario == sc].sort_values("Nc").reset_index(drop=True)
        for col, bcol in (("pi_ch", "beta_pi_ch"), ("pi_co", "beta_pi_co"), ("pi_total", "beta_pi_total")):
            bfd, _ = log_fd_derivative(sub[col].to_numpy(), np.zeros(len(sub)), dln)
            braw, sraw = log_fd_derivative(sub.sim_pi_total.to_numpy() if col == "pi_total" else sub["sim_" + col].to_numpy(),
                                            sub.se_sim_pi_total.to_numpy() if col == "pi_total" else sub["se_sim_" + col].to_numpy(), dln)
            bstored = sub[bcol].to_numpy()
            for i, Nc in enumerate(sub.Nc):
                el_rows.append(dict(scenario=sc, component=col, Nc=float(Nc),
                                    beta_stored=float(bstored[i]), beta_fd_calibrated=float(bfd[i]),
                                    abs_diff_fd_calibrated=float(abs(bfd[i] - bstored[i])),
                                    beta_raw_mc_fd=float(braw[i]) if col == "pi_total" else np.nan,
                                    se_beta_raw_mc_fd=float(sraw[i]) if col == "pi_total" else np.nan))
    eldf = pd.DataFrame(el_rows)
    eldf.to_csv(OUT / "stage3_elasticity_validation.tsv", sep="\t", index=False, float_format="%.12g")
    linked_el = eldf[eldf.scenario.str.startswith("linked")]
    lt = eldf[(eldf.scenario.str.startswith("linked")) & (eldf.component == "pi_total")]
    lt = lt.sort_values(["scenario", "Nc"])
    lt_int = lt.groupby("scenario", group_keys=False).apply(lambda g: g.iloc[2:-2])
    lt_rel = (lt_int.abs_diff_fd_calibrated / np.maximum(np.abs(lt_int.beta_stored), 1e-12))
    aval = {
        "rows": int(len(eldf)),
        "max_abs_diff_fd_calibrated_linked": float(linked_el.abs_diff_fd_calibrated.max()),
        "max_abs_diff_fd_calibrated_all": float(eldf.abs_diff_fd_calibrated.max()),
        "linked_total_interior_max_abs_diff": float(lt_int.abs_diff_fd_calibrated.max()),
        "linked_total_interior_max_rel_diff": float(lt_rel.max()),
        "endpoint_note": "interior 5-point central log-log finite differences; endpoints use 5-point one-sided stencils on coarse grid and are reported separately",
    }
    # direct MC sensitivity derivative at Nc=1e9, using the 3-Nc sensitivity runs (raw total)
    sens_path_sim = OUT / "stage3_simulation_sensitivity.tsv"
    sens_el_path = OUT / "stage3_elasticity_validation_sensitivity.tsv"
    if sens_path_sim.exists():
        ssim = pd.read_csv(sens_path_sim, sep="\t")
        sepdef = ssim[(ssim.sweep == "separation") & np.isclose(ssim.d_bp, 1.0) & np.isclose(ssim.r_bp, 1e-8) & np.isclose(ssim.s_scale, 1.0)]
        srows = []
        for kind in ("direct", "saturating"):
            kk = sepdef[sepdef.bias_kind == kind].sort_values("Nc")
            if len(kk) == 3:
                lo, mid, hi = kk.iloc[0], kk.iloc[1], kk.iloc[2]
                dln_s = float(math.log(hi.Nc) - math.log(mid.Nc))
                braw = float((math.log(hi.mean_total) - math.log(lo.mean_total)) / (2 * dln_s))
                seb = float(math.sqrt((hi.se_total / hi.mean_total) ** 2 + (lo.se_total / lo.mean_total) ** 2) / (2 * dln_s))
                pr = pred[(pred.scenario == "linked_" + kind) & np.isclose(pred.Nc, mid.Nc)].iloc[0]
                srows.append(dict(bias_kind=kind, Nc=float(mid.Nc), beta_stored=float(pr.beta_pi_total),
                                  beta_stored_lo=float(pr.beta_pi_total_lo), beta_stored_hi=float(pr.beta_pi_total_hi),
                                  beta_raw_linked_total_fd=braw, se_beta_raw_linked_total_fd=seb,
                                  diff_raw_minus_stored=braw - float(pr.beta_pi_total),
                                  z_raw_minus_stored=(braw - float(pr.beta_pi_total)) / seb if seb > 0 else np.nan,
                                  n_sensitivity_points=3))
        if srows:
            sdfel = pd.DataFrame(srows)
            sdfel.to_csv(sens_el_path, sep="\t", index=False, float_format="%.12g")
            aval["sensitivity_rows"] = int(len(sdfel))
            aval["sensitivity_max_abs_z"] = float(sdfel.z_raw_minus_stored.abs().max())
            aval["sensitivity_details"] = sdfel.to_dict(orient="records")
    # linkage-off conservative grid summary
    lo_grid_path = OUT / "stage3_simulation_linkage_off_grid.tsv"
    if lo_grid_path.exists():
        logr = pd.read_csv(lo_grid_path, sep="\t")
        aval["linkage_off_grid"] = {
            "rows": int(len(logr)),
            "max_abs_relative_diff": float(logr.abs_relative_diff.max()),
            "max_abs_diff": float(logr.diff_8hap_r05_minus_4base.abs().max()),
            "max_abs_z": float(logr.z_diff.abs().max()),
            "mean_relative_diff": float(logr.relative_diff.mean()),
            "note": "empirical r_sim=0.5 eight-haplotype vs matched four-base control at production M_sim, mu_sim, s_sim across grid; not a rigorous bound"
        }
    # metrics
    metrics = {
        "stage": 3, "run": "d-20261227T124609-d028f4ff", "base_commit": "b4889f3",
        "status": "controlled_rescaled_WF_simulation_uncertainty_bounded",
        "primary_grid": {"Nc_min": 1e4, "Nc_max": 1e13, "n": 37, "mapping": "Ne=0.1Nc, M=0.2Nc",
                         "simulation_replicates": 128, "extra_replicates": 64, "bootstrap_replicates": B_BOOT},
        "simulation": {"method": "rescaled 8-haplotype/4-base WF with products M*mu, M*s, M*r preserved; adaptive M_sim; exact event-driven shortcut only for pev<0.01; burn=20%; fixed seeds",
                       "M_sim_min": float(sim.M_sim.min()), "M_sim_max": float(sim.M_sim.max()),
                       "mu_sim_max": float(sim.mu_sim.max()), "s_sim_max": float(sim.s_sim.max()),
                       "r_sim_max": float(sim.r_sim.max()), "Tgen_min": float(sim.Tgen.min()),
                       "Tgen_max": float(sim.Tgen.max()),
                       "control_variate": "component log-ratios linked/unlinked simulated are smoothed (weighted cubic spline, s=n) and applied to exact Stage 2 unlinked component baselines; uncertainty by parametric bootstrap"},
        "model": {"joint_haplotypes": 8,
                  "copying": "additive class-only genic drift s_eff p_h[(I_c-p)+(I_y-y)]",
                  "mutation": "focal symmetric Jukes-Cantor mu/3; neighbor symmetric class flip a=2mu/3",
                  "tract_kernel": "K(d) corrected event-weighted mixture",
                  "recombination": "r_phys; r_eff cap 1/2",
                  "focal_generator": "L_full f(x)=L_Stage2 f(x)+s_eff sum_b d_b partial_b f(x) (exact symbolic identity)",
                  "no_envelope": True},
        "calibration": {"mu": MU, "u": U_PARAM, "delta": DELTA, "s0": S0_PARAM, "a_class": A_CLASS,
                        "d_default_bp": D_DEFAULT, "r_bp_default": R_BP_DEFAULT},
        "benchmarks": {"pi_total_target": TARGET_LEVEL, "beta_total_range": list(TARGET_BETA)},
        "deterministic_limits": det.to_dict(orient="records"),
        "calibrated_spline_residuals": {k: {"resid_H": calibrated[k]["resid_H"], "resid_Q": calibrated[k]["resid_Q"]} for k in calibrated},
        "simulation_validation": {"rows": int(len(vdf)),
             "max_abs_relative_diff_unlinked_neutral": float(vdf.relative_diff.abs().max()),
             "mean_relative_diff_unlinked_neutral": float(vdf.relative_diff.mean()),
             "max_abs_z_unlinked_neutral": float(vdf.z_score.abs().max()),
             "median_relative_diff": float(vdf.relative_diff.median()),
             "max_abs_relative_diff_H": float(vdf.relative_diff_H.abs().max()),
             "max_abs_relative_diff_Q": float(vdf.relative_diff_Q.abs().max()),
             "max_abs_z_H": float(vdf.z_H.abs().max()),
             "max_abs_z_Q": float(vdf.z_Q.abs().max())},
        "simulation_convergence": conv_summary,
        "sensitivity": sens_summary,
        "elasticity_validation": aval,
    }
    for sc in pred.scenario.unique():
        sub = pred[pred.scenario == sc].sort_values("Nc")
        item = {"rows": int(len(sub)), "pi_total_first": float(sub.iloc[0].pi_total),
                "pi_total_last": float(sub.iloc[-1].pi_total),
                "beta_total_first": float(sub.iloc[0].beta_pi_total),
                "beta_total_last": float(sub.iloc[-1].beta_pi_total)}
        if sc.startswith("linked"):
            item.update({"suppression_total_unlinked_max": float(sub.suppression_total_unlinked.max()),
                         "suppression_total_unlinked_min": float(sub.suppression_total_unlinked.min()),
                         "suppression_total_neutral_max": float(sub.suppression_total_neutral.max()),
                         "suppression_total_neutral_min": float(sub.suppression_total_neutral.min()),
                         "suppression_co_unlinked_max": float(sub.suppression_co_unlinked.max()),
                         "suppression_ch_unlinked_max": float(sub.suppression_ch_unlinked.max()),
                         "max_sim_se_relative": float((sub.se_sim_pi_total/sub.sim_pi_total).max())})
        metrics.setdefault("scenarios", {})[sc] = item
    for kind in ("direct", "saturating"):
        b = budget[budget.bias_kind == kind].sort_values("Nc").reset_index(drop=True)
        metrics.setdefault("suppression_budget", {})[kind] = {
            "level_ok_points": int(b.level_ok_linked.sum()),
            "elasticity_ok_points": int(b.elasticity_ok_linked.sum()),
            "simultaneous_points": int(b.simultaneous_linked.sum()),
            "level_upper95_points": int(b.level_ok_upper95.sum()),
            "elasticity_interval_points": int(b.elasticity_ok_interval.sum()),
            "level_ranges": contig(b, "level_ok_linked"),
            "elasticity_ranges": contig(b, "elasticity_ok_linked"),
            "simultaneous_ranges": contig(b, "simultaneous_linked"),
            "required_level_suppression_max": float(b.required_level_suppression.max()),
            "required_profile_suppression_max": float(b.required_profile_suppression.max()),
            "required_profile_suppression_min": float(b.required_profile_suppression.min()),
            "required_profile_beta_min": float(b.required_profile_beta.min()),
            "required_profile_beta_max": float(b.required_profile_beta.max()),
            "actual_suppression_min": float(b.suppression_total.min()),
            "actual_suppression_max": float(b.suppression_total.max()),
            "max_abs_beta_relation_residual": float(b.beta_relation_residual.abs().max()),
            "max_abs_required_minus_actual_suppression": float((b.required_profile_suppression - b.suppression_total).abs().max()),
            "required_dS_low_at_S0_max": float(b.required_dS_dlogN_low_at_S0.max()),
            "required_dS_low_at_level_max": float(b.required_dS_dlogN_low_at_level.max()),
            "required_dS_low_at_S0_min": float(b.required_dS_dlogN_low_at_S0.min()),
            "required_dS_low_at_level_min": float(b.required_dS_dlogN_low_at_level.min()),
            "required_dS_low_at_S0_monotone_min": float(b.required_dS_dlogN_low_at_S0_monotone.min()),
            "required_dS_low_at_level_monotone_min": float(b.required_dS_dlogN_low_at_level_monotone.min()),
            "first_level_active_required_suppression": float(b[b.required_level_suppression>0].iloc[0].required_level_suppression),
            "max_upper95_suppression": float(b.suppression_total_hi.max()),
            "necessary_factor_first_active_vs_max_upper95": float(b[b.required_level_suppression>0].iloc[0].required_level_suppression / max(b.suppression_total_hi.max(),1e-300)),
            "necessary_factor_Nc1e8_vs_local_upper95": float(b[np.isclose(b.Nc,1e8)].required_level_suppression.iloc[0] / max(b[np.isclose(b.Nc,1e8)].suppression_total_hi.iloc[0],1e-300)),
            "necessary_factor_Nc1e8_vs_max_upper95": float(b[np.isclose(b.Nc,1e8)].required_level_suppression.iloc[0] / max(b.suppression_total_hi.max(),1e-300)),
            "necessary_s_eff_profile_max": float(b.necessary_s_eff_pi_co_bound_profile.max()),
            "necessary_s_eff_profile_max_Nc": float(b.loc[b.necessary_s_eff_pi_co_bound_profile.idxmax(), "Nc"]),
            "necessary_s_eff_profile_at_Nc1e6": float(b.loc[np.isclose(b.Nc,1e6), "necessary_s_eff_pi_co_bound_profile"].iloc[0]),
            "necessary_s_eff_profile_max_over_S0": float(b.necessary_s_eff_pi_co_bound_profile.max() / S0_PARAM),
            "necessary_s_eff_profile_at_Nc1e6_over_S0": float(b.loc[np.isclose(b.Nc,1e6), "necessary_s_eff_pi_co_bound_profile"].iloc[0] / S0_PARAM),
            "necessary_s_eff_level_at_Nc1e6": float(b.loc[np.isclose(b.Nc,1e6), "necessary_s_eff_pi_co_bound_level"].iloc[0]),
            "necessary_threshold_note": "necessary lower bound on s_eff from rigorous pi_co bound and T>=pi_co for the suppression profile; not sufficient and not a bound for mechanisms outside this additive class-transfer generator",
            "required_level_Nc1e8": float(b[np.isclose(b.Nc,1e8)].required_level_suppression.iloc[0]),
            "required_profile_Nc1e8": float(b[np.isclose(b.Nc,1e8)].required_profile_suppression.iloc[0]),
            "required_dS_at_level_Nc1e13": float(b.iloc[-1].required_dS_dlogN_low_at_level),
            "required_dS_at_level_Nc1e13_high": float(b.iloc[-1].required_dS_dlogN_high_at_level),
        }
    def san(o):
        if isinstance(o, dict): return {k: san(v) for k, v in o.items()}
        if isinstance(o, (pd.DataFrame,)): raise TypeError("unexpected DataFrame in metrics")
        if isinstance(o, (list, tuple, np.ndarray, pd.Series)): return [san(v) for v in o]
        if isinstance(o, (np.floating, float)) and not math.isfinite(float(o)): return None
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    metrics = san(metrics)
    (OUT / "stage3_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps({k:v for k,v in metrics.items() if k not in ("simulation_convergence",)}, indent=2)[:5000])

if __name__ == "__main__":
    main()
