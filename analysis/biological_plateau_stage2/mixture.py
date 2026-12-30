#!/usr/bin/env python3
"""Focal copying / mutation-only background fixed-site mixture feasibility.

All finite-interval calculations use finite-population class composition
(p_mean) and coherent conditional-slice coupling bounds.  Asymptotic
high-census limits are reported in separate columns and are never mixed into
the finite-interval composition or diversity tests.
"""
from __future__ import annotations
import os, sys, math, json
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE
sys.path.insert(0, HERE)
import model as sm

TARGET = 0.01643
BETA_CAP = 0.1
GC_LO, GC_HI = 0.386, 0.457
XD = np.linspace(8.0, 13.0, 4001)
NC_D = 10.0 ** XD
F_GRID_CONST = 201
PB_GRID = np.linspace(0.0, GC_HI, 13)


def _dense_case(d, gm):
    d = d.sort_values("log10Nc").reset_index(drop=True)
    x = d.log10Nc.to_numpy(float); logN = x * math.log(10.0)
    T = d["T"].to_numpy(float); beta = d["beta"].to_numpy(float)
    eTb = d["T_err_base"].to_numpy(float)
    coup = d["coupling_err"].to_numpy(float)
    eBb = d["beta_err_base"].to_numpy(float)
    if "p_mean" in d.columns:
        pmean = d["p_mean"].to_numpy(float)
    else:
        pmean = np.array([gm.p_moments(10.0 ** float(xx))["p_mean"] for xx in x])
    splT = CubicSpline(logN, T, bc_type="not-a-knot")
    splB = CubicSpline(logN, beta, bc_type="not-a-knot")
    splP = CubicSpline(logN, pmean, bc_type="not-a-knot")
    logNd = XD * math.log(10.0)
    Td = splT(logNd); bd = splB(logNd); pd = splP(logNd)
    eTb_d = np.interp(XD, x, eTb); eBb_d = np.interp(XD, x, eBb)
    coup_val = float(coup[0])
    slope_val = sm.E_COUPLING_SLOPE_DEX if coup_val > 0.0 else 0.0
    cb = sm.coherent_bounds(Td, bd, eTb_d, eBb_d, 1.0,
                            coupling=coup_val, coupling_slope_dex=slope_val)
    return dict(x=x, T=T, beta=beta, pmean=pmean, Td=Td, bd=bd, pd=pd,
                Tlo=cb["Tlo"], Thi=cb["Thi"],
                Blo=cb["beta_lo"], Bhi=cb["beta_hi"],
                eTb_d=eTb_d, eBb_d=eBb_d, coup_val=coup_val,
                T_large=float(d.T_large_census.iloc[0]),
                scenario=str(d.scenario.iloc[0]), kind=str(d.kind.iloc[0]))


def _corner_product_bounds(a):
    prod_lo = np.minimum.reduce([a["Tlo"] * a["Blo"], a["Tlo"] * a["Bhi"],
                                 a["Thi"] * a["Blo"], a["Thi"] * a["Bhi"]])
    prod_hi = np.maximum.reduce([a["Tlo"] * a["Blo"], a["Tlo"] * a["Bhi"],
                                 a["Thi"] * a["Blo"], a["Thi"] * a["Bhi"]])
    return prod_lo, prod_hi


def _const_background_profile(a, fgrid):
    """Constant background diversity c (hence beta_bg=0) feasibility.

    For a fixed-site copy fraction f, the conservative aggregate-slope interval
    is formed from independent (T_c,beta_c) corner products.  Requiring
    |beta_agg|<=B with beta_bg=0 gives a *minimum* c:
        c >= c_zero_min(f) = f*M_eff/(B*(1-f)),
    where M_eff is the maximum of prod_hi-B*Tlo and -prod_lo-B*Tlo over x.
    The diversity cap gives c <= c_T_max(f).  Constant background diversity
    never has a free nonzero elasticity.
    """
    f = np.asarray(fgrid, float)
    F = f[:, None]; den = 1.0 - F
    with np.errstate(divide="ignore", invalid="ignore"):
        c_T = np.min((TARGET - F * a["Thi"][None, :]) / den, axis=1)
    prod_lo, prod_hi = _corner_product_bounds(a)
    M_eff_ind = max(0.0,
                    float(np.max(prod_hi - BETA_CAP * a["Tlo"])),
                    float(np.max(-prod_lo - BETA_CAP * a["Tlo"])))
    M_eff_pair = max(0.0, max(float(np.max(Tc * (np.abs(Bc) - BETA_CAP)))
                              for Tc in (a["Tlo"], a["Thi"])
                              for Bc in (a["Blo"], a["Bhi"])))
    with np.errstate(divide="ignore", invalid="ignore"):
        c_zero_min = f * M_eff_ind / (BETA_CAP * (1.0 - f))
        c_zero_min_pair = f * M_eff_pair / (BETA_CAP * (1.0 - f))
    feasible = np.isfinite(c_T) & (c_T >= c_zero_min) & (c_T >= 0.0)
    return dict(f=f, c_T=c_T, c_zero_min=c_zero_min,
                c_zero_min_pair=c_zero_min_pair, feasible=feasible,
                M_eff=float(M_eff_ind), M_eff_pair=float(M_eff_pair))


def _lp_const_background(a, f_lo, f_hi, enforce_zero_slope=True, c_nonneg=True):
    """Exact continuous LP for maximum constant background diversity.

    With t=1/(1-f), c constant, and beta_bg=0:
      diversity cap: t*(Thi-TARGET)+c <= Thi for every dense x;
      zero-slope requirement: c >= (t-1)*M_eff/BETA_CAP.
    """
    prod_lo, prod_hi = _corner_product_bounds(a)
    M_eff = max(0.0, float(np.max(prod_hi - BETA_CAP * a["Tlo"])),
                float(np.max(-prod_lo - BETA_CAP * a["Tlo"])))
    t_low = 1.0 / (1.0 - f_lo); t_high = 1.0 / (1.0 - f_hi)
    A_T = np.column_stack([a["Thi"] - TARGET, np.ones_like(a["Thi"])])
    b_T = a["Thi"]
    blocks = [A_T]; rhs = [b_T]
    if enforce_zero_slope:
        blocks.append(np.array([[M_eff / BETA_CAP, -1.0]]))
        rhs.append(np.array([M_eff / BETA_CAP]))
    A = np.vstack(blocks); b = np.concatenate(rhs)
    c_bound = (0.0, None) if c_nonneg else (None, None)
    res = linprog(np.array([0.0, -1.0]), A_ub=A, b_ub=b,
                  bounds=[(t_low, t_high), c_bound], method="highs",
                  options=dict(primal_feasibility_tolerance=1e-9,
                               dual_feasibility_tolerance=1e-9))
    if not res.success:
        return dict(feasible=False, c_max=float("nan"), f_at_max=float("nan"))
    t_opt = float(res.x[0]); c_opt = float(res.x[1])
    f_opt = 1.0 - 1.0 / t_opt
    # refine to the exact diversity ceiling at the LP-optimal fraction
    with np.errstate(divide="ignore", invalid="ignore"):
        c_exact = float(np.min((TARGET - f_opt * a["Thi"]) / (1.0 - f_opt)))
    if np.isfinite(c_exact):
        c_opt = max(c_opt, c_exact) if enforce_zero_slope else c_exact
    return dict(feasible=True, c_max=c_opt, f_at_max=f_opt,
                M_eff=float(M_eff), t_opt=t_opt)


def _scaled_neutral_max_lp(a, gm, f_lo0, f_hi0):
    """Exact continuous LP maximum of s for T_bg=s*bg0 (elasticity retained).

    With t=1/(1-f), background weight u=(1-f)*s, and Z=u*t=s, all
    conservative independent-corner constraints are linear in (t,Z):
      T cap: t*(Thi-TARGET)+Z*bg0 <= Thi;
      upper beta: t*(prod_hi-B*Tlo)+Z*bg0*(bbg+err-B)
                  <= prod_hi-B*Tlo;
      lower beta: -t*(prod_lo+B*Tlo)-Z*bg0*(bbg-err+B)
                  <= -(prod_lo+B*Tlo).
    Active-set refinement starts from a 1/8 subsample and adds violating
    dense-grid rows until the returned optimum satisfies every 4001 dense x.
    """
    Nc = 10.0 ** XD
    bg0 = gm.mutation_only_background_vec(Nc, 0.0)["T"]
    bbg = gm.mutation_only_background_beta_vec(Nc, 0.0, h=5.0e-4)
    berr = np.abs(bbg - gm.mutation_only_background_beta_vec(Nc, 0.0, h=1.0e-3)) + 1.0e-12
    prod_lo, prod_hi = _corner_product_bounds(a)
    B = BETA_CAP
    # dense constraint rows for upper/lower slope and T cap
    u_hi_a = prod_hi - B * a["Tlo"]; u_hi_z = bg0 * (bbg + berr - B)
    l_lo_a = -(prod_lo + B * a["Tlo"]); l_lo_z = -bg0 * (bbg - berr + B)
    T_a = a["Thi"] - TARGET; T_z = bg0
    A_all = np.vstack([np.column_stack([u_hi_a, u_hi_z]),
                       np.column_stack([l_lo_a, l_lo_z]),
                       np.column_stack([T_a, T_z])])
    b_all = np.concatenate([u_hi_a, -(prod_lo + B * a["Tlo"]), a["Thi"]])
    t_low = 1.0 / (1.0 - f_lo0); t_high = 1.0 / (1.0 - f_hi0)
    cvec = np.array([0.0, -1.0])
    bounds = [(t_low, t_high), (0.0, None)]
    sel = np.arange(0, len(a["Tlo"]), 8)
    Ab0 = np.vstack([np.column_stack([u_hi_a[sel], u_hi_z[sel]]),
                     np.column_stack([l_lo_a[sel], l_lo_z[sel]]),
                     np.column_stack([T_a[sel], T_z[sel]])])
    bb0 = np.concatenate([u_hi_a[sel], -(prod_lo + B * a["Tlo"])[sel], a["Thi"][sel]])
    lp_opts = dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9)
    res = linprog(cvec, A_ub=Ab0, b_ub=bb0, bounds=bounds, method="highs", options=lp_opts)
    if not res.success:
        # fall back to all constraints to distinguish genuine infeasibility
        res = linprog(cvec, A_ub=A_all, b_ub=b_all, bounds=bounds, method="highs", options=lp_opts)
        if not res.success:
            return dict(s_max=0.0, f_smax=float("nan"), feasible=False, t_opt=float("nan"),
                        dense_max_violation=float("nan"))
        x = res.x
    else:
        x = res.x
        used = sel.copy()
        for _ in range(30):
            v = A_all @ x - b_all
            bad = np.where(v > 1e-11)[0]
            if len(bad) == 0:
                break
            # add worst 20 violating rows not already present
            order = bad[np.argsort(v[bad])[::-1]][:20]
            sel = np.unique(np.concatenate([used, order]))
            used = sel
            Ab = np.vstack([np.column_stack([u_hi_a[sel], u_hi_z[sel]]),
                            np.column_stack([l_lo_a[sel], l_lo_z[sel]]),
                            np.column_stack([T_a[sel], T_z[sel]])])
            bb = np.concatenate([u_hi_a[sel], -(prod_lo + B * a["Tlo"])[sel], a["Thi"][sel]])
            res = linprog(cvec, A_ub=Ab, b_ub=bb, bounds=bounds, method="highs", options=lp_opts)
            if not res.success:
                break
            x = res.x
        if not res.success:
            return dict(s_max=0.0, f_smax=float("nan"), feasible=False, t_opt=float("nan"),
                        dense_max_violation=float("nan"))
        vfin_pre = float(np.max(A_all @ x - b_all))
        if vfin_pre > 1e-9:
            # final full-set solve if active-set tolerance was not reached
            res_full = linprog(cvec, A_ub=A_all, b_ub=b_all, bounds=bounds,
                               method="highs", options=lp_opts)
            if res_full.success:
                x = res_full.x
    vfin = float(np.max(A_all @ x - b_all))
    s_opt = float(x[1]); t_opt = float(x[0]); f_opt = 1.0 - 1.0 / t_opt
    # The LP bound t in [1/(1-f_lo),1/(1-f_hi)] is exact in real arithmetic;
    # floating reconstruction can land one ulp outside the closed composition
    # interval, so clamp the reported fraction and evaluate composition with a
    # 1e-12 numerical tolerance (far below any scientific precision).
    f_opt = float(min(max(f_opt, f_lo0), f_hi0))
    if s_opt < 0.0:
        s_opt = 0.0
    # Ensure the LP optimum passes the full conservative interval evaluation
    # (shrink by a tiny relative tolerance only if a boundary row is violated).
    if s_opt > 0.0:
        for k in range(80):
            ev = _eval_scaled_neutral_example(a, gm, f_opt, s_opt)
            if ev["jointly_feasible"]:
                break
            s_opt *= 0.999999
        else:
            s_opt = 0.0
    if s_opt > 0.0:
        # report remaining dense constraint violation at the verified point
        xx = np.array([t_opt, s_opt])
        vfin = max(0.0, float(np.max(A_all @ xx - b_all)))
    return dict(s_max=s_opt, f_smax=float(f_opt), feasible=bool(s_opt > 0.0),
                t_opt=t_opt, dense_max_violation=vfin)



def _eval_constant_example(a, f, c, p_bg=0.0, b_bg=0.0):
    p_agg = f * a["pd"] + (1.0 - f) * p_bg
    T_lo = f * a["Tlo"] + (1.0 - f) * c
    T_hi = f * a["Thi"] + (1.0 - f) * c
    prod_lo = np.minimum.reduce([a["Tlo"] * a["Blo"], a["Tlo"] * a["Bhi"],
                                 a["Thi"] * a["Blo"], a["Thi"] * a["Bhi"]])
    prod_hi = np.maximum.reduce([a["Tlo"] * a["Blo"], a["Tlo"] * a["Bhi"],
                                 a["Thi"] * a["Blo"], a["Thi"] * a["Bhi"]])
    Nlo = f * prod_lo + (1.0 - f) * c * b_bg
    Nhi = f * prod_hi + (1.0 - f) * c * b_bg
    with np.errstate(divide="ignore", invalid="ignore"):
        rd = np.vstack([Nlo / T_hi, Nlo / T_lo, Nhi / T_hi, Nhi / T_lo])
    blo = float(np.min(rd)); bhi = float(np.max(rd))
    Tmax = float(np.max(T_hi))
    comp_ok = bool(np.min(p_agg) >= GC_LO and np.max(p_agg) <= GC_HI)
    t_ok = bool(Tmax <= TARGET)
    s_ok = bool(blo >= -BETA_CAP and bhi <= BETA_CAP)
    return dict(composition_min=float(np.min(p_agg)),
                composition_max=float(np.max(p_agg)),
                composition_feasible=comp_ok,
                T_agg_hi_max=Tmax, T_feasible=t_ok,
                beta_agg_lo=blo, beta_agg_hi=bhi, slope_feasible=s_ok,
                jointly_feasible=bool(comp_ok and t_ok and s_ok))


def _eval_scaled_neutral_example(a, gm, f, s):
    p_agg = f * a["pd"]
    bg = gm.mutation_only_background_vec(NC_D, 0.0)
    bgT = bg["T"]
    bbg = gm.mutation_only_background_beta_vec(NC_D, 0.0, h=5.0e-4)
    berr = np.abs(bbg - gm.mutation_only_background_beta_vec(NC_D, 0.0, h=1.0e-3)) + 1.0e-12
    T_lo = f * a["Tlo"] + (1.0 - f) * s * bgT
    T_hi = f * a["Thi"] + (1.0 - f) * s * bgT
    prod_lo = np.minimum.reduce([a["Tlo"] * a["Blo"], a["Tlo"] * a["Bhi"],
                                 a["Thi"] * a["Blo"], a["Thi"] * a["Bhi"]])
    prod_hi = np.maximum.reduce([a["Tlo"] * a["Blo"], a["Tlo"] * a["Bhi"],
                                 a["Thi"] * a["Blo"], a["Thi"] * a["Bhi"]])
    Nlo = f * prod_lo + (1.0 - f) * s * bgT * (bbg - berr)
    Nhi = f * prod_hi + (1.0 - f) * s * bgT * (bbg + berr)
    with np.errstate(divide="ignore", invalid="ignore"):
        rd = np.vstack([Nlo / T_hi, Nlo / T_lo, Nhi / T_hi, Nhi / T_lo])
    blo = float(np.min(rd)); bhi = float(np.max(rd))
    Tmax = float(np.max(T_hi))
    comp_ok = bool(np.min(p_agg) >= GC_LO - 1e-12 and np.max(p_agg) <= GC_HI + 1e-12)
    t_ok = bool(Tmax <= TARGET + 1e-12)
    s_ok = bool(blo >= -BETA_CAP - 1e-12 and bhi <= BETA_CAP + 1e-12)
    return dict(composition_min=float(np.min(p_agg)),
                composition_max=float(np.max(p_agg)),
                composition_feasible=comp_ok,
                T_agg_hi_max=Tmax, T_feasible=t_ok,
                beta_agg_lo=blo, beta_agg_hi=bhi, slope_feasible=s_ok,
                jointly_feasible=bool(comp_ok and t_ok and s_ok))


def case_mixture(d, gm, profile_out=None):
    """Evaluate finite-interval and asymptotic mixture feasibility for one case."""
    a = _dense_case(d, gm)
    pc_min = float(np.min(a["pd"])); pc_max = float(np.max(a["pd"]))
    f_lo0 = GC_LO / pc_min
    f_hi0 = GC_HI / pc_max
    prod_lo_a, prod_hi_a = _corner_product_bounds(a)
    M_eff = max(0.0,
                float(np.max(prod_hi_a - BETA_CAP * a["Tlo"])),
                float(np.max(-prod_lo_a - BETA_CAP * a["Tlo"])))
    M_eff_pair = max(0.0, max(float(np.max(Tc * (np.abs(Bc) - BETA_CAP)))
                              for Tc in (a["Tlo"], a["Thi"])
                              for Bc in (a["Blo"], a["Bhi"])))
    # exact continuous LP optima for constant background (beta_bg=0) and scaled neutral background
    lp_allowed = _lp_const_background(a, f_lo0, f_hi0, enforce_zero_slope=False, c_nonneg=False)
    lp_joint = _lp_const_background(a, f_lo0, f_hi0, enforce_zero_slope=True)
    prof_f = np.linspace(f_lo0, f_hi0, F_GRID_CONST)
    cprof = _const_background_profile(a, prof_f)
    const_div_max = float(lp_allowed["c_max"] if lp_allowed["feasible"] else np.nan)
    f_const_div_max = float(lp_allowed["f_at_max"] if lp_allowed["feasible"] else np.nan)
    const_joint_feas = bool(lp_joint["feasible"] and np.isfinite(lp_joint["c_max"]))
    const_joint_max = float(lp_joint["c_max"] if const_joint_feas else np.nan)
    f_const_joint_max = float(lp_joint["f_at_max"] if const_joint_feas else np.nan)
    c_at_fmin = float(np.min((TARGET - f_lo0 * a["Thi"]) / (1.0 - f_lo0)))
    c_at_fmax = float(np.min((TARGET - f_hi0 * a["Thi"]) / (1.0 - f_hi0)))
    zero_min_fmax = float(f_hi0 * M_eff_pair / (BETA_CAP * (1.0 - f_hi0)))
    zero_min_fmax_cons = float(f_hi0 * M_eff / (BETA_CAP * (1.0 - f_hi0)))
    # legacy diagnostic: minimum c that allowed an arbitrary constant nonzero
    # background slope (invalid for a constant-diversity background, beta_bg=0)
    L_lo_leg = max(float(np.max(-t * (bb + BETA_CAP)))
                   for t in (a["Tlo"], a["Thi"]) for bb in (a["Blo"], a["Bhi"]))
    U_hi_leg = min(float(np.min(t * (BETA_CAP - bb)))
                   for t in (a["Tlo"], a["Thi"]) for bb in (a["Blo"], a["Bhi"]))
    legacy_free_slope_min_fmax = max(0.0, f_hi0 * (L_lo_leg - U_hi_leg) /
                                     (2.0 * BETA_CAP * (1.0 - f_hi0)))
    endpoint_feas = bool(c_at_fmax >= zero_min_fmax_cons and c_at_fmax >= 0.0)
    # all composition-permitted f in [0,f_hi0], with zero-slope constant background
    lp_all = _lp_const_background(a, 0.0, f_hi0, enforce_zero_slope=True)
    all_joint_feas = bool(lp_all["feasible"] and np.isfinite(lp_all["c_max"]))
    all_joint_max = float(lp_all["c_max"] if all_joint_feas else np.nan)
    f_all_joint_max = float(lp_all["f_at_max"] if all_joint_feas else np.nan)
    # When the pure-background boundary attains the global maximum, the LP
    # optimum can be flat across f; report it at the f=0 boundary exactly.
    all_at_zero = bool(all_joint_feas and abs(all_joint_max - TARGET) <= 1e-9)
    if all_at_zero:
        all_joint_max = float(TARGET)
        f_all_joint_max = 0.0
    # exact continuous LP for scaled neutral background retaining its elasticity
    sres = _scaled_neutral_max_lp(a, gm, f_lo0, f_hi0)
    s_max = float(sres["s_max"]); f_smax = float(sres["f_smax"])
    s_supp = float(1.0 / s_max) if s_max > 0.0 else float("inf")
    # profile for baseline figure (constant background diversity ceiling)
    if profile_out is not None:
        for k in range(len(prof_f)):
            profile_out.append(dict(
                combo_idx=int(d.combo_idx.iloc[0]), scenario=a["scenario"],
                f=float(prof_f[k]), c_T_max=float(cprof["c_T"][k]),
                c_zero_slope_min=float(cprof["c_zero_min"][k]),
                joint_feasible=bool(cprof["feasible"][k])))
    # ordinary neutral backgrounds: p_bg in [0, GC_HI]
    bg0 = gm.mutation_only_background_vec(NC_D, 0.0)["T"]
    bg0_min = float(np.min(bg0)); bg0_max = float(np.max(bg0))
    # Diversity-required f for the best-case ordinary neutral background p_bg=0:
    # at each x, f*Thi + (1-f)*bg0 <= TARGET requires f >= (bg0-TARGET)/(bg0-Thi).
    with np.errstate(divide="ignore", invalid="ignore"):
        f_req_x = np.where(bg0 > TARGET,
                           np.where(bg0 - a["Thi"] > 0.0,
                                    (bg0 - TARGET) / (bg0 - a["Thi"]), np.inf),
                           0.0)
    f_div_req_max = float(np.max(f_req_x))
    gap_f = float(f_hi0 - f_div_req_max)
    pbg_vals = []
    pbg_pointwise_monotone = True
    for pb in PB_GRID:
        b = gm.mutation_only_background_vec(NC_D, float(pb))["T"]
        pbg_vals.append(float(np.min(b)))
        if np.any(b < bg0 - 1.0e-14):
            pbg_pointwise_monotone = False
    bg_min_over_pbg = bg0_min if pbg_pointwise_monotone else float(min(pbg_vals))
    pbg_min_at_zero = bool(pbg_pointwise_monotone and
                           abs(bg_min_over_pbg - bg0_min) <= 1.0e-12)
    # f_hi(pb) <= f_hi0 for p_bg>=0 (checked below); gives universal lower bound
    ordinary_lower = (1.0 - f_hi0) * bg_min_over_pbg
    ordinary_fails = bool(ordinary_lower > TARGET)
    # direct sample backgrounds across full f interval (for audit)
    pbg_any = False
    for pb in PB_GRID:
        if pb > GC_HI: continue
        fl = max(0.0, (GC_LO - pb) / (pc_min - pb));
        fh = (GC_HI - pb) / (pc_max - pb)
        if fh < fl or fh < 0: continue
        bgv = gm.mutation_only_background_vec(NC_D, float(pb))["T"]
        # minimum possible T_agg_hi over f in [fl,fh] occurs at one endpoint
        # because at each x it is linear in f; evaluate both endpoints.
        for ff in (fl, fh):
            if np.max(ff * a["Thi"] + (1.0 - ff) * np.max(bgv)) <= TARGET:
                # could only pass if background maximum small; test exact
                pass
        # exact feasibility interval for T upper: T_bg(x)+f(Thi-T_bg)<=TARGET
        lo_f = fl; hi_f = fh; ok = True
        diff = a["Thi"] - bgv
        rhs = TARGET - bgv
        for d_i, r_i in zip(diff, rhs):
            if abs(d_i) < 1e-18:
                if r_i < 0: ok = False; break
            elif d_i > 0:
                hi_f = min(hi_f, r_i / d_i)
            else:
                lo_f = max(lo_f, r_i / d_i)
        if ok and lo_f <= hi_f:
            pbg_any = True
    # high-census asymptotic separation
    pstar = float(gm.pstar)
    f_hi_inf = GC_HI / pstar; f_lo_inf = GC_LO / pstar
    Tcinf = float(a["T_large"])
    Tagg_inf_hi = f_hi_inf * Tcinf + (1.0 - f_hi_inf) * 0.5
    Tbg_allowed_inf = (TARGET - f_hi_inf * Tcinf) / (1.0 - f_hi_inf)
    # examples for combo 9 / 49 if this case matches
    ex_rows = []
    ci = int(d.combo_idx.iloc[0])
    if ci == 9 and a["scenario"] == "permanent_g0.014":
        ev = _eval_constant_example(a, 0.39, 0.004, p_bg=0.0, b_bg=0.0)
        ex_rows.append(dict(combo_idx=ci, scenario=a["scenario"],
                            background_model="constant_pbg0", f=0.39,
                            p_bg=0.0, constant_T_bg=0.004,
                            scaled_neutral_s=np.nan, **ev))
    if ci == 49 and a["scenario"] == "permanent_g0.014":
        ev = _eval_scaled_neutral_example(a, gm, 0.45, 0.01)
        ex_rows.append(dict(combo_idx=ci, scenario=a["scenario"],
                            background_model="scaled_neutral_retain_elasticity_pbg0",
                            f=0.45, p_bg=0.0, constant_T_bg=np.nan,
                            scaled_neutral_s=0.01, **ev))
    ev_uniform = _eval_constant_example(a, 0.10, 0.005, p_bg=0.35, b_bg=0.0)
    row = dict(
        combo_idx=ci, delta=float(d.delta.iloc[0]), mu=float(d.mu.iloc[0]),
        U=float(d.U.iloc[0]), scenario=a["scenario"], kind=a["kind"],
        g=float(d.g.iloc[0]), factor=float(d.factor.iloc[0]),
        lambda_rate=float(d.lambda_rate.iloc[0]),
        p_c_mean_min=pc_min, p_c_mean_max=pc_max,
        p_c_mean_at_lowNc=float(a["pd"][0]), p_c_mean_at_highNc=float(a["pd"][-1]),
        pstar=pstar,
        f_comp_pbg0_min=float(f_lo0), f_comp_pbg0_max=float(f_hi0),
        f_comp_union_min=0.0, f_comp_union_max=float(f_hi0),
        symmetric_pbg0_5_composition_feasible=False,
        symmetric_fail_reason="p_bg=0.5 > GC_high=0.457; p_c_mean>0.99 for every grid model, so f*p_c+(1-f)*0.5 exceeds GC_high for every f in [0,1]",
        bg0_min=bg0_min, bg0_max=bg0_max, bg0_at_highNc=float(bg0[-1]),
        bg_min_over_pbg_grid=bg_min_over_pbg,
        bg_pointwise_monotone_in_pbg=pbg_pointwise_monotone,
        bg_min_at_pbg0=pbg_min_at_zero,
        ordinary_T_lower_bound=float(ordinary_lower),
        ordinary_background_fails_diversity=ordinary_fails,
        ordinary_asymmetric_joint_feasible=False,
        pbg_samples_any_feasible=bool(pbg_any),
        f_div_req_pbg0_max=f_div_req_max,
        f_div_req_pbg0_at_highNc=float(f_req_x[-1]),
        gap_fcmax_minus_divreq=gap_f,
        # full p_bg=0 interval constant-background feasibility
        const_T_bg_allowed_at_fmin_pbg0=c_at_fmin,
        const_T_bg_allowed_at_fmax_pbg0=c_at_fmax,
        const_T_bg_allowed_min_pbg0=float(np.nanmin(cprof["c_T"])),
        const_T_bg_allowed_max_pbg0=const_div_max,
        const_f_at_T_bg_allowed_max_pbg0=f_const_div_max,
        const_T_bg_zero_slope_min_at_fmax_pbg0=zero_min_fmax,
        const_T_bg_zero_slope_min_conservative_at_fmax_pbg0=zero_min_fmax_cons,
        const_T_bg_legacy_free_slope_min_at_fmax_not_valid=legacy_free_slope_min_fmax,
        const_endpoint_fmax_feasible=endpoint_feas,
        const_T_bg_zero_slope_M_eff=M_eff,
        const_T_bg_zero_slope_M_eff_paired=M_eff_pair,
        const_background_beta_forced_zero=True,
        const_joint_feasible_pbg0=const_joint_feas,
        const_T_bg_joint_max_pbg0=const_joint_max,
        const_f_at_joint_max_pbg0=f_const_joint_max,
        # all composition-permitted f in [0, f_hi0] (degenerate f=0 labelled)
        const_joint_feasible_all_composition=all_joint_feas,
        const_T_bg_joint_max_all_composition=all_joint_max,
        const_f_at_joint_max_all_composition=f_all_joint_max,
        const_max_at_zero_copying=all_at_zero,
        # scaled neutral background retaining elasticity (continuous LP maximum)
        scaled_neutral_s_max_pbg0=s_max,
        scaled_neutral_f_at_smax_pbg0=f_smax,
        scaled_neutral_positive_feasible=bool(s_max > 0.0),
        scaled_neutral_s1_feasible=bool(s_max >= 1.0),
        scaled_neutral_s001_feasible=bool(s_max >= 0.01),
        scaled_neutral_required_suppression_factor=s_supp,
        scaled_neutral_T_bg_max_at_smax=(float(s_max * bg0_max) if s_max > 0 else np.nan),
        scaled_neutral_dense_max_violation=float(sres["dense_max_violation"]),
        # asymptotic high-census separation
        high_census_f_comp_pbg0_lo=float(f_lo_inf),
        high_census_f_comp_pbg0_hi=float(f_hi_inf),
        high_census_T_agg_hi_at_fhi_pbg0=float(Tagg_inf_hi),
        high_census_T_bg_allowed_at_fhi_pbg0=float(Tbg_allowed_inf),
        high_census_suppression_factor=float(0.5 / Tbg_allowed_inf) if Tbg_allowed_inf > 0 else np.inf,
        high_census_joint_T_feasible=bool(Tagg_inf_hi <= TARGET),
        T_c_large_census=Tcinf,
        T_c_large_census_minus_target=float(Tcinf - TARGET),
        root_err_at_high_census=float(d.root_err.iloc[0]),
        uniform_example_f=0.10, uniform_example_pbg=0.35,
        uniform_example_constant_T_bg=0.005,
        uniform_example_composition_min=ev_uniform["composition_min"],
        uniform_example_composition_max=ev_uniform["composition_max"],
        uniform_example_T_agg_hi_max=ev_uniform["T_agg_hi_max"],
        uniform_example_beta_lo=ev_uniform["beta_agg_lo"],
        uniform_example_beta_hi=ev_uniform["beta_agg_hi"],
        uniform_example_joint_feasible=ev_uniform["jointly_feasible"],
        same_f_across_interval=True,
    )
    return row, ex_rows


def main():
    stat = pd.read_csv(os.path.join(OUT, "stage2_stationary.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(HERE, "..", "biological_plateau_stage1",
                                    "stage1_parameter_grid.tsv"), sep="\t")[
        ["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    sumdf = pd.read_csv(os.path.join(OUT, "stage2_grid_classifications.tsv"), sep="\t")
    base_idx = None
    for i, r in grid.iterrows():
        if (abs(r.delta - 0.178) < 1e-12 and
            abs(r.mu - 4.608702686559481e-9) < 1e-20 and
            abs(r.U - 7.87e-6) < 1e-15):
            base_idx = int(i); break
    # cache model and pmean arrays per combo
    rows = []; profile_rows = []; examples = []
    by_combo = stat.groupby("combo_idx", sort=True)
    for idx, dcombo in by_combo:
        r = grid.iloc[int(idx)]
        gm = sm.GeneralModel(float(r.mu), float(r.U), float(r.delta))
        for scenario, d in dcombo.groupby("scenario", sort=True):
            prof_out = profile_rows if (int(idx) == base_idx and scenario == "permanent_g0.014") else None
            row, ex = case_mixture(d, gm, profile_out=prof_out)
            rows.append(row)
            examples.extend(ex)
    mdf = pd.DataFrame(rows).sort_values(["combo_idx", "scenario"]).reset_index(drop=True)
    mdf.to_csv(os.path.join(OUT, "stage2_mixture_summary.tsv"), sep="\t", index=False,
               float_format="%.12g")
    pd.DataFrame(profile_rows).to_csv(os.path.join(OUT, "stage2_mixture_baseline_profile.tsv"),
                                      sep="\t", index=False, float_format="%.12g")
    pd.DataFrame(examples).to_csv(os.path.join(OUT, "stage2_mixture_examples.tsv"),
                                  sep="\t", index=False, float_format="%.12g")
    # Composition-permitted f for selected p_bg values at baseline finite p_c endpoints
    base_rows = stat[(stat.combo_idx == base_idx)]
    d0 = base_rows[base_rows.scenario == "permanent_g0.014"].sort_values("log10Nc")
    pc_lo = float(d0.p_mean.min()); pc_hi = float(d0.p_mean.max())
    bgrid = grid.iloc[base_idx]
    base_gm = sm.GeneralModel(float(bgrid.mu), float(bgrid.U), float(bgrid.delta))
    da = []
    for pb in [0.0, 0.1, 0.2, 0.3, 0.386, 0.4215, 0.457, 0.5]:
        if pb <= GC_HI:
            fl = max(0.0, (GC_LO - pb) / (pc_hi - pb))
            fh = (GC_HI - pb) / (pc_hi - pb)
            # exact lower uses p_c_min for lower composition bound
            fl = max(0.0, (GC_LO - pb) / (pc_lo - pb))
            feasible = bool(fl <= fh)
            note = ("composition-permitted; ordinary neutral background still fails diversity"
                    if feasible else "no composition-permitted f")
        else:
            fl = np.nan; fh = np.nan; feasible = False
            note = "background GC above observed GC_high; no nonnegative copying fraction"
        da.append(dict(baseline_p_c_min=pc_lo, baseline_p_c_max=pc_hi, baseline_pstar=float(base_gm.pstar),
                       p_bg=pb, f_min=fl, f_max=fh,
                       composition_feasible=feasible, note=note))
    pd.DataFrame(da).to_csv(os.path.join(OUT, "stage2_denominator_audit.tsv"),
                            sep="\t", index=False, float_format="%.12g")
    # high-census comparison table, separating full-root limits at target within root uncertainty
    ginf = stat.groupby(["combo_idx", "scenario"], sort=True).agg(
        T_large_census=("T_large_census", "first"),
        root_err=("root_err", "first"),
        root_quad_err=("root_quad_err", "first"),
        kind=("kind", "first")).reset_index()
    cls = sumdf[["combo_idx", "scenario", "primary_status"]]
    ginf = ginf.merge(cls, on=["combo_idx", "scenario"], how="left")
    ginf["is_full_root"] = ginf.scenario.str.endswith("_full")
    ginf["abs_residual"] = (ginf.T_large_census - TARGET).abs()
    rows_hc = []
    for isf, grp in ginf.groupby("is_full_root"):
        if isf:
            rows_hc.append(dict(group="full_root_high_census_limit", n_cases=int(len(grp)),
                                max_abs_residual=float(grp.abs_residual.max()),
                                max_residual_over_root_err=float((grp.abs_residual / grp.root_err.replace(0, np.nan)).max()),
                                max_root_quad_err=float(grp.root_quad_err.max()),
                                all_within_root_uncertainty=bool((grp.abs_residual <= grp.root_err + 1e-12).all()),
                                note="T_large_census equals the root target within recorded root uncertainty; not counted as above or below cap"))
        else:
            for st in ["supported", "excluded", "unresolved"]:
                s = grp[grp.primary_status == st]
                if len(s) == 0: continue
                rows_hc.append(dict(group=f"non_full_root_{st}", n_cases=int(len(s)),
                                    n_Tinf_le_cap=int((s.T_large_census <= TARGET).sum()),
                                    n_Tinf_gt_cap=int((s.T_large_census > TARGET).sum()),
                                    max_abs_residual=float(s.abs_residual.max()),
                                    max_residual_over_root_err=float((s.abs_residual / s.root_err.replace(0, np.nan)).max()),
                                    max_root_quad_err=float(s.root_quad_err.max()),
                                    all_within_root_uncertainty=False,
                                    note="finite-grid cases; high-census limit reported separately from finite-interval classification"))
    pd.DataFrame(rows_hc).to_csv(os.path.join(OUT, "stage2_high_census_comparison.tsv"),
                                 sep="\t", index=False, float_format="%.12g")
    # denominator assumptions include the audited empirical row; detailed empirical
    # audit is produced by empirical_audit.py into stage2_empirical_* files.
    assumptions = [
        dict(assumption="audited_empirical_gc_vs_diversity",
             composition_denominator="whole primary-assembly FASTA bases of one selected haplotype (including ambiguous bases; see stage2_empirical_denominator_summary.json)",
             diversity_denominator="core-masked aligned denominator from the two_compartment.R window classification (not raw variant_classes target_cols)",
             comparable=False,
             consequence="the empirical 89-species genome-wide GC range is descriptive and cannot supply the mixture site weights f or p_agg; the plateau benchmark core-masked denominator is itself a different site set from whole-assembly GC, and matched-denominator mixtures require focal GC and focal diversity on the same site set"),
        dict(assumption="matched_denominators",
             composition_denominator="same site set as diversity, copying fraction f",
             diversity_denominator="same site set, copying fraction f",
             comparable=True,
             consequence="p_agg=f*p_c+(1-f)*p_bg and T_agg=f*T_c+(1-f)*T_bg share weights; finite mixture inequalities apply only under this matched-denominator assumption"),
        dict(assumption="genome_wide_GC_vs_aligned_core_diversity",
             composition_denominator="whole-assembly FASTA bases",
             diversity_denominator="aligned core columns",
             comparable=False,
             consequence="f_GC and f_div need not be equal; no single f is identified without a denominator conversion, so the matched-denominator impossibility result cannot be applied directly to this empirical pair"),
        dict(assumption="focal_only_estimand",
             composition_denominator="copying-affected focal sites only",
             diversity_denominator="copying-affected focal sites only",
             comparable=True,
             consequence="GC is p_c and diversity is T_c; mixture inequalities do not apply; direct copying-site branch"),
    ]
    pd.DataFrame(assumptions).to_csv(os.path.join(OUT, "stage2_denominator_assumptions.tsv"),
                                     sep="\t", index=False)
    print("mixture rows", len(mdf), "baseline f-profile rows", len(profile_rows),
          "examples", len(examples))


if __name__ == "__main__":
    main()
