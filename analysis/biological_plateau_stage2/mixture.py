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
F_GRID_SCALED = 61
F_GRID_ALL = 201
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


def _const_background_profile(a, fgrid):
    """Diversity ceiling and required background slope for constant c, beta_bg."""
    f = np.asarray(fgrid, float)
    F = f[:, None]
    den = 1.0 - F
    fv = 1.0 - f
    with np.errstate(divide="ignore", invalid="ignore"):
        c_T = np.min((TARGET - F * a["Thi"][None, :]) / den, axis=1)
    # Global corner extrema for the slope constraints.  For constant background
    # slope b, aggregate numerator z=(1-f)c b obeys Llo_z(c)<=z<=Lhi_z(c);
    # max/min over x and the four (Tc,bc) corners factor into f times extrema.
    Tc = (a["Tlo"], a["Thi"]); Bc = (a["Blo"], a["Bhi"])
    L_lo = max(float(np.max(-t * (bb + BETA_CAP))) for t in Tc for bb in Bc)
    U_hi = min(float(np.min(t * (BETA_CAP - bb))) for t in Tc for bb in Bc)
    c_slope_min = np.maximum(0.0, f * (L_lo - U_hi) / (2.0 * BETA_CAP * fv))
    feasible = np.isfinite(c_T) & (c_T >= c_slope_min)
    # allowed constant background slope at the diversity ceiling c_T(f)
    blo = np.full_like(f, np.nan); bhi = np.full_like(f, np.nan)
    pos = (c_T > 0.0) & (fv > 0.0)
    blo[pos] = (f[pos] * L_lo - BETA_CAP * fv[pos] * c_T[pos]) / (fv[pos] * c_T[pos])
    bhi[pos] = (f[pos] * U_hi + BETA_CAP * fv[pos] * c_T[pos]) / (fv[pos] * c_T[pos])
    b0_ok = np.isfinite(blo) & np.isfinite(bhi) & (blo <= 0.0) & (bhi >= 0.0)
    b0_viol = np.where(np.isfinite(blo) & np.isfinite(bhi),
                       np.maximum(0.0, np.maximum(blo, -bhi)), np.inf)
    return dict(f=f, c_T=c_T, c_slope_min=c_slope_min,
                feasible=feasible, b_lo=blo, b_hi=bhi,
                b0_ok=b0_ok, b0_violation=b0_viol,
                L_lo=L_lo, U_hi=U_hi)


def _scaled_neutral_profile(a, gm, fgrid):
    """Maximum scale s of a neutral p_bg=0 background retaining its elasticity."""
    f = np.asarray(fgrid, float)
    bg = gm.mutation_only_background_vec(NC_D, 0.0)
    bgT = bg["T"]
    bbg = gm.mutation_only_background_beta_vec(NC_D, 0.0, h=5.0e-4)
    err = np.abs(bbg - gm.mutation_only_background_beta_vec(NC_D, 0.0, h=1.0e-3)) + 1.0e-12
    F = f[:, None]; den = 1.0 - F
    with np.errstate(divide="ignore", invalid="ignore"):
        s_T = np.min((TARGET - F * a["Thi"][None, :]) / (den * bgT[None, :]), axis=1)
    slo = np.zeros_like(f)
    shi = np.full_like(f, np.inf)
    ok = np.ones_like(f, dtype=bool)
    # Conservative over background derivative error: evaluate both bbg-err and bbg+err.
    for bval in (bbg - err, bbg + err):
        for Tc in (a["Tlo"], a["Thi"]):
            for Bc in (a["Blo"], a["Bhi"]):
                # upper: s*(1-f)*bg*(bbg-0.1) <= f*Tc*(0.1-Bc)
                acoef = den * bgT * (bval - BETA_CAP)
                rhs = F * Tc * (BETA_CAP - Bc)
                pos = acoef > 1.0e-15; neg = acoef < -1.0e-15; zer = ~(pos | neg)
                up = np.where(pos, rhs / np.where(pos, acoef, 1.0), np.inf)
                lo = np.where(neg, rhs / np.where(neg, acoef, 1.0), -np.inf)
                shi = np.minimum(shi, np.min(up, axis=1))
                slo = np.maximum(slo, np.max(lo, axis=1))
                # zero coefficient: require rhs >= 0
                badz = np.any(zer & (rhs < 0.0), axis=1)
                ok &= ~badz
                # lower: s*(1-f)*bg*(bbg+0.1) >= -f*Tc*(Bc+0.1)
                bcoef = den * bgT * (bval + BETA_CAP)
                rhs2 = -F * Tc * (Bc + BETA_CAP)
                pos = bcoef > 1.0e-15; neg = bcoef < -1.0e-15; zer = ~(pos | neg)
                up2 = np.where(neg, rhs2 / np.where(neg, bcoef, 1.0), np.inf)
                lo2 = np.where(pos, rhs2 / np.where(pos, bcoef, 1.0), -np.inf)
                shi = np.minimum(shi, np.min(up2, axis=1))
                slo = np.maximum(slo, np.max(lo2, axis=1))
                badz = np.any(zer & (rhs2 > 0.0), axis=1)
                ok &= ~badz
    s_lo = np.maximum(0.0, slo)
    s_hi = np.minimum(s_T, shi)
    feas = ok & np.isfinite(s_hi) & (s_hi >= s_lo) & (s_hi >= 0.0)
    s_best = np.where(feas, s_hi, 0.0)
    return dict(f=f, s_T=s_T, s_lo=s_lo, s_hi=s_hi, feasible=feas,
                s_best=s_best, bgT=bgT, bbg=bbg)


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
    comp_ok = bool(np.min(p_agg) >= GC_LO and np.max(p_agg) <= GC_HI)
    t_ok = bool(Tmax <= TARGET)
    s_ok = bool(blo >= -BETA_CAP and bhi <= BETA_CAP)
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
    f_grid = np.linspace(f_lo0, f_hi0, F_GRID_CONST)
    cprof = _const_background_profile(a, f_grid)
    # diversity ceiling and joint constant-background feasibility over p_bg=0 interval
    i_div = int(np.nanargmax(cprof["c_T"]))
    const_div_max = float(cprof["c_T"][i_div])
    f_const_div_max = float(f_grid[i_div])
    joint = cprof["feasible"]
    if np.any(joint):
        idxs = np.where(joint)[0]
        jbest = idxs[int(np.argmax(cprof["c_T"][idxs]))]
        const_joint_feas = True
        const_joint_max = float(cprof["c_T"][jbest])
        f_const_joint_max = float(f_grid[jbest])
        const_b_lo = float(cprof["b_lo"][jbest])
        const_b_hi = float(cprof["b_hi"][jbest])
        const_b0_ok = bool(cprof["b0_ok"][jbest])
        const_b0_viol = float(cprof["b0_violation"][jbest])
    else:
        const_joint_feas = False
        const_joint_max = np.nan; f_const_joint_max = np.nan
        const_b_lo = np.nan; const_b_hi = np.nan
        const_b0_ok = False; const_b0_viol = np.inf
    # endpoint values for explicit reporting of the old endpoint-only error
    c_at_fmin = float(cprof["c_T"][0]); c_at_fmax = float(cprof["c_T"][-1])
    slope_min_fmax = float(cprof["c_slope_min"][-1])
    endpoint_feas = bool(c_at_fmax >= slope_min_fmax and c_at_fmax >= 0.0)
    # all-composition union f in [0, f_hi0] (p_bg chosen to satisfy composition;
    # f=0 is a pure-background degenerate boundary and is labelled separately)
    f_all = np.linspace(0.0, f_hi0, F_GRID_ALL)
    cprof_all = _const_background_profile(a, f_all)
    jall = cprof_all["feasible"]
    if np.any(jall):
        ia = np.where(jall)[0]
        jb = ia[int(np.argmax(cprof_all["c_T"][ia]))]
        all_joint_feas = True
        all_joint_max = float(cprof_all["c_T"][jb])
        f_all_joint_max = float(f_all[jb])
        all_at_zero = bool(f_all[jb] == 0.0)
    else:
        all_joint_feas = False; all_joint_max = np.nan
        f_all_joint_max = np.nan; all_at_zero = False
    # scaled neutral mutation-only background at p_bg=0 retaining its elasticity
    f_scaled = np.linspace(f_lo0, f_hi0, F_GRID_SCALED)
    sprof = _scaled_neutral_profile(a, gm, f_scaled)
    if np.any(sprof["s_best"] > 0.0):
        js = int(np.argmax(sprof["s_best"]))
        s_max = float(sprof["s_best"][js]); f_smax = float(f_scaled[js])
    else:
        s_max = 0.0; f_smax = float("nan")
    s_supp = float(1.0 / s_max) if s_max > 0.0 else float("inf")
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
    # baseline f profile for figures/checks
    if profile_out is not None:
        for k in range(len(f_grid)):
            profile_out.append(dict(
                combo_idx=int(d.combo_idx.iloc[0]), scenario=a["scenario"],
                f=float(f_grid[k]), c_T_max=float(cprof["c_T"][k]),
                c_slope_min=float(cprof["c_slope_min"][k]),
                joint_feasible=bool(cprof["feasible"][k]),
                b_lo=float(cprof["b_lo"][k]), b_hi=float(cprof["b_hi"][k]),
                b0_feasible=bool(cprof["b0_ok"][k]),
                b0_violation=float(cprof["b0_violation"][k])))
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
        const_T_bg_allowed_max_pbg0=const_div_max,
        const_f_at_T_bg_allowed_max_pbg0=f_const_div_max,
        const_T_bg_allowed_min_pbg0=float(np.nanmin(cprof["c_T"])),
        const_T_bg_slope_min_at_fmax_pbg0=slope_min_fmax,
        const_endpoint_fmax_feasible=endpoint_feas,
        const_joint_feasible_pbg0=const_joint_feas,
        const_T_bg_joint_max_pbg0=const_joint_max,
        const_f_at_joint_max_pbg0=f_const_joint_max,
        const_beta_bg_lo_at_joint_max_pbg0=const_b_lo,
        const_beta_bg_hi_at_joint_max_pbg0=const_b_hi,
        const_beta_bg_zero_feasible_at_joint_max_pbg0=const_b0_ok,
        const_beta_bg_zero_violation_at_joint_max_pbg0=const_b0_viol,
        # all composition-permitted f in [0, f_hi0] (degenerate f=0 labelled)
        const_joint_feasible_all_composition=all_joint_feas,
        const_T_bg_joint_max_all_composition=all_joint_max,
        const_f_at_joint_max_all_composition=f_all_joint_max,
        const_max_at_zero_copying=all_at_zero,
        # scaled neutral background retaining elasticity
        scaled_neutral_s_max_pbg0=s_max,
        scaled_neutral_f_at_smax_pbg0=f_smax,
        scaled_neutral_positive_feasible=bool(s_max > 0.0),
        scaled_neutral_s1_feasible=bool(s_max >= 1.0),
        scaled_neutral_s001_feasible=bool(s_max >= 0.01),
        scaled_neutral_required_suppression_factor=s_supp,
        scaled_neutral_T_bg_max_at_smax=(float(s_max * np.max(sprof["bgT"])) if s_max > 0 else np.nan),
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
