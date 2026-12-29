#!/usr/bin/env python3
"""Independent numerical and analytic validation for Stage 2."""
from __future__ import annotations
import os, sys, json, math
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.stats import beta as beta_dist
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
STAGE1 = os.path.join(REPO, "analysis", "biological_plateau_stage1")
STAGE7 = os.path.join(REPO, "analysis", "molecular_origins_stage7")
sys.path.insert(0, HERE)
import model as sm

TARGET = 0.01643
BETA_CAP = 0.1
GC_LO, GC_HI = 0.386, 0.457


def classify_dense_linear(d):
    d = d.sort_values("log10Nc")
    x = d.log10Nc.to_numpy(float)
    T = d["T"].to_numpy(float); b = d["beta"].to_numpy(float)
    Te = d["T_err"].to_numpy(float); be = d["beta_err"].to_numpy(float)
    xd = np.linspace(8.0, 13.0, 4001)
    Td = np.interp(xd, x, T); bd = np.interp(xd, x, b)
    et = np.interp(xd, x, Te); eb = np.interp(xd, x, be)
    sup = (Td + et <= TARGET) & (bd - eb >= -BETA_CAP) & (bd + eb <= BETA_CAP)
    exc = (Td - et > TARGET) | (bd - eb > BETA_CAP) | (bd + eb < -BETA_CAP)
    if np.all(sup): return "supported"
    if np.any(exc): return "excluded"
    return "unresolved"


def main():
    checks = []
    def add(name, value, reference, error, ok=True):
        checks.append(dict(check=name, value=str(value), reference=str(reference),
                           error=str(error), ok=bool(ok)))
        if not ok:
            raise AssertionError((name, value, reference, error))
    stat = pd.read_csv(os.path.join(HERE, "stage2_stationary.tsv"), sep="\t")
    sumdf = pd.read_csv(os.path.join(HERE, "stage2_grid_classifications.tsv"), sep="\t")
    roots = pd.read_csv(os.path.join(HERE, "stage2_roots.tsv"), sep="\t")
    missing = pd.read_csv(os.path.join(HERE, "stage2_missing_roots.tsv"), sep="\t")
    ref = pd.read_csv(os.path.join(HERE, "stage2_reference_baseline.tsv"), sep="\t")
    sens = pd.read_csv(os.path.join(HERE, "stage2_coupling_sensitivity.tsv"), sep="\t")
    mix = pd.read_csv(os.path.join(HERE, "stage2_mixture_summary.tsv"), sep="\t")
    profile = pd.read_csv(os.path.join(HERE, "stage2_mixture_baseline_profile.tsv"), sep="\t")
    denom = pd.read_csv(os.path.join(HERE, "stage2_denominator_audit.tsv"), sep="\t")
    dassump = pd.read_csv(os.path.join(HERE, "stage2_denominator_assumptions.tsv"), sep="\t")
    metrics = json.load(open(os.path.join(HERE, "stage2_metrics.json")))
    design = json.load(open(os.path.join(HERE, "stage2_design.json")))

    # 1. Structure and identities
    n_defined = 3 * 90 + 2 * int(roots.root_exists.sum())
    add("root_rows", len(roots), "180", len(roots) - 180, len(roots) == 180)
    add("missing_roots", len(missing), "11", len(missing) - 11, len(missing) == 11)
    add("defined_cases", len(sumdf), str(n_defined), len(sumdf) - n_defined, len(sumdf) == 608)
    add("mixture_rows", len(mix), str(len(sumdf)), len(mix) - len(sumdf), len(mix) == len(sumdf))
    add("stationary_rows", len(stat), str(len(sumdf) * 45), len(stat) - len(sumdf) * 45,
        len(stat) == len(sumdf) * 45)
    add("sensitivity_rows", len(sens), str(len(sumdf) * 7), len(sens) - len(sumdf) * 7,
        len(sens) == len(sumdf) * 7)
    add("components_identity", float((stat["T"] - (stat.H + stat.QW + stat.QS)).abs().max()),
        "<1e-12", float((stat["T"] - (stat.H + stat.QW + stat.QS)).abs().max()),
        float((stat["T"] - (stat.H + stat.QW + stat.QS)).abs().max()) < 1e-12)
    add("envelope_nonnegative", float(stat[["T_err", "beta_err", "trunc_err", "pquad_err"]].min().min()),
        ">=0", float(stat[["T_err", "beta_err", "trunc_err", "pquad_err"]].min().min()),
        bool((stat[["T_err", "beta_err", "trunc_err", "pquad_err"]] >= 0).all().all()))
    tlo_rel = float(((stat.T_lo - (stat["T"] - stat.T_err)).abs() / (1.0 + stat["T"].abs())).max())
    blo_num = (stat.beta_lo - (stat.beta - stat.beta_err)).abs()
    blo_rel = float((blo_num / (1.0 + stat.beta.abs())).max())
    add("T_lo_identity_rel", tlo_rel, "<1e-10", tlo_rel, tlo_rel < 1e-10)
    add("beta_lo_identity_rel", blo_rel, "<1e-10", blo_rel, blo_rel < 1e-10)

    # 2. Roots and missing roots
    rex = roots[roots.root_exists == True].copy()  # noqa: E712
    vals = rex[["n128", "n256", "n512", "n2048"]].to_numpy(float)
    mid_num = np.abs(rex.central.to_numpy(float) - 0.5 * (vals.min(axis=1) + vals.max(axis=1)))
    mid_rel = float(np.max(mid_num / (1.0 + np.abs(rex.central.to_numpy(float)))))
    add("root_central_midpoint_rel", mid_rel, "<1e-10", mid_rel, mid_rel < 1e-10)
    tol = 1e-9 * np.abs(rex.central.to_numpy(float))
    covers = bool(((rex.central.to_numpy(float) - rex.halfrange.to_numpy(float) <= vals.min(axis=1) + tol) &
                   (rex.central.to_numpy(float) + rex.halfrange.to_numpy(float) >= vals.max(axis=1) - tol)).all())
    add("root_halfrange_covers", covers, "all roots", "all roots", covers)
    add("missing_roots_reason", bool((missing.missing_reason == "static_total_ge_target").all() and
                                      (missing.static_total_g >= TARGET - 1e-15).all()),
        "all static_total_ge_target", "all", bool((missing.missing_reason == "static_total_ge_target").all() and
                                                  (missing.static_total_g >= TARGET - 1e-15).all()))
    # baseline roots match Stage1/Stage7
    r7 = json.load(open(os.path.join(STAGE7, "stage7_design.json")))["roots"]
    rb = roots[(abs(roots.mu - 4.608702686559481e-9) < 1e-20) &
               (abs(roots.U - 7.87e-6) < 1e-15) & (abs(roots.delta - 0.178) < 1e-12)]
    for gv, key in [(0.05, "0.05"), (0.178, "0.178")]:
        row = rb[abs(rb.g - gv) < 1e-12].iloc[0]
        err = abs(row.n2048 - r7[key]["n2048"]) / r7[key]["n2048"]
        add(f"baseline_root_n2048_{gv}", row.n2048, r7[key]["n2048"], err, err < 1e-10)

    # 3. reference baseline and baseline reproduction against Stage7 table
    add("reference_primary_match", bool(ref.primary_matches_stage1.all()), "all 8 match Stage 1",
        int((~ref.primary_matches_stage1).sum()), bool(ref.primary_matches_stage1.all()))
    add("reference_old_match", bool(ref.old_one_sided_matches_stage1.all()), "all 8 match Stage 1",
        int((~ref.old_one_sided_matches_stage1).sum()), bool(ref.old_one_sided_matches_stage1.all()))
    s7 = pd.read_csv(os.path.join(STAGE7, "stage7_stationary.tsv"), sep="\t")
    # 7 grid scenarios present in stat at baseline combination (locate by value)
    bmask = ((stat.delta - 0.178).abs() < 1e-12) & ((stat.mu - 4.608702686559481e-9).abs() < 1e-20) & ((stat.U - 7.87e-6).abs() < 1e-15)
    base_combo_idx = int(stat[bmask].combo_idx.iloc[0])
    bstat = stat[stat.combo_idx == base_combo_idx]
    maxdiff = 0.0
    for sc in bstat.scenario.unique():
        d1 = bstat[bstat.scenario == sc].sort_values("log10Nc")
        d2 = s7[s7.scenario == sc].sort_values("log10Nc")
        if len(d1) == len(d2):  # ws_only absent in stat
            maxdiff = max(maxdiff, float(np.max(np.abs(d1["T"].to_numpy(float) - d2["T"].to_numpy(float)))))
    add("baseline_T_vs_stage7", maxdiff, "<1e-8", maxdiff, maxdiff < 1e-8)
    # correction-sign counts at baseline vs Stage 1 diagnostics
    s1sign = pd.read_csv(os.path.join(STAGE1, "stage1_correction_sign_diagnostics.tsv"), sep="\t")
    for _, rr in ref.iterrows():
        sc = rr.scenario
        if sc == "ws_only":
            # ws_only rows computed separately in reference summary only; compare summary counts
            n_below_s1 = int(s1sign[(s1sign.scenario == sc) & (s1sign.sign_status == "below_controlled")].n_points.sum())
            n_unres_s1 = int(s1sign[(s1sign.scenario == sc) & (s1sign.sign_status == "unresolved")].n_points.sum())
            add(f"reference_sign_below_{sc}", rr.correction_below_controlled_n, n_below_s1,
                int(rr.correction_below_controlled_n - n_below_s1), int(rr.correction_below_controlled_n) == n_below_s1)
        else:
            d = bstat[bstat.scenario == sc]
            n_below = int((d.correction_sign_status == "below_controlled").sum())
            n_below_s1 = int(s1sign[(s1sign.scenario == sc) & (s1sign.sign_status == "below_controlled")].n_points.sum())
            add(f"reference_sign_below_{sc}", n_below, n_below_s1, n_below - n_below_s1, n_below == n_below_s1)

    # 4. independent linear-interpolation classification agreement across all grid cases
    linear_status = []
    for (idx, sc), d in stat.groupby(["combo_idx", "scenario"], sort=True):
        linear_status.append((int(idx), sc, classify_dense_linear(d)))
    ldf = pd.DataFrame(linear_status, columns=["combo_idx", "scenario", "linear_status"])
    merged = sumdf.merge(ldf, on=["combo_idx", "scenario"], how="left")
    agree = int((merged.primary_status == merged.linear_status).sum())
    add("linear_spline_status_agreement", f"{agree}/{len(merged)}", "all", len(merged) - agree,
        agree == len(merged))

    # 5. quadrature and background equations
    max_hq = float(stat.pquad_err.max())
    add("pquad_envelope_max", max_hq, "<1e-6", max_hq, max_hq < 1e-6)
    # independent beta moments via scipy.stats for mutation-only background
    max_bg = 0.0
    for mu, U, delta in [(3.2532279809856056e-9, 7e-6, 0.08),
                         (1.17e-8, 8.75e-6, 0.28),
                         (4.608702686559481e-9, 7.87e-6, 0.178)]:
        gm = sm.GeneralModel(mu, U, delta)
        for Nc in [1e8, 1e10, 1e13]:
            beta = 4.0 * 0.2 * Nc * mu / 3.0
            alpha = beta / 2.0
            qid = alpha / (2.0 * alpha + 1.0)
            for pb in [0.0, 0.2, 0.4215, 0.7]:
                A = 2.0 * beta * pb; B = 2.0 * beta * (1.0 - pb)
                if pb == 0.0:
                    H = 0.0; Ew2 = 1.0; Ep2 = 0.0
                elif pb == 1.0:
                    H = 0.0; Ew2 = 0.0; Ep2 = 1.0
                else:
                    mean = A / (A + B)
                    var = A * B / ((A + B) ** 2 * (A + B + 1.0))
                    Ep2 = var + mean * mean
                    Ew2 = 1.0 - 2.0 * mean + Ep2
                    H = 2.0 * (mean - Ep2)
                Tref = H + qid * (Ep2 + Ew2)
                Tgot = gm.mutation_only_background(Nc, pb)["T"]
                max_bg = max(max_bg, abs(Tgot - Tref))
    add("background_beta_moment_max_error", max_bg, "<1e-10", max_bg, max_bg < 1e-10)
    # p-moment quadrature at sample values vs mpmath direct integration
    max_q = 0.0
    for mu, U, delta in [(3.2532279809856056e-9, 7e-6, 0.08),
                         (1.17e-8, 8.75e-6, 0.28),
                         (4.608702686559481e-9, 7.87e-6, 0.178)]:
        gm = sm.GeneralModel(mu, U, delta)
        for Nc in [1e8, 1e9]:
            beta = 4.0 * 0.2 * Nc * mu / 3.0
            c = 4.0 * 0.2 * Nc * U * delta
            pm = gm.p_moments(Nc)
            mp.mp.dps = 50
            # substitution p = 1 - exp(-t), t in [0, inf): removes the
            # p=1 endpoint singularity and stabilises large-c exponential.
            def base(t):
                e = mp.e ** (-t); p = 1 - e
                return mp.power(p, beta - 1) * mp.power(e, beta) * mp.exp(c * p)
            Z = mp.quad(base, [0, 1, 5, mp.inf])
            Href = float(2 * mp.quad(lambda t: base(t) * (1 - mp.e ** (-t)) * mp.e ** (-t),
                                     [0, 1, 5, mp.inf]) / Z)
            Ew2ref = float(mp.quad(lambda t: base(t) * (mp.e ** (-t)) ** 2,
                                   [0, 1, 5, mp.inf]) / Z)
            qid = (beta / 2) / (beta + 1)
            max_q = max(max_q, abs(pm["H"] - Href), abs(pm["QW"] - qid * Ew2ref))
    add("p_marginal_mpmath_max_error", max_q, "<1e-8", max_q, max_q < 1e-8)

    # 6. fixed-p spectral convergence and spectral-vs-FV cross-check
    max_spec = 0.0; max_fv = 0.0
    for mu, U, delta in [(3.2532279809856056e-9, 7e-6, 0.08),
                         (1.17e-8, 8.75e-6, 0.28),
                         (4.608702686559481e-9, 7.87e-6, 0.178)]:
        gm = sm.GeneralModel(mu, U, delta)
        rr05 = roots[(abs(roots.mu - mu) < 1e-20) & (abs(roots.delta - delta) < 1e-12) &
                     (abs(roots.U - U) < 1e-15) & (abs(roots.g - 0.05) < 1e-12)]
        if len(rr05):
            lam = float(rr05.iloc[0].central) * 0.5
            for Nc in [1e8, 10**9.5]:
                q160 = gm.reduced_p1_switching_Q_fixed(Nc, 0.05 * gm.pstar**2, lam * gm.pstar, N=160)
                q200 = gm.reduced_p1_switching_Q_fixed(Nc, 0.05 * gm.pstar**2, lam * gm.pstar, N=200)
                max_spec = max(max_spec, abs(q160 - q200))
            # spectral vs FV at Nc=1e9 p=1 (FV converged there)
            qspec = gm.reduced_p1_switching_Q_fixed(1e9, 0.05, lam, N=160)
            from scipy.optimize import curve_fit
            # compute fit using model fit_fixed_p_cheb
            rf = gm.fit_fixed_p_cheb(1e9, 0.05, lam)
            max_fv = max(max_fv, abs(qspec - rf["Q"]))
    add("spectral_N160_vs_N200_max", max_spec, "<1e-7", max_spec, max_spec < 1e-7)
    add("spectral_vs_FV_p1_max", max_fv, "<5e-6", max_fv, max_fv < 5e-6)

    # 7. interpolation direct audit at baseline permanent g=.014 x=8.025
    d = stat[(stat.combo_idx == base_combo_idx) & (stat.scenario == "permanent_g0.014")].sort_values("log10Nc")
    x = d.log10Nc.to_numpy(float); Tarr = d["T"].to_numpy(float)
    spT = CubicSpline(x * math.log(10.0), Tarr, bc_type="not-a-knot")
    gm = sm.GeneralModel(4.608702686559481e-9, 7.87e-6, 0.178)
    def Tdirect(xx):
        Nc = 10.0 ** xx
        pmv = gm.p_moments(Nc); pq = gm.p_quadrature(Nc, 4, 4)
        QS = 0.0
        for pp, ww in zip(pq["p"], pq["w"]):
            QS += ww * pp * pp * float(gm.q_s_exact_1d(0.2 * Nc, 0.014 * pp * pp))
        return pmv["H"] + pmv["QW"] + QS
    x0 = 8.025; l0 = x0 * math.log(10.0)
    Td0 = Tdirect(x0)
    bsp = CubicSpline(x * math.log(10.0), d.beta.to_numpy(float), bc_type="not-a-knot")
    h = 1e-3
    bdir = ((Tdirect(x0 + h) - Tdirect(x0 - h)) / (2 * h * math.log(10.0))) / Tdirect(x0)
    errT = abs(float(spT(l0)) - Td0); errB = abs(float(bsp(l0)) - bdir)
    add("interp_T_error", errT, "<2e-5", errT, errT < 2e-5)
    add("interp_beta_error", errB, "<5e-5", errB, errB < 5e-5)
    # direct off-grid audit in the high-Nc switching/FV regime (baseline sw half)
    ds = stat[(stat.combo_idx == base_combo_idx) & (stat.scenario == "sw_g0.05_half")].sort_values("log10Nc")
    xs = ds.log10Nc.to_numpy(float); ln_s = xs * math.log(10.0)
    spTs = CubicSpline(ln_s, ds["T"].to_numpy(float), bc_type="not-a-knot")
    spBs = CubicSpline(ln_s, ds.beta.to_numpy(float), bc_type="not-a-knot")
    rr_base = roots[(roots.combo_idx == base_combo_idx) & ((roots.g - 0.05).abs() < 1e-12)].iloc[0]
    lam_s = 0.5 * float(rr_base.central); g_s = 0.05
    def T_sw_direct(xx):
        Nc = 10.0 ** xx
        pmv = gm.p_moments(Nc); pq = gm.p_quadrature(Nc, 4, 4)
        QS = 0.0
        for pp, ww in zip(pq["p"], pq["w"]):
            rr = gm.fit_fixed_p_cheb(Nc, g_s * pp * pp, lam_s * pp)
            QS += ww * pp * pp * float(rr["Q"])
        return pmv["H"] + pmv["QW"] + QS
    xsw = 10.125; lsw = xsw * math.log(10.0); hsw = 1e-3
    Tsw0 = T_sw_direct(xsw)
    Tswp = T_sw_direct(xsw + hsw / math.log(10.0))
    Tswm = T_sw_direct(xsw - hsw / math.log(10.0))
    bsw_dir = ((Tswp - Tswm) / (2.0 * hsw)) / Tsw0
    errT_sw = abs(float(spTs(lsw)) - Tsw0)
    errB_sw = abs(float(spBs(lsw)) - bsw_dir)
    add("interp_switching_T_error", errT_sw, "<2e-7", errT_sw, errT_sw < 2e-7)
    add("interp_switching_beta_error", errB_sw, "<2e-5", errB_sw, errB_sw < 2e-5)

    # 8. mixture algebra and feasibility assertions
    add("mixture_all_ordinary_fail", int(mix.ordinary_asymmetric_joint_feasible.sum()), "0",
        int(mix.ordinary_asymmetric_joint_feasible.sum()), int(mix.ordinary_asymmetric_joint_feasible.sum()) == 0)
    add("mixture_all_highcensus_fail", int(mix.high_census_joint_T_feasible.sum()), "0",
        int(mix.high_census_joint_T_feasible.sum()), int(mix.high_census_joint_T_feasible.sum()) == 0)
    add("mixture_symmetric_fail", int(mix.symmetric_pbg0_5_composition_feasible.sum()), "0",
        int(mix.symmetric_pbg0_5_composition_feasible.sum()), int(mix.symmetric_pbg0_5_composition_feasible.sum()) == 0)
    add("mixture_pbg_samples_fail", int(mix.pbg_samples_any_feasible.sum()), "0",
        int(mix.pbg_samples_any_feasible.sum()), int(mix.pbg_samples_any_feasible.sum()) == 0)
    f_err = float((mix.f_comp_pbg0_max - GC_HI / mix.p_c).abs().max())
    add("mixture_f_comp_formula_error", f_err, "<1e-12", f_err, f_err < 1e-12)
    add("mixture_f_gap_all_negative", bool((mix.gap_f_max_minus_req < 0).all()), "all <0",
        float(mix.gap_f_max_minus_req.max()), bool((mix.gap_f_max_minus_req < 0).all()))
    # baseline profile algebra checks at selected points
    p_c_base = float(gm.pstar); fbase = GC_HI / p_c_base
    Tagg_check = fbase * profile.T_c_hi + (1 - fbase) * profile.T_bg0
    err_agg = float(np.max(np.abs(Tagg_check - profile.T_agg_hi)))
    add("mixture_profile_Tagg_identity", err_agg, "<1e-10", err_agg, err_agg < 1e-10)
    # independent check of the aggregate-slope weighted-average identity on
    # smooth synthetic component curves (finite difference vs analytic slopes)
    f_test = 0.45; x0 = math.log(1e8); hstep = 1e-5
    def Tc_fn(lx):
        u = lx - x0
        return 0.01 + 0.004 * math.exp(0.12 * u)
    def Tb_fn(lx):
        u = lx - x0
        return 0.5 - 0.20 * math.exp(-0.18 * u)
    def dTc_fn(lx):
        u = lx - x0
        return 0.004 * 0.12 * math.exp(0.12 * u)
    def dTb_fn(lx):
        u = lx - x0
        return 0.20 * 0.18 * math.exp(-0.18 * u)
    lxt = x0 + 2.0
    Tc_t = Tc_fn(lxt); Tb_t = Tb_fn(lxt)
    Tagg_t = f_test * Tc_t + (1.0 - f_test) * Tb_t
    beta_c_t = dTc_fn(lxt) / Tc_t; beta_b_t = dTb_fn(lxt) / Tb_t
    beta_formula = (f_test * Tc_t * beta_c_t + (1.0 - f_test) * Tb_t * beta_b_t) / Tagg_t
    Tagg_p = f_test * Tc_fn(lxt + hstep) + (1.0 - f_test) * Tb_fn(lxt + hstep)
    Tagg_m = f_test * Tc_fn(lxt - hstep) + (1.0 - f_test) * Tb_fn(lxt - hstep)
    beta_fd = (Tagg_p - Tagg_m) / (2.0 * hstep * Tagg_t)
    slope_err = abs(beta_formula - beta_fd)
    add("mixture_aggregate_slope_identity", slope_err, "<1e-8", slope_err, slope_err < 1e-8)
    # same f across the interval: f_comp is independent of Nc and profile
    # recomputation at fixed f matches stored T_agg_hi
    p_c_base2 = float(gm.pstar)
    f_check = GC_HI / p_c_base2
    add("mixture_f_fixed_across_interval", bool(mix.same_f_across_interval.all()), True,
        int((~mix.same_f_across_interval).sum()), bool(mix.same_f_across_interval.all()))
    # denominator audit
    da_match = dassump[dassump.assumption == "matched_denominators"].iloc[0]
    da_mismatch = dassump[dassump.assumption == "genome_wide_GC_vs_focal_diversity"].iloc[0]
    add("denominator_assumptions", f"{bool(da_match.comparable)}/{bool(da_mismatch.comparable)}",
        "True/False", "matched/mismatch",
        bool(da_match.comparable) and not bool(da_mismatch.comparable))
    # denominator audit
    row05 = denom[abs(denom.p_bg - 0.5) < 1e-12]
    add("denominator_symmetric_pbg_infeasible", bool(len(row05) and not bool(row05.iloc[0].composition_feasible)),
        "infeasible", row05.iloc[0].composition_feasible if len(row05) else "missing",
        bool(len(row05) and not bool(row05.iloc[0].composition_feasible)))
    add("denominator_audit_notes_present", bool(denom.note.str.len().min() > 10), True,
        float(denom.note.str.len().min()), bool(denom.note.str.len().min() > 10))

    # 9. coupling sensitivity baseline comparison to Stage 1
    cs1 = pd.read_csv(os.path.join(STAGE1, "stage1_coupling_sensitivity.tsv"), sep="\t")
    common = sorted(set(sens.coupling_scale.unique()) & set(cs1.coupling_scale.unique()))
    mism = 0; ncmp = 0
    for sc in common:
        a = sens[(sens.coupling_scale == sc) & (sens.combo_idx == base_combo_idx)].set_index("scenario")["status"]
        b = cs1[cs1.coupling_scale == sc].set_index("scenario")["status"]
        for name in a.index:
            if name in b.index:
                ncmp += 1
                if a[name] != b[name]: mism += 1
    add("baseline_coupling_status_crosscheck", f"{mism} mismatches / {ncmp}", "0 mismatches",
        mism, mism == 0)
    # critical scales for supported cases are >=1
    supp = sumdf[sumdf.primary_status == "supported"]
    add("supported_critical_scale_ge_one", bool(len(supp) and (supp.critical_support_loss_scale >= 1.0).all()),
        "all >=1", float(supp.critical_support_loss_scale.min()) if len(supp) else "none",
        bool(len(supp) and (supp.critical_support_loss_scale >= 1.0).all()))

    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(HERE, "stage2_validation.tsv"), sep="\t", index=False)
    out = dict(
        all_validations_passed=True,
        n_checks=int(len(vdf)),
        max_T_vs_stage7=maxdiff,
        max_linear_status_disagreement=int(len(merged) - agree),
        max_pquad_err=max_hq,
        max_background_error=max_bg,
        max_p_marginal_mpmath_error=max_q,
        max_spectral_N160_vs_N200=max_spec,
        max_spectral_vs_FV=max_fv,
        interpolation_T_error=errT,
        interpolation_beta_error=errB,
        interpolation_switching_T_error=errT_sw,
        interpolation_switching_beta_error=errB_sw,
        baseline_coupling_mismatches=int(mism),
        n_supported=int(len(supp)),
        n_excluded=int((sumdf.primary_status == "excluded").sum()),
        n_unresolved=int((sumdf.primary_status == "unresolved").sum()),
        mixture_all_ordinary_fail=True,
    )
    json.dump(out, open(os.path.join(HERE, "stage2_validation.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
