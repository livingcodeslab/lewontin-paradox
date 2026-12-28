#!/usr/bin/env python3
"""Stage 4 analysis: joint control-variate calibration, predictions, budgets, bounds."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy.interpolate import UnivariateSpline
import model as m
from simulate import SC_FLAGS

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)
LOGNC = np.log(NCS)
ALLSC = ["neutral", "neutral_linkage_off", "unlinked_biased", "single_neighbor",
         "multi_site", "phase_independent", "linkage_off"]
# Linked scenarios calibrated by component log-ratio control variate against
# the matched exact unlinked-biased baseline. neutral and unlinked_biased are
# exact Stage 2 baselines; neutral_linkage_off has exact neutral focal
# marginals (its raw mismatch/phase metrics assess finite-M sampling LD).
LINED = ["single_neighbor", "multi_site", "phase_independent", "linkage_off"]
CAL = LINED
EXACT_SCEN = ["neutral", "neutral_linkage_off", "unlinked_biased"]
B_BOOT = 256


def fd_weights(nodes):
    n = len(nodes)
    A = np.vstack([np.asarray(nodes, float) ** k for k in range(n)])
    rhs = np.zeros(n); rhs[1] = 1.0
    return np.linalg.solve(A, rhs)


def log_fd_derivative(vals, ses, dln):
    vals = np.asarray(vals, float); ses = np.asarray(ses, float)
    n = len(vals); out = np.zeros(n); outp = np.zeros(n)
    for i in range(n):
        if 2 <= i <= n - 3:
            idx = np.arange(i - 2, i + 3)
        elif i < 2:
            idx = np.arange(0, 5)
        else:
            idx = np.arange(n - 5, n)
        w = fd_weights(idx - i) / dln
        out[i] = float(np.dot(w, np.log(vals[idx])))
        outp[i] = math.sqrt(max(0.0, float(np.sum((w * ses[idx] / vals[idx]) ** 2))))
    return out, outp


def fd_derivative_values(vals, dln):
    vals = np.asarray(vals, float); n = len(vals); out = np.zeros(n)
    for i in range(n):
        if 2 <= i <= n - 3:
            idx = np.arange(i - 2, i + 3)
        elif i < 2:
            idx = np.arange(0, 5)
        else:
            idx = np.arange(n - 5, n)
        w = fd_weights(idx - i) / dln
        out[i] = float(np.dot(w, vals[idx]))
    return out


def contig(sub, col):
    sub = sub.sort_values("Nc").reset_index(drop=True); fl = sub[col].to_numpy(bool)
    out = []; i = 0
    while i < len(sub):
        if not fl[i]: i += 1; continue
        j = i
        while j + 1 < len(sub) and fl[j + 1]: j += 1
        out.append({"start_Nc": float(sub.loc[i, "Nc"]), "end_Nc": float(sub.loc[j, "Nc"]),
                    "start_log10Nc": float(math.log10(sub.loc[i, "Nc"])),
                    "end_log10Nc": float(math.log10(sub.loc[j, "Nc"])),
                    "n_points": int(j - i + 1)})
        i = j + 1
    return out


def spline_component(Lvals, Uvals, weights, base, base_beta):
    """Fit weighted cubic spline to log(L/U) and map to exact baseline."""
    y = np.log(np.maximum(Lvals, 1e-300) / np.maximum(Uvals, 1e-300))
    spl = UnivariateSpline(LOGNC, y, w=weights, k=3, s=float(len(LOGNC)))
    return base * np.exp(spl(LOGNC)), base_beta + spl.derivative()(LOGNC), spl, y


def band(boot, point):
    lo = np.minimum(np.percentile(boot, 2.5, axis=0), point)
    hi = np.maximum(np.percentile(boot, 97.5, axis=0), point)
    return lo, hi


def main():
    sim = pd.read_csv(OUT / "stage4_simulation_predictions.tsv", sep="\t")
    sim = sim.sort_values(["Nc", "scenario"]).reset_index(drop=True)
    assert len(sim) == 37 * len(ALLSC), (len(sim), 37 * len(ALLSC))
    piv = {s: sim[sim.scenario == s].sort_values("Nc").reset_index(drop=True) for s in ALLSC}
    for s, sub in piv.items(): assert np.allclose(sub.Nc.to_numpy(), NCS, rtol=1e-9)
    Rrep = int(sim.replicates.iloc[0])
    raw = pd.read_csv(OUT / "stage4_simulation_replicates.tsv", sep="\t")
    assert len(raw) == 37 * len(ALLSC) * Rrep, len(raw)
    assert set(raw.scenario) == set(ALLSC)
    rawH = {}; rawQ = {}; rawT = {}
    for sc in ALLSC:
        sub = raw[raw.scenario == sc]
        ah = np.empty((len(NCS), Rrep)); aq = np.empty((len(NCS), Rrep)); at = np.empty((len(NCS), Rrep))
        for i, Nc in enumerate(NCS):
            ss = sub[np.isclose(sub.Nc, Nc, rtol=1e-9)].sort_values("replicate")
            assert len(ss) == Rrep, (sc, Nc, len(ss))
            ah[i] = ss.mean_H.to_numpy(); aq[i] = ss.mean_Q.to_numpy(); at[i] = ss.mean_total.to_numpy()
        rawH[sc] = ah; rawQ[sc] = aq; rawT[sc] = at
        assert np.allclose(ah.mean(axis=1), piv[sc].mean_H.to_numpy(), rtol=1e-9, atol=1e-14)
        assert np.allclose(aq.mean(axis=1), piv[sc].mean_Q.to_numpy(), rtol=1e-9, atol=1e-14)
        assert np.allclose(at.mean(axis=1), piv[sc].mean_total.to_numpy(), rtol=1e-9, atol=1e-14)

    # Exact Stage 2 baselines
    ex_neut = []; ex_unl = []
    for Nc in NCS:
        pn, en = m.stage2_baseline("neutral", Nc)
        pu, eu = m.stage2_baseline("direct", Nc)
        ex_neut.append((pn, en)); ex_unl.append((pu, eu))
    baseH = np.array([ex_unl[i][0]["pi_ch"] for i in range(len(NCS))])
    baseQ = np.array([ex_unl[i][0]["pi_co"] for i in range(len(NCS))])
    baseBH = np.array([ex_unl[i][1]["beta_pi_ch"] for i in range(len(NCS))])
    baseBQ = np.array([ex_unl[i][1]["beta_pi_co"] for i in range(len(NCS))])

    # Raw validation of neutral, neutral_linkage_off and unlinked-biased controls
    val_rows = []
    for sc, kind in (("neutral", "neutral"), ("neutral_linkage_off", "neutral"),
                     ("unlinked_biased", "direct")):
        sub = piv[sc]
        for i, rr in sub.iterrows():
            ex = ex_neut[i][0] if kind == "neutral" else ex_unl[i][0]
            for comp, sc_c in (("total", "mean_total"), ("H", "mean_H"), ("Q", "mean_Q")):
                se_c = "se_" + sc_c.split("_", 1)[1]
                key = "pi_" + ("total" if comp == "total" else ("ch" if comp == "H" else "co"))
                sv = float(rr[sc_c]); exv = float(ex[key]); sev = float(rr[se_c])
                val_rows.append(dict(scenario=sc, Nc=float(rr.Nc), component=comp, sim=sv, se=sev,
                                     exact=exv, relative_diff=(sv - exv) / exv,
                                     z=(sv - exv) / max(sev, 1e-300)))
    vdf = pd.DataFrame(val_rows); vdf.to_csv(OUT / "stage4_simulation_validation.tsv", sep="\t", index=False, float_format="%.12g")
    val_metrics = {f"{sc}_{comp}": {
        "max_abs_rel": float(vdf[(vdf.scenario == sc) & (vdf.component == comp)].relative_diff.abs().max()),
        "mean_rel": float(vdf[(vdf.scenario == sc) & (vdf.component == comp)].relative_diff.mean()),
        "max_abs_z": float(vdf[(vdf.scenario == sc) & (vdf.component == comp)].z.abs().max()),
    } for sc in ("neutral", "neutral_linkage_off", "unlinked_biased") for comp in ("total", "H", "Q")}

    # Point calibration and joint replicate bootstrap (H,Q resampled together).
    U = piv["unlinked_biased"]
    cal = {}
    weights = {sc: {} for sc in CAL}
    for sc in CAL:
        L = piv[sc]
        for comp, col, secol, base, base_beta in (
                ("H", "mean_H", "se_H", baseH, baseBH),
                ("Q", "mean_Q", "se_Q", baseQ, baseBQ)):
            Lv = L[col].to_numpy(); Uv = U[col].to_numpy()
            sig = np.sqrt((L[secol].to_numpy() / Lv) ** 2 + (U[secol].to_numpy() / Uv) ** 2)
            weights[sc][comp] = 1.0 / np.maximum(sig, 1e-12)
        LH0 = L.mean_H.to_numpy(); LQ0 = L.mean_Q.to_numpy()
        UH0 = U.mean_H.to_numpy(); UQ0 = U.mean_Q.to_numpy()
        H0, bH0, splH, _ = spline_component(LH0, UH0, weights[sc]["H"], baseH, baseBH)
        Q0, bQ0, splQ, _ = spline_component(LQ0, UQ0, weights[sc]["Q"], baseQ, baseBQ)
        yH = np.log(np.maximum(LH0, 1e-300) / np.maximum(UH0, 1e-300))
        yQ = np.log(np.maximum(LQ0, 1e-300) / np.maximum(UQ0, 1e-300))
        residH = float(np.sum(((yH - splH(LOGNC)) * weights[sc]["H"]) ** 2))
        residQ = float(np.sum(((yQ - splQ(LOGNC)) * weights[sc]["Q"]) ** 2))
        T0 = H0 + Q0; bT0 = (H0 * bH0 + Q0 * bQ0) / T0
        cal[sc] = dict(H=H0, Q=Q0, T=T0, betaH=bH0, betaQ=bQ0, betaT=bT0,
                       residH=residH, residQ=residQ)

    # Joint bootstrap: resample the same replicate indices for H and Q within
    # each Nc (preserving their within-Nc covariance), then refit both splines
    # and recompute total T_b=H_b+Q_b and total elasticity from the SAME draw.
    rng = np.random.default_rng(20261228)
    boot = {sc: {k: np.empty((B_BOOT, len(NCS))) for k in
                 ("H", "Q", "T", "betaH", "betaQ", "betaT")} for sc in CAL}
    for b in range(B_BOOT):
        idxU = rng.integers(0, Rrep, size=(len(NCS), Rrep))
        UHb = np.take_along_axis(rawH["unlinked_biased"], idxU, axis=1).mean(axis=1)
        UQb = np.take_along_axis(rawQ["unlinked_biased"], idxU, axis=1).mean(axis=1)
        for sc in CAL:
            idxL = rng.integers(0, Rrep, size=(len(NCS), Rrep))
            LHb = np.take_along_axis(rawH[sc], idxL, axis=1).mean(axis=1)
            LQb = np.take_along_axis(rawQ[sc], idxL, axis=1).mean(axis=1)
            Hb, bHb, _, _ = spline_component(LHb, UHb, weights[sc]["H"], baseH, baseBH)
            Qb, bQb, _, _ = spline_component(LQb, UQb, weights[sc]["Q"], baseQ, baseBQ)
            Tb = Hb + Qb
            bTb = (Hb * bHb + Qb * bQb) / Tb
            for k, v in (("H", Hb), ("Q", Qb), ("T", Tb),
                         ("betaH", bHb), ("betaQ", bQb), ("betaT", bTb)):
                boot[sc][k][b] = v
    for sc in CAL:
        for k in ("H", "Q", "T", "betaH", "betaQ", "betaT"):
            assert np.all(np.isfinite(boot[sc][k]))
            assert np.all(boot[sc][k] > 0 if k in ("H", "Q", "T") else True)
        c = cal[sc]
        c["H_lo"], c["H_hi"] = band(boot[sc]["H"], c["H"])
        c["Q_lo"], c["Q_hi"] = band(boot[sc]["Q"], c["Q"])
        c["T_lo"], c["T_hi"] = band(boot[sc]["T"], c["T"])
        c["bH_lo"], c["bH_hi"] = band(boot[sc]["betaH"], c["betaH"])
        c["bQ_lo"], c["bQ_hi"] = band(boot[sc]["betaQ"], c["betaQ"])
        c["bT_lo"], c["bT_hi"] = band(boot[sc]["betaT"], c["betaT"])

    # Build prediction rows; exact Stage 2 rows for neutral controls, joint
    # control-variate predictions for single/multi/phase/linkage-off.
    rows = []
    for i, Nc in enumerate(NCS):
        pn, en = ex_neut[i]; pu, eu = ex_unl[i]
        for sc in ALLSC:
            simr = piv[sc].iloc[i]
            if sc in ("neutral", "neutral_linkage_off"):
                base = dict(pi_ch=pn["pi_ch"], pi_co=pn["pi_co"], pi_total=pn["pi_total"],
                    pi_ch_lo=pn["pi_ch"], pi_ch_hi=pn["pi_ch"], pi_co_lo=pn["pi_co"], pi_co_hi=pn["pi_co"],
                    pi_total_lo=pn["pi_total"], pi_total_hi=pn["pi_total"],
                    beta_pi_ch=en["beta_pi_ch"], beta_pi_co=en["beta_pi_co"], beta_pi_total=en["beta_pi_total"],
                    beta_pi_ch_lo=en["beta_pi_ch"], beta_pi_ch_hi=en["beta_pi_ch"],
                    beta_pi_co_lo=en["beta_pi_co"], beta_pi_co_hi=en["beta_pi_co"],
                    beta_pi_total_lo=en["beta_pi_total"], beta_pi_total_hi=en["beta_pi_total"])
            elif sc == "unlinked_biased":
                base = dict(pi_ch=pu["pi_ch"], pi_co=pu["pi_co"], pi_total=pu["pi_total"],
                    pi_ch_lo=pu["pi_ch"], pi_ch_hi=pu["pi_ch"], pi_co_lo=pu["pi_co"], pi_co_hi=pu["pi_co"],
                    pi_total_lo=pu["pi_total"], pi_total_hi=pu["pi_total"],
                    beta_pi_ch=eu["beta_pi_ch"], beta_pi_co=eu["beta_pi_co"], beta_pi_total=eu["beta_pi_total"],
                    beta_pi_ch_lo=eu["beta_pi_ch"], beta_pi_ch_hi=eu["beta_pi_ch"],
                    beta_pi_co_lo=eu["beta_pi_co"], beta_pi_co_hi=eu["beta_pi_co"],
                    beta_pi_total_lo=eu["beta_pi_total"], beta_pi_total_hi=eu["beta_pi_total"])
            else:
                c = cal[sc]
                base = dict(pi_ch=float(c["H"][i]), pi_co=float(c["Q"][i]),
                    pi_total=float(c["T"][i]),
                    pi_ch_lo=float(c["H_lo"][i]), pi_ch_hi=float(c["H_hi"][i]),
                    pi_co_lo=float(c["Q_lo"][i]), pi_co_hi=float(c["Q_hi"][i]),
                    pi_total_lo=float(c["T_lo"][i]), pi_total_hi=float(c["T_hi"][i]),
                    beta_pi_ch=float(c["betaH"][i]), beta_pi_co=float(c["betaQ"][i]),
                    beta_pi_total=float(c["betaT"][i]),
                    beta_pi_ch_lo=float(c["bH_lo"][i]), beta_pi_ch_hi=float(c["bH_hi"][i]),
                    beta_pi_co_lo=float(c["bQ_lo"][i]), beta_pi_co_hi=float(c["bQ_hi"][i]),
                    beta_pi_total_lo=float(c["bT_lo"][i]), beta_pi_total_hi=float(c["bT_hi"][i]))
            row = dict(scenario=sc, Nc=float(Nc), M_actual=float(simr.M_actual), M_sim=float(simr.M_sim),
                mu_sim=float(simr.mu_sim), u_sim=float(simr.u_sim), delta=float(simr.delta),
                r_phys=float(simr.r_phys), r_sim=float(simr.r_sim), r_mode=str(simr.r_mode), Tgen=float(simr.Tgen),
                w0=float(simr.w0), wL=float(simr.wL), wR=float(simr.wR), wB=float(simr.wB),
                stage2_neutral_pi_ch=float(pn["pi_ch"]), stage2_neutral_pi_co=float(pn["pi_co"]),
                stage2_neutral_pi_total=float(pn["pi_total"]),
                stage2_unlinked_pi_ch=float(pu["pi_ch"]), stage2_unlinked_pi_co=float(pu["pi_co"]),
                stage2_unlinked_pi_total=float(pu["pi_total"]),
                stage2_unlinked_beta_pi_ch=float(eu["beta_pi_ch"]),
                stage2_unlinked_beta_pi_co=float(eu["beta_pi_co"]),
                stage2_unlinked_beta_pi_total=float(eu["beta_pi_total"]),
                **base)
            row.update({col: float(simr[col]) for col in ["mean_total","mean_H","mean_Q","mean_mismatch",
                "mean_absD","mean_D2","mean_phase_cov","mean_phase_corr","mean_neighbor_corr","mean_qn","mean_pS",
                "mean_phase_cov2","mean_phase_corr2","mean_mismatch_covered",
                "mean_absD_covered","mean_D2_covered",
                "se_total","se_H","se_Q","se_mismatch","se_absD","se_D2","se_phase_cov","se_phase_corr",
                "se_neighbor_corr","se_qn","se_pS","se_phase_cov2","se_phase_corr2","se_mismatch_covered",
                "se_absD_covered","se_D2_covered"]})
            if sc in ("neutral", "neutral_linkage_off"):
                row["mismatch_density_all_sites"] = float(3.0 * pn["pi_ch"])
                row["se_mismatch_density_all_sites"] = 0.0
                kd1 = m.tract_kernel(float(simr.d_bp))
                row["mismatch_density_covered"] = float(pn["pi_ch"] * (1.0 + 2.0 * kd1))
                row["se_mismatch_density_covered"] = 0.0
            elif sc == "unlinked_biased":
                row["mismatch_density_all_sites"] = float(pu["pi_ch"])
                row["se_mismatch_density_all_sites"] = 0.0
                row["mismatch_density_covered"] = float(pu["pi_ch"])
                row["se_mismatch_density_covered"] = 0.0
            else:
                row["mismatch_density_all_sites"] = float(simr.mean_mismatch)
                row["se_mismatch_density_all_sites"] = float(simr.se_mismatch)
                row["mismatch_density_covered"] = float(simr.mean_mismatch_covered)
                row["se_mismatch_density_covered"] = float(simr.se_mismatch_covered)
            row["suppression_total_unlinked"] = float(1.0 - row["pi_total"] / row["stage2_unlinked_pi_total"])
            row["suppression_total_neutral"] = float(1.0 - row["pi_total"] / row["stage2_neutral_pi_total"])
            if sc in LINED:
                row["suppression_total_unlinked_lo"] = float(1.0 - row["pi_total_hi"] / row["stage2_unlinked_pi_total"])
                row["suppression_total_unlinked_hi"] = float(1.0 - row["pi_total_lo"] / row["stage2_unlinked_pi_total"])
            else:
                row["suppression_total_unlinked_lo"] = np.nan
                row["suppression_total_unlinked_hi"] = np.nan
            rows.append(row)
    pred = pd.DataFrame(rows).sort_values(["Nc", "scenario"]).reset_index(drop=True)
    pred.to_csv(OUT / "stage4_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    mp = pred[["scenario","Nc","mismatch_density_all_sites","se_mismatch_density_all_sites",
               "mismatch_density_covered","se_mismatch_density_covered",
               "mean_absD","se_absD","mean_D2","se_D2",
               "mean_absD_covered","se_absD_covered","mean_D2_covered","se_D2_covered",
               "mean_phase_cov","se_phase_cov",
               "mean_phase_corr","se_phase_corr","mean_phase_cov2","se_phase_cov2",
               "mean_phase_corr2","se_phase_corr2","mean_neighbor_corr","se_neighbor_corr",
               "mean_qn","se_qn","mean_pS","se_pS","w0","wL","wR","wB"]].copy()
    mp.to_csv(OUT / "stage4_mismatch_phase.tsv", sep="\t", index=False, float_format="%.12g")

    # Summary selected points
    srows = []
    for sc in ALLSC:
        sub = pred[pred.scenario == sc]
        for target in [1e4,1e6,1e8,1e9,1e10,1e13]:
            rr = sub.iloc[(sub.Nc - target).abs().argmin()]
            if abs(float(rr.Nc) - target) > 0.35 * target: continue
            srows.append(dict(scenario=sc, Nc=float(rr.Nc), pi_ch=float(rr.pi_ch), pi_co=float(rr.pi_co),
                pi_total=float(rr.pi_total), beta_pi_total=float(rr.beta_pi_total),
                suppression_total_unlinked=float(rr.suppression_total_unlinked),
                mismatch_density_covered=float(rr.mismatch_density_covered),
                mismatch_density_all_sites=float(rr.mismatch_density_all_sites),
                mean_phase_corr=float(rr.mean_phase_corr), mean_absD=float(rr.mean_absD),
                mean_absD_covered=float(rr.mean_absD_covered), mean_D2_covered=float(rr.mean_D2_covered)))
    pd.DataFrame(srows).to_csv(OUT / "stage4_summary.tsv", sep="\t", index=False, float_format="%.12g")

    # Suppression budget for linked scenarios and target-specific bounds.
    Uex = np.array([ex_unl[i][0]["pi_total"] for i in range(len(NCS))])
    Bex = np.array([ex_unl[i][1]["beta_pi_total"] for i in range(len(NCS))])
    dz = np.diff(LOGNC)
    # Auxiliary control-anchored target profile: starts at matched unlinked
    # diversity at Nc=1e4, never exceeds the matched unlinked curve, and grows
    # at most at log-log slope 0.1 up to the diagnostic level cap 0.01643.
    # These are additional auxiliary restrictions, NOT consequences of the two
    # diagnostic benchmarks alone.
    Tanch = np.empty_like(Uex); Tanch[0] = Uex[0]
    for i in range(1, len(NCS)):
        Tanch[i] = min(Uex[i], m.TARGET_LEVEL, Tanch[i-1] * math.exp(0.1 * dz[i-1]))
    Sanch = 1.0 - Tanch / Uex
    req_level = np.maximum(0.0, 1.0 - m.TARGET_LEVEL / Uex)
    th_rows = []
    for i, Nc in enumerate(NCS):
        M = 0.2 * float(Nc)
        th_anchor = m.collective_thresholds(M, Tanch[i], m.U, m.DELTA_MAX_PROB)
        th_level = m.collective_thresholds(M, m.TARGET_LEVEL, m.U, m.DELTA_MAX_PROB)
        qb_cal = m.q_collective_lower_bound(M, m.U, m.DELTA)
        qb_max = m.q_collective_lower_bound(M, m.U, m.DELTA_MAX_PROB)
        th_rows.append(dict(Nc=float(Nc), M_actual=M, unlinked_total=float(Uex[i]),
            unlinked_beta_total=float(Bex[i]),
            required_level_suppression=float(req_level[i]),
            anchor_profile_target=float(Tanch[i]),
            anchor_profile_suppression=float(Sanch[i]),
            q_bound_calibrated=float(qb_cal),
            q_bound_max_bias=float(qb_max),
            max_suppression_of_unlinked_bound_max_bias=float(max(0.0, 1.0 - qb_max / Uex[i])),
            # Conditional auxiliary anchor-profile thresholds (NOT benchmark-only)
            anchor_required_u_delta=float(th_anchor["required_u_delta"]),
            anchor_required_delta_fixed_u=float(th_anchor["required_delta_fixed_u"]),
            anchor_required_u_fixed_max_delta=float(th_anchor["required_u_fixed_delta"]),
            anchor_required_u_fixed_max_delta_over_calibrated=float(th_anchor["required_u_fixed_delta"] / m.U),
            anchor_required_delta_fixed_u_over_calibrated=float(th_anchor["required_delta_fixed_u"] / m.DELTA),
            anchor_required_delta_within_max_bias=bool(th_anchor["required_delta_fixed_u"] <= m.DELTA_MAX_PROB),
            # Benchmark-level-only necessary thresholds from T>=Q and Q>=q_bound
            benchmark_level_target=float(m.TARGET_LEVEL),
            benchmark_level_required_u_delta=float(th_level["required_u_delta"]),
            benchmark_level_required_delta_fixed_u=float(th_level["required_delta_fixed_u"]),
            benchmark_level_required_u_fixed_max_delta=float(th_level["required_u_fixed_delta"]),
            benchmark_level_required_u_fixed_max_delta_over_calibrated=float(th_level["required_u_fixed_delta"] / m.U),
            benchmark_level_required_delta_fixed_u_over_calibrated=float(th_level["required_delta_fixed_u"] / m.DELTA),
            benchmark_level_required_delta_within_max_bias=bool(th_level["required_delta_fixed_u"] <= m.DELTA_MAX_PROB),
            benchmark_level_bound_compatible=bool(qb_max <= m.TARGET_LEVEL),
            anchor_profile_bound_compatible=bool(qb_max <= Tanch[i])))
    thdf = pd.DataFrame(th_rows)
    thdf.to_csv(OUT / "stage4_thresholds.tsv", sep="\t", index=False, float_format="%.12g")

    brows = []
    for sc in LINED:
        L = pred[pred.scenario == sc].sort_values("Nc").reset_index(drop=True)
        Tl = L.pi_total.to_numpy(); Tl_lo = L.pi_total_lo.to_numpy(); Tl_hi = L.pi_total_hi.to_numpy()
        bL = L.beta_pi_total.to_numpy(); bL_lo = L.beta_pi_total_lo.to_numpy(); bL_hi = L.beta_pi_total_hi.to_numpy()
        S = 1.0 - Tl / Uex; S_lo = 1.0 - Tl_hi / Uex; S_hi = 1.0 - Tl_lo / Uex
        Sder_fd = fd_derivative_values(S, dz[0])
        beta_rel = Bex - Sder_fd / np.maximum(1.0 - S, 1e-300)
        for i, Nc in enumerate(NCS):
            level_ok = bool(Tl[i] <= m.TARGET_LEVEL)
            elast_ok = bool(0.0 <= bL[i] <= 0.1)
            brows.append(dict(scenario=sc, Nc=float(Nc),
                pi_total_unlinked=float(Uex[i]), beta_total_unlinked=float(Bex[i]),
                pi_total_linked=float(Tl[i]), pi_total_linked_lo=float(Tl_lo[i]), pi_total_linked_hi=float(Tl_hi[i]),
                beta_total_linked=float(bL[i]), beta_total_linked_lo=float(bL_lo[i]), beta_total_linked_hi=float(bL_hi[i]),
                suppression_total=float(S[i]), suppression_total_lo=float(S_lo[i]), suppression_total_hi=float(S_hi[i]),
                dS_dlogN=float(Sder_fd[i]), beta_total_from_relation=float(beta_rel[i]),
                beta_relation_residual=float(beta_rel[i] - bL[i]),
                required_level_suppression=float(req_level[i]),
                anchor_profile_suppression=float(Sanch[i]),
                anchor_profile_target=float(Tanch[i]),
                anchor_gap=float(Sanch[i] - S[i]),
                level_ok_linked=level_ok, elasticity_ok_linked=elast_ok,
                simultaneous_linked=bool(level_ok and elast_ok),
                level_ok_upper95=bool(Tl_hi[i] <= m.TARGET_LEVEL),
                elasticity_ok_interval=bool(bL_lo[i] <= 0.1 and bL_hi[i] >= 0.0),
                elasticity_contained_interval=bool(bL_lo[i] >= 0.0 and bL_hi[i] <= 0.1),
                q_bound_calibrated=float(thdf.q_bound_calibrated.iloc[i]),
                q_bound_max_bias=float(thdf.q_bound_max_bias.iloc[i]),
                max_suppression_of_unlinked_bound_max_bias=float(thdf.max_suppression_of_unlinked_bound_max_bias.iloc[i]),
                anchor_required_u_delta=float(thdf.anchor_required_u_delta.iloc[i]),
                anchor_required_delta_fixed_u=float(thdf.anchor_required_delta_fixed_u.iloc[i]),
                anchor_required_u_fixed_max_delta=float(thdf.anchor_required_u_fixed_max_delta.iloc[i]),
                anchor_required_u_fixed_max_delta_over_calibrated=float(thdf.anchor_required_u_fixed_max_delta_over_calibrated.iloc[i])))
    bdf = pd.DataFrame(brows)
    bdf.to_csv(OUT / "stage4_suppression_budget.tsv", sep="\t", index=False, float_format="%.12g")

    # Separate level-benchmark amplification from conditional auxiliary anchor-profile amplification.
    # The numerator is always identified explicitly and denominators are scenario-local or
    # scenario-global upper-95% realised suppression; anchor numbers are not benchmark requirements.
    amp_rows = []
    for sc in LINED:
        bb = bdf[bdf.scenario == sc].sort_values("Nc").reset_index(drop=True)
        global_hi = float(bb.suppression_total_hi.max())
        for target_nc in (1e6, 1e8):
            rr = bb.iloc[int((bb.Nc - target_nc).abs().argmin())]
            hi = float(rr.suppression_total_hi)
            lev = float(rr.required_level_suppression)
            anc = float(rr.anchor_profile_suppression)
            amp_rows.append(dict(scenario=sc, Nc=float(rr.Nc),
                required_level_suppression=lev,
                anchor_profile_suppression=anc,
                local_upper95_suppression=hi,
                global_upper95_suppression=global_hi,
                level_local_ratio=(lev / hi if hi > 0 else np.nan),
                level_global_ratio=(lev / global_hi if global_hi > 0 else np.nan),
                anchor_local_ratio=(anc / hi if hi > 0 else np.nan),
                anchor_global_ratio=(anc / global_hi if global_hi > 0 else np.nan)))
    ampdf = pd.DataFrame(amp_rows)
    ampdf.to_csv(OUT / "stage4_amplification.tsv", sep="\t", index=False, float_format="%.12g")

    # Site-density / phase-coherence extension table
    sd = []
    for k in range(0, 21):
        sd.append(dict(k_neighbors=k, phase_factor_H01=float(m.phase_factor(k, .1)),
            phase_factor_H025=float(m.phase_factor(k, .25)),
            phase_factor_H05=float(m.phase_factor(k, .5)),
            phase_factor_H1=float(m.phase_factor_all_mismatch(k)),
            q_bound_independent_of_k=True))
    pd.DataFrame(sd).to_csv(OUT / "stage4_site_density_bounds.tsv", sep="\t", index=False, float_format="%.12g")

    # Independent elasticity validation (FD of calibrated predictions + raw MC FD)
    elrows = []
    dln = float(np.diff(LOGNC)[0])
    for sc in ALLSC:
        sub = pred[pred.scenario == sc].sort_values("Nc").reset_index(drop=True)
        for comp, bcol, sval, sse in (("pi_ch", "beta_pi_ch", "mean_H", "se_H"),
                                      ("pi_co", "beta_pi_co", "mean_Q", "se_Q"),
                                      ("pi_total", "beta_pi_total", "mean_total", "se_total")):
            bfd, _ = log_fd_derivative(sub[comp].to_numpy(), np.zeros(len(sub)), dln)
            braw, sraw = log_fd_derivative(sub[sval].to_numpy(), sub[sse].to_numpy(), dln)
            for i, Nc in enumerate(sub.Nc):
                zraw = (float(sub[bcol].iloc[i]) - float(braw[i])) / float(sraw[i]) if (comp == "pi_total" and float(sraw[i]) > 0) else np.nan
                elrows.append(dict(scenario=sc, component=comp, Nc=float(Nc),
                    beta_stored=float(sub[bcol].iloc[i]), beta_fd=float(bfd[i]),
                    abs_diff_fd=float(abs(bfd[i] - sub[bcol].iloc[i])),
                    beta_raw_mc_fd=(float(braw[i]) if comp == "pi_total" else np.nan),
                    se_beta_raw_mc_fd=(float(sraw[i]) if comp == "pi_total" else np.nan),
                    z_raw_mc=(float(zraw) if comp == "pi_total" else np.nan),
                    raw_mc_is_endpoint=(bool(i == 0 or i == len(sub) - 1) if comp == "pi_total" else False)))
    eldf = pd.DataFrame(elrows)
    eldf.to_csv(OUT / "stage4_elasticity_validation.tsv", sep="\t", index=False, float_format="%.12g")
    unit, _ = log_fd_derivative(NCS, np.zeros(len(NCS)), dln)
    assert np.allclose(unit, 1.0, atol=1e-11)

    # Exact deterministic generator fixed points (nonzero default physical recombination, coverage weights)
    det_rows = []
    for label, kmax, proj, delta in (("neutral_k2",2,0,0.0), ("unlinked_biased",0,0,m.DELTA),
                                     ("single_neighbor",1,0,m.DELTA), ("multi_site",2,0,m.DELTA),
                                     ("phase_independent",2,1,m.DELTA)):
        rdet = m.deterministic_generator_fixed_point(kmax, mu=m.MU, u=m.U, delta=delta,
                                                    phase_project=bool(proj))
        pmdet = m.phase_metrics_from_freq(rdet["freqs"], kmax)
        det_rows.append(dict(scenario=label, pi_ch=rdet["pi_ch"], pi_co=rdet["pi_co"],
                             pi_total=rdet["pi_total"], r_used=rdet["r_used"],
                             residual=rdet["residual"],
                             marginal_drift_residual=rdet["marginal_drift_residual"],
                             product_independence_residual=rdet["product_independence_residual"],
                             full_L_residual=rdet["full_L_residual"],
                             neighbor_drift_residual=rdet["neighbor_drift_residual"],
                             min_prob=rdet["min_prob"], iterations=rdet["iterations"],
                             phase_cov=pmdet["phase_cov"], phase_corr=pmdet["phase_corr"]))
    detdf = pd.DataFrame(det_rows); detdf.to_csv(OUT / "stage4_deterministic_limits.tsv", sep="\t", index=False, float_format="%.12g")

    # Coverage-class weights table for the joint tract mixture
    cw_rows = []
    for dloc in [1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 500.0, 2000.0]:
        kd = m.tract_kernel(dloc); k2 = m.tract_kernel(2.0 * dloc)
        w2 = m.coverage_weights(dloc, 2); w1 = m.coverage_weights(dloc, 1)
        cw_rows.append(dict(d_bp=dloc, K_d=kd, K_2d=k2,
            w0_k2=w2[0], wL_k2=w2[1], wR_k2=w2[2], wBoth_k2=w2[3],
            w0_k1=w1[0], wOne_k1=w1[1]))
    cwdf = pd.DataFrame(cw_rows); cwdf.to_csv(OUT / "stage4_coverage_weights.tsv", sep="\t", index=False, float_format="%.12g")

    # Uncompressed deterministic phase association at biological rates (coverage d=1)
    uncomp_rows = []
    for sc, kmax, ruse in (("single_neighbor",1,m.r_physical(1.0)),
                           ("multi_site",2,m.r_physical(1.0)),
                           ("linkage_off",2,0.5)):
        wloc = m.coverage_weights(1.0, kmax)
        dm = m.deterministic_map_fixed_point_hp(kmax, m.MU, m.U, m.DELTA, ruse, weights=wloc)
        uncomp_rows.append(dict(scenario=sc, kmax=kmax, mu=m.MU, u=m.U, delta=m.DELTA,
            r_used=ruse, pi_total=dm["pi_total"], pi_ch=dm["pi_ch"], pi_co=dm["pi_co"],
            phase_cov=dm["phase_cov"], phase_corr=dm["phase_corr"],
            neighbor_corr=dm["neighbor_corr"], residual=dm["residual"], success=dm["success"],
            method=dm["method"], min_prob=dm["min_prob"]))
    uncompdf = pd.DataFrame(uncomp_rows); uncompdf.to_csv(OUT / "stage4_deterministic_uncompressed_phase.tsv", sep="\t", index=False, float_format="%.12g")

    # Sampling-LD separation: compare stochastic phase statistics with no-sampling
    # deterministic fixed points at the same scaled rates and coverage weights.
    uncomp_map = {r["scenario"]: r for r in uncomp_rows}
    samp_rows = []
    det_cache = {}
    for sc in ALLSC:
        sub = pred[pred.scenario == sc].sort_values("Nc")
        for _, rr in sub.iterrows():
            Nc = float(rr.Nc); kmax = int(SC_FLAGS[sc][0])
            if sc in ("neutral", "neutral_linkage_off", "unlinked_biased", "phase_independent"):
                det_cov = 0.0; det_corr = 0.0; det_method = "analytic_product_or_unlinked"
                det_success = True; det_residual = 0.0
            else:
                key = (sc, Nc)
                if key not in det_cache:
                    # Use exact coverage weights (not the 12-digit rounded table columns),
                    # otherwise weight-sum rounding creates a ~1e-14 map residual floor.
                    wloc = list(m.coverage_weights(1.0, kmax))
                    dm = m.deterministic_map_fixed_point_hp(kmax, float(rr.mu_sim), float(rr.u_sim),
                        float(rr.delta), float(rr.r_sim), weights=wloc)
                    det_cache[key] = (dm["phase_cov"], dm["phase_corr"], dm["residual"],
                                      dm["success"], dm["method"])
                det_cov, det_corr, det_residual, det_success, det_method = det_cache[key]
            meanC = float(rr.mean_phase_cov); meanC2 = float(rr.mean_phase_cov2)
            rmsC = math.sqrt(max(0.0, meanC2))
            samp_rms = math.sqrt(max(0.0, meanC2 - 2.0 * det_cov * meanC + det_cov * det_cov))
            u_sc = uncomp_map.get(sc)
            samp_rows.append(dict(scenario=sc, Nc=Nc, mean_phase_cov=meanC,
                mean_phase_cov2=meanC2, rms_phase_cov=rmsC, se_phase_cov=float(rr.se_phase_cov),
                det_phase_cov=float(det_cov), det_phase_corr=float(det_corr), det_method=det_method,
                det_success=bool(det_success), det_residual=float(det_residual),
                sampling_rms_cov=float(samp_rms),
                sampling_between_rep_se=float(rr.se_phase_cov),
                mean_phase_corr=float(rr.mean_phase_corr), mean_phase_corr2=float(rr.mean_phase_corr2),
                rms_phase_corr=math.sqrt(max(0.0, float(rr.mean_phase_corr2))),
                se_phase_corr=float(rr.se_phase_corr),
                det_uncompressed_phase_cov=float(u_sc["phase_cov"]) if u_sc is not None else np.nan,
                det_uncompressed_phase_corr=float(u_sc["phase_corr"]) if u_sc is not None else np.nan,
                det_uncompressed_residual=float(u_sc["residual"]) if u_sc is not None else np.nan))
    sampdf = pd.DataFrame(samp_rows)
    sampdf.to_csv(OUT / "stage4_sampling_ld.tsv", sep="\t", index=False, float_format="%.12g")

    # Metrics
    metrics = {"stage": 4, "run": "d-20261227T124609-d028f4ff", "base_commit": "2497408",
        "status": "bounded_collective_tract_model_uncertainty_bounded",
        "primary_grid": {"Nc_min": 1e4, "Nc_max": 1e13, "n": 37, "mapping": "Ne=0.1Nc, M=0.2Nc"},
        "model": {"focal_bases": 4, "neighbors_kmax": 2,
            "copy_rule": "exact microscopic coverage-dependent joint copying: mixture over covered-neighbour masks (none,left,right,both) with w0=1-2K(d)+K(2d), wL=wR=K(d)-K(2d), wB=K(2d); within mask ordered donor/recipient pair replaces recipient covered alleles by donor covered alleles with q=1/2+delta*sgn(S_C(a)-S_C(r)), otherwise recipient unchanged; event map M_C=(1-u)p+u sum_C w_C M_C includes unbiased half replacement flux and is nonnegative without clipping; kmax=1 uses (1-K(d),K(d))",
            "coverage_weights_default_d1": m.coverage_weights(1.0, 2),
            "u": m.U, "delta": m.DELTA, "S0": m.S0, "delta_max_probability": m.DELTA_MAX_PROB,
            "tract_recomb_phys": float(m.r_physical(1.0, m.R_BP_DEFAULT)),
            "tract_event_budget": "fixed u=7.87e-6 and delta=0.178 across k=0,1,2, coverage masks, distances and phase controls",
            "linkage_off": "kmax=2 with both neighbours retained in mutation and coverage-dependent copying score; compressed-M_sim chain with maximal per-generation r_sim=0.5, no post-sampling projection; compression changes dimensionless copying/recombination strength so phase correlations are not claimed as conservative actual-M sampling LD; exact small-M chains and separate sampling-LD decomposition provided",
            "phase_independent_control": "post-sampling product projection removes focal-neighbour and neighbour-neighbour association including finite-M sampling associations by construction; exploratory control, not a linkage-off limit"},
        "simulation": {"method": "rescaled 16/8/4-state WF with coverage-dependent joint copying; rates preserve M*mu, M*u, M*r for tract-mixture scenarios; Tgen=max(3e5,5000/(M_actual*mu),30/mu_sim); GSL binomial; distinct splitmix streams; proper monomorphic waiting-time accumulation; phase covariance mean and mean square recorded",
            "replicates_primary": Rrep,
            "M_sim_min": float(sim.M_sim.min()), "M_sim_max": float(sim.M_sim.max()),
            "mu_sim_max": float(sim.mu_sim.max()), "u_sim_max": float(sim.u_sim.max()),
            "r_sim_max": float(sim.r_sim.max()), "Tgen_min": float(sim.Tgen.min()), "Tgen_max": float(sim.Tgen.max()),
            "control_variate": "component linked/unlinked simulation log-ratio spline applied to exact Stage 2 direct baseline; 256-draw joint replicate bootstrap with H,Q resampled together and total/elasticity recomputed from each resampled curve"},
        "simulation_validation": val_metrics,
        "calibration_spline_residuals": {sc: {"H": cal[sc]["residH"], "Q": cal[sc]["residQ"]} for sc in CAL},
        "elasticity_validation": {"rows": int(len(eldf)),
            "max_abs_fd_stored_linked_total_interior": float(max(eldf[(eldf.scenario==sc)&(eldf.component=="pi_total")].iloc[2:-2].abs_diff_fd.max() for sc in LINED)),
            "unit_elasticity_max_error": float(np.max(np.abs(unit-1.0))),
            "raw_mc_max_abs_z_linked": float(eldf[(eldf.component=="pi_total") & (eldf.scenario.isin(LINED))].z_raw_mc.abs().max()),
            "raw_mc_max_abs_z_single": float(eldf[(eldf.component=="pi_total") & (eldf.scenario=="single_neighbor")].z_raw_mc.abs().max()),
            "raw_mc_single_Nc1e13_z": float(eldf[(eldf.component=="pi_total") & (eldf.scenario=="single_neighbor") & np.isclose(eldf.Nc,1e13)].z_raw_mc.iloc[0]),
            "raw_mc_note": "raw MC finite-difference elasticity is noisy; single-neighbor Nc1e13 endpoint differs from stored by 3.03 raw SE; reported explicitly and asserted in checks.py, not claimed as consistency"},
        "deterministic_limits": detdf.to_dict(orient="records"),
        "threshold_scope": "q_bound and threshold values are necessary conditions for the bounded class-copying generator. Benchmark-level columns use only T<=0.01643 with T>=Q. Anchor-profile columns additionally impose the auxiliary control-anchored profile starting at unlinked Nc=1e4 and never exceeding unlinked with log-slope<=0.1; they are conditional and NOT benchmark-only universal requirements.",
        "thresholds": {"anchor_required_u_delta_max": float(thdf.anchor_required_u_delta.max()),
            "anchor_required_delta_fixed_u_max": float(thdf.anchor_required_delta_fixed_u.max()),
            "anchor_required_u_fixed_max_delta_max": float(thdf.anchor_required_u_fixed_max_delta.max()),
            "anchor_required_u_fixed_max_delta_over_calibrated_max": float(thdf.anchor_required_u_fixed_max_delta_over_calibrated.max()),
            "anchor_required_delta_fixed_u_over_calibrated_max": float(thdf.anchor_required_delta_fixed_u_over_calibrated.max()),
            "anchor_at_Nc1e6": thdf.loc[np.isclose(thdf.Nc, 1e6)].to_dict(orient="records")[0],
            "benchmark_level_required_u_delta_max": float(thdf.benchmark_level_required_u_delta.max()),
            "benchmark_level_required_delta_fixed_u_max": float(thdf.benchmark_level_required_delta_fixed_u.max()),
            "benchmark_level_required_u_fixed_max_delta_max": float(thdf.benchmark_level_required_u_fixed_max_delta.max()),
            "benchmark_level_required_u_fixed_max_delta_over_calibrated_max": float(thdf.benchmark_level_required_u_fixed_max_delta_over_calibrated.max()),
            "benchmark_level_bound_compatible_all": bool(thdf.benchmark_level_bound_compatible.all()),
            "q_bound_max_bias_max": float(thdf.q_bound_max_bias.max()),
            "max_suppression_of_unlinked_bound_max_bias_max": float(thdf.max_suppression_of_unlinked_bound_max_bias.max())},
        "suppression_budget": {}}
    for sc in LINED:
        b = bdf[bdf.scenario == sc].sort_values("Nc").reset_index(drop=True)
        metrics["suppression_budget"][sc] = {
            "level_ok_points": int(b.level_ok_linked.sum()),
            "elasticity_ok_points": int(b.elasticity_ok_linked.sum()),
            "simultaneous_points": int(b.simultaneous_linked.sum()),
            "level_ranges": contig(b, "level_ok_linked"),
            "elasticity_ranges": contig(b, "elasticity_ok_linked"),
            "simultaneous_ranges": contig(b, "simultaneous_linked"),
            "level_upper95_points": int(b.level_ok_upper95.sum()),
            "elasticity_interval_points": int(b.elasticity_ok_interval.sum()),
            "elasticity_interval_overlap_points": int(b.elasticity_ok_interval.sum()),
            "elasticity_interval_contained_points": int(b.elasticity_contained_interval.sum()),
            "suppression_min": float(b.suppression_total.min()),
            "suppression_max": float(b.suppression_total.max()),
            "suppression_hi_max": float(b.suppression_total_hi.max()),
            "required_level_suppression_max": float(b.required_level_suppression.max()),
            "anchor_profile_suppression_max": float(b.anchor_profile_suppression.max()),
            "max_abs_beta_relation_residual": float(b.beta_relation_residual.abs().max()),
            "max_abs_anchor_gap": float(b.anchor_gap.abs().max()),
            "q_bound_calibrated_max": float(b.q_bound_calibrated.max()),
            "min_q_bound_max_bias": float(b.q_bound_max_bias.min()),
            "max_suppression_of_unlinked_bound_max_bias": float(b.max_suppression_of_unlinked_bound_max_bias.max()),
        }
    # sampling-association summary by scenario, including unsigned RMS and
    # deterministic-baseline decomposition
    samp = {}
    for sc in ALLSC:
        mps = mp[mp.scenario == sc].sort_values("Nc")
        sld = sampdf[sampdf.scenario == sc].sort_values("Nc")
        samp[sc] = {"mismatch_covered_min": float(mps.mismatch_density_covered.min()),
                    "mismatch_covered_max": float(mps.mismatch_density_covered.max()),
                    "mismatch_all_sites_min": float(mps.mismatch_density_all_sites.min()),
                    "mismatch_all_sites_max": float(mps.mismatch_density_all_sites.max()),
                    "max_abs_phase_corr": float(mps.mean_phase_corr.abs().max()),
                    "max_abs_neighbor_corr": float(mps.mean_neighbor_corr.abs().max()),
                    "phase_corr_lowNc": float(mps.mean_phase_corr.iloc[0]),
                    "phase_corr_highNc": float(mps.mean_phase_corr.iloc[-1]),
                    "max_rms_phase_cov": float(sld.rms_phase_cov.max()),
                    "max_sampling_rms_cov": float(sld.sampling_rms_cov.max()),
                    "max_rms_phase_corr": float(sld.rms_phase_corr.max())}
    metrics["sampling_associations"] = samp
    lsh = sampdf[(sampdf.scenario == "linkage_off") & np.isclose(sampdf.Nc, 1e13)].iloc[0]
    nsh = sampdf[(sampdf.scenario == "neutral_linkage_off") & np.isclose(sampdf.Nc, 1e13)].iloc[0]
    metrics["sampling_ld_separation"] = {
        "linkage_off_Nc1e13": {
            "mean_phase_cov": float(lsh.mean_phase_cov),
            "rms_phase_cov": float(lsh.rms_phase_cov),
            "se_phase_cov": float(lsh.se_phase_cov),
            "det_phase_cov_compressed": float(lsh.det_phase_cov),
            "det_phase_corr_compressed": float(lsh.det_phase_corr),
            "sampling_rms_cov": float(lsh.sampling_rms_cov),
            "mean_phase_corr": float(lsh.mean_phase_corr),
            "rms_phase_corr": float(lsh.rms_phase_corr),
            "det_uncompressed_phase_cov": float(lsh.det_uncompressed_phase_cov),
            "det_uncompressed_phase_corr": float(lsh.det_uncompressed_phase_corr)},
        "neutral_linkage_off_Nc1e13_pure_sampling": {
            "mean_phase_cov": float(nsh.mean_phase_cov),
            "rms_phase_cov": float(nsh.rms_phase_cov),
            "mean_phase_corr": float(nsh.mean_phase_corr),
            "rms_phase_corr": float(nsh.rms_phase_corr)},
        "note": "compressed linkage_off deterministic fixed point at scaled rates separates deterministic copy/recombination association from sampling; compressed-M phase correlations are not claimed as actual-M conservative sampling LD",
        "grid_deterministic_convergence": {
            "rows_solved": int((~sampdf.det_method.astype(str).str.startswith("analytic")).sum()),
            "all_det_success": bool(sampdf.det_success.all()),
            "max_det_residual": float(sampdf.det_residual.max()),
            "linkage_off_Nc1e4_det_phase_corr": float(sampdf[(sampdf.scenario=="linkage_off") & np.isclose(sampdf.Nc,1e4)].iloc[0].det_phase_corr),
            "linkage_off_Nc1e4_det_success": bool(sampdf[(sampdf.scenario=="linkage_off") & np.isclose(sampdf.Nc,1e4)].iloc[0].det_success),
            "linkage_off_Nc1e4_det_residual": float(sampdf[(sampdf.scenario=="linkage_off") & np.isclose(sampdf.Nc,1e4)].iloc[0].det_residual)},
        "amplification_note": "stage4_amplification.tsv reports required levels separately: level_*=required_level_suppression/upper95 versus anchor_*=conditional auxiliary anchor_profile_suppression/upper95; anchor thresholds are not implied by diagnostic benchmarks"}
    metrics["amplification"] = ampdf.to_dict(orient="records")
    metrics["coverage_weights"] = cwdf.to_dict(orient="records")
    cpath = OUT / "stage4_simulation_convergence.tsv"
    if cpath.exists():
        cv = pd.read_csv(cpath, sep="\t")
        metrics["simulation_convergence"] = {
            "rows": int(len(cv)),
            "max_abs_z_total": float(cv[cv.z_diff.notna()].z_diff.abs().max()),
            "rows_total_within_2se": int((cv[cv.z_diff.notna()].z_diff.abs() <= 2).sum()),
            "n_total_comparisons": int(cv.z_diff.notna().sum()),
            "max_abs_z_suppression": float(cv[cv.z_diff_suppression.notna()].z_diff_suppression.abs().max()),
            "max_abs_diff_suppression": float(cv[cv.diff_suppression_conv_minus_prod.notna()].diff_suppression_conv_minus_prod.abs().max()),
            "note": "half-rate runs double M_sim, halve mu/u/r, double Tgen to preserve scaled diffusion parameters"}
    dpath = OUT / "stage4_duration_validation.tsv"
    if dpath.exists():
        dd = pd.read_csv(dpath, sep="\t")
        metrics["duration_validation"] = {"rows": int(len(dd)), "max_abs_z": float(dd.z_diff.abs().max()),
            "max_abs_rel_change": float(dd.rel_change.abs().max()),
            "values": dd.to_dict(orient="records")}
    rpath = OUT / "stage4_recombination_sensitivity.tsv"
    if rpath.exists():
        rv = pd.read_csv(rpath, sep="\t")
        metrics["recombination_sensitivity"] = {"rows": int(len(rv)),
            "d_bp_values": [float(x) for x in sorted(rv.d_bp.unique())],
            "r_phys_min": float(rv.r_phys.min()), "r_phys_max": float(rv.r_phys.max()),
            "suppression_min": float(rv.suppression_vs_exact_unlinked.min()),
            "suppression_max": float(rv.suppression_vs_exact_unlinked.max()),
            "mean_phase_corr_max": float(rv.mean_phase_corr.abs().max()),
            "note": "d=1,20,2000 coverage-dependent joint copying changes both covered-flank weights and recombination; all masking classes retained"}
    metrics["site_density_extension"] = {"rows": int(len(sd)),
        "phase_factor_declines_with_k": bool(all(sd[i]["phase_factor_H1"] >= sd[i+1]["phase_factor_H1"] for i in range(len(sd)-1))),
        "q_bound_independent_of_k_and_phase": True,
        "note": "Q_co bound uses |h(D)|<=delta_max and fixed event budget u for any finite neighbour space/phase/coverage mixture; necessary only and benchmark-only bound is non-binding"}
    def san(o):
        if isinstance(o, dict): return {k: san(v) for k, v in o.items()}
        if isinstance(o, (list, tuple, np.ndarray, pd.Series)): return [san(v) for v in o]
        if isinstance(o, (np.floating, float)) and not math.isfinite(float(o)): return None
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    metrics = san(metrics)
    (OUT / "stage4_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps({k: v for k, v in metrics.items() if k not in ("simulation_validation", "deterministic_limits")}, indent=2)[:5000])


if __name__ == "__main__":
    main()
