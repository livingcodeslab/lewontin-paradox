#!/usr/bin/env python3
"""Stage 4 analysis: control-variate calibration, predictions, budgets, bounds."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy.interpolate import UnivariateSpline
import model as m

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)
LOGNC = np.log(NCS)
LINED = ["single_neighbor", "multi_site", "phase_independent"]
ALLSC = ["neutral", "unlinked_biased", "single_neighbor", "multi_site", "phase_independent"]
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


def main():
    sim = pd.read_csv(OUT / "stage4_simulation_predictions.tsv", sep="\t")
    sim = sim.sort_values(["Nc", "scenario"]).reset_index(drop=True)
    assert len(sim) == 37 * 5, len(sim)
    piv = {s: sim[sim.scenario == s].sort_values("Nc").reset_index(drop=True) for s in ALLSC}
    for s, sub in piv.items(): assert np.allclose(sub.Nc.to_numpy(), NCS, rtol=1e-9)
    # Exact Stage 2 baselines
    ex_neut = []; ex_unl = []
    for Nc in NCS:
        pn, en = m.stage2_baseline("neutral", Nc)
        pu, eu = m.stage2_baseline("direct", Nc)
        ex_neut.append((pn, en)); ex_unl.append((pu, eu))
    # Raw validation of neutral and unlinked simulation controls
    val_rows = []
    for sc, kind in (("neutral", "neutral"), ("unlinked_biased", "direct")):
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
    } for sc in ("neutral", "unlinked_biased") for comp in ("total", "H", "Q")}

    rng = np.random.default_rng(20261228)
    # Control-variate spline calibration: linked/unlinked simulation component log ratios
    # applied to exact Stage 2 direct baseline.
    U = piv["unlinked_biased"]
    cal = {}
    for sc in LINED:
        L = piv[sc]
        res = {}
        for comp, col, secol, basekey, bcol in (
                ("H", "mean_H", "se_H", "pi_ch", "beta_pi_ch"),
                ("Q", "mean_Q", "se_Q", "pi_co", "beta_pi_co")):
            y = np.log(L[col].to_numpy() / U[col].to_numpy())
            sig = np.sqrt((L[secol].to_numpy() / L[col].to_numpy()) ** 2 +
                          (U[secol].to_numpy() / U[col].to_numpy()) ** 2)
            spl = UnivariateSpline(LOGNC, y, w=1.0 / np.maximum(sig, 1e-12), k=3, s=float(len(LOGNC)))
            resid = float(np.sum(((y - spl(LOGNC)) / sig) ** 2))
            base = np.array([(ex_unl[i][0][basekey]) for i in range(len(NCS))])
            base_beta = np.array([(ex_unl[i][1][bcol]) for i in range(len(NCS))])
            val = base * np.exp(spl(LOGNC)); bet = base_beta + spl.derivative()(LOGNC)
            boot_v = []; boot_b = []
            for _ in range(B_BOOT):
                Ls = rng.normal(L[col].to_numpy(), L[secol].to_numpy())
                Us = rng.normal(U[col].to_numpy(), U[secol].to_numpy())
                Ls = np.maximum(Ls, 1e-300); Us = np.maximum(Us, 1e-300)
                yb = np.log(Ls / Us)
                sigb = np.sqrt((L[secol].to_numpy() / Ls) ** 2 + (U[secol].to_numpy() / Us) ** 2)
                spb = UnivariateSpline(LOGNC, yb, w=1.0 / np.maximum(sigb, 1e-12), k=3, s=float(len(LOGNC)))
                boot_v.append(base * np.exp(spb(LOGNC)))
                boot_b.append(base_beta + spb.derivative()(LOGNC))
            bv = np.array(boot_v); bb = np.array(boot_b)
            lo = np.minimum(np.percentile(bv, 2.5, axis=0), val)
            hi = np.maximum(np.percentile(bv, 97.5, axis=0), val)
            blo = np.minimum(np.percentile(bb, 2.5, axis=0), bet)
            bhi = np.maximum(np.percentile(bb, 97.5, axis=0), bet)
            res[comp] = dict(val=val, vlo=lo, vhi=hi, beta=bet, blo=blo, bhi=bhi, resid=resid,
                             spline=spl, base_beta=base_beta)
        H = res["H"]["val"]; Q = res["Q"]["val"]; T = H + Q
        bH = res["H"]["beta"]; bQ = res["Q"]["beta"]; bT = (H * bH + Q * bQ) / T
        def ciboot(key, comp="H"):
            pass
        res["total"] = dict(val=T,
            vlo=np.minimum(res["H"]["vlo"] + res["Q"]["vlo"], T),
            vhi=np.maximum(res["H"]["vhi"] + res["Q"]["vhi"], T),
            beta=bT, blo=np.minimum((H * res["H"]["blo"] + Q * res["Q"]["blo"]) / T, bT),
            bhi=np.maximum((H * res["H"]["bhi"] + Q * res["Q"]["bhi"]) / T, bT))
        cal[sc] = res

    # Build prediction rows
    rows = []
    for i, Nc in enumerate(NCS):
        pn, en = ex_neut[i]; pu, eu = ex_unl[i]
        # neutral and unlinked exact focal predictions
        for sc in ALLSC:
            simr = piv[sc].iloc[i]
            if sc == "neutral":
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
                base = dict(pi_ch=float(c["H"]["val"][i]), pi_co=float(c["Q"]["val"][i]),
                    pi_total=float(c["total"]["val"][i]),
                    pi_ch_lo=float(c["H"]["vlo"][i]), pi_ch_hi=float(c["H"]["vhi"][i]),
                    pi_co_lo=float(c["Q"]["vlo"][i]), pi_co_hi=float(c["Q"]["vhi"][i]),
                    pi_total_lo=float(c["total"]["vlo"][i]), pi_total_hi=float(c["total"]["vhi"][i]),
                    beta_pi_ch=float(c["H"]["beta"][i]), beta_pi_co=float(c["Q"]["beta"][i]),
                    beta_pi_total=float(c["total"]["beta"][i]),
                    beta_pi_ch_lo=float(c["H"]["blo"][i]), beta_pi_ch_hi=float(c["H"]["bhi"][i]),
                    beta_pi_co_lo=float(c["Q"]["blo"][i]), beta_pi_co_hi=float(c["Q"]["bhi"][i]),
                    beta_pi_total_lo=float(c["total"]["blo"][i]), beta_pi_total_hi=float(c["total"]["bhi"][i]))
            row = dict(scenario=sc, Nc=float(Nc), M_actual=float(simr.M_actual), M_sim=float(simr.M_sim),
                mu_sim=float(simr.mu_sim), u_sim=float(simr.u_sim), delta=float(simr.delta),
                r_eff=float(simr.r_eff), r_sim=float(simr.r_sim), Tgen=float(simr.Tgen),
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
                "se_total","se_H","se_Q","se_mismatch","se_absD","se_D2","se_phase_cov","se_phase_corr",
                "se_neighbor_corr","se_qn","se_pS"]})
            # exact mismatch metrics for neutral/unlinked where defined
            if sc == "neutral":
                row["mismatch_density"] = float(3.0 * pn["pi_ch"])
                row["se_mismatch_density"] = 0.0
            elif sc == "unlinked_biased":
                row["mismatch_density"] = float(pu["pi_ch"])
                row["se_mismatch_density"] = 0.0
            else:
                row["mismatch_density"] = float(simr.mean_mismatch)
                row["se_mismatch_density"] = float(simr.se_mismatch)
            row["suppression_total_unlinked"] = float(1.0 - row["pi_total"] / row["stage2_unlinked_pi_total"])
            row["suppression_total_neutral"] = float(1.0 - row["pi_total"] / row["stage2_neutral_pi_total"])
            if sc in LINED:
                # suppression CI from calibrated total bounds
                row["suppression_total_unlinked_lo"] = float(1.0 - row["pi_total_hi"] / row["stage2_unlinked_pi_total"])
                row["suppression_total_unlinked_hi"] = float(1.0 - row["pi_total_lo"] / row["stage2_unlinked_pi_total"])
            else:
                row["suppression_total_unlinked_lo"] = np.nan
                row["suppression_total_unlinked_hi"] = np.nan
            rows.append(row)
    pred = pd.DataFrame(rows).sort_values(["Nc", "scenario"]).reset_index(drop=True)
    pred.to_csv(OUT / "stage4_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    # Mismatch/phase table
    mp = pred[["scenario","Nc","mismatch_density","se_mismatch_density","mean_absD","se_absD",
               "mean_D2","se_D2","mean_phase_cov","se_phase_cov","mean_phase_corr","se_phase_corr",
               "mean_neighbor_corr","se_neighbor_corr","mean_qn","se_qn","mean_pS","se_pS"]].copy()
    mp.to_csv(OUT / "stage4_mismatch_phase.tsv", sep="\t", index=False, float_format="%.12g")

    # Summmary selected points
    srows = []
    for sc in ALLSC:
        sub = pred[pred.scenario == sc]
        for target in [1e4,1e6,1e8,1e9,1e10,1e13]:
            rr = sub.iloc[(sub.Nc - target).abs().argmin()]
            if abs(float(rr.Nc) - target) > 0.35 * target: continue
            srows.append(dict(scenario=sc, Nc=float(rr.Nc), pi_ch=float(rr.pi_ch), pi_co=float(rr.pi_co),
                pi_total=float(rr.pi_total), beta_pi_total=float(rr.beta_pi_total),
                suppression_total_unlinked=float(rr.suppression_total_unlinked),
                mismatch_density=float(rr.mismatch_density),
                mean_phase_corr=float(rr.mean_phase_corr), mean_absD=float(rr.mean_absD)))
    pd.DataFrame(srows).to_csv(OUT / "stage4_summary.tsv", sep="\t", index=False, float_format="%.12g")

    # Suppression budgets and universal collective thresholds
    Uex = np.array([ex_unl[i][0]["pi_total"] for i in range(len(NCS))])
    Bex = np.array([ex_unl[i][1]["beta_pi_total"] for i in range(len(NCS))])
    dz = np.diff(LOGNC)
    Tprof = np.empty_like(Uex); Tprof[0] = Uex[0]
    for i in range(1, len(NCS)):
        Tprof[i] = min(Uex[i], m.TARGET_LEVEL, Tprof[i-1] * math.exp(0.1 * dz[i-1]))
    Sprof = 1.0 - Tprof / Uex
    req_level = np.maximum(0.0, 1.0 - m.TARGET_LEVEL / Uex)
    th_rows = []
    for i, Nc in enumerate(NCS):
        M = 0.2 * float(Nc)
        th = m.collective_thresholds(M, Tprof[i], m.U, m.DELTA_MAX_PROB)
        th_level = m.collective_thresholds(M, m.TARGET_LEVEL, m.U, m.DELTA_MAX_PROB)
        th_cal = m.collective_thresholds(M, Tprof[i], m.U, m.DELTA)
        th_rows.append(dict(Nc=float(Nc), M_actual=M, unlinked_total=float(Uex[i]),
            unlinked_beta_total=float(Bex[i]), required_level_suppression=float(req_level[i]),
            required_profile_target=float(Tprof[i]), required_profile_suppression=float(Sprof[i]),
            q_bound_calibrated=float(m.q_collective_lower_bound(M, m.U, m.DELTA)),
            q_bound_max_bias=float(th["q_bound_max_amplitude"]),
            max_total_suppression_bound_max_bias=float(max(0.0, 1.0 - th["q_bound_max_amplitude"] / Uex[i])),
            necessary_u_delta_profile=float(th["required_u_delta"]),
            necessary_delta_fixed_u_profile=float(th["required_delta_fixed_u"]),
            necessary_u_fixed_max_delta_profile=float(th["required_u_fixed_delta"]),
            necessary_u_fixed_max_delta_over_calibrated=float(th["required_u_fixed_delta"] / m.U),
            necessary_delta_fixed_u_over_calibrated=float(th["required_delta_fixed_u"] / m.DELTA),
            necessary_delta_fixed_u_within_max_bias=bool(th["required_delta_fixed_u"] <= m.DELTA_MAX_PROB),
            necessary_u_fixed_max_delta_level_target=float(th_level["required_u_fixed_delta"]),
            necessary_delta_fixed_u_level_target=float(th_level["required_delta_fixed_u"]),
            necessary_u_delta_profile_calibrated=float(th_cal["required_u_delta"])))
    thdf = pd.DataFrame(th_rows)
    thdf.to_csv(OUT / "stage4_thresholds.tsv", sep="\t", index=False, float_format="%.12g")

    brows = []
    for sc in LINED:
        L = pred[pred.scenario == sc].sort_values("Nc").reset_index(drop=True)
        Tl = L.pi_total.to_numpy(); Tl_lo = L.pi_total_lo.to_numpy(); Tl_hi = L.pi_total_hi.to_numpy()
        bL = L.beta_pi_total.to_numpy(); bL_lo = L.beta_pi_total_lo.to_numpy(); bL_hi = L.beta_pi_total_hi.to_numpy()
        S = 1.0 - Tl / Uex; S_lo = 1.0 - Tl_hi / Uex; S_hi = 1.0 - Tl_lo / Uex
        # independent finite-difference derivative of the suppression curve S(log N)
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
                required_level_suppression=float(req_level[i]), required_profile_suppression=float(Sprof[i]),
                required_profile_target=float(Tprof[i]),
                level_ok_linked=level_ok, elasticity_ok_linked=elast_ok,
                simultaneous_linked=bool(level_ok and elast_ok),
                level_ok_upper95=bool(Tl_hi[i] <= m.TARGET_LEVEL),
                elasticity_ok_interval=bool(bL_lo[i] <= 0.1 and bL_hi[i] >= 0.0),
                q_bound_calibrated=float(thdf.q_bound_calibrated.iloc[i]),
                q_bound_max_bias=float(thdf.q_bound_max_bias.iloc[i]),
                max_suppression_bound_max_bias=float(thdf.max_total_suppression_bound_max_bias.iloc[i]),
                necessary_u_delta_profile=float(thdf.necessary_u_delta_profile.iloc[i]),
                necessary_delta_fixed_u_profile=float(thdf.necessary_delta_fixed_u_profile.iloc[i]),
                necessary_u_fixed_max_delta_profile=float(thdf.necessary_u_fixed_max_delta_profile.iloc[i]),
                necessary_u_fixed_max_delta_over_calibrated=float(thdf.necessary_u_fixed_max_delta_over_calibrated.iloc[i])))
    bdf = pd.DataFrame(brows)
    bdf.to_csv(OUT / "stage4_suppression_budget.tsv", sep="\t", index=False, float_format="%.12g")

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
                elrows.append(dict(scenario=sc, component=comp, Nc=float(Nc),
                    beta_stored=float(sub[bcol].iloc[i]), beta_fd=float(bfd[i]),
                    abs_diff_fd=float(abs(bfd[i] - sub[bcol].iloc[i])),
                    beta_raw_mc_fd=(float(braw[i]) if comp == "pi_total" else np.nan),
                    se_beta_raw_mc_fd=(float(sraw[i]) if comp == "pi_total" else np.nan)))
    eldf = pd.DataFrame(elrows)
    eldf.to_csv(OUT / "stage4_elasticity_validation.tsv", sep="\t", index=False, float_format="%.12g")
    unit, _ = log_fd_derivative(NCS, np.zeros(len(NCS)), dln)
    assert np.allclose(unit, 1.0, atol=1e-11)

    # Deterministic high-population limits
    det_rows = []
    for label, kmax, proj, delta in (("neutral_k2",2,0,0.0), ("unlinked_biased",0,0,m.DELTA),
                                     ("single_neighbor",1,0,m.DELTA), ("multi_site",2,0,m.DELTA),
                                     ("phase_independent",2,1,m.DELTA)):
        rdet = m.deterministic_map(kmax, mu=m.MU, u=m.U, delta=delta, r=0.0, phase_project=bool(proj))
        det_rows.append(dict(scenario=label, pi_ch=rdet["pi_ch"], pi_co=rdet["pi_co"],
                             pi_total=rdet["pi_total"], iterations=rdet["iterations"]))
    detdf = pd.DataFrame(det_rows); detdf.to_csv(OUT / "stage4_deterministic_limits.tsv", sep="\t", index=False, float_format="%.12g")

    # Metrics
    metrics = {"stage": 4, "run": "d-20261227T124609-d028f4ff", "base_commit": "2497408",
        "status": "bounded_collective_tract_model_uncertainty_bounded",
        "primary_grid": {"Nc_min": 1e4, "Nc_max": 1e13, "n": 37, "mapping": "Ne=0.1Nc, M=0.2Nc"},
        "model": {"focal_bases": 4, "neighbors_kmax": 2, "copy_rule": "pairwise tract sign(D) 1/2+delta*sgn(F+sum y)",
            "u": m.U, "delta": m.DELTA, "S0": m.S0, "delta_max_probability": m.DELTA_MAX_PROB,
            "tract_recomb_eff": float(m.r_effective(1.0, m.R_BP_DEFAULT)),
            "tract_event_budget": "fixed u=7.87e-6 and delta=0.178 across k=0,1,2 and phase controls"},
        "simulation": {"method": "rescaled 16/8/4-state WF; rates preserve M*mu, M*u, M*r; Tgen=max(3e5,5000/(M_actual*mu),30/mu_sim); GSL binomial; distinct splitmix streams",
            "replicates_primary": int(sim.replicates.iloc[0]),
            "M_sim_min": float(sim.M_sim.min()), "M_sim_max": float(sim.M_sim.max()),
            "mu_sim_max": float(sim.mu_sim.max()), "u_sim_max": float(sim.u_sim.max()),
            "r_sim_max": float(sim.r_sim.max()), "Tgen_min": float(sim.Tgen.min()), "Tgen_max": float(sim.Tgen.max()),
            "control_variate": "component linked/unlinked simulation log-ratio spline applied to exact Stage 2 direct baseline; 256 bootstrap"},
        "simulation_validation": val_metrics,
        "calibration_spline_residuals": {sc: {"H": cal[sc]["H"]["resid"], "Q": cal[sc]["Q"]["resid"]} for sc in LINED},
        "elasticity_validation": {"rows": int(len(eldf)),
            "max_abs_fd_stored_linked_total_interior": float(eldf[(eldf.scenario.isin(LINED))&(eldf.component=="pi_total")].iloc[2:-2].abs_diff_fd.max()) if False else
                float(max(eldf[(eldf.scenario==sc)&(eldf.component=="pi_total")].iloc[2:-2].abs_diff_fd.max() for sc in LINED)),
            "unit_elasticity_max_error": float(np.max(np.abs(unit-1.0)))},
        "deterministic_limits": detdf.to_dict(orient="records"),
        "thresholds": {"Nc": float(thdf.loc[thdf.necessary_u_fixed_max_delta_profile.idxmax(), "Nc"]),
            "max_required_u_delta_profile": float(thdf.necessary_u_delta_profile.max()),
            "max_required_delta_fixed_u": float(thdf.necessary_delta_fixed_u_profile.max()),
            "max_required_u_fixed_max_delta": float(thdf.necessary_u_fixed_max_delta_profile.max()),
            "max_required_u_fixed_max_delta_over_calibrated": float(thdf.necessary_u_fixed_max_delta_profile.max() / m.U),
            "max_required_delta_fixed_u_over_calibrated_delta": float(thdf.necessary_delta_fixed_u_profile.max() / m.DELTA),
            "at_Nc1e6": thdf.loc[np.isclose(thdf.Nc, 1e6)].to_dict(orient="records")[0],
            "q_bound_max_bias_max": float(thdf.q_bound_max_bias.max()),
            "max_suppression_bound_max_bias_max": float(thdf.max_total_suppression_bound_max_bias.max()),
            "pointwise_level_required_delta_max_Nc": float(thdf.necessary_delta_fixed_u_level_target.max()),
            "pointwise_level_required_u_fixed_delta_max_over_calibrated": float((thdf.necessary_u_fixed_max_delta_level_target / m.U).max())},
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
            "suppression_min": float(b.suppression_total.min()),
            "suppression_max": float(b.suppression_total.max()),
            "suppression_hi_max": float(b.suppression_total_hi.max()),
            "required_level_suppression_max": float(b.required_level_suppression.max()),
            "required_profile_suppression_max": float(b.required_profile_suppression.max()),
            "max_abs_beta_relation_residual": float(b.beta_relation_residual.abs().max()),
            "max_abs_profile_minus_actual": float((b.required_profile_suppression - b.suppression_total).abs().max()),
            "q_bound_calibrated_max": float(b.q_bound_calibrated.max()),
            "min_q_bound_max_bias": float(b.q_bound_max_bias.min()),
            "max_suppression_bound_max_bias": float(b.max_suppression_bound_max_bias.max()),
        }
    # convergence/duration/recombination sensitivity summaries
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
            "note": "half-rate runs double M_sim, halve mu/u/r, double Tgen to preserve scaled time"}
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
            "r_eff_min": float(rv.r_eff.min()), "r_eff_max": float(rv.r_eff.max()),
            "suppression_min": float(rv.suppression_vs_exact_unlinked.min()),
            "suppression_max": float(rv.suppression_vs_exact_unlinked.max()),
            "mean_phase_corr_max": float(rv.mean_phase_corr.max())}
    metrics["site_density_extension"] = {"rows": int(len(sd)),
        "phase_factor_declines_with_k": bool(all(sd[i]["phase_factor_H1"] >= sd[i+1]["phase_factor_H1"] for i in range(len(sd)-1))),
        "q_bound_independent_of_k_and_phase": True,
        "note": "universal Q_co bound uses only |h(D)|<=delta_max and fixed event budget u; no finite k or phase coherence escapes it"}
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
