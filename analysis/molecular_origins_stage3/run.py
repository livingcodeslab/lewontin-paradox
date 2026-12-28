#!/usr/bin/env python3
"""Run Stage 3 joint linked model, linkage sensitivity and suppression budget."""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from model import (
    predict_scenario, local_elasticities, focal_fixed_B,
    local_elasticity_fixed_B, required_B_for_level,
    A_CLASS, MU, U, DELTA, S0, NE_OVER_NC, R_BP_DEFAULT, D_DEFAULT,
    TARGET_LEVEL, tract_kernel, r_physical, r_effective, linkage_factor,
    finite_n_efficacy, EFFICACY_C,
)

OUT = Path(__file__).resolve().parent
SCENARIOS = ["neutral", "unlinked_direct", "unlinked_saturating", "linked_direct", "linked_saturating"]
BIASED = ["direct", "saturating"]


def contiguous_ranges(sub, flag_col):
    sub = sub.sort_values("Nc").reset_index(drop=True)
    flags = sub[flag_col].to_numpy(bool)
    out = []; i = 0
    while i < len(sub):
        if not flags[i]:
            i += 1; continue
        j = i
        while j + 1 < len(sub) and flags[j + 1]:
            j += 1
        out.append(dict(start_Nc=float(sub.loc[i, "Nc"]), end_Nc=float(sub.loc[j, "Nc"]),
                        start_log10Nc=float(np.log10(sub.loc[i, "Nc"])),
                        end_log10Nc=float(np.log10(sub.loc[j, "Nc"])), n_points=int(j - i + 1)))
        i = j + 1
    return out


def main():
    Ncs = np.logspace(2, 13, 45)
    rows = []
    for sc in SCENARIOS:
        for Nc in Ncs:
            r = predict_scenario(sc, float(Nc))
            el = local_elasticities(sc, float(Nc))
            r.update(el)
            rn = predict_scenario("neutral", float(Nc))
            r["ratio_pi_co_to_neutral"] = r["pi_co"] / rn["pi_co"]
            r["ratio_total_to_neutral"] = r["pi_total"] / rn["pi_total"]
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage3_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    # Summary
    sm = []
    for sc in SCENARIOS:
        sub = df[df.scenario == sc]
        for lab, target in [("Nc1e2",1e2),("Nc1e6",1e6),("Nc1e8",1e8),("Nc1e9",1e9),
                            ("Nc1e10",1e10),("Nc1e13",1e13)]:
            rr = sub.iloc[(sub.Nc-target).abs().argmin()]
            if abs(float(rr.Nc)-target)>0.35*target: continue
            row = dict(census_label=lab)
            row.update({k: rr[k] for k in ["scenario","linkage","bias_mode","Nc","Ne","M","M_eff",
                       "pi_ch","pi_co","pi_total","beta_pi_ch","beta_pi_co","beta_pi_total",
                       "B_link","K_d","r_eff","s_eff","suppression_pi_co","suppression_total"]})
            sm.append(row)
    summary = pd.DataFrame(sm)
    summary.to_csv(OUT / "stage3_summary.tsv", sep="\t", index=False, float_format="%.12g")

    # Suppression budget: continuous level root and continuous elasticity intervals
    budget_rows = []
    dense_logB = np.linspace(-18.0, 0.0, 181)
    for mode in BIASED:
        base_name = mode
        for Nc in Ncs:
            base = predict_scenario("unlinked_" + mode, float(Nc))
            lk = predict_scenario("linked_" + mode, float(Nc))
            H = float(lk["pi_ch"]); beta = float(lk["beta_param"])
            Qu = float(lk["pi_co_unlinked"]); Ql = float(lk["pi_co"])
            Tu = float(lk["pi_total_unlinked"]); Tl = float(lk["pi_total"])
            Blev = required_B_for_level(base_name, float(Nc))
            # Evaluate continuous curves over logB; refine boundaries with brentq.
            bt_vals = []
            T_vals = []
            for lb in dense_logB:
                B = math.exp(lb)
                Ht, Qt, Tt, qid, _ = focal_fixed_B(base_name, float(Nc), B)
                bt = local_elasticity_fixed_B(base_name, float(Nc), B)["beta_pi_total"]
                bt_vals.append(bt); T_vals.append(Tt)
            bt_vals = np.array(bt_vals); T_vals = np.array(T_vals)
            # min beta under level constraint B <= Blev (level increases with B)
            level_idx = dense_logB <= (math.log(Blev) if np.isfinite(Blev) else -99)
            # refine min beta in level range: evaluate at Blev and dense points
            if np.isfinite(Blev):
                bt_at_lev, T_at_lev, _ = (lambda x: (x[0], x[1], x[2]))(
                    (lambda e: (e["beta_pi_total"], focal_fixed_B(base_name, float(Nc), Blev)[2], e))(local_elasticity_fixed_B(base_name, float(Nc), Blev)))
                btslev = list(bt_vals[level_idx]) + [bt_at_lev]
                min_beta_level = float(min(btslev))
            else:
                bt_at_lev = np.nan; min_beta_level = np.nan
            # continuous brackets for beta_total <= 0.1 boundaries
            def beta_minus_hi(lb):
                return local_elasticity_fixed_B(base_name, float(Nc), math.exp(lb))["beta_pi_total"] - 0.1
            crossings = []
            for i in range(len(dense_logB)-1):
                lb0, lb1 = dense_logB[i], dense_logB[i+1]
                v0, v1 = bt_vals[i]-0.1, bt_vals[i+1]-0.1
                if v0 == 0:
                    crossings.append(lb0)
                elif v0*v1 < 0:
                    try:
                        crossings.append(brentq(beta_minus_hi, lb0, lb1, xtol=1e-13, rtol=1e-13))
                    except Exception:
                        pass
            # Determine elasticity-feasible intervals using continuous brentq crossing roots.
            bounds = sorted(set([-18.0, 0.0] + [float(c) for c in crossings]))
            elastic_intervals = []
            for k in range(len(bounds) - 1):
                a0, a1 = bounds[k], bounds[k + 1]
                if a1 - a0 <= 1e-12:
                    continue
                mid = 0.5 * (a0 + a1)
                bt_mid = local_elasticity_fixed_B(base_name, float(Nc), math.exp(mid))["beta_pi_total"]
                if 0.0 <= bt_mid <= 0.1:
                    elastic_intervals.append([float(a0), float(a1)])
            # T increases with B at fixed Nc, so min T over an elasticity interval occurs at its lower B endpoint
            min_T_elastic = np.nan
            if elastic_intervals:
                mins = []
                for a0, a1 in elastic_intervals:
                    # evaluate at lower endpoint and a small interior point; also guard endpoint root
                    for lbv in (a0, a0 + min(1e-8, 0.25 * (a1 - a0)), 0.5 * (a0 + a1)):
                        if -18.0 <= lbv <= 0.0:
                            mins.append(focal_fixed_B(base_name, float(Nc), math.exp(lbv))[2])
                min_T_elastic = float(min(mins))
            # Check if any elasticity interval overlaps level region <= logBlev
            logBlev = math.log(Blev) if np.isfinite(Blev) else -np.inf
            overlap = False
            for a0,a1 in elastic_intervals:
                if a0 <= logBlev + 1e-12:
                    overlap = True
            # actual linked flags
            level_u = Tu <= TARGET_LEVEL
            level_l = Tl <= TARGET_LEVEL
            urow = df[(df.scenario == "unlinked_" + mode) & np.isclose(df.Nc, Nc)].iloc[0]
            lrow = df[(df.scenario == "linked_" + mode) & np.isclose(df.Nc, Nc)].iloc[0]
            e_u = 0.0 <= float(urow["beta_pi_total"]) <= 0.1
            e_l = 0.0 <= float(lrow["beta_pi_total"]) <= 0.1
            budget_rows.append(dict(
                bias_mode=mode, Nc=float(Nc), M=float(lrow["M"]), pi_ch=H, beta_param=float(lrow["beta_param"]),
                pi_co_unlinked=Qu, pi_co_linked=Ql, pi_total_unlinked=Tu, pi_total_linked=Tl,
                suppression_pi_co=float(lrow["suppression_pi_co"]), suppression_total=float(lrow["suppression_total"]),
                B_link=float(lrow["B_link"]), M_eff=float(lrow["M_eff"]), K_d=float(lrow["K_d"]), r_eff=float(lrow["r_eff"]),
                s_eff=float(lrow["s_eff"]),
                beta_total_unlinked=float(urow["beta_pi_total"]), beta_total_linked=float(lrow["beta_pi_total"]),
                level_unlinked_ok=bool(level_u), level_linked_ok=bool(level_l),
                elasticity_unlinked_ok=bool(e_u), elasticity_linked_ok=bool(e_l),
                simultaneous_unlinked=bool(level_u and e_u), simultaneous_linked=bool(level_l and e_l),
                required_B_level=float(Blev) if np.isfinite(Blev) else np.nan,
                min_beta_under_level=float(min_beta_level) if np.isfinite(min_beta_level) else np.nan,
                min_total_under_elasticity=float(min_T_elastic) if np.isfinite(min_T_elastic) else np.nan,
                continuous_overlap=bool(overlap),
                elasticity_intervals_json=json.dumps(elastic_intervals),
            ))
    budget = pd.DataFrame(budget_rows)
    budget.to_csv(OUT / "stage3_suppression_budget.tsv", sep="\t", index=False, float_format="%.12g")

    # Linkage parameter sensitivity sweeps
    sens_rows = []
    d_list = [0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 37.0, 50.0, 100.0, 300.0, 725.0, 2000.0]
    for mode in BIASED:
        for d in d_list:
            for Nc in [1e6, 1e8, 1e9, 1e10, 1e12]:
                r = predict_scenario("linked_" + mode, float(Nc), d=d, r_bp=R_BP_DEFAULT)
                el = local_elasticities("linked_" + mode, float(Nc), d=d, r_bp=R_BP_DEFAULT)
                sens_rows.append(dict(sweep="separation", bias_mode=mode, d_bp=d, r_bp=R_BP_DEFAULT,
                                      s_scale=1.0, Nc=float(Nc), M=float(r["M"]), M_eff=float(r["M_eff"]),
                                      pi_ch=r["pi_ch"], pi_co=r["pi_co"], pi_total=r["pi_total"],
                                      beta_total=el["beta_pi_total"], K_d=r["K_d"], r_phys=r["r_phys"],
                                      r_eff=r["r_eff"], B_link=r["B_link"],
                                      suppression_total=r["suppression_total"]))
        for rbp in [0.0, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5]:
            for Nc in [1e8, 1e9, 1e10]:
                r = predict_scenario("linked_" + mode, float(Nc), d=1.0, r_bp=rbp)
                el = local_elasticities("linked_" + mode, float(Nc), d=1.0, r_bp=rbp)
                sens_rows.append(dict(sweep="r_bp", bias_mode=mode, d_bp=1.0, r_bp=rbp,
                                      s_scale=1.0, Nc=float(Nc), M=float(r["M"]), M_eff=float(r["M_eff"]),
                                      pi_ch=r["pi_ch"], pi_co=r["pi_co"], pi_total=r["pi_total"],
                                      beta_total=el["beta_pi_total"], K_d=r["K_d"], r_phys=r["r_phys"],
                                      r_eff=r["r_eff"], B_link=r["B_link"],
                                      suppression_total=r["suppression_total"]))
        for ss in [0.01, 0.1, 0.3, 1.0, 3.0, 10.0]:
            r = predict_scenario("linked_" + mode, 1e9, d=1.0, r_bp=R_BP_DEFAULT, s_scale=ss)
            el = local_elasticities("linked_" + mode, 1e9, d=1.0, r_bp=R_BP_DEFAULT, s_scale=ss)
            sens_rows.append(dict(sweep="s_scale", bias_mode=mode, d_bp=1.0, r_bp=R_BP_DEFAULT,
                                  s_scale=ss, Nc=1e9, M=float(r["M"]), M_eff=float(r["M_eff"]),
                                  pi_ch=r["pi_ch"], pi_co=r["pi_co"], pi_total=r["pi_total"],
                                  beta_total=el["beta_pi_total"], K_d=r["K_d"], r_phys=r["r_phys"],
                                  r_eff=r["r_eff"], B_link=r["B_link"],
                                  suppression_total=r["suppression_total"]))
    sens = pd.DataFrame(sens_rows)
    sens.to_csv(OUT / "stage3_linkage_sensitivity.tsv", sep="\t", index=False, float_format="%.12g")

    # Constant-B sweep: check for any (B,Nc) satisfying both benchmarks
    microscopic_rows = []
    B_grid = np.logspace(-12, 0, 61)
    for mode in BIASED:
        for B in B_grid:
            for Nc in Ncs:
                H,Q,T,qid,base = focal_fixed_B(mode, float(Nc), B)
                if T > TARGET_LEVEL:
                    continue
                el = local_elasticity_fixed_B(mode, float(Nc), B)
                bt = el["beta_pi_total"]
                microscopic_rows.append(dict(bias_mode=mode,B=float(B),Nc=float(Nc),pi_total=float(T),
                                             beta_total=float(bt),simultaneous=bool(0<=bt<=0.1)))
    sweep = pd.DataFrame(microscopic_rows, columns=["bias_mode","B","Nc","pi_total","beta_total","simultaneous"])
    sweep.to_csv(OUT / "stage3_constant_B_simultaneous.tsv", sep="\t", index=False, float_format="%.12g")

    metrics = {
        "base_commit": "b4889f3",
        "model": {
            "joint_haplotypes": 8,
            "mutation": "focal Jukes-Cantor mu/3 to each other base; neighbor symmetric class flip a=2mu/3",
            "copying_selection": "additive genic selection s_eff at focal W/S and neighbor W/S; F applied once",
            "tract_kernel": "K(d)=sum w_i exp(-q_i d), corrected mixture f=(0.99475,0.00525), m=(16.9,724.7)",
            "recombination": "r_phys=min(1/2,1-(1-r_bp)^d); r_eff=min(1/2,1-(1-r_phys)(1-u(1-K)))",
            "linkage_closure": f"B_N=exp[-(a/(s_eff+r_eff))*g(M s_eff)], g(u)=u^2/({EFFICACY_C}+u^2), M_eff=B_N*M",
            "calibration": {"mu": MU, "u": U, "delta": DELTA, "s0": S0,
                            "r_bp_default": R_BP_DEFAULT, "d_default_bp": D_DEFAULT,
                            "note": "r_bp exploratory typical vertebrate rate; sensitivity swept 0-1e-5"},
        },
        "grid": {"min": 1e2, "max": 1e13, "n": 45, "mapping": "Ne=0.1Nc, M=0.2Nc"},
        "thresholds": {"pi_total_target": TARGET_LEVEL, "beta_total_target": [0.0, 0.1]},
        "scenarios": {},
        "suppression_budget": {},
        "sensitivity": {},
        "sweep": {},
    }
    for sc in SCENARIOS:
        sub = df[df.scenario == sc].sort_values("Nc")
        metrics["scenarios"][sc] = {
            "n_rows": int(len(sub)),
            "pi_ch_last": float(sub.iloc[-1].pi_ch), "pi_co_last": float(sub.iloc[-1].pi_co),
            "pi_total_last": float(sub.iloc[-1].pi_total),
            "beta_ch_last": float(sub.iloc[-1].beta_pi_ch),
            "beta_co_last": float(sub.iloc[-1].beta_pi_co),
            "beta_total_last": float(sub.iloc[-1].beta_pi_total),
            "beta_total_min": float(sub.beta_pi_total.min()),
            "beta_total_max": float(sub.beta_pi_total.max()),
            "suppression_total_min": float(sub.suppression_total.min()),
            "suppression_total_max": float(sub.suppression_total.max()),
            "simultaneous_points": int(((sub.pi_total <= TARGET_LEVEL) &
                                       (sub.beta_pi_total >= 0) & (sub.beta_pi_total <= 0.1)).sum()),
        }
    for mode in BIASED:
        b = budget[budget.bias_mode == mode].sort_values("Nc")
        metrics["suppression_budget"][mode] = {
            "actual_B_min": float(b.B_link.min()), "actual_B_max": float(b.B_link.max()),
            "max_suppression_pct": float(100.0 * b.suppression_total.max()),
            "level_ok_points": int(b.level_linked_ok.sum()),
            "elasticity_ok_points": int(b.elasticity_linked_ok.sum()),
            "simultaneous_linked_points": int(b.simultaneous_linked.sum()),
            "simultaneous_unlinked_points": int(b.simultaneous_unlinked.sum()),
            "level_linked_ranges": contiguous_ranges(b, "level_linked_ok"),
            "elasticity_linked_ranges": contiguous_ranges(b, "elasticity_linked_ok"),
            "simultaneous_linked_ranges": contiguous_ranges(b, "simultaneous_linked"),
            "continuous_B_overlap_any": bool(b.continuous_overlap.any()),
            "min_beta_under_level": float(b.min_beta_under_level.min()),
            "min_total_under_elasticity": float(b.min_total_under_elasticity.min()),
            "required_B_level_min": float(b.required_B_level.min()) if np.isfinite(b.required_B_level).any() else np.nan,
            "required_B_level_max": float(b.required_B_level.max()) if np.isfinite(b.required_B_level).any() else np.nan,
        }
    # Covariance bound across all linked rows
    for sc in ["linked_direct","linked_saturating"]:
        sub = df[df.scenario == sc]
        ratio = (2.0*sub.identity_covariance_C.abs() / sub.qid)
        metrics["scenarios"][sc]["max_abs_C_over_Q_half"] = float(ratio.max())
    for mode in BIASED:
        s = sens[(sens.sweep == "separation") & (sens.bias_mode == mode)]
        metrics["sensitivity"][mode] = {
            "B_at_d0_Nc1e9": float(s[(s.d_bp == 0) & (s.Nc == 1e9)].B_link.iloc[0]),
            "B_at_d1_Nc1e9": float(s[(s.d_bp == 1) & (s.Nc == 1e9)].B_link.iloc[0]),
            "B_at_d20_Nc1e9": float(s[(s.d_bp == 20) & (s.Nc == 1e9)].B_link.iloc[0]),
            "B_at_d2000_Nc1e9": float(s[(s.d_bp == 2000) & (s.Nc == 1e9)].B_link.iloc[0]),
            "suppression_total_max_sep": float(s.suppression_total.max()),
            "B_min_sep": float(s.B_link.min()), "B_max_sep": float(s.B_link.max()),
        }
    for mode in BIASED:
        sw = sweep[sweep.bias_mode == mode]
        hits = sw[sw.simultaneous]
        metrics["sweep"][mode] = {
            "n_checked": int(len(sw)), "n_simultaneous": int(len(hits)),
            "B_max_if_any": float(hits.B.max()) if len(hits) else np.nan,
            "Nc_range_if_any": [float(hits.Nc.min()), float(hits.Nc.max())] if len(hits) else [],
        }
    def sanitize_json(o):
        if isinstance(o, dict):
            return {k: sanitize_json(v) for k, v in o.items()}
        if isinstance(o, list):
            return [sanitize_json(v) for v in o]
        if isinstance(o, float) and not math.isfinite(o):
            return None
        return o
    metrics = sanitize_json(metrics)
    (OUT / "stage3_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))
    print("\nSummary:")
    print(summary[["scenario","census_label","Nc","pi_ch","pi_co","pi_total","beta_pi_total","B_link","M_eff","suppression_total"]].to_string(index=False))

if __name__ == "__main__":
    main()
