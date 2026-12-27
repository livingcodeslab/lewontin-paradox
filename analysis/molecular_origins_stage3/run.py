#!/usr/bin/env python3
"""Run Stage 3 linked two-locus model, sensitivity and suppression-budget analyses."""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from model import (
    predict_scenario, local_elasticities, required_B_for_level,
    required_B_for_simultaneous, beta_total_constant_B_from_cache,
    A_CLASS, MU, U, DELTA, S0, NE_OVER_NC, R_BP_DEFAULT, D_DEFAULT,
    TARGET_LEVEL, tract_kernel, r_physical, r_effective, bgs_factor,
)
import model as stage3

OUT = Path(__file__).resolve().parent
SCENARIOS = ["neutral", "unlinked_direct", "unlinked_saturating",
             "linked_direct", "linked_saturating"]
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
            # Relative to neutral at same Nc
            rn = predict_scenario("neutral", float(Nc))
            r["ratio_pi_co_to_neutral"] = r["pi_co"] / rn["pi_co"]
            r["ratio_total_to_neutral"] = r["pi_total"] / rn["pi_total"]
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage3_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    # Summary
    sm_rows = []
    for sc in SCENARIOS:
        sub = df[df.scenario == sc]
        for lab, target in [("Nc1e2", 1e2), ("Nc1e6", 1e6), ("Nc1e8", 1e8), ("Nc1e9", 1e9),
                            ("Nc1e10", 1e10), ("Nc1e12", 1e12), ("Nc1e13", 1e13)]:
            rr = sub.iloc[(sub.Nc - target).abs().argmin()]
            if abs(float(rr.Nc) - target) > 0.35 * target:
                continue
            row = dict(census_label=lab)
            row.update({k: rr[k] for k in ["scenario", "linkage", "bias_mode", "Nc", "Ne", "M",
                       "pi_ch", "pi_co", "pi_total", "beta_pi_ch", "beta_pi_co", "beta_pi_total",
                       "B_link", "K_d", "r_eff", "suppression_pi_co", "suppression_total"]})
            sm_rows.append(row)
    summary = pd.DataFrame(sm_rows)
    summary.to_csv(OUT / "stage3_summary.tsv", sep="\t", index=False, float_format="%.12g")
    # Suppression budget for direct and saturating linked vs unlinked
    budget_rows = []
    for mode in BIASED:
        un = df[df.scenario == "unlinked_" + mode].set_index("Nc")
        ln = df[df.scenario == "linked_" + mode].set_index("Nc")
        for Nc in Ncs:
            u = un.loc[Nc]; l = ln.loc[Nc]
            H = float(l.pi_ch); beta = float(l.beta_param); Qu = float(l.pi_co_unlinked); Ql = float(l.pi_co)
            Blev = required_B_for_level(H, beta, Qu)
            Bsim = required_B_for_simultaneous("linked_" + mode, float(Nc))
            level_u = (H + Qu) <= TARGET_LEVEL
            level_l = (H + Ql) <= TARGET_LEVEL
            e_u = 0.0 <= u.beta_pi_total <= 0.1
            e_l = 0.0 <= l.beta_pi_total <= 0.1
            # B required to satisfy both (independent per Nc); shortfall factor >1 means actual B too large
            short = (float(l.B_link) / Bsim) if (Bsim is not None and np.isfinite(Bsim) and Bsim > 0) else np.nan
            s_req = A_CLASS / (-math.log(Bsim)) if (Bsim is not None and np.isfinite(Bsim) and 0 < Bsim < 1) else np.nan
            a_req = -float(l.s_eff) * math.log(Bsim) if (Bsim is not None and np.isfinite(Bsim) and 0 < Bsim < 1) else np.nan
            budget_rows.append(dict(
                bias_mode=mode, Nc=float(Nc), M=float(l.M), pi_ch=H, beta_param=beta,
                pi_co_unlinked=Qu, pi_co_linked=Ql, pi_total_unlinked=H+Qu, pi_total_linked=H+Ql,
                suppression_pi_co=float(l.suppression_pi_co), suppression_total=float(l.suppression_total),
                B_link=float(l.B_link), K_d=float(l.K_d), r_eff=float(l.r_eff), s_eff=float(l.s_eff),
                beta_total_unlinked=float(u.beta_pi_total), beta_total_linked=float(l.beta_pi_total),
                level_unlinked_ok=bool(level_u), level_linked_ok=bool(level_l),
                elasticity_unlinked_ok=bool(e_u), elasticity_linked_ok=bool(e_l),
                simultaneous_unlinked=bool(level_u and e_u), simultaneous_linked=bool(level_l and e_l),
                required_B_level=float(Blev) if np.isfinite(Blev) else np.nan,
                required_B_simultaneous=float(Bsim) if (Bsim is not None and np.isfinite(Bsim)) else np.nan,
                actual_B_over_required_B_simul=float(short) if np.isfinite(short) else np.nan,
                required_s_at_r0=float(s_req) if np.isfinite(s_req) else np.nan,
                actual_s_over_required_s=float(float(l.s_eff)/s_req) if (np.isfinite(s_req) and s_req>0) else np.nan,
                required_a_at_actual_s=float(a_req) if np.isfinite(a_req) else np.nan,
                required_a_over_actual_a=float(a_req/A_CLASS) if (np.isfinite(a_req) and a_req>0) else np.nan,
            ))
    budget = pd.DataFrame(budget_rows)
    budget.to_csv(OUT / "stage3_suppression_budget.tsv", sep="\t", index=False, float_format="%.12g")
    # Linkage sensitivity sweeps (separation, r_bp, s_scale)
    sens_rows = []
    d_list = [0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 37.0, 50.0, 100.0, 300.0, 725.0, 2000.0]
    for mode in BIASED:
        for d in d_list:
            for Nc in [1e6, 1e8, 1e9, 1e10, 1e12]:
                r = predict_scenario("linked_" + mode, float(Nc), d=d, r_bp=R_BP_DEFAULT)
                el = local_elasticities("linked_" + mode, float(Nc), d=d, r_bp=R_BP_DEFAULT)
                sens_rows.append(dict(sweep="separation", bias_mode=mode, d_bp=d, r_bp=R_BP_DEFAULT,
                                      s_scale=1.0, Nc=float(Nc), M=float(r["M"]), pi_ch=r["pi_ch"],
                                      pi_co=r["pi_co"], pi_total=r["pi_total"],
                                      beta_total=el["beta_pi_total"], K_d=r["K_d"], r_phys=r["r_phys"],
                                      r_eff=r["r_eff"], B_link=r["B_link"],
                                      suppression_total=r["suppression_total"]))
        for rbp in [0.0, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5]:
            for Nc in [1e8, 1e9, 1e10]:
                r = predict_scenario("linked_" + mode, float(Nc), d=1.0, r_bp=rbp)
                el = local_elasticities("linked_" + mode, float(Nc), d=1.0, r_bp=rbp)
                sens_rows.append(dict(sweep="r_bp", bias_mode=mode, d_bp=1.0, r_bp=rbp,
                                      s_scale=1.0, Nc=float(Nc), M=float(r["M"]), pi_ch=r["pi_ch"],
                                      pi_co=r["pi_co"], pi_total=r["pi_total"],
                                      beta_total=el["beta_pi_total"], K_d=r["K_d"], r_phys=r["r_phys"],
                                      r_eff=r["r_eff"], B_link=r["B_link"],
                                      suppression_total=r["suppression_total"]))
        for ss in [0.01, 0.1, 0.3, 1.0, 3.0, 10.0]:
            for Nc in [1e9]:
                r = predict_scenario("linked_" + mode, float(Nc), d=1.0, r_bp=R_BP_DEFAULT, s_scale=ss)
                el = local_elasticities("linked_" + mode, float(Nc), d=1.0, r_bp=R_BP_DEFAULT, s_scale=ss)
                sens_rows.append(dict(sweep="s_scale", bias_mode=mode, d_bp=1.0, r_bp=R_BP_DEFAULT,
                                      s_scale=ss, Nc=float(Nc), M=float(r["M"]), pi_ch=r["pi_ch"],
                                      pi_co=r["pi_co"], pi_total=r["pi_total"],
                                      beta_total=el["beta_pi_total"], K_d=r["K_d"], r_phys=r["r_phys"],
                                      r_eff=r["r_eff"], B_link=r["B_link"],
                                      suppression_total=r["suppression_total"]))
    sens = pd.DataFrame(sens_rows)
    sens.to_csv(OUT / "stage3_linkage_sensitivity.tsv", sep="\t", index=False, float_format="%.12g")
    # Constant-B sweep to identify required suppression ranges
    B_grid = np.logspace(-12, 0, 241)
    sweep_rows = []
    for mode in BIASED:
        base_name = mode
        for Nc in Ncs:
            base = stage3.stage2.predict_scenario(base_name, float(Nc))
            H = float(base["pi_ch"]); M = float(base["M"]); beta = 2.0 * M * MU / 3.0
            bch = stage3.stage2.local_elasticities(base_name, float(Nc))["beta_pi_ch"]
            for B in B_grid:
                bt, Q, T = beta_total_constant_B_from_cache(H, beta, bch, B)
                ok = (T <= TARGET_LEVEL) and (0.0 <= bt <= 0.1)
                if ok:
                    sweep_rows.append(dict(bias_mode=mode, B=float(B), Nc=float(Nc),
                                           pi_total=float(T), beta_total=float(bt)))
    sweep = pd.DataFrame(sweep_rows)
    sweep.to_csv(OUT / "stage3_constant_B_simultaneous.tsv", sep="\t", index=False, float_format="%.12g")
    # Metrics
    metrics = {
        "base_commit": "b4889f3",
        "calibration": {"mu": MU, "u": U, "delta": DELTA, "s0": S0,
                        "class_mutation_a": A_CLASS, "identity_mutation_nu": MU / 3.0,
                        "tract_frequencies": [0.99475, 0.00525], "tract_means_bp": [16.9, 724.7],
                        "r_bp_default": R_BP_DEFAULT, "d_default_bp": D_DEFAULT,
                        "note": "tract mixture/u/delta/mu from Stage 1-2; r_bp=1e-8 per bp is an exploratory typical vertebrate rate; sensitivity swept."},
        "grid": {"min": 1e2, "max": 1e13, "n": 45, "mapping": "Ne=0.1Nc, M=0.2Nc"},
        "thresholds": {"pi_total_target": TARGET_LEVEL, "beta_total_target": [0.0, 0.1]},
        "scenarios": {},
        "suppression_budget": {},
        "sensitivity": {},
        "sweep": {}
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
            "required_B_simultaneous_min": float(b.required_B_simultaneous.min()),
            "required_B_simultaneous_max": float(b.required_B_simultaneous.max()),
            "actual_over_required_B_min": float(b.actual_B_over_required_B_simul.min()),
            "actual_over_required_B_max": float(b.actual_B_over_required_B_simul.max()),
            "required_s_at_r0_min": float(b.required_s_at_r0.min()),
            "required_s_at_r0_max": float(b.required_s_at_r0.max()),
            "actual_s_over_required_s_min": float(b.actual_s_over_required_s.min()),
            "required_a_over_actual_a_min": float(b.required_a_over_actual_a.min()),
            "required_a_over_actual_a_max": float(b.required_a_over_actual_a.max()),
        }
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
        sw = sweep[sweep.bias_mode == mode] if len(sweep) else sweep
        if len(sw):
            metrics["sweep"][mode] = {
                "n_qualifying_B_Nc_rows": int(len(sw)),
                "B_min": float(sw.B.min()), "B_max": float(sw.B.max()),
                "Nc_min": float(sw.Nc.min()), "Nc_max": float(sw.Nc.max()),
            }
        else:
            metrics["sweep"][mode] = {"n_qualifying_B_Nc_rows": 0}
    # High-pop limits for default linked saturating/direct
    for sc in ["linked_direct", "linked_saturating"]:
        last = df[df.scenario == sc].sort_values("Nc").iloc[-1]
        metrics["scenarios"][sc]["pi_co_over_(1-pi_ch)_last"] = float(last.pi_co / (1.0 - last.pi_ch))
    (OUT / "stage3_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))
    print("\nSummary:")
    print(summary[["scenario", "census_label", "Nc", "pi_ch", "pi_co", "pi_total", "beta_pi_total", "B_link", "suppression_total"]].to_string(index=False))


if __name__ == "__main__":
    main()
