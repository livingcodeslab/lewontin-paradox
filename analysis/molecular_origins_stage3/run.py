#!/usr/bin/env python3
"""Run Stage 3 exact-model envelope predictions, thresholds, sensitivity and budget."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from model import (
    unlinked_prediction, unlinked_elasticities, linked_interval, linked_elasticities,
    tract_kernel, r_physical, r_effective, suppression_scales,
    MU, U, DELTA, S0, A_CLASS, R_BP_DEFAULT, D_DEFAULT, TARGET_LEVEL,
    ENVELOPE_MULTIPLIER, ENVELOPE_CAP, ENVELOPE_NOTE, TARGET_BETA,
    continuous_level_root, continuous_beta_root,
)

OUT = Path(__file__).resolve().parent
NCS = np.logspace(2, 13, 45)


def contiguous_ranges(df, col):
    df = df.sort_values("Nc").reset_index(drop=True)
    flag = df[col].to_numpy(bool)
    out = []; i = 0
    while i < len(df):
        if not flag[i]: i += 1; continue
        j = i
        while j + 1 < len(df) and flag[j + 1]: j += 1
        out.append(dict(start_Nc=float(df.loc[i, "Nc"]), end_Nc=float(df.loc[j, "Nc"]),
                        start_log10Nc=float(np.log10(df.loc[i, "Nc"])),
                        end_log10Nc=float(np.log10(df.loc[j, "Nc"])), n_points=int(j-i+1)))
        i = j + 1
    return out


def main():
    rows = []
    for kind in ("neutral", "direct", "saturating"):
        for Nc in NCS:
            u = unlinked_prediction(kind, float(Nc), 1.0)
            el = unlinked_elasticities(kind, float(Nc), 1.0)
            r = linked_interval(kind, float(Nc), D_DEFAULT, R_BP_DEFAULT, 1.0)
            le = linked_elasticities(kind, float(Nc), D_DEFAULT, R_BP_DEFAULT, 1.0)
            for suffix, scenario in [("", "unlinked_" + kind if kind != "neutral" else "neutral")]:
                pass
            row = dict(scenario=("neutral" if kind == "neutral" else "unlinked_" + kind),
                       bias_kind=kind, linkage="off", Nc=float(Nc), Ne=u["Ne"], M=u["M"],
                       pi_ch=u["pi_ch"], pi_co=u["pi_co"], pi_total=u["pi_total"],
                       beta_pi_ch=el["beta_pi_ch"], beta_pi_co=el["beta_pi_co"],
                       beta_pi_total=el["beta_pi_total"], s_eff=u["s_eff"],
                       F_saturation=u["F_saturation"], K_d=np.nan, r_phys=np.nan, r_eff=np.nan,
                       S_base=0.0, S_nominal=0.0, S_envelope=0.0,
                       pi_ch_nominal=u["pi_ch"], pi_co_nominal=u["pi_co"], pi_total_nominal=u["pi_total"],
                       pi_ch_lower=u["pi_ch"], pi_co_lower=u["pi_co"], pi_total_lower=u["pi_total"],
                       pi_ch_upper=u["pi_ch"], pi_co_upper=u["pi_co"], pi_total_upper=u["pi_total"],
                       beta_pi_ch_nominal=el["beta_pi_ch"], beta_pi_co_nominal=el["beta_pi_co"],
                       beta_pi_total_nominal=el["beta_pi_total"],
                       beta_pi_ch_lower=el["beta_pi_ch"], beta_pi_co_lower=el["beta_pi_co"],
                       beta_pi_total_lower=el["beta_pi_total"],
                       beta_pi_ch_upper=el["beta_pi_ch"], beta_pi_co_upper=el["beta_pi_co"],
                       beta_pi_total_upper=el["beta_pi_total"])
            rows.append(row)
            if kind != "neutral":
                lrow = dict(scenario="linked_" + kind, bias_kind=kind, linkage="on",
                            Nc=float(Nc), Ne=r["Ne"], M=r["M"],
                            pi_ch=r["pi_ch"], pi_co=r["pi_co"], pi_total=r["pi_total"],
                            beta_pi_ch=le["beta_pi_ch"], beta_pi_co=le["beta_pi_co"],
                            beta_pi_total=le["beta_pi_total"], s_eff=r["s_eff"],
                            F_saturation=r["F_saturation"], K_d=r["K_d"], r_phys=r["r_phys"],
                            r_eff=r["r_eff"], S_base=r["S_base"], S_nominal=r["S_nominal"],
                            S_envelope=r["S_envelope"],
                            pi_ch_nominal=r["pi_ch_nominal"], pi_co_nominal=r["pi_co_nominal"],
                            pi_total_nominal=r["pi_total_nominal"],
                            pi_ch_lower=r["pi_ch_lower"], pi_co_lower=r["pi_co_lower"],
                            pi_total_lower=r["pi_total_lower"],
                            pi_ch_upper=r["pi_ch_upper"], pi_co_upper=r["pi_co_upper"],
                            pi_total_upper=r["pi_total_upper"],
                            beta_pi_ch_nominal=le["beta_pi_ch_nominal"],
                            beta_pi_co_nominal=le["beta_pi_co_nominal"],
                            beta_pi_total_nominal=le["beta_pi_total_nominal"],
                            beta_pi_ch_lower=le["beta_pi_ch_lower"],
                            beta_pi_co_lower=le["beta_pi_co_lower"],
                            beta_pi_total_lower=le["beta_pi_total_lower"],
                            beta_pi_ch_upper=le["beta_pi_ch_upper"],
                            beta_pi_co_upper=le["beta_pi_co_upper"],
                            beta_pi_total_upper=le["beta_pi_total_upper"])
                rows.append(lrow)
    pred = pd.DataFrame(rows)
    pred.to_csv(OUT / "stage3_predictions.tsv", sep="\t", index=False, float_format="%.12g")

    # Summary selected rows
    summary_rows = []
    for sc in pred.scenario.unique():
        sub = pred[pred.scenario == sc]
        for lab, target in [("Nc1e2",1e2),("Nc1e6",1e6),("Nc1e8",1e8),("Nc1e9",1e9),
                            ("Nc1e10",1e10),("Nc1e13",1e13)]:
            rr = sub.iloc[(sub.Nc - target).abs().argmin()]
            if abs(float(rr.Nc)-target) > 0.35*target: continue
            summary_rows.append(dict(scenario=sc, census_label=lab,
                Nc=float(rr.Nc), M=float(rr.M), pi_ch=float(rr.pi_ch), pi_co=float(rr.pi_co),
                pi_total=float(rr.pi_total), beta_pi_total=float(rr.beta_pi_total),
                pi_total_lower=float(rr.pi_total_lower), pi_total_upper=float(rr.pi_total_upper),
                beta_total_lower=float(rr.beta_pi_total_lower),
                beta_total_upper=float(rr.beta_pi_total_upper),
                S_base=float(rr.S_base), S_nominal=float(rr.S_nominal), S_envelope=float(rr.S_envelope)))
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(OUT / "stage3_summary.tsv", sep="\t", index=False, float_format="%.12g")

    # Suppression budget for diagnostic benchmarks
    budget_rows = []
    for kind in ("direct", "saturating"):
        for Nc in NCS:
            u = unlinked_prediction(kind, float(Nc), 1.0)
            el = unlinked_elasticities(kind, float(Nc), 1.0)
            r = linked_interval(kind, float(Nc), D_DEFAULT, R_BP_DEFAULT, 1.0)
            le = linked_elasticities(kind, float(Nc), D_DEFAULT, R_BP_DEFAULT, 1.0)
            S_req = max(0.0, 1.0 - TARGET_LEVEL / u["pi_total"]) if u["pi_total"] > 0 else np.nan
            level_upper_ok = u["pi_total"] <= TARGET_LEVEL
            level_nominal_ok = r["pi_total_nominal"] <= TARGET_LEVEL
            level_lower_ok = r["pi_total_lower"] <= TARGET_LEVEL
            e_upper = 0.0 <= el["beta_pi_total"] <= 0.1
            e_nominal = 0.0 <= le["beta_pi_total_nominal"] <= 0.1
            e_lower = 0.0 <= le["beta_pi_total_lower"] <= 0.1
            budget_rows.append(dict(
                bias_kind=kind, Nc=float(Nc), M=float(u["M"]), s_eff=float(u["s_eff"]),
                r_eff=float(r["r_eff"]), S_base=float(r["S_base"]), S_nominal=float(r["S_nominal"]),
                S_envelope=float(r["S_envelope"]),
                pi_total_unlinked=float(u["pi_total"]), pi_total_nominal=float(r["pi_total_nominal"]),
                pi_total_lower=float(r["pi_total_lower"]), pi_total_upper=float(r["pi_total_upper"]),
                beta_total_unlinked=float(el["beta_pi_total"]),
                beta_total_nominal=float(le["beta_pi_total_nominal"]),
                beta_total_lower=float(le["beta_pi_total_lower"]),
                beta_total_upper=float(le["beta_pi_total_upper"]),
                required_total_suppression=float(S_req),
                shortfall_ratio=(float(S_req / r["S_envelope"]) if r["S_envelope"] > 0 and S_req > 0 else np.nan),
                level_upper_ok=bool(level_upper_ok), level_nominal_ok=bool(level_nominal_ok),
                level_lower_ok=bool(level_lower_ok), elasticity_upper_ok=bool(e_upper),
                elasticity_nominal_ok=bool(e_nominal), elasticity_lower_ok=bool(e_lower),
                simultaneous_unlinked=bool(level_upper_ok and e_upper),
                simultaneous_nominal=bool(level_nominal_ok and e_nominal),
                simultaneous_lower=bool(level_lower_ok and e_lower),
            ))
    budget = pd.DataFrame(budget_rows)
    budget.to_csv(OUT / "stage3_suppression_budget.tsv", sep="\t", index=False, float_format="%.12g")

    # Sensitivity sweeps (all matched to same scaled s_eff in unlinked baseline)
    rows_s = []
    for kind in ("direct", "saturating"):
        for d in [0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 37.0, 50.0, 100.0, 300.0, 725.0, 2000.0]:
            for Nc in [1e6, 1e8, 1e9, 1e10, 1e12]:
                u = unlinked_prediction(kind, float(Nc), 1.0)
                r = linked_interval(kind, float(Nc), d=d, r_bp=R_BP_DEFAULT, s_scale=1.0)
                rows_s.append(dict(sweep="separation", bias_kind=kind, d_bp=float(d),
                    r_bp=R_BP_DEFAULT, s_scale=1.0, Nc=float(Nc), M=float(r["M"]),
                    K_d=float(r["K_d"]), r_phys=float(r["r_phys"]), r_eff=float(r["r_eff"]),
                    s_eff=float(r["s_eff"]), pi_total_unlinked=float(u["pi_total"]),
                    pi_total_nominal=float(r["pi_total_nominal"]),
                    pi_total_lower=float(r["pi_total_lower"]), pi_total_upper=float(r["pi_total_upper"]),
                    S_base=float(r["S_base"]), S_nominal=float(r["S_nominal"]),
                    S_envelope=float(r["S_envelope"])))
        for rbp in [0.0, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5]:
            for Nc in [1e8, 1e9, 1e10]:
                r = linked_interval(kind, float(Nc), d=1.0, r_bp=rbp, s_scale=1.0)
                rows_s.append(dict(sweep="r_bp", bias_kind=kind, d_bp=1.0,
                    r_bp=float(rbp), s_scale=1.0, Nc=float(Nc), M=float(r["M"]),
                    K_d=float(r["K_d"]), r_phys=float(r["r_phys"]), r_eff=float(r["r_eff"]),
                    s_eff=float(r["s_eff"]), pi_total_unlinked=float(r["pi_total_upper"]),
                    pi_total_nominal=float(r["pi_total_nominal"]),
                    pi_total_lower=float(r["pi_total_lower"]), pi_total_upper=float(r["pi_total_upper"]),
                    S_base=float(r["S_base"]), S_nominal=float(r["S_nominal"]),
                    S_envelope=float(r["S_envelope"])))
        for ss in [0.01, 0.1, 0.3, 1.0, 3.0, 10.0]:
            r = linked_interval(kind, 1e9, d=1.0, r_bp=R_BP_DEFAULT, s_scale=ss)
            rows_s.append(dict(sweep="s_scale", bias_kind=kind, d_bp=1.0,
                r_bp=R_BP_DEFAULT, s_scale=float(ss), Nc=1e9, M=float(r["M"]),
                K_d=float(r["K_d"]), r_phys=float(r["r_phys"]), r_eff=float(r["r_eff"]),
                s_eff=float(r["s_eff"]), pi_total_unlinked=float(r["pi_total_upper"]),
                pi_total_nominal=float(r["pi_total_nominal"]),
                pi_total_lower=float(r["pi_total_lower"]), pi_total_upper=float(r["pi_total_upper"]),
                S_base=float(r["S_base"]), S_nominal=float(r["S_nominal"]),
                S_envelope=float(r["S_envelope"]),
                matched_pi_total_unlinked=float(unlinked_prediction(kind, 1e9, ss)["pi_total"])))
    sens = pd.DataFrame(rows_s, dtype=object)
    for c in ("d_bp","r_bp","s_scale","Nc","M","K_d","r_phys","r_eff","s_eff",
              "pi_total_unlinked","pi_total_nominal","pi_total_lower","pi_total_upper",
              "S_base","S_nominal","S_envelope"):
        if c in sens: sens[c] = pd.to_numeric(sens[c])
    if "matched_pi_total_unlinked" in sens:
        sens["matched_pi_total_unlinked"] = pd.to_numeric(sens["matched_pi_total_unlinked"])
    sens.to_csv(OUT / "stage3_linkage_sensitivity.tsv", sep="\t", index=False, float_format="%.12g")

    # Continuous roots
    roots = {}
    for kind in ("direct", "saturating"):
        roots[kind] = {
            "level_upper_root_Nc": continuous_level_root(kind, 1.0, "upper"),
            "level_lower_root_Nc": continuous_level_root(kind, 1.0, "lower"),
            "beta_unlinked_root_Nc": continuous_beta_root(kind, 1.0, "unlinked"),
            "beta_nominal_root_Nc": continuous_beta_root(kind, 1.0, "nominal"),
            "beta_lower_root_Nc": continuous_beta_root(kind, 1.0, "lower"),
        }
    # High-M deterministic fixed point limits (independent exact calculation)
    det_rows = []
    for kind in ("direct", "saturating"):
        # deterministic 8-haptotype fixed point is product of focal class/bases and neighbor class
        if kind == "direct":
            s_eff = S0
            # solve class p: s p(1-p)+a(1-2p)=0
            a = A_CLASS
            disc = (s_eff - 2*a)**2 + 4*s_eff*a
            pS = ((s_eff - 2*a) + math.sqrt(disc)) / (2*s_eff)
            H = 2*pS*(1-pS); F = 1.0
        else:
            # solve deterministic class equilibrium with F(H) self-consistency
            a = A_CLASS
            pS = 0.9989; F = 1.0
            for _ in range(100):
                H = 2*pS*(1-pS); F = float(__import__('model').stage2.saturation_factor(H)); s_eff = S0*F
                disc = (s_eff - 2*a)**2 + 4*s_eff*a
                pSn = ((s_eff - 2*a) + math.sqrt(disc)) / (2*s_eff)
                if abs(pSn-pS) < 1e-16: pS = pSn; break
                pS = pSn
            H = 2*pS*(1-pS)
        xW = (1-pS)/2; xS = pS/2
        Q = 2*(xW*xW + xS*xS)
        T = H + Q
        det_rows.append(dict(bias_kind=kind, s_eff=float(s_eff), F_saturation=float(F),
                             focal_S_frequency=float(pS), neighbor_S_frequency=float(pS),
                             D_f_y=0.0, pi_ch=float(H), pi_co=float(Q), pi_total=float(T),
                             note="unique product deterministic fixed point; linked=unlinked"))
    det = pd.DataFrame(det_rows)
    det.to_csv(OUT / "stage3_deterministic_limits.tsv", sep="\t", index=False, float_format="%.12g")

    metrics = {
        "stage": 3, "run": "d-20261227T124609-d028f4ff", "base_commit": "b4889f3",
        "model": {
            "joint_haplotypes": 8,
            "copying": "additive class-only genic drift s_eff p_h[(I_c-p)+(I_y-y)]",
            "mutation": "focal symmetric Jukes-Cantor mu/3 to each other base; neighbor symmetric class flip a=2mu/3",
            "tract_kernel": "K(d) corrected event-weighted mixture f=(0.99475,0.00525), m=(16.9,724.7)",
            "recombination": "r_eff(d) capped 1/2 from r_phys and neighbor-only conversion u(1-K)",
            "focal_generator_decomposition": "L_full f(x)=L_Stage2^(s_eff,mu) f(x)+s_eff sum_b d_b partial_b f(x)",
            "linked_uncertainty_envelope": {
                "S_base": "1-exp(-2*a/(s_eff+r_eff)) for s_eff>0 else 0",
                "S_nominal": "S_base",
                "S_envelope": f"min({ENVELOPE_CAP}, {ENVELOPE_MULTIPLIER}*S_base)",
                "note": ENVELOPE_NOTE,
                "justification": "conservative two-W/S-site BGS baseline with explicit 100x safety guard; validated against exact 8-haplotype chains (exact suppression <0.03*S_base across grid) and exact deterministic infinite-population limit; not an exact diffusion solution",
            },
            "calibration": {"mu": MU, "u": U, "delta": DELTA, "s0": S0,
                            "a_class": A_CLASS, "d_default_bp": D_DEFAULT,
                            "r_bp_default": R_BP_DEFAULT,
                            "r_bp_note": "exploratory typical vertebrate rate; swept 0 to 1e-5"},
        },
        "mapping": {"Ne_over_Nc": 0.1, "M_over_Nc": 0.2, "Nc_min": 1e2, "Nc_max": 1e13, "n": 45},
        "benchmarks": {"pi_total_target": TARGET_LEVEL, "beta_total_range": list(TARGET_BETA)},
        "continuous_roots": roots,
        "deterministic_limits": det.to_dict(orient="records"),
        "scenarios": {}, "suppression_budget": {}, "sensitivity": {},

    }
    for sc in pred.scenario.unique():
        sub = pred[pred.scenario == sc]
        metrics["scenarios"][sc] = {
            "n_rows": int(len(sub)),
            "pi_ch_last": float(sub.sort_values("Nc").iloc[-1].pi_ch),
            "pi_co_last": float(sub.sort_values("Nc").iloc[-1].pi_co),
            "pi_total_last": float(sub.sort_values("Nc").iloc[-1].pi_total),
            "beta_total_last": float(sub.sort_values("Nc").iloc[-1].beta_pi_total),
            "pi_total_lower_last": float(sub.sort_values("Nc").iloc[-1].pi_total_lower),
            "pi_total_upper_last": float(sub.sort_values("Nc").iloc[-1].pi_total_upper),
        }
    for kind in ("direct", "saturating"):
        b = budget[budget.bias_kind == kind].sort_values("Nc")
        metrics["suppression_budget"][kind] = {
            "level_upper_points": int(b.level_upper_ok.sum()),
            "level_nominal_points": int(b.level_nominal_ok.sum()),
            "level_lower_points": int(b.level_lower_ok.sum()),
            "elasticity_upper_points": int(b.elasticity_upper_ok.sum()),
            "elasticity_nominal_points": int(b.elasticity_nominal_ok.sum()),
            "elasticity_lower_points": int(b.elasticity_lower_ok.sum()),
            "simultaneous_upper_points": int(b.simultaneous_unlinked.sum()),
            "simultaneous_nominal_points": int(b.simultaneous_nominal.sum()),
            "simultaneous_lower_points": int(b.simultaneous_lower.sum()),
            "level_upper_ranges": contiguous_ranges(b, "level_upper_ok"),
            "level_lower_ranges": contiguous_ranges(b, "level_lower_ok"),
            "elasticity_upper_ranges": contiguous_ranges(b, "elasticity_upper_ok"),
            "elasticity_lower_ranges": contiguous_ranges(b, "elasticity_lower_ok"),
            "S_base_max": float(b.S_base.max()),
            "S_envelope_max": float(b.S_envelope.max()),
            "S_envelope_min_positive": float(b[b.S_envelope > 0].S_envelope.min()),
            "required_suppression_max": float(b.required_total_suppression.max()),
            "shortfall_ratio_max": float(b.shortfall_ratio.max()),
            "shortfall_ratio_min_positive": float(b[b.shortfall_ratio > 0].shortfall_ratio.min()),
            "min_beta_lower_where_level_lower_ok": float(b[b.level_lower_ok].beta_total_lower.min()) if b.level_lower_ok.any() else np.nan,
            "min_pi_total_lower_where_elasticity_lower_ok": float(b[b.elasticity_lower_ok].pi_total_lower.min()) if b.elasticity_lower_ok.any() else np.nan,
        }
    for kind in ("direct", "saturating"):
        s = sens[(sens.sweep == "separation") & (sens.bias_kind == kind)]
        rb = sens[(sens.sweep == "r_bp") & (sens.bias_kind == kind)]
        ss = sens[(sens.sweep == "s_scale") & (sens.bias_kind == kind)]
        metrics["sensitivity"][kind] = {
            "S_nominal_d0_Nc1e9": float(s[(s.d_bp == 0) & (s.Nc == 1e9)].S_nominal.iloc[0]),
            "S_nominal_d1_Nc1e9": float(s[(s.d_bp == 1) & (s.Nc == 1e9)].S_nominal.iloc[0]),
            "S_nominal_d20_Nc1e9": float(s[(s.d_bp == 20) & (s.Nc == 1e9)].S_nominal.iloc[0]),
            "S_nominal_d2000_Nc1e9": float(s[(s.d_bp == 2000) & (s.Nc == 1e9)].S_nominal.iloc[0]),
            "S_envelope_max_sep": float(s.S_envelope.max()),
            "S_nominal_rbp0_Nc1e9": float(rb[(rb.r_bp == 0) & (rb.Nc == 1e9)].S_nominal.iloc[0]),
            "S_nominal_rbp1e8_Nc1e9": float(rb[(rb.r_bp == 1e-8) & (rb.Nc == 1e9)].S_nominal.iloc[0]),
            "S_nominal_rbp1e5_Nc1e9": float(rb[(rb.r_bp == 1e-5) & (rb.Nc == 1e9)].S_nominal.iloc[0]),
            "s_scale_rows": [
                {"s_scale": float(ss.iloc[i].s_scale), "S_base": float(ss.iloc[i].S_base),
                 "S_nominal": float(ss.iloc[i].S_nominal), "S_envelope": float(ss.iloc[i].S_envelope),
                 "pi_total_unlinked": float(ss.iloc[i].matched_pi_total_unlinked),
                 "pi_total_nominal": float(ss.iloc[i].pi_total_nominal),
                 "pi_total_lower": float(ss.iloc[i].pi_total_lower)}
                for i in range(len(ss))
            ],
        }
    # sanitize NaN
    def san(o):
        if isinstance(o, dict): return {k: san(v) for k, v in o.items()}
        if isinstance(o, list): return [san(v) for v in o]
        if isinstance(o, float) and not math.isfinite(o): return None
        return o
    metrics = san(metrics)
    (OUT / "stage3_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
