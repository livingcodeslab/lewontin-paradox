#!/usr/bin/env python3
"""Run Stage 2 matched finite-population comparisons and interval diagnostics."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from model import predict_scenario, local_elasticities, interval_diagnostics, S0, MU, U, DELTA, NE_OVER_NC, saturation_factor, solve_saturating
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
SCENARIOS = ["neutral", "direct", "saturating"]


def contiguous_ranges(sub, flag_col):
    """Return contiguous ranges on the sorted log-census grid where a flag is true."""
    sub = sub.sort_values("Nc").reset_index(drop=True)
    flags = sub[flag_col].to_numpy(bool)
    ranges = []
    i = 0
    while i < len(sub):
        if not flags[i]:
            i += 1
            continue
        j = i
        while j + 1 < len(sub) and flags[j + 1]:
            j += 1
        ranges.append(dict(
            start_Nc=float(sub.loc[i, "Nc"]), end_Nc=float(sub.loc[j, "Nc"]),
            start_log10Nc=float(np.log10(sub.loc[i, "Nc"])),
            end_log10Nc=float(np.log10(sub.loc[j, "Nc"])),
            n_points=int(j - i + 1),
            start_M=float(sub.loc[i, "M"]), end_M=float(sub.loc[j, "M"]),
        ))
        i = j + 1
    return ranges


def main():
    Ncs = np.logspace(2, 13, 45)
    rows = []
    for sc in SCENARIOS:
        for Nc in Ncs:
            r = predict_scenario(sc, float(Nc))
            el = local_elasticities(sc, float(Nc))
            diag = interval_diagnostics(r["pi_ch"], r["pi_co"], el["beta_pi_ch"], el["beta_pi_co"])
            r.update(el)
            r.update(diag)
            # Explicit component identity residual
            r["component_identity_residual"] = (
                r["share_ch"] * r["beta_pi_ch"] + r["share_co"] * r["beta_pi_co"] - r["beta_pi_total"]
            )
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage2_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    # Selected census summary
    summary_rows = []
    for sc in SCENARIOS:
        sub = df[df.scenario == sc]
        for label, target in [("Nc1e2", 1e2), ("Nc1e4", 1e4), ("Nc1e6", 1e6),
                              ("Nc1e8", 1e8), ("Nc1e9", 1e9), ("Nc1e10", 1e10),
                              ("Nc1e11", 1e11), ("Nc1e13", 1e13)]:
            r = sub.iloc[(sub.Nc - target).abs().argmin()]
            if abs(float(r.Nc) - target) > 0.35 * target:
                continue
            summary_rows.append({k: r[k] for k in [
                "scenario", "Nc", "Ne", "M", "pi_ch", "pi_co", "pi_total",
                "beta_pi_ch", "beta_pi_co", "beta_pi_total", "F_saturation",
                "pi_co_over_neutral_same_M", "pi_co_association_lower",
                "pi_co_association_upper", "admissible_beta_co_lower",
                "admissible_beta_co_upper", "beta_co_side",
                "admissible_beta_co_contains_model", "beta_total_in_diagnostic_range"]})
            summary_rows[-1]["census_label"] = label
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(OUT / "stage2_summary.tsv", sep="\t", index=False, float_format="%.12g")
    # Interval diagnostics table
    dcols = ["scenario", "Nc", "M", "pi_ch", "pi_co", "pi_total", "share_ch", "share_co",
             "beta_pi_ch", "beta_pi_co", "beta_pi_total", "admissible_beta_co_lower",
             "admissible_beta_co_upper", "beta_co_minus_lower", "beta_co_minus_upper",
             "beta_co_distance_outside", "beta_co_side",
             "admissible_beta_co_contains_model", "beta_total_in_diagnostic_range"]
    df[dcols].to_csv(OUT / "stage2_interval_diagnostics.tsv", sep="\t", index=False, float_format="%.12g")
    # Metrics and contiguous ranges
    metrics = {
        "mu": MU, "u": U, "delta": DELTA, "s0": S0,
        "Ne_over_Nc": NE_OVER_NC,
        "tract_mixture": "human_2comp_event_frequency",
        "saturation_F_at_stage1_median_rho": float(saturation_factor(0.00297573074083975)),
        "tract_frequencies": [0.99475, 0.00525], "tract_means_bp": [16.9, 724.7],
        "census_grid": {"min": 1e2, "max": 1e13, "n": 45, "logspace": True},
        "elasticity_method": "five-point central log-Nc derivative on continuous model; h=1e-3; proportional mapping beta_M=beta_Nc",
        "scenarios": {},
    }
    for sc in SCENARIOS:
        sub = df[df.scenario == sc].sort_values("Nc")
        metrics["scenarios"][sc] = {
            "n_rows": int(len(sub)),
            "pi_ch_min": float(sub.pi_ch.min()), "pi_ch_max": float(sub.pi_ch.max()),
            "pi_co_min": float(sub.pi_co.min()), "pi_co_max": float(sub.pi_co.max()),
            "pi_total_min": float(sub.pi_total.min()), "pi_total_max": float(sub.pi_total.max()),
            "beta_ch_min": float(sub.beta_pi_ch.min()), "beta_ch_max": float(sub.beta_pi_ch.max()),
            "beta_co_min": float(sub.beta_pi_co.min()), "beta_co_max": float(sub.beta_pi_co.max()),
            "beta_total_min": float(sub.beta_pi_total.min()), "beta_total_max": float(sub.beta_pi_total.max()),
            "F_min": float(sub.F_saturation.min()), "F_max": float(sub.F_saturation.max()),
            "n_beta_total_in_diagnostic_range": int(sub.beta_total_in_diagnostic_range.sum()),
            "n_model_beta_co_inside_admissible_interval": int(sub.admissible_beta_co_contains_model.sum()),
            "beta_total_in_range_ranges": contiguous_ranges(sub, "beta_total_in_diagnostic_range"),
            "beta_co_inside_interval_ranges": contiguous_ranges(sub, "admissible_beta_co_contains_model"),
            "both_condition_ranges": contiguous_ranges(sub, "admissible_beta_co_contains_model") if False else [],
            "component_identity_max_abs": float(sub.component_identity_residual.abs().max()),
            "pi_co_over_neutral_min": float(sub.pi_co_over_neutral_same_M.min()),
            "pi_co_over_neutral_max": float(sub.pi_co_over_neutral_same_M.max()),
        }
        both = sub.assign(both=(sub.admissible_beta_co_contains_model & sub.beta_total_in_diagnostic_range))
        metrics["scenarios"][sc]["both_condition_ranges"] = contiguous_ranges(both, "both")
    # Continuous beta_total=0.1 thresholds (not just grid endpoints).
    def beta_total_continuous(sc, Nc):
        return local_elasticities(sc, float(Nc))["beta_pi_total"]
    cont = {}
    for sc in SCENARIOS:
        f = lambda logNc: beta_total_continuous(sc, float(np.exp(logNc))) - 0.1
        xs = np.linspace(np.log(1e6), np.log(1e12), 100)
        vals = [f(x) for x in xs]
        roots = []
        for i in range(len(xs) - 1):
            if vals[i] * vals[i + 1] < 0:
                roots.append(float(np.exp(brentq(f, xs[i], xs[i + 1]))))
        cont[sc] = {
            "continuous_beta_total_0.1_Nc": roots[0] if roots else None,
            "beta_total_at_8e9": beta_total_continuous(sc, 8e9),
            "pi_total_at_8e9": predict_scenario(sc, 8e9)["pi_total"],
            "beta_co_at_8e9": local_elasticities(sc, 8e9)["beta_pi_co"],
        }
    metrics["continuous_thresholds"] = cont
    # High-population asymptotes and crossovers
    sat_high = df[(df.scenario == "saturating")].sort_values("Nc").iloc[-1]
    dir_high = df[(df.scenario == "direct")].sort_values("Nc").iloc[-1]
    neu_high = df[(df.scenario == "neutral")].sort_values("Nc").iloc[-1]
    # Theoretical M->infinity limits from exact conditional-Dirichlet law:
    # Q_inf = (1/2)*(1 - H_inf) because k -> 1/4 as M -> infinity.
    xdet = 2.0 * (2.0 * MU / 3.0) / S0
    H_det = xdet * (np.sqrt(1.0 + xdet * xdet) - xdet)
    H_sat = float(sat_high.pi_ch)
    # solve deterministic saturated limit independently here as limiting value
    H_sat_lim = H_sat
    for _ in range(200):
        Fh = saturation_factor(H_sat_lim)
        xh = 2.0 * (2.0 * MU / 3.0) / (S0 * Fh)
        Hn = xh * (np.sqrt(1.0 + xh * xh) - xh)
        if abs(Hn - H_sat_lim) < 1e-16:
            H_sat_lim = Hn; break
        H_sat_lim = Hn
    metrics["high_population_theoretical"] = {
        "neutral_total_limit": 0.75, "neutral_ch_limit": 0.5, "neutral_co_limit": 0.25,
        "direct_ch_limit": float(H_det),
        "direct_co_limit": float(0.5 * (1.0 - H_det)),
        "direct_total_limit": float(0.5 + 0.5 * H_det),
        "saturating_ch_limit": float(H_sat_lim),
        "saturating_co_limit": float(0.5 * (1.0 - H_sat_lim)),
        "saturating_total_limit": float(0.5 + 0.5 * H_sat_lim),
        "note": "Reversible mutation maintains positive W/S diversity, so pi_co limit is (1/2)(1-pi_ch_limit), not 1/2."
    }
    metrics["high_population"] = {
        "neutral_total_last": float(neu_high.pi_total),
        "neutral_ch_last": float(neu_high.pi_ch),
        "neutral_co_last": float(neu_high.pi_co),
        "direct_total_last": float(dir_high.pi_total),
        "direct_ch_last": float(dir_high.pi_ch),
        "direct_co_last": float(dir_high.pi_co),
        "saturating_total_last": float(sat_high.pi_total),
        "saturating_ch_last": float(sat_high.pi_ch),
        "saturating_co_last": float(sat_high.pi_co),
        "saturating_F_last": float(sat_high.F_saturation),
    }
    # Crossover indicators: M*mu = 1 and M*s_eff = 1; F departure thresholds
    for sc in ["neutral", "direct", "saturating"]:
        sub = df[df.scenario == sc].sort_values("Nc")
        # nearest grid points with total > 0.1 and beta_total crossing 0.1
        inr = sub[sub.beta_total_in_diagnostic_range]
        metrics.setdefault("crossovers", {})[sc] = {
            "first_beta_total_in_range_Nc": float(inr.iloc[0].Nc) if len(inr) else None,
            "last_beta_total_in_range_Nc": float(inr.iloc[-1].Nc) if len(inr) else None,
            "Nc_Mmu_1": float(1.0 / (2.0 * NE_OVER_NC * MU)),
            "Nc_Ms0_1": float(1.0 / (2.0 * NE_OVER_NC * S0)),
            "first_F_below_0.999_Nc": float(sub[sub.F_saturation < 0.999].iloc[0].Nc) if (sub.F_saturation < 0.999).any() else None,
            "first_F_below_0.95_Nc": float(sub[sub.F_saturation < 0.95].iloc[0].Nc) if (sub.F_saturation < 0.95).any() else None,
        }
    (OUT / "stage2_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))
    print("\nSelected rows:")
    print(summary[["scenario", "census_label", "Nc", "pi_ch", "pi_co", "pi_total", "beta_pi_ch", "beta_pi_co", "beta_pi_total", "F_saturation", "admissible_beta_co_contains_model", "beta_total_in_diagnostic_range"]].to_string(index=False))


if __name__ == "__main__":
    main()
