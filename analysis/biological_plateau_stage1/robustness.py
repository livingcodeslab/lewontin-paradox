#!/usr/bin/env python3
"""Biologically defensible parameter ranges, robustness grid and matched alternatives."""
from __future__ import annotations
import os, json, math
import numpy as np, pandas as pd
from scipy.optimize import brentq
from model import GeneralModel, TARGET

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE
LN10 = math.log(10.0)

# Evidence-grounded ranges and exploratory bounds
PARAM_RANGES = [
    dict(parameter="delta", symbol="delta", baseline=0.178, low=0.08, high=0.28,
         values=[0.08,0.09,0.176,0.178,0.18,0.28],
         definition="S-over-W copying preference b[S,W] per copying event",
         evidence_basis="human marker-level GC transmission 67.6-68% => excess 0.176-0.18; 58-78% CI gives sensitivity 0.08-0.28; avian 59% => 0.09 (cross-class only)",
         evidence_status="evidence-supported cross-class proxy; not a within-class or universal genome-wide rate"),
    dict(parameter="mu", symbol="mu", baseline=4.608702686559481e-9, low=3.2532279809856056e-9, high=1.17e-8,
         values=[3.2532279809856056e-9,4.608702686559481e-9,5.91050439148e-9,7.97e-9,1.17e-8],
         definition="symmetric per-base mutation rate; rate mu/3 to each other base per generation",
         evidence_basis="Stage 1 neutral calibration table: fish 3.25e-9, birds 5.91e-9, bird/fish geometric mean 4.609e-9 baseline, mammals 7.97e-9, reptiles 1.17e-8",
         evidence_status="published clade calibration range; scenario normalization not species fit"),
    dict(parameter="U", symbol="U", baseline=7.87e-6, low=7.0e-6, high=8.75e-6,
         values=[7.0e-6,7.87e-6,8.75e-6],
         definition="copying/conversion event coverage per base per generation",
         evidence_basis="Halldorsson et al. 7.0e-6 per base per generation; Narasimhan et al. 8.75e-6; midpoint 7.875e-6 rounded to 7.87e-6",
         evidence_status="human marker-level proxy endpoints; not a tract-resolved universal rate"),
    dict(parameter="g", symbol="g", baseline=0.05, low=0.0, high=0.5,
         values=[0.0,0.014,0.05,0.178,0.5],
         definition="persistent within-S copying bias |b_GC| (shared sign flips at lambda)",
         evidence_basis="no direct germline/population estimate of persistent b_GC; Stage 5 required magnitude ~0.0131-0.0135 at calibrated parameters; 0.5 is physical admissibility bound",
         evidence_status="exploratory; required magnitude ~0.013 is ~1.3% transmission excess and empirically unsupported"),
    dict(parameter="lambda", symbol="lambda", baseline=2.22411117097e-9, low=0.0, high=None,
         values=None,
         definition="shared symmetric sign-flip rate per generation",
         evidence_basis="no direct measurement; model-derived rate scale 2 U g p (not an empirical bound); Stage 6 cap roots 4.448e-9 (g=.05) and 2.044e-8 (g=.178), half-root values used as baseline switching scenarios",
         evidence_status="exploratory; regime mapped via dimensionless lambda/(U*g*p*)"),
]

OBSERVED_GC_RANGE = (0.386, 0.457)


def static_cap_g(m, target=TARGET):
    """Smallest static within-S bias g reaching T<=cap, if within b<=1/2."""
    if m.static_total(0.0) <= target:
        return 0.0
    if m.static_total(0.5) > target:
        return float('nan')
    return float(brentq(lambda g: m.static_total(g)-target, 0.0, 0.5,
                        xtol=1e-14, rtol=1e-13))


def main():
    pd.DataFrame(PARAM_RANGES).to_csv(os.path.join(OUT, "stage1_parameter_ranges.tsv"),
                                            sep="\t", index=False)
    deltas = PARAM_RANGES[0]["values"]
    mus = PARAM_RANGES[1]["values"]
    Us = PARAM_RANGES[2]["values"]

    rows = []
    for delta in deltas:
        for mu in mus:
            for U in Us:
                m = GeneralModel(mu, U, delta)
                p = m.pstar
                base = dict(delta=delta, mu=mu, U=U, pstar=p,
                            H=2*p*(1-p), QW_large=0.5*(1-p)**2,
                            fast_total=m.fast_total(),
                            g_static_cap=static_cap_g(m))
                for gv in (0.014, 0.05, 0.178):
                    T = m.static_total(gv)
                    base[f"T_static_g{gv:g}"] = T
                    base[f"static_le_cap_g{gv:g}"] = bool(T <= TARGET)
                for gv in (0.05, 0.178):
                    lm = m.lambda_max(gv, n=96)
                    base[f"lambda_max_g{gv:g}"] = lm
                    if np.isfinite(lm):
                        base[f"rho_lambda_max_g{gv:g}"] = lm / (U * gv * p)
                        base[f"T_switch_half_g{gv:g}"] = m.large_census(gv, 0.5*lm, n=96)
                    else:
                        base[f"rho_lambda_max_g{gv:g}"] = float('nan')
                        base[f"T_switch_half_g{gv:g}"] = float('nan')
                rows.append(base)
    grid = pd.DataFrame(rows)
    grid.to_csv(os.path.join(OUT, "stage1_parameter_grid.tsv"), sep="\t",
                index=False, float_format="%.12g")

    # summary ranges
    summary = []
    for col in ["pstar", "H", "QW_large", "fast_total", "g_static_cap",
                "T_static_g0.014", "T_static_g0.05", "T_static_g0.178",
                "lambda_max_g0.05", "lambda_max_g0.178",
                "rho_lambda_max_g0.05", "rho_lambda_max_g0.178",
                "T_switch_half_g0.05", "T_switch_half_g0.178"]:
        v = pd.to_numeric(grid[col], errors="coerce").dropna()
        summary.append(dict(quantity=col, n_finite=int(len(v)),
                            min=float(v.min()) if len(v) else float('nan'),
                            median=float(v.median()) if len(v) else float('nan'),
                            max=float(v.max()) if len(v) else float('nan'),
                            frac_le_cap=(float((v <= TARGET).mean()) if len(v) else float('nan'))))
    pd.DataFrame(summary).to_csv(os.path.join(OUT, "stage1_parameter_grid_summary.tsv"),
                                 sep="\t", index=False, float_format="%.12g")

    # elasticity table at baseline (high-census static / switching)
    base_m = GeneralModel(4.608702686559481e-9, 7.87e-6, 0.178)
    lam05_root = base_m.lambda_max(0.05, n=128)
    lam178_root = base_m.lambda_max(0.178, n=128)
    elast_rows = []
    scenarios = [
        ("static_g0.014", lambda mu,U,delta,g,l: GeneralModel(mu,U,delta).static_total(g),
         dict(g=0.014)),
        ("static_g0.05", lambda mu,U,delta,g,l: GeneralModel(mu,U,delta).static_total(g),
         dict(g=0.05)),
        ("static_g0.178", lambda mu,U,delta,g,l: GeneralModel(mu,U,delta).static_total(g),
         dict(g=0.178)),
        ("switch_half_g0.05", lambda mu,U,delta,g,l: GeneralModel(mu,U,delta).large_census(g,l,96),
         dict(g=0.05, l=0.5*lam05_root)),
        ("switch_half_g0.178", lambda mu,U,delta,g,l: GeneralModel(mu,U,delta).large_census(g,l,96),
         dict(g=0.178, l=0.5*lam178_root)),
    ]
    for name, fn, kw in scenarios:
        basevals = dict(mu=base_m.mu, U=base_m.U, delta=base_m.delta,
                        g=kw.get("g", 0.05), l=kw.get("l", 0.0))
        T0 = fn(**basevals)
        for par in ("mu","U","delta","g","l"):
            if par == "l" and basevals["l"] <= 0:
                continue
            if par == "g" and par not in kw:
                pass
            eps = 1e-3
            vals_plus = dict(basevals); vals_minus = dict(basevals)
            if par == "l":
                vals_plus[par] = basevals[par]*math.exp(eps)
                vals_minus[par] = basevals[par]*math.exp(-eps)
            else:
                vals_plus[par] = basevals[par]*math.exp(eps)
                vals_minus[par] = basevals[par]*math.exp(-eps)
            Tp = fn(**vals_plus); Tm = fn(**vals_minus)
            elast = ((Tp - Tm)/(2*eps))/T0
            elast_rows.append(dict(scenario=name, parameter=par, T0=T0,
                                   elasticity_dlogT_dlogp=float(elast),
                                   T_plus=float(Tp), T_minus=float(Tm)))
    pd.DataFrame(elast_rows).to_csv(os.path.join(OUT, "stage1_parameter_elasticities.tsv"),
                                    sep="\t", index=False, float_format="%.12g")

    # matched alternatives
    alt = []
    pstar = base_m.pstar
    eta_match = 2.0*pstar - 1.0
    T_mut_match = base_m.mutation_only_high_M_total(pstar)
    alt.append(dict(alternative="copying_only_baseline_pstar", parameterization="delta=.178, symmetric mutation, g=.05, half-root switching",
                    p_eq=pstar, mutation_eta=0.0,
                    high_census_T=base_m.large_census(0.05, 0.5*lam05_root, n=128),
                    T_le_cap=True, admissible=True,
                    distinction="copying preference acts multiplicatively through U delta; symmetric mutation has zero class bias"))
    alt.append(dict(alternative="mutation_only_matching_baseline_p", parameterization="no copying bias; class mutation asymmetry eta solving p=(1+eta)/2",
                    p_eq=pstar, mutation_eta=eta_match,
                    high_census_T=T_mut_match, T_le_cap=bool(T_mut_match<=TARGET), admissible=bool(-1<eta_match<1),
                    distinction="matching p* requires near-unidirectional mutation eta=0.9978; neutral within-class saturation leaves T~0.50 > cap"))
    p_obs_mid = 0.5*(OBSERVED_GC_RANGE[0]+OBSERVED_GC_RANGE[1])
    eta_obs = base_m.mutation_asymmetry_eta_for_p(p_obs_mid)
    T_mut_obs = base_m.mutation_only_high_M_total(p_obs_mid)
    alt.append(dict(alternative="mutation_only_observed_gc_mid", parameterization="no copying bias; class mutation asymmetry eta=2p-1 at p=0.4215",
                    p_eq=p_obs_mid, mutation_eta=2*p_obs_mid-1,
                    high_census_T=T_mut_obs, T_le_cap=bool(T_mut_obs<=TARGET), admissible=True,
                    distinction="mutation bias can move class frequency but cannot suppress neutral within-class diversity"))
    for label, p_end in [("mutation_only_observed_gc_low", OBSERVED_GC_RANGE[0]),
                         ("mutation_only_observed_gc_high", OBSERVED_GC_RANGE[1])]:
        T_mut_end = base_m.mutation_only_high_M_total(p_end)
        alt.append(dict(alternative=label,
                        parameterization=f"no copying bias; class mutation asymmetry eta=2p-1 at observed GC {p_end}",
                        p_eq=p_end, mutation_eta=2*p_end-1,
                        high_census_T=T_mut_end, T_le_cap=bool(T_mut_end<=TARGET),
                        admissible=True,
                        distinction="mutation-only null at observed GC remains neutral within-class T=0.5+p(1-p)=0.737-0.748>0.7; no plateau"))
    alt.append(dict(alternative="copying_plus_opposing_mutation_observed_gc", parameterization="delta=.178, U=7.87e-6, mu=4.609e-9, class mutation eta required to hold p=0.4215",
                    p_eq=p_obs_mid, mutation_eta=eta_obs,
                    high_census_T=float('nan'), T_le_cap=False, admissible=bool(-1<=eta_obs<=1),
                    distinction="required eta < -1 means a negative W->S mutation rate is needed; symmetric-JC admissible mutation bias cannot offset calibrated copying bias at moderate observed GC"))
    alt.append(dict(alternative="eventwise_orientation_averaged", parameterization="reverse-complement averaging cancels persistent within-S g; W/S copying only delta=.178",
                    p_eq=pstar, mutation_eta=0.0,
                    high_census_T=base_m.fast_total(), T_le_cap=bool(base_m.fast_total()<=TARGET), admissible=True,
                    distinction="orientation cancellation removes low within-class ceiling; total returns to W/S-only ~0.501 > cap"))
    alt.append(dict(alternative="neutral_no_bias", parameterization="delta=g=0",
                    p_eq=0.5, mutation_eta=0.0,
                    high_census_T=0.75, T_le_cap=False, admissible=True,
                    distinction="neutral high-census saturation 0.75; no plateau"))
    pd.DataFrame(alt).to_csv(os.path.join(OUT, "stage1_matched_alternatives.tsv"),
                             sep="\t", index=False, float_format="%.12g")

    # composition sanity table
    comp = []
    for delta in deltas:
        for mu in mus:
            for U in Us:
                m = GeneralModel(mu,U,delta)
                p = m.pstar
                comp.append(dict(delta=delta, mu=mu, U=U, pstar_gc_prediction=p,
                                 observed_gc_low=OBSERVED_GC_RANGE[0],
                                 observed_gc_high=OBSERVED_GC_RANGE[1],
                                 above_observed_high=bool(p>OBSERVED_GC_RANGE[1]),
                                 excess_over_observed_high=p-OBSERVED_GC_RANGE[1],
                                 required_eta_to_hold_observed_mid=m.mutation_asymmetry_eta_for_p(p_obs_mid),
                                 required_eta_admissible=bool(-1<=m.mutation_asymmetry_eta_for_p(p_obs_mid)<=1)))
    pd.DataFrame(comp).to_csv(os.path.join(OUT, "stage1_composition_check.tsv"),
                              sep="\t", index=False, float_format="%.12g")

    metrics = {
        "n_parameter_combinations": int(len(grid)),
        "parameter_sets": {"delta": deltas, "mu": mus, "U": Us},
        "pstar_min": float(grid.pstar.min()), "pstar_max": float(grid.pstar.max()),
        "observed_gc_range": list(OBSERVED_GC_RANGE),
        "frac_combinations_pstar_above_observed": float((grid.pstar>OBSERVED_GC_RANGE[1]).mean()),
        "static_le_cap_fractions": {
            "g0.014": float(grid["static_le_cap_g0.014"].mean()),
            "g0.05": float(grid["static_le_cap_g0.05"].mean()),
            "g0.178": float(grid["static_le_cap_g0.178"].mean()),
        },
        "lambda_max_g0.05_finite": bool(np.isfinite(grid["lambda_max_g0.05"]).any()),
        "lambda_max_g0.178_finite": bool(np.isfinite(grid["lambda_max_g0.178"]).any()),
        "eta_match_baseline": eta_match,
        "high_M_T_mutation_only_baseline": T_mut_match,
        "eta_required_observed_gc_mid_baseline": eta_obs,
        "eta_required_observed_gc_mid_grid_min": float(min(m.mutation_asymmetry_eta_for_p(p_obs_mid) for m in [GeneralModel(mu,U,delta) for delta in deltas for mu in mus for U in Us])),
        "eta_required_observed_gc_mid_grid_max": float(max(m.mutation_asymmetry_eta_for_p(p_obs_mid) for m in [GeneralModel(mu,U,delta) for delta in deltas for mu in mus for U in Us])),
        "admissible_eta_observed_grid": bool(all(-1<=r.required_eta_to_hold_observed_mid<=1 for r in pd.DataFrame(comp).itertuples())),
        "admissible_eta_observed_baseline": bool(-1<=eta_obs<=1),
        "baseline_roots": {"lambda_max_g0.05": lam05_root,
                            "lambda_max_g0.178": lam178_root},
    }
    json.dump(metrics, open(os.path.join(OUT, "stage1_robustness_metrics.json"), "w"), indent=2)
    print(pd.DataFrame(summary).to_string(index=False))
    print("\nmatched alternatives")
    print(pd.DataFrame(alt)[["alternative","p_eq","mutation_eta","high_census_T","T_le_cap","admissible"]].to_string(index=False))
    assert grid.pstar.min() > 0.98
    assert eta_obs < -1.0
    assert T_mut_match > TARGET
    # verify per-grid eta formula and that all are inadmissible
    compdf = pd.DataFrame(comp)
    for r in compdf.itertuples():
        eta = r.required_eta_to_hold_observed_mid
        expected = 2*p_obs_mid - 1 - (3.0*r.U*r.delta/r.mu)*p_obs_mid*(1-p_obs_mid)
        assert abs(eta - expected) < 1e-9
        assert eta < -1.0 and not bool(r.required_eta_admissible)
    assert compdf.required_eta_to_hold_observed_mid.min() > -600
    assert compdf.required_eta_to_hold_observed_mid.max() < -30


if __name__ == "__main__":
    main()
