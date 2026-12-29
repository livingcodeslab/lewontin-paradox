#!/usr/bin/env python3
"""Executable assertions for Stage 1 biologically resolved plateau baseline."""
from __future__ import annotations
import os, json
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE
TARGET = 0.01643

def main():
    pc = pd.read_csv(os.path.join(OUT, "stage1_primary_classification.tsv"), sep="\t")
    val = json.load(open(os.path.join(OUT, "stage1_validation.json")))
    sign = pd.read_csv(os.path.join(OUT, "stage1_correction_sign_diagnostics.tsv"), sep="\t")
    crit = pd.read_csv(os.path.join(OUT, "stage1_coupling_critical_scale.tsv"), sep="\t")
    cs = pd.read_csv(os.path.join(OUT, "stage1_coupling_sensitivity.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(OUT, "stage1_parameter_grid.tsv"), sep="\t")
    gsum = pd.read_csv(os.path.join(OUT, "stage1_parameter_grid_summary.tsv"), sep="\t")
    elast = pd.read_csv(os.path.join(OUT, "stage1_parameter_elasticities.tsv"), sep="\t")
    alt = pd.read_csv(os.path.join(OUT, "stage1_matched_alternatives.tsv"), sep="\t")
    comp = pd.read_csv(os.path.join(OUT, "stage1_composition_check.tsv"), sep="\t")
    ori = pd.read_csv(os.path.join(OUT, "stage1_orientation_check.tsv"), sep="\t")
    agg = pd.read_csv(os.path.join(OUT, "stage1_aggregate_observations.tsv"), sep="\t")
    pred = pd.read_csv(os.path.join(OUT, "stage1_testable_predictions.tsv"), sep="\t")
    ranges = pd.read_csv(os.path.join(OUT, "stage1_parameter_ranges.tsv"), sep="\t")

    assert val["all_validations_passed"] is True
    assert len(pc) == 8
    st = dict(zip(pc.scenario, pc.primary_status_abs_beta))
    assert st["permanent_g0.014"] == "supported"
    assert st["permanent_g0.05"] == "supported"
    assert st["permanent_g0.178"] == "supported"
    assert st["sw_g0.05_half"] == "supported"
    assert st["sw_g0.178_half"] == "supported"
    assert st["sw_g0.05_full"] == "excluded"
    assert st["sw_g0.178_full"] == "excluded"
    assert st["ws_only"] == "excluded"
    assert (pc.old_one_sided_status == pc.historical_stage7_status).all()
    # historical one-sided unresolved/excluded preserved, not overwritten
    assert st["permanent_g0.014"] == "supported" and \
           pc.set_index("scenario").loc["permanent_g0.014", "old_one_sided_status"] == "unresolved"
    # endpoint statuses under revised criterion
    ep = pc.set_index("scenario")
    for s in ["permanent_g0.014","permanent_g0.05","permanent_g0.178","sw_g0.05_half","sw_g0.178_half"]:
        assert ep.loc[s, "endpoint_low_status_two_sided"] == "supported"
        assert ep.loc[s, "endpoint_high_status_two_sided"] == "supported"
        assert ep.loc[s, "T_max_hi"] <= TARGET
        assert ep.loc[s, "beta_min_lo"] >= -0.1 and ep.loc[s, "beta_max_hi"] <= 0.1
    for s in ["sw_g0.05_full","sw_g0.178_full"]:
        assert ep.loc[s, "endpoint_low_status_two_sided"] == "excluded"
        assert ep.loc[s, "endpoint_high_status_two_sided"] == "unresolved"
        assert ep.loc[s, "beta_max_hi"] > 0.1
    assert ep.loc["ws_only", "T_min_lo"] > TARGET
    assert (pc.supported_spans_json == "[[8.0, 13.0]]").sum() == 5
    # coupling scale 0 and 100 retain baseline statuses
    base = dict(zip(pc.scenario, pc.primary_status_abs_beta))
    for sc in [0.0, 100.0]:
        sub = cs[cs.coupling_scale == sc].set_index("scenario")
        assert all(sub.loc[k, "status"] == base[k] for k in base)
    sub1000 = cs[cs.coupling_scale == 1000.0].set_index("scenario")
    assert sum(sub1000.loc[k, "status"] != base[k] for k in base) == 5
    bm = json.load(open(os.path.join(OUT, "stage1_baseline_metrics.json")))
    assert bm["statuses_unchanged_at_scale_100"] is True
    assert bm["n_status_changes_at_scale_1000"] == 5
    supcrit = crit[crit.baseline_status == "supported"].set_index("scenario").critical_scale.astype(float)
    assert len(supcrit) == 5 and float(supcrit.min()) > 100.0
    for s, row in crit[crit.baseline_status == "supported"].set_index("scenario").iterrows():
        assert float(row.critical_scale) > 100.0
        assert row.kind == "analytic_support_loss_scale"
    # diagnostics preserved
    assert {"below_controlled","unresolved"}.issubset(set(sign.sign_status))
    for s in ["sw_g0.05_half","sw_g0.05_full","sw_g0.178_half","sw_g0.178_full"]:
        sub = sign[(sign.scenario == s) & (sign.sign_status == "below_controlled")]
        assert len(sub) and sub.iloc[0].log10Nc_min == 8.0
    # coupling envelope explicit
    design = json.load(open(os.path.join(OUT, "stage1_design.json"))) if os.path.exists(os.path.join(OUT, "stage1_design.json")) else None
    # robustness and parameter ranges
    assert len(ranges) == 5 and len(grid) == 90
    assert grid.pstar.min() > 0.99 and grid.pstar.max() < 1.0
    assert (comp.pstar_gc_prediction > comp.observed_gc_high).all()
    assert not comp.required_eta_admissible.any()
    assert abs(grid.pstar.min() - val["pstar_min"]) < 1e-12
    assert abs(grid.pstar.max() - val["pstar_max"]) < 1e-12
    assert len(elast) == 22  # 3 static scenarios x 4 params + 2 switching scenarios x 5 params
    # matched alternatives formulas
    ab = alt.set_index("alternative")
    assert bool(ab.loc["copying_only_baseline_pstar","T_le_cap"]) is True
    assert bool(ab.loc["eventwise_orientation_averaged","T_le_cap"]) is False
    assert bool(ab.loc["neutral_no_bias","T_le_cap"]) is False
    assert float(ab.loc["mutation_only_matching_baseline_p","mutation_eta"]) > 0.99
    assert float(ab.loc["mutation_only_matching_baseline_p","high_census_T"]) > TARGET
    assert float(ab.loc["mutation_only_observed_gc_mid","high_census_T"]) > TARGET
    assert float(ab.loc["copying_plus_opposing_mutation_observed_gc","mutation_eta"]) < -1.0
    assert bool(ab.loc["copying_plus_opposing_mutation_observed_gc","admissible"]) is False
    # orientation and empirical context
    assert len(ori) == 6
    for nc in sorted(ori.Nc.unique()):
        sub = ori[ori.Nc == nc].set_index("mode")
        assert bool(sub.loc["within_site_persistent","T_le_cap"]) is True
        assert bool(sub.loc["eventwise_orientation_average","T_le_cap"]) is False
        assert bool(sub.loc["pooled_frequency","T_le_cap"]) is False
    agg_by = agg.set_index("dataset")
    assert int(agg_by.loc["screened_census_species", "n_pi_total"]) == 192
    assert float(agg_by.loc["screened_census_species", "fraction_le_cap"]) == 1.0
    assert float(agg_by.loc["screened_census_species", "pi_total_max"]) <= TARGET
    assert int(agg_by.loc["screened_target_census_range", "n_pi_total"]) == 33
    assert float(agg_by.loc["screened_target_census_range", "fraction_le_cap"]) == 1.0
    assert float(agg_by.loc["screened_target_census_range", "pi_total_max"]) <= TARGET
    assert "figure_data_species.tsv" in str(agg_by.loc["screened_census_species", "source_path"])
    assert len(pred) == 5 and pred.id.is_unique
    for c in ["operational_estimand","sampling_matching_rule","uncertainty_procedure","decision_threshold"]:
        assert pred[c].astype(str).str.len().min() > 20
    p3 = pred.set_index("id").loc["P3_gc_composition_joint_constraint"]
    assert ("W->S" in p3.prediction or "W→S" in p3.prediction) and "negative S->W" not in p3.prediction
    # coupling summary must not claim 0..1000 invariance
    bm = json.load(open(os.path.join(OUT, "stage1_baseline_metrics.json")))
    assert bm["statuses_unchanged_at_scale_100"] is True
    assert bm["n_status_changes_at_scale_1000"] == 5
    assert "not proof of independence" in bm["coupling_assumption"]
    # report numbers will be drawn programmatically from these tables; record metrics
    metrics = dict(
        all_checks_passed=True,
        n_scenarios=int(len(pc)),
        revised_statuses=st,
        coupling_scale_0_100_unchanged=True,
        min_supported_critical_scale=float(supcrit.min()),
        parameter_combinations=int(len(grid)),
        pstar_min=float(grid.pstar.min()), pstar_max=float(grid.pstar.max()),
        static_cap_fractions={c: float(grid[c].mean()) for c in
                              ["static_le_cap_g0.014","static_le_cap_g0.05","static_le_cap_g0.178"]},
        mutation_eta_baseline_matched=float(ab.loc["mutation_only_matching_baseline_p","mutation_eta"]),
        mutation_eta_observed_gc_mid_baseline=float(ab.loc["copying_plus_opposing_mutation_observed_gc","mutation_eta"]),
        mutation_eta_observed_gc_grid_min=float(comp.required_eta_to_hold_observed_mid.min()),
        mutation_eta_observed_gc_grid_max=float(comp.required_eta_to_hold_observed_mid.max()),
        orientation_eventwise_highNc=float(ori[(ori.Nc==ori.Nc.max()) & (ori["mode"]=="eventwise_orientation_average")].total_diversity.iloc[0]),
        orientation_persistent_highNc=float(ori[(ori.Nc==ori.Nc.max()) & (ori["mode"]=="within_site_persistent")].total_diversity.iloc[0]),
        main_empirical_n=int(agg_by.loc["screened_census_species","n_pi_total"]),
        main_empirical_fraction_le_cap=float(agg_by.loc["screened_census_species","fraction_le_cap"]),
        main_empirical_target_range_n=int(agg_by.loc["screened_target_census_range","n_pi_total"]),
        main_empirical_target_range_fraction_le_cap=float(agg_by.loc["screened_target_census_range","fraction_le_cap"]),
    )
    json.dump(metrics, open(os.path.join(OUT, "stage1_metrics.json"), "w"), indent=2)
    print(json.dumps(metrics, indent=2))

if __name__ == "__main__":
    main()
