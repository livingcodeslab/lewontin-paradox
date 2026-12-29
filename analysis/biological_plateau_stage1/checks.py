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
    critmap = crit.set_index("scenario")
    assert abs(float(critmap.loc["sw_g0.05_full","critical_scale"]) - 714.2400555135) < 1e-5
    assert abs(float(critmap.loc["sw_g0.178_full","critical_scale"]) - 1494.227842865) < 1e-5
    assert float(critmap.loc["sw_g0.05_full","sampled_first_status_change_scale"]) == 1000.0
    assert float(critmap.loc["sw_g0.178_full","sampled_first_status_change_scale"]) == 10000.0
    assert critmap.loc["sw_g0.05_full","kind"] == "calculated_status_flip_scale"
    assert critmap.loc["sw_g0.178_full","kind"] == "calculated_status_flip_scale"
    assert abs(float(bm["critical_scale"]["sw_g0.05_full"]) - 714.2400555135) < 1e-5
    assert abs(float(bm["critical_scale"]["sw_g0.178_full"]) - 1494.227842865) < 1e-5
    assert float(bm["sampled_first_status_change_scale"]["sw_g0.05_full"]) == 1000.0
    assert float(bm["sampled_first_status_change_scale"]["sw_g0.178_full"]) == 10000.0
    assert "not a threshold" in bm["critical_scale_note"]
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
    for key, p_end in [("mutation_only_observed_gc_low",0.386),
                       ("mutation_only_observed_gc_high",0.457)]:
        assert abs(float(ab.loc[key,"mutation_eta"]) - (2*p_end-1)) < 1e-12
        assert abs(float(ab.loc[key,"high_census_T"]) - (0.5+p_end*(1-p_end))) < 1e-12
        assert float(ab.loc[key,"high_census_T"]) > TARGET
        assert bool(ab.loc[key,"admissible"]) is True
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
    # quantitative analysis-plan feasibility checks (not merely column presence)
    plan_q = pd.read_csv(os.path.join(OUT, "stage1_plan_quantitative_checks.tsv"), sep="\t").set_index("id")
    power = pd.read_csv(os.path.join(OUT, "stage1_persistence_power.tsv"), sep="\t")
    cm = json.load(open(os.path.join(OUT, "stage1_context_metrics.json")))
    p1 = pred.set_index("id").loc["P1_orientation_persistence"]
    assert "(n_G - n_C)/(2 n_total)" in p1.operational_estimand
    assert "not historical any-point 0.0131" in p1.decision_threshold
    assert abs(float(plan_q.loc["P1_transmission_estimand", "threshold"]) - 0.0135100131929) < 1e-10
    assert float(plan_q.loc["P1_transmission_estimand", "threshold"]) > 0.0131
    assert float(cm["T_static_at_0_0131"]) > TARGET
    import math as _math
    assert np.allclose(power["required_site_generations_95_zero_switch"],
                       -_math.log(0.05)/power["lambda_rate"], rtol=1e-10)
    assert bool(power["cannot_resolve_with_3gen_1e4"].all())
    assert float(power["required_site_generations_95_zero_switch"].max()) > 1e10
    assert float(power["required_site_generations_95_zero_switch"].min()) > 1.1e8
    assert np.allclose(power["single_switch_N1e4_lower95"], 5.129329438755053e-06, rtol=1e-12)
    assert bool(power["single_switch_N1e4_exceeds_cap"].all())
    assert float(power["single_switch_N1e4_ratio_to_lambda"].max()) > 100.0
    p014 = power.set_index("label").loc["baseline_g0.014_root"]
    assert abs(float(p014.lambda_rate) - 5.864613738632164e-11) < 1e-20
    assert abs(float(p014.required_site_generations_95_zero_switch) - 51081493292.9) < 1e3
    assert abs(float(cm["p4_baseline_g0_014_required_exposures"]) - 51081493292.9) < 1e3
    p1pow = pd.read_csv(os.path.join(OUT, "stage1_p1_power.tsv"), sep="\t")
    p1map = dict(zip(p1pow.n_balanced, p1pow.one_sided_95_upper_b_at_balance))
    assert abs(p1map[30] - 0.16110733839) < 1e-9
    assert abs(p1map[300] - 0.0489912452912) < 1e-10
    assert p1map[3778] <= float(cm["g_static_cap_baseline"])
    assert "pilot" in p1.sampling_matching_rule.lower() and "3778" in p1.sampling_matching_rule
    assert "not an adequately powered design" in p1.sampling_matching_rule
    assert "1.30%" in p1.decision_threshold and "11738" in p1.decision_threshold
    assert "event-wise cancellation" in p1.decision_threshold
    assert "persistent site/orientation heterogeneity" in p1.decision_threshold
    assert "0.005" not in p1.decision_threshold
    assert "opposite orientations have opposite signs with orientation-averaged" not in p1.decision_threshold
    assert "0.021331" in p1.decision_threshold and "0.501094" in p1.decision_threshold
    assert "does NOT establish exact cancellation" in p1.decision_threshold
    assert "predicts high-census T~0.501094" not in p1.decision_threshold
    assert abs(float(cm["T_static_at_0_01"]) - 0.021331061087363292) < 1e-10
    assert abs(float(cm["T_static_at_0"]) - 0.5010942339296804) < 1e-10
    assert "P1_subthreshold_vs_cancellation" in plan_q.index
    p1sub = plan_q.loc["P1_subthreshold_vs_cancellation", "note"]
    assert "T_inf(g=0.01)" in p1sub and "does NOT establish exact cancellation" in p1sub
    p1pow_map = p1pow.set_index("n_balanced")
    assert abs(float(p1pow_map.loc[3778,"power_at_true_b_zero"]) - 0.012980169) < 1e-6
    assert float(p1pow_map.loc[11738,"power_at_true_b_zero"]) >= 0.8
    assert int(p1pow_map.loc[11738,"max_abs_half_deviation_accepted"]) == 69
    assert int(p1pow_map.loc[11738,"max_abs_count_difference_accepted"]) == 138
    assert float(p1pow_map.loc[14858,"power_at_true_b_zero"]) >= 0.9
    assert int(p1pow_map.loc[14858,"max_abs_half_deviation_accepted"]) == 100
    assert int(p1pow_map.loc[14858,"max_abs_count_difference_accepted"]) == 200
    assert "|n_G-n/2|<=max_abs_half_deviation" in str(p1pow_map.loc[11738,"acceptance_statistic"])
    assert abs(float(cm["p1_power80_if_countdiff_69_misread"]) - 0.47578991422799355) < 1e-10
    assert "|n_G-n/2|" in p1.sampling_matching_rule and "|n_G-n_C|<=" in p1.sampling_matching_rule
    assert "|n_G-n_C|<=138" in p1.sampling_matching_rule.replace(" ","")
    assert "47.58%" in p1.sampling_matching_rule
    p2_inv = pd.read_csv(os.path.join(OUT, "stage1_p2_static_monotonicity.tsv"), sep="\t")
    assert float(p2_inv.rel_error.max()) < 1e-10
    assert set(p2_inv.check_scope.unique()) == {"structural_monotonicity_only_not_joint_inference_validation"}
    p4 = pred.set_index("id").loc["P4_within_class_parameter_threshold"]
    assert "1.15e8" in p4.sampling_matching_rule and "1.54e10" in p4.sampling_matching_rule
    assert "5.11e10" in p4.sampling_matching_rule and "5.8646e-11" in p4.sampling_matching_rule
    assert "only switching-grid magnitudes g=.05 and g=.178" in p4.sampling_matching_rule
    assert "3.0e-4" in p4.sampling_matching_rule
    assert "5.8646e-11" in p4.prediction and "outside that grid range" in p4.prediction
    assert "only for the two switching-grid magnitudes" in p4.decision_threshold
    assert "5.11e10" in p4.decision_threshold
    assert "EXCEEDS lambda_max" in p4.decision_threshold
    assert "supports switching compatibility, not exclusion" in p4.decision_threshold
    assert "excludes compatibility with the proposed low-plateau mechanism" in p4.decision_threshold
    assert "excludes excessive switching" not in p4.decision_threshold
    assert "5.129e-6" in p4.operational_estimand
    assert "regardless of N" in p4.decision_threshold
    assert "never to lower-bound exclusion when switches are observed" in p4.decision_threshold
    assert "only to zero-switch" in p4.decision_threshold.lower()
    p4q = plan_q.loc["P4_persistence_exposure", "note"]
    assert "excludes compatibility with the proposed low-plateau mechanism" in p4q
    assert "excludes excessive switching" not in p4q
    assert "exposure minimum applies only to zero-switch" in p4q
    assert "regardless of N" in p4q
    p2 = pred.set_index("id").loc["P2_copying_vs_mutation_asymmetry"]
    assert "joint profile likelihood" in p2.operational_estimand.lower() or "joint likelihood profile" in p2.operational_estimand.lower()
    assert "no slope-to-transmission ratio conversion" in p2.decision_threshold.lower()
    assert "TWO SEPARATE mutation-only nulls (no copying)" in p2.operational_estimand
    assert "null A" in p2.decision_threshold and "null B" in p2.decision_threshold
    assert "at observed GC 0.386-0.457" in p2.operational_estimand
    assert "eta=-0.228 to -0.086" in p2.operational_estimand
    assert "NOT mutation-only" in p2.operational_estimand
    assert "-551.06 to -35.17" in p2.operational_estimand
    assert "not joint-inference validation" in p2.decision_threshold
    assert "not joint-inference validation" in p2.uncertainty_procedure
    assert "joint profile likelihood over eta and g for each null separately" not in p2.uncertainty_procedure
    assert "fixed/free parameters are model-specific" in p2.uncertainty_procedure
    assert "null A symmetric mutation-only fixes eta=0 and g=0" in p2.uncertainty_procedure
    assert "null B mutation-only matched-class-frequency null fixes g=0" in p2.uncertainty_procedure
    assert "estimates/profiles eta only" in p2.uncertainty_procedure
    assert "copying alternative has g free" in p2.uncertainty_procedure
    assert "only when both are identifiable" in p2.uncertainty_procedure
    roles = pd.read_csv(os.path.join(OUT, "stage1_p2_parameter_roles.tsv"), sep="	").set_index("alternative")
    assert len(roles) == 3
    assert roles.loc["null_A_symmetric_mutation_only","fixed_parameters"] == "eta=0; g=0 (no copying)"
    assert roles.loc["null_A_symmetric_mutation_only","free_parameters"] == "none"
    assert roles.loc["null_B_mutation_only_matched_class_frequency","fixed_parameters"] == "g=0 (no copying)"
    assert "eta only" in roles.loc["null_B_mutation_only_matched_class_frequency","free_parameters"]
    assert "g (profile likelihood and 95% CI)" in roles.loc["copying_alternative","free_parameters"]
    assert "jointly profiled only if identifiable" in roles.loc["copying_alternative","free_parameters"]
    est_b = roles.loc["null_B_mutation_only_matched_class_frequency","estimand"]
    assert "general bound T=0.5+p(1-p)>=0.5" in est_b
    assert "T=0.501094" in est_b and "T=0.737-0.748>0.7" in est_b
    assert "T=0.5+p(1-p)>0.7;" not in est_b
    assert "g_eq" not in p2.operational_estimand and "beta_model" not in p2.decision_threshold
    # Reporting consistency guards: coupling conversion, generator form, lambda evidence basis.
    docs_c = " ".join(open(os.path.join(OUT, "..", "..", "docs/biological-plateau-stage1.md")).read().split())
    readme_c = " ".join(open(os.path.join(OUT, "README.md")).read().split())
    assert "diversity-slope allowance in T" in docs_c and "1e-6/(T ln 10)" in docs_c
    assert "1e-6 per decade in beta" not in docs_c
    assert "3e-6 diversity allowance in T" in readme_c
    assert "1e-6/(T ln 10)" in readme_c
    assert "L(p^2)-2pLp" in docs_c and "partial_p^2" not in docs_c
    assert "not an empirical bound" in docs_c
    rng = pd.read_csv(os.path.join(OUT, "stage1_parameter_ranges.tsv"), sep="\t").set_index("parameter")
    assert "model-derived rate scale 2 U g p (not an empirical bound)" in str(rng.loc["lambda","evidence_basis"])
    assert "bounded empirically" not in str(rng.loc["lambda","evidence_basis"])
    assert "model-derived rate scale 2 U g p (not an empirical bound)" in open(os.path.join(OUT, "robustness.py")).read()
    assert "bounded empirically" not in open(os.path.join(OUT, "robustness.py")).read()
    p5 = pred.set_index("id").loc["P5_gc_conserving_component"]
    assert "0.0005" in p5.decision_threshold and "0.003448" in p5.decision_threshold
    assert "at least 0.01" not in p5.decision_threshold
    assert float(cm["p5_deficit_threshold"]) < float(cm["max_possible_mean_deficit"]) < 0.01
    assert abs(float(cm["max_possible_mean_deficit"]) - 0.003447836345) < 1e-8
    rtxt = open(os.path.join(OUT, "plot_stage1.R")).read()
    assert 'tolower(trimws(as.character(obs$has_census))) == "true"' in rtxt
    assert "stopifnot(nrow(obs) == 192)" in rtxt
    assert 'mutation_only_observed_gc_low="Mutation-only (obs GC low)"' in rtxt
    assert 'mutation_only_observed_gc_high="Mutation-only (obs GC high)"' in rtxt
    assert "stopifnot(nrow(altx) == 7" in rtxt
    assert "!anyNA(altx$alt_short)" in rtxt
    assert "all(table(altx$alt_short) > 0)" in rtxt
    assert "any(abs(altx$high_census_T - 0.737004) < 1e-5)" in rtxt
    assert "any(abs(altx$high_census_T - 0.748151) < 1e-5)" in rtxt
    assert "T=0.5+p(1-p)=0.737-0.748>0.7" in str(ab.loc["mutation_only_observed_gc_low","distinction"])
    assert "T=0.5+p(1-p)=0.737-0.748>0.7" in str(ab.loc["mutation_only_observed_gc_high","distinction"])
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
        p1_g_cap_baseline=float(cm["g_static_cap_baseline"]),
        p1_static_T_at_0_0131=float(cm["T_static_at_0_0131"]),
        p1_static_T_at_0_01=float(cm["T_static_at_0_01"]),
        p1_static_T_at_0=float(cm["T_static_at_0"]),
        p1_pilot_upper_b=float(p1map[30]),
        p1_n300_upper_b=float(p1map[300]),
        p1_required_balanced_n=3778,
        p1_required_balanced_upper_b=float(p1map[3778]),
        p1_power_at_true_zero_b_3778=float(p1pow_map.loc[3778,"power_at_true_b_zero"]),
        p1_power80_n=int(p1pow_map.index[p1pow_map.power_at_true_b_zero.ge(0.8)][0]),
        p1_power90_n=int(p1pow_map.index[p1pow_map.power_at_true_b_zero.ge(0.9)][0]),
        p1_power80_max_half_deviation=int(p1pow_map.loc[11738,"max_abs_half_deviation_accepted"]),
        p1_power80_max_count_difference=int(p1pow_map.loc[11738,"max_abs_count_difference_accepted"]),
        p1_power80_if_countdiff_69_misread=float(cm["p1_power80_if_countdiff_69_misread"]),
        p2_static_monotonicity_max_rel_error=float(p2_inv.rel_error.max()),
        p2_mutation_only_observed_gc_eta_min=float(cm["mutation_only_observed_gc_eta_min"]),
        p2_mutation_only_observed_gc_eta_max=float(cm["mutation_only_observed_gc_eta_max"]),
        p4_single_switch_N1e4_lower95=float(cm["p4_single_switch_N1e4_lower95"]),
        p4_single_switch_N1e4_ratio_to_max_cap=float(cm["p4_single_switch_N1e4_ratio_to_max_cap"]),
        p4_min_required_exposures=float(power["required_site_generations_95_zero_switch"].min()),
        p4_max_required_exposures=float(power["required_site_generations_95_zero_switch"].max()),
        p5_threshold=float(cm["p5_deficit_threshold"]),
        p5_max_possible_mean_deficit=float(cm["max_possible_mean_deficit"]),
    )
    json.dump(metrics, open(os.path.join(OUT, "stage1_metrics.json"), "w"), indent=2)
    print(json.dumps(metrics, indent=2))

if __name__ == "__main__":
    main()
