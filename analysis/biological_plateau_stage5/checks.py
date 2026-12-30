#!/usr/bin/env python3
"""Assert Stage 5 headline calibration, ordinary/suppressed joint feasibility, uncertainty, focal, independence and scope results."""
from __future__ import annotations
import os, json, math
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S5 = HERE
BENCH = 0.9853552148008142

def close(a, b, tol=1e-11):
    assert abs(float(a) - float(b)) <= tol, (a, b)

def main():
    reg = pd.read_csv(os.path.join(S5, "stage5_evidence_register.tsv"), sep="\t")
    cal = pd.read_csv(os.path.join(S5, "stage5_calibration_summary.tsv"), sep="\t")
    js = json.load(open(os.path.join(S5, "stage5_joint_summary.json")))
    jdf = pd.read_csv(os.path.join(S5, "stage5_joint_feasibility.tsv"), sep="\t")
    regdf = pd.read_csv(os.path.join(S5, "stage5_parameter_region_summary.tsv"), sep="\t")
    ep = pd.read_csv(os.path.join(S5, "stage5_baseline_endpoint_check.tsv"), sep="\t")
    eps = json.load(open(os.path.join(S5, "stage5_baseline_endpoint_check.json")))
    foc = pd.read_csv(os.path.join(S5, "stage5_focal_boundary_tests.tsv"), sep="\t")
    fs = json.load(open(os.path.join(S5, "stage5_focal_boundary_tests.json")))
    pred = pd.read_csv(os.path.join(S5, "stage5_predictions_vs_observations.tsv"), sep="\t")
    predj = json.load(open(os.path.join(S5, "stage5_predictions_vs_observations.json")))
    val = json.load(open(os.path.join(S5, "stage5_validation.json")))
    man = json.load(open(os.path.join(S5, "stage5_source_manifest.json")))
    n = 0
    def check(cond, msg):
        nonlocal n; n += 1
        assert cond, msg

    # Evidence register / calibration
    check(len(reg) == 22 and int(reg.empirical_constraint.sum()) == 7 and int(reg.hypothetical_sensitivity_range.sum()) == 3, "register counts")
    check(len(man["source_files"]) == 20 and len(cal) == 11, "source/calibration counts")
    def rr(eid): return reg[reg.evidence_id == eid].iloc[0]
    check((float(rr("E01_delta_human_marker_point").value_low), float(rr("E01_delta_human_marker_point").value_high)) == (0.176, 0.18), "delta point range")
    check((float(rr("E02_delta_human_CI_sensitivity").value_low), float(rr("E02_delta_human_CI_sensitivity").value_high)) == (0.08, 0.28), "delta CI range")
    check((float(rr("E04_U_human_marker_coverage").value_low), float(rr("E04_U_human_marker_coverage").value_high)) == (7.0e-6, 8.75e-6), "U endpoints")
    close(rr("E04_U_human_marker_coverage").median_or_baseline, 7.875e-6)
    close(rr("E05_mu_clade_neutral").value_low, 3.2532279809856056e-9, 1e-22)
    close(rr("E05_mu_clade_neutral").value_high, 1.17e-8, 1e-20)
    close(rr("E05_mu_clade_neutral").median_or_baseline, 4.608702686559481e-9, 1e-22)
    check(rr("E05_mu_clade_neutral").provenance_file == "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv", "mu source")
    check("10.1371/journal.pbio.3003799" in rr("E05_mu_clade_neutral").published_source and "10.1038/s41586-023-05752-y" in rr("E05_mu_clade_neutral").published_source, "mu DOIs")
    check(bool(rr("E07_g_within_class_bias").hypothetical_sensitivity_range) and not bool(rr("E07_g_within_class_bias").empirical_constraint), "g hypothetical")
    check(bool(rr("E16_p_bg_background_parameter").hypothetical_sensitivity_range) and not bool(rr("E16_p_bg_background_parameter").empirical_constraint), "p_bg model parameter")
    check("NOT equal to measured nonfocal GC" in rr("E16_p_bg_background_parameter").parameter_mapping, "p_bg not measured GC")
    check(bool(rr("E17_screened_aggregate_diversity_context").independent_of_fitted_observations) is False and "not independent" in str(rr("E17_screened_aggregate_diversity_context").notes).lower(), "E17 not independent")
    check("frozen GC matched subset" in str(rr("E19_empirical_census_endpoint").measurement_scope) and "7 screened species exceed" in str(rr("E19_empirical_census_endpoint").measurement_scope), "E19 scope")
    check("8.83e+12" in str(rr("E19_empirical_census_endpoint").measurement_scope), "E19 max exceedance")
    check("uncalibrated" in str(rr("E15a_background_suppression_all_recovered").notes).lower() and "uncalibrated" in str(rr("E15b_background_suppression_representative").notes).lower(), "E15 uncalibrated alternatives")
    close(rr("E12_P_nonfocal_whole_genome_GC").value_low, 0.38631); close(rr("E12_P_nonfocal_whole_genome_GC").value_high, 0.457133)
    close(rr("E13_P_representative_matched_core_GC").value_low, 0.3857109430713801); close(rr("E13_P_representative_matched_core_GC").value_high, 0.4580266472999267)
    close(rr("E14_P_all_recovered_GC").value_low, 0.304); close(rr("E14_P_all_recovered_GC").value_high, 0.8433734939759037)
    check(int(rr("E18_unmatched_residual_coordinate_limitation").value_low) == 7607199763, "unmatched residual count")
    check(int(rr("E19_empirical_census_endpoint").value_low) == 1618744682, "endpoint count")
    check(bool(rr("E20_experimental_within_class_repair_evidence").empirical_constraint) is False, "E20 qualitative not constraint")

    # Joint feasibility counts and baseline
    check(len(jdf) == 53504 and jdf[["combo_idx", "scenario"]].drop_duplicates().shape[0] == 608, "53504 rows / 608 cases")
    check(jdf.p_bg_label.nunique() == 11 and jdf.envelope.nunique() == 2 and jdf.background_suppression_scale.nunique() == 4, "11 pbg x 2 env x 4 scales")
    check(js["dense_grid_points"] == 4002 and js["empirical_census_endpoint_in_grid"] is True and js["empirical_census_mask_points"] == 969, "grid metadata")
    close(js["baseline_p_bg_0"]["recomputed_min_required_gc"], BENCH, 1e-12)
    close(js["baseline_p_bg_0"]["absolute_difference"], 0.0, 1e-15)
    check(js["baseline_p_bg_0"]["reproduced_to_reported_precision"] is True, "baseline precision")
    check(js["baseline_p_bg_0"]["model_feasible_cases"] == 343, "baseline model feasible 343")
    check(js["baseline_p_bg_0"]["stage3_status_counts"] == {"supported": 343, "excluded": 168, "unresolved": 97}, "stage3 statuses preserved")
    close(js["baseline_p_bg_0"]["empirical_census_subrange_min_required_gc"], 0.9840995559337952, 1e-12)
    check(js["baseline_p_bg_0"]["empirical_census_reproduction_matches"] is True, "empcensus reproduction")
    ordj = js["ordinary_unscaled_neutral"]
    check((ordj["n_rows"], ordj["model_feasible_rows"], ordj["empirical_containment_witness_n"], ordj["any_empirical_containment_witness"]) == (13376, 7546, 0, False), "ordinary subset counts")
    check(ordj["status_counts"] == {"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 3696, "unresolved_uncertainty_not_certified": 2134}, "ordinary statuses")
    supj = js["suppressed_background_alternatives"]
    check((supj["n_rows"], supj["model_feasible_rows"], supj["empirical_containment_witness_n"], supj["any_empirical_containment_witness"]) == (40128, 29878, 10344, True), "suppressed subset counts")
    byscale = {r["label"]: r["empirical_witnesses_n"] for r in supj["by_scale"]}
    check(byscale == {"ordinary_neutral_unscaled": 0, "scaled_neutral_s0.1_uncalibrated": 0,
                      "scaled_neutral_s0.01_uncalibrated": 3878, "scaled_neutral_s0.001_uncalibrated": 6466}, "suppression scale witnesses")
    check(js["status_counts_all_configurations"] == {"excluded_empirical_gc_upper_gap_negative": 27045, "excluded_model_requirements": 11768,
        "excluded_no_empirical_composition_witness": 35, "feasible_joint_witness_and_empirical_overlap": 10344, "unresolved_uncertainty_not_certified": 4312}, "all statuses")
    check(js["empirical_containment_witness_n"] == 10344 and js["any_empirical_containment_witness"] is True, "all witnesses")
    ce = js["counterexample_fixed_f"]
    close(ce["max_T_upper"], 0.009932584417871098, 1e-12)
    close(ce["max_abs_beta"], 0.0815517945090045, 1e-12)
    close(ce["p_agg_min"], 0.44950258044315, 1e-12); close(ce["p_agg_max"], 0.44950705469864993, 1e-12)
    check(ce["satisfies_T_cap"] and ce["satisfies_beta_cap"] and ce["satisfies_both_envelopes"], "counterexample satisfies conditions")
    check(ce["combo_idx"] == 49 and ce["scenario"] == "permanent_g0.014" and ce["background_suppression_scale"] == 0.01 and ce["f_copy"] == 0.45, "counterexample identity")
    ue = js["unresolved_example_combo60_sw_g0.05_half"]
    close(ue["nominal_T_max"], 0.0108254817357, 1e-12)
    close(ue["nominal_abs_beta_max"], 0.0999797665975, 1e-12)
    check(ue["nominal_satisfies_T_beta"] is True and ue["primary_status"] == "unresolved" and ue["configuration_status_pbg0_all_recovered"] == "unresolved_uncertainty_not_certified", "unresolved example")
    check(int((~jdf.joint_feasible.astype(bool) & (jdf.stage2_primary_status == "unresolved") & (jdf.configuration_status == "excluded_model_requirements")).sum()) == 0, "no unresolved labeled excluded")
    check(int((jdf.configuration_status == "unresolved_uncertainty_not_certified").sum()) == 4312, "unresolved rows total")
    check(int(jdf.stage2_primary_status.eq("unresolved").groupby([jdf.combo_idx, jdf.scenario]).any().sum()) == 97, "97 unresolved cases")
    p0all = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.background_suppression_label == "ordinary_neutral_unscaled") &
                  (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "all_recovered")].iloc[0]
    p0rep = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.background_suppression_label == "ordinary_neutral_unscaled") &
                  (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "representative")].iloc[0]
    close(p0all.empirical_gap_min, -0.155719383918188)
    close(p0all.empirical_gap_max, -0.1419817208249105)
    close(p0rep.empirical_gap_min, -0.541066230594165)
    close(p0rep.empirical_gap_max, -0.5273285675008875)
    check(len(regdf) == 176, "176 region rows")
    check(int(jdf.parameter_region_calibrated_point.astype(bool).sum()) == 27192, "27192 calibrated rows all scales")
    check((jdf.stage2_primary_status == "unresolved").groupby([jdf.combo_idx, jdf.scenario]).any().sum() == 97, "97 unresolved cases present")
    check(bool(jdf.delta_within_human_CI_sensitivity.all()) and bool(jdf.U_within_empirical_range.all()) and bool(jdf.mu_within_clade_range.all()), "all params in broad evidence ranges")
    check(str(jdf[jdf.p_bg_label == "p_bg_0_audited_baseline"].p_bg_role.iloc[0]) == "model_parameter_baseline_audited_Stage3", "baseline p_bg role")
    check(str(jdf[jdf.p_bg_label == "p_bg_0.5_symmetric_neutral"].p_bg_role.iloc[0]) == "theoretical_symmetric_background_model", "symmetric p_bg role")
    check("measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate" in str(jdf[jdf.p_bg_label == "measured_whole_genome_gc_mid"].p_bg_role.iloc[0]), "measured GC mapping role")
    check(bool(jdf.claim_scope.str.contains("model-relative").all()) and bool(jdf.claim_scope.str.contains("calibrated alternatives").all()), "model-relative claim scope")
    check("7,607,199,763" in js["unmatched_residual_limitation"] and "7,534,432,461" in js["unmatched_residual_limitation"], "unmatched residual limitation")
    check(js["endpoint_scope"]["screened_diversity_species_exceeding_endpoint"] == 7 and js["endpoint_scope"]["not_global_empirical_max"] is True, "endpoint scope summary")
    check(abs(js["endpoint_scope"]["screened_diversity_max_nc"] - 8.83e12) < 1e7, "screened max")

    # Endpoint check
    check(len(ep) == 3 and eps["endpoint_grid_membership"] == [False, True, True], "endpoint grid membership")
    close(eps["truncated_threshold"], 0.9886247593296352)
    close(eps["exact_endpoint_threshold"], 0.9886275832707766)
    close(eps["endpoint_minus_truncated"], 2.8239411413721882e-06, 1e-12)
    close(eps["refined_minus_exact"], 0.0, 1e-15)
    check(eps["endpoint_scope"]["screened_diversity_species_exceeding_endpoint"] == 7 and eps["endpoint_scope"]["not_global_empirical_max"] is True, "endpoint scope in endpoint check")
    check([int(ep.loc[ep.grid == "truncated_4001", "grid_points"].iloc[0]), int(ep.loc[ep.grid == "exact_endpoint_4002", "grid_points"].iloc[0]), int(ep.loc[ep.grid == "refined_8002", "grid_points"].iloc[0])] == [4001, 4002, 8002], "endpoint grid points")
    check([int(ep.loc[ep.grid == "truncated_4001", "mask_points"].iloc[0]), int(ep.loc[ep.grid == "exact_endpoint_4002", "mask_points"].iloc[0]), int(ep.loc[ep.grid == "refined_8002", "mask_points"].iloc[0])] == [968, 969, 1936], "endpoint mask points")

    # Focal
    check(len(foc) == 4, "4 focal rows")
    close(fs["constrained_breakpoints"]["representative"], 0.11971825419517437)
    close(fs["constrained_breakpoints"]["all_recovered"], 0.7629866372071425)
    close(fs["unconstrained_breakpoints"]["representative"], 0.4648340419982605)
    close(fs["unconstrained_breakpoints"]["all_recovered"], 0.855908084016573)
    check(fs["strict_boundary_equality_verified"] is True and bool(foc.boundary_equality_holds.all()), "boundary equality")
    check(fs["strict_exclusion_at_equality_any"] is False and not bool(foc.strict_exclusion_at_equality.any()), "equality not exclusion")
    check("aggregate mixture requirement" in fs["benchmark_scope"] and "NOT a focal-site composition requirement" in fs["benchmark_scope"], "focal benchmark scope")
    check("Conditional benchmark only" in fs["focal_mixture_mapping"] and "p_f=p_copy" in fs["focal_mixture_mapping"] and "P=p_bg" in fs["focal_mixture_mapping"], "focal conditional mapping")
    check(fs["focal_annotation_inferred"] is False and fs["focal_composition_inferred_from_aggregate"] is False, "no focal inference")
    c_rep = foc[(foc.envelope == "representative") & (foc.nonfocal_model == "constrained_whole_genome_envelope")].iloc[0]
    c_all = foc[(foc.envelope == "all_recovered") & (foc.nonfocal_model == "constrained_whole_genome_envelope")].iloc[0]
    u_all = foc[(foc.envelope == "all_recovered") & (foc.nonfocal_model == "unconstrained_[0,1]")].iloc[0]
    close(c_rep.example_upper, 0.9839487275, 1e-8)
    check(bool(c_rep.example_strict_exclusion) is True and float(c_all.example_upper) == 1.0 and bool(c_all.example_strict_exclusion) is False, "f=0.12 constrained interpretations")
    check(float(u_all.example_unconstrained_interval_lo) == 0.0 and float(u_all.example_unconstrained_interval_hi) == 1.0 and bool(u_all.example_strict_exclusion) is False, "f=0.12 unconstrained interval")

    # Predictions / independence
    check(len(pred) == 14, "14 prediction rows")
    check({str(k): int(v) for k, v in pred.comparison_status.value_counts().to_dict().items()} == predj["status_counts"], "prediction statuses")
    check(bool(pred.missing_measurement.str.len().gt(5).all()), "missing measurements populated")
    check((predj["observation_available_rows"], predj["observation_unavailable_rows"], predj["independent_observation_rows"]) == (10, 4, 4), "prediction availability/independence counts")
    p01 = pred[pred.prediction_id == "P01_copying_class_frequency_vs_observed_GC"].iloc[0]
    close(p01.predicted_low, 0.993084213209, 1e-12); close(p01.predicted_high, 0.999557579857, 1e-12)
    p02 = pred[pred.prediction_id == "P02_delta_human_marker_calibration"].iloc[0]
    p04 = pred[pred.prediction_id == "P04_U_conversion_coverage_calibration"].iloc[0]
    check((bool(p02.observation_independent_of_model_fit), bool(p04.observation_independent_of_model_fit)) == (False, False), "calibration sources not independent")
    check(p02.comparison_status == "calibration_source_not_independent_validation" and p04.comparison_status == "calibration_source_not_independent_validation", "calibration statuses")
    p07 = pred[pred.prediction_id == "P07_focal_fraction_and_GC_partial_identification"].iloc[0]
    check(p07.comparison_status == "nonidentifiable_missing_data" and abs(float(p07.predicted_low) - 0.11971825419517437) < 1e-12 and abs(float(p07.predicted_high) - 0.855908084016573) < 1e-12, "P07 status/breakpoints")
    p08 = pred[pred.prediction_id == "P08_background_suppression_vs_missing_measurement"].iloc[0]
    close(p08.predicted_low, 14.488976810204841, 1e-9); close(p08.predicted_high, 4911.643386274689, 1e-8)
    p10a = pred[pred.prediction_id == "P10a_ordinary_neutral_p_bg_joint_sweep"].iloc[0]
    p10b = pred[pred.prediction_id == "P10b_suppressed_background_alternatives"].iloc[0]
    check(p10a.comparison_status == "model_relative_exclusion_no_empirical_joint_witness_ordinary_neutral" and bool(p10a.observation_independent_of_model_fit) is False and
          "witnesses 0" in str(p10a.predicted_value_text) and "model-feasible rows 7546" in str(p10a.predicted_value_text), "P10a ordinary")
    check(p10b.comparison_status == "uncalibrated_suppressed_alternatives_empirical_witnesses_not_validation" and bool(p10b.observation_independent_of_model_fit) is False and
          "empirical containment witnesses 10344" in str(p10b.predicted_value_text) and "satisfies both envelopes=True" in str(p10b.predicted_value_text), "P10b suppressed")
    p11 = pred[pred.prediction_id == "P11_empirical_diversity_context"].iloc[0]
    check(p11.comparison_status == "compatible_context_not_independent_of_benchmark" and bool(p11.observation_independent_of_model_fit) is False and
          "192/192" in str(p11.observed_value_text) and "33/33" in str(p11.observed_value_text), "P11 not independent")
    p12 = pred[pred.prediction_id == "P12_strict_focal_boundary_equality"].iloc[0]
    check(p12.comparison_status == "analytic_identity_verified_no_biological_observation" and "strict exclusion at equality=False" in str(p12.predicted_value_text), "P12 analytic equality")

    # Discovery note and validation count
    disc = os.path.join(REPO, ".pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md")
    dtxt = open(disc).read() if os.path.isfile(disc) else ""
    check(all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]), "discovery headings")
    check(all(x in dtxt for x in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "p_bg", "no empirical joint witness", "ordinary", "suppressed", "10344", "unresolved", "frozen GC"]), "discovery key terms")
    check(val["all_validations_passed"] and val["n_checks"] == 121, "validation count 121")
    out = dict(all_checks_passed=True, n_checks=n, validation_checks=val["n_checks"],
               headline_values={
                   "baseline_min_required_gc": BENCH,
                   "joint_rows": 53504,
                   "ordinary_model_feasible_rows": 7546,
                   "ordinary_empirical_containment_witnesses": 0,
                   "suppressed_model_feasible_rows": 29878,
                   "suppressed_empirical_containment_witnesses": 10344,
                   "unresolved_rows": 4312,
                   "counterexample_max_T": 0.009932584417871098,
                   "counterexample_max_abs_beta": 0.0815517945090045,
                   "endpoint_scope_exceedances": 7,
                   "focal_constrained_breakpoints": fs["constrained_breakpoints"],
                   "focal_unconstrained_breakpoints": fs["unconstrained_breakpoints"],
                   "prediction_rows": 14,
                   "independent_observation_rows": 4})
    with open(os.path.join(S5, "stage5_checks.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps({"all_checks_passed": True, "n_checks": n, "validation_checks": val["n_checks"]}, indent=2))

if __name__ == "__main__":
    main()
