#!/usr/bin/env python3
"""Assert Stage 5 headline calibrations, joint-feasibility classifications, focal tests and discovery-note coverage."""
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

    # Evidence register and calibration summary
    check(len(reg) == 22 and int(reg.empirical_constraint.sum()) == 7 and int(reg.hypothetical_sensitivity_range.sum()) == 3, "register counts")
    check(len(man["source_files"]) == 20, "20 source files")
    check(len(cal) == 11, "11 calibration rows")
    def rr(eid): return reg[reg.evidence_id == eid].iloc[0]
    check((float(rr("E01_delta_human_marker_point").value_low), float(rr("E01_delta_human_marker_point").value_high)) == (0.176, 0.18), "delta point range")
    check((float(rr("E02_delta_human_CI_sensitivity").value_low), float(rr("E02_delta_human_CI_sensitivity").value_high)) == (0.08, 0.28), "delta CI range")
    close(rr("E01_delta_human_marker_point").median_or_baseline, 0.178)
    check((float(rr("E04_U_human_marker_coverage").value_low), float(rr("E04_U_human_marker_coverage").value_high)) == (7.0e-6, 8.75e-6), "U endpoints")
    close(rr("E04_U_human_marker_coverage").median_or_baseline, 7.875e-6)
    close(rr("E05_mu_clade_neutral").value_low, 3.2532279809856056e-9, 1e-22)
    close(rr("E05_mu_clade_neutral").value_high, 1.17e-8, 1e-20)
    close(rr("E05_mu_clade_neutral").median_or_baseline, 4.608702686559481e-9, 1e-22)
    check(rr("E05_mu_clade_neutral").provenance_file == "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv", "mu source")
    check("10.1371/journal.pbio.3003799" in rr("E05_mu_clade_neutral").published_source and "10.1038/s41586-023-05752-y" in rr("E05_mu_clade_neutral").published_source, "mu DOIs")
    check(bool(rr("E07_g_within_class_bias").hypothetical_sensitivity_range) and not bool(rr("E07_g_within_class_bias").empirical_constraint), "g hypothetical")
    check(bool(rr("E16_p_bg_background_parameter").hypothetical_sensitivity_range) and not bool(rr("E16_p_bg_background_parameter").empirical_constraint), "p_bg parameter policy")
    check("NOT equal to measured nonfocal GC" in rr("E16_p_bg_background_parameter").parameter_mapping, "p_bg not measured GC")
    close(rr("E12_P_nonfocal_whole_genome_GC").value_low, 0.38631)
    close(rr("E12_P_nonfocal_whole_genome_GC").value_high, 0.457133)
    close(rr("E13_P_representative_matched_core_GC").value_low, 0.3857109430713801)
    close(rr("E13_P_representative_matched_core_GC").value_high, 0.4580266472999267)
    close(rr("E14_P_all_recovered_GC").value_low, 0.304)
    close(rr("E14_P_all_recovered_GC").value_high, 0.8433734939759037)
    close(rr("E15a_background_suppression_all_recovered").value_low, 14.488976810204841, 1e-9)
    close(rr("E15a_background_suppression_all_recovered").value_high, 4911.643386274689, 1e-8)
    close(rr("E15a_background_suppression_all_recovered").median_or_baseline, 30.4546098529042, 1e-9)
    close(rr("E15b_background_suppression_representative").median_or_baseline, 129.608485597898, 1e-9)
    check(int(rr("E18_unmatched_residual_coordinate_limitation").value_low) == 7607199763, "unmatched residual count")
    check(int(rr("E19_empirical_census_endpoint").value_low) == 1618744682, "endpoint count")
    check(bool(rr("E20_experimental_within_class_repair_evidence").empirical_constraint) is False, "E20 qualitative not constraint")

    # Joint feasibility
    check(len(jdf) == 13376, "13376 rows")
    check(jdf[["combo_idx", "scenario"]].drop_duplicates().shape[0] == 608, "608 cases")
    check(jdf.p_bg_label.nunique() == 11 and jdf.envelope.nunique() == 2, "11 pbg x 2 envelopes")
    check(js["dense_grid_points"] == 4002 and js["empirical_census_endpoint_in_grid"] is True and js["empirical_census_mask_points"] == 969, "grid metadata")
    close(js["baseline_p_bg_0"]["recomputed_min_required_gc"], BENCH, 1e-12)
    close(js["baseline_p_bg_0"]["absolute_difference"], 0.0, 1e-15)
    check(js["baseline_p_bg_0"]["reproduced_to_reported_precision"] is True, "baseline precision")
    check(js["baseline_p_bg_0"]["model_feasible_cases"] == 343, "baseline model feasible 343")
    check(js["baseline_p_bg_0"]["stage3_status_counts"] == {"supported": 343, "excluded": 168, "unresolved": 97}, "stage3 statuses preserved")
    close(js["baseline_p_bg_0"]["empirical_census_subrange_min_required_gc"], 0.9840995559337952, 1e-12)
    check(js["baseline_p_bg_0"]["empirical_census_reproduction_matches"] is True, "empcensus reproduction")
    check(js["status_counts_all_configurations"] == {"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 5830}, "status counts")
    check(js["model_feasible_rows_n"] == 7546 and js["empirical_containment_witness_n"] == 0 and js["any_empirical_containment_witness"] is False, "zero empirical witnesses")
    feas = jdf.joint_feasible.astype(bool)
    check(int((~feas & (jdf.configuration_status != "excluded_model_requirements")).sum()) == 0, "infeasible status rule")
    check((jdf.loc[feas, "empirical_gap_upper_minus_required"] < 0).all(), "all feasible gaps negative")
    check((jdf.loc[feas, "f_copy_witness"].notna()).all(), "feasible rows have f witness")
    close((jdf.loc[feas, "witness_agg_gc_upper"] - jdf.loc[feas, "gc_required_upper_envelope"]).abs().max(), 0.0, 1e-12)
    p0all = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "all_recovered")].iloc[0]
    p0rep = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "representative")].iloc[0]
    close(p0all.empirical_gap_min, -0.155719383918188)
    close(p0all.empirical_gap_max, -0.1419817208249105)
    close(p0rep.empirical_gap_min, -0.541066230594165)
    close(p0rep.empirical_gap_max, -0.5273285675008875)
    check(len(regdf) == 44, "44 region rows")
    check(int(jdf.parameter_region_calibrated_point.astype(bool).sum()) == 6798, "6798 calibrated rows")
    check(int(jdf.loc[jdf.parameter_region_calibrated_point.astype(bool), "joint_feasible"].sum()) == 3806, "3806 calibrated feasible rows")
    check(int(jdf.loc[jdf.parameter_region_calibrated_point.astype(bool) & (jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered"), "joint_feasible"].sum()) == 173, "173 calibrated feasible cases")
    check(bool(jdf.delta_within_human_CI_sensitivity.all()) and bool(jdf.U_within_empirical_range.all()) and bool(jdf.mu_within_clade_range.all()), "all grid params within broad evidence ranges")
    check(str(jdf[jdf.p_bg_label == "p_bg_0_audited_baseline"].p_bg_role.iloc[0]) == "model_parameter_baseline_audited_Stage3", "baseline p_bg role")
    check(str(jdf[jdf.p_bg_label == "p_bg_0.5_symmetric_neutral"].p_bg_role.iloc[0]) == "theoretical_symmetric_background_model", "symmetric p_bg role")
    check("measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate" in str(jdf[jdf.p_bg_label == "measured_whole_genome_gc_mid"].p_bg_role.iloc[0]), "measured GC mapping role")
    check(bool(jdf.claim_scope.str.contains("model-relative").all()), "model-relative claim scope")
    check("7,607,199,763" in js["unmatched_residual_limitation"] and "7,534,432,461" in js["unmatched_residual_limitation"], "unmatched residual limitation")

    # Endpoint
    check(len(ep) == 3 and eps["endpoint_grid_membership"] == [False, True, True], "endpoint grid membership")
    close(eps["truncated_threshold"], 0.9886247593296352)
    close(eps["exact_endpoint_threshold"], 0.9886275832707766)
    close(eps["endpoint_minus_truncated"], 2.8239411413721882e-06, 1e-12)
    close(eps["refined_minus_exact"], 0.0, 1e-15)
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
    c_rep = foc[(foc.envelope == "representative") & (foc.nonfocal_model == "constrained_whole_genome_envelope")].iloc[0]
    c_all = foc[(foc.envelope == "all_recovered") & (foc.nonfocal_model == "constrained_whole_genome_envelope")].iloc[0]
    u_all = foc[(foc.envelope == "all_recovered") & (foc.nonfocal_model == "unconstrained_[0,1]")].iloc[0]
    close(c_rep.example_upper, 0.9839487275, 1e-8)
    check(bool(c_rep.example_strict_exclusion) is True and float(c_all.example_upper) == 1.0 and bool(c_all.example_strict_exclusion) is False, "f=.12 constrained interpretations")
    check(float(u_all.example_unconstrained_interval_lo) == 0.0 and float(u_all.example_unconstrained_interval_hi) == 1.0 and bool(u_all.example_strict_exclusion) is False, "f=.12 unconstrained interval")
    check(fs["focal_composition_inferred_from_aggregate"] is False, "no focal inference from aggregate")

    # Predictions
    check(len(pred) == 13, "13 predictions rows")
    check({str(k): int(v) for k, v in pred.comparison_status.value_counts().to_dict().items()} == predj["status_counts"], "prediction statuses")
    check(bool(pred.missing_measurement.str.len().gt(5).all()), "missing measurements populated")
    check(predj["independent_observation_rows"] == 6, "10 independent observation rows")
    p01 = pred[pred.prediction_id == "P01_copying_class_frequency_vs_observed_GC"].iloc[0]
    close(p01.predicted_low, 0.993084213209, 1e-12)
    close(p01.predicted_high, 0.999557579857, 1e-12)
    p02 = pred[pred.prediction_id == "P02_delta_human_marker_calibration"].iloc[0]
    p04 = pred[pred.prediction_id == "P04_U_conversion_coverage_calibration"].iloc[0]
    check((bool(p02.observation_independent_of_model_fit), bool(p04.observation_independent_of_model_fit)) == (False, False), "calibration sources not independent")
    check(p02.comparison_status == "calibration_source_not_independent_validation" and p04.comparison_status == "calibration_source_not_independent_validation", "calibration statuses")
    p07 = pred[pred.prediction_id == "P07_focal_fraction_and_GC_partial_identification"].iloc[0]
    check(p07.comparison_status == "nonidentifiable_missing_data" and abs(float(p07.predicted_low) - 0.11971825419517437) < 1e-12 and abs(float(p07.predicted_high) - 0.855908084016573) < 1e-12, "P07 breakpoints/status")
    p08 = pred[pred.prediction_id == "P08_background_suppression_vs_missing_measurement"].iloc[0]
    close(p08.predicted_low, 14.488976810204841, 1e-9)
    close(p08.predicted_high, 4911.643386274689, 1e-8)
    p10 = pred[pred.prediction_id == "P10_p_bg_alternatives_joint_sweep"].iloc[0]
    check(p10.comparison_status == "model_relative_exclusion_no_empirical_joint_witness" and "witnesses 0" in str(p10.predicted_value_text) and "model-feasible rows 7546" in str(p10.predicted_value_text), "P10 no witness")
    p11 = pred[pred.prediction_id == "P11_empirical_diversity_context"].iloc[0]
    check(p11.comparison_status == "compatible_context_not_model_validation" and "192/192" in str(p11.observed_value_text) and "33/33" in str(p11.observed_value_text), "P11 context")
    p12 = pred[pred.prediction_id == "P12_strict_focal_boundary_equality"].iloc[0]
    check(p12.comparison_status == "analytic_identity_verified_no_biological_observation" and "strict exclusion at equality=False" in str(p12.predicted_value_text), "P12 analytic equality")

    # Discovery note and validation count
    disc = os.path.join(REPO, ".pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md")
    dtxt = open(disc).read() if os.path.isfile(disc) else ""
    check(all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]), "discovery headings")
    check(all(x in dtxt for x in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "no empirical joint witness"]), "discovery key terms")
    check(val["all_validations_passed"] and val["n_checks"] == 103, "validation count 96")
    out = dict(all_checks_passed=True, n_checks=n, validation_checks=val["n_checks"],
               headline_values={
                   "baseline_min_required_gc": BENCH,
                   "baseline_model_feasible_cases": 343,
                   "joint_rows": 13376,
                   "model_feasible_rows": 7546,
                   "empirical_containment_witnesses": 0,
                   "p_bg0_all_recovered_gap_range": [-0.155719383918188, -0.1419817208249105],
                   "p_bg0_representative_gap_range": [-0.541066230594165, -0.5273285675008875],
                   "focal_constrained_breakpoints": fs["constrained_breakpoints"],
                   "focal_unconstrained_breakpoints": fs["unconstrained_breakpoints"],
                   "endpoint_shift": 2.8239411413721882e-06,
                   "prediction_rows": 13})
    with open(os.path.join(S5, "stage5_checks.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps({"all_checks_passed": True, "n_checks": n, "validation_checks": val["n_checks"]}, indent=2))

if __name__ == "__main__":
    main()
