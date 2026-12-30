#!/usr/bin/env python3
"""Assert Stage 5 headline evidence, joint feasibility (ordinary/suppressed/nominal/optimistic uncertainty), coverage mapping, focal, independence and scope results."""
from __future__ import annotations
import os, json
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
    nomdf = pd.read_csv(os.path.join(S5, "stage5_nominal_witnesses.tsv"), sep="\t")
    optdf = pd.read_csv(os.path.join(S5, "stage5_optimistic_witnesses.tsv"), sep="\t")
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
    def rr(eid): return reg[reg.evidence_id == eid].iloc[0]

    # Evidence register / calibration
    check(len(reg) == 28 and int(reg.empirical_constraint.sum()) == 10 and int(reg.hypothetical_sensitivity_range.sum()) == 3, "register counts 28/10/3")
    check(len(man["source_files"]) == 23 and len(cal) == 11, "manifest/calibration counts")
    check((float(rr("E01_delta_human_marker_point").value_low), float(rr("E01_delta_human_marker_point").value_high)) == (0.176, 0.18), "delta point range")
    check((float(rr("E02_delta_human_CI_sensitivity").value_low), float(rr("E02_delta_human_CI_sensitivity").value_high)) == (0.08, 0.28), "delta CI range")
    check((float(rr("E04_U_human_marker_coverage").value_low), float(rr("E04_U_human_marker_coverage").value_high)) == (7.0e-6, 8.75e-6), "U aggregate endpoints")
    check(rr("E04_U_human_marker_coverage").quantity == "U_aggregate_marker_coverage" and "f_copy" in str(rr("E04_U_human_marker_coverage").parameter_mapping), "E04 aggregate mapping")
    e23 = rr("E23_U_copying_component_unidentified")
    check("U_aggregate = f_copy*U_component" in str(e23.parameter_mapping) and "unidentified" in str(e23.notes).lower() and bool(e23.empirical_constraint) is False, "E23 component unidentified")
    check("E23" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids) and "aggregate" in str(cal[cal.parameter == "U"].iloc[0].empirical_range_kind).lower(), "calibration U component status")
    e24 = rr("E24_williams2015_pedigree_conversion_rate"); e25 = rr("E25_icelandic_de_novo_mutation_spectrum")
    check(float(e24.value_low) == 5.9e-6 and float(e24.value_high) == 5.9e-6 and e24.provenance_file == "main.md" and bool(e24.empirical_constraint) is True and "3,188" in str(e24.notes) and "2,912" in str(e24.notes) and "denominator" in str(e24.parameter_mapping).lower(), "E24 Williams rate and denominator")
    check(float(e25.value_low) == 0.8069 and float(e25.value_high) == 0.8424 and e25.provenance_file == "analysis/passenger/passenger_check.py" and bool(e25.empirical_constraint) is True and "84.24%" in str(e25.notes) and "80.69%" in str(e25.notes) and "66.67%" in str(e25.notes) and "eb30d911" in str(e25.published_source) and "DNMs/dnms.tsv" in str(e25.provenance_locator), "E25 mutation spectrum provenance")
    e26 = rr("E26_palamara2015_ibd_tmrca_conversion_rate")
    check(float(e26.value_low) == 6.0e-6 and float(e26.value_high) == 6.0e-6 and e26.provenance_file == "main.md" and bool(e26.empirical_constraint) is True and
          "NOT independent" in str(e26.parameter_mapping) and "comparable-denominator" in str(e26.parameter_mapping) and "tMRCA" in str(e26.measurement_scope) and "2,895" in str(e26.notes), "E26 Palamara assessment")
    check("E24" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids) and "E26" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids) and "E25" in str(cal[cal.parameter == "mu"].iloc[0].evidence_ids), "calibration E24/E25/E26 ids")
    e06 = rr("E06_mu_GC_changing_human_context")
    check("assumed_context_sensitivity_not_empirical" in str(e06.evidence_class) and bool(e06.empirical_constraint) is False and
          "assumed" in str(e06.range_kind).lower() and "manuscript-content.typ line 915" in str(e06.parameter_mapping) and
          "We assume a GC-to-AT mutation rate" in open(os.path.join(REPO, "manuscript-content.typ")).read() and
          "manuscript-content.typ" in man["source_files"], "E06 assumed non-empirical context")
    close(rr("E05_mu_clade_neutral").value_low, 3.2532279809856056e-9, 1e-22); close(rr("E05_mu_clade_neutral").value_high, 1.17e-8, 1e-20)
    close(rr("E05_mu_clade_neutral").median_or_baseline, 4.608702686559481e-9, 1e-22)
    check(rr("E05_mu_clade_neutral").provenance_file == "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv", "mu source")
    check("10.1371/journal.pbio.3003799" in rr("E05_mu_clade_neutral").published_source and "10.1038/s41586-023-05752-y" in rr("E05_mu_clade_neutral").published_source, "mu DOIs")
    check(bool(rr("E07_g_within_class_bias").hypothetical_sensitivity_range) and not bool(rr("E07_g_within_class_bias").empirical_constraint), "g hypothetical")
    check(bool(rr("E16_p_bg_background_parameter").hypothetical_sensitivity_range) and not bool(rr("E16_p_bg_background_parameter").empirical_constraint), "p_bg model parameter")
    check("NOT equal to measured nonfocal GC" in rr("E16_p_bg_background_parameter").parameter_mapping, "p_bg not measured GC")
    check(bool(rr("E17_screened_aggregate_diversity_context").independent_of_fitted_observations) is False, "E17 not independent")
    check("frozen GC matched subset" in str(rr("E19_empirical_census_endpoint").measurement_scope) and "7 screened species exceed" in str(rr("E19_empirical_census_endpoint").measurement_scope) and "8.83e+12" in str(rr("E19_empirical_census_endpoint").measurement_scope), "E19 scope")
    check("uncalibrated" in str(rr("E15a_background_suppression_all_recovered").notes).lower() and "uncalibrated" in str(rr("E15b_background_suppression_representative").notes).lower(), "E15 uncalibrated alternatives")
    e21 = rr("E21_schweiger2026_sperm_converted_SNP_GC_bias"); e22 = rr("E22_palsson2025_icelandic_pedigree_cotransmission")
    check((float(e21.value_low), float(e21.value_high), float(e21.median_or_baseline)) == (0.084, 0.130, 0.107), "E21 Schweiger delta range")
    check("1,815 converted SNPs" in str(e21.measurement_scope) and "60.7%" in str(e21.measurement_scope), "E21 scope")
    check(abs(float(e22.value_low) - 0.578) < 1e-12 and abs(float(e22.value_high) - 0.668) < 1e-12 and abs(float(e22.median_or_baseline) - 286.0/459.0) < 1e-12, "E22 Icelandic range")
    check("286/459" in str(e22.measurement_scope) and "conditional" in str(e22.parameter_mapping).lower(), "E22 conditional scope")
    close(rr("E12_P_nonfocal_whole_genome_GC").value_low, 0.38631); close(rr("E12_P_nonfocal_whole_genome_GC").value_high, 0.457133)
    close(rr("E13_P_representative_matched_core_GC").value_low, 0.3857109430713801); close(rr("E13_P_representative_matched_core_GC").value_high, 0.4580266472999267)
    close(rr("E14_P_all_recovered_GC").value_low, 0.304); close(rr("E14_P_all_recovered_GC").value_high, 0.8433734939759037)
    check(int(rr("E18_unmatched_residual_coordinate_limitation").value_low) == 7607199763, "unmatched residual count")
    check(int(rr("E19_empirical_census_endpoint").value_low) == 1618744682, "endpoint count")
    check(bool(rr("E20_experimental_within_class_repair_evidence").empirical_constraint) is False, "E20 qualitative not constraint")

    # Joint feasibility
    check(len(jdf) == 53504 and jdf[["combo_idx", "scenario"]].drop_duplicates().shape[0] == 608, "53504 rows / 608 cases")
    check(jdf.p_bg_label.nunique() == 11 and jdf.envelope.nunique() == 2 and jdf.background_suppression_scale.nunique() == 4, "11 pbg x 2 env x 4 scales")
    check(js["dense_grid_points"] == 4002 and js["empirical_census_endpoint_in_grid"] is True and js["empirical_census_mask_points"] == 969, "grid metadata")
    close(js["baseline_p_bg_0"]["recomputed_min_required_gc"], BENCH, 1e-12)
    close(js["baseline_p_bg_0"]["absolute_difference"], 0.0, 1e-15)
    check(js["baseline_p_bg_0"]["reproduced_to_reported_precision"] is True and js["baseline_p_bg_0"]["model_feasible_cases"] == 343, "baseline reproduction")
    check(js["baseline_p_bg_0"]["stage3_status_counts"] == {"supported": 343, "excluded": 168, "unresolved": 97}, "stage3 statuses preserved")
    close(js["baseline_p_bg_0"]["empirical_census_subrange_min_required_gc"], 0.9840995559337952, 1e-12)
    ordj = js["ordinary_unscaled_neutral"]
    check((ordj["n_rows"], ordj["model_feasible_rows"], ordj["empirical_containment_witness_n"], ordj["any_empirical_containment_witness"]) == (13376, 7546, 0, False), "ordinary subset counts")
    check(ordj["status_counts"] == {"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 3696, "unresolved_uncertainty_not_certified": 2134}, "ordinary statuses")
    supj = js["suppressed_background_alternatives"]
    check((supj["n_rows"], supj["model_feasible_rows"], supj["empirical_containment_witness_n"], supj["any_empirical_containment_witness"]) == (40128, 29878, 10344, True), "suppressed subset counts")
    byscale = {r["label"]: r for r in supj["by_scale"]}
    check({k: byscale[k]["empirical_witnesses_n"] for k in byscale} == {"ordinary_neutral_unscaled": 0, "scaled_neutral_s0.1_uncalibrated": 0,
        "scaled_neutral_s0.01_uncalibrated": 3878, "scaled_neutral_s0.001_uncalibrated": 6466}, "suppression scale witnesses")
    check(js["status_counts_all_configurations"] == {"excluded_empirical_gc_upper_gap_negative": 27011, "excluded_model_requirements": 11768,
        "excluded_no_empirical_composition_witness": 35, "feasible_joint_witness_and_empirical_overlap": 10344,
        "unresolved_nominal_witness_conservative_uncertainty": 18,
        "unresolved_optimistic_uncertainty_conservative_exclusion": 16,
        "unresolved_uncertainty_not_certified": 4312}, "all statuses")
    check(js["empirical_containment_witness_n"] == 10344 and js["any_empirical_containment_witness"] is True, "all witnesses")
    ce = js["counterexample_fixed_f"]
    close(ce["max_T_upper"], 0.009932584417871098, 1e-12); close(ce["max_abs_beta"], 0.0815517945090045, 1e-12)
    check(ce["satisfies_T_cap"] and ce["satisfies_beta_cap"] and ce["satisfies_both_envelopes"], "suppressed counterexample satisfies conditions")
    ue = js["unresolved_example_combo60_sw_g0.05_half"]
    close(ue["nominal_T_max"], 0.0108254817357, 1e-12); close(ue["nominal_abs_beta_max"], 0.0999797665975, 1e-12)
    check(ue["nominal_satisfies_T_beta"] is True and ue["primary_status"] == "unresolved" and ue["configuration_status_pbg0_all_recovered"] == "unresolved_uncertainty_not_certified", "unresolved example")
    check(int((~jdf.joint_feasible.astype(bool) & (jdf.stage2_primary_status == "unresolved") & (jdf.configuration_status == "excluded_model_requirements")).sum()) == 0, "no unresolved labeled excluded")
    check(int((jdf.configuration_status == "unresolved_uncertainty_not_certified").sum()) == 4312, "unresolved rows total")
    check(int(jdf.loc[jdf.stage2_primary_status == "unresolved", ["combo_idx", "scenario"]].drop_duplicates().shape[0]) == 97, "97 unresolved cases")
    # Nominal witnesses
    nomw = js["nominal_witness_conservative_uncertainty"]
    check(nomw["n_rows"] == 18 and len(nomdf) == 18, "18 nominal witness rows")
    check(nomw["by_envelope"] == {"all_recovered": 13, "representative": 5}, "nominal witness envelopes")
    check(nomw["by_suppression_scale"] == {"0.01": 11, "0.001": 7}, "nominal witness scales")
    ne = nomw["example_combo31"]
    close(ne["nominal_max_T"], 0.001973244351251139, 1e-12); close(ne["nominal_max_abs_beta"], 0.09993515654925184, 1e-12)
    close(ne["conservative_beta_upper_bound"], 0.10017595308003009, 1e-12)
    close(ne["nominal_p_agg_min"], 0.457976458820891, 1e-12); close(ne["nominal_p_agg_max"], 0.4579772989594331, 1e-12)
    check(ne["satisfies_nominal_T_beta"] is True and ne["conservative_beta_exceeds_cap"] is True, "nominal example values/flags")
    check(int((jdf.nominal_joint_feasible.astype(bool) & (jdf.configuration_status == "excluded_empirical_gc_upper_gap_negative")).sum()) == 0, "nominal feasible rows not excluded")
    # Optimistic/full-envelope witnesses
    oa = js["optimistic_uncertainty_analysis"]
    check(oa["n_rows_reclassified"] == 16 and len(optdf) == 16, "16 optimistic rows")
    check(oa["full_envelope_witness_n"] == 11 and oa["permissive_boundary_only_retained_n"] == 5, "11 full-envelope + 5 permissive-only")
    check(oa["previously_limited_optimistic_n"] == 13 and oa["newly_supported_from_prior_exclusions_n"] == 3, "13 prior + 3 new")
    check(oa["by_envelope"] == {"representative": 9, "all_recovered": 7} and oa["by_suppression_scale"] == {"0.001": 9, "0.01": 7}, "optimistic witness distribution")
    check(int((optdf.optimistic_full_envelope_feasible.fillna(False).astype(bool)).sum()) == 11 and
          int((optdf.optimistic_permissive_boundary_feasible.fillna(False).astype(bool)).sum()) == 13, "optimistic flags in table")
    check(int((jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_joint_feasible.fillna(False).astype(bool)).sum()) == 0, "no excluded row has optimistic claim")
    check(int((jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_full_envelope_feasible.fillna(False).astype(bool)).sum()) == 0, "no excluded row has full-envelope witness")
    check(int((jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_permissive_boundary_feasible.fillna(False).astype(bool)).sum()) == 0, "no excluded row has permissive flag")
    check(int((jdf.optimistic_joint_feasible.fillna(False).astype(bool) & (jdf.configuration_status != "unresolved_optimistic_uncertainty_conservative_exclusion")).sum()) == 0, "optimistic rows unresolved")
    oe = oa["auditor_style_example_combo33"]
    close(oe["max_T"], 0.007071971455204779, 1e-12); close(oe["max_abs_beta"], 0.09996057391801329, 1e-12)
    close(oe["p_agg_min"], 0.8433642284047429, 1e-12); close(oe["p_agg_max"], 0.8433730984997785, 1e-12)
    check(oe["f_copy"] == 0.688461 and oe["delta_T_copy"] == 2e-5 and oe["satisfies_T_beta"] is True and oe["satisfies_all_recovered_envelope"] is True, "auditor combo33 witness")
    oef = oa["full_envelope_example_combo33"]
    close(oef["f_copy"], 0.6882410931499261, 1e-12); close(oef["max_T"], 0.007074173489296166, 1e-12)
    close(oef["max_abs_beta"], 0.09991583578548613, 1e-12)
    r49 = jdf[(jdf.combo_idx == 49) & (jdf.scenario == "permanent_g0.05") & (jdf.p_bg_label == "measured_whole_genome_gc_high") &
              (jdf.background_suppression_scale == 0.01) & (jdf.envelope == "all_recovered")].iloc[0]
    r83 = jdf[(jdf.combo_idx == 83) & (jdf.scenario == "permanent_g0.05") & (jdf.p_bg_label == "measured_whole_genome_gc_high") &
              (jdf.background_suppression_scale == 0.01) & (jdf.envelope == "all_recovered")].iloc[0]
    check(bool(r49.optimistic_full_envelope_feasible) and bool(r83.optimistic_full_envelope_feasible) and
          r49.configuration_status == r83.configuration_status == "unresolved_optimistic_uncertainty_conservative_exclusion", "combos49/83 reclassified")
    # Coverage mixture-denominator mapping using common empirical/model fraction, not minimum-GC fw
    cov = js["coverage_calibration_mapping"]
    check(cov["human_marker_aggregate_coverage_range"] == [7e-6, 8.75e-6] and cov["headline_combo49_fixed_f"] == 0.45, "coverage range/f")
    close(cov["headline_combo49_implied_aggregate_coverage"], 3.5415e-6, 1e-15)
    check(cov["headline_combo49_below_human_aggregate_range"] is True and cov["component_calibration_status"] == "unidentified_without_independent_f_copy", "coverage unidentified diagnosis")
    check((cov["model_feasible_rows"], cov["model_feasible_at_min_gc_fw_in_range_n"], cov["empirical_witness_rows"],
           cov["empirical_witness_midpoint_in_range_n"], cov["common_fraction_coverage_and_constraints_n"],
           cov["common_fraction_calibrated_delta_point_n"], cov["common_fraction_by_envelope"],
           cov["common_fraction_all_all_recovered"], cov["common_fraction_none_representative"]) ==
          (37424, 11078, 10344, 18, 309, 156, {"all_recovered": 309}, True, True), "coverage mapping counts")
    check("U_aggregate = f_copy * U_component" in cov["mapping_equation"] and "E23" in cov["e04_scope"], "coverage mapping equation/E23")
    fw_ok = jdf.f_copy_witness.notna(); emp_ok = jdf.empirical_containment_witness_exists.fillna(False).astype(bool); com_ok = jdf.coverage_common_f_exists.fillna(False).astype(bool)
    check(float((jdf.loc[fw_ok, "coverage_aggregate_if_U_component_at_fw"] - jdf.loc[fw_ok, "f_copy_witness"] * jdf.loc[fw_ok, "U"]).abs().max()) < 1e-18, "coverage fw identity")
    check(int(emp_ok.sum()) == 10344 and int(jdf.coverage_empirical_witness_midpoint_in_range.fillna(False).astype(bool).sum()) == 18 and
          float((jdf.loc[emp_ok, "coverage_aggregate_if_U_component_at_empirical_witness"] - jdf.loc[emp_ok, "empirical_witness_f"] * jdf.loc[emp_ok, "U"]).abs().max()) < 1e-18, "coverage empirical witness midpoint")
    check(int(com_ok.sum()) == 309 and int((com_ok & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 156 and
          int((com_ok & (jdf.envelope == "all_recovered")).sum()) == 309 and int((com_ok & (jdf.envelope == "representative")).sum()) == 0, "coverage common-f counts")
    check(bool((jdf.loc[com_ok, "coverage_common_f_lower"] <= jdf.loc[com_ok, "coverage_common_f_witness"] + 1e-13).all()) and
          bool((jdf.loc[com_ok, "coverage_common_f_witness"] <= jdf.loc[com_ok, "coverage_common_f_upper"] + 1e-13).all()) and
          bool(((jdf.loc[com_ok, "coverage_common_f_lower"] * jdf.loc[com_ok, "U"]) <= 8.75e-6 + 1e-13).all()) and
          bool(((jdf.loc[com_ok, "coverage_common_f_upper"] * jdf.loc[com_ok, "U"]) >= 7.0e-6 - 1e-13).all()) and
          bool((jdf.loc[com_ok, "coverage_common_f_lower"] >= jdf.loc[com_ok, "empirical_witness_f_lo"] - 1e-13).all()) and
          bool((jdf.loc[com_ok, "coverage_common_f_upper"] <= jdf.loc[com_ok, "empirical_witness_f_hi"] + 1e-13).all()), "coverage common-f interval properties")
    cex = cov["common_fraction_example"]
    close(cex["common_f_witness"], 0.8223400041675506, 1e-12); close(cex["coverage_common_f_lower"], 0.8, 1e-12); close(cex["coverage_common_f_upper"], 0.8446800083351012, 1e-12)
    check(cex["combo_idx"] == 2 and cex["scenario"] == "permanent_g0.014" and cex["envelope"] == "all_recovered", "coverage common-f example")
    wcov = js["williams_conversion_coverage_sensitivity"]
    check(wcov["estimate_per_bp_per_meiosis"] == 5.9e-6 and (wcov["accommodated_rows_n"], wcov["outside_reported_coverage_screen_n"],
        wcov["in_reported_coverage_screen_overlap_n"], wcov["calibrated_delta_point_rows_n"]) == (3188, 2912, 276, 1523), "Williams sensitivity counts")
    check((wcov["mu_aggregate_below_E05_lower_rows_n"], wcov["mu_aggregate_below_E05_lower_calibrated_delta_point_n"],
        wcov["mu_aggregate_E05_compatible_rows_n"], wcov["mu_aggregate_E05_compatible_calibrated_delta_point_n"]) == (339, 141, 2849, 1382), "Williams aggregate mu counts")
    wac = jdf.williams_rate_accommodated.fillna(False).astype(bool)
    wmb = jdf.williams_mu_aggregate_below_E05_lower.fillna(False).astype(bool)
    wmc = jdf.williams_mu_aggregate_E05_compatible.fillna(False).astype(bool)
    check(int((wac & wmb).sum()) == 339 and int((wac & wmb & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 141 and
          int((wac & wmc).sum()) == 2849 and int((jdf.loc[wac, "williams_joint_classification"] == "unresolved_williams_mu_aggregate_below_E05_lower_scope").sum()) == 339, "Williams aggregate mu table classifications")
    check(wcov["by_envelope"] == {"all_recovered": 3188} and wcov["all_all_recovered"] is True and wcov["none_representative"] is True, "Williams envelope scope")
    w_acc = jdf.williams_rate_accommodated.fillna(False).astype(bool); w_in = jdf.williams_rate_in_reported_coverage_screen.fillna(False).astype(bool); w_out = jdf.williams_rate_outside_reported_coverage_screen.fillna(False).astype(bool)
    check(int(w_acc.sum()) == 3188 and int(w_in.sum()) == 276 and int(w_out.sum()) == 2912 and int((w_acc & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 1523, "Williams table counts")
    check(float((jdf.loc[w_acc, "williams_required_f_if_aggregate_coverage"] - 5.9e-6 / jdf.loc[w_acc, "U"]).abs().max()) < 1e-15, "Williams f mapping identity")
    check("Williams" in wcov["source"] and "meiosis" in (wcov["denominator_reconciliation"] + " " + wcov["comparable_denominator_sensitivity_assumption"]).lower() and "halldorsson" in wcov["denominator_reconciliation"].lower() and "narasimhan" in wcov["denominator_reconciliation"].lower(), "Williams provenance/denominator")
    pj = js["palamara_2015_conversion_rate_assessment"]
    check((pj["accommodated_rows_n"], pj["outside_reported_coverage_screen_n"], pj["in_reported_coverage_screen_overlap_n"], pj["calibrated_delta_point_rows_n"],
        pj["mu_aggregate_below_E05_lower_rows_n"], pj["mu_aggregate_below_E05_lower_calibrated_delta_point_n"],
        pj["mu_aggregate_E05_compatible_rows_n"], pj["mu_aggregate_E05_compatible_calibrated_delta_point_n"],
        pj["outside_both_previous_coverage_screens_rows_n"], pj["outside_both_previous_coverage_screens_calibrated_delta_point_n"]) ==
        (2895, 2617, 278, 1406, 296, 123, 2599, 1283, 43, 24), "Palamara assessment/joint counts")
    check(pj["estimate_per_bp_per_meiosis"] == 6.0e-6 and "NOT independent" in pj["independence_assessment"] and "comparable-denominator" in pj["applicability_assessment"], "Palamara independence/applicability")
    pal_acc = jdf.palamara_rate_accommodated.fillna(False).astype(bool); pal_b = jdf.palamara_mu_aggregate_below_E05_lower.fillna(False).astype(bool)
    pal_c = jdf.palamara_mu_aggregate_E05_compatible.fillna(False).astype(bool); pal_ob = jdf.palamara_outside_both_previous_coverage_screens.fillna(False).astype(bool)
    check(int(pal_acc.sum()) == 2895 and int((pal_acc & pal_b).sum()) == 296 and int((pal_acc & pal_b & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 123 and
          int((pal_acc & pal_c).sum()) == 2599 and int(pal_ob.sum()) == 43 and
          int((jdf.loc[pal_acc, "palamara_joint_classification"] == "unresolved_palamara_mu_aggregate_below_E05_lower_scope").sum()) == 296,
          "Palamara joint table classification")
    check(pj["joint_classification_counts"] == {"palamara_mu_aggregate_within_E05_scope": 2599, "unresolved_palamara_mu_aggregate_below_E05_lower_scope": 296} and
          "296" in pj["joint_scope_diagnosis"] and "123" in pj["joint_scope_diagnosis"] and "43" in pj["joint_scope_diagnosis"], "Palamara joint scope diagnosis")
    mua = js["mu_aggregate_mapping"]
    check((mua["coverage_witness_rows_n"], mua["aggregate_mu_below_E05_lower_rows_n"], mua["calibrated_delta_point_below_E05_lower_rows_n"],
        mua["aggregate_mu_E05_compatible_rows_n"], mua["calibrated_delta_point_compatible_rows_n"]) == (309, 42, 18, 267, 138), "mu aggregate mapping counts")
    close(mua["mixture_gc_changing_fraction_min"], 0.5714285714285714, 1e-12); close(mua["mixture_gc_changing_fraction_max"], 0.5955411950444381, 1e-12)
    check(mua["e04_e05_compatible_rows_n"] == 267 and mua["observed_gc_changing_fraction_range"] == [0.8069, 0.8424] and
          "2f/(2+f)" in mua["mutation_spectrum_prediction_scope"], "calibrated mixture mutation spectrum prediction")
    close(mua["example_combo32"]["mu_aggregate_max"], 3.0840247365101638e-9, 1e-20); close(mua["example_combo32"]["E05_mu_lower"], 3.2532279809856056e-9, 1e-22)
    check(mua["example_combo32"]["below_E05_lower"] is True and "mu*(2+f_copy)/3" in mua["mapping_scope"], "mu aggregate example formula")
    mbelow = jdf.mu_aggregate_below_E05_lower.fillna(False).astype(bool); mcom = jdf.coverage_common_f_exists.fillna(False).astype(bool)
    check(int(mbelow.sum()) == 42 and int((mbelow & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 18 and int((mcom & ~mbelow).sum()) == 267, "mu aggregate table counts")
    check(int(((jdf.combo_idx == 32) & mbelow).sum()) == 6, "combo32 aggregate mu rows")
    check(js["plateau_criterion"]["T_ceiling_benchmark"] == 0.01643 and "|beta| <= 0.1" in js["plateau_criterion"]["primary_criterion"], "plateau criterion stated")
    check(js["coupling_transfer_assumption"]["T_diversity_allowance"] == 3e-6 and js["coupling_transfer_assumption"]["T_slope_allowance_per_decade"] == 1e-6 and js["coupling_transfer_assumption"]["calibrated"] is False, "coupling assumption stated")
    p0all = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.background_suppression_label == "ordinary_neutral_unscaled") &
                  (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "all_recovered")].iloc[0]
    p0rep = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.background_suppression_label == "ordinary_neutral_unscaled") &
                  (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "representative")].iloc[0]
    close(p0all.empirical_gap_min, -0.155719383918188); close(p0all.empirical_gap_max, -0.1419817208249105)
    close(p0rep.empirical_gap_min, -0.541066230594165); close(p0rep.empirical_gap_max, -0.5273285675008875)
    check(len(regdf) == 176, "176 region rows")
    check(int(jdf.parameter_region_calibrated_point.astype(bool).sum()) == 27192, "27192 calibrated rows all scales")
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
    close(eps["truncated_threshold"], 0.9886247593296352); close(eps["exact_endpoint_threshold"], 0.9886275832707766)
    close(eps["endpoint_minus_truncated"], 2.8239411413721882e-06, 1e-12); close(eps["refined_minus_exact"], 0.0, 1e-15)
    check(eps["endpoint_scope"]["screened_diversity_species_exceeding_endpoint"] == 7 and eps["endpoint_scope"]["not_global_empirical_max"] is True, "endpoint scope in endpoint check")

    # Focal
    check(len(foc) == 4, "4 focal rows")
    close(fs["constrained_breakpoints"]["representative"], 0.11971825419517437); close(fs["constrained_breakpoints"]["all_recovered"], 0.7629866372071425)
    close(fs["unconstrained_breakpoints"]["representative"], 0.4648340419982605); close(fs["unconstrained_breakpoints"]["all_recovered"], 0.855908084016573)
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

    # Predictions / independence / independent human observations
    check(len(pred) == 17, "17 prediction rows")
    check({str(k): int(v) for k, v in pred.comparison_status.value_counts().to_dict().items()} == predj["status_counts"], "prediction statuses")
    check(bool(pred.missing_measurement.str.len().gt(5).all()), "missing measurements populated")
    check((predj["observation_available_rows"], predj["observation_unavailable_rows"], predj["independent_observation_rows"]) == (13, 4, 7), "prediction availability/independence counts")
    p01 = pred[pred.prediction_id == "P01_copying_class_frequency_vs_observed_GC"].iloc[0]
    close(p01.predicted_low, 0.993084213209, 1e-12); close(p01.predicted_high, 0.999557579857, 1e-12)
    check("ordinary neutral" in str(p01.caveat).lower() and "suppressed" in str(p01.caveat).lower(), "P01 caveat qualified")
    p04 = pred[pred.prediction_id == "P04_U_conversion_coverage_calibration"].iloc[0]
    check(p04.comparison_status == "calibration_source_not_independent_validation" and "aggregate" in str(p04.caveat).lower() and "E23" in str(p04.caveat) and
          "Williams" in str(p04.caveat) and "5.9e-6" in str(p04.caveat) and "3,188" in str(p04.caveat) and "2,912" in str(p04.caveat) and "E24" in str(p04.caveat) and "339" in str(p04.caveat) and "141" in str(p04.caveat), "P04 aggregate/component/Williams caveat")
    p05 = pred[pred.prediction_id == "P05_mu_clade_calibration"].iloc[0]
    check("E25" in str(p05.caveat) and "80.69-84.24" in str(p05.caveat) and "66.67%" in str(p05.caveat) and "57.14-59.55" in str(p05.caveat), "P05 mutation-spectrum caveat")
    p15 = pred[pred.prediction_id == "P15_mutation_spectrum_GC_changing_fraction"].iloc[0]
    close(p15.predicted_low, 0.5714285714285714, 1e-12); close(p15.predicted_high, 0.5955411950444381, 1e-12); close(p15.observed_low, 0.8069, 1e-12); close(p15.observed_high, 0.8424, 1e-12)
    check(p15.comparison_status == "independent_observation_exceeds_calibrated_mixture_prediction_context_limited" and bool(p15.observation_independent_of_model_fit) is True and
          "84.24%" in str(p15.observed_value_text) and "80.69%" in str(p15.observed_value_text) and
          "57.14" in str(p15.predicted_value_text) and "59.55" in str(p15.predicted_value_text), "P15 calibrated-mixture mutation spectrum")
    p10a = pred[pred.prediction_id == "P10a_ordinary_neutral_p_bg_joint_sweep"].iloc[0]
    p10b = pred[pred.prediction_id == "P10b_suppressed_background_alternatives"].iloc[0]
    check(p10a.comparison_status == "model_relative_exclusion_no_empirical_joint_witness_ordinary_neutral" and bool(p10a.observation_independent_of_model_fit) is False and
          "witnesses 0" in str(p10a.predicted_value_text), "P10a ordinary")
    check(p10b.comparison_status == "uncalibrated_suppressed_alternatives_empirical_witnesses_not_validation" and bool(p10b.observation_independent_of_model_fit) is False and
          "empirical containment witnesses 10344" in str(p10b.predicted_value_text), "P10b suppressed")
    p11 = pred[pred.prediction_id == "P11_empirical_diversity_context"].iloc[0]
    check(p11.comparison_status == "compatible_context_not_independent_of_benchmark" and bool(p11.observation_independent_of_model_fit) is False, "P11 not independent")
    p13 = pred[pred.prediction_id == "P13_schweiger2026_sperm_converted_SNP_GC_bias"].iloc[0]
    check(p13.comparison_status == "independent_observation_lower_than_point_calibration_within_CI_sensitivity" and bool(p13.observation_independent_of_model_fit) is True and
          abs(float(p13.observed_low) - 0.084) < 1e-12 and abs(float(p13.observed_high) - 0.130) < 1e-12, "P13 Schweiger")
    p14 = pred[pred.prediction_id == "P14_palsson2025_icelandic_pedigree_cotransmission"].iloc[0]
    check(p14.comparison_status == "conditional_cotransmission_observation_not_direct_bias_test" and bool(p14.observation_independent_of_model_fit) is True and
          abs(float(p14.observed_low) - 0.578) < 1e-12 and abs(float(p14.observed_high) - 0.668) < 1e-12, "P14 Icelandic")
    p12 = pred[pred.prediction_id == "P12_strict_focal_boundary_equality"].iloc[0]
    check(p12.comparison_status == "analytic_identity_verified_no_biological_observation", "P12 analytic equality")

    # Discovery note and validation count
    disc = os.path.join(REPO, ".pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md")
    dtxt = open(disc).read() if os.path.isfile(disc) else ""
    check(all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]), "discovery headings")
    check(all(x in dtxt for x in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "p_bg",
        "no empirical joint witness", "ordinary", "suppressed", "10344", "unresolved", "frozen GC", "Schweiger", "Icelandic",
        "unresolved_nominal_witness_conservative_uncertainty", "0.100176", "0.01643", "coupling",
        "unresolved_optimistic_uncertainty_conservative_exclusion", "3.5415", "U_aggregate", "seven prediction rows",
        "full-envelope", "combos 33, 49 and 83", "309", "18 of 10,344", "16",
        "28 rows", "23 SHA-256", "Williams", "5.9e-6", "3,188", "2,912", "276 overlap", "84.24", "80.69", "66.67",
        "42 rows", "3.0840247365", "17 rows", "P15", "339", "141", "57.14", "59.55", "E26", "Palamara", "passenger_check.py",
        "296", "123", "43", "unresolved_palamara_mu_aggregate_below_E05_lower_scope", "manuscript-content.typ", "assumed"]), "discovery key terms")
    check(val["all_validations_passed"] and val["n_checks"] == len(pd.read_csv(os.path.join(S5, "stage5_validation.tsv"), sep="\t")), "validation count matches validation table")
    out = dict(all_checks_passed=True, n_checks=n, validation_checks=val["n_checks"],
               headline_values={
                   "baseline_min_required_gc": BENCH,
                   "joint_rows": 53504,
                   "ordinary_model_feasible_rows": 7546,
                   "ordinary_empirical_containment_witnesses": 0,
                   "suppressed_model_feasible_rows": 29878,
                   "suppressed_empirical_containment_witnesses": 10344,
                   "nominal_witness_conservative_uncertainty_rows": 18,
                   "optimistic_witness_conservative_uncertainty_rows": 16,
                   "optimistic_full_envelope_witness_rows": 11,
                   "unresolved_uncertainty_not_certified_rows": 4312,
                   "coverage_combo49_implied_aggregate": 3.5415e-6,
                   "coverage_model_feasible_at_min_gc_fw_in_range": 11078,
                   "coverage_empirical_witness_midpoint_in_range": 18,
                   "coverage_common_fraction_coverage_and_constraints": 309,
                   "coverage_common_fraction_calibrated_delta_point": 156,
                   "williams_accommodated_rows": 3188,
                   "williams_outside_reported_coverage_screen": 2912,
                   "mu_aggregate_below_E05_lower_rows": 42,
                   "mu_aggregate_calibrated_below_E05_lower_rows": 18,
                   "williams_mu_aggregate_below_E05_lower_rows": 339,
                   "williams_mu_aggregate_below_E05_lower_calibrated": 141,
                   "mixture_gc_changing_fraction_min": 0.5714285714285714,
                   "mixture_gc_changing_fraction_max": 0.5955411950444381,
                   "palamara_accommodated_rows": 2895,
                   "palamara_mu_aggregate_below_E05_lower_rows": 296,
                   "palamara_mu_aggregate_below_E05_lower_calibrated": 123,
                   "palamara_outside_both_previous_coverage_screens": 43,
                   "prediction_rows": int(len(pred)),
                   "independent_observation_rows": int(predj["independent_observation_rows"])})
    with open(os.path.join(S5, "stage5_checks.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps({"all_checks_passed": True, "n_checks": n, "validation_checks": val["n_checks"]}, indent=2))

if __name__ == "__main__":
    main()
