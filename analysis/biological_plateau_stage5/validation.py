#!/usr/bin/env python3
"""Independent checks for Stage 5 evidence register, calibration, joint feasibility and focal tests."""
from __future__ import annotations
import os, sys, json, math, glob, hashlib
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S1 = os.path.join(REPO, "analysis", "biological_plateau_stage1")
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = os.path.join(REPO, "analysis", "biological_plateau_stage3")
S4 = os.path.join(REPO, "analysis", "biological_plateau_stage4")
S5 = HERE
sys.path.insert(0, S2); sys.path.insert(0, S3)
import model as sm
import model_requirements as mr

BENCH = 0.9853552148008142

def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

def load_json_strict(path):
    def bad_constant(x): raise ValueError("non-finite JSON constant: " + x)
    return json.loads(open(path).read(), parse_constant=bad_constant)

def main():
    checks = []
    def add(name, val, ref, err, ok):
        errv = float(err) if isinstance(err, (int, float, np.floating, np.integer)) else (0.0 if ok else 1.0)
        checks.append(dict(check=name, value=str(val), reference=str(ref), error=str(errv), ok=bool(ok)))
        if not ok:
            raise AssertionError((name, val, ref, errv))

    # 0 Strict JSON validity and source manifest
    json_files = sorted(glob.glob(os.path.join(S5, "stage5_*.json")))
    json_bad = []
    for f in json_files:
        try: load_json_strict(f)
        except Exception as e: json_bad.append((os.path.basename(f), str(e)))
    add("all_stage5_json_strict_valid_no_nan", len(json_bad), "0", len(json_bad), len(json_bad) == 0)
    manifest = load_json_strict(os.path.join(S5, "stage5_source_manifest.json"))
    src = manifest["source_files"]
    add("source_manifest_file_count", len(src), "20", abs(len(src) - 20), len(src) == 20)
    missing_src = [p for p in src if not os.path.isfile(os.path.join(REPO, p))]
    add("source_manifest_all_files_exist", len(missing_src), "0", len(missing_src), len(missing_src) == 0)
    bad_hash = [p for p in src if os.path.isfile(os.path.join(REPO, p)) and sha(os.path.join(REPO, p)) != src[p]]
    add("source_manifest_hashes_match_actual", len(bad_hash), "0", len(bad_hash), len(bad_hash) == 0)
    # Key historical outputs remain readable and unchanged against manifest
    hist = load_json_strict(os.path.join(S3, "stage3_model_summary.json"))
    hist_checks = {
        "analysis/biological_plateau_stage3/stage3_model_summary.json": None,
        "analysis/biological_plateau_stage3/stage3_bounds_summary.json": None,
        "analysis/biological_plateau_stage4/stage4_focal_bounds.json": None,
    }
    add("historical_stage3_model_summary_hash_tracked", src.get("analysis/biological_plateau_stage3/stage3_model_summary.json") == sha(os.path.join(S3, "stage3_model_summary.json")), True, 0,
        src.get("analysis/biological_plateau_stage3/stage3_model_summary.json") == sha(os.path.join(S3, "stage3_model_summary.json")))

    # 1 Evidence register and calibration summary
    reg = pd.read_csv(os.path.join(S5, "stage5_evidence_register.tsv"), sep="\t")
    regj = load_json_strict(os.path.join(S5, "stage5_evidence_register.json"))
    add("evidence_register_row_count", len(reg), "22", abs(len(reg) - 22), len(reg) == 22)
    add("evidence_register_json_count_matches", int(regj["evidence_count"]), str(len(reg)), abs(int(regj["evidence_count"]) - len(reg)), int(regj["evidence_count"]) == len(reg))
    add("evidence_register_ids_unique", reg.evidence_id.nunique(), str(len(reg)), abs(reg.evidence_id.nunique() - len(reg)), reg.evidence_id.nunique() == len(reg))
    required_ids = ["E01_delta_human_marker_point", "E02_delta_human_CI_sensitivity", "E03_delta_avian_cross_class",
                    "E04_U_human_marker_coverage", "E05_mu_clade_neutral", "E07_g_within_class_bias",
                    "E08_lambda_shared_sign_flip", "E09_f_copy_mixture_fraction", "E10_f_focal_fraction",
                    "E11_p_f_focal_GC", "E12_P_nonfocal_whole_genome_GC", "E13_P_representative_matched_core_GC",
                    "E14_P_all_recovered_GC", "E15a_background_suppression_all_recovered",
                    "E15b_background_suppression_representative", "E16_p_bg_background_parameter",
                    "E18_unmatched_residual_coordinate_limitation", "E20_experimental_within_class_repair_evidence"]
    missing_ids = [i for i in required_ids if i not in set(reg.evidence_id)]
    add("evidence_register_required_ids_present", len(missing_ids), "0", len(missing_ids), len(missing_ids) == 0)
    add("evidence_register_empirical_constraint_count", int(reg.empirical_constraint.sum()), "7", abs(int(reg.empirical_constraint.sum()) - 7), int(reg.empirical_constraint.sum()) == 7)
    add("evidence_register_hypothetical_range_count", int(reg.hypothetical_sensitivity_range.sum()), "3", abs(int(reg.hypothetical_sensitivity_range.sum()) - 3), int(reg.hypothetical_sensitivity_range.sum()) == 3)
    prov_missing = []
    prov_hash_bad = []
    for r in reg.itertuples(index=False):
        pf = str(r.provenance_file)
        if not os.path.isfile(os.path.join(REPO, pf)):
            prov_missing.append(r.evidence_id); continue
        if pf not in src:
            prov_hash_bad.append((r.evidence_id, "not_in_manifest")); continue
        if sha(os.path.join(REPO, pf)) != r.provenance_sha256 or src[pf] != r.provenance_sha256:
            prov_hash_bad.append((r.evidence_id, "hash"))
    add("evidence_register_provenance_files_exist", len(prov_missing), "0", len(prov_missing), len(prov_missing) == 0)
    add("evidence_register_provenance_hashes_match", len(prov_hash_bad), "0", len(prov_hash_bad), len(prov_hash_bad) == 0)
    emp_rows = reg[reg.empirical_constraint.astype(bool)]
    add("empirical_constraint_rows_independent", bool(emp_rows.independent_of_fitted_observations.astype(bool).all()), True, 0,
        bool(emp_rows.independent_of_fitted_observations.astype(bool).all()))
    add("empirical_constraint_rows_have_mapping_and_uncertainty", bool((emp_rows.parameter_mapping.str.len() > 5).all() and (emp_rows.uncertainty.str.len() > 5).all()), True, 0,
        bool((emp_rows.parameter_mapping.str.len() > 5).all() and (emp_rows.uncertainty.str.len() > 5).all()))
    add("all_evidence_rows_have_missing_evidence_or_notes", bool((reg.missing_evidence.str.len() > 5).all()), True, 0,
        bool((reg.missing_evidence.str.len() > 5).all()))
    # Trace calibrated values to source files
    pr = pd.read_csv(os.path.join(S1, "stage1_parameter_ranges.tsv"), sep="\t").set_index("parameter")
    def rrow(eid): return reg[reg.evidence_id == eid].iloc[0]
    add("E01_delta_baseline_matches_stage1", float(rrow("E01_delta_human_marker_point").median_or_baseline), str(pr.loc["delta", "baseline"]),
        abs(float(rrow("E01_delta_human_marker_point").median_or_baseline) - float(pr.loc["delta", "baseline"])),
        abs(float(rrow("E01_delta_human_marker_point").median_or_baseline) - float(pr.loc["delta", "baseline"])) < 1e-12)
    add("E01_delta_point_range", [float(rrow("E01_delta_human_marker_point").value_low), float(rrow("E01_delta_human_marker_point").value_high)], [0.176, 0.18], 0,
        abs(float(rrow("E01_delta_human_marker_point").value_low) - 0.176) < 1e-12 and abs(float(rrow("E01_delta_human_marker_point").value_high) - 0.18) < 1e-12)
    add("E02_delta_CI_range_matches_stage1", [float(rrow("E02_delta_human_CI_sensitivity").value_low), float(rrow("E02_delta_human_CI_sensitivity").value_high)],
        [float(pr.loc["delta", "low"]), float(pr.loc["delta", "high"])], 0,
        abs(float(rrow("E02_delta_human_CI_sensitivity").value_low) - float(pr.loc["delta", "low"])) < 1e-12 and
        abs(float(rrow("E02_delta_human_CI_sensitivity").value_high) - float(pr.loc["delta", "high"])) < 1e-12)
    supp = open(os.path.join(REPO, "supplement-content.typ")).read()
    supp_trace_ok = all(x in supp for x in ["67.6--68", "0.176", "7.0", "8.75"])
    add("E01_E04_supplement_marker_values_traced", supp_trace_ok, True, 0 if supp_trace_ok else 1, supp_trace_ok)
    e06 = rrow("E06_mu_GC_changing_human_context")
    e06_ok = (abs(float(e06.value_low) - 0.6 * 1.2e-8) < 1e-20 and abs(float(e06.value_high) - 0.6 * 1.45e-8) < 1e-20 and
              all(x in supp for x in ["0.6", "1.2", "1.45"]))
    add("E06_context_values_traced_to_supplement", [float(e06.value_low), float(e06.value_high)], [0.72e-8, 0.87e-8], 0 if e06_ok else 1, e06_ok)
    evmat = open(os.path.join(REPO, "analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv")).read()
    e03 = rrow("E03_delta_avian_cross_class")
    e03_ok = abs(float(e03.value_low) - 0.09) < 1e-12 and "smeds2016" in evmat and "59% transmission" in evmat and "excess0.09" in evmat
    add("E03_avian_value_traced_to_evidence_matrix", float(e03.value_low), "0.09", 0 if e03_ok else 1, e03_ok)
    add("E04_U_range_matches_stage1", [float(rrow("E04_U_human_marker_coverage").value_low), float(rrow("E04_U_human_marker_coverage").value_high)],
        [float(pr.loc["U", "low"]), float(pr.loc["U", "high"])], 0,
        abs(float(rrow("E04_U_human_marker_coverage").value_low) - float(pr.loc["U", "low"])) < 1e-15 and
        abs(float(rrow("E04_U_human_marker_coverage").value_high) - float(pr.loc["U", "high"])) < 1e-15)
    caltab = pd.read_csv(os.path.join(REPO, "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv"), sep="\t")
    cmut = caltab[caltab.parameter == "mutation_per_generation"].set_index("clade")
    add("E05_mu_matches_neutral_calibration", [float(rrow("E05_mu_clade_neutral").value_low), float(rrow("E05_mu_clade_neutral").value_high), float(rrow("E05_mu_clade_neutral").median_or_baseline)],
        [float(cmut.loc["Fish", "value"]), float(cmut.loc["Reptiles", "value"]), float(cmut.loc["Birds_and_Fish", "value"])], 0,
        abs(float(rrow("E05_mu_clade_neutral").value_low) - float(cmut.loc["Fish", "value"])) < 1e-22 and
        abs(float(rrow("E05_mu_clade_neutral").value_high) - float(cmut.loc["Reptiles", "value"])) < 1e-20 and
        abs(float(rrow("E05_mu_clade_neutral").median_or_baseline) - float(cmut.loc["Birds_and_Fish", "value"])) < 1e-22)
    add("E05_provenance_is_neutral_calibration_table", rrow("E05_mu_clade_neutral").provenance_file,
        "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv", 0,
        rrow("E05_mu_clade_neutral").provenance_file == "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv")
    add("E05_primary_DOIs_present", "10.1371/journal.pbio.3003799" in rrow("E05_mu_clade_neutral").published_source and "10.1038/s41586-023-05752-y" in rrow("E05_mu_clade_neutral").published_source, True, 0,
        "10.1371/journal.pbio.3003799" in rrow("E05_mu_clade_neutral").published_source and "10.1038/s41586-023-05752-y" in rrow("E05_mu_clade_neutral").published_source)
    add("E07_g_hypothetical_not_empirical", bool(rrow("E07_g_within_class_bias").hypothetical_sensitivity_range) and not bool(rrow("E07_g_within_class_bias").empirical_constraint), True, 0,
        bool(rrow("E07_g_within_class_bias").hypothetical_sensitivity_range) and not bool(rrow("E07_g_within_class_bias").empirical_constraint))
    add("E16_p_bg_model_parameter_not_measured_GC", bool(rrow("E16_p_bg_background_parameter").hypothetical_sensitivity_range) and not bool(rrow("E16_p_bg_background_parameter").empirical_constraint) and "NOT equal to measured nonfocal GC" in rrow("E16_p_bg_background_parameter").parameter_mapping, True, 0,
        bool(rrow("E16_p_bg_background_parameter").hypothetical_sensitivity_range) and not bool(rrow("E16_p_bg_background_parameter").empirical_constraint) and "NOT equal to measured nonfocal GC" in rrow("E16_p_bg_background_parameter").parameter_mapping)
    bsum = load_json_strict(os.path.join(S3, "stage3_bounds_summary.json"))
    sc3 = load_json_strict(os.path.join(S3, "stage3_scaled_neutral_summary.json"))
    wg = [float(x) for x in bsum["whole_genome_envelope"]]
    rep = [float(x) for x in bsum["representative_site_set_envelope"]]
    allr = [float(x) for x in bsum["matched_empirical_envelope_union"]]
    add("E12_E13_E14_GC_envelopes_match_stage3", [float(rrow("E12_P_nonfocal_whole_genome_GC").value_low), float(rrow("E12_P_nonfocal_whole_genome_GC").value_high),
        float(rrow("E13_P_representative_matched_core_GC").value_low), float(rrow("E13_P_representative_matched_core_GC").value_high),
        float(rrow("E14_P_all_recovered_GC").value_low), float(rrow("E14_P_all_recovered_GC").value_high)],
        [wg[0], wg[1], rep[0], rep[1], allr[0], allr[1]], 0,
        all(abs(a - b) < 1e-12 for a, b in zip([float(rrow("E12_P_nonfocal_whole_genome_GC").value_low), float(rrow("E12_P_nonfocal_whole_genome_GC").value_high),
            float(rrow("E13_P_representative_matched_core_GC").value_low), float(rrow("E13_P_representative_matched_core_GC").value_high),
            float(rrow("E14_P_all_recovered_GC").value_low), float(rrow("E14_P_all_recovered_GC").value_high)], [wg[0], wg[1], rep[0], rep[1], allr[0], allr[1]])))
    sa = sc3["primary_matched_empirical"]; sr = sc3["representative_matched_empirical"]
    add("E15_background_suppression_matches_stage3", [float(rrow("E15a_background_suppression_all_recovered").value_low), float(rrow("E15a_background_suppression_all_recovered").value_high),
        float(rrow("E15b_background_suppression_representative").value_low), float(rrow("E15b_background_suppression_representative").value_high)],
        [sa["suppression_range"][0], sa["suppression_range"][1], sr["suppression_range"][0], sr["suppression_range"][1]], 0,
        abs(float(rrow("E15a_background_suppression_all_recovered").value_low) - sa["suppression_range"][0]) < 1e-9 and
        abs(float(rrow("E15a_background_suppression_all_recovered").value_high) - sa["suppression_range"][1]) < 1e-8 and
        abs(float(rrow("E15b_background_suppression_representative").value_low) - sr["suppression_range"][0]) < 1e-9 and
        abs(float(rrow("E15b_background_suppression_representative").value_high) - sr["suppression_range"][1]) < 1e-8)
    agg = pd.read_csv(os.path.join(S1, "stage1_aggregate_observations.tsv"), sep="\t")
    scr = agg[agg.dataset == "screened_census_species"].iloc[0]
    add("E17_aggregate_context_matches_stage1", [float(rrow("E17_screened_aggregate_diversity_context").value_low), float(rrow("E17_screened_aggregate_diversity_context").value_high), float(rrow("E17_screened_aggregate_diversity_context").median_or_baseline)],
        [float(scr.pi_total_min), float(scr.pi_total_max), float(scr.pi_total_median)], 0,
        abs(float(rrow("E17_screened_aggregate_diversity_context").value_low) - float(scr.pi_total_min)) < 1e-12 and
        abs(float(rrow("E17_screened_aggregate_diversity_context").value_high) - float(scr.pi_total_max)) < 1e-12 and
        abs(float(rrow("E17_screened_aggregate_diversity_context").median_or_baseline) - float(scr.pi_total_median)) < 1e-12)
    s4res = load_json_strict(os.path.join(S4, "stage4_residual_bounds.json"))
    add("E18_unmatched_residual_matches_stage4", int(rrow("E18_unmatched_residual_coordinate_limitation").value_low), "7607199763", abs(int(rrow("E18_unmatched_residual_coordinate_limitation").value_low) - 7607199763), int(rrow("E18_unmatched_residual_coordinate_limitation").value_low) == 7607199763)
    add("E19_endpoint_matches_stage3", int(rrow("E19_empirical_census_endpoint").value_low), "1618744682", abs(int(rrow("E19_empirical_census_endpoint").value_low) - 1618744682), int(rrow("E19_empirical_census_endpoint").value_low) == 1618744682)
    add("E20_repair_evidence_matrix_traced", all(x in open(os.path.join(REPO, "analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv")).read() for x in ["detloff1991", "stahl2016", "smeds2016"]), True, 0,
        all(x in open(os.path.join(REPO, "analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv")).read() for x in ["detloff1991", "stahl2016", "smeds2016"]))
    cal = pd.read_csv(os.path.join(S5, "stage5_calibration_summary.tsv"), sep="\t")
    add("calibration_summary_rows", len(cal), "11", abs(len(cal) - 11), len(cal) == 11)
    add("calibration_separates_empirical_hypothetical_missing", [
        "none" in cal[cal.parameter == "g"].iloc[0].empirical_range_kind.lower(),
        cal[cal.parameter == "g"].iloc[0].hypothetical_low == 0.0 and cal[cal.parameter == "g"].iloc[0].hypothetical_high == 0.5,
        cal[cal.parameter == "f_focal"].iloc[0].evidence_status.startswith("unmeasured"),
        "model parameter" in cal[cal.parameter == "p_bg"].iloc[0].evidence_status],
        [True, True, True, True], 0,
        "none" in cal[cal.parameter == "g"].iloc[0].empirical_range_kind.lower() and cal[cal.parameter == "g"].iloc[0].hypothetical_low == 0.0 and
        cal[cal.parameter == "g"].iloc[0].hypothetical_high == 0.5 and cal[cal.parameter == "f_focal"].iloc[0].evidence_status.startswith("unmeasured") and
        "model parameter" in cal[cal.parameter == "p_bg"].iloc[0].evidence_status)

    # 2 Joint feasibility
    js = load_json_strict(os.path.join(S5, "stage5_joint_summary.json"))
    jdf = pd.read_csv(os.path.join(S5, "stage5_joint_feasibility.tsv"), sep="\t")
    regdf = pd.read_csv(os.path.join(S5, "stage5_parameter_region_summary.tsv"), sep="\t")
    add("joint_rows_608x11x2", len(jdf), "13376", abs(len(jdf) - 13376), len(jdf) == 13376)
    add("joint_grid_metadata", [js["dense_grid_points"], js["dense_grid_log10_min"], js["dense_grid_log10_max"], js["empirical_census_endpoint_in_grid"], js["empirical_census_mask_points"]],
        [4002, 8.0, 13.0, True, 969], 0,
        js["dense_grid_points"] == 4002 and abs(js["dense_grid_log10_min"] - 8.0) < 1e-12 and abs(js["dense_grid_log10_max"] - 13.0) < 1e-12 and
        js["empirical_census_endpoint_in_grid"] is True and js["empirical_census_mask_points"] == 969)
    add("joint_unique_case_pbg_envelope", int(jdf.groupby(["combo_idx", "scenario", "p_bg_label", "envelope"]).size().max()), "1", 0,
        jdf.groupby(["combo_idx", "scenario", "p_bg_label", "envelope"]).size().max() == 1)
    add("joint_n_pbg_options_envelopes", [jdf.p_bg_label.nunique(), jdf.envelope.nunique()], [11, 2], 0,
        jdf.p_bg_label.nunique() == 11 and jdf.envelope.nunique() == 2)
    # Baseline reproduction independently from joint rows
    b0 = jdf[(jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered")]
    feas_b0 = b0[b0.joint_feasible]
    min_gc = float(feas_b0.gc_required_upper_envelope.min())
    add("baseline_reproduces_Stage4_precision", min_gc, str(BENCH), abs(min_gc - BENCH), abs(min_gc - BENCH) < 1e-12)
    add("baseline_reported_precision_flag", bool(js["baseline_p_bg_0"]["reproduced_to_reported_precision"]), True, 0,
        bool(js["baseline_p_bg_0"]["reproduced_to_reported_precision"]) and round(min_gc, 10) == round(BENCH, 10))
    add("baseline_model_feasible_343", int(feas_b0.joint_feasible.sum()), "343", abs(int(feas_b0.joint_feasible.sum()) - 343), int(feas_b0.joint_feasible.sum()) == 343)
    add("baseline_stage3_classifications_unchanged", js["baseline_p_bg_0"]["stage3_status_counts"], {"supported": 343, "excluded": 168, "unresolved": 97}, 0,
        js["baseline_p_bg_0"]["stage3_status_counts"] == {"supported": 343, "excluded": 168, "unresolved": 97})
    add("baseline_empirical_census_subrange", [float(js["baseline_p_bg_0"]["empirical_census_subrange_min_required_gc"]), bool(js["baseline_p_bg_0"]["empirical_census_reproduction_matches"])],
        [0.9840995559337952, True], 0,
        abs(float(js["baseline_p_bg_0"]["empirical_census_subrange_min_required_gc"]) - 0.9840995559337952) < 1e-12 and
        bool(js["baseline_p_bg_0"]["empirical_census_reproduction_matches"]))
    add("baseline_exact_endpoint_meta", [js["baseline_p_bg_0"]["empirical_census_endpoint_nc"], js["baseline_p_bg_0"]["grid_points"], js["baseline_p_bg_0"]["empirical_mask_points"]],
        [1618744682, 4002, 969], 0,
        js["baseline_p_bg_0"]["empirical_census_endpoint_nc"] == 1618744682 and js["baseline_p_bg_0"]["grid_points"] == 4002 and js["baseline_p_bg_0"]["empirical_mask_points"] == 969)
    # classification consistency all rows
    feas = jdf.joint_feasible.astype(bool)
    add("joint_infeasible_rows_classification", int((~feas & (jdf.configuration_status != "excluded_model_requirements")).sum()), "0", int((~feas & (jdf.configuration_status != "excluded_model_requirements")).sum()), ( (~feas) & (jdf.configuration_status != "excluded_model_requirements") ).sum() == 0)
    add("joint_feasible_rows_have_witness", int((feas & jdf.f_copy_witness.isna()).sum()), "0", int((feas & jdf.f_copy_witness.isna()).sum()), (feas & jdf.f_copy_witness.isna()).sum() == 0)
    add("joint_feasible_witness_in_interval", float((jdf.loc[feas, "f_copy_witness"] - jdf.loc[feas, "f_copy_lo"]).min()), ">=0", float((jdf.loc[feas, "f_copy_witness"] - jdf.loc[feas, "f_copy_lo"]).min()),
        (jdf.loc[feas, "f_copy_witness"] >= jdf.loc[feas, "f_copy_lo"] - 1e-12).all() and (jdf.loc[feas, "f_copy_witness"] <= jdf.loc[feas, "f_copy_hi"] + 1e-12).all())
    add("joint_feasible_gap_identity", float((jdf.loc[feas, "empirical_gap_upper_minus_required"] - (jdf.loc[feas, "envelope_high"] - jdf.loc[feas, "gc_required_upper_envelope"])).abs().max()),
        "<1e-12", float((jdf.loc[feas, "empirical_gap_upper_minus_required"] - (jdf.loc[feas, "envelope_high"] - jdf.loc[feas, "gc_required_upper_envelope"])).abs().max()),
        (jdf.loc[feas, "empirical_gap_upper_minus_required"] - (jdf.loc[feas, "envelope_high"] - jdf.loc[feas, "gc_required_upper_envelope"])).abs().max() < 1e-12)
    add("joint_witness_upper_matches_required", float((jdf.loc[feas, "witness_agg_gc_upper"] - jdf.loc[feas, "gc_required_upper_envelope"]).abs().max()), "<1e-12",
        float((jdf.loc[feas, "witness_agg_gc_upper"] - jdf.loc[feas, "gc_required_upper_envelope"]).abs().max()),
        (jdf.loc[feas, "witness_agg_gc_upper"] - jdf.loc[feas, "gc_required_upper_envelope"]).abs().max() < 1e-12)
    add("joint_feasible_rows_all_gap_negative", int((jdf.loc[feas, "empirical_gap_upper_minus_required"] >= 0).sum()), "0", int((jdf.loc[feas, "empirical_gap_upper_minus_required"] >= 0).sum()), (jdf.loc[feas, "empirical_gap_upper_minus_required"] >= 0).sum() == 0)
    add("joint_no_empirical_witness", int(jdf.empirical_containment_witness_exists.astype(bool).sum()), "0", int(jdf.empirical_containment_witness_exists.astype(bool).sum()), jdf.empirical_containment_witness_exists.astype(bool).sum() == 0 and js["any_empirical_containment_witness"] is False)
    add("joint_status_counts_summary_match", {str(k): int(v) for k, v in jdf.configuration_status.value_counts().to_dict().items()}, js["status_counts_all_configurations"], 0,
        {str(k): int(v) for k, v in jdf.configuration_status.value_counts().to_dict().items()} == js["status_counts_all_configurations"])
    add("joint_status_counts_values", js["status_counts_all_configurations"], {"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 5830}, 0,
        js["status_counts_all_configurations"] == {"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 5830})
    add("joint_parameter_ranges_all_within", [bool(jdf.delta_within_human_CI_sensitivity.all()), bool(jdf.U_within_empirical_range.all()), bool(jdf.mu_within_clade_range.all())], [True, True, True], 0,
        bool(jdf.delta_within_human_CI_sensitivity.all()) and bool(jdf.U_within_empirical_range.all()) and bool(jdf.mu_within_clade_range.all()))
    calmask = jdf.parameter_region_calibrated_point.astype(bool)
    add("joint_calibrated_subset_rows_and_unique_cases", [int(calmask.sum()), int(jdf.loc[calmask, ["combo_idx", "scenario"]].drop_duplicates().shape[0])], [6798, 309], 0,
        int(calmask.sum()) == 6798 and int(jdf.loc[calmask, ["combo_idx", "scenario"]].drop_duplicates().shape[0]) == 309)
    add("joint_calibrated_subset_feasible_counts", [int(jdf.loc[calmask, "joint_feasible"].sum()),
        int(jdf.loc[calmask & (jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered"), "joint_feasible"].sum())], [3806, 173], 0,
        int(jdf.loc[calmask, "joint_feasible"].sum()) == 3806 and
        int(jdf.loc[calmask & (jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered"), "joint_feasible"].sum()) == 173)
    add("joint_raw_interval_empty_matches_infeasible", int((jdf.f_copy_raw_interval_empty.astype(bool) != (~feas)).sum()), "0",
        int((jdf.f_copy_raw_interval_empty.astype(bool) != (~feas)).sum()), (jdf.f_copy_raw_interval_empty.astype(bool) == (~feas)).all())
    raw_clip_lo = np.maximum(0.0, jdf.loc[feas, "f_copy_raw_lower_required"])
    raw_clip_hi = np.minimum(1.0, jdf.loc[feas, "f_copy_raw_upper_required"])
    raw_clip_err = float(max((raw_clip_lo - jdf.loc[feas, "f_copy_lo"]).abs().max(),
                             (raw_clip_hi - jdf.loc[feas, "f_copy_hi"]).abs().max()))
    add("joint_feasible_raw_bounds_clip_match", raw_clip_err, "<1e-12", raw_clip_err, raw_clip_err < 1e-12)
    infeas = jdf[~feas]
    cert_ok = bool(infeas.exclusion_basis.str.contains("raw_lower=").all() and int(infeas.f_copy_raw_interval_empty.astype(bool).sum()) == 5830)
    add("joint_infeasible_numeric_exclusion_certificates", int(infeas.f_copy_raw_interval_empty.astype(bool).sum()), "5830", 0 if cert_ok else 1, cert_ok)
    rgf = regdf[regdf.model_feasible_n > 0]
    example_ok = bool(rgf.example_model_witness_f_copy.notna().all() and (rgf.example_model_witness_f_copy >= 0).all() and
                      (rgf.example_model_witness_f_copy <= 1).all() and (rgf.example_model_witness_empirical_gap < 0).all())
    add("parameter_region_example_model_witnesses", len(rgf), ">=1", 0 if example_ok else 1, example_ok)
    add("joint_region_summary_rows", len(regdf), "44", abs(len(regdf) - 44), len(regdf) == 44)
    p0all = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "all_recovered")].iloc[0]
    p0rep = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "representative")].iloc[0]
    add("pbg0_gap_ranges", [float(p0all.empirical_gap_min), float(p0all.empirical_gap_max), float(p0rep.empirical_gap_min), float(p0rep.empirical_gap_max)],
        [float(jdf[(jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered")].empirical_gap_upper_minus_required.min()),
         allr[1] - BENCH, float(jdf[(jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "representative")].empirical_gap_upper_minus_required.min()),
         rep[1] - BENCH], 0,
        abs(float(p0all.empirical_gap_min) - float(jdf[(jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered")].empirical_gap_upper_minus_required.min())) < 1e-12 and
        abs(float(p0all.empirical_gap_max) - (allr[1] - BENCH)) < 1e-12 and abs(float(p0rep.empirical_gap_max) - (rep[1] - BENCH)) < 1e-12)
    add("pbg_roles_distinguished", [str(jdf[jdf.p_bg_label == "p_bg_0_audited_baseline"].p_bg_role.iloc[0]),
        str(jdf[jdf.p_bg_label == "p_bg_0.5_symmetric_neutral"].p_bg_role.iloc[0]),
        "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate" in str(jdf[jdf.p_bg_label == "measured_whole_genome_gc_mid"].p_bg_role.iloc[0])],
        ["model_parameter_baseline_audited_Stage3", "theoretical_symmetric_background_model", True], 0,
        str(jdf[jdf.p_bg_label == "p_bg_0_audited_baseline"].p_bg_role.iloc[0]) == "model_parameter_baseline_audited_Stage3" and
        str(jdf[jdf.p_bg_label == "p_bg_0.5_symmetric_neutral"].p_bg_role.iloc[0]) == "theoretical_symmetric_background_model" and
        "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate" in str(jdf[jdf.p_bg_label == "measured_whole_genome_gc_mid"].p_bg_role.iloc[0]))
    add("joint_claim_scope_model_relative", bool((jdf.claim_scope.str.contains("model-relative").all()) and "Model-relative" in js["claim_scope"] and "No biological validation" in js["claim_scope"]), True, 0,
        bool((jdf.claim_scope.str.contains("model-relative").all()) and "Model-relative" in js["claim_scope"] and "No biological validation" in js["claim_scope"]))
    add("unmatched_residual_preserved", "7,607,199,763" in js["unmatched_residual_limitation"] and "7,534,432,461" in js["unmatched_residual_limitation"] and "177" in js["unmatched_residual_limitation"], True, 0,
        "7,607,199,763" in js["unmatched_residual_limitation"] and "7,534,432,461" in js["unmatched_residual_limitation"] and "177" in js["unmatched_residual_limitation"])
    # Independent sample recomputation from Stage2/3 equations
    stat = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(S1, "stage1_parameter_grid.tsv"), sep="\t")
    grid_dedup = grid[["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    sample_specs = [
        (0, "permanent_g0.014", "p_bg_0_audited_baseline", "all_recovered"),
        (9, "permanent_g0.178", "p_bg_0_audited_baseline", "all_recovered"),
        (49, "permanent_g0.05", "p_bg_0.5_symmetric_neutral", "representative"),
        (49, "sw_g0.05_half", "measured_all_recovered_gc_high", "all_recovered"),
    ]
    max_sample_err = 0.0
    for ci, scen, pbl, env in sample_specs:
        row = jdf[(jdf.combo_idx == ci) & (jdf.scenario == scen) & (jdf.p_bg_label == pbl) & (jdf.envelope == env)].iloc[0]
        d = stat[(stat.combo_idx == ci) & (stat.scenario == scen)].sort_values("log10Nc")
        rp = grid_dedup.iloc[ci]
        gm = sm.GeneralModel(float(rp.mu), float(rp.U), float(rp.delta))
        a = mr.dense_case(d, gm, 1.0)
        pb = float(row.p_bg)
        Tb, Bb, Eb = mr.background_arrays(float(rp.mu), pb)
        mm = mr.eval_bounds(a, Tb[None, :], Bb[None, :], Eb[None, :], np.array([pb]), None, False)
        f_ok = bool(mm["joint_feasible"][0]) == bool(row.joint_feasible)
        if bool(mm["joint_feasible"][0]):
            errs = [abs(float(mm["f_lo_joint"][0]) - float(row.f_copy_lo)),
                    abs(float(mm["f_hi_joint"][0]) - float(row.f_copy_hi)),
                    abs(float(mm["gc_req_joint"][0]) - float(row.gc_required_upper_envelope))]
            max_sample_err = max(max_sample_err, *errs)
            add(f"sample_recompute_{ci}_{scen}_{pbl}_{env}_feasible", f_ok, True, 0 if f_ok else 1, f_ok)
            add(f"sample_recompute_{ci}_{scen}_{pbl}_{env}_numeric", max(errs), "<1e-9", max(errs), max(errs) < 1e-9)
        else:
            add(f"sample_recompute_{ci}_{scen}_{pbl}_{env}_feasible", f_ok, True, 0 if f_ok else 1, f_ok)
    # Endpoint check
    ep = pd.read_csv(os.path.join(S5, "stage5_baseline_endpoint_check.tsv"), sep="\t")
    eps = load_json_strict(os.path.join(S5, "stage5_baseline_endpoint_check.json"))
    add("endpoint_check_rows", len(ep), "3", abs(len(ep) - 3), len(ep) == 3)
    add("endpoint_check_membership", [bool(ep.loc[ep.grid == "truncated_4001", "contains_exact_endpoint"].iloc[0]),
        bool(ep.loc[ep.grid == "exact_endpoint_4002", "contains_exact_endpoint"].iloc[0]),
        bool(ep.loc[ep.grid == "refined_8002", "contains_exact_endpoint"].iloc[0])], [False, True, True], 0,
        eps["endpoint_grid_membership"] == [False, True, True])
    add("endpoint_check_thresholds", [float(eps["truncated_threshold"]), float(eps["exact_endpoint_threshold"]), float(eps["endpoint_minus_truncated"])],
        [0.9886247593296352, 0.9886275832707766, 2.8239411413721882e-06], 0,
        abs(float(eps["truncated_threshold"]) - 0.9886247593296352) < 1e-12 and abs(float(eps["exact_endpoint_threshold"]) - 0.9886275832707766) < 1e-12 and
        abs(float(eps["endpoint_minus_truncated"]) - 2.8239411413721882e-06) < 1e-12)
    add("endpoint_check_step_values", [int(ep.loc[ep.grid == "truncated_4001", "grid_points"].iloc[0]), int(ep.loc[ep.grid == "exact_endpoint_4002", "grid_points"].iloc[0]),
        int(ep.loc[ep.grid == "refined_8002", "grid_points"].iloc[0]), int(ep.loc[ep.grid == "truncated_4001", "mask_points"].iloc[0]),
        int(ep.loc[ep.grid == "exact_endpoint_4002", "mask_points"].iloc[0]), int(ep.loc[ep.grid == "refined_8002", "mask_points"].iloc[0])],
        [4001, 4002, 8002, 968, 969, 1936], 0,
        [int(ep.loc[ep.grid == "truncated_4001", "grid_points"].iloc[0]), int(ep.loc[ep.grid == "exact_endpoint_4002", "grid_points"].iloc[0]),
         int(ep.loc[ep.grid == "refined_8002", "grid_points"].iloc[0]), int(ep.loc[ep.grid == "truncated_4001", "mask_points"].iloc[0]),
         int(ep.loc[ep.grid == "exact_endpoint_4002", "mask_points"].iloc[0]), int(ep.loc[ep.grid == "refined_8002", "mask_points"].iloc[0])] == [4001, 4002, 8002, 968, 969, 1936])

    # 3 Focal boundary tests
    foc = pd.read_csv(os.path.join(S5, "stage5_focal_boundary_tests.tsv"), sep="\t")
    fs = load_json_strict(os.path.join(S5, "stage5_focal_boundary_tests.json"))
    f4 = load_json_strict(os.path.join(S4, "stage4_focal_bounds.json"))
    add("focal_rows", len(foc), "4", abs(len(foc) - 4), len(foc) == 4)
    add("focal_constrained_breakpoints", [float(fs["constrained_breakpoints"]["representative"]), float(fs["constrained_breakpoints"]["all_recovered"])],
        [0.11971825419517437, 0.7629866372071425], 0,
        abs(fs["constrained_breakpoints"]["representative"] - 0.11971825419517437) < 1e-12 and abs(fs["constrained_breakpoints"]["all_recovered"] - 0.7629866372071425) < 1e-12)
    add("focal_unconstrained_breakpoints", [float(fs["unconstrained_breakpoints"]["representative"]), float(fs["unconstrained_breakpoints"]["all_recovered"])],
        [0.4648340419982605, 0.855908084016573], 0,
        abs(fs["unconstrained_breakpoints"]["representative"] - 0.4648340419982605) < 1e-12 and abs(fs["unconstrained_breakpoints"]["all_recovered"] - 0.855908084016573) < 1e-12)
    add("focal_matches_stage4_breakpoints", [float(fs["constrained_breakpoints"]["representative"]), float(fs["constrained_breakpoints"]["all_recovered"]),
        float(fs["unconstrained_breakpoints"]["representative"]), float(fs["unconstrained_breakpoints"]["all_recovered"])],
        [float(f4["nonfocal_envelope_breakpoints_strict_above"]["representative"]), float(f4["nonfocal_envelope_breakpoints_strict_above"]["all_recovered"]),
         float(f4["unconstrained_nonfocal_breakpoints_strict_above"]["representative"]), float(f4["unconstrained_nonfocal_breakpoints_strict_above"]["all_recovered"])], 0,
        abs(fs["constrained_breakpoints"]["representative"] - f4["nonfocal_envelope_breakpoints_strict_above"]["representative"]) < 1e-12 and
        abs(fs["constrained_breakpoints"]["all_recovered"] - f4["nonfocal_envelope_breakpoints_strict_above"]["all_recovered"]) < 1e-12 and
        abs(fs["unconstrained_breakpoints"]["representative"] - f4["unconstrained_nonfocal_breakpoints_strict_above"]["representative"]) < 1e-12 and
        abs(fs["unconstrained_breakpoints"]["all_recovered"] - f4["unconstrained_nonfocal_breakpoints_strict_above"]["all_recovered"]) < 1e-12)
    add("focal_strict_boundary_equality", bool(fs["strict_boundary_equality_verified"]) and bool(foc.boundary_equality_holds.all()) and float(foc.absolute_boundary_error.max()) < 1e-12,
        True, float(foc.absolute_boundary_error.max()), bool(fs["strict_boundary_equality_verified"]) and bool(foc.boundary_equality_holds.all()) and float(foc.absolute_boundary_error.max()) < 1e-12)
    add("focal_strict_exclusion_at_equality_none", bool(not fs["strict_exclusion_at_equality_any"]) and bool(not foc.strict_exclusion_at_equality.any()), True, 0,
        bool(not fs["strict_exclusion_at_equality_any"]) and bool(not foc.strict_exclusion_at_equality.any()))
    c_rep = foc[(foc.envelope == "representative") & (foc.nonfocal_model == "constrained_whole_genome_envelope")].iloc[0]
    c_all = foc[(foc.envelope == "all_recovered") & (foc.nonfocal_model == "constrained_whole_genome_envelope")].iloc[0]
    u_all = foc[(foc.envelope == "all_recovered") & (foc.nonfocal_model == "unconstrained_[0,1]")].iloc[0]
    add("focal_f012_interpretations", [float(c_rep.example_upper), bool(c_rep.example_strict_exclusion), float(c_all.example_upper), bool(c_all.example_strict_exclusion), float(u_all.example_unconstrained_interval_lo), float(u_all.example_unconstrained_interval_hi), bool(u_all.example_strict_exclusion)],
        [0.9839487275, True, 1.0, False, 0.0, 1.0, False], 0,
        abs(c_rep.example_upper - 0.9839487275) < 1e-8 and bool(c_rep.example_strict_exclusion) and c_all.example_upper == 1.0 and not bool(c_all.example_strict_exclusion) and
        u_all.example_unconstrained_interval_lo == 0.0 and u_all.example_unconstrained_interval_hi == 1.0 and not bool(u_all.example_strict_exclusion))
    add("focal_no_inference_from_aggregate", bool(fs["constrained_vs_unconstrained_distinguished"]) and bool(not fs["focal_composition_inferred_from_aggregate"]) and "No focal annotation exists" in fs["note"], True, 0,
        bool(fs["constrained_vs_unconstrained_distinguished"]) and bool(not fs["focal_composition_inferred_from_aggregate"]) and "No focal annotation exists" in fs["note"])
    # Independent recomputation of focal boundaries from envelopes
    fb_rep = (rep[1] - wg[0]) / (BENCH - wg[0]); fb_all = (allr[1] - wg[0]) / (BENCH - wg[0])
    ub_rep = rep[1] / BENCH; ub_all = allr[1] / BENCH
    add("focal_independent_breakpoint_values", [fb_rep, fb_all, ub_rep, ub_all],
        [fs["constrained_breakpoints"]["representative"], fs["constrained_breakpoints"]["all_recovered"], fs["unconstrained_breakpoints"]["representative"], fs["unconstrained_breakpoints"]["all_recovered"]], 0,
        max(abs(fb_rep - fs["constrained_breakpoints"]["representative"]), abs(fb_all - fs["constrained_breakpoints"]["all_recovered"]),
            abs(ub_rep - fs["unconstrained_breakpoints"]["representative"]), abs(ub_all - fs["unconstrained_breakpoints"]["all_recovered"])) < 1e-12)

    # 4 Predictions table
    pred = pd.read_csv(os.path.join(S5, "stage5_predictions_vs_observations.tsv"), sep="\t")
    predj = load_json_strict(os.path.join(S5, "stage5_predictions_vs_observations.json"))
    add("predictions_rows", len(pred), "13", abs(len(pred) - 13), len(pred) == 13)
    add("predictions_status_counts_match", {str(k): int(v) for k, v in pred.comparison_status.value_counts().to_dict().items()}, predj["status_counts"], 0,
        {str(k): int(v) for k, v in pred.comparison_status.value_counts().to_dict().items()} == predj["status_counts"])
    p_avail = pred.observation_available.astype(bool)
    p_ind = pred.observation_independent_of_model_fit.fillna(False).astype(bool)
    add("predictions_observation_availability_summary",
        [int(p_avail.sum()), int((~p_avail).sum()), int((p_avail & p_ind).sum()),
         int((p_avail & p_ind).sum()) == predj["independent_observation_rows"]],
        [9, 4, 6, True], 0,
        int(p_avail.sum()) == 9 and int((~p_avail).sum()) == 4 and int((p_avail & p_ind).sum()) == 6 and
        predj["independent_observation_rows"] == 6 and predj["observation_unavailable_rows"] == 4)
    add("predictions_missing_measurements_populated", bool(pred.missing_measurement.str.len().gt(5).all()), True, 0, bool(pred.missing_measurement.str.len().gt(5).all()))
    p01 = pred[pred.prediction_id == "P01_copying_class_frequency_vs_observed_GC"].iloc[0]
    add("prediction_P01_pstar_range", [float(p01.predicted_low), float(p01.predicted_high)], [float(grid.pstar.min()), float(grid.pstar.max())], 0,
        abs(float(p01.predicted_low) - float(grid.pstar.min())) < 1e-12 and abs(float(p01.predicted_high) - float(grid.pstar.max())) < 1e-12)
    p02 = pred[pred.prediction_id == "P02_delta_human_marker_calibration"].iloc[0]
    p04 = pred[pred.prediction_id == "P04_U_conversion_coverage_calibration"].iloc[0]
    add("prediction_calibration_rows_not_independent", [bool(p02.observation_independent_of_model_fit), bool(p04.observation_independent_of_model_fit), p02.comparison_status, p04.comparison_status],
        [False, False, "calibration_source_not_independent_validation", "calibration_source_not_independent_validation"], 0,
        (not bool(p02.observation_independent_of_model_fit)) and (not bool(p04.observation_independent_of_model_fit)) and
        p02.comparison_status == "calibration_source_not_independent_validation" and p04.comparison_status == "calibration_source_not_independent_validation")
    p07 = pred[pred.prediction_id == "P07_focal_fraction_and_GC_partial_identification"].iloc[0]
    add("prediction_P07_status_and_breakpoints", [p07.comparison_status, float(p07.predicted_low), float(p07.predicted_high)],
        ["nonidentifiable_missing_data", 0.11971825419517437, 0.855908084016573], 0,
        p07.comparison_status == "nonidentifiable_missing_data" and abs(float(p07.predicted_low) - 0.11971825419517437) < 1e-12 and abs(float(p07.predicted_high) - 0.855908084016573) < 1e-12)
    p08 = pred[pred.prediction_id == "P08_background_suppression_vs_missing_measurement"].iloc[0]
    add("prediction_P08_suppression_values", [float(p08.predicted_low), float(p08.predicted_high), p08.comparison_status],
        [sa["suppression_range"][0], sa["suppression_range"][1], "not_testable_missing_independent_data"], 0,
        abs(float(p08.predicted_low) - sa["suppression_range"][0]) < 1e-9 and abs(float(p08.predicted_high) - sa["suppression_range"][1]) < 1e-8 and p08.comparison_status == "not_testable_missing_independent_data")
    p09a = pred[pred.prediction_id == "P09a_joint_feasibility_baseline_all_recovered"].iloc[0]
    p09b = pred[pred.prediction_id == "P09b_joint_feasibility_baseline_representative"].iloc[0]
    add("prediction_P09a_P09b_status_and_gaps", [p09a.comparison_status, p09b.comparison_status, float(p09a.observed_high), float(p09b.observed_high)],
        ["model_relative_exclusion_not_biological_validation", "model_relative_exclusion_not_biological_validation", allr[1], rep[1]], 0,
        p09a.comparison_status == "model_relative_exclusion_not_biological_validation" and p09b.comparison_status == "model_relative_exclusion_not_biological_validation" and
        abs(float(p09a.observed_high) - allr[1]) < 1e-12 and abs(float(p09b.observed_high) - rep[1]) < 1e-12)
    p10 = pred[pred.prediction_id == "P10_p_bg_alternatives_joint_sweep"].iloc[0]
    add("prediction_P10_no_witness", [p10.comparison_status, "witnesses 0" in str(p10.predicted_value_text), "model-feasible rows 7546" in str(p10.predicted_value_text)],
        ["model_relative_exclusion_no_empirical_joint_witness", True, True], 0,
        p10.comparison_status == "model_relative_exclusion_no_empirical_joint_witness" and "witnesses 0" in str(p10.predicted_value_text) and "model-feasible rows 7546" in str(p10.predicted_value_text))
    p11 = pred[pred.prediction_id == "P11_empirical_diversity_context"].iloc[0]
    add("prediction_P11_context_not_validation", [p11.comparison_status, "192/192" in str(p11.observed_value_text), "33/33" in str(p11.observed_value_text)],
        ["compatible_context_not_model_validation", True, True], 0,
        p11.comparison_status == "compatible_context_not_model_validation" and "192/192" in str(p11.observed_value_text) and "33/33" in str(p11.observed_value_text))
    p12 = pred[pred.prediction_id == "P12_strict_focal_boundary_equality"].iloc[0]
    add("prediction_P12_analytic_only", [p12.comparison_status, "strict exclusion at equality=False" in str(p12.predicted_value_text)],
        ["analytic_identity_verified_no_biological_observation", True], 0,
        p12.comparison_status == "analytic_identity_verified_no_biological_observation" and "strict exclusion at equality=False" in str(p12.predicted_value_text))

    # 5 Discovery note presence/terms (report checked by make_evidence after render)
    disc = os.path.join(REPO, ".pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md")
    dtxt = open(disc).read() if os.path.isfile(disc) else ""
    add("discovery_note_headings", os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]), True, 0,
        os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]))
    add("discovery_note_key_findings", all(x in dtxt for x in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "p_bg", "no empirical joint witness"]), True, 0,
        all(x in dtxt for x in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "p_bg", "no empirical joint witness"]))
    add("discovery_note_no_biological_validation_claim", "not a biological validation" in dtxt.lower() or "no biological validation" in dtxt.lower(), True, 0,
        "not a biological validation" in dtxt.lower() or "no biological validation" in dtxt.lower())

    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(S5, "stage5_validation.tsv"), sep="\t", index=False)
    out = dict(all_validations_passed=True, n_checks=int(len(vdf)),
               evidence_rows=int(len(reg)), empirical_constraint_rows=int(reg.empirical_constraint.sum()),
               hypothetical_sensitivity_rows=int(reg.hypothetical_sensitivity_range.sum()),
               joint_rows=int(len(jdf)), baseline_min_required_gc=min_gc,
               baseline_reproduced_to_reported_precision=bool(js["baseline_p_bg_0"]["reproduced_to_reported_precision"]),
               model_feasible_rows=int(jdf.joint_feasible.sum()),
               empirical_containment_witnesses=int(jdf.empirical_containment_witness_exists.sum()),
               focal_strict_boundary_equality=bool(fs["strict_boundary_equality_verified"]),
               prediction_rows=int(len(pred)))
    with open(os.path.join(S5, "stage5_validation.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
