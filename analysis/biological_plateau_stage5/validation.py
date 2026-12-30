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
    add("source_manifest_file_count", len(src), "23", abs(len(src) - 23), len(src) == 23)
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
    add("evidence_register_row_count", len(reg), "28", abs(len(reg) - 28), len(reg) == 28)
    add("evidence_register_json_count_matches", int(regj["evidence_count"]), str(len(reg)), abs(int(regj["evidence_count"]) - len(reg)), int(regj["evidence_count"]) == len(reg))
    add("evidence_register_ids_unique", reg.evidence_id.nunique(), str(len(reg)), abs(reg.evidence_id.nunique() - len(reg)), reg.evidence_id.nunique() == len(reg))
    required_ids = ["E01_delta_human_marker_point", "E02_delta_human_CI_sensitivity", "E03_delta_avian_cross_class",
                    "E04_U_human_marker_coverage", "E05_mu_clade_neutral", "E07_g_within_class_bias",
                    "E08_lambda_shared_sign_flip", "E09_f_copy_mixture_fraction", "E10_f_focal_fraction",
                    "E11_p_f_focal_GC", "E12_P_nonfocal_whole_genome_GC", "E13_P_representative_matched_core_GC",
                    "E14_P_all_recovered_GC", "E15a_background_suppression_all_recovered",
                    "E15b_background_suppression_representative", "E16_p_bg_background_parameter",
                    "E18_unmatched_residual_coordinate_limitation", "E20_experimental_within_class_repair_evidence",
                    "E23_U_copying_component_unidentified", "E24_williams2015_pedigree_conversion_rate",
                    "E25_icelandic_de_novo_mutation_spectrum", "E26_palamara2015_ibd_tmrca_conversion_rate"]
    missing_ids = [i for i in required_ids if i not in set(reg.evidence_id)]
    add("evidence_register_required_ids_present", len(missing_ids), "0", len(missing_ids), len(missing_ids) == 0)
    add("evidence_register_empirical_constraint_count", int(reg.empirical_constraint.sum()), "10", abs(int(reg.empirical_constraint.sum()) - 10), int(reg.empirical_constraint.sum()) == 10)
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
    manu_txt = open(os.path.join(REPO, "manuscript-content.typ")).read()
    e06_assumed_ok = ("assumed_context_sensitivity_not_empirical" in str(e06.evidence_class) and
                      "assumed" in str(e06.range_kind).lower() and bool(e06.empirical_constraint) is False and
                      "manuscript-content.typ line 915" in str(e06.parameter_mapping) and
                      "We assume a GC-to-AT mutation rate" in manu_txt and
                      "manuscript-content.typ" in src)
    add("E06_assumed_non_empirical_not_primary_citation", [str(e06.evidence_class), bool(e06.empirical_constraint),
        "manuscript-content.typ line 915" in str(e06.parameter_mapping), "We assume a GC-to-AT mutation rate" in manu_txt,
        "manuscript-content.typ" in src], ["assumed_context_sensitivity_not_empirical", False, True, True, True], 0, e06_assumed_ok)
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
    e17 = rrow("E17_screened_aggregate_diversity_context")
    add("E17_not_independent_of_benchmark", bool(e17.independent_of_fitted_observations) is False and "not independent" in str(e17.notes).lower() and "benchmark" in str(e17.notes).lower(), True, 0,
        bool(e17.independent_of_fitted_observations) is False and "not independent" in str(e17.notes).lower() and "benchmark" in str(e17.notes).lower())
    e19 = rrow("E19_empirical_census_endpoint")
    add("E19_scope_frozen_GC_subset_and_exceedances", "frozen GC matched subset" in str(e19.measurement_scope) and "7 screened species exceed" in str(e19.measurement_scope) and "8.83e+12" in str(e19.measurement_scope), True, 0,
        "frozen GC matched subset" in str(e19.measurement_scope) and "7 screened species exceed" in str(e19.measurement_scope) and "8.83e+12" in str(e19.measurement_scope))
    add("E15_suppression_uncalibrated_alternatives_noted", all("uncalibrated" in str(rrow(e).notes).lower() for e in ["E15a_background_suppression_all_recovered", "E15b_background_suppression_representative"]), True, 0,
        all("uncalibrated" in str(rrow(e).notes).lower() for e in ["E15a_background_suppression_all_recovered", "E15b_background_suppression_representative"]))
    e21 = rrow("E21_schweiger2026_sperm_converted_SNP_GC_bias")
    e22 = rrow("E22_palsson2025_icelandic_pedigree_cotransmission")
    add("E21_schweiger_values_and_scope", abs(float(e21.value_low) - 0.084) < 1e-12 and abs(float(e21.value_high) - 0.130) < 1e-12 and abs(float(e21.median_or_baseline) - 0.107) < 1e-12 and
        "1,815 converted SNPs" in str(e21.measurement_scope) and "60.7%" in str(e21.measurement_scope) and "marker-level" in str(e21.parameter_mapping), True, 0,
        abs(float(e21.value_low) - 0.084) < 1e-12 and abs(float(e21.value_high) - 0.130) < 1e-12 and abs(float(e21.median_or_baseline) - 0.107) < 1e-12 and
        "1,815 converted SNPs" in str(e21.measurement_scope) and "60.7%" in str(e21.measurement_scope) and "marker-level" in str(e21.parameter_mapping))
    add("E21_schweiger_supplement_traced", all(x in open(os.path.join(REPO, "supplement-content.typ")).read() for x in ["Schweiger et al. (2026)", "1,815", "60.7%", "58.4--63.0"]), True, 0,
        all(x in open(os.path.join(REPO, "supplement-content.typ")).read() for x in ["Schweiger et al. (2026)", "1,815", "60.7%", "58.4--63.0"]))
    add("E22_icelandic_values_and_scope", abs(float(e22.value_low) - 0.578) < 1e-12 and abs(float(e22.value_high) - 0.668) < 1e-12 and abs(float(e22.median_or_baseline) - 286.0/459.0) < 1e-12 and
        "286/459" in str(e22.measurement_scope) and "62.3%" in str(e22.measurement_scope) and "conditional" in str(e22.parameter_mapping).lower(), True, 0,
        abs(float(e22.value_low) - 0.578) < 1e-12 and abs(float(e22.value_high) - 0.668) < 1e-12 and abs(float(e22.median_or_baseline) - 286.0/459.0) < 1e-12 and
        "286/459" in str(e22.measurement_scope) and "62.3%" in str(e22.measurement_scope) and "conditional" in str(e22.parameter_mapping).lower())
    add("E22_icelandic_supplement_traced", all(x in open(os.path.join(REPO, "supplement-content.typ")).read() for x in ["286 events (62.3%", "57.8--66.8%", "459 events"]), True, 0,
        all(x in open(os.path.join(REPO, "supplement-content.typ")).read() for x in ["286 events (62.3%", "57.8--66.8%", "459 events"]))
    cal = pd.read_csv(os.path.join(S5, "stage5_calibration_summary.tsv"), sep="\t")
    add("calibration_summary_rows", len(cal), "11", abs(len(cal) - 11), len(cal) == 11)
    add("calibration_delta_records_E21_E22", "E21" in str(cal[cal.parameter == "delta"].iloc[0].evidence_ids) and "E22" in str(cal[cal.parameter == "delta"].iloc[0].evidence_ids), True, 0,
        "E21" in str(cal[cal.parameter == "delta"].iloc[0].evidence_ids) and "E22" in str(cal[cal.parameter == "delta"].iloc[0].evidence_ids))
    e04 = rrow("E04_U_human_marker_coverage"); e23 = rrow("E23_U_copying_component_unidentified")
    add("E04_aggregate_coverage_scope", e04.quantity == "U_aggregate_marker_coverage" and "aggregate" in str(e04.parameter_mapping).lower() and "not a direct constraint" in str(e04.parameter_mapping).lower() and "f_copy" in str(e04.parameter_mapping), True, 0,
        e04.quantity == "U_aggregate_marker_coverage" and "aggregate" in str(e04.parameter_mapping).lower() and "not a direct constraint" in str(e04.parameter_mapping).lower() and "f_copy" in str(e04.parameter_mapping))
    add("E23_component_coverage_unidentified", "U_aggregate = f_copy*U_component" in str(e23.parameter_mapping) and "unidentified" in str(e23.notes).lower() and bool(e23.empirical_constraint) is False, True, 0,
        "U_aggregate = f_copy*U_component" in str(e23.parameter_mapping) and "unidentified" in str(e23.notes).lower() and bool(e23.empirical_constraint) is False)
    add("calibration_U_component_unidentified", "aggregate" in str(cal[cal.parameter == "U"].iloc[0].empirical_range_kind).lower() and "E23" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids), True, 0,
        "aggregate" in str(cal[cal.parameter == "U"].iloc[0].empirical_range_kind).lower() and "E23" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids))
    e24 = rrow("E24_williams2015_pedigree_conversion_rate")
    e25 = rrow("E25_icelandic_de_novo_mutation_spectrum")
    add("E24_williams_values_provenance_denominator", [float(e24.value_low), float(e24.value_high), e24.provenance_file, bool(e24.empirical_constraint),
        "5.9e-6" in str(e24.notes) and "3,188" in str(e24.notes) and "2,912" in str(e24.notes) and "3,188" in str(e24.notes) and
        "denominator" in str(e24.parameter_mapping).lower() and "per meiosis" in str(e24.unit).lower()],
        [5.9e-6, 5.9e-6, "main.md", True, True], 0,
        abs(float(e24.value_low) - 5.9e-6) < 1e-18 and abs(float(e24.value_high) - 5.9e-6) < 1e-18 and
        e24.provenance_file == "main.md" and bool(e24.empirical_constraint) is True and
        "5.9e-6" in str(e24.notes) and "3,188" in str(e24.notes) and "2,912" in str(e24.notes) and
        "denominator" in str(e24.parameter_mapping).lower() and "per meiosis" in str(e24.unit).lower())
    add("E24_main_provenance_traced", all(x in open(os.path.join(REPO, "main.md")).read() for x in ["5.9", "Williams et al. (2015)"]), True, 0,
        all(x in open(os.path.join(REPO, "main.md")).read() for x in ["5.9", "Williams et al. (2015)"]))
    add("E25_mutation_spectrum_values_provenance", [float(e25.value_low), float(e25.value_high), e25.provenance_file, bool(e25.empirical_constraint),
        "84.24%" in str(e25.notes) and "80.69%" in str(e25.notes) and "66.67%" in str(e25.notes)],
        [0.8069, 0.8424, "analysis/passenger/passenger_check.py", True, True], 0,
        abs(float(e25.value_low) - 0.8069) < 1e-12 and abs(float(e25.value_high) - 0.8424) < 1e-12 and
        e25.provenance_file == "analysis/passenger/passenger_check.py" and bool(e25.empirical_constraint) is True and
        "84.24%" in str(e25.notes) and "80.69%" in str(e25.notes) and "66.67%" in str(e25.notes))
    add("E25_supplement_spectrum_traced", all(x in open(os.path.join(REPO, "supplement-content.typ")).read() for x in ["520,763", "84.24%", "407,157", "80.69%"]), True, 0,
        all(x in open(os.path.join(REPO, "supplement-content.typ")).read() for x in ["520,763", "84.24%", "407,157", "80.69%"]))
    e26 = rrow("E26_palamara2015_ibd_tmrca_conversion_rate")
    add("E25_provenance_passenger_script_and_pinned_release", "DNMs/dnms.tsv" in str(e25.provenance_locator) and "eb30d911" in str(e25.published_source) and "passenger_check.py" in str(e25.published_source) and "Pálsson" in str(e25.published_source) and "supplement-content.typ lines 480-522" in str(e25.published_source), True, 0,
        "DNMs/dnms.tsv" in str(e25.provenance_locator) and "eb30d911" in str(e25.published_source) and "passenger_check.py" in str(e25.published_source) and "Pálsson" in str(e25.published_source) and "supplement-content.typ lines 480-522" in str(e25.published_source))
    add("E25_passenger_check_contains_calculation", all(x in open(os.path.join(REPO, "analysis/passenger/passenger_check.py")).read() for x in ["DNMs/dnms.tsv", "mut_class!=\"CpG>TpG\"", "w.ws.mean()"]), True, 0,
        all(x in open(os.path.join(REPO, "analysis/passenger/passenger_check.py")).read() for x in ["DNMs/dnms.tsv", "mut_class!=\"CpG>TpG\"", "w.ws.mean()"]))
    add("E26_palamara_values_independence_applicability", [float(e26.value_low), float(e26.value_high), e26.provenance_file, bool(e26.empirical_constraint),
        "independent of Stage 1-4" in str(e26.parameter_mapping), "NOT independent" in str(e26.parameter_mapping), "comparable-denominator" in str(e26.parameter_mapping), "tMRCA" in str(e26.measurement_scope)],
        [6.0e-6, 6.0e-6, "main.md", True, True, True, True, True], 0,
        abs(float(e26.value_low) - 6.0e-6) < 1e-18 and abs(float(e26.value_high) - 6.0e-6) < 1e-18 and e26.provenance_file == "main.md" and bool(e26.empirical_constraint) is True and
        "independent of Stage 1-4" in str(e26.parameter_mapping) and "NOT independent" in str(e26.parameter_mapping) and "comparable-denominator" in str(e26.parameter_mapping) and "tMRCA" in str(e26.measurement_scope))
    add("E26_main_provenance_traced", all(x in open(os.path.join(REPO, "main.md")).read() for x in ["Palamara et al. (2015)", "~6", "tMRCA regression"]), True, 0,
        all(x in open(os.path.join(REPO, "main.md")).read() for x in ["Palamara et al. (2015)", "~6", "tMRCA regression"]))
    add("calibration_U_E24_E26_and_mu_E25", "E24" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids) and "E26" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids) and "E25" in str(cal[cal.parameter == "mu"].iloc[0].evidence_ids), True, 0,
        "E24" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids) and "E26" in str(cal[cal.parameter == "U"].iloc[0].evidence_ids) and "E25" in str(cal[cal.parameter == "mu"].iloc[0].evidence_ids))
    add("calibration_separates_empirical_hypothetical_missing", [
        "none" in cal[cal.parameter == "g"].iloc[0].empirical_range_kind.lower(),
        cal[cal.parameter == "g"].iloc[0].hypothetical_low == 0.0 and cal[cal.parameter == "g"].iloc[0].hypothetical_high == 0.5,
        cal[cal.parameter == "f_focal"].iloc[0].evidence_status.startswith("unmeasured"),
        "model parameter" in cal[cal.parameter == "p_bg"].iloc[0].evidence_status],
        [True, True, True, True], 0,
        "none" in cal[cal.parameter == "g"].iloc[0].empirical_range_kind.lower() and cal[cal.parameter == "g"].iloc[0].hypothetical_low == 0.0 and
        cal[cal.parameter == "g"].iloc[0].hypothetical_high == 0.5 and cal[cal.parameter == "f_focal"].iloc[0].evidence_status.startswith("unmeasured") and
        "model parameter" in cal[cal.parameter == "p_bg"].iloc[0].evidence_status)

    # 2 Joint feasibility (ordinary vs suppressed backgrounds; uncertainty-aware classification)
    js = load_json_strict(os.path.join(S5, "stage5_joint_summary.json"))
    jdf = pd.read_csv(os.path.join(S5, "stage5_joint_feasibility.tsv"), sep="\t")
    regdf = pd.read_csv(os.path.join(S5, "stage5_parameter_region_summary.tsv"), sep="\t")
    add("joint_rows_608x11x2x4", len(jdf), "53504", abs(len(jdf) - 53504), len(jdf) == 53504)
    add("joint_grid_metadata", [js["dense_grid_points"], js["dense_grid_log10_min"], js["dense_grid_log10_max"], js["empirical_census_endpoint_in_grid"], js["empirical_census_mask_points"]],
        [4002, 8.0, 13.0, True, 969], 0,
        js["dense_grid_points"] == 4002 and abs(js["dense_grid_log10_min"] - 8.0) < 1e-12 and abs(js["dense_grid_log10_max"] - 13.0) < 1e-12 and
        js["empirical_census_endpoint_in_grid"] is True and js["empirical_census_mask_points"] == 969)
    add("joint_unique_key_full", int(jdf.groupby(["combo_idx", "scenario", "background_suppression_label", "p_bg_label", "envelope"]).size().max()), "1", 0,
        jdf.groupby(["combo_idx", "scenario", "background_suppression_label", "p_bg_label", "envelope"]).size().max() == 1)
    add("joint_n_dimensions", [jdf.p_bg_label.nunique(), jdf.envelope.nunique(), jdf.background_suppression_scale.nunique()], [11, 2, 4], 0,
        jdf.p_bg_label.nunique() == 11 and jdf.envelope.nunique() == 2 and jdf.background_suppression_scale.nunique() == 4)
    ordinary = jdf[jdf.background_suppression_scale == 1.0]
    suppressed = jdf[jdf.background_suppression_scale < 1.0]
    b0 = ordinary[(ordinary.p_bg_label == "p_bg_0_audited_baseline") & (ordinary.envelope == "all_recovered")]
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
    feas = jdf.joint_feasible.astype(bool)
    expected_infeas = np.where(jdf.loc[~feas, "nominal_joint_feasible"].astype(bool),
                               "unresolved_nominal_witness_conservative_uncertainty",
                               np.where(jdf.loc[~feas, "optimistic_joint_feasible"].astype(bool),
                                        "unresolved_optimistic_uncertainty_conservative_exclusion",
                                        jdf.loc[~feas, "stage2_primary_status"].map({"excluded": "excluded_model_requirements",
                                                       "unresolved": "unresolved_uncertainty_not_certified",
                                                       "supported": "not_certified_feasible_conservative_envelopes"})))
    bad_infeas = int((jdf.loc[~feas, "configuration_status"].to_numpy() != expected_infeas).sum())
    add("joint_infeasible_classification_matches_uncertainty_tests", bad_infeas, "0", bad_infeas, bad_infeas == 0)
    exp_feas = np.where(jdf.loc[feas, "empirical_containment_witness_exists"].astype(bool),
                        "feasible_joint_witness_and_empirical_overlap",
                        np.where(jdf.loc[feas, "nominal_joint_feasible"].astype(bool),
                                 "unresolved_nominal_witness_conservative_uncertainty",
                                 np.where(jdf.loc[feas, "optimistic_joint_feasible"].astype(bool),
                                          "unresolved_optimistic_uncertainty_conservative_exclusion",
                                          np.where(jdf.loc[feas, "empirical_gap_upper_minus_required"] < 0,
                                                   "excluded_empirical_gc_upper_gap_negative",
                                                   "excluded_no_empirical_composition_witness"))))
    bad_feas = int((jdf.loc[feas, "configuration_status"].to_numpy() != exp_feas).sum())
    add("joint_feasible_classification_matches_gap_and_witness", bad_feas, "0", bad_feas, bad_feas == 0)
    unres = (jdf.stage2_primary_status == "unresolved")
    add("unresolved_cases_not_labeled_excluded", [int((~feas & unres & (jdf.configuration_status == "excluded_model_requirements")).sum()),
        int(jdf.loc[unres, ["combo_idx", "scenario"]].drop_duplicates().shape[0]), int((ordinary.stage2_primary_status == "unresolved").sum())],
        [0, 97, 2134], 0,
        int((~feas & unres & (jdf.configuration_status == "excluded_model_requirements")).sum()) == 0 and
        int(jdf.loc[unres, ["combo_idx", "scenario"]].drop_duplicates().shape[0]) == 97 and
        int((ordinary.stage2_primary_status == "unresolved").sum()) == 2134)
    add("ordinary_status_counts", js["ordinary_unscaled_neutral"]["status_counts"],
        {"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 3696, "unresolved_uncertainty_not_certified": 2134}, 0,
        js["ordinary_unscaled_neutral"]["status_counts"] == {"excluded_empirical_gc_upper_gap_negative": 7546,
            "excluded_model_requirements": 3696, "unresolved_uncertainty_not_certified": 2134})
    add("ordinary_model_feasible_and_witnesses", [int(ordinary.joint_feasible.sum()), int(ordinary.empirical_containment_witness_exists.sum()),
        bool(js["ordinary_unscaled_neutral"]["any_empirical_containment_witness"])], [7546, 0, False], 0,
        int(ordinary.joint_feasible.sum()) == 7546 and int(ordinary.empirical_containment_witness_exists.sum()) == 0 and
        js["ordinary_unscaled_neutral"]["any_empirical_containment_witness"] is False)
    add("suppressed_model_feasible_and_witnesses", [int(suppressed.joint_feasible.sum()), int(suppressed.empirical_containment_witness_exists.sum()),
        bool(js["suppressed_background_alternatives"]["any_empirical_containment_witness"])], [29878, 10344, True], 0,
        int(suppressed.joint_feasible.sum()) == 29878 and int(suppressed.empirical_containment_witness_exists.sum()) == 10344 and
        js["suppressed_background_alternatives"]["any_empirical_containment_witness"] is True)
    add("total_witnesses_and_status_summary", [int(jdf.empirical_containment_witness_exists.sum()), js["status_counts_all_configurations"]],
        [10344, {"excluded_empirical_gc_upper_gap_negative": 27011, "excluded_model_requirements": 11768,
                 "excluded_no_empirical_composition_witness": 35, "feasible_joint_witness_and_empirical_overlap": 10344,
                 "unresolved_nominal_witness_conservative_uncertainty": 18,
                 "unresolved_optimistic_uncertainty_conservative_exclusion": 16,
                 "unresolved_uncertainty_not_certified": 4312}], 0,
        int(jdf.empirical_containment_witness_exists.sum()) == 10344 and
        js["status_counts_all_configurations"] == {"excluded_empirical_gc_upper_gap_negative": 27011, "excluded_model_requirements": 11768,
            "excluded_no_empirical_composition_witness": 35, "feasible_joint_witness_and_empirical_overlap": 10344,
            "unresolved_nominal_witness_conservative_uncertainty": 18,
            "unresolved_optimistic_uncertainty_conservative_exclusion": 16,
            "unresolved_uncertainty_not_certified": 4312})
    byscale = {r["label"]: r for r in js["suppressed_background_alternatives"]["by_scale"]}
    add("suppression_scale_witness_counts", [int(byscale["ordinary_neutral_unscaled"]["empirical_witnesses_n"]),
        int(byscale["scaled_neutral_s0.1_uncalibrated"]["empirical_witnesses_n"]),
        int(byscale["scaled_neutral_s0.01_uncalibrated"]["empirical_witnesses_n"]),
        int(byscale["scaled_neutral_s0.001_uncalibrated"]["empirical_witnesses_n"])], [0, 0, 3878, 6466], 0,
        [int(byscale["ordinary_neutral_unscaled"]["empirical_witnesses_n"]), int(byscale["scaled_neutral_s0.1_uncalibrated"]["empirical_witnesses_n"]),
         int(byscale["scaled_neutral_s0.01_uncalibrated"]["empirical_witnesses_n"]), int(byscale["scaled_neutral_s0.001_uncalibrated"]["empirical_witnesses_n"])] == [0, 0, 3878, 6466])
    add("background_suppression_assessment_qualified", "ordinary" in js["background_suppression_assessment"].lower() and "suppressed" in js["background_suppression_assessment"].lower() and
        "uncalibrated" in js["suppressed_background_alternatives"]["assessment"].lower() and "not" in js["suppressed_background_alternatives"]["assessment"].lower(), True, 0,
        "ordinary" in js["background_suppression_assessment"].lower() and "suppressed" in js["background_suppression_assessment"].lower() and
        "uncalibrated" in js["suppressed_background_alternatives"]["assessment"].lower() and "not" in js["suppressed_background_alternatives"]["assessment"].lower())
    nomw = jdf[jdf.configuration_status == "unresolved_nominal_witness_conservative_uncertainty"]
    add("nominal_witness_uncertainty_count_and_distribution", [len(nomw), int((nomw.envelope == "all_recovered").sum()), int((nomw.envelope == "representative").sum()),
        int((nomw.background_suppression_scale == 0.01).sum()), int((nomw.background_suppression_scale == 0.001).sum())],
        [18, 13, 5, 11, 7], 0,
        len(nomw) == 18 and int((nomw.envelope == "all_recovered").sum()) == 13 and int((nomw.envelope == "representative").sum()) == 5 and
        int((nomw.background_suppression_scale == 0.01).sum()) == 11 and int((nomw.background_suppression_scale == 0.001).sum()) == 7)
    add("nominal_witness_not_excluded_empirical", int((jdf.nominal_joint_feasible.astype(bool) & (jdf.configuration_status == "excluded_empirical_gc_upper_gap_negative")).sum()), "0",
        int((jdf.nominal_joint_feasible.astype(bool) & (jdf.configuration_status == "excluded_empirical_gc_upper_gap_negative")).sum()),
        (jdf.nominal_joint_feasible.astype(bool) & (jdf.configuration_status == "excluded_empirical_gc_upper_gap_negative")).sum() == 0)
    ne = js["nominal_witness_conservative_uncertainty"]["example_combo31"]
    add("nominal_witness_example_combo31_values", [ne["nominal_max_T"], ne["nominal_max_abs_beta"], ne["conservative_beta_upper_bound"],
        ne["nominal_p_agg_min"], ne["nominal_p_agg_max"], ne["satisfies_nominal_T_beta"], ne["conservative_beta_exceeds_cap"]],
        [0.001973244351251139, 0.09993515654925184, 0.10017595308003009, 0.457976458820891, 0.4579772989594331, True, True], 0,
        abs(ne["nominal_max_T"] - 0.001973244351251139) < 1e-12 and abs(ne["nominal_max_abs_beta"] - 0.09993515654925184) < 1e-12 and
        abs(ne["conservative_beta_upper_bound"] - 0.10017595308003009) < 1e-12 and ne["satisfies_nominal_T_beta"] is True and ne["conservative_beta_exceeds_cap"] is True)
    exrow = jdf[(jdf.combo_idx == 31) & (jdf.scenario == "permanent_g0.014") & (jdf.p_bg_label == "measured_whole_genome_gc_low") &
                (jdf.background_suppression_scale == 0.001) & (jdf.envelope == "representative")].iloc[0]
    add("nominal_witness_example_combo31_row", [exrow.configuration_status, bool(exrow.nominal_joint_feasible), float(exrow.nominal_max_T) <= 0.01643, float(exrow.nominal_max_abs_beta) <= 0.1],
        ["unresolved_nominal_witness_conservative_uncertainty", True, True, True], 0,
        exrow.configuration_status == "unresolved_nominal_witness_conservative_uncertainty" and bool(exrow.nominal_joint_feasible) and
        float(exrow.nominal_max_T) <= 0.01643 and float(exrow.nominal_max_abs_beta) <= 0.1)
    optw = jdf[jdf.configuration_status == "unresolved_optimistic_uncertainty_conservative_exclusion"]
    optdf = pd.read_csv(os.path.join(S5, "stage5_optimistic_witnesses.tsv"), sep="\t")
    opt_full = optw.optimistic_full_envelope_feasible.fillna(False).astype(bool)
    opt_perm = optw.optimistic_permissive_boundary_feasible.fillna(False).astype(bool)
    add("optimistic_witness_rows_count_and_distribution", [len(optw), len(optdf), int(opt_full.sum()), int(opt_perm.sum()),
        int((opt_full & ~opt_perm).sum()), int((opt_perm & ~opt_full).sum()),
        int((optw.envelope == "representative").sum()), int((optw.envelope == "all_recovered").sum()),
        int((optw.background_suppression_scale == 0.001).sum()), int((optw.background_suppression_scale == 0.01).sum())],
        [16, 16, 11, 13, 3, 5, 9, 7, 9, 7], 0,
        len(optw) == 16 and len(optdf) == 16 and int(opt_full.sum()) == 11 and int(opt_perm.sum()) == 13 and
        int((opt_full & ~opt_perm).sum()) == 3 and int((opt_perm & ~opt_full).sum()) == 5 and
        int((optw.envelope == "representative").sum()) == 9 and int((optw.envelope == "all_recovered").sum()) == 7 and
        int((optw.background_suppression_scale == 0.001).sum()) == 9 and int((optw.background_suppression_scale == 0.01).sum()) == 7)
    add("optimistic_no_excluded_false_exclusions", [
        int((jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_joint_feasible.fillna(False).astype(bool)).sum()),
        int((jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_full_envelope_feasible.fillna(False).astype(bool)).sum()),
        int((jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_permissive_boundary_feasible.fillna(False).astype(bool)).sum())], [0, 0, 0], 0,
        (jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_joint_feasible.fillna(False).astype(bool)).sum() == 0 and
        (jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_full_envelope_feasible.fillna(False).astype(bool)).sum() == 0 and
        (jdf.configuration_status.str.startswith("excluded") & jdf.optimistic_permissive_boundary_feasible.fillna(False).astype(bool)).sum() == 0)
    add("optimistic_all_feasible_rows_classified_unresolved", int((jdf.optimistic_joint_feasible.fillna(False).astype(bool) & (jdf.configuration_status != "unresolved_optimistic_uncertainty_conservative_exclusion")).sum()), "0",
        int((jdf.optimistic_joint_feasible.fillna(False).astype(bool) & (jdf.configuration_status != "unresolved_optimistic_uncertainty_conservative_exclusion")).sum()),
        (jdf.optimistic_joint_feasible.fillna(False).astype(bool) & (jdf.configuration_status != "unresolved_optimistic_uncertainty_conservative_exclusion")).sum() == 0)
    oa = js["optimistic_uncertainty_analysis"]
    add("optimistic_summary_counts", [oa["n_rows_reclassified"], oa["full_envelope_witness_n"], oa["permissive_boundary_only_retained_n"],
        oa["previously_limited_optimistic_n"], oa["newly_supported_from_prior_exclusions_n"], oa["by_envelope"], oa["by_suppression_scale"]],
        [16, 11, 5, 13, 3, {"representative": 9, "all_recovered": 7}, {"0.001": 9, "0.01": 7}], 0,
        oa["n_rows_reclassified"] == 16 and oa["full_envelope_witness_n"] == 11 and oa["permissive_boundary_only_retained_n"] == 5 and
        oa["previously_limited_optimistic_n"] == 13 and oa["newly_supported_from_prior_exclusions_n"] == 3 and
        oa["by_envelope"] == {"representative": 9, "all_recovered": 7} and oa["by_suppression_scale"] == {"0.001": 9, "0.01": 7})
    oe = oa["auditor_style_example_combo33"]
    add("optimistic_auditor_example_combo33_values", [oe["max_T"], oe["max_abs_beta"], oe["p_agg_min"], oe["p_agg_max"], oe["delta_T_copy"], oe["f_copy"], oe["satisfies_T_beta"], oe["satisfies_all_recovered_envelope"]],
        [0.007071971455204779, 0.09996057391801329, 0.8433642284047429, 0.8433730984997785, 2e-5, 0.688461, True, True], 0,
        abs(oe["max_T"] - 0.007071971455204779) < 1e-12 and abs(oe["max_abs_beta"] - 0.09996057391801329) < 1e-12 and
        abs(oe["p_agg_min"] - 0.8433642284047429) < 1e-12 and abs(oe["p_agg_max"] - 0.8433730984997785) < 1e-12 and
        oe["delta_T_copy"] == 2e-5 and oe["f_copy"] == 0.688461 and oe["satisfies_T_beta"] is True and oe["satisfies_all_recovered_envelope"] is True)
    row33 = jdf[(jdf.combo_idx == 33) & (jdf.scenario == "permanent_g0.05") & (jdf.p_bg_label == "p_bg_0.5_symmetric_neutral") &
                (jdf.background_suppression_scale == 0.01) & (jdf.envelope == "all_recovered")].iloc[0]
    row49 = jdf[(jdf.combo_idx == 49) & (jdf.scenario == "permanent_g0.05") & (jdf.p_bg_label == "measured_whole_genome_gc_high") &
                (jdf.background_suppression_scale == 0.01) & (jdf.envelope == "all_recovered")].iloc[0]
    row83 = jdf[(jdf.combo_idx == 83) & (jdf.scenario == "permanent_g0.05") & (jdf.p_bg_label == "measured_whole_genome_gc_high") &
                (jdf.background_suppression_scale == 0.01) & (jdf.envelope == "all_recovered")].iloc[0]
    add("optimistic_three_new_exclusions_reclassified", [row33.configuration_status, row49.configuration_status, row83.configuration_status,
        bool(row33.optimistic_full_envelope_feasible), bool(row49.optimistic_full_envelope_feasible), bool(row83.optimistic_full_envelope_feasible)],
        ["unresolved_optimistic_uncertainty_conservative_exclusion"] * 3 + [True, True, True], 0,
        row33.configuration_status == row49.configuration_status == row83.configuration_status == "unresolved_optimistic_uncertainty_conservative_exclusion" and
        bool(row33.optimistic_full_envelope_feasible) and bool(row49.optimistic_full_envelope_feasible) and bool(row83.optimistic_full_envelope_feasible))
    # coverage mixture-denominator mapping checks using common empirical/model fraction
    cov = js["coverage_calibration_mapping"]
    add("coverage_mapping_summary", [cov["human_marker_aggregate_coverage_range"], cov["headline_combo49_fixed_f"], cov["headline_combo49_implied_aggregate_coverage"],
        cov["headline_combo49_below_human_aggregate_range"], cov["component_calibration_status"]],
        [[7e-6, 8.75e-6], 0.45, 3.5415e-6, True, "unidentified_without_independent_f_copy"], 0,
        cov["human_marker_aggregate_coverage_range"] == [7e-6, 8.75e-6] and cov["headline_combo49_fixed_f"] == 0.45 and
        abs(cov["headline_combo49_implied_aggregate_coverage"] - 3.5415e-6) < 1e-15 and cov["headline_combo49_below_human_aggregate_range"] is True and
        cov["component_calibration_status"] == "unidentified_without_independent_f_copy")
    add("coverage_mapping_counts", [cov["model_feasible_rows"], cov["model_feasible_at_min_gc_fw_in_range_n"],
        cov["empirical_witness_rows"], cov["empirical_witness_midpoint_in_range_n"],
        cov["common_fraction_coverage_and_constraints_n"], cov["common_fraction_calibrated_delta_point_n"],
        cov["common_fraction_by_envelope"], cov["common_fraction_all_all_recovered"], cov["common_fraction_none_representative"]],
        [37424, 11078, 10344, 18, 309, 156, {"all_recovered": 309}, True, True], 0,
        cov["model_feasible_rows"] == 37424 and cov["model_feasible_at_min_gc_fw_in_range_n"] == 11078 and
        cov["empirical_witness_rows"] == 10344 and cov["empirical_witness_midpoint_in_range_n"] == 18 and
        cov["common_fraction_coverage_and_constraints_n"] == 309 and cov["common_fraction_calibrated_delta_point_n"] == 156 and
        cov["common_fraction_by_envelope"] == {"all_recovered": 309} and cov["common_fraction_all_all_recovered"] is True and cov["common_fraction_none_representative"] is True)
    add("coverage_mapping_equation", "U_aggregate = f_copy * U_component" in cov["mapping_equation"] and "E04" in cov["e04_scope"] and "E23" in cov["e04_scope"], True, 0,
        "U_aggregate = f_copy * U_component" in cov["mapping_equation"] and "E04" in cov["e04_scope"] and "E23" in cov["e04_scope"])
    fw_ok = jdf.f_copy_witness.notna()
    emp_ok = jdf.empirical_containment_witness_exists.fillna(False).astype(bool)
    com_ok = jdf.coverage_common_f_exists.fillna(False).astype(bool)
    add("coverage_table_identity", float((jdf.loc[fw_ok, "coverage_aggregate_if_U_component_at_fw"] -
        jdf.loc[fw_ok, "f_copy_witness"] * jdf.loc[fw_ok, "U"]).abs().max()), "<1e-18",
        float((jdf.loc[fw_ok, "coverage_aggregate_if_U_component_at_fw"] -
        jdf.loc[fw_ok, "f_copy_witness"] * jdf.loc[fw_ok, "U"]).abs().max()),
        (jdf.loc[fw_ok, "coverage_aggregate_if_U_component_at_fw"] -
        jdf.loc[fw_ok, "f_copy_witness"] * jdf.loc[fw_ok, "U"]).abs().max() < 1e-18)
    add("coverage_empirical_witness_midpoint_counts", [int(emp_ok.sum()), int(jdf.coverage_empirical_witness_midpoint_in_range.fillna(False).astype(bool).sum()),
        float((jdf.loc[emp_ok, "coverage_aggregate_if_U_component_at_empirical_witness"] -
        jdf.loc[emp_ok, "empirical_witness_f"] * jdf.loc[emp_ok, "U"]).abs().max())],
        [10344, 18, 0.0], 0,
        int(emp_ok.sum()) == 10344 and int(jdf.coverage_empirical_witness_midpoint_in_range.fillna(False).astype(bool).sum()) == 18 and
        (jdf.loc[emp_ok, "coverage_aggregate_if_U_component_at_empirical_witness"] -
         jdf.loc[emp_ok, "empirical_witness_f"] * jdf.loc[emp_ok, "U"]).abs().max() < 1e-18)
    add("coverage_common_fraction_counts_and_overlap", [int(com_ok.sum()), int((com_ok & jdf.parameter_region_calibrated_point.astype(bool)).sum()),
        int((com_ok & (jdf.envelope == "all_recovered")).sum()), int((com_ok & (jdf.envelope == "representative")).sum()),
        float((jdf.loc[com_ok, "coverage_common_f_witness"] * jdf.loc[com_ok, "U"] - jdf.loc[com_ok, "coverage_common_f_witness"] * jdf.loc[com_ok, "U"]).abs().max())],
        [309, 156, 309, 0, 0.0], 0,
        int(com_ok.sum()) == 309 and int((com_ok & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 156 and
        int((com_ok & (jdf.envelope == "all_recovered")).sum()) == 309 and int((com_ok & (jdf.envelope == "representative")).sum()) == 0)
    add("coverage_common_fraction_interval_properties", [
        bool((jdf.loc[com_ok, "coverage_common_f_lower"] <= jdf.loc[com_ok, "coverage_common_f_witness"] + 1e-13).all()),
        bool((jdf.loc[com_ok, "coverage_common_f_witness"] <= jdf.loc[com_ok, "coverage_common_f_upper"] + 1e-13).all()),
        bool(((jdf.loc[com_ok, "coverage_common_f_lower"] * jdf.loc[com_ok, "U"]) <= 8.75e-6 + 1e-13).all()),
        bool(((jdf.loc[com_ok, "coverage_common_f_upper"] * jdf.loc[com_ok, "U"]) >= 7.0e-6 - 1e-13).all()),
        bool((jdf.loc[com_ok, "coverage_common_f_lower"] >= jdf.loc[com_ok, "empirical_witness_f_lo"] - 1e-13).all()),
        bool((jdf.loc[com_ok, "coverage_common_f_upper"] <= jdf.loc[com_ok, "empirical_witness_f_hi"] + 1e-13).all())],
        [True] * 6, 0,
        bool((jdf.loc[com_ok, "coverage_common_f_lower"] <= jdf.loc[com_ok, "coverage_common_f_witness"] + 1e-13).all()) and
        bool((jdf.loc[com_ok, "coverage_common_f_witness"] <= jdf.loc[com_ok, "coverage_common_f_upper"] + 1e-13).all()) and
        bool(((jdf.loc[com_ok, "coverage_common_f_lower"] * jdf.loc[com_ok, "U"]) <= 8.75e-6 + 1e-13).all()) and
        bool(((jdf.loc[com_ok, "coverage_common_f_upper"] * jdf.loc[com_ok, "U"]) >= 7.0e-6 - 1e-13).all()) and
        bool((jdf.loc[com_ok, "coverage_common_f_lower"] >= jdf.loc[com_ok, "empirical_witness_f_lo"] - 1e-13).all()) and
        bool((jdf.loc[com_ok, "coverage_common_f_upper"] <= jdf.loc[com_ok, "empirical_witness_f_hi"] + 1e-13).all()))
    wcov = js["williams_conversion_coverage_sensitivity"]
    add("williams_sensitivity_summary_counts", [wcov["estimate_per_bp_per_meiosis"], wcov["accommodated_rows_n"], wcov["outside_reported_coverage_screen_n"],
        wcov["in_reported_coverage_screen_overlap_n"], wcov["calibrated_delta_point_rows_n"], wcov["by_envelope"], wcov["all_all_recovered"], wcov["none_representative"],
        wcov["mu_aggregate_below_E05_lower_rows_n"], wcov["mu_aggregate_below_E05_lower_calibrated_delta_point_n"],
        wcov["mu_aggregate_E05_compatible_rows_n"], wcov["mu_aggregate_E05_compatible_calibrated_delta_point_n"]],
        [5.9e-6, 3188, 2912, 276, 1523, {"all_recovered": 3188}, True, True, 339, 141, 2849, 1382], 0,
        abs(wcov["estimate_per_bp_per_meiosis"] - 5.9e-6) < 1e-18 and wcov["accommodated_rows_n"] == 3188 and
        wcov["outside_reported_coverage_screen_n"] == 2912 and wcov["in_reported_coverage_screen_overlap_n"] == 276 and
        wcov["calibrated_delta_point_rows_n"] == 1523 and wcov["by_envelope"] == {"all_recovered": 3188} and
        wcov["all_all_recovered"] is True and wcov["none_representative"] is True and
        wcov["mu_aggregate_below_E05_lower_rows_n"] == 339 and wcov["mu_aggregate_below_E05_lower_calibrated_delta_point_n"] == 141 and
        wcov["mu_aggregate_E05_compatible_rows_n"] == 2849 and wcov["mu_aggregate_E05_compatible_calibrated_delta_point_n"] == 1382)
    w_acc = jdf.williams_rate_accommodated.fillna(False).astype(bool)
    w_in = jdf.williams_rate_in_reported_coverage_screen.fillna(False).astype(bool)
    w_out = jdf.williams_rate_outside_reported_coverage_screen.fillna(False).astype(bool)
    add("williams_sensitivity_table_identity", [int(w_acc.sum()), int(w_in.sum()), int(w_out.sum()), int((w_acc & jdf.parameter_region_calibrated_point.astype(bool)).sum()),
        float((jdf.loc[w_acc, "williams_required_f_if_aggregate_coverage"] - 5.9e-6 / jdf.loc[w_acc, "U"]).abs().max()),
        bool((w_acc == (jdf.williams_f_within_empirical_witness_interval.fillna(False).astype(bool))).all())],
        [3188, 276, 2912, 1523, 0.0, True], 0,
        int(w_acc.sum()) == 3188 and int(w_in.sum()) == 276 and int(w_out.sum()) == 2912 and
        int((w_acc & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 1523 and
        (jdf.loc[w_acc, "williams_required_f_if_aggregate_coverage"] - 5.9e-6 / jdf.loc[w_acc, "U"]).abs().max() < 1e-15 and
        bool((w_acc == (jdf.williams_f_within_empirical_witness_interval.fillna(False).astype(bool))).all()))
    wm_below = jdf.williams_mu_aggregate_below_E05_lower.fillna(False).astype(bool)
    wm_comp = jdf.williams_mu_aggregate_E05_compatible.fillna(False).astype(bool)
    wac = jdf.williams_rate_accommodated.fillna(False).astype(bool)
    wm_calc = jdf.mu * (1.0 - (1.0 - jdf.williams_required_f_if_aggregate_coverage) * (2.0 * jdf.p_bg - 1.0) ** 2 / 3.0)
    add("williams_mu_aggregate_table_and_classification", [int((wm_below & wac).sum()), int((wm_below & wac & jdf.parameter_region_calibrated_point.astype(bool)).sum()),
        int((wm_comp & wac).sum()), int((wm_comp & wac & jdf.parameter_region_calibrated_point.astype(bool)).sum()),
        int((jdf.loc[wac, "williams_joint_classification"] == "unresolved_williams_mu_aggregate_below_E05_lower_scope").sum()),
        int((jdf.loc[wac, "williams_joint_classification"] == "williams_mu_aggregate_within_E05_scope").sum()),
        float((jdf.loc[wac, "mu_aggregate_at_williams_f"] - wm_calc[wac]).abs().max()),
        bool(((wm_calc[wac] < 3.2532279809856056e-9 - 1e-13) == wm_below[wac]).all())],
        [339, 141, 2849, 1382, 339, 2849, 0.0, True], 0,
        int((wm_below & wac).sum()) == 339 and int((wm_below & wac & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 141 and
        int((wm_comp & wac).sum()) == 2849 and int((wm_comp & wac & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 1382 and
        int((jdf.loc[wac, "williams_joint_classification"] == "unresolved_williams_mu_aggregate_below_E05_lower_scope").sum()) == 339 and
        int((jdf.loc[wac, "williams_joint_classification"] == "williams_mu_aggregate_within_E05_scope").sum()) == 2849 and
        (jdf.loc[wac, "mu_aggregate_at_williams_f"] - wm_calc[wac]).abs().max() < 1e-22 and
        bool(((wm_calc[wac] < 3.2532279809856056e-9 - 1e-13) == wm_below[wac]).all()))
    add("williams_mu_scope_diagnosis_present", "unresolved_williams_mu_aggregate_below_E05_lower_scope" in str(wcov["joint_scope_diagnosis"]) and
        "339" in str(wcov["joint_scope_diagnosis"]) and "141" in str(wcov["joint_scope_diagnosis"]) and "2,849" in str(wcov["joint_scope_diagnosis"]), True, 0,
        "unresolved_williams_mu_aggregate_below_E05_lower_scope" in str(wcov["joint_scope_diagnosis"]) and
        "339" in str(wcov["joint_scope_diagnosis"]) and "141" in str(wcov["joint_scope_diagnosis"]) and "2,849" in str(wcov["joint_scope_diagnosis"]))
    add("williams_denominator_reconciliation_reported", all(x in json.dumps(wcov).lower() for x in ["williams", "per meiosis", "halldorsson", "narasimhan", "denominator", "3,188", "2,912"]), True, 0,
        all(x in json.dumps(wcov).lower() for x in ["williams", "per meiosis", "halldorsson", "narasimhan", "denominator", "3,188", "2,912"]))
    mua = js["mu_aggregate_mapping"]
    add("mu_aggregate_mapping_summary", [mua["coverage_witness_rows_n"], mua["aggregate_mu_below_E05_lower_rows_n"],
        mua["calibrated_delta_point_below_E05_lower_rows_n"], mua["aggregate_mu_E05_compatible_rows_n"], mua["calibrated_delta_point_compatible_rows_n"],
        mua["example_combo32"]["mu_aggregate_max"], mua["example_combo32"]["E05_mu_lower"], mua["example_combo32"]["below_E05_lower"],
        mua["e04_e05_compatible_rows_n"], mua["mixture_gc_changing_fraction_min"], mua["mixture_gc_changing_fraction_max"],
        mua["symmetric_component_gc_changing_fraction"], mua["observed_gc_changing_fraction_range"]],
        [309, 42, 18, 267, 138, 3.0840247365101638e-9, 3.2532279809856056e-9, True,
         267, 0.5714285714285714, 0.5955411950444381, 2.0/3.0, [0.8069, 0.8424]], 0,
        mua["coverage_witness_rows_n"] == 309 and mua["aggregate_mu_below_E05_lower_rows_n"] == 42 and
        mua["calibrated_delta_point_below_E05_lower_rows_n"] == 18 and mua["aggregate_mu_E05_compatible_rows_n"] == 267 and
        mua["calibrated_delta_point_compatible_rows_n"] == 138 and
        abs(mua["example_combo32"]["mu_aggregate_max"] - 3.0840247365101638e-9) < 1e-18 and
        abs(mua["example_combo32"]["E05_mu_lower"] - 3.2532279809856056e-9) < 1e-22 and mua["example_combo32"]["below_E05_lower"] is True and
        mua["e04_e05_compatible_rows_n"] == 267 and abs(mua["mixture_gc_changing_fraction_min"] - 0.5714285714285714) < 1e-12 and
        abs(mua["mixture_gc_changing_fraction_max"] - 0.5955411950444381) < 1e-12 and
        abs(mua["symmetric_component_gc_changing_fraction"] - 2.0/3.0) < 1e-12 and mua["observed_gc_changing_fraction_range"] == [0.8069, 0.8424])
    mbelow = jdf.mu_aggregate_below_E05_lower.fillna(False).astype(bool)
    mcom = jdf.coverage_common_f_exists.fillna(False).astype(bool)
    mmax = jdf.mu * (2.0 + jdf.coverage_common_f_upper) / 3.0
    mmin = jdf.mu * (2.0 + jdf.coverage_common_f_lower) / 3.0
    add("mu_aggregate_table_identity", [int(mbelow.sum()), int((mbelow & jdf.parameter_region_calibrated_point.astype(bool)).sum()),
        int((mcom & ~mbelow).sum()), bool((jdf.loc[mcom, "mu_aggregate_at_pbg0_common_f_upper"] - mmax[mcom]).abs().max() < 1e-22),
        bool((jdf.loc[mcom, "mu_aggregate_at_pbg0_common_f_lower"] - mmin[mcom]).abs().max() < 1e-22),
        bool(((mmax[mcom] < 3.2532279809856056e-9 - 1e-13) == mbelow[mcom]).all())],
        [42, 18, 267, True, True, True], 0,
        int(mbelow.sum()) == 42 and int((mbelow & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 18 and
        int((mcom & ~mbelow).sum()) == 267 and
        (jdf.loc[mcom, "mu_aggregate_at_pbg0_common_f_upper"] - mmax[mcom]).abs().max() < 1e-22 and
        (jdf.loc[mcom, "mu_aggregate_at_pbg0_common_f_lower"] - mmin[mcom]).abs().max() < 1e-22 and
        bool(((mmax[mcom] < 3.2532279809856056e-9 - 1e-13) == mbelow[mcom]).all()))
    add("combo32_rows_aggregate_mu_below_E05", [int((jdf.combo_idx == 32).mul(mbelow).sum()), float(js["mu_aggregate_mapping"]["example_combo32"]["mu_aggregate_max"])],
        [6, 3.0840247365101638e-9], 0,
        int(((jdf.combo_idx == 32) & mbelow).sum()) == 6 and abs(js["mu_aggregate_mapping"]["example_combo32"]["mu_aggregate_max"] - 3.0840247365101638e-9) < 1e-18)
    mrows = jdf[mcom].copy()
    cmix = mrows[mrows.mu_aggregate_E05_compatible.fillna(False).astype(bool)].copy()
    def gc_mix_local(f, p):
        r = 1.0 - ((2.0 * p - 1.0) ** 2) / 3.0
        bg = np.where((p > 0.0) & (p < 1.0), 4.0 * p * (1.0 - p) / (1.0 + 2.0 * p * (1.0 - p)), 0.0)
        return (f * (2.0 / 3.0) + (1.0 - f) * r * bg) / (f + (1.0 - f) * r)
    gc_lo = gc_mix_local(cmix.coverage_common_f_lower, cmix.p_bg)
    gc_hi = gc_mix_local(cmix.coverage_common_f_upper, cmix.p_bg)
    add("mixture_gc_changing_prediction_267", [len(cmix), float(gc_lo.min()), float(gc_hi.max()), int(cmix.p_bg.eq(0).all())],
        [267, 0.5714285714285714, 0.5955411950444381, 1], 0,
        len(cmix) == 267 and abs(float(gc_lo.min()) - 0.5714285714285714) < 1e-12 and abs(float(gc_hi.max()) - 0.5955411950444381) < 1e-12 and bool(cmix.p_bg.eq(0).all()))
    pj = js["palamara_2015_conversion_rate_assessment"]
    add("palamara_2015_assessment_counts_and_independence", [pj["estimate_per_bp_per_meiosis"], pj["accommodated_rows_n"], pj["outside_reported_coverage_screen_n"],
        pj["in_reported_coverage_screen_overlap_n"], pj["calibrated_delta_point_rows_n"],
        pj["mu_aggregate_below_E05_lower_rows_n"], pj["mu_aggregate_below_E05_lower_calibrated_delta_point_n"],
        pj["mu_aggregate_E05_compatible_rows_n"], pj["mu_aggregate_E05_compatible_calibrated_delta_point_n"],
        pj["outside_both_previous_coverage_screens_rows_n"], pj["outside_both_previous_coverage_screens_calibrated_delta_point_n"],
        pj["joint_classification_counts"],
        "NOT independent" in pj["independence_assessment"], "comparable-denominator" in pj["applicability_assessment"], "Palamara" in pj["source"]],
        [6.0e-6, 2895, 2617, 278, 1406, 296, 123, 2599, 1283, 43, 24,
         {"palamara_mu_aggregate_within_E05_scope": 2599, "unresolved_palamara_mu_aggregate_below_E05_lower_scope": 296},
         True, True, True], 0,
        abs(pj["estimate_per_bp_per_meiosis"] - 6.0e-6) < 1e-18 and pj["accommodated_rows_n"] == 2895 and pj["outside_reported_coverage_screen_n"] == 2617 and
        pj["in_reported_coverage_screen_overlap_n"] == 278 and pj["calibrated_delta_point_rows_n"] == 1406 and
        pj["mu_aggregate_below_E05_lower_rows_n"] == 296 and pj["mu_aggregate_below_E05_lower_calibrated_delta_point_n"] == 123 and
        pj["mu_aggregate_E05_compatible_rows_n"] == 2599 and pj["mu_aggregate_E05_compatible_calibrated_delta_point_n"] == 1283 and
        pj["outside_both_previous_coverage_screens_rows_n"] == 43 and pj["outside_both_previous_coverage_screens_calibrated_delta_point_n"] == 24 and
        pj["joint_classification_counts"] == {"palamara_mu_aggregate_within_E05_scope": 2599, "unresolved_palamara_mu_aggregate_below_E05_lower_scope": 296} and
        "NOT independent" in pj["independence_assessment"] and "comparable-denominator" in pj["applicability_assessment"] and "Palamara" in pj["source"])
    pal_acc = jdf.palamara_rate_accommodated.fillna(False).astype(bool)
    pal_b = jdf.palamara_mu_aggregate_below_E05_lower.fillna(False).astype(bool)
    pal_c = jdf.palamara_mu_aggregate_E05_compatible.fillna(False).astype(bool)
    pal_ob = jdf.palamara_outside_both_previous_coverage_screens.fillna(False).astype(bool)
    pal_calc = jdf.mu * (1.0 - (1.0 - jdf.palamara_required_f_if_aggregate_coverage) * (2.0 * jdf.p_bg - 1.0) ** 2 / 3.0)
    add("palamara_joint_mutation_table_and_scope", [int(pal_acc.sum()), int((pal_acc & pal_b).sum()), int((pal_acc & pal_b & jdf.parameter_region_calibrated_point.astype(bool)).sum()),
        int((pal_acc & pal_c).sum()), int((pal_acc & pal_c & jdf.parameter_region_calibrated_point.astype(bool)).sum()), int(pal_ob.sum()),
        int((pal_ob & jdf.parameter_region_calibrated_point.astype(bool)).sum()),
        int((jdf.loc[pal_acc, "palamara_joint_classification"] == "unresolved_palamara_mu_aggregate_below_E05_lower_scope").sum()),
        float((jdf.loc[pal_acc, "palamara_mu_aggregate_at_f"] - pal_calc[pal_acc]).abs().max()),
        bool(((pal_calc[pal_acc] < 3.2532279809856056e-9 - 1e-13) == pal_b[pal_acc]).all())],
        [2895, 296, 123, 2599, 1283, 43, 24, 296, 0.0, True], 0,
        int(pal_acc.sum()) == 2895 and int((pal_acc & pal_b).sum()) == 296 and
        int((pal_acc & pal_b & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 123 and
        int((pal_acc & pal_c).sum()) == 2599 and int((pal_acc & pal_c & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 1283 and
        int(pal_ob.sum()) == 43 and int((pal_ob & jdf.parameter_region_calibrated_point.astype(bool)).sum()) == 24 and
        int((jdf.loc[pal_acc, "palamara_joint_classification"] == "unresolved_palamara_mu_aggregate_below_E05_lower_scope").sum()) == 296 and
        (jdf.loc[pal_acc, "palamara_mu_aggregate_at_f"] - pal_calc[pal_acc]).abs().max() < 1e-22 and
        bool(((pal_calc[pal_acc] < 3.2532279809856056e-9 - 1e-13) == pal_b[pal_acc]).all()))
    add("palamara_joint_scope_diagnosis_present", "296" in str(pj["joint_scope_diagnosis"]) and "123" in str(pj["joint_scope_diagnosis"]) and
        "43" in str(pj["joint_scope_diagnosis"]) and "unresolved_palamara_mu_aggregate_below_E05_lower_scope" in str(pj["joint_scope_diagnosis"]), True, 0,
        "296" in str(pj["joint_scope_diagnosis"]) and "123" in str(pj["joint_scope_diagnosis"]) and
        "43" in str(pj["joint_scope_diagnosis"]) and "unresolved_palamara_mu_aggregate_below_E05_lower_scope" in str(pj["joint_scope_diagnosis"]))
    add("plateau_threshold_and_coupling_assumption_present", js["plateau_criterion"]["T_ceiling_benchmark"] == 0.01643 and
        "|beta| <= 0.1" in js["plateau_criterion"]["primary_criterion"] and "Nc=1e8..1e13" in js["plateau_criterion"]["primary_criterion"] and
        js["coupling_transfer_assumption"]["T_diversity_allowance"] == 3e-6 and js["coupling_transfer_assumption"]["T_slope_allowance_per_decade"] == 1e-6 and
        js["coupling_transfer_assumption"]["calibrated"] is False, True, 0,
        js["plateau_criterion"]["T_ceiling_benchmark"] == 0.01643 and
        "|beta| <= 0.1" in js["plateau_criterion"]["primary_criterion"] and "Nc=1e8..1e13" in js["plateau_criterion"]["primary_criterion"] and
        js["coupling_transfer_assumption"]["T_diversity_allowance"] == 3e-6 and js["coupling_transfer_assumption"]["T_slope_allowance_per_decade"] == 1e-6 and
        js["coupling_transfer_assumption"]["calibrated"] is False)
    stat = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(S1, "stage1_parameter_grid.tsv"), sep="\t")
    grid_dedup = grid[["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    dce = stat[(stat.combo_idx == 49) & (stat.scenario == "permanent_g0.014")].sort_values("log10Nc")
    rp49 = grid_dedup.iloc[49]
    gm49 = sm.GeneralModel(float(rp49.mu), float(rp49.U), float(rp49.delta))
    ace = mr.dense_case(dce, gm49, 1.0)
    Tb49, Bb49, Eb49 = mr.background_arrays(float(rp49.mu), 0.0)
    fce = 0.45; sce = 0.01
    Tagg_hi = fce * ace["Thi"] + (1 - fce) * sce * Tb49
    Tagg_lo = fce * ace["Tlo"] + (1 - fce) * sce * Tb49
    Nlo = fce * ace["prod_lo"] + (1 - fce) * sce * Tb49 * Bb49
    Nhi = fce * ace["prod_hi"] + (1 - fce) * sce * Tb49 * Bb49
    ratios = np.vstack([Nlo / Tagg_lo, Nlo / Tagg_hi, Nhi / Tagg_lo, Nhi / Tagg_hi])
    pce = fce * ace["pd"]
    ce = js["counterexample_fixed_f"]
    ce_err = max(abs(float(Tagg_hi.max()) - ce["max_T_upper"]), abs(float(np.max(np.abs(ratios))) - ce["max_abs_beta"]),
                 abs(float(pce.min()) - ce["p_agg_min"]), abs(float(pce.max()) - ce["p_agg_max"]))
    add("counterexample_independent_recomputation", ce_err, "<1e-10", ce_err, ce_err < 1e-10)
    add("counterexample_satisfies_model_and_both_envelopes", [float(Tagg_hi.max()) <= 0.01643, float(np.max(np.abs(ratios))) <= 0.1,
        float(pce.min()) >= rep[0] and float(pce.max()) <= rep[1], float(pce.min()) >= allr[0] and float(pce.max()) <= allr[1],
        bool(ce["satisfies_both_envelopes"])], [True, True, True, True, True], 0,
        float(Tagg_hi.max()) <= 0.01643 and float(np.max(np.abs(ratios))) <= 0.1 and
        float(pce.min()) >= rep[0] and float(pce.max()) <= rep[1] and
        float(pce.min()) >= allr[0] and float(pce.max()) <= allr[1] and bool(ce["satisfies_both_envelopes"]))
    ce_rows = jdf[(jdf.combo_idx == 49) & (jdf.scenario == "permanent_g0.014") & (jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.background_suppression_scale == 0.01)]
    add("counterexample_rows_have_witness", int(ce_rows.empirical_containment_witness_exists.sum()), "2", int(ce_rows.empirical_containment_witness_exists.sum()),
        len(ce_rows) == 2 and int(ce_rows.empirical_containment_witness_exists.sum()) == 2 and (ce_rows.configuration_status == "feasible_joint_witness_and_empirical_overlap").all())
    ue = js["unresolved_example_combo60_sw_g0.05_half"]
    du = stat[(stat.combo_idx == 60) & (stat.scenario == "sw_g0.05_half")]
    ue_err = max(abs(float(du["T"].max()) - ue["nominal_T_max"]), abs(float(du["beta"].abs().max()) - ue["nominal_abs_beta_max"]))
    ue_right = (ue_err < 1e-12 and float(du["T"].max()) <= 0.01643 and float(du["beta"].abs().max()) <= 0.1 and
                ue["nominal_satisfies_T_beta"] is True and ue["primary_status"] == "unresolved" and
                ue["configuration_status_pbg0_all_recovered"] == "unresolved_uncertainty_not_certified")
    add("unresolved_example_combo60_nominal_vs_uncertainty", ue_err, "<1e-12", ue_err, ue_right)
    infeas = jdf[~feas]
    add("joint_raw_interval_empty_matches_infeasible", int((jdf.f_copy_raw_interval_empty.astype(bool) != (~feas)).sum()), "0",
        int((jdf.f_copy_raw_interval_empty.astype(bool) != (~feas)).sum()), (jdf.f_copy_raw_interval_empty.astype(bool) == (~feas)).all())
    raw_clip_lo = np.maximum(0.0, jdf.loc[feas, "f_copy_raw_lower_required"])
    raw_clip_hi = np.minimum(1.0, jdf.loc[feas, "f_copy_raw_upper_required"])
    raw_clip_err = float(max((raw_clip_lo - jdf.loc[feas, "f_copy_lo"]).abs().max(),
                             (raw_clip_hi - jdf.loc[feas, "f_copy_hi"]).abs().max()))
    add("joint_feasible_raw_bounds_clip_match", raw_clip_err, "<1e-12", raw_clip_err, raw_clip_err < 1e-12)
    cert_ok = bool(infeas.exclusion_basis.str.contains("raw_lower=").all() and len(infeas) == 16080)
    add("joint_infeasible_numeric_exclusion_certificates", len(infeas), "16080", 0 if cert_ok else 1, cert_ok)
    add("joint_feasible_gap_identity", float((jdf.loc[feas, "empirical_gap_upper_minus_required"] - (jdf.loc[feas, "envelope_high"] - jdf.loc[feas, "gc_required_upper_envelope"])).abs().max()),
        "<1e-12", float((jdf.loc[feas, "empirical_gap_upper_minus_required"] - (jdf.loc[feas, "envelope_high"] - jdf.loc[feas, "gc_required_upper_envelope"])).abs().max()),
        (jdf.loc[feas, "empirical_gap_upper_minus_required"] - (jdf.loc[feas, "envelope_high"] - jdf.loc[feas, "gc_required_upper_envelope"])).abs().max() < 1e-12)
    add("joint_witness_upper_matches_required", float((jdf.loc[feas, "witness_agg_gc_upper"] - jdf.loc[feas, "gc_required_upper_envelope"]).abs().max()), "<1e-12",
        float((jdf.loc[feas, "witness_agg_gc_upper"] - jdf.loc[feas, "gc_required_upper_envelope"]).abs().max()),
        (jdf.loc[feas, "witness_agg_gc_upper"] - jdf.loc[feas, "gc_required_upper_envelope"]).abs().max() < 1e-12)
    add("joint_feasible_rows_have_witness", int((feas & jdf.f_copy_witness.isna()).sum()), "0", int((feas & jdf.f_copy_witness.isna()).sum()), (feas & jdf.f_copy_witness.isna()).sum() == 0)
    add("joint_feasible_witness_in_interval", float((jdf.loc[feas, "f_copy_witness"] - jdf.loc[feas, "f_copy_lo"]).min()), ">=0", float((jdf.loc[feas, "f_copy_witness"] - jdf.loc[feas, "f_copy_lo"]).min()),
        (jdf.loc[feas, "f_copy_witness"] >= jdf.loc[feas, "f_copy_lo"] - 1e-12).all() and (jdf.loc[feas, "f_copy_witness"] <= jdf.loc[feas, "f_copy_hi"] + 1e-12).all())
    add("joint_parameter_ranges_all_within", [bool(jdf.delta_within_human_CI_sensitivity.all()), bool(jdf.U_within_empirical_range.all()), bool(jdf.mu_within_clade_range.all())], [True, True, True], 0,
        bool(jdf.delta_within_human_CI_sensitivity.all()) and bool(jdf.U_within_empirical_range.all()) and bool(jdf.mu_within_clade_range.all()))
    calmask = jdf.parameter_region_calibrated_point.astype(bool)
    cal_ord = calmask & (jdf.background_suppression_scale == 1.0)
    add("joint_calibrated_subset_ordinary_counts", [int(cal_ord.sum()), int(jdf.loc[cal_ord, "joint_feasible"].sum()),
        int(jdf.loc[cal_ord & (jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered"), "joint_feasible"].sum())],
        [6798, 3806, 173], 0,
        int(cal_ord.sum()) == 6798 and int(jdf.loc[cal_ord, "joint_feasible"].sum()) == 3806 and
        int(jdf.loc[cal_ord & (jdf.p_bg_label == "p_bg_0_audited_baseline") & (jdf.envelope == "all_recovered"), "joint_feasible"].sum()) == 173)
    add("joint_region_summary_rows", len(regdf), "176", abs(len(regdf) - 176), len(regdf) == 176)
    p0all = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.background_suppression_label == "ordinary_neutral_unscaled") &
                  (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "all_recovered")].iloc[0]
    p0rep = regdf[(regdf.parameter_region == "all_90_grid_combinations") & (regdf.background_suppression_label == "ordinary_neutral_unscaled") &
                  (regdf.p_bg_label == "p_bg_0_audited_baseline") & (regdf.envelope == "representative")].iloc[0]
    add("pbg0_ordinary_gap_ranges", [float(p0all.empirical_gap_min), float(p0all.empirical_gap_max), float(p0rep.empirical_gap_min), float(p0rep.empirical_gap_max)],
        [float(ordinary[(ordinary.p_bg_label == "p_bg_0_audited_baseline") & (ordinary.envelope == "all_recovered")].empirical_gap_upper_minus_required.min()),
         allr[1] - BENCH, float(ordinary[(ordinary.p_bg_label == "p_bg_0_audited_baseline") & (ordinary.envelope == "representative")].empirical_gap_upper_minus_required.min()),
         rep[1] - BENCH], 0,
        abs(float(p0all.empirical_gap_min) - float(ordinary[(ordinary.p_bg_label == "p_bg_0_audited_baseline") & (ordinary.envelope == "all_recovered")].empirical_gap_upper_minus_required.min())) < 1e-12 and
        abs(float(p0all.empirical_gap_max) - (allr[1] - BENCH)) < 1e-12 and abs(float(p0rep.empirical_gap_max) - (rep[1] - BENCH)) < 1e-12)
    rgf = regdf[regdf.model_feasible_n > 0]
    add("parameter_region_example_model_witnesses", len(rgf), ">=1",
        0 if bool(rgf.example_model_witness_f_copy.notna().all()) else 1,
        bool(rgf.example_model_witness_f_copy.notna().all() and (rgf.example_model_witness_f_copy >= 0).all() and (rgf.example_model_witness_f_copy <= 1).all()))
    rgw = regdf[regdf.empirical_overlap_witness_n > 0]
    add("parameter_region_example_empirical_witnesses", len(rgw), ">=1", int(rgw.example_empirical_witness_f.isna().sum()),
        len(rgw) > 0 and rgw.example_empirical_witness_f.notna().all())
    add("pbg_roles_distinguished", [str(jdf[jdf.p_bg_label == "p_bg_0_audited_baseline"].p_bg_role.iloc[0]),
        str(jdf[jdf.p_bg_label == "p_bg_0.5_symmetric_neutral"].p_bg_role.iloc[0]),
        "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate" in str(jdf[jdf.p_bg_label == "measured_whole_genome_gc_mid"].p_bg_role.iloc[0])],
        ["model_parameter_baseline_audited_Stage3", "theoretical_symmetric_background_model", True], 0,
        str(jdf[jdf.p_bg_label == "p_bg_0_audited_baseline"].p_bg_role.iloc[0]) == "model_parameter_baseline_audited_Stage3" and
        str(jdf[jdf.p_bg_label == "p_bg_0.5_symmetric_neutral"].p_bg_role.iloc[0]) == "theoretical_symmetric_background_model" and
        "measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate" in str(jdf[jdf.p_bg_label == "measured_whole_genome_gc_mid"].p_bg_role.iloc[0]))
    add("joint_claim_scope_model_relative_with_suppression", bool(jdf.claim_scope.str.contains("model-relative").all()) and
        bool(jdf.claim_scope.str.contains("calibrated alternatives").all()) and "uncalibrated" in js["claim_scope"].lower() and
        "no biological validation" in js["claim_scope"].lower(), True, 0,
        bool(jdf.claim_scope.str.contains("model-relative").all()) and bool(jdf.claim_scope.str.contains("calibrated alternatives").all()) and
        "uncalibrated" in js["claim_scope"].lower() and "no biological validation" in js["claim_scope"].lower())
    add("endpoint_scope_corrected", [js["endpoint_scope"]["screened_diversity_species_exceeding_endpoint"], js["endpoint_scope"]["not_global_empirical_max"],
        js["endpoint_scope"]["screened_diversity_max_nc"]], [7, True, 8.83e12], 0,
        js["endpoint_scope"]["screened_diversity_species_exceeding_endpoint"] == 7 and js["endpoint_scope"]["not_global_empirical_max"] is True and
        abs(js["endpoint_scope"]["screened_diversity_max_nc"] - 8.83e12) < 1e7)
    add("unmatched_residual_preserved", "7,607,199,763" in js["unmatched_residual_limitation"] and "7,534,432,461" in js["unmatched_residual_limitation"] and "177" in js["unmatched_residual_limitation"], True, 0,
        "7,607,199,763" in js["unmatched_residual_limitation"] and "7,534,432,461" in js["unmatched_residual_limitation"] and "177" in js["unmatched_residual_limitation"])
    sample_specs = [
        (0, "permanent_g0.014", 1.0, "p_bg_0_audited_baseline", "all_recovered"),
        (9, "permanent_g0.178", 1.0, "p_bg_0_audited_baseline", "all_recovered"),
        (49, "permanent_g0.05", 1.0, "p_bg_0.5_symmetric_neutral", "representative"),
        (49, "sw_g0.05_half", 1.0, "measured_all_recovered_gc_high", "all_recovered"),
        (49, "permanent_g0.014", 0.01, "p_bg_0_audited_baseline", "all_recovered"),
    ]
    for ci, scen, supp, pbl, env in sample_specs:
        row = jdf[(jdf.combo_idx == ci) & (jdf.scenario == scen) & (jdf.background_suppression_scale == supp) &
                  (jdf.p_bg_label == pbl) & (jdf.envelope == env)].iloc[0]
        d = stat[(stat.combo_idx == ci) & (stat.scenario == scen)].sort_values("log10Nc")
        rp = grid_dedup.iloc[ci]
        gm = sm.GeneralModel(float(rp.mu), float(rp.U), float(rp.delta))
        a = mr.dense_case(d, gm, 1.0)
        pb = float(row.p_bg)
        Tb, Bb, Eb = mr.background_arrays(float(rp.mu), pb)
        mm = mr.eval_bounds(a, (supp * Tb)[None, :], Bb[None, :], Eb[None, :], np.array([pb]), None, False)
        f_ok = bool(mm["joint_feasible"][0]) == bool(row.joint_feasible)
        if bool(mm["joint_feasible"][0]):
            errs = [abs(float(mm["f_lo_joint"][0]) - float(row.f_copy_lo)),
                    abs(float(mm["f_hi_joint"][0]) - float(row.f_copy_hi)),
                    abs(float(mm["gc_req_joint"][0]) - float(row.gc_required_upper_envelope))]
            add(f"sample_recompute_{ci}_{scen}_s{supp}_{pbl}_{env}_feasible", f_ok, True, 0 if f_ok else 1, f_ok)
            add(f"sample_recompute_{ci}_{scen}_s{supp}_{pbl}_{env}_numeric", max(errs), "<1e-9", max(errs), max(errs) < 1e-9)
        else:
            add(f"sample_recompute_{ci}_{scen}_s{supp}_{pbl}_{env}_feasible", f_ok, True, 0 if f_ok else 1, f_ok)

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
    add("endpoint_check_scope_reported", eps["endpoint_scope"]["screened_diversity_species_exceeding_endpoint"] == 7 and
        eps["endpoint_scope"]["not_global_empirical_max"] is True and "frozen GC matched subset" in eps["endpoint_scope"]["endpoint_role"], True, 0,
        eps["endpoint_scope"]["screened_diversity_species_exceeding_endpoint"] == 7 and
        eps["endpoint_scope"]["not_global_empirical_max"] is True and "frozen GC matched subset" in eps["endpoint_scope"]["endpoint_role"])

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
    add("focal_conditional_mixture_mapping_and_scope", "aggregate mixture requirement" in fs["benchmark_scope"] and "NOT a focal-site composition requirement" in fs["benchmark_scope"] and
        "Conditional benchmark only" in fs["focal_mixture_mapping"] and "p_f=p_copy" in fs["focal_mixture_mapping"] and "P=p_bg" in fs["focal_mixture_mapping"] and
        fs["focal_annotation_inferred"] is False and bool(foc.focal_annotation_inferred.astype(bool).eq(False).all()) and
        bool(foc.benchmark_scope.astype(str).str.contains("aggregate mixture requirement").all()) and
        bool(foc.conditional_mixture_mapping.astype(str).str.contains("p_f=p_copy").all()), True, 0,
        "aggregate mixture requirement" in fs["benchmark_scope"] and "NOT a focal-site composition requirement" in fs["benchmark_scope"] and
        "Conditional benchmark only" in fs["focal_mixture_mapping"] and "p_f=p_copy" in fs["focal_mixture_mapping"] and "P=p_bg" in fs["focal_mixture_mapping"] and
        fs["focal_annotation_inferred"] is False and bool(foc.focal_annotation_inferred.astype(bool).eq(False).all()))
    add("focal_strict_inequality_note_and_mapping_stage4", "Stage 3 aggregate" in f4["focal_benchmark_connection"] and "p_f=p_copy" in f4["focal_benchmark_connection"] and
        "Conditional benchmark only" in fs["focal_mixture_mapping"], True, 0,
        "Stage 3 aggregate" in f4["focal_benchmark_connection"] and "p_f=p_copy" in f4["focal_benchmark_connection"] and
        "Conditional benchmark only" in fs["focal_mixture_mapping"])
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
    add("predictions_rows", len(pred), "17", abs(len(pred) - 17), len(pred) == 17)
    add("predictions_status_counts_match", {str(k): int(v) for k, v in pred.comparison_status.value_counts().to_dict().items()}, predj["status_counts"], 0,
        {str(k): int(v) for k, v in pred.comparison_status.value_counts().to_dict().items()} == predj["status_counts"])
    p_avail = pred.observation_available.astype(bool)
    p_ind = pred.observation_independent_of_model_fit.fillna(False).astype(bool)
    add("predictions_independence_summary",
        [int(p_avail.sum()), int((~p_avail).sum()), int((p_avail & p_ind).sum()), predj["independent_observation_rows"]],
        [13, 4, 7, 7], 0,
        int(p_avail.sum()) == 13 and int((~p_avail).sum()) == 4 and int((p_avail & p_ind).sum()) == 7 and
        predj["independent_observation_rows"] == 7 and predj["observation_unavailable_rows"] == 4)
    add("predictions_missing_measurements_populated", bool(pred.missing_measurement.str.len().gt(5).all()), True, 0, bool(pred.missing_measurement.str.len().gt(5).all()))
    p01 = pred[pred.prediction_id == "P01_copying_class_frequency_vs_observed_GC"].iloc[0]
    add("prediction_P01_pstar_range", [float(p01.predicted_low), float(p01.predicted_high)], [float(grid.pstar.min()), float(grid.pstar.max())], 0,
        abs(float(p01.predicted_low) - float(grid.pstar.min())) < 1e-12 and abs(float(p01.predicted_high) - float(grid.pstar.max())) < 1e-12)
    add("prediction_P01_caveat_qualified_background", "ordinary neutral" in str(p01.caveat).lower() and "suppressed" in str(p01.caveat).lower(), True, 0,
        "ordinary neutral" in str(p01.caveat).lower() and "suppressed" in str(p01.caveat).lower())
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
    p10a = pred[pred.prediction_id == "P10a_ordinary_neutral_p_bg_joint_sweep"].iloc[0]
    p10b = pred[pred.prediction_id == "P10b_suppressed_background_alternatives"].iloc[0]
    add("prediction_P10a_ordinary_no_witness", [p10a.comparison_status, bool(p10a.observation_independent_of_model_fit), "witnesses 0" in str(p10a.predicted_value_text), "model-feasible rows 7546" in str(p10a.predicted_value_text)],
        ["model_relative_exclusion_no_empirical_joint_witness_ordinary_neutral", False, True, True], 0,
        p10a.comparison_status == "model_relative_exclusion_no_empirical_joint_witness_ordinary_neutral" and
        bool(p10a.observation_independent_of_model_fit) is False and "witnesses 0" in str(p10a.predicted_value_text) and
        "model-feasible rows 7546" in str(p10a.predicted_value_text))
    add("prediction_P10b_suppressed_uncalibrated", [p10b.comparison_status, bool(p10b.observation_independent_of_model_fit),
        "empirical containment witnesses 10344" in str(p10b.predicted_value_text), "satisfies both envelopes=True" in str(p10b.predicted_value_text)],
        ["uncalibrated_suppressed_alternatives_empirical_witnesses_not_validation", False, True, True], 0,
        p10b.comparison_status == "uncalibrated_suppressed_alternatives_empirical_witnesses_not_validation" and
        bool(p10b.observation_independent_of_model_fit) is False and
        "empirical containment witnesses 10344" in str(p10b.predicted_value_text) and "satisfies both envelopes=True" in str(p10b.predicted_value_text))
    p11 = pred[pred.prediction_id == "P11_empirical_diversity_context"].iloc[0]
    add("prediction_P11_context_not_independent_benchmark", [p11.comparison_status, bool(p11.observation_independent_of_model_fit), "192/192" in str(p11.observed_value_text), "33/33" in str(p11.observed_value_text)],
        ["compatible_context_not_independent_of_benchmark", False, True, True], 0,
        p11.comparison_status == "compatible_context_not_independent_of_benchmark" and bool(p11.observation_independent_of_model_fit) is False and
        "192/192" in str(p11.observed_value_text) and "33/33" in str(p11.observed_value_text))
    p12 = pred[pred.prediction_id == "P12_strict_focal_boundary_equality"].iloc[0]
    add("prediction_P12_analytic_only", [p12.comparison_status, "strict exclusion at equality=False" in str(p12.predicted_value_text)],
        ["analytic_identity_verified_no_biological_observation", True], 0,
        p12.comparison_status == "analytic_identity_verified_no_biological_observation" and "strict exclusion at equality=False" in str(p12.predicted_value_text))
    p13 = pred[pred.prediction_id == "P13_schweiger2026_sperm_converted_SNP_GC_bias"].iloc[0]
    add("prediction_P13_schweiger_independent_observation", [p13.comparison_status, bool(p13.observation_independent_of_model_fit), float(p13.observed_low), float(p13.observed_high),
        "1,815 converted SNPs" in str(p13.observed_value_text)], ["independent_observation_lower_than_point_calibration_within_CI_sensitivity", True, 0.084, 0.130, True], 0,
        p13.comparison_status == "independent_observation_lower_than_point_calibration_within_CI_sensitivity" and bool(p13.observation_independent_of_model_fit) is True and
        abs(float(p13.observed_low) - 0.084) < 1e-12 and abs(float(p13.observed_high) - 0.130) < 1e-12 and "1,815 converted SNPs" in str(p13.observed_value_text))
    p14 = pred[pred.prediction_id == "P14_palsson2025_icelandic_pedigree_cotransmission"].iloc[0]
    add("prediction_P14_icelandic_conditional_observation", [p14.comparison_status, bool(p14.observation_independent_of_model_fit), float(p14.observed_low), float(p14.observed_high),
        "286/459" in str(p14.observed_value_text)], ["conditional_cotransmission_observation_not_direct_bias_test", True, 0.578, 0.668, True], 0,
        p14.comparison_status == "conditional_cotransmission_observation_not_direct_bias_test" and bool(p14.observation_independent_of_model_fit) is True and
        abs(float(p14.observed_low) - 0.578) < 1e-12 and abs(float(p14.observed_high) - 0.668) < 1e-12 and "286/459" in str(p14.observed_value_text))

    p15 = pred[pred.prediction_id == "P15_mutation_spectrum_GC_changing_fraction"].iloc[0]
    add("prediction_P15_mutation_spectrum_confrontation", [float(p15.predicted_low), float(p15.predicted_high), float(p15.observed_low), float(p15.observed_high),
        p15.comparison_status, bool(p15.observation_independent_of_model_fit), "84.24%" in str(p15.observed_value_text) and "80.69%" in str(p15.observed_value_text),
        "57.14" in str(p15.predicted_value_text) and "59.55" in str(p15.predicted_value_text) and "66.67" in str(p15.predicted_value_text)],
        [0.5714285714285714, 0.5955411950444381, 0.8069, 0.8424, "independent_observation_exceeds_calibrated_mixture_prediction_context_limited", True, True, True], 0,
        abs(float(p15.predicted_low) - 0.5714285714285714) < 1e-12 and abs(float(p15.predicted_high) - 0.5955411950444381) < 1e-12 and
        abs(float(p15.observed_low) - 0.8069) < 1e-12 and abs(float(p15.observed_high) - 0.8424) < 1e-12 and
        p15.comparison_status == "independent_observation_exceeds_calibrated_mixture_prediction_context_limited" and
        bool(p15.observation_independent_of_model_fit) is True and "84.24%" in str(p15.observed_value_text) and "80.69%" in str(p15.observed_value_text) and
        "57.14" in str(p15.predicted_value_text) and "59.55" in str(p15.predicted_value_text) and "66.67" in str(p15.predicted_value_text))
    add("prediction_P04_williams_caveat_and_P05_spectrum_caveat",
        ["Williams" in str(p04.caveat) and "5.9e-6" in str(p04.caveat) and "3,188" in str(p04.caveat) and "2,912" in str(p04.caveat) and "E24" in str(p04.caveat) and "339" in str(p04.caveat) and "141" in str(p04.caveat),
         "E25" in str(pred[pred.prediction_id == "P05_mu_clade_calibration"].iloc[0].caveat) and "80.69-84.24" in str(pred[pred.prediction_id == "P05_mu_clade_calibration"].iloc[0].caveat) and "57.14-59.55" in str(pred[pred.prediction_id == "P05_mu_clade_calibration"].iloc[0].caveat)],
        [True, True], 0,
        "Williams" in str(p04.caveat) and "5.9e-6" in str(p04.caveat) and "3,188" in str(p04.caveat) and "2,912" in str(p04.caveat) and "E24" in str(p04.caveat) and "339" in str(p04.caveat) and "141" in str(p04.caveat) and
        "E25" in str(pred[pred.prediction_id == "P05_mu_clade_calibration"].iloc[0].caveat) and "80.69-84.24" in str(pred[pred.prediction_id == "P05_mu_clade_calibration"].iloc[0].caveat) and "57.14-59.55" in str(pred[pred.prediction_id == "P05_mu_clade_calibration"].iloc[0].caveat))
    # 5 Discovery note presence/terms (report checked by make_evidence after render)
    disc = os.path.join(REPO, ".pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md")
    dtxt = open(disc).read() if os.path.isfile(disc) else ""
    add("discovery_note_headings", os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]), True, 0,
        os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]))
    add("discovery_note_key_findings", all(x in dtxt for x in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "p_bg",
        "no empirical joint witness", "ordinary", "suppressed", "10344", "unresolved", "frozen GC", "Schweiger", "Icelandic",
        "unresolved_nominal_witness_conservative_uncertainty", "0.100176", "0.01643", "coupling",
        "unresolved_optimistic_uncertainty_conservative_exclusion", "3.5415", "U_aggregate", "seven prediction rows",
        "full-envelope", "combos 33, 49 and 83", "309", "18 of 10,344", "16",
        "28 rows", "23 SHA-256", "Williams", "5.9e-6", "3,188", "2,912", "276 overlap", "84.24", "80.69", "66.67",
        "42 rows", "3.0840247365", "17 rows", "P15", "339", "141", "57.14", "59.55", "E26", "Palamara", "passenger_check.py",
        "296", "123", "43", "unresolved_palamara_mu_aggregate_below_E05_lower_scope", "manuscript-content.typ", "assumed"]), True, 0,
        all(x in dtxt for x in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "p_bg",
        "no empirical joint witness", "ordinary", "suppressed", "10344", "unresolved", "frozen GC", "Schweiger", "Icelandic",
        "unresolved_nominal_witness_conservative_uncertainty", "0.100176", "0.01643", "coupling",
        "unresolved_optimistic_uncertainty_conservative_exclusion", "3.5415", "U_aggregate", "seven prediction rows",
        "full-envelope", "combos 33, 49 and 83", "309", "18 of 10,344", "16",
        "28 rows", "23 SHA-256", "Williams", "5.9e-6", "3,188", "2,912", "276 overlap", "84.24", "80.69", "66.67",
        "42 rows", "3.0840247365", "17 rows", "P15", "339", "141", "57.14", "59.55", "E26", "Palamara", "passenger_check.py",
        "296", "123", "43", "unresolved_palamara_mu_aggregate_below_E05_lower_scope", "manuscript-content.typ", "assumed"]))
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
               ordinary_empirical_containment_witnesses=int(ordinary.empirical_containment_witness_exists.sum()),
               suppressed_empirical_containment_witnesses=int(suppressed.empirical_containment_witness_exists.sum()),
               focal_strict_boundary_equality=bool(fs["strict_boundary_equality_verified"]),
               prediction_rows=int(len(pred)),
               independent_observation_rows=int(predj["independent_observation_rows"]),
               optimistic_witness_rows=int(len(optw)),
               optimistic_full_envelope_witness_rows=int(opt_full.sum()),
               model_feasible_at_min_gc_fw_in_range_n=int(cov["model_feasible_at_min_gc_fw_in_range_n"]),
               empirical_witness_midpoint_in_range_n=int(cov["empirical_witness_midpoint_in_range_n"]),
               common_fraction_coverage_and_constraints_n=int(cov["common_fraction_coverage_and_constraints_n"]),
               common_fraction_calibrated_delta_point_n=int(cov["common_fraction_calibrated_delta_point_n"]),
               williams_accommodated_rows_n=int(wcov["accommodated_rows_n"]),
               williams_outside_reported_coverage_screen_n=int(wcov["outside_reported_coverage_screen_n"]),
               mu_aggregate_below_E05_lower_rows_n=int(mua["aggregate_mu_below_E05_lower_rows_n"]),
               mu_aggregate_calibrated_below_E05_lower_rows_n=int(mua["calibrated_delta_point_below_E05_lower_rows_n"]),
               williams_mu_aggregate_below_E05_lower_rows_n=int(wcov["mu_aggregate_below_E05_lower_rows_n"]),
               williams_mu_aggregate_below_E05_lower_calibrated_n=int(wcov["mu_aggregate_below_E05_lower_calibrated_delta_point_n"]),
               mixture_gc_changing_fraction_min=float(mua["mixture_gc_changing_fraction_min"]),
               mixture_gc_changing_fraction_max=float(mua["mixture_gc_changing_fraction_max"]),
               palamara_accommodated_rows_n=int(pj["accommodated_rows_n"]),
               palamara_mu_aggregate_below_E05_lower_rows_n=int(pj["mu_aggregate_below_E05_lower_rows_n"]),
               palamara_mu_aggregate_below_E05_lower_calibrated_n=int(pj["mu_aggregate_below_E05_lower_calibrated_delta_point_n"]),
               palamara_outside_both_previous_coverage_screens_n=int(pj["outside_both_previous_coverage_screens_rows_n"]))
    with open(os.path.join(S5, "stage5_validation.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
