#!/usr/bin/env python3
"""Create deterministic short evidence record tying every Stage 5 deliverable to paths, commands and measurements."""
from __future__ import annotations
import os, json, hashlib
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S5 = HERE
DISC_REL = ".pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md"
DISC = os.path.join(REPO, DISC_REL)

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

def jload(p):
    return json.load(open(p))

def main():
    S5REL = "analysis/biological_plateau_stage5"
    outputs = [
        f"{S5REL}/README.md",
        f"{S5REL}/stage5_source_manifest.json",
        f"{S5REL}/stage5_evidence_register.tsv",
        f"{S5REL}/stage5_evidence_register.json",
        f"{S5REL}/stage5_calibration_summary.tsv",
        f"{S5REL}/stage5_calibration_summary.json",
        f"{S5REL}/stage5_joint_feasibility.tsv",
        f"{S5REL}/stage5_joint_summary.json",
        f"{S5REL}/stage5_nominal_witnesses.tsv",
        f"{S5REL}/stage5_optimistic_witnesses.tsv",
        f"{S5REL}/stage5_parameter_region_summary.tsv",
        f"{S5REL}/stage5_focal_boundary_tests.tsv",
        f"{S5REL}/stage5_focal_boundary_tests.json",
        f"{S5REL}/stage5_baseline_endpoint_check.tsv",
        f"{S5REL}/stage5_baseline_endpoint_check.json",
        f"{S5REL}/stage5_predictions_vs_observations.tsv",
        f"{S5REL}/stage5_predictions_vs_observations.json",
        f"{S5REL}/stage5_validation.tsv",
        f"{S5REL}/stage5_validation.json",
        f"{S5REL}/stage5_checks.json",
        "docs/biological-plateau-stage5.md",
    ]
    code = [
        f"{S5REL}/evidence_register.py",
        f"{S5REL}/joint_feasibility.py",
        f"{S5REL}/predictions.py",
        f"{S5REL}/validation.py",
        f"{S5REL}/checks.py",
        f"{S5REL}/render_stage5_report.py",
        f"{S5REL}/make_evidence.py",
        f"{S5REL}/reproduce_all.sh",
    ]
    missing = [f for f in outputs + code if not os.path.isfile(os.path.join(REPO, f))]
    assert not missing, missing
    assert os.path.isfile(DISC), DISC
    dtxt = open(DISC).read()
    assert all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"])
    report = open(os.path.join(REPO, "docs/biological-plateau-stage5.md")).read()
    readme = open(os.path.join(REPO, f"{S5REL}/README.md")).read()
    for phrase in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "p_bg=0", "no empirical joint witness",
                   "model-relative", "ordinary", "suppressed", "uncalibrated", "unresolved", "frozen-GC",
                   "conditional", "not a biological validation", "0.01643", "|beta| <= 0.1", "conditional-slice",
                   "Schweiger", "Icelandic", "unresolved_nominal_witness_conservative_uncertainty", "nominal",
                   "unresolved_optimistic_uncertainty_conservative_exclusion", "optimistic", "aggregate coverage",
                   "3.5415e-6", "E23", "U_aggregate", "full-envelope", "full-envelope witnesses",
                   "combos 33, 49 and 83", "309 configurations", "common fraction", "empirical witness midpoint",
                   "Williams", "5.9e-6", "84.24%", "80.69%", "66.67%", "3,188", "2,912",
                   "42 rows", "mu*(2+f_copy)/3", "3.0840247365", "E24", "E25", "P15",
                   "339", "141", "57.14%", "59.55%", "E26", "Palamara", "passenger_check.py",
                   "DNMs/dnms.tsv", "2,895", "mu*[1-(1-f)*(2*p_bg-1)^2/3]",
                   "296", "123", "43", "unresolved_palamara_mu_aggregate_below_E05_lower_scope",
                   "manuscript-content.typ", "assumed", "3,176 converted SNP marker observations"]:
        assert phrase in report, phrase
    for phrase in ["0.9853552148", "0.464834", "0.855908", "7,607,199,763", "model-relative", "0.01643",
                   "conditional-slice", "Schweiger", "Icelandic", "nominal",
                   "unresolved_optimistic_uncertainty_conservative_exclusion", "aggregate coverage", "3.5415e-6",
                   "full-envelope", "combos33/49/83", "309 common-fraction", "Williams", "5.9e-6",
                   "84.24%/80.69%", "66.67%", "3,188", "2,912", "42/309", "E24", "E25", "P15",
                   "339/3,188", "57.14-59.55%", "57.14–59.55%", "E26", "Palamara", "passenger_check.py", "DNMs/dnms.tsv",
                   "296/2895", "123 calibrated", "43 outside both", "E06 GC-to-AT context is an assumed non-empirical sensitivity",
                   "manuscript-content.typ line915"]:
        assert phrase in readme, phrase

    reg = pd.read_csv(os.path.join(S5, "stage5_evidence_register.tsv"), sep="\t")
    regj = jload(os.path.join(S5, "stage5_evidence_register.json"))
    cal = pd.read_csv(os.path.join(S5, "stage5_calibration_summary.tsv"), sep="\t")
    js = jload(os.path.join(S5, "stage5_joint_summary.json"))
    fs = jload(os.path.join(S5, "stage5_focal_boundary_tests.json"))
    eps = jload(os.path.join(S5, "stage5_baseline_endpoint_check.json"))
    predj = jload(os.path.join(S5, "stage5_predictions_vs_observations.json"))
    val = jload(os.path.join(S5, "stage5_validation.json"))
    chk = jload(os.path.join(S5, "stage5_checks.json"))
    regions = pd.read_csv(os.path.join(S5, "stage5_parameter_region_summary.tsv"), sep="\t")
    p0all = regions[(regions.parameter_region == "all_90_grid_combinations") & (regions.background_suppression_label == "ordinary_neutral_unscaled") &
                    (regions.p_bg_label == "p_bg_0_audited_baseline") & (regions.envelope == "all_recovered")].iloc[0]
    p0rep = regions[(regions.parameter_region == "all_90_grid_combinations") & (regions.background_suppression_label == "ordinary_neutral_unscaled") &
                    (regions.p_bg_label == "p_bg_0_audited_baseline") & (regions.envelope == "representative")].iloc[0]
    calall = regions[(regions.parameter_region == "calibrated_delta_point_subset") & (regions.background_suppression_label == "ordinary_neutral_unscaled") &
                     (regions.p_bg_label == "p_bg_0_audited_baseline") & (regions.envelope == "all_recovered")].iloc[0]

    ev = dict(
        stage="biological_plateau_stage5",
        dialectic_run="d-20261229T121003-2056f532",
        discovery_note=DISC_REL,
        discovery_note_present=True,
        discovery_note_sha256=sha(DISC),
        discovery_headings=["## Findings", "## Surprises", "## Open questions"],
        commands=[
            "bash analysis/biological_plateau_stage5/reproduce_all.sh",
            "python3 analysis/biological_plateau_stage5/evidence_register.py",
            "python3 analysis/biological_plateau_stage5/joint_feasibility.py",
            "python3 analysis/biological_plateau_stage5/predictions.py",
            "python3 analysis/biological_plateau_stage5/validation.py",
            "python3 analysis/biological_plateau_stage5/checks.py",
            "python3 analysis/biological_plateau_stage5/render_stage5_report.py",
            "python3 analysis/biological_plateau_stage5/make_evidence.py"],
        reproduction_scope=(
            "reproduce_all.sh regenerates the evidence register, source manifest, calibration summary, joint-feasibility and focal-boundary tables, predictions table, validation/checks JSON, README and docs report and this evidence file. The required discoveries note is static dialectic state verified by SHA-256 and headings. clean_checkout_evidence.json is produced by a separate clean-archive check after commit and explicitly names the tested package commit."),
        source_manifest="analysis/biological_plateau_stage5/stage5_source_manifest.json",
        source_files_hashed=len(jload(os.path.join(S5, "stage5_source_manifest.json"))["source_files"]),
        code_files={f: sha(os.path.join(REPO, f)) for f in code},
        output_files={f: sha(os.path.join(REPO, f)) for f in outputs},
        deliverables={
            "D1_evidence_register_and_calibration": {
                "files": [f"{S5REL}/stage5_evidence_register.tsv", f"{S5REL}/stage5_evidence_register.json",
                          f"{S5REL}/stage5_calibration_summary.tsv", f"{S5REL}/stage5_calibration_summary.json",
                          f"{S5REL}/stage5_source_manifest.json"],
                "measurements": {
                    "evidence_rows": len(reg),
                    "source_files_sha256": len(jload(os.path.join(S5, "stage5_source_manifest.json"))["source_files"]),
                    "empirical_constraint_rows": int(reg.empirical_constraint.sum()),
                    "hypothetical_sensitivity_rows": int(reg.hypothetical_sensitivity_range.sum()),
                    "calibration_summary_rows": len(cal),
                    "evidence_classes": regj["summary"]["parameter_measurements_present"]}},
            "D2_joint_feasibility_focal_endpoint": {
                "files": [f"{S5REL}/stage5_joint_feasibility.tsv", f"{S5REL}/stage5_joint_summary.json",
                          f"{S5REL}/stage5_nominal_witnesses.tsv", f"{S5REL}/stage5_optimistic_witnesses.tsv",
                          f"{S5REL}/stage5_parameter_region_summary.tsv", f"{S5REL}/stage5_focal_boundary_tests.tsv",
                          f"{S5REL}/stage5_focal_boundary_tests.json", f"{S5REL}/stage5_baseline_endpoint_check.tsv",
                          f"{S5REL}/stage5_baseline_endpoint_check.json"],
                "measurements": {
                    "joint_rows": js["n_configuration_rows"],
                    "suppression_scales": js["suppression_scales"],
                    "baseline_min_required_gc": js["baseline_p_bg_0"]["recomputed_min_required_gc"],
                    "baseline_Stage4_BENCH": js["baseline_p_bg_0"]["baseline_BENCH_from_Stage4"],
                    "baseline_absolute_difference": js["baseline_p_bg_0"]["absolute_difference"],
                    "baseline_model_feasible_cases": js["baseline_p_bg_0"]["model_feasible_cases"],
                    "stage3_status_counts_preserved": js["baseline_p_bg_0"]["stage3_status_counts"],
                    "exact_endpoint_in_grid": js["empirical_census_endpoint_in_grid"],
                    "exact_endpoint_nc": js["empirical_census_endpoint_nc"],
                    "endpoint_scope": js["endpoint_scope"],
                    "dense_grid_points": js["dense_grid_points"],
                    "status_counts_all": js["status_counts_all_configurations"],
                    "ordinary_unscaled_neutral": js["ordinary_unscaled_neutral"],
                    "suppressed_background_alternatives": {k: js["suppressed_background_alternatives"][k] for k in
                        ["n_rows", "model_feasible_rows", "empirical_containment_witness_n", "any_empirical_containment_witness", "by_scale", "assessment"]},
                    "counterexample_fixed_f": js["counterexample_fixed_f"],
                    "unresolved_example_combo60_sw_g0.05_half": js["unresolved_example_combo60_sw_g0.05_half"],
                    "nominal_witness_conservative_uncertainty": js["nominal_witness_conservative_uncertainty"],
                    "optimistic_uncertainty_analysis": js["optimistic_uncertainty_analysis"],
                    "coverage_calibration_mapping": js["coverage_calibration_mapping"],
                    "williams_conversion_coverage_sensitivity": js["williams_conversion_coverage_sensitivity"],
                    "mu_aggregate_mapping": js["mu_aggregate_mapping"],
                    "palamara_2015_conversion_rate_assessment": js["palamara_2015_conversion_rate_assessment"],
                    "uncertainty_classification_statement": js["uncertainty_classification_statement"],
                    "plateau_criterion": js["plateau_criterion"],
                    "coupling_transfer_assumption": js["coupling_transfer_assumption"],
                    "model_feasible_rows": js["model_feasible_rows_n"],
                    "empirical_containment_witnesses": js["empirical_containment_witness_n"],
                    "any_empirical_witness": js["any_empirical_containment_witness"],
                    "p_bg0_ordinary_all_recovered_gap_range": [float(p0all.empirical_gap_min), float(p0all.empirical_gap_max)],
                    "p_bg0_ordinary_representative_gap_range": [float(p0rep.empirical_gap_min), float(p0rep.empirical_gap_max)],
                    "calibrated_subset_ordinary_model_feasible_per_group": int(calall.model_feasible_n),
                    "focal_benchmark_scope": fs["benchmark_scope"],
                    "focal_mixture_mapping": fs["focal_mixture_mapping"],
                    "focal_strict_inequality_note": fs["strict_inequality_note"],
                    "focal_constrained_breakpoints": fs["constrained_breakpoints"],
                    "focal_unconstrained_breakpoints": fs["unconstrained_breakpoints"],
                    "focal_strict_boundary_equality": fs["strict_boundary_equality_verified"],
                    "focal_strict_exclusion_at_equality_any": fs["strict_exclusion_at_equality_any"],
                    "focal_annotation_inferred": fs["focal_annotation_inferred"],
                    "focal_inferred_from_aggregate": fs["focal_composition_inferred_from_aggregate"],
                    "endpoint_thresholds": [eps["truncated_threshold"], eps["exact_endpoint_threshold"]],
                    "endpoint_shift": eps["endpoint_minus_truncated"]}},
            "D3_predictions_and_missing_measurements": {
                "files": [f"{S5REL}/stage5_predictions_vs_observations.tsv", f"{S5REL}/stage5_predictions_vs_observations.json"],
                "measurements": {
                    "prediction_rows": predj["n_rows"],
                    "status_counts": predj["status_counts"],
                    "observation_available_rows": predj["observation_available_rows"],
                    "observation_unavailable_rows": predj["observation_unavailable_rows"],
                    "independent_observation_rows": predj["independent_observation_rows"],
                    "calibration_source_rows": predj["calibration_source_rows"]}},
            "D4_tests_report_evidence_and_discovery": {
                "files": [f"{S5REL}/validation.py", f"{S5REL}/checks.py",
                          f"{S5REL}/stage5_validation.tsv", f"{S5REL}/stage5_validation.json",
                          f"{S5REL}/stage5_checks.json", "docs/biological-plateau-stage5.md",
                          f"{S5REL}/README.md", DISC_REL],
                "measurements": {"validation_checks": val["n_checks"],
                                 "headline_checks": chk["n_checks"],
                                 "all_validations_passed": val["all_validations_passed"],
                                 "all_checks_passed": chk["all_checks_passed"]}}},
        validation=dict(all_validations_passed=val["all_validations_passed"], n_checks=val["n_checks"]),
        checks=dict(all_checks_passed=chk["all_checks_passed"], n_checks=chk["n_checks"]),
        model_relative_scope=js["claim_scope"],
        unmatched_residual_limitation=js["unmatched_residual_limitation"])
    with open(os.path.join(S5, "stage5_evidence.json"), "w") as f:
        json.dump(ev, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps({"evidence_written": "stage5_evidence.json", "outputs_hashed": len(outputs),
                      "code_files_hashed": len(code), "validation_checks": val["n_checks"],
                      "headline_checks": chk["n_checks"]}, indent=2))

if __name__ == "__main__":
    main()
