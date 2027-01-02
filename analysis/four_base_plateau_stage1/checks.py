#!/usr/bin/env python3
"""Headline assertions for four-base plateau Stage 1."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
checks = []


def add(name, passed, detail):
    checks.append(dict(check=name, passed=bool(passed), detail=detail))


def read_tsv(name):
    with open(HERE / name, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    val = json.load(open(HERE / "stage1_validation.json"))
    summary = json.load(open(HERE / "stage1_analysis_summary.json"))
    ident = json.load(open(HERE / "stage1_identifiability.json"))
    exp = json.load(open(HERE / "stage1_stationary_exponents.json"))
    spec = json.load(open(HERE / "stage1_model_spec.json"))
    cases = {r["case_id"]: r for r in read_tsv("stage1_limit_cases.tsv")}
    nests = {r["model_case"]: r for r in read_tsv("stage1_nesting_map.tsv")}
    auto = read_tsv("stage1_class_autonomy.tsv")
    gen = {r["check"]: r for r in read_tsv("stage1_generator_checks.tsv")}
    mut = {r["mutation_case"]: r for r in read_tsv("stage1_mutation_nesting.tsv")}
    sym = {r["symmetry"]: r for r in read_tsv("stage1_symmetry_checks.tsv")}

    add("all_validations_pass",
        val["all_validations_passed"] and val["n_passed"] == val["n_checks"] == 117,
        (val["n_passed"], val["n_checks"]))
    add("model_spec_complete",
        spec["copy_preference"]["physical_bound"] == "|B[a,r]|<=1/2" and
        "stage6_q" in spec["mutation"] and "exact_finite_population" in spec,
        "spec keys")
    add("admissibility_91_corners_valid",
        summary["admissibility"]["stage1_corner_rows"] == 91 and
        summary["admissibility"]["all_invalid_gt_half_rejected"] and
        summary["admissibility"]["min_event_frequency"] >= -1e-13,
        summary["admissibility"])
    add("jc_q2of3_class_target_half_identity",
        float(mut["q_2of3"]["max_abs_diff_from_jc"]) < 1e-22 and
        float(mut["class_target_pbg0.5"]["max_abs_diff_from_jc"]) < 1e-22,
        (mut["q_2of3"]["max_abs_diff_from_jc"], mut["class_target_pbg0.5"]["max_abs_diff_from_jc"]))
    add("stage5_and_stage2_nesting_errors_sub_1e-12",
        max(float(cases[k]["reference_error_x"]) for k in
            ("neutral_jc", "ws_only_jc", "within_S_jc", "within_WS_jc", "stage6_q_2of3_g")) < 1e-12,
        max(float(cases[k]["reference_error_x"]) for k in
            ("neutral_jc", "ws_only_jc", "within_S_jc", "within_WS_jc", "stage6_q_2of3_g")))
    add("stage7_reference_totals_reproduced",
        abs(float(cases["ws_only_jc"]["T"]) - 0.50109423392968) < 5e-14 and
        abs(float(cases["within_S_jc"]["T"]) - 0.00328449977397) < 5e-14 and
        abs(float(cases["stage6_q_2of3_g"]["T"]) - 0.00607784885783) < 5e-14,
        {k: cases[k]["T"] for k in ("ws_only_jc", "within_S_jc", "stage6_q_2of3_g")})
    add("q2of3_class_exponents_match_stage2",
        exp["q2of3_equals_jc"] and abs(exp["stage6_q2of3"]["beta_error"]) < 1e-20 and
        abs(exp["class_target_pbg0.5"]["error"]) < 1e-20,
        exp["stage6_q2of3"])
    add("structured_class_autonomy_and_general_break",
        all(r["autonomous"] == "true" for r in auto if r["case"].startswith("structured")) and
        all(r["autonomous"] == "false" and float(r["variation"]) > 1e-8 for r in auto if r["case"].startswith("general")),
        [(r["case"], r["autonomous"], r["variation"]) for r in auto if r["case"].startswith("general")])
    add("Q_generator_identities_exact",
        float(gen["LQ_copy_matches_molecular_stage5"]["abs_error"]) < 1e-18 and
        float(gen["LQ_JC_mutation_matches_stage5"]["abs_error"]) < 1e-18 and
        float(gen["LQ_q_mutation_closed_form"]["abs_error"]) < 1e-20 and
        float(gen["LQ_class_target_mutation_closed_form"]["abs_error"]) < 1e-20 and
        float(gen["LQ_sampling_term_minus_Q_over_M"]["abs_error"]) < 1e-24,
        [gen[k]["abs_error"] for k in ("LQ_copy_matches_molecular_stage5", "LQ_JC_mutation_matches_stage5",
                                      "LQ_q_mutation_closed_form", "LQ_class_target_mutation_closed_form")])
    add("stationary_density_zero_flux_pass",
        max(float(gen[k]["abs_error"]) for k in
            ("class_zero_flux_density_jc", "class_zero_flux_density_q_2of3",
             "class_zero_flux_density_q_0.8", "class_zero_flux_density_class_target_0.4215")) < 1e-12,
        "zero flux residual")
    add("first_order_map_quadratic_scaling",
        float(gen["map_first_order_eps_0.1"]["abs_error"]) > float(gen["map_first_order_eps_0.01"]["abs_error"]) >
        float(gen["map_first_order_eps_0.001"]["abs_error"]) and
        float(gen["map_first_order_eps_0.1"]["abs_error"]) < 1e-6,
        [gen[k]["abs_error"] for k in ("map_first_order_eps_0.1", "map_first_order_eps_0.01", "map_first_order_eps_0.001")])
    ex = summary["identity_checks"]["exact_wf"]
    add("exact_small_M_generator_validated",
        ex["n_states"] == 35 and ex["row_sum_error"] < 1e-12 and
        ex["stationary_residual"] < 1e-12 and ex["neutral_base_mean_spread"] < 1e-10,
        ex)
    add("symmetry_and_orientation_invariance",
        max(float(sym[k]["max_x_error"]) for k in ("A<->T", "G<->C", "reverse_complement")) < 1e-12 and
        abs(float(sym["persistent_vs_event_and_pooled"]["T_persistent"]) - float(cases["within_WS_jc"]["T"])) < 1e-12 and
        abs(float(sym["persistent_vs_event_and_pooled"]["T_eventwise"]) - float(cases["ws_only_jc"]["T"])) < 1e-12,
        sym["persistent_vs_event_and_pooled"])
    add("identifiability_ranks_and_degeneracy",
        ident["regimes"]["high_gc_structured_jc"]["rank_state"] == 3 and
        ident["regimes"]["high_gc_structured_jc"]["rank_aggregate"] == 2 and
        ident["regimes"]["observed_gc_within_biases"]["rank_state"] == 3 and
        ident["regimes"]["observed_gc_within_biases"]["rank_aggregate"] == 2 and
        ident["regimes"]["observed_gc_mutation_only"]["rank_state"] == 3 and
        ident["regimes"]["observed_gc_mutation_only"]["rank_aggregate"] == 1 and
        len(ident["regimes"]["observed_gc_mutation_only"]["nullspace_aggregate"]) == 2 and
        ident["regimes"]["general_six_bias_observed_gc"]["rank_state"] == 3 and
        len(ident["regimes"]["general_six_bias_observed_gc"]["nullspace_state"]) == 3 and
        ident["regimes"]["general_target_rates_observed_gc"]["rank_state"] == 3 and
        len(ident["regimes"]["general_target_rates_observed_gc"]["nullspace_state"]) == 1,
        ident["dimensions"])
    add("AT_bias_leverage_depends_on_GC_occupancy",
        ident["regimes"]["high_gc_structured_jc"]["T_alpha_over_gamma_abs_ratio"] < 1e-8 and
        ident["regimes"]["observed_gc_within_biases"]["T_alpha_over_gamma_abs_ratio"] > 1.0 and
        ident["regimes"]["observed_gc_mutation_only"]["T_alpha_over_gamma_abs_ratio"] is None,
        (ident["regimes"]["high_gc_structured_jc"]["T_alpha_over_gamma_abs_ratio"],
         ident["regimes"]["observed_gc_within_biases"]["T_alpha_over_gamma_abs_ratio"],
         ident["regimes"]["observed_gc_mutation_only"]["T_sensitivity_alpha"],
         ident["regimes"]["observed_gc_mutation_only"]["T_sensitivity_gamma"]))
    add("delta_pbg_exact_degeneracy_verified",
        abs(ident["degeneracies"]["class_p_delta_pbg"]["analytic_error"]) < 1e-2,
        ident["degeneracies"]["class_p_delta_pbg"])
    add("auditor_nearly_reducible_directed_and_boundary_cases",
        bool(summary["boundary_checks"]["invalid_U_rejected"].get("jc_mu_1.5_fixed_point",False)) and
        bool(summary["boundary_checks"]["all_invalid_U_rejected"]) and
        any("q=0_delta=.178" == r["case"] and json.loads(r["flags"])["class_stationary_nonunique"]
            for r in summary["boundary_checks"]["cases"]),
        summary["boundary_checks"]["invalid_U_rejected"])
    add("nesting_map_has_general_strict_extensions",
        len(nests) == 11 and nests["general_six_bias"]["class_autonomous"] == "false" and
        nests["general_directed_mutation"]["class_autonomous"] == "false" and
        nests["switching_molecular_stage6_7"]["class_autonomous"] == "true" and
        nests["switching_biological_stage6_q"]["class_autonomous"] == "true",
        len(nests))

    bchk = summary.get("boundary_checks", {})
    add("directed_mutation_and_boundaries_verified",
        bool(bchk.get("all_invalid_U_rejected")) and
        bool(bchk.get("all_boundary_finite")) and len(bchk.get("cases", [])) == 12 and
        any("u_W_undefined" in str(r["flags"]) for r in bchk.get("cases", [])) and
        any(r["case"] == "q=0_delta=.178" and json.loads(r["flags"]).get("class_stationary_nonunique") is True
            for r in bchk.get("cases", [])),
        (len(bchk.get("cases", [])), bchk.get("all_invalid_U_rejected")))
    schk = summary.get("switching_checks", {})
    add("switching_generator_and_nesting_verified",
        bool(schk.get("all_passed")) and len(schk.get("rows", [])) == 16 and
        float(schk.get("spectral_stage6_max_error", 1)) < 1e-9 and
        float(schk.get("static_stage5_error", 1)) < 1e-7 and
        float(schk.get("fast_neutral_error", 1)) < 1e-7 and
        float(schk.get("q_stage6_switching_error", 1)) < 1e-9 and
        float(schk.get("q_stage6_static_error", 1)) < 1e-9 and
        float(schk.get("q_stage6_high_Nc_error", 1)) < 1e-5 and
        float(schk.get("equal_sign_static_error", 1)) < 1e-12 and
        float(schk.get("zero_coverage_static_error", 1)) < 1e-12,
        (schk.get("spectral_stage6_max_error"), schk.get("q_stage6_switching_error"),
         schk.get("q_stage6_static_error"), schk.get("q_stage6_high_Nc_error")))
    mixsub = ident["mixture_constraints"]["observable_subsets"]
    add("mixture_constraints_leave_unidentifiable_directions",
        mixsub["p_agg_and_T_agg"]["rank"] == 2 and mixsub["p_agg_and_T_agg"]["nullity"] == 4 and
        mixsub["p_agg_H_agg_T_agg"]["nullity"] == 3 and
        abs(ident["regimes"]["high_gc_structured_jc"]["T_alpha_over_gamma_abs_ratio"] - 7.3167916543e-12) < 1e-20,
        {k: (v["rank"], v["nullity"]) for k, v in mixsub.items()})

    npass = sum(c["passed"] for c in checks)
    out = dict(n_checks=len(checks), n_passed=npass,
               all_checks_passed=bool(npass == len(checks)), checks=checks)
    with open(HERE / "stage1_checks.json", "w") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps(dict(n_checks=len(checks), n_passed=npass,
                          all_checks_passed=bool(npass == len(checks))), indent=2))
    if npass != len(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
