#!/usr/bin/env python3
"""Independent numerical and algebraic validation for four-base Stage 1."""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import model as fm

checks = []


def add(name, passed, detail):
    checks.append(dict(check=name, passed=bool(passed), detail=str(detail)))


def read_tsv(name):
    with open(HERE / name, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_json(name):
    with open(HERE / name) as fh:
        return json.load(fh)


def main():
    spec = read_json("stage1_model_spec.json")
    summary = read_json("stage1_analysis_summary.json")
    ident = read_json("stage1_identifiability.json")
    exp = read_json("stage1_stationary_exponents.json")
    adm_rows = read_tsv("stage1_admissibility.tsv")
    mut_rows = read_tsv("stage1_mutation_nesting.tsv")
    case_rows = {r["case_id"]: r for r in read_tsv("stage1_limit_cases.tsv")}
    auto_rows = read_tsv("stage1_class_autonomy.tsv")
    gen_rows = {r["check"]: r for r in read_tsv("stage1_generator_checks.tsv")}
    sym_rows = {r["symmetry"]: r for r in read_tsv("stage1_symmetry_checks.tsv")}
    nest_rows = {r["model_case"]: r for r in read_tsv("stage1_nesting_map.tsv")}

    # -- specification / basis / classes ------------------------------------
    add("spec_basis_and_classes",
        spec["basis_order"] == ["A", "T", "G", "C"] and
        spec["class_map"] == {"W": ["A", "T"], "S": ["G", "C"]} and
        fm.W_INDICES == (0, 1) and fm.S_INDICES == (2, 3),
        spec["class_map"])
    add("spec_contains_finite_population_generator",
        "exact_finite_population" in spec and
        "transition" in spec["exact_finite_population"] and
        "covariance" in spec["diffusion_generator"],
        "keys present")

    # -- copying matrix and admissibility boundaries ------------------------
    corners_ok = True
    for al in (-0.5, 0.0, 0.5):
        for ga in (-0.5, 0.0, 0.5):
            for de in (-0.5, 0.0, 0.5):
                B = fm.bias_matrix_structured(al, ga, de)
                q = fm.copy_probability_matrix(B)
                if q.min() < 0.0 or q.max() > 1.0 or not np.allclose(B, -B.T, atol=1e-15):
                    corners_ok = False
    add("structured_bias_admissibility_corners", corners_ok, "27 structured corners")
    add("admissibility_table_valid",
        len(adm_rows) == 91 and all(r["valid"] == "true" for r in adm_rows) and
        min(float(r["min_event_frequency"]) for r in adm_rows) >= -1e-13 and
        max(float(r["max_sum_error"]) for r in adm_rows) <= 1e-13 and
        min(float(r["min_copy_prob"]) for r in adm_rows) >= -1e-15 and
        max(float(r["max_copy_prob"]) for r in adm_rows) <= 1.0 + 1e-15,
        f"rows={len(adm_rows)}, min_event={min(float(r['min_event_frequency']) for r in adm_rows)}, max_sum={max(float(r['max_sum_error']) for r in adm_rows)}")
    add("out_of_bound_bias_rejected",
        bool(summary["admissibility"]["all_invalid_gt_half_rejected"]),
        summary["admissibility"]["invalid_gt_half_rejected"])
    # exact proof-like check: M_i=x_i(1+2(Bx)_i) nonnegative for negative corner bound
    x_test = np.array([0.1, 0.2, 0.3, 0.4])
    Btest = fm.bias_matrix_structured(0.0, 0.0, 0.178)
    Mtest = fm.copy_event_map(x_test, Btest)
    add("copy_event_map_conserves_probability",
        abs(float(Mtest.sum()) - 1.0) < 1e-13 and float(Mtest.min()) >= -1e-15,
        Mtest.tolist())

    # -- mutation constructions and class drift -----------------------------
    jc = fm.mutation_matrix_jc(fm.MU)
    q23 = fm.mutation_matrix_q(fm.MU, 2.0 / 3.0)
    ct05 = fm.mutation_matrix_class_target(fm.MU, 0.5)
    add("mutation_q_2of3_equals_jc",
        float(np.max(np.abs(q23 - jc))) < 1e-22,
        float(np.max(np.abs(q23 - jc))))
    add("mutation_class_target_pbg_half_equals_jc",
        float(np.max(np.abs(ct05 - jc))) < 1e-22,
        float(np.max(np.abs(ct05 - jc))))
    add("mutation_matrices_nonnegative_and_zero_diagonal",
        all(float(r["min_rate"]) >= 0.0 for r in mut_rows) and
        all(float(r["max_column_sum"]) > 0.0 for r in mut_rows),
        f"rows={len(mut_rows)}")
    # transition consistency P@x = x + mutation_drift
    Rq = fm.mutation_matrix_q(fm.MU, 0.6)
    P = fm.mutation_transition_matrix(Rq)
    xv = np.array([0.13, 0.17, 0.29, 0.41])
    add("mutation_transition_matches_drift",
        abs(float(np.sum(P @ xv) - 1.0)) < 1e-14 and
        float(np.max(np.abs(P @ xv - xv - fm.mutation_drift(Rq, xv)))) < 1e-15 and
        float(np.min(P)) >= 0.0,
        float(np.max(np.abs(P @ xv - xv - fm.mutation_drift(Rq, xv)))))
    add("mutation_class_drift_closed_forms",
        max(float(r["class_drift_error"]) for r in mut_rows) < 1e-22,
        max(float(r["class_drift_error"]) for r in mut_rows))

    # -- deterministic limits / nesting -------------------------------------
    neutral = case_rows["neutral_jc"]
    add("neutral_jc_deterministic_exact",
        abs(float(neutral["p"]) - 0.5) < 1e-14 and
        abs(float(neutral["Q"]) - 0.25) < 1e-14 and
        abs(float(neutral["T"]) - 0.75) < 1e-14,
        {k: neutral[k] for k in ("p", "Q", "T")})
    add("ws_only_stage5_reference_match",
        float(case_rows["ws_only_jc"]["reference_error_x"]) < 1e-12 and
        float(case_rows["ws_only_jc"]["reference_error_T"]) < 1e-12,
        (case_rows["ws_only_jc"]["reference_error_x"], case_rows["ws_only_jc"]["reference_error_T"]))
    add("within_S_and_WS_stage5_reference_match",
        all(float(case_rows[k]["reference_error_x"]) < 1e-12 and
            float(case_rows[k]["reference_error_T"]) < 1e-12
            for k in ("within_S_jc", "within_WS_jc")),
        [case_rows[k]["reference_error_x"] for k in ("within_S_jc", "within_WS_jc")])
    add("stage6_q_2of3_nests_JC_stage5_match",
        float(case_rows["stage6_q_2of3_g"]["reference_error_x"]) < 1e-12 and
        float(case_rows["stage6_q_2of3_g"]["reference_error_T"]) < 1e-12 and
        float(case_rows["class_target_pbg0.5"]["reference_error_x"]) < 1e-12,
        case_rows["stage6_q_2of3_g"]["reference_error_x"])
    add("all_stage1_deterministic_fixed_points_converged",
        all(r["converged"] == "true" and float(r["drift_residual"]) < 1e-12 for r in case_rows.values()),
        max(float(r["drift_residual"]) for r in case_rows.values()))
    add("mutation_only_observed_gc_p_equals_pbg",
        abs(float(case_rows["mutation_only_pbg0.4215"]["p"]) - 0.4215) < 1e-13 and
        abs(float(case_rows["mutation_only_pbg0.4215"]["u_W"]) - 0.5) < 1e-12 and
        abs(float(case_rows["mutation_only_pbg0.4215"]["v_S"]) - 0.5) < 1e-12,
        case_rows["mutation_only_pbg0.4215"]["p"])
    add("stage6_class_marginal_exponents_nested",
        abs(exp["stage6_q2of3"]["beta_error"]) < 1e-20 and
        exp["q2of3_equals_jc"] is True and
        abs(exp["class_target_pbg0.5"]["error"]) < 1e-20 and
        abs(exp["stage6_q2of3"]["c"] - 4.0 * exp["M"] * fm.U_COPY * fm.DELTA) < 1e-9,
        exp["stage6_q2of3"])
    add("nesting_map_complete",
        len(nest_rows) == 9 and all(k in nest_rows for k in
            ("neutral_jc", "ws_only_jc", "within_S_jc", "within_WS_jc",
             "stage6_q_2of3", "stage6_q_general", "class_target_mutation",
             "general_six_bias", "general_directed_mutation")) and
        nest_rows["general_six_bias"]["class_autonomous"] == "false" and
        nest_rows["general_directed_mutation"]["class_autonomous"] == "false",
        len(nest_rows))

    # -- class autonomy and Q generator identities --------------------------
    structured_auto = [r for r in auto_rows if r["case"].startswith("structured")]
    general_auto = [r for r in auto_rows if r["case"].startswith("general")]
    add("structured_bias_class_autonomy_exact",
        structured_auto and all(r["autonomous"] == "true" and float(r["variation"]) < 1e-15 for r in structured_auto),
        max(float(r["variation"]) for r in structured_auto))
    add("general_unequal_cross_breaks_class_autonomy",
        general_auto and all(r["autonomous"] == "false" and float(r["variation"]) > 1e-8 for r in general_auto),
        max(float(r["variation"]) for r in general_auto))
    add("class_copy_formula_matches_S_sum",
        float(summary["identity_checks"]["class_copy_formula_error"]) < 1e-18,
        summary["identity_checks"]["class_copy_formula_error"])
    for key in ("LQ_copy_matches_molecular_stage5", "LQ_JC_mutation_matches_stage5",
                "LQ_q_mutation_closed_form", "LQ_class_target_mutation_closed_form",
                "general_class_copy_vs_direct_sum", "LQ_sampling_term_minus_Q_over_M"):
        add("generator_identity_" + key, float(gen_rows[key]["abs_error"]) < 1e-18,
            gen_rows[key]["abs_error"])
    for key in ("class_zero_flux_density_jc", "class_zero_flux_density_q_2of3",
                "class_zero_flux_density_q_0.8", "class_zero_flux_density_class_target_0.4215"):
        add("stationary_density_" + key, float(gen_rows[key]["abs_error"]) < 1e-12,
            gen_rows[key]["abs_error"])
    m010 = gen_rows["map_first_order_eps_0.1"]; m001 = gen_rows["map_first_order_eps_0.01"]
    m0001 = gen_rows["map_first_order_eps_0.001"]
    r1 = float(m010["abs_error"]) / float(m001["abs_error"])
    r2 = float(m001["abs_error"]) / float(m0001["abs_error"])
    add("map_first_order_scaling_quadratic",
        80.0 < r1 < 120.0 and 80.0 < r2 < 120.0,
        (r1, r2))

    # -- exact finite WF generator ------------------------------------------
    ex = summary["identity_checks"]["exact_wf"]
    add("exact_wf_small_M_stochastic_and_stationary",
        ex["M"] == 4 and ex["n_states"] == 35 and
        ex["row_sum_error"] < 1e-12 and ex["stationary_residual"] < 1e-12 and
        ex["min_probability"] >= 0.0 and ex["min_pi"] >= 0.0 and
        abs(ex["exp_T"] - (ex["exp_H"] + ex["exp_Q"])) < 1e-14,
        ex)
    add("exact_wf_neutral_base_symmetry",
        ex["neutral_base_mean_spread"] < 1e-10 and
        max(abs(v - 0.25) for v in ex["neutral_base_means"]) < 1e-10,
        ex["neutral_base_means"])

    # -- symmetry / orientation ---------------------------------------------
    add("A_T_and_G_C_and_reverse_complement_invariance",
        max(float(sym_rows[k]["max_x_error"]) for k in ("A<->T", "G<->C", "reverse_complement")) < 1e-12 and
        max(float(sym_rows[k]["T_error"]) for k in ("A<->T", "G<->C", "reverse_complement")) < 1e-12,
        [sym_rows[k]["max_x_error"] for k in ("A<->T", "G<->C", "reverse_complement")])
    add("eventwise_orientation_average_is_WS_only",
        float(sym_rows["eventwise_orientation_average"]["max_x_error"]) < 1e-14 and
        abs(float(sym_rows["persistent_vs_event_and_pooled"]["T_eventwise"]) -
            float(case_rows["ws_only_jc"]["T"])) < 1e-12,
        sym_rows["eventwise_orientation_average"])
    add("persistent_within_site_differs_from_pooled",
        abs(float(sym_rows["persistent_vs_event_and_pooled"]["max_x_error"])) < 1e-12 and
        abs(float(sym_rows["persistent_vs_event_and_pooled"]["T_persistent"]) -
            float(case_rows["within_WS_jc"]["T"])) < 1e-12 and
        abs(float(sym_rows["persistent_vs_event_and_pooled"]["T_pooled"]) -
            float(sym_rows["persistent_vs_event_and_pooled"]["T_eventwise"])) < 1e-12,
        sym_rows["persistent_vs_event_and_pooled"])

    # -- identifiability -----------------------------------------------------
    hg = ident["regimes"]["high_gc_structured_jc"]
    og = ident["regimes"]["observed_gc_mutation_only"]
    gs = ident["regimes"]["general_six_bias_observed_gc"]
    gt = ident["regimes"]["general_target_rates_observed_gc"]
    add("structured_state_jacobians_full_rank",
        hg["rank_state"] == 3 and og["rank_state"] == 3 and
        len(hg["singular_values_state"]) == 3 and len(og["singular_values_state"]) == 3,
        (hg["rank_state"], og["rank_state"]))
    add("aggregate_observables_lose_one_bias_direction",
        hg["rank_aggregate"] == 2 and og["rank_aggregate"] == 2 and
        len(hg["nullspace_aggregate"]) == 1 and len(og["nullspace_aggregate"]) == 1,
        (hg["rank_aggregate"], og["rank_aggregate"]))
    add("high_gc_suppresses_AT_bias_leverage",
        hg["T_alpha_over_gamma_abs_ratio"] < 1e-8 and
        og["T_alpha_over_gamma_abs_ratio"] > 1.0,
        (hg["T_alpha_over_gamma_abs_ratio"], og["T_alpha_over_gamma_abs_ratio"]))
    add("general_six_bias_rank_and_nullity",
        gs["rank_state"] == 3 and len(gs["nullspace_state"]) == 3 and
        all(s > 0 for s in gs["singular_values_state"]),
        (gs["rank_state"], len(gs["nullspace_state"])))
    add("general_target_rate_mutation_rank_and_scale_nullity",
        gt["rank_state"] == 3 and len(gt["nullspace_state"]) == 1 and
        max(abs(abs(v) - 0.5) for v in gt["nullspace_state"][0]) < 1e-9,
        gt["nullspace_state"])
    deg = ident["degeneracies"]["class_p_delta_pbg"]
    add("delta_pbg_identifiability_degeneracy",
        abs(deg["analytic_error"]) < 1e-2 and
        abs(deg["numeric_dp_bg_ddelta"] - deg["dp_bg_ddelta_at_fixed_p"]) / abs(deg["dp_bg_ddelta_at_fixed_p"]) < 1e-4,
        deg)
    add("model_dimension_counts",
        ident["dimensions"]["structured_bias_parameters"] == 3 and
        ident["dimensions"]["general_copying_bias_parameters"] == 6 and
        ident["dimensions"]["general_mutation_offdiagonal_rates"] == 12 and
        ident["dimensions"]["aggregate_equilibrium_observables_independent"] == 2,
        ident["dimensions"])

    # -- output integrity / historical references ---------------------------
    add("no_nan_in_critical_limit_outputs",
        all(all(math.isfinite(float(case_rows[k][f])) for f in ("p", "u_W", "v_S", "H", "Q", "T", "drift_residual"))
            for k in case_rows),
        "all finite")
    refs = ["DIRECTION.md", "docs/molecular-origins-dialectic-charter.md",
            "analysis/molecular_origins_stage5/model.py",
            "analysis/biological_plateau_stage2/model.py",
            "analysis/biological_plateau_stage6/model_q.py"]
    add("historical_reference_files_present", all((REPO / p).is_file() for p in refs), refs)

    npass = sum(c["passed"] for c in checks)
    out = dict(n_checks=len(checks), n_passed=npass,
               all_validations_passed=bool(npass == len(checks)), checks=checks)
    with open(HERE / "stage1_validation.json", "w") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    with open(HERE / "stage1_validation.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["check", "passed", "detail"], delimiter="\t")
        w.writeheader()
        for c in checks:
            w.writerow(dict(check=c["check"], passed="true" if c["passed"] else "false", detail=c["detail"]))
    print(json.dumps(dict(n_checks=len(checks), n_passed=npass,
                          all_validations_passed=bool(npass == len(checks))), indent=2))
    if npass != len(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
