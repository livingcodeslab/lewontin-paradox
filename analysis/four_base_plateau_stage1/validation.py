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
        len(nest_rows) == 11 and all(k in nest_rows for k in
            ("neutral_jc", "ws_only_jc", "within_S_jc", "within_WS_jc",
             "stage6_q_2of3", "stage6_q_general", "class_target_mutation",
             "general_six_bias", "general_directed_mutation",
             "switching_molecular_stage6_7", "switching_biological_stage6_q")) and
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
    wb = ident["regimes"]["observed_gc_within_biases"]
    og = ident["regimes"]["observed_gc_mutation_only"]
    gs = ident["regimes"]["general_six_bias_observed_gc"]
    gt = ident["regimes"]["general_target_rates_observed_gc"]
    add("structured_state_jacobians_full_rank",
        hg["rank_state"] == 3 and wb["rank_state"] == 3 and og["rank_state"] == 3 and
        len(hg["singular_values_state"]) == 3 and len(wb["singular_values_state"]) == 3 and
        len(og["singular_values_state"]) == 3,
        (hg["rank_state"], wb["rank_state"], og["rank_state"]))
    add("aggregate_observables_lose_bias_directions",
        hg["rank_aggregate"] == 2 and wb["rank_aggregate"] == 2 and
        len(hg["nullspace_aggregate"]) == 1 and len(wb["nullspace_aggregate"]) == 1 and
        og["rank_aggregate"] == 1 and len(og["nullspace_aggregate"]) == 2,
        (hg["rank_aggregate"], wb["rank_aggregate"], og["rank_aggregate"],
         len(og["nullspace_aggregate"])))
    add("high_gc_suppresses_AT_bias_leverage",
        hg["T_alpha_over_gamma_abs_ratio"] < 1e-8 and
        wb["T_alpha_over_gamma_abs_ratio"] > 1.0 and
        og["T_alpha_over_gamma_abs_ratio"] is None and
        abs(og["T_sensitivity_alpha"]) < 1e-25 and abs(og["T_sensitivity_gamma"]) < 1e-25,
        (hg["T_alpha_over_gamma_abs_ratio"], wb["T_alpha_over_gamma_abs_ratio"],
         og["T_sensitivity_alpha"], og["T_sensitivity_gamma"]))
    add("general_six_bias_rank_and_nullity",
        gs["rank_state"] == 3 and len(gs["nullspace_state"]) == 3 and
        all(s > 0 for s in gs["singular_values_state"]),
        (gs["rank_state"], len(gs["nullspace_state"])))
    theta_norm = np.array([1.7774230027831066e-09, 1.7774230027831066e-09,
                           1.2950454549232142e-09, 1.2950454549232142e-09], float)
    theta_norm = theta_norm / np.linalg.norm(theta_norm)
    null_t = np.abs(np.asarray(gt["nullspace_state"][0], float))
    null_t = null_t / np.linalg.norm(null_t)
    add("general_target_rate_mutation_rank_and_scale_nullity",
        gt["rank_state"] == 3 and len(gt["nullspace_state"]) == 1 and
        float(np.max(np.abs(null_t - theta_norm))) < 1e-8,
        (gt["nullspace_state"], theta_norm.tolist()))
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

    # -- auditor rework regressions: directed mutation, boundaries, switching, implicit ID, strict JSON
    Rdir = np.array([[0.0, 0.02, 0.005, 0.01],
                     [0.03, 0.0, 0.02, 0.005],
                     [0.01, 0.04, 0.0, 0.03],
                     [0.02, 0.01, 0.04, 0.0]], float)
    rdir = fm.deterministic_fixed_point(fm.bias_matrix_general(), Rdir, 0.02)
    Pdir = fm.mutation_transition_matrix(Rdir)
    vals_eig, vecs_eig = np.linalg.eig(Pdir)
    idx_eig = int(np.argmin(np.abs(vals_eig - 1.0)))
    xdir = np.real(vecs_eig[:, idx_eig]); xdir = xdir / xdir.sum()
    add("general_directed_mutation_equilibrium_exact",
        rdir["method"] == "mutation_linear_stationary" and
        float(np.max(np.abs(np.asarray(rdir["x"]) - xdir))) < 1e-12 and
        abs(fm.diversity_metrics(rdir["x"])["T"] - fm.diversity_metrics(xdir)["T"]) < 1e-12 and
        rdir["relative_residual"] < 1e-12,
        (rdir["method"], float(np.max(np.abs(np.asarray(rdir["x"]) - xdir))), rdir["relative_residual"]))
    Raud = np.zeros((4, 4), float)
    Raud[2, 0] = 4e-9; Raud[0, 2] = 4e-9       # A<->G
    Raud[3, 1] = 4e-9; Raud[1, 3] = 4e-9       # T<->C
    Raud[1, 0] = 1e-17; Raud[0, 1] = 9e-17     # A->T / T->A
    Raud[3, 2] = 1e-17; Raud[2, 3] = 9e-17     # G->C / C->G
    raud = fm.deterministic_fixed_point(fm.bias_matrix_general(), Raud, 0.0)
    xaud = np.array([0.45, 0.05, 0.45, 0.05])
    add("auditor_nearly_reducible_directed_mutation_exact",
        raud["method"] == "mutation_linear_stationary" and
        float(np.max(np.abs(np.asarray(raud["x"]) - xaud))) < 1e-12 and
        abs(fm.diversity_metrics(raud["x"])["T"] - 0.59) < 1e-12 and
        raud["relative_residual"] < 1e-12 and raud["converged"],
        (raud["x"], fm.diversity_metrics(raud["x"])["T"], raud["relative_residual"]))
    Raud2 = np.zeros((4, 4), float)
    Raud2[1, 0] = 5e-10; Raud2[0, 1] = 4.5e-9
    Raud2[3, 2] = 5e-10; Raud2[2, 3] = 4.5e-9
    Raud2[3, 1] = 1e-17; Raud2[0, 2] = 1e-17
    raud2 = fm.deterministic_fixed_point(fm.bias_matrix_general(), Raud2, 0.0)
    maud2 = fm.diversity_metrics(raud2["x"])
    add("auditor_directed_mutation_rel_tolerance_exact",
        raud2["method"] == "mutation_linear_stationary" and
        abs(maud2["p"] - 0.1) < 1e-8 and abs(maud2["T"] - 0.3276) < 1e-8 and
        raud2["relative_residual"] < 1e-12 and raud2["converged"],
        (raud2["x"], maud2["p"], maud2["T"], raud2["relative_residual"]))
    rdir_copy = fm.deterministic_fixed_point(fm.bias_matrix_structured(0.05, fm.DELTA, fm.DELTA), Rdir, 0.02)
    add("general_directed_mutation_with_copying_uses_full_solver",
        str(rdir_copy["method"]).startswith("numeric_") and rdir_copy["converged"] and
        rdir_copy["relative_residual"] < 1e-10,
        (rdir_copy["method"], rdir_copy["relative_residual"]))
    B_aud = fm.bias_matrix_structured(0.05, 0.05, 0.0)
    r_aud = fm.deterministic_fixed_point(B_aud, Raud2, fm.U_COPY)
    m_aud = fm.diversity_metrics(r_aud["x"])
    add("auditor_directed_mutation_with_copying_exact",
        abs(m_aud["p"] - 0.0006949138695994) < 1e-12 and
        abs(m_aud["T"] - 0.002650680049724) < 1e-12 and r_aud["converged"],
        (m_aud["p"], m_aud["T"], r_aud["method"]))
    states_m4, P_m4 = fm.exact_wf_transition(4, fm.bias_matrix_general(), Raud2, 0.0)
    pi_m4 = fm.stationary_distribution(P_m4)
    meanp_m4 = float(sum(prob * (s[2] + s[3]) / 4.0 for s, prob in zip(states_m4, pi_m4)))
    add("auditor_finite_M_stationary_mean_GC",
        abs(meanp_m4 - 0.1) < 1e-10 and
        float(np.max(np.abs(P_m4.T @ pi_m4 - pi_m4))) < 1e-12 and
        float(np.max(np.abs(P_m4.sum(axis=1) - 1.0))) < 1e-12,
        (meanp_m4, float(np.max(np.abs(P_m4.T @ pi_m4 - pi_m4)))))
    for q_tiny in (1e-12, 1e-13):
        rq_tiny = fm.deterministic_fixed_point(B_aud, fm.mutation_matrix_q(fm.MU, q_tiny), fm.U_COPY)
        add(f"auditor_positive_q_tiny_{q_tiny:g}_symmetric_p",
            abs(rq_tiny["p"] - 0.5) < 1e-12 and not rq_tiny["flags"]["class_stationary_nonunique"],
            (rq_tiny["p"], rq_tiny["flags"]))

    bnd = read_tsv("stage1_boundary_cases.tsv")
    add("boundary_cases_finite_and_converged",
        len(bnd) == 12 and all(all(math.isfinite(float(r[k])) for k in ("p", "u_W", "v_S", "H", "Q", "T")) and
                              r["converged"] == "true" and float(r["relative_residual"]) < 1e-12 for r in bnd),
        len(bnd))
    bmap = {r["case"]: r for r in bnd}
    add("boundary_q_zero_and_class_endpoints_flags",
        json.loads(bmap["q=0_delta=0"]["flags"])["class_stationary_nonunique"] is True and
        json.loads(bmap["q=0_delta=.178"]["flags"])["class_stationary_nonunique"] is True and
        json.loads(bmap["class_target_pbg=0_delta=0"]["flags"])["boundary_class"] is True and
        json.loads(bmap["class_target_pbg=1_delta=0"]["flags"])["boundary_class"] is True and
        float(bmap["q=1e-9_delta=.178"]["p"]) > 0.999999 and
        float(bmap["q=1e-7_delta=.178"]["p"]) > 0.999999,
        {k: bmap[k]["flags"] for k in ("q=0_delta=0", "q=0_delta=.178", "class_target_pbg=0_delta=0", "class_target_pbg=1_delta=0")})
    add("auditor_interior_grid_root_not_skipped",
        abs(float(bmap["class_target_pbg0_gamma.05_scalar_root_on_grid"]["p"]) - 0.995) < 1e-10 and
        abs(float(bmap["class_target_pbg0_gamma.05_scalar_root_on_grid"]["T"]) - 0.0099625) < 1e-10,
        bmap["class_target_pbg0_gamma.05_scalar_root_on_grid"])
    add("auditor_boundary_adjacent_stable_root",
        abs(float(bmap["class_target_pbg0_alpha_gamma.05_boundary_adjacent"]["p"]) - 0.0045) < 1e-9 and
        abs(float(bmap["class_target_pbg0_alpha_gamma.05_boundary_adjacent"]["T"]) - 0.0167063) < 1e-6,
        bmap["class_target_pbg0_alpha_gamma.05_boundary_adjacent"])
    Urej = summary["boundary_checks"]["invalid_U_rejected"]
    add("coverage_and_mutation_rate_admissibility_rejected",
        summary["boundary_checks"]["all_invalid_U_rejected"] and len(Urej) == 19 and all(Urej.values()),
        Urej)

    swrows = {r["check"]: r for r in read_tsv("stage1_switching_checks.tsv")}
    add("switching_all_checks_passed",
        len(swrows) == 16 and all(r["passed"] == "true" for r in swrows.values()),
        {k: r["abs_error"] for k, r in swrows.items()})
    qsw = fm.reduced_p1_switching_Q_spectral(1.0e8, 0.05, 1.0, N=128)
    beta_b = 2.0 * fm.M_OVER_NC * 1.0e8 * fm.MU / 3.0
    q_neutral_b = float(beta_b / (2.0 * beta_b + 1.0))
    add("switching_fast_limit_independent_recompute",
        abs(qsw - q_neutral_b) < 1e-7 and
        fm.switching_transition_probability(0.0) == 0.0 and
        abs(fm.switching_transition_probability(100.0) - 0.5) < 1e-30 and
        abs(fm.switching_generator_Q([0.11,0.23,0.31,0.35], 1,
                                     *fm.switching_bias_pair_stage6(0.05),
                                     fm.mutation_matrix_jc(fm.MU), fm.U_COPY, 2e7, 1e-6) -
            fm.generator_Q([0.11,0.23,0.31,0.35], fm.switching_bias_pair_stage6(0.05)[0],
                           fm.mutation_matrix_jc(fm.MU), fm.U_COPY, 2e7)) < 1e-22,
        (qsw, q_neutral_b))
    add("switching_nests_molecular_stages6_7_and_biological_stage6",
        float(swrows["fixed_p_switching_spectral_matches_molecular_stage6"]["abs_error"]) < 1e-9 and
        float(swrows["switching_slow_limit_matches_molecular_stage5"]["abs_error"]) < 1e-7 and
        float(swrows["switching_fast_limit_matches_neutral_W_S_only"]["abs_error"]) < 1e-7 and
        float(swrows["q_spectrum_switching_matches_biological_stage6"]["abs_error"]) < 1e-9 and
        float(swrows["q_spectrum_static_matches_biological_stage6"]["abs_error"]) < 1e-9 and
        float(swrows["jc_static_p1_matches_molecular_stage5"]["abs_error"]) < 1e-12 and
        float(swrows["q_spectrum_switching_high_Nc_independent"]["abs_error"]) < 1e-5 and
        float(swrows["switching_equal_sign_matrices_are_static"]["abs_error"]) < 1e-12 and
        float(swrows["switching_zero_coverage_static_limit_finite"]["abs_error"]) < 1e-12 and
        swrows["class_drift_independent_of_sign"]["passed"] == "true" and
        float(swrows["exact_wf_switching_chain_stochastic_stationary"]["abs_error"]) < 1e-12,
        {k: swrows[k]["abs_error"] for k in ("fixed_p_switching_spectral_matches_molecular_stage6",
                                             "q_spectrum_switching_matches_biological_stage6",
                                             "q_spectrum_static_matches_biological_stage6")})

    # implicit derivative and mixture identifiability
    rec = fm.structured_implicit_jacobian(fm.DELTA, 0.05, 0.05, mutation="jc")
    ratio_rec = abs(rec["J_agg"][3, 1] / rec["J_agg"][3, 2])
    add("implicit_high_gc_leverage_recomputed",
        hg["derivative_method"] == "implicit_chain_rule" and
        abs(hg["T_alpha_over_gamma_abs_ratio"] - ratio_rec) < 1e-20 and
        7.0e-12 < ratio_rec < 7.7e-12,
        (hg["T_alpha_over_gamma_abs_ratio"], ratio_rec))
    mixsub = ident["mixture_constraints"]["observable_subsets"]
    add("mixture_constraint_identifiability_ranks",
        mixsub["p_agg_only"]["rank"] == 1 and mixsub["p_agg_only"]["nullity"] == 5 and
        mixsub["p_agg_and_T_agg"]["rank"] == 2 and mixsub["p_agg_and_T_agg"]["nullity"] == 4 and
        mixsub["p_agg_H_agg_T_agg"]["rank"] == 3 and mixsub["p_agg_H_agg_T_agg"]["nullity"] == 3 and
        mixsub["p_agg_H_agg_Q_agg_T_agg"]["rank"] == 3 and mixsub["p_agg_H_agg_Q_agg_T_agg"]["nullity"] == 3,
        {k: (v["rank"], v["nullity"]) for k, v in mixsub.items()})
    # additional auditor boundary-switch/admissibility checks
    Bsw_p, Bsw_m = fm.switching_bias_pair_stage6(0.05)
    Rsw_q = fm.mutation_matrix_q(fm.MU, 0.9)
    q_pos = fm.reduced_fixed_p_telegraph_Q(1e11, Bsw_p, Bsw_m, Rsw_q, fm.U_COPY,
                                           p=0.998, lam=1e-8, Nseg=128)["Q"]
    q_neg = fm.reduced_fixed_p_telegraph_Q(1e11, Bsw_m, Bsw_p, Rsw_q, fm.U_COPY,
                                           p=0.998, lam=1e-8, Nseg=128)["Q"]
    q_tinyq = fm.reduced_p1_switching_Q_spectral(1e8, 0.05, 1e-8, p=1.0,
                                                 mu=fm.MU, U=fm.U_COPY, q=0.999999999)
    add("auditor_switching_layer_swap_and_small_q_positive",
        abs(q_pos - q_neg) < 1e-12 and abs(q_pos - 0.022710407448163827) < 1e-9 and
        np.isfinite(q_tinyq) and q_tinyq >= 0.0,
        (q_pos, q_neg, q_tinyq))
    invalid_ok = True
    for fn in [
        lambda: fm.mutation_matrix_q(1.5, 0.9),
        lambda: fm.q_class_stationary_exponents(1e7, -1.0, 0.8),
        lambda: fm.class_target_stationary_exponents(1e7, fm.MU, 1.1),
        lambda: fm.q_class_stationary_exponents(1e7, fm.MU, -0.1),
        lambda: fm.static_fixed_p_q_Q_exact(1e8, 0.05, 0.0, 0.9),
        lambda: fm.reduced_p1_switching_Q_spectral(1e8, 0.05, 1e-8, p=1.1),
        lambda: fm.deterministic_map([0.25]*4, fm.bias_matrix_structured(0.6, 0.1, 0.1),
                                     fm.mutation_matrix_jc(fm.MU), fm.U_COPY),
    ]:
        try:
            fn(); invalid_ok = False
        except Exception:
            pass
    add("auditor_admissibility_validation_complete", invalid_ok, "all invalid inputs rejected")

    # latest auditor regressions
    bmap_latest = {r["case"]: r for r in bnd}
    add("auditor_boundary_pbg1e-14_gamma1e-15",
        abs(float(bmap_latest["class_target_pbg1e-14_gamma1e-15_delta=.178"]["v_S"]) - 0.9980432401) < 1e-8 and
        abs(float(bmap_latest["class_target_pbg1e-14_gamma1e-15_delta=.178"]["T"]) - 0.0082680779) < 1e-8,
        bmap_latest["class_target_pbg1e-14_gamma1e-15_delta=.178"])
    add("auditor_boundary_pbg1e-14_symmetric_v",
        abs(float(bmap_latest["class_target_pbg1e-14_delta=.178_symmetric"]["v_S"]) - 0.5) < 1e-12 and
        abs(float(bmap_latest["class_target_pbg1e-14_delta=.178_symmetric"]["T"]) - 0.50218846) < 1e-7,
        bmap_latest["class_target_pbg1e-14_delta=.178_symmetric"])
    add("auditor_pbg0_within_S_degeneracy_flagged",
        json.loads(bmap_latest["class_target_pbg=0_delta=.178"]["flags"]).get("v_S_nonunique") is True,
        bmap_latest["class_target_pbg=0_delta=.178"])
    # M=11 exact finite-state neutrality through GTH fallback (>300 states)
    rq11 = fm.mutation_matrix_q(fm.MU, 1e-9)
    states11, P11 = fm.exact_wf_transition(11, fm.bias_matrix_general(), rq11, 0.0)
    pi11 = fm.stationary_distribution(P11)
    meanp11 = float(sum(prob * (s[2] + s[3]) / 11.0 for s, prob in zip(states11, pi11)))
    add("auditor_M11_stationary_symmetric_mean_GC",
        len(states11) == 364 and abs(meanp11 - 0.5) < 1e-10 and
        float(np.max(np.abs(P11.T @ pi11 - pi11))) < 1e-12,
        (len(states11), meanp11))
    # q=1 zero copying bias: symmetric incoming mutation makes both within coords unique
    r_q1 = fm.deterministic_fixed_point(fm.bias_matrix_general(),
                                        fm.mutation_matrix_q(fm.MU, 1.0), fm.U_COPY)
    add("auditor_q1_zero_bias_within_coords_unique",
        r_q1["flags"]["u_W_nonunique"] is False and r_q1["flags"]["v_S_nonunique"] is False and
        abs(r_q1["p"] - 0.5) < 1e-12 and abs(r_q1["u_W"] - 0.5) < 1e-12 and abs(r_q1["v_S"] - 0.5) < 1e-12,
        r_q1)
    # general directional mutation fixation boundary (A,T,C -> G)
    Rd = np.zeros((4, 4)); Rd[2, :3] = fm.MU; Rd[2, 2] = 0.0
    rd = fm.deterministic_fixed_point(fm.bias_matrix_structured(.05, .05, .178), Rd, fm.U_COPY)
    add("auditor_directional_mutation_fixation_G",
        bool(np.allclose(rd["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12)) and bool(rd["converged"]),
        rd)
    # M=8 exact finite-state neutrality (high-precision >120-state path)
    rq8 = fm.mutation_matrix_q(fm.MU, 1e-9)
    states8, P8 = fm.exact_wf_transition(8, fm.bias_matrix_general(), rq8, 0.0)
    pi8 = fm.stationary_distribution(P8)
    meanp8 = float(sum(prob * (s[2] + s[3]) / 8.0 for s, prob in zip(states8, pi8)))
    add("auditor_M8_stationary_symmetric_mean_GC",
        len(states8) == 165 and abs(meanp8 - 0.5) < 1e-10 and
        float(np.max(np.abs(P8.T @ pi8 - pi8))) < 1e-12,
        (len(states8), meanp8))
    # switching small-beta nonnegative and g=0 high-Nc neutral limit
    Bswp, Bswm = fm.switching_bias_pair_stage6(0.05)
    Rsw_small = fm.mutation_matrix_q(fm.MU, 0.999999999)
    q_small = fm.reduced_fixed_p_telegraph_Q(1e8, Bswp, Bswm, Rsw_small,
                                             fm.U_COPY, p=1.0, lam=1e-6)["Q"]
    q_g0 = fm.reduced_p1_switching_Q_spectral(1e11, 0.0, 1e-8, p=0.998,
                                              mu=fm.MU, U=fm.U_COPY, q=0.9)
    bS_g0 = 0.2e11 * fm.MU * (2.0 * 0.998 * 0.1 + 0.9 * 0.002)
    q_tiny2 = fm.reduced_fixed_p_telegraph_Q(
        1e9, Bswp, Bswm, fm.mutation_matrix_q(fm.MU, 1.0 - 1e-10),
        fm.U_COPY, p=1.0, lam=1e-5)["Q"]
    add("auditor_switching_small_beta_nonnegative_and_g0_limit",
        np.isfinite(q_small) and q_small >= 0.0 and
        np.isfinite(q_tiny2) and q_tiny2 >= 0.0 and
        abs(q_g0 - bS_g0 / (2.0 * bS_g0 + 1.0)) < 1e-12,
        (q_small, q_tiny2, q_g0, bS_g0 / (2.0 * bS_g0 + 1.0)))
    add("auditor_switching_independent_highNc_check",
        float(swrows["q_spectrum_switching_high_Nc_independent"]["abs_error"]) < 1e-5,
        swrows["q_spectrum_switching_high_Nc_independent"])
    # latest auditor regressions: tiny gamma must not be dropped as zero bias
    R_issue1 = np.zeros((4, 4))
    R_issue1[2, 0] = fm.MU; R_issue1[2, 1] = fm.MU
    R_issue1[0, 2] = fm.MU / 1000.0; R_issue1[1, 2] = fm.MU / 1000.0
    R_issue1[2, 3] = 1e-23; R_issue1[3, 2] = 1e-23
    B_issue1 = fm.bias_matrix_structured(0.0, 1e-15, 0.0)
    r_issue1 = fm.deterministic_fixed_point(B_issue1, R_issue1, fm.U_COPY)
    T_issue1 = fm.diversity_metrics(r_issue1["x"])["T"]
    add("auditor_issue1_tiny_gamma_copying_preserved",
        abs(T_issue1 - 0.005250012771998446) < 1e-10 and r_issue1["converged"] and
        r_issue1["method"] != "mutation_linear_stationary",
        (T_issue1, r_issue1["method"], r_issue1["relative_residual"]))
    # reducible/transient state ordering independence
    R_issue2 = np.zeros((4, 4))
    R_issue2[0, 2] = fm.MU; R_issue2[1, 3] = fm.MU
    R_issue2[0, 1] = 1e-17; R_issue2[1, 0] = 1e-17
    states_i2, P_i2 = fm.exact_wf_transition(11, fm.bias_matrix_general(), R_issue2, 0.0)
    pi_i2 = fm.stationary_distribution(P_i2)
    means_i2 = np.array([sum(pr * s[i] / 11.0 for s, pr in zip(states_i2, pi_i2)) for i in range(4)])
    rngp = np.random.default_rng(7)
    perm = rngp.permutation(P_i2.shape[0])
    P_perm = P_i2[np.ix_(perm, perm)]
    pi_perm = fm.stationary_distribution(P_perm)
    pi_back = np.empty_like(pi_perm); pi_back[perm] = pi_perm
    means_back = np.array([sum(pr * s[i] / 11.0 for s, pr in zip(states_i2, pi_back)) for i in range(4)])
    add("auditor_issue2_reducible_stationary_order_independent",
        np.allclose(means_i2, [0.5, 0.5, 0.0, 0.0], atol=1e-12) and
        np.allclose(means_back, means_i2, atol=1e-12) and
        float(np.max(np.abs(P_i2.T @ pi_i2 - pi_i2))) < 1e-12,
        (means_i2.tolist(), means_back.tolist()))
    # switching high-order spectral convergence point
    Bp_i3, Bm_i3 = fm.switching_bias_pair_stage6(0.178)
    Rq_i3 = fm.mutation_matrix_q(fm.MU, 0.9)
    Q_i3 = fm.reduced_fixed_p_telegraph_Q(
        3e9, Bp_i3, Bm_i3, Rq_i3, 5e-5, p=1.0, lam=1.8e-7)["Q"]
    add("auditor_issue3_switching_adaptive_spectral_order",
        abs(Q_i3 - 0.01659016039843675) < 2e-7,
        Q_i3)
    # admissibility and boundary flags
    r_i4 = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178),
        fm.mutation_matrix_q(fm.MU, 1e-10), fm.U_COPY)
    def raises(f):
        try:
            f(); return False
        except Exception:
            return True
    Bbad_i4 = np.zeros((4, 4)); Bbad_i4[2, 0] = 2.0; Bbad_i4[0, 2] = -2.0
    invalid_ok = all([
        raises(lambda: fm.mutation_matrix_target_rates([np.nan, 1.0, 1.0, 1.0])),
        raises(lambda: fm.mutation_matrix_q(np.nan, 0.5)),
        raises(lambda: fm.mutation_matrix_jc(np.nan)),
        raises(lambda: fm.generator_Q([0.25] * 4, Bbad_i4, fm.mutation_matrix_jc(1e-9), 1e-6, 1.0)),
        raises(lambda: fm.generator_Q([0.25] * 4, fm.bias_matrix_general(), fm.mutation_matrix_jc(1e-9), 1e-6, -1.0)),
    ])
    add("auditor_issue4_admissibility_and_q_boundary_flags",
        r_i4["flags"]["boundary_class"] is False and
        r_i4["flags"]["class_stationary_nonunique"] is False and
        invalid_ok,
        (r_i4["p"], r_i4["flags"], invalid_ok))
    # latest auditor round: unequal cross-class biases must not use structured solver
    B_u = fm.bias_matrix_general(.178, -4e-13, -4e-13, 4e-13, 4e-13, .178)
    r_u = fm.deterministic_fixed_point(B_u, fm.mutation_matrix_q(fm.MU, 1e-12), fm.U_COPY)
    m_u = fm.diversity_metrics(r_u["x"])
    add("auditor_unequal_cross_bias_full_solver",
        fm.is_structured_bias(B_u) is False and r_u["converged"] and
        abs(r_u["p"] - 0.9976894465301669) < 1e-8 and
        abs(m_u["T"] - 0.007884334652173489) < 1e-8 and
        r_u["method"] != "structured_decoupled",
        (r_u["p"], m_u["T"], r_u["method"]))
    # latest auditor round: high-census fast-switching generator consistency
    Bp_hi, Bm_hi = fm.switching_bias_pair_stage6(0.178)
    Rjc_hi = fm.mutation_matrix_jc(fm.MU)
    q_hi = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_hi, Bm_hi, Rjc_hi, fm.U_COPY, p=1.0, lam=1.0)
    add("auditor_high_census_switching_generator_lower_bound",
        abs(q_hi["Q"] - 0.49979991) < 1e-7 and q_hi["Q"] >= 0.49979895 and
        q_hi["Q"] <= 0.50002,
        q_hi)
    # latest auditor round: directional mutation stationary support and q symmetry
    R_dir = np.zeros((4, 4)); R_dir[0, 2] = fm.MU; R_dir[1, 3] = fm.MU
    r_dir = fm.deterministic_fixed_point(fm.bias_matrix_general(), R_dir, fm.U_COPY)
    r_q12 = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178),
        fm.mutation_matrix_q(fm.MU, 1e-12), fm.U_COPY)
    r_q13 = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178),
        fm.mutation_matrix_q(fm.MU, 1e-13), fm.U_COPY)
    add("auditor_directional_linear_support_and_q_tiny_flags",
        abs(r_dir["p"]) < 1e-12 and abs(r_dir["u_W"] - 0.5) < 1e-12 and
        np.allclose(r_dir["x"], [0.5, 0.5, 0.0, 0.0], atol=1e-12) and
        r_dir["flags"]["boundary_class"] is True and
        r_dir["flags"]["v_S_undefined"] is True and
        r_dir["flags"]["u_W_undefined"] is False and
        r_dir["flags"]["u_W_nonunique"] is True and
        abs(r_q12["u_W"] - 0.5) < 1e-12 and not r_q12["flags"]["boundary_class"] and
        abs(r_q13["u_W"] - 0.5) < 1e-12 and not r_q13["flags"]["boundary_class"],
        (r_dir["x"].tolist(), r_dir["flags"], r_q12["u_W"], r_q13["flags"]))
    # latest auditor round: negative M and negative off-diagonal rates rejected
    def raises4(f):
        try:
            f(); return False
        except Exception:
            return True
    Rneg = np.zeros((4, 4)); Rneg[2, 0] = -1e-19
    add("auditor_negative_M_and_rate_rejection",
        all([
            raises4(lambda: fm.diffusion_covariance([0.25] * 4, -1.0)),
            raises4(lambda: fm.class_target_stationary_exponents(-1.0, fm.MU, 0.5)),
            raises4(lambda: fm.q_class_stationary_exponents(-1.0, fm.MU, 0.5)),
            raises4(lambda: fm.mutation_matrix_general(Rneg)),
        ]),
        "negative M and negative off-diagonal rate all rejected")
    # latest auditor round: fast high-census switching for q=.9 and continuity
    Bp_l, Bm_l = fm.switching_bias_pair_stage6(0.178)
    q_l9 = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_l, Bm_l, fm.mutation_matrix_q(fm.MU, 0.9), fm.U_COPY,
        p=1.0, lam=1.0)["Q"]
    q_l23 = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_l, Bm_l, fm.mutation_matrix_q(fm.MU, 2.0 / 3.0), fm.U_COPY,
        p=1.0, lam=1.0)["Q"]
    q_lnear = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_l, Bm_l, fm.mutation_matrix_q(fm.MU, 2.0 / 3.0 + 1e-10), fm.U_COPY,
        p=1.0, lam=1.0)["Q"]
    add("auditor_high_census_q09_coupled_and_continuity",
        abs(q_l9 - 0.49933513) < 1e-7 and q_l9 >= 0.49933161 and
        abs(q_lnear - q_l23) < 1e-9,
        (q_l9, q_l23, q_lnear))
    # latest auditor round: tiny-beta negative Q regression
    q_negtest = fm.reduced_fixed_p_telegraph_Q(
        1e9, Bp_l, Bm_l, fm.mutation_matrix_q(fm.MU, 0.99999999), fm.U_COPY,
        p=1.0, lam=1e-8)["Q"]
    add("auditor_tiny_beta_nonnegative_moment_scale",
        np.isfinite(q_negtest) and q_negtest > 0.0 and
        abs(q_negtest - 1.84348e-8) < 1e-11,
        q_negtest)
    # latest auditor round: directed slow-rate exact symmetric equilibrium
    R_slow = np.zeros((4, 4))
    R_slow[1, 0] = fm.MU / 1000.0; R_slow[3, 2] = fm.MU / 1000.0
    R_slow[0, 1] = fm.MU; R_slow[2, 3] = fm.MU
    R_slow[3, 1] = 1e-25; R_slow[1, 3] = 1e-25
    r_slow = fm.deterministic_fixed_point(fm.bias_matrix_general(), R_slow, fm.U_COPY)
    m_slow = fm.diversity_metrics(r_slow["x"])
    add("auditor_directed_tiny_rates_symmetric_equilibrium",
        abs(r_slow["p"] - 0.5) < 1e-12 and abs(m_slow["T"] - 0.500998002996) < 1e-10 and
        r_slow["converged"] and r_slow["relative_residual"] < 1e-16,
        (r_slow["p"], m_slow["T"], r_slow["relative_residual"]))
    # latest auditor round: high-order normalized recurrence target and metadata
    Bp_h, Bm_h = fm.switching_bias_pair_stage6(0.5)
    res_h = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_h, Bm_h, fm.mutation_matrix_q(fm.MU, 0.99999), 0.01,
        p=1.0, lam=0.00016)
    add("auditor_high_order_moment_recurrence_target",
        abs(float(res_h["Q"]) - 0.01648083) < 1e-7 and
        float(res_h["Q"]) >= 0.0 and
        res_h["method"] == "jacobi_moment_recurrence",
        (res_h["Q"], res_h["method"], res_h["N"]))
    add("auditor_switching_method_metadata_provenance",
        int(res_h["N"]) >= 1200001 and int(res_h["N"]) != 160,
        (res_h["method"], res_h["N"]))
    # latest auditor round: G/C/T -> A directional boundary continuum
    R_gca = np.zeros((4, 4)); R_gca[0, 2] = fm.MU
    R_gca[0, 3] = fm.MU; R_gca[0, 1] = fm.MU
    r_gca = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_gca, fm.U_COPY)
    T_gca = fm.diversity_metrics(r_gca["x"])["T"]
    add("auditor_boundary_GC_A_directional_continuum",
        bool(r_gca["flags"]["v_S_nonunique"]) and
        0.00328450 <= T_gca <= 0.50164090,
        (T_gca, r_gca["flags"]))
    # latest auditor round: A,T,C->G fixation G must not inherit undefined-coordinate flags
    R_atcg = np.zeros((4, 4))
    R_atcg[2, 0] = fm.MU; R_atcg[2, 1] = fm.MU; R_atcg[2, 3] = fm.MU
    r_atcg = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_atcg, fm.U_COPY)
    add("auditor_fixation_G_no_false_nonunique",
        np.allclose(r_atcg["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12) and
        r_atcg["flags"]["v_S_nonunique"] is False and
        r_atcg["flags"]["u_W_nonunique"] is False and
        r_atcg["flags"]["u_W_undefined"] is True and
        r_atcg["flags"]["boundary_class"] is True,
        (r_atcg["x"].tolist(), r_atcg["flags"]))
    # latest auditor round: same GC mean but different stationary diversity
    R_rates = np.zeros((4, 4))
    R_rates[0, 2] = R_rates[2, 0] = fm.MU / 4.0
    R_rates[1, 3] = R_rates[3, 1] = fm.MU / 100.0
    r_rates = fm.deterministic_fixed_point(
        fm.bias_matrix_general(), R_rates, fm.U_COPY)
    dists_rates = fm._terminal_class_p_distributions(
        fm.bias_matrix_general(), R_rates, fm.U_COPY)
    R_eq = np.zeros((4, 4))
    R_eq[0, 2] = R_eq[2, 0] = fm.MU; R_eq[1, 3] = R_eq[3, 1] = fm.MU
    r_eq = fm.deterministic_fixed_point(fm.bias_matrix_general(), R_eq, fm.U_COPY)
    M_diff = fm.M_OVER_NC * 1e8
    b1 = 2.0 * M_diff * (fm.MU / 4.0)
    b2 = 2.0 * M_diff * (fm.MU / 100.0)
    T1 = b1 / (2.0 * b1 + 1.0); T2 = b2 / (2.0 * b2 + 1.0)
    add("auditor_stationary_distribution_not_only_mean",
        r_rates["flags"]["class_stationary_nonunique"] is True and
        r_eq["flags"]["class_stationary_nonunique"] is False and
        abs(T1 - 0.042198) < 1e-6 and abs(T2 - 0.001837) < 1e-6 and
        (T1 > 0.01643) != (T2 > 0.01643),
        (r_rates["flags"], r_eq["flags"], T1, T2))
    # latest auditor round: tiny positive switching rate never rounds to zero
    p_flip_tiny = fm.switching_transition_probability(1e-17)
    states_fl, P_fl = fm.exact_wf_switching_transition(
        4, fm.switching_bias_pair_stage6(0.05, delta=0.1)[0],
        fm.switching_bias_pair_stage6(0.05, delta=0.1)[1],
        fm.mutation_matrix_jc(0.01), 0.02, 1e-17)
    add("auditor_tiny_positive_flip_probability",
        p_flip_tiny > 0.0 and abs(p_flip_tiny - 1e-17) < 1e-30 and
        float(np.max(P_fl[:len(states_fl), len(states_fl):])) > 0.0 and
        float(np.max(P_fl[len(states_fl):, :len(states_fl)])) > 0.0,
        p_flip_tiny)
    # latest auditor round: TSV switching order provenance no stale N=128
    swdetail = json.loads(swrows["fixed_p_switching_spectral_matches_molecular_stage6"]["detail"])
    add("auditor_switching_tsv_order_provenance",
        all(int(o["N"]) >= 256 and o["method"] == "jacobi_moment_recurrence"
            for o in swdetail["orders"]),
        swdetail["orders"])
    # latest auditor round: fixation G unique with inactive-coordinate flags clear
    R_fixG = np.zeros((4, 4))
    R_fixG[2, 0] = fm.MU; R_fixG[2, 1] = fm.MU
    R_fixG[0, 3] = 4.722e-9
    B_fixG = fm.bias_matrix_structured(0.0, -0.0003, 0.001)
    r_fixG = fm.deterministic_fixed_point(B_fixG, R_fixG, fm.U_COPY)
    m_fixG = fm.diversity_metrics(r_fixG["x"])
    add("auditor_fixation_G_no_stale_residual_or_nonunique",
        np.allclose(r_fixG["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12) and
        abs(m_fixG["T"]) < 1e-14 and r_fixG["residual"] < 1e-14 and r_fixG["converged"] and
        r_fixG["flags"]["v_S_nonunique"] is False and r_fixG["flags"]["u_W_nonunique"] is False and
        r_fixG["flags"]["boundary_class"] is True,
        (r_fixG["x"].tolist(), m_fixG["T"], r_fixG["residual"], r_fixG["flags"]))
    # latest auditor round: exact discrete fast-switching differs from averaged bias
    M_fs = 4
    Bp_fs, Bm_fs = fm.switching_bias_pair_stage6(0.5, delta=fm.DELTA)
    R_fs = fm.mutation_matrix_jc(0.01)
    states_fs, P_fs = fm.exact_wf_switching_transition(M_fs, Bp_fs, Bm_fs, R_fs, 1.0, 100.0)
    pi_fs = fm.stationary_distribution(P_fs)
    nfs = len(states_fs)
    Q_fs_sw = sum(pr * fm.diversity_metrics(np.asarray(s, float) / M_fs)["Q"]
                  for s, pr in zip(states_fs, pi_fs[:nfs])) + \
               sum(pr * fm.diversity_metrics(np.asarray(s, float) / M_fs)["Q"]
                   for s, pr in zip(states_fs, pi_fs[nfs:]))
    states_avg, P_avg = fm.exact_wf_transition(
        M_fs, 0.5 * (Bp_fs + Bm_fs), R_fs, 1.0)
    pi_avg = fm.stationary_distribution(P_avg)
    Q_fs_avg = sum(pr * fm.diversity_metrics(np.asarray(s, float) / M_fs)["Q"]
                   for s, pr in zip(states_avg, pi_avg))
    from pathlib import Path as _Path
    spec_txt = (_Path(__file__).resolve().parent / "stage1_model_spec.json").read_text().lower()
    add("auditor_fast_switching_limit_qualified",
        abs(Q_fs_sw - 0.0127441617) < 1e-7 and
        abs(Q_fs_avg - 0.0185449922) < 1e-7 and
        "diffusion limit only" in spec_txt and "generally differ" in spec_txt,
        (Q_fs_sw, Q_fs_avg))
    # latest auditor round: missed equilibrium continuum (A,G over T,C)
    B_cont = fm.bias_matrix_general(.178, 0.0, .178, -.178, 0.0, .178)
    R_cont = np.zeros((4, 4))
    R_cont[1, 0] = R_cont[3, 0] = R_cont[1, 2] = R_cont[3, 2] = fm.MU / 2.0
    R_cont[3, 1] = R_cont[1, 3] = fm.MU
    r_cont = fm.deterministic_fixed_point(B_cont, R_cont, fm.U_COPY)
    B_cont_rc = fm.reverse_complement_bias(B_cont)
    R_cont_rc = np.zeros((4, 4)); perm = fm.REVCOMP_PERM
    for i in range(4):
        for j in range(4):
            if R_cont[i, j] != 0.0:
                R_cont_rc[perm[i], perm[j]] = R_cont[i, j]
    r_cont_rc = fm.deterministic_fixed_point(B_cont_rc, R_cont_rc, fm.U_COPY)
    add("auditor_equilibrium_continuum_detected",
        r_cont["flags"]["u_W_nonunique"] is True and
        r_cont["flags"]["v_S_nonunique"] is True and
        r_cont_rc["flags"]["u_W_nonunique"] is True and
        r_cont_rc["flags"]["v_S_nonunique"] is True and
        0.0 <= fm.diversity_metrics(r_cont["x"])["T"] <= 0.502 and
        0.0 <= fm.diversity_metrics(r_cont_rc["x"])["T"] <= 0.502,
        (fm.diversity_metrics(r_cont["x"])["T"],
         fm.diversity_metrics(r_cont_rc["x"])["T"], r_cont["flags"]))
    # latest auditor round: weak C->G must not fake a boundary continuum
    R_wg = np.zeros((4, 4))
    R_wg[2, 0] = fm.MU; R_wg[2, 1] = fm.MU; R_wg[2, 3] = 1e-18
    r_wg = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_wg, fm.U_COPY)
    add("auditor_weak_C_to_G_fixation_integrity",
        np.allclose(r_wg["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12) and
        fm.diversity_metrics(r_wg["x"])["T"] == 0.0 and
        r_wg["residual"] < 1e-14 and r_wg["converged"] and
        r_wg["flags"]["v_S_nonunique"] is False and
        r_wg["flags"]["u_W_nonunique"] is False,
        (r_wg["x"].tolist(), r_wg["residual"], r_wg["flags"]))
    # latest auditor round: U=0 ignores inactive copying diagnostics
    R_u0 = np.zeros((4, 4))
    R_u0[0, 2] = R_u0[2, 0] = fm.MU
    R_u0[1, 3] = R_u0[3, 1] = fm.MU
    u0_flags = []
    for Bv in (fm.bias_matrix_general(), fm.bias_matrix_structured(.1, .2, .3),
               fm.bias_matrix_general(.178, -4e-13, -4e-13, 4e-13, 4e-13, .178)):
        u0_flags.append(fm.deterministic_fixed_point(Bv, R_u0, 0.0)["flags"]["class_stationary_nonunique"])
    add("auditor_U0_inactive_copying_invariance",
        all(v is False for v in u0_flags),
        u0_flags)
    # latest auditor round: multistability reporting and x0 selection
    B_ms = fm.bias_matrix_general(.178, 0.0, .005, -.005, 0.0, .014)
    R_ms = fm.mutation_matrix_q(fm.MU, .005)
    r_ms = fm.deterministic_fixed_point(B_ms, R_ms, fm.U_COPY)
    Ts_ms = sorted(float(fm.diversity_metrics(np.asarray(x))["T"]) for x in r_ms["stable_equilibria"])
    x0_second = np.asarray(r_ms["stable_equilibria"][1], float)
    r_ms_x0 = fm.deterministic_fixed_point(B_ms, R_ms, fm.U_COPY, x0=x0_second)
    add("auditor_multistability_reported_and_x0_honored",
        r_ms["flags"]["multiple_stable_equilibria"] is True and
        r_ms["n_stable_equilibria"] == 2 and
        r_ms_x0["n_stable_equilibria"] == 2 and
        abs(Ts_ms[0] - 0.009648) < 1e-5 and abs(Ts_ms[1] - 0.056021) < 1e-5 and
        abs(fm.diversity_metrics(r_ms_x0["x"])["T"] - Ts_ms[1]) < 1e-6,
        (Ts_ms, fm.diversity_metrics(r_ms_x0["x"])["T"], r_ms["flags"]))
    # latest auditor round: boundary continuum with C absent but p varying
    B_bc = fm.bias_matrix_general(.178, 0.0, .178, -.178, 0.0, .178)
    R_bc = np.zeros((4, 4))
    R_bc[1, 0] = fm.MU; R_bc[1, 2] = fm.MU; R_bc[1, 3] = fm.MU
    r_bc = fm.deterministic_fixed_point(B_bc, R_bc, fm.U_COPY)
    T_bc = fm.diversity_metrics(r_bc["x"])["T"]
    add("auditor_boundary_face_continuum_uW_flag",
        r_bc["flags"]["u_W_nonunique"] is True and
        r_bc["flags"]["class_stationary_nonunique"] is False and
        int(r_bc.get("n_stable_equilibria", 0)) == 0 and
        r_bc["flags"]["multiple_stable_equilibria"] is False and
        0.003284 <= T_bc <= 0.501641,
        (T_bc, r_bc["flags"], r_bc.get("n_stable_equilibria")))
    # latest auditor round: parity-reduced recurrence accuracy
    Bp_pr, Bm_pr = fm.switching_bias_pair_stage6(0.178)
    q_pr = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_pr, Bm_pr, fm.mutation_matrix_q(fm.MU, 0.99999905), fm.U_COPY,
        p=1.0, lam=1e4)
    add("auditor_parity_reduced_switching_convergence",
        abs(float(q_pr["Q"]) - 0.01692034) < 1e-7 and
        float(q_pr["Q"]) >= 0.0165412 and
        q_pr["method"] == "jacobi_moment_recurrence",
        (q_pr["Q"], q_pr["method"], q_pr["N"]))
    # latest auditor round: exact stationary x0 preserved on continuum
    c_x0 = fm.MU / (2.0 * fm.U_COPY * 0.178)
    t_x0 = 0.006
    x0_exact = np.array([t_x0 * (1.0 - c_x0), c_x0,
                         (1.0 - t_x0) * (1.0 - c_x0), 0.0])
    r_x0 = fm.deterministic_fixed_point(B_bc, R_bc, fm.U_COPY, x0=x0_exact)
    T_x0 = fm.diversity_metrics(r_x0["x"])["T"]
    add("auditor_x0_stationary_continuum_preserved",
        abs(T_x0 - 0.015173288) < 1e-7 and
        abs(float(fm.diversity_metrics(x0_exact)["T"]) - T_x0) < 1e-12 and
        r_x0["residual"] < 1e-18 and
        r_x0["flags"]["class_stationary_nonunique"] is False and
        r_x0["flags"]["u_W_nonunique"] is True and
        r_x0["flags"]["u_W_nonunique"] == r_bc["flags"]["u_W_nonunique"],
        (T_x0, r_x0["residual"], r_x0["flags"], r_bc["flags"]))
    # latest auditor round: committed general_unequal_cross x0 deduplication
    B_gu = fm.bias_matrix_general(0.05, -0.08, -0.12, -0.12, -0.08, 0.178)
    R_gu = fm.mutation_matrix_jc(fm.MU)
    r_gu = fm.deterministic_fixed_point(B_gu, R_gu, fm.U_COPY)
    r_gu_x0 = fm.deterministic_fixed_point(B_gu, R_gu, fm.U_COPY, x0=r_gu["x"])
    add("auditor_committed_equilibrium_x0_no_duplicate",
        r_gu["n_stable_equilibria"] == 1 and
        r_gu_x0["n_stable_equilibria"] == 1 and
        np.max(np.abs(r_gu_x0["x"] - r_gu["x"])) == 0.0,
        (r_gu["n_stable_equilibria"], r_gu_x0["n_stable_equilibria"]))
    # latest auditor round: preserve stationary x0 at absorbing boundaries
    B_st = fm.bias_matrix_structured(0.0, 0.0, 0.178)
    R_gtc = np.zeros((4, 4)); R_gtc[2, 0] = fm.MU; R_gtc[3, 1] = fm.MU
    r_gfix = fm.deterministic_fixed_point(B_st, R_gtc, fm.U_COPY, x0=[0.0, 0.0, 1.0, 0.0])
    R_q0 = fm.mutation_matrix_q(fm.MU, 0.0)
    r_wonly = fm.deterministic_fixed_point(B_st, R_q0, fm.U_COPY, x0=[0.5, 0.5, 0.0, 0.0])
    add("auditor_stationary_x0_absorbing_preserved",
        np.allclose(r_gfix["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12) and
        abs(fm.diversity_metrics(r_gfix["x"])["T"]) < 1e-14 and
        np.allclose(r_wonly["x"], [0.5, 0.5, 0.0, 0.0], atol=1e-12) and
        abs(fm.diversity_metrics(r_wonly["x"])["T"] - 0.5) < 1e-12,
        (fm.diversity_metrics(r_gfix["x"])["T"],
         fm.diversity_metrics(r_wonly["x"])["T"]))
    # latest auditor round: weak C->G x0 cannot be mistaken for stationarity
    R_weakg = np.zeros((4, 4))
    R_weakg[2, 0] = fm.MU; R_weakg[2, 1] = fm.MU; R_weakg[2, 3] = 1e-20
    r_weakg = fm.deterministic_fixed_point(
        B_st, R_weakg, fm.U_COPY, x0=[0.0, 0.0, 0.5, 0.5])
    add("auditor_weak_mutation_not_stationary_x0",
        np.allclose(r_weakg["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12) and
        abs(fm.diversity_metrics(r_weakg["x"])["T"]) < 1e-14 and
        r_weakg["residual"] < 1e-14,
        (r_weakg["x"].tolist(), fm.diversity_metrics(r_weakg["x"])["T"], r_weakg["residual"]))
    # latest auditor round: nesting map qualification for class-target mutation
    B_nest = fm.bias_matrix_structured(0.05, 0.05, 0.0)
    R_nest = fm.mutation_matrix_class_target(fm.MU, 0.4215)
    T_nest = fm.diversity_metrics(fm.deterministic_fixed_point(B_nest, R_nest, fm.U_COPY)["x"])["T"]
    T_mutonly = fm.diversity_metrics(fm.deterministic_fixed_point(
        fm.bias_matrix_general(), R_nest, fm.U_COPY)["x"])["T"]
    from pathlib import Path as _Path2
    nesting_tsv = (_Path2(__file__).resolve().parent / "stage1_nesting_map.tsv").read_text()
    add("auditor_nesting_claim_corrected",
        abs(T_nest - 0.495363) < 1e-5 and abs(T_mutonly - 0.743838) < 1e-5 and
        ("class-marginal" in nesting_tsv or "class marginal" in nesting_tsv) and
        "delta=0 suffices" in nesting_tsv and "inactive within-class biases" in nesting_tsv,
        (T_nest, T_mutonly))
    # latest auditor round: weak x0 directional force and pbg=0 continuum flag
    B_sym = fm.bias_matrix_structured(0.0, 0.0, 0.178)
    R_pbg14 = fm.mutation_matrix_class_target(fm.MU, 1e-14)
    r_sym14 = fm.deterministic_fixed_point(B_sym, R_pbg14, fm.U_COPY)
    B_gam = fm.bias_matrix_structured(0.0, 1e-15, 0.178)
    r_gam_x0 = fm.deterministic_fixed_point(B_gam, R_pbg14, fm.U_COPY, x0=r_sym14["x"])
    T_gam_x0 = fm.diversity_metrics(r_gam_x0["x"])["T"]
    R_pbg0 = fm.mutation_matrix_class_target(fm.MU, 0.0)
    r_pbg0 = fm.deterministic_fixed_point(B_sym, R_pbg0, fm.U_COPY)
    p_pbg0 = r_pbg0["p"]
    x0_pbg0 = np.array([(1 - p_pbg0) * 0.5, (1 - p_pbg0) * 0.5, p_pbg0 * 0.2, p_pbg0 * 0.8])
    r_pbg0_x0 = fm.deterministic_fixed_point(B_sym, R_pbg0, fm.U_COPY, x0=x0_pbg0)
    add("auditor_weak_gamma_x0_not_masked_and_pbg0_continuum_flag",
        abs(T_gam_x0 - 0.008268078) < 1e-7 and r_gam_x0["converged"] and
        r_pbg0_x0["flags"]["v_S_nonunique"] is True and
        abs(r_pbg0_x0["v_S"] - 0.2) < 1e-10,
        (T_gam_x0, r_gam_x0["method"], r_pbg0_x0["flags"], r_pbg0_x0["v_S"]))
    # latest auditor round: slow 1e-19 mutation is not a zero eigen-continuum
    R_slow19 = np.zeros((4, 4))
    R_slow19[0, 2] = R_slow19[2, 0] = fm.MU
    R_slow19[1, 3] = R_slow19[3, 1] = fm.MU
    R_slow19[0, 1] = R_slow19[1, 0] = 1e-19
    R_slow19[2, 3] = R_slow19[3, 2] = 1e-19
    r_s19 = fm.deterministic_fixed_point(B_sym, R_slow19, fm.U_COPY)
    r_s19_x0 = fm.deterministic_fixed_point(
        B_sym, R_slow19, fm.U_COPY, x0=[0.5, 0.5, 0.0, 0.0])
    T_s19 = fm.diversity_metrics(r_s19["x"])["T"]
    add("auditor_slow_mutation_strict_stability_and_init_consistency",
        r_s19["flags"]["u_W_nonunique"] is False and
        r_s19["flags"]["v_S_nonunique"] is False and
        r_s19["n_stable_equilibria"] == 1 and
        abs(T_s19 - 0.50163955) < 1e-6 and
        abs(fm.diversity_metrics(r_s19_x0["x"])["T"] - T_s19) < 1e-8,
        (T_s19, r_s19["flags"], r_s19["n_stable_equilibria"], r_s19_x0["flags"]))
    # latest auditor round: U=0 mutation-only x0 preservation
    R_lin = np.zeros((4, 4)); R_lin[2, 0] = fm.MU; R_lin[3, 1] = fm.MU
    r_lin_x0 = fm.deterministic_fixed_point(
        B_sym, R_lin, 0.0, x0=[0.0, 0.0, 1.0, 0.0])
    add("auditor_mutation_only_fixation_x0_preserved",
        np.allclose(r_lin_x0["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12) and
        fm.diversity_metrics(r_lin_x0["x"])["T"] == 0.0 and
        r_lin_x0["method"] == "preserved_stationary_x0_linear",
        (r_lin_x0["x"].tolist(), fm.diversity_metrics(r_lin_x0["x"])["T"]))
    # latest auditor round: weak gamma x0 must not be accepted at ceiling
    B_g05 = fm.bias_matrix_structured(0.0, 0.05, fm.DELTA)
    R_q10 = fm.mutation_matrix_q(fm.MU, 1e-10)
    r_g05_x0 = fm.deterministic_fixed_point(
        B_g05, R_q10, fm.U_COPY, x0=[0.5, 0.5, 0.0, 0.0])
    T_g05 = fm.diversity_metrics(r_g05_x0["x"])["T"]
    add("auditor_gamma05_q10_x0_not_false_convergence",
        abs(T_g05 - 0.011575708) < 1e-7 and
        r_g05_x0["method"] != "preserved_stationary_x0_structured",
        (T_g05, r_g05_x0["method"]))
    # latest auditor round: absorbing C fixation x0 preserved
    B_cfix = fm.bias_matrix_structured(0.0, 0.014, fm.DELTA)
    R_cfix = np.zeros((4, 4))
    R_cfix[2, 0] = R_cfix[2, 1] = fm.MU / 2.0
    R_cfix[3, 0] = R_cfix[3, 1] = fm.MU / 2.0
    R_cfix[3, 2] = fm.MU
    r_cfix = fm.deterministic_fixed_point(
        B_cfix, R_cfix, fm.U_COPY, x0=[0.0, 0.0, 0.0, 1.0])
    add("auditor_absorbing_C_fixation_x0_preserved",
        np.allclose(r_cfix["x"], [0.0, 0.0, 0.0, 1.0], atol=1e-12) and
        fm.diversity_metrics(r_cfix["x"])["T"] == 0.0 and
        r_cfix["residual"] < 1e-14,
        (r_cfix["x"].tolist(), fm.diversity_metrics(r_cfix["x"])["T"], r_cfix["residual"]))
    # latest auditor round: p_bg=0, delta=0, alpha=.05 boundary coordinates
    B_pb3 = fm.bias_matrix_structured(0.05, 0.0, 0.0)
    R_pb3 = fm.mutation_matrix_class_target(fm.MU, 0.0)
    r_pb3 = fm.deterministic_fixed_point(B_pb3, R_pb3, fm.U_COPY)
    add("auditor_pbg0_delta0_alpha05_coordinates",
        abs(r_pb3["u_W"] - 0.9961112152) < 1e-8 and
        r_pb3["flags"]["u_W_undefined"] is False and
        r_pb3["flags"]["v_S_undefined"] is True and
        r_pb3["flags"]["boundary_class"] is True,
        (r_pb3["u_W"], r_pb3["v_S"], r_pb3["flags"]))
    # latest auditor round: absorbing W-only and slow-rate x0 handling
    B_abs = fm.bias_matrix_structured(0.0, 0.05, 0.178)
    R_abs = fm.mutation_matrix_class_target(fm.MU, 0.0)
    r_abs_x0 = fm.deterministic_fixed_point(
        B_abs, R_abs, fm.U_COPY, x0=[0.5, 0.5, 0.0, 0.0])
    R_slow2 = np.zeros((4, 4))
    R_slow2[1, 0] = fm.MU / 1000.0; R_slow2[3, 2] = fm.MU / 1000.0
    R_slow2[0, 1] = fm.MU; R_slow2[2, 3] = fm.MU
    R_slow2[3, 1] = 1e-25; R_slow2[1, 3] = 1e-25
    x0_slow = np.array([1000.0 / 1001.0, 1.0 / 1001.0, 0.0, 0.0])
    r_slow_x0 = fm.deterministic_fixed_point(
        fm.bias_matrix_general(), R_slow2, fm.U_COPY, x0=x0_slow)
    add("auditor_absorbing_W_only_and_slow_rate_x0",
        abs(r_abs_x0["p"]) < 1e-300 and
        abs(fm.diversity_metrics(r_abs_x0["x"])["T"] - 0.5) < 1e-12 and
        r_abs_x0["residual"] < 1e-14 and
        abs(r_slow_x0["p"] - 0.5) < 1e-12 and
        abs(fm.diversity_metrics(r_slow_x0["x"])["T"] - 0.500998002996) < 1e-10 and
        r_slow_x0["converged"],
        (fm.diversity_metrics(r_abs_x0["x"])["T"], r_slow_x0["p"],
         fm.diversity_metrics(r_slow_x0["x"])["T"]))
    # latest auditor round: gamma=.05 q=1e-10 x0 must not change diagnostics
    B_gq = fm.bias_matrix_structured(0.0, 0.05, fm.DELTA)
    R_gq = fm.mutation_matrix_q(fm.MU, 1e-10)
    r_gq = fm.deterministic_fixed_point(B_gq, R_gq, fm.U_COPY)
    r_gq_x0 = fm.deterministic_fixed_point(B_gq, R_gq, fm.U_COPY, x0=r_gq["x"])
    add("auditor_gamma_q10_x0_diagnostics_consistent",
        r_gq["flags"]["boundary_class"] is False and
        r_gq["flags"]["u_W_undefined"] is False and
        r_gq_x0["flags"]["boundary_class"] == r_gq["flags"]["boundary_class"] and
        r_gq_x0["flags"]["u_W_undefined"] == r_gq["flags"]["u_W_undefined"] and
        abs(fm.diversity_metrics(r_gq["x"])["T"] - 0.011575708) < 1e-7 and
        abs(fm.diversity_metrics(r_gq_x0["x"])["T"] - 0.011575708) < 1e-7,
        (fm.diversity_metrics(r_gq["x"])["T"],
         fm.diversity_metrics(r_gq_x0["x"])["T"], r_gq["flags"], r_gq_x0["flags"]))
    # latest auditor round: C1 continuum endpoints and C2 v_S/report wording
    B_c1 = fm.bias_matrix_general(.178, 0.0, .178, -.178, 0.0, .178)
    R_c1 = np.zeros((4, 4))
    R_c1[1, 0] = R_c1[3, 0] = R_c1[1, 2] = R_c1[3, 2] = fm.MU / 2.0
    R_c1[3, 1] = R_c1[1, 3] = fm.MU
    c_c1 = fm.MU / (2.0 * fm.U_COPY * 0.178)
    r_c1_end = []
    for tt in (0.0, 1.0):
        x0_c1 = np.array([tt * (1 - c_c1), c_c1 / 2.0,
                          (1 - tt) * (1 - c_c1), c_c1 / 2.0])
        r_c1_end.append(fm.deterministic_fixed_point(
            B_c1, R_c1, fm.U_COPY, x0=x0_c1))
    R_c2 = np.zeros((4, 4))
    R_c2[0, 2] = fm.MU; R_c2[0, 3] = fm.MU; R_c2[0, 1] = fm.MU
    r_c2 = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_c2, fm.U_COPY)
    add("auditor_continuum_endpoints_and_report",
        all(r["flags"]["u_W_nonunique"] and r["flags"]["v_S_nonunique"]
            for r in r_c1_end) and
        r_c2["flags"]["v_S_nonunique"] is True and
        r_c2["flags"]["u_W_nonunique"] is False,
        ([r["flags"] for r in r_c1_end], r_c2["flags"]))
    # latest auditor round: B=0 stationary restricted-class x0 preservation
    s_small = 2.0 ** -36
    R_restrict = np.zeros((4, 4))
    R_restrict[2, 0] = 255.0 * s_small; R_restrict[0, 2] = s_small
    R_restrict[3, 1] = 255.0 * s_small; R_restrict[1, 3] = s_small
    x0_restrict = np.array([1.0, 0.0, 255.0, 0.0]) / 256.0
    r_restrict = fm.deterministic_fixed_point(
        np.zeros((4, 4)), R_restrict, fm.U_COPY, x0=x0_restrict)
    add("auditor_linear_restricted_support_x0_preserved",
        np.allclose(r_restrict["x"], x0_restrict, atol=1e-12) and
        abs(fm.diversity_metrics(r_restrict["x"])["T"] - 0.007782) < 1e-5 and
        r_restrict["method"] == "preserved_stationary_x0_linear" and
        r_restrict["residual"] < 1e-14,
        (fm.diversity_metrics(r_restrict["x"])["T"], r_restrict["method"]))
    # latest auditor round: invariant W support and dynamical basin selection
    B_face = fm.bias_matrix_structured(0.0, 0.05, 0.178)
    R_face = fm.mutation_matrix_class_target(fm.MU, 0.0)
    r_face_A = fm.deterministic_fixed_point(
        B_face, R_face, fm.U_COPY, x0=[1.0, 0.0, 0.0, 0.0])
    B_multi = fm.bias_matrix_general(.178, 0.0, .005, -.005, 0.0, .014)
    R_multi = fm.mutation_matrix_q(fm.MU, .005)
    r_multi_uniform = fm.deterministic_fixed_point(
        B_multi, R_multi, fm.U_COPY, x0=[0.25, 0.25, 0.25, 0.25])
    add("auditor_invariant_support_and_dynamical_attraction",
        abs(r_face_A["p"]) < 1e-300 and
        abs(fm.diversity_metrics(r_face_A["x"])["T"] - 0.5) < 1e-12 and
        r_face_A["method"] == "invariant_support_face" and
        abs(fm.diversity_metrics(r_multi_uniform["x"])["T"] - 0.009648) < 2e-6,
        (r_face_A["p"], fm.diversity_metrics(r_face_A["x"])["T"],
         fm.diversity_metrics(r_multi_uniform["x"])["T"]))
    # latest auditor round: double-root boundary is not a continuum
    r_dbl_const = 3.935e-9
    B_dbl = fm.bias_matrix_structured(0.0, 0.0005, 0.0)
    R_dbl = np.zeros((4, 4))
    R_dbl[3, 0] = R_dbl[3, 1] = r_dbl_const
    R_dbl[0, 2] = R_dbl[0, 3] = R_dbl[1, 2] = R_dbl[1, 3] = r_dbl_const / 2.0
    r_dbl = fm.deterministic_fixed_point(B_dbl, R_dbl, fm.U_COPY)
    add("auditor_double_root_not_flagged_nonunique",
        np.allclose(r_dbl["x"], [0.25, 0.25, 0.0, 0.5], atol=1e-12) and
        r_dbl["flags"]["u_W_nonunique"] is False and
        r_dbl["flags"]["v_S_nonunique"] is False,
        (r_dbl["x"].tolist(), r_dbl["flags"]))
    # latest auditor round: restricted linear support and invariant W face
    s_lin = 2.0 ** -36
    R_lin = np.zeros((4, 4))
    R_lin[2, 0] = 255.0 * s_lin; R_lin[0, 2] = s_lin
    R_lin[3, 1] = 255.0 * s_lin; R_lin[1, 3] = s_lin
    r_lin_A = fm.deterministic_fixed_point(
        np.zeros((4, 4)), R_lin, fm.U_COPY, x0=[1.0, 0.0, 0.0, 0.0])
    B_ix = fm.bias_matrix_general(0.0, -.178, -.16, -.178, -.16, .05)
    r_ix_A = fm.deterministic_fixed_point(
        B_ix, fm.mutation_matrix_class_target(fm.MU, 0.0), fm.U_COPY,
        x0=[1.0, 0.0, 0.0, 0.0])
    add("auditor_inaccessible_linear_and_invariant_support",
        abs(fm.diversity_metrics(r_lin_A["x"])["T"] - 0.007782) < 1e-5 and
        r_lin_A["method"] == "reachable_linear_stationary_from_x0" and
        abs(r_ix_A["p"]) < 1e-300 and
        abs(fm.diversity_metrics(r_ix_A["x"])["T"] - 0.5) < 1e-12,
        (fm.diversity_metrics(r_lin_A["x"])["T"], r_lin_A["method"],
         r_ix_A["p"], fm.diversity_metrics(r_ix_A["x"])["T"]))
    # latest auditor round: conserved class p at q=delta=0
    B_cp = fm.bias_matrix_structured(.178, .178, 0.0)
    R_cp = fm.mutation_matrix_q(fm.MU, 0.0)
    x0_cp = np.array([.003 * .5, .003 * .5, .997 * .5, .997 * .5])
    r_cp = fm.deterministic_fixed_point(B_cp, R_cp, fm.U_COPY, x0=x0_cp)
    add("auditor_conserved_class_frequency_q0delta0",
        abs(r_cp["p"] - 0.997) < 1e-12 and
        abs(fm.diversity_metrics(r_cp["x"])["T"] - 0.0092550585) < 1e-8,
        (r_cp["p"], fm.diversity_metrics(r_cp["x"])["T"]))
    # latest auditor round: positive mutation into W at boundary init
    B_pm = fm.bias_matrix_structured(0.0, 0.0, 0.178)
    r_pm1 = fm.deterministic_fixed_point(
        B_pm, fm.mutation_matrix_q(fm.MU, 1e-6), fm.U_COPY, x0=[0.0, 0.0, .5, .5])
    B_pm2 = fm.bias_matrix_structured(0.0, .05, fm.DELTA)
    r_pm2_def = fm.deterministic_fixed_point(
        B_pm2, fm.mutation_matrix_q(fm.MU, 4e-6), fm.U_COPY)
    x0_pm2 = fm.x_from_coords(1.0, .5, r_pm2_def["v_S"])
    try:
        r_pm2 = fm.deterministic_fixed_point(
            B_pm2, fm.mutation_matrix_q(fm.MU, 4e-6), fm.U_COPY, x0=x0_pm2)
        pm2_ok = r_pm2["flags"]["boundary_class"] is False
    except Exception:
        r_pm2 = None; pm2_ok = False
    add("auditor_positive_mutation_boundary_interior",
        r_pm1["flags"]["boundary_class"] is False and
        r_pm1["p"] < 1.0 and pm2_ok,
        (r_pm1["p"], r_pm1["flags"], r_pm2 is not None))
    # latest auditor round: switching lam-independence requires mutation symmetry
    R_sw_dir = fm.mutation_matrix_jc(0.03)
    R_sw_dir[0, 3] = 0.2; R_sw_dir[1, 3] = 0.2
    Bswp, Bswm = fm.switching_bias_pair_stage6(.5, delta=.178)
    mgc = []
    for lam_sw in (.005, 100.0):
        st_sw, P_sw = fm.exact_wf_switching_transition(
            4, Bswp, Bswm, R_sw_dir, 1.0, lam_sw)
        pi_sw = fm.stationary_distribution(P_sw); n_sw = len(st_sw)
        mgc.append(
            sum(pr * (s[2] + s[3]) / 4.0 for s, pr in zip(st_sw, pi_sw[:n_sw])) +
            sum(pr * (s[2] + s[3]) / 4.0 for s, pr in zip(st_sw, pi_sw[n_sw:])))
    add("auditor_switching_mutation_symmetry_requirement",
        abs(mgc[0] - 0.570445) < 1e-5 and abs(mgc[1] - 0.583406) < 1e-5,
        mgc)
    # latest auditor round: conserved within-class composition and gamma=.05 face
    B_cw = fm.bias_matrix_structured(0.0, 0.0, 0.178)
    R_cw = fm.mutation_matrix_class_target(fm.MU, 0.0)
    x0_cw = np.array([0.5 * 0.999, 0.5 * 0.001, 0.5 * 0.999, 0.5 * 0.001])
    r_cw = fm.deterministic_fixed_point(B_cw, R_cw, fm.U_COPY, x0=x0_cw)
    B_gc05 = fm.bias_matrix_structured(0.0, 0.05, 0.178)
    r_gc05 = fm.deterministic_fixed_point(
        B_gc05, R_cw, fm.U_COPY, x0=[0.0, 0.0, 0.0, 1.0])
    add("auditor_conserved_within_class_and_gamma05_C",
        abs(fm.diversity_metrics(r_cw["x"])["T"] - 0.006369) < 1e-6 and
        abs(r_cw["v_S"] - 0.999) < 1e-12 and
        r_cw["flags"]["v_S_nonunique"] is True and
        abs(r_gc05["x"][2]) < 1e-12 and r_gc05["x"][3] > 0.99,
        (fm.diversity_metrics(r_cw["x"])["T"], r_cw["v_S"],
         r_gc05["x"].tolist()))
    # latest auditor round: dynamical selection on within-coordinate continuum
    R_sw = np.zeros((4, 4))
    R_sw[0, 2] = R_sw[2, 0] = fm.MU
    R_sw[1, 3] = R_sw[3, 1] = fm.MU
    x0_sw = np.array([0.5 * 0.999, 0.5 * 0.001, 0.5 * 0.999, 0.5 * 0.001])
    r_sw = fm.deterministic_fixed_point(B_cw, R_sw, fm.U_COPY, x0=x0_sw)
    add("auditor_continuum_dynamical_representative",
        abs(fm.diversity_metrics(r_sw["x"])["T"] - 0.005271) < 1e-6 and
        r_sw["flags"]["u_W_nonunique"] is True and
        r_sw["flags"]["v_S_nonunique"] is True,
        (fm.diversity_metrics(r_sw["x"])["T"], r_sw["flags"]))
    # latest auditor round: positive mutation boundary and repelling p=1e-13
    R_q10s = fm.mutation_matrix_q(fm.MU, 1e-10)
    r_q10s = fm.deterministic_fixed_point(
        B_cw, R_q10s, fm.U_COPY, x0=[0.0, 0.0, 0.5, 0.5])
    B_q0b = fm.bias_matrix_structured(0.0, 0.178, 0.178)
    x0_q0b = np.array([(1 - 1e-13) * 0.5, (1 - 1e-13) * 0.5,
                       1e-13 * 0.5, 1e-13 * 0.5])
    r_q0b = fm.deterministic_fixed_point(
        B_q0b, fm.mutation_matrix_q(fm.MU, 0.0), fm.U_COPY, x0=x0_q0b)
    add("auditor_positive_mutation_and_repelling_boundary",
        r_q10s["flags"]["boundary_class"] is False and
        0.999 < r_q10s["p"] < 1.0 and
        abs(r_q0b["p"] - 1.0) < 1e-12 and
        abs(fm.diversity_metrics(r_q0b["x"])["T"] - 0.003279103845) < 1e-6,
        (r_q10s["p"], r_q10s["flags"], r_q0b["p"],
         fm.diversity_metrics(r_q0b["x"])["T"]))
    # latest auditor round: transient W->S mutation dynamic Ts
    R_tr = np.zeros((4, 4))
    R_tr[2, 0] = R_tr[3, 0] = R_tr[2, 1] = R_tr[3, 1] = fm.MU / 2.0
    x0_tr = np.array([.99, 0.0, .01, 0.0])
    r_tr0 = fm.deterministic_fixed_point(
        np.zeros((4, 4)), R_tr, fm.U_COPY, x0=x0_tr)
    r_trd = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_tr, fm.U_COPY, x0=x0_tr)
    add("auditor_transient_mutation_dynamic_limits",
        abs(fm.diversity_metrics(r_tr0["x"])["T"] - 0.49995) < 1e-6 and
        abs(fm.diversity_metrics(r_trd["x"])["T"] - 0.130068) < 1e-6,
        (fm.diversity_metrics(r_tr0["x"])["T"],
         fm.diversity_metrics(r_trd["x"])["T"]))
    # latest auditor round: inaccessible C closed support fixation G
    R_inacc = np.zeros((4, 4)); R_inacc[2, 0] = fm.MU; R_inacc[2, 1] = fm.MU
    r_inacc = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_inacc, fm.U_COPY,
        x0=[1.0, 0.0, 0.0, 0.0])
    add("auditor_inaccessible_C_fixation_G",
        np.allclose(r_inacc["x"], [0.0, 0.0, 1.0, 0.0], atol=1e-12) and
        fm.diversity_metrics(r_inacc["x"])["T"] == 0.0 and
        r_inacc["flags"]["v_S_nonunique"] is False,
        (r_inacc["x"].tolist(), r_inacc["flags"]))
    # latest auditor round: cyclic copying dynamics not falsely converged
    B_cyc = fm.bias_matrix_general(.178, -.178, .178, .178, .178, .178)
    r_cyc = fm.deterministic_fixed_point(
        B_cyc, np.zeros((4, 4)), fm.U_COPY, x0=[.2, .3, .5, 0.0])
    add("auditor_cyclic_dynamics_not_certified",
        r_cyc["converged"] is False and r_cyc["relative_residual"] > 1e-3,
        (r_cyc["converged"], r_cyc["relative_residual"], r_cyc["x"].tolist()))
    # latest auditor round: q=1e-12 positive mutation boundary not preserved
    r_q12b = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178),
        fm.mutation_matrix_q(fm.MU, 1e-12), fm.U_COPY, x0=[0.0, 0.0, .5, .5])
    add("auditor_q1e12_positive_mutation_boundary_interior",
        r_q12b["flags"]["boundary_class"] is False and
        0.999 < r_q12b["p"] < 1.0,
        (r_q12b["p"], r_q12b["flags"]))
    # latest auditor round: multistable x0 basin convergence, transient alpha
    # mutation, dynamically attained G/C ratio, and q=1e-13 positive-mutation boundary
    B_mb = fm.bias_matrix_general(.178, 0.0, .005, -.005, 0.0, .014)
    R_mb = fm.mutation_matrix_q(fm.MU, .005)
    r_mb = fm.deterministic_fixed_point(
        B_mb, R_mb, fm.U_COPY, x0=[.018, .018, .482, .482])
    add("auditor_multistable_basin_converged",
        abs(fm.diversity_metrics(r_mb["x"])["T"] - 0.0096476923437) < 1e-6 and
        r_mb["converged"] is True,
        (fm.diversity_metrics(r_mb["x"])["T"], r_mb["converged"], r_mb["method"]))
    B_tr = fm.bias_matrix_structured(.3, 0.0, 0.0)
    R_tr = np.zeros((4, 4))
    R_tr[2, 0] = R_tr[3, 0] = R_tr[2, 1] = R_tr[3, 1] = fm.MU / 2.0
    r_tr = fm.deterministic_fixed_point(
        B_tr, R_tr, fm.U_COPY, x0=[.495, .495, .01, 0.0])
    add("auditor_alpha_transient_mutation_dynamic_limit",
        abs(fm.diversity_metrics(r_tr["x"])["T"] - 0.49995) < 1e-6 and
        r_tr["converged"] is True,
        (fm.diversity_metrics(r_tr["x"])["T"], r_tr["converged"], r_tr["method"]))
    B_gc = fm.bias_matrix_structured(0.0, 0.0, .178)
    R_gc = np.zeros((4, 4))
    R_gc[2, 0] = R_gc[2, 1] = .999 * fm.MU
    R_gc[3, 0] = R_gc[3, 1] = .001 * fm.MU
    r_gc = fm.deterministic_fixed_point(
        B_gc, R_gc, fm.U_COPY, x0=[1.0, 0.0, 0.0, 0.0])
    add("auditor_dynamically_attained_gc_ratio_retained",
        abs(fm.diversity_metrics(r_gc["x"])["T"] - 0.001998) < 1e-8 and
        abs(float(r_gc["x"][2]) - .999) < 1e-7 and
        abs(float(r_gc["x"][3]) - .001) < 1e-7,
        (r_gc["x"].tolist(), fm.diversity_metrics(r_gc["x"])["T"]))
    r_q13 = fm.deterministic_fixed_point(
        B_gc, fm.mutation_matrix_q(fm.MU, 1e-13), fm.U_COPY,
        x0=[0.0, 0.0, .5, .5])
    add("auditor_q1e13_positive_mutation_boundary_interior",
        r_q13["flags"]["boundary_class"] is False and r_q13["p"] < 1.0 and
        abs(r_q13["p"] - 1.0) < 1e-10,
        (r_q13["p"], r_q13["flags"]))
    # latest auditor round: slow multistable convergence, slow transient
    # alpha mutation and repelling near-boundary initial state
    B_sm = fm.bias_matrix_general(.178, 0.0, .0001, -.0001, 0.0, .014)
    R_sm = fm.mutation_matrix_q(fm.MU, .0001)
    r_sm = fm.deterministic_fixed_point(
        B_sm, R_sm, fm.U_COPY, x0=[.035, .035, .465, .465])
    add("auditor_slow_multistable_basin_converged",
        abs(fm.diversity_metrics(r_sm["x"])["T"] - 0.0045607799768) < 1e-6 and
        r_sm["converged"] is True,
        (fm.diversity_metrics(r_sm["x"])["T"], r_sm["converged"], r_sm["method"]))
    B_st2 = fm.bias_matrix_structured(.3, 0.0, 0.0)
    R_st2 = np.zeros((4, 4))
    R_st2[2, 0] = R_st2[3, 0] = R_st2[2, 1] = R_st2[3, 1] = fm.MU / 200.0
    r_st2 = fm.deterministic_fixed_point(
        B_st2, R_st2, fm.U_COPY, x0=[.495, .495, .01, 0.0])
    add("auditor_slow_alpha_transient_mutation_limit",
        abs(fm.diversity_metrics(r_st2["x"])["T"] - 0.49995) < 1e-6 and
        r_st2["converged"] is True,
        (fm.diversity_metrics(r_st2["x"])["T"], r_st2["x"].tolist(),
         r_st2["method"]))
    B_repp = fm.bias_matrix_general(0.0, -.178, -.16, -.178, -.16, .05)
    R_repp = fm.mutation_matrix_class_target(fm.MU, 0.0)
    r_repp = fm.deterministic_fixed_point(
        B_repp, R_repp, fm.U_COPY, x0=fm.x_from_coords(1e-10))
    add("auditor_repelling_near_boundary_not_preserved",
        abs(fm.diversity_metrics(r_repp["x"])["T"] - 0.00437933) < 1e-5 and
        r_repp["p"] > 0.9 and
        r_repp["method"] != "preserved_stationary_x0",
        (r_repp["x"].tolist(), fm.diversity_metrics(r_repp["x"])["T"],
         r_repp["method"]))
    # latest auditor round: symmetry-invariant trajectory, very slow transient
    # mutation and near-boundary repelling state
    B_sym6 = fm.bias_matrix_general(.178, 0.0, .005, -.005, 0.0, .178)
    R_sym6 = fm.mutation_matrix_q(fm.MU, .005)
    r_sym6 = fm.deterministic_fixed_point(
        B_sym6, R_sym6, fm.U_COPY, x0=[.25, .25, .25, .25])
    add("auditor_symmetry_invariant_trajectory_retained",
        abs(r_sym6["p"] - 0.5) < 1e-10 and
        abs(fm.diversity_metrics(r_sym6["x"])["T"] - 0.5031717083) < 1e-6 and
        r_sym6["converged"] is True,
        (r_sym6["p"], fm.diversity_metrics(r_sym6["x"])["T"],
         r_sym6["method"]))
    B_vslow = fm.bias_matrix_structured(.3, 0.0, 0.0)
    R_vslow = np.zeros((4, 4))
    R_vslow[2, 0] = R_vslow[3, 0] = R_vslow[2, 1] = R_vslow[3, 1] = fm.MU / 200000.0
    r_vslow = fm.deterministic_fixed_point(
        B_vslow, R_vslow, fm.U_COPY, x0=[.495, .495, .01, 0.0])
    add("auditor_very_slow_alpha_transient_limit",
        abs(fm.diversity_metrics(r_vslow["x"])["T"] - 0.49995) < 1e-6 and
        r_vslow["converged"] is True,
        (fm.diversity_metrics(r_vslow["x"])["T"], r_vslow["x"].tolist(),
         r_vslow["method"], r_vslow["relative_residual"]))
    B_repp2 = fm.bias_matrix_general(0.0, -.178, -.16, -.178, -.16, .05)
    R_repp2 = fm.mutation_matrix_class_target(fm.MU, 0.0)
    r_repp2 = fm.deterministic_fixed_point(
        B_repp2, R_repp2, fm.U_COPY, x0=fm.x_from_coords(1e-14))
    add("auditor_repelling_boundary_1e14_not_preserved",
        abs(fm.diversity_metrics(r_repp2["x"])["T"] - 0.00437933) < 1e-5 and
        r_repp2["p"] > 0.9 and
        r_repp2["method"] != "preserved_stationary_x0",
        (r_repp2["x"].tolist(), fm.diversity_metrics(r_repp2["x"])["T"],
         r_repp2["method"]))
    # latest auditor round: symmetry-invariant x0=(.1,.4,.1,.4) and
    # directional slow W->S mutation
    B_sy2 = fm.bias_matrix_general(.178, 0.0, .005, -.005, 0.0, .178)
    R_sy2 = fm.mutation_matrix_q(fm.MU, .005)
    r_sy2 = fm.deterministic_fixed_point(
        B_sy2, R_sy2, fm.U_COPY, x0=[.1, .4, .1, .4])
    add("auditor_symmetry_x0_1_4_retained",
        abs(r_sy2["p"] - 0.5) < 1e-10 and
        abs(fm.diversity_metrics(r_sy2["x"])["T"] - 0.5031717083) < 1e-6 and
        r_sy2["converged"] is True,
        (r_sy2["p"], fm.diversity_metrics(r_sy2["x"])["T"],
         r_sy2["method"]))
    B_dslow = fm.bias_matrix_structured(.3, 0.0, 0.0)
    R_dslow = np.zeros((4, 4))
    R_dslow[2, 0] = R_dslow[3, 0] = fm.MU / 1e6
    R_dslow[2, 1] = R_dslow[3, 1] = fm.MU / 5e5
    r_dslow = fm.deterministic_fixed_point(
        B_dslow, R_dslow, fm.U_COPY, x0=[.5, .5, 0.0, 0.0])
    add("auditor_directional_slow_transient_limit",
        r_dslow["p"] > 1.0 - 1e-6 and
        abs(float(r_dslow["x"][2]) - 0.5) < 1e-6 and
        abs(float(r_dslow["x"][3]) - 0.5) < 1e-6 and
        abs(fm.diversity_metrics(r_dslow["x"])["T"] - 0.5) < 1e-6 and
        r_dslow["converged"] is True,
        (r_dslow["x"].tolist(), fm.diversity_metrics(r_dslow["x"])["T"],
         r_dslow["method"], r_dslow["converged"]))
    # latest auditor round: directional G:C ratio 1000:1 and near-symmetric
    # x0 not projected onto exact symmetry
    B_dg = fm.bias_matrix_structured(.3, 0.0, 0.0)
    R_dg = np.zeros((4, 4))
    R_dg[2, 0] = fm.MU / 1e6
    R_dg[3, 0] = .001 * fm.MU / 1e6
    R_dg[2, 1] = fm.MU / 5e5
    R_dg[3, 1] = .001 * fm.MU / 5e5
    r_dg = fm.deterministic_fixed_point(
        B_dg, R_dg, fm.U_COPY, x0=[.5, .5, 0.0, 0.0])
    gc_ratio = float(r_dg["x"][2] / r_dg["x"][3])
    add("auditor_directional_mutation_gc_ratio_1000",
        abs(fm.diversity_metrics(r_dg["x"])["T"] - 0.001996) < 1e-5 and
        abs(gc_ratio - 1000.0) < 1.0 and r_dg["p"] > 0.999999 and
        r_dg["converged"] is True,
        (r_dg["x"].tolist(), fm.diversity_metrics(r_dg["x"])["T"],
         gc_ratio, r_dg["method"]))
    B_asym = fm.bias_matrix_general(.178, 0.0, .005, -.005, 0.0, .178)
    R_asym = fm.mutation_matrix_q(fm.MU, .005)
    r_asym = fm.deterministic_fixed_point(
        B_asym, R_asym, fm.U_COPY,
        x0=[.1 + 4e-12, .4, .1 - 4e-12, .4])
    add("auditor_near_symmetric_x0_not_projected",
        abs(fm.diversity_metrics(r_asym["x"])["T"] - 0.0108655046) < 1e-6 and
        r_asym["p"] < 0.01 and r_asym["converged"] is True,
        (r_asym["p"], fm.diversity_metrics(r_asym["x"])["T"],
         r_asym["method"]))
    # discovery note switching-error citation consistency with TSV
    from pathlib import Path
    note_path = Path(__file__).resolve().parents[2] / ".pi/dialectic/runs/d-20270101T193035-3ff8dd96/discoveries/stage-1.md"
    note_txt = note_path.read_text()
    expect_frags = [
        f"{float(swrows['fixed_p_switching_spectral_matches_molecular_stage6']['abs_error']):.2e}",
        f"{float(swrows['q_spectrum_switching_matches_biological_stage6']['abs_error']):.2e}",
        f"{float(swrows['switching_fast_limit_matches_neutral_W_S_only']['abs_error']):.2e}",
        f"{float(swrows['q_spectrum_switching_high_Nc_independent']['abs_error']):.2e}",
    ]
    add("auditor_note_switching_errors_match_tsv",
        all(frag.lower() in note_txt.lower() for frag in expect_frags),
        expect_frags)
    # latest auditor round: fast switching q=.9999 and dispatch continuity
    Bp_m, Bm_m = fm.switching_bias_pair_stage6(0.178)
    q_m01 = fm.reduced_fixed_p_telegraph_Q(
        1e10, Bp_m, Bm_m, fm.mutation_matrix_q(fm.MU, 0.9999), fm.U_COPY,
        p=1.0, lam=1.0)["Q"]
    q_m_lo = fm.reduced_fixed_p_telegraph_Q(
        3.17e9, Bp_m, Bm_m, fm.mutation_matrix_q(fm.MU, 0.9999), fm.U_COPY,
        p=1.0, lam=1.0)["Q"]
    q_m_hi = fm.reduced_fixed_p_telegraph_Q(
        3.18e9, Bp_m, Bm_m, fm.mutation_matrix_q(fm.MU, 0.9999), fm.U_COPY,
        p=1.0, lam=1.0)["Q"]
    add("auditor_fast_switch_q9999_and_dispatch_continuity",
        np.isfinite(q_m01) and 0.0 < q_m01 <= 0.00379192 and
        abs(q_m01 - 0.00183670) < 1e-6 and
        abs(q_m_hi - q_m_lo) < 1e-4,
        (q_m01, q_m_lo, q_m_hi))
    # latest auditor round: U=0 inactive bias invariance and q=0 class flag
    R_dm = np.zeros((4, 4)); R_dm[0, 2] = fm.MU; R_dm[1, 3] = fm.MU
    r_u0a = fm.deterministic_fixed_point(fm.bias_matrix_general(), R_dm, 0.0)
    r_u0b = fm.deterministic_fixed_point(fm.bias_matrix_structured(0.0, 0.0, 0.178), R_dm, 0.0)
    r_u0c = fm.deterministic_fixed_point(fm.bias_matrix_general(.1, .2, .3, .1, .2, .3), R_dm, 0.0)
    B_un = fm.bias_matrix_general(.178, -4e-13, -4e-13, 4e-13, 4e-13, .178)
    r_q0u = fm.deterministic_fixed_point(B_un, fm.mutation_matrix_q(fm.MU, 0.0), fm.U_COPY)
    add("auditor_U0_inactive_bias_and_q0_class_flags",
        all(np.allclose(r["x"], [.5, .5, 0.0, 0.0], atol=1e-12) for r in (r_u0a, r_u0b, r_u0c)) and
        all(r["flags"]["boundary_class"] and r["flags"]["v_S_undefined"] and
            r["flags"]["u_W_nonunique"] for r in (r_u0a, r_u0b, r_u0c)) and
        r_q0u["flags"]["class_stationary_nonunique"] is True,
        ([r["flags"] for r in (r_u0a, r_u0b, r_u0c)], r_q0u["flags"]))
    # latest auditor round: negative Nc and inadmissible exponent rates rejected
    def raises5(f):
        try:
            f(); return False
        except Exception:
            return True
    add("auditor_negative_Nc_and_exponent_rate_admissibility",
        all([
            raises5(lambda: fm.reduced_fixed_p_telegraph_Q(
                -1.0, Bp_m, Bm_m, fm.mutation_matrix_q(fm.MU, 0.9), fm.U_COPY, p=1.0, lam=1.0)),
            raises5(lambda: fm.reduced_p1_switching_Q_spectral(-1.0, 0.178, 1.0)),
            raises5(lambda: fm.class_target_stationary_exponents(1.0, 1.5, 0.5)),
            raises5(lambda: fm.q_class_stationary_exponents(1.0, 1.5, 0.5)),
        ]),
        "negative Nc and mu=1.5 exponent rates all rejected")
    # latest auditor round: switching convergence fallback and high-Nc no negative error
    Bp_n, Bm_n = fm.switching_bias_pair_stage6(0.5)
    q_conv = fm.reduced_fixed_p_telegraph_Q(
        3e9, Bp_n, Bm_n, fm.mutation_matrix_q(fm.MU, 0.9), 5e-4,
        p=1.0, lam=5.5e-6)["Q"]
    Bp_o, Bm_o = fm.switching_bias_pair_stage6(0.178)
    q_hc2 = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_o, Bm_o, fm.mutation_matrix_q(fm.MU, 0.999), fm.U_COPY,
        p=0.998, lam=3e-6)["Q"]
    add("auditor_switching_convergence_and_highNc_nonnegative",
        np.isfinite(q_conv) and abs(q_conv - 0.01673178) < 2e-7 and
        np.isfinite(q_hc2) and 0.0 < q_hc2 < 1.0,
        (q_conv, q_hc2))
    # latest auditor round: directional mutation degeneracies
    R_ag = np.zeros((4, 4)); R_ag[0, 2] = R_ag[2, 0] = fm.MU
    R_ag[1, 3] = R_ag[3, 1] = fm.MU
    r_agws = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_ag, fm.U_COPY)
    r_ag0 = fm.deterministic_fixed_point(fm.bias_matrix_general(), R_ag, fm.U_COPY)
    T_agws = fm.diversity_metrics(r_agws["x"])["T"]
    add("auditor_directional_degeneracy_flags",
        r_agws["flags"]["u_W_nonunique"] is True and
        r_agws["flags"]["v_S_nonunique"] is True and
        r_agws["flags"]["class_stationary_nonunique"] is False and
        0.0032 <= T_agws <= 0.501641 and
        r_ag0["flags"]["class_stationary_nonunique"] is False and
        r_ag0["flags"]["u_W_nonunique"] is True and
        r_ag0["flags"]["v_S_nonunique"] is True and
        abs(r_ag0["p"] - 0.5) < 1e-12,
        (T_agws, r_agws["flags"], r_ag0["flags"]))
    # latest auditor round: static/spectral mu=1.5, negative Nc, NaN delta
    add("auditor_static_spectral_exponent_admissibility",
        all([
            raises5(lambda: fm.static_p1_Q_exact(-1.0, 0.178)),
            raises5(lambda: fm.static_p1_Q_exact(1e8, 0.178, mu=1.5)),
            raises5(lambda: fm.reduced_p1_switching_Q_spectral(1e8, 0.178, 1.0, mu=1.5)),
            raises5(lambda: fm.class_target_stationary_exponents(1.0, fm.MU, 0.5, delta=np.nan)),
            raises5(lambda: fm.q_class_stationary_exponents(1.0, fm.MU, 0.5, delta=np.nan)),
        ]),
        "negative Nc, mu=1.5 and NaN delta all rejected")
    # latest auditor round: high-census switching accuracy vs moment recurrence
    Bp_q1, Bm_q1 = fm.switching_bias_pair_stage6(0.5)
    q_mr1 = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_q1, Bm_q1, fm.mutation_matrix_q(fm.MU, 0.9999), 5e-4,
        p=1.0, lam=1.0)["Q"]
    Bp_q2, Bm_q2 = fm.switching_bias_pair_stage6(0.178)
    q_mr2 = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_q2, Bm_q2, fm.mutation_matrix_q(fm.MU, 0.99997), fm.U_COPY,
        p=1.0, lam=3e-4)["Q"]
    add("auditor_high_census_moment_recurrence_accuracy",
        abs(q_mr1 - 0.08176845) < 1e-7 and
        abs(q_mr2 - 0.08323628) < 1e-7,
        (q_mr1, q_mr2))
    # false nonunique flags at symmetric within-S equilibria
    r_fn1 = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178),
        fm.mutation_matrix_q(fm.MU, 1e-9), fm.U_COPY)
    r_fn2 = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178),
        fm.mutation_matrix_class_target(fm.MU, 1e-14), fm.U_COPY)
    r_fn3 = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 1e-15, 0.178),
        fm.mutation_matrix_class_target(fm.MU, 1e-14), fm.U_COPY)
    add("auditor_no_false_within_nonunique_flags",
        all(not r["flags"]["v_S_nonunique"] and not r["flags"]["u_W_nonunique"]
            for r in (r_fn1, r_fn2, r_fn3)),
        [r["flags"] for r in (r_fn1, r_fn2, r_fn3)])
    # genuine directional two-class degeneracy
    R_two = np.zeros((4, 4))
    R_two[0, 2] = R_two[2, 0] = fm.MU
    R_two[3, 1] = fm.MU; R_two[1, 3] = 10.0 * fm.MU
    r_two = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_two, fm.U_COPY)
    pme = [fm._terminal_face_p(fm.bias_matrix_structured(0.0, 0.0, 0.178), R_two,
                               fm.U_COPY, inds) for inds in fm._mutation_terminal_classes(R_two)]
    add("auditor_directional_two_class_degeneracy",
        r_two["flags"]["class_stationary_nonunique"] is True and
        all(p is not None for p in pme) and (max(pme) - min(pme)) > 1e-6 and
        abs(fm.diversity_metrics(r_two["x"])["T"] - 0.003279103845) < 1e-7,
        (r_two["flags"], pme))
    # latest auditor round: normalized moment recurrence removes lambda step jump
    Bp_sw, Bm_sw = fm.switching_bias_pair_stage6(0.5)
    q_sw_lo = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_sw, Bm_sw, fm.mutation_matrix_q(fm.MU, 0.9), 5e-4,
        p=1.0, lam=0.0049999999999)["Q"]
    q_sw_hi = fm.reduced_fixed_p_telegraph_Q(
        1e13, Bp_sw, Bm_sw, fm.mutation_matrix_q(fm.MU, 0.9), 5e-4,
        p=1.0, lam=0.005)["Q"]
    add("auditor_switching_normalized_moment_continuity",
        abs(q_sw_lo - 0.09681396) < 1e-7 and
        abs(q_sw_hi - 0.09681396) < 1e-7 and
        abs(q_sw_hi - q_sw_lo) < 1e-9,
        (q_sw_lo, q_sw_hi))
    # latest auditor round: boundary G/C continuum under directional mutation
    R_gc = np.zeros((4, 4)); R_gc[2, 0] = fm.MU; R_gc[3, 1] = fm.MU
    r_gc = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_gc, fm.U_COPY)
    add("auditor_boundary_GC_continuum_detected",
        r_gc["p"] == 1.0 and r_gc["flags"]["boundary_class"] is True and
        r_gc["flags"]["u_W_undefined"] is True and
        r_gc["flags"]["v_S_nonunique"] is True and
        np.allclose(r_gc["x"], [0.0, 0.0, 0.5, 0.5], atol=1e-12),
        (r_gc["x"].tolist(), r_gc["flags"]))
    # latest auditor round: weak within mutation must not create false continuum
    R_wk = np.zeros((4, 4))
    R_wk[0, 2] = R_wk[2, 0] = fm.MU
    R_wk[1, 3] = R_wk[3, 1] = fm.MU
    R_wk[0, 1] = R_wk[1, 0] = 1e-14
    R_wk[2, 3] = R_wk[3, 2] = 1e-14
    r_wk = fm.deterministic_fixed_point(
        fm.bias_matrix_structured(0.0, 0.0, 0.178), R_wk, fm.U_COPY)
    add("auditor_weak_mutation_unique_within_flags",
        r_wk["flags"]["u_W_nonunique"] is False and
        r_wk["flags"]["v_S_nonunique"] is False and
        abs(r_wk["u_W"] - 0.5) < 1e-10 and abs(r_wk["v_S"] - 0.5) < 1e-10,
        (r_wk["u_W"], r_wk["v_S"], r_wk["flags"]))

    # strict JSON parsing for every machine-readable json output
    strict_files = ["stage1_model_spec.json", "stage1_analysis_summary.json",
                    "stage1_identifiability.json", "stage1_stationary_exponents.json",
                    "stage1_validation.json", "stage1_checks.json",
                    "stage1_source_manifest.json", "stage1_evidence.json"]
    strict_ok = True; strict_bad = []
    for f in strict_files:
        pth = HERE / f
        if not pth.exists():
            continue
        try:
            json.loads(pth.read_text(), parse_constant=lambda z: (_ for _ in ()).throw(ValueError(z)))
        except Exception as e:
            strict_ok = False; strict_bad.append((f, str(e)))
    add("all_json_outputs_strict_no_nan", strict_ok, strict_bad)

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
