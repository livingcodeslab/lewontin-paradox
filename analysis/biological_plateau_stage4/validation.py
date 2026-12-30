#!/usr/bin/env python3
"""Independent checks for Stage 4 stress tests, carried-finding audits and dispositions."""
from __future__ import annotations
import os, json, math, glob
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = os.path.join(REPO, "analysis", "biological_plateau_stage3")
S4 = HERE
BENCH = 0.9853552148008142


def load_json_strict(path):
    txt = open(path).read()
    def bad_constant(x):
        raise ValueError("non-finite JSON constant: " + x)
    return json.loads(txt, parse_constant=bad_constant)


def main():
    checks = []
    def add(name, val, ref, err, ok=True):
        checks.append(dict(check=name, value=str(val), reference=str(ref), error=str(err), ok=bool(ok)))
        if not ok:
            raise AssertionError((name, val, ref, err))

    # Strict JSON validity of all Stage 4 data JSON files (no NaN/Infinity)
    json_files = sorted(glob.glob(os.path.join(S4, "stage4_*.json")))
    json_files = [f for f in json_files if os.path.basename(f) not in ("stage4_validation.json", "stage4_checks.json")]
    json_bad = []
    for f in json_files:
        try:
            load_json_strict(f)
        except Exception as e:
            json_bad.append((os.path.basename(f), str(e)))
    add("all_stage4_json_strict_valid_no_nan", len(json_bad), "0", str(json_bad), len(json_bad) == 0)

    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    bdf = pd.read_csv(os.path.join(S4, "stage4_benchmark_sensitivity.tsv"), sep="\t")
    bsum4 = load_json_strict(os.path.join(S4, "stage4_benchmark_sensitivity.json"))
    thr = pd.read_csv(os.path.join(S4, "stage4_site_set_thresholds.tsv"), sep="\t")
    ss = load_json_strict(os.path.join(S4, "stage4_site_set_summary.json"))
    res = pd.read_csv(os.path.join(S4, "stage4_residual_bounds.tsv"), sep="\t")
    rs = load_json_strict(os.path.join(S4, "stage4_residual_bounds.json"))
    foc = pd.read_csv(os.path.join(S4, "stage4_focal_bounds.tsv"), sep="\t")
    fs = load_json_strict(os.path.join(S4, "stage4_focal_bounds.json"))
    ep = pd.read_csv(os.path.join(S4, "stage4_census_endpoint.tsv"), sep="\t")
    eps = load_json_strict(os.path.join(S4, "stage4_census_endpoint.json"))
    disp = pd.read_csv(os.path.join(S4, "stage4_dispositions.tsv"), sep="\t")
    audit = pd.read_csv(os.path.join(S4, "stage4_carried_findings_audit.tsv"), sep="\t")
    auditj = load_json_strict(os.path.join(S4, "stage4_carried_findings_audit.json"))
    b3 = load_json_strict(os.path.join(S3, "stage3_bounds_summary.json"))
    s3s = load_json_strict(os.path.join(S3, "stage3_scaled_neutral_summary.json"))

    # 1 Benchmark sensitivity independent recomputation from directional counts
    msi = ms.set_index("species_key")
    legacy_pi_dir = md.legacy_core_mm.astype(float) / md.legacy_core_aligned.astype(float)
    b_all = md.groupby("species_key").legacy_core_mm.sum() / md.groupby("species_key").legacy_core_aligned.sum()
    fr_mask = md.is_frozen_gc_pair.astype(bool)
    fr = md[fr_mask]
    b_fr = fr.groupby("species_key").legacy_core_mm.sum() / fr.groupby("species_key").legacy_core_aligned.sum()
    b_orig = legacy_pi_dir.groupby(md.species_key).mean()
    b_med = legacy_pi_dir.groupby(md.species_key).median()
    for nm, b in [("original_direction_mean", b_orig), ("all187_base_weighted", b_all),
                  ("frozen_pair_base_weighted", b_fr), ("direction_median", b_med)]:
        b = b.reindex(msi.index).astype(float)
        verr = float(np.max(np.abs(bdf[nm].to_numpy() - b.to_numpy())))
        add("benchmark_" + nm + "_table_value_error", verr, "<1e-12", verr, verr < 1e-12)
        exp = bsum4["definitions"][nm]
        add("benchmark_" + nm + "_matched_below", int((msi.matched_core_pi < b).sum()),
            str(exp["matched_below_benchmark_n"]), int((msi.matched_core_pi < b).sum()) - exp["matched_below_benchmark_n"],
            int((msi.matched_core_pi < b).sum()) == exp["matched_below_benchmark_n"])
        add("benchmark_" + nm + "_below_exact", int((b < msi.exact_pair_pi_snv_mean).sum()),
            str(exp["benchmark_below_exact_n"]), int((b < msi.exact_pair_pi_snv_mean).sum()) - exp["benchmark_below_exact_n"],
            int((b < msi.exact_pair_pi_snv_mean).sum()) == exp["benchmark_below_exact_n"])
        med_be = float((b / msi.exact_pair_pi_snv_mean).median())
        add("benchmark_" + nm + "_median_over_exact", med_be, str(exp["median_benchmark_over_exact"]),
            abs(med_be - exp["median_benchmark_over_exact"]), abs(med_be - exp["median_benchmark_over_exact"]) < 1e-12)
        med_mb = float((msi.matched_core_pi / b).median())
        add("benchmark_" + nm + "_median_matched_over_benchmark", med_mb, str(exp["median_matched_over_benchmark"]),
            abs(med_mb - exp["median_matched_over_benchmark"]), abs(med_mb - exp["median_matched_over_benchmark"]) < 1e-12)
    add("benchmark_original_recomputed_note", "recomputed" in bsum4["recomputation"], True, 0,
        "recomputed" in bsum4["recomputation"] and "not imported" in bsum4["recomputation"])
    add("benchmark_frozen_direction_count", int(fr_mask.sum()), "177", int(fr_mask.sum()) - 177, int(fr_mask.sum()) == 177)
    add("benchmark_variable_species", ",".join(bsum4["variable_matched_below_species"]),
        "anniella_stebbinsi,melopsittacus_undulatus,notamacropus_eugenii,saimiri_boliviensis", 0,
        bsum4["variable_matched_below_species"] == ["anniella_stebbinsi", "melopsittacus_undulatus", "notamacropus_eugenii", "saimiri_boliviensis"])
    add("benchmark_exact_above_matched_all", int(bsum4["exact_pair_above_matched_core_all_definitions"]), "89", 0,
        int(bsum4["exact_pair_above_matched_core_all_definitions"]) == 89)
    add("benchmark_turs_original_recomputed", float(bsum4["tursiops"]["original"]), str(float(b_orig.loc["tursiops_truncatus"])),
        abs(bsum4["tursiops"]["original"] - float(b_orig.loc["tursiops_truncatus"])),
        abs(bsum4["tursiops"]["original"] - float(b_orig.loc["tursiops_truncatus"])) < 1e-15)
    add("benchmark_saimiri_all_weighted_recomputed", float(bsum4["saimiri"]["all187_weighted"]), str(float(b_all.loc["saimiri_boliviensis"])),
        abs(bsum4["saimiri"]["all187_weighted"] - float(b_all.loc["saimiri_boliviensis"])),
        abs(bsum4["saimiri"]["all187_weighted"] - float(b_all.loc["saimiri_boliviensis"])) < 1e-15)

    # 2 Sparse site-set thresholds and metadata
    add("site_set_counts_representative_all_extra", [ss["n_representative_site_sets"], ss["n_all_recovered_site_sets"],
        ss["n_coordinate_only_site_set_groups"]], [28, 36, 8], 0,
        [ss["n_representative_site_sets"], ss["n_all_recovered_site_sets"], ss["n_coordinate_only_site_set_groups"]] == [28, 36, 8])
    add("site_set_counts_match_stage3", [ss["n_representative_site_sets"], ss["n_all_recovered_site_sets"]],
        [len(b3["representative_site_set_envelopes"]), len(b3["site_set_envelopes"])], 0,
        ss["n_representative_site_sets"] == len(b3["representative_site_set_envelopes"]) and
        ss["n_all_recovered_site_sets"] == len(b3["site_set_envelopes"]))
    add("site_threshold_rows_n", len(thr), "11", len(thr) - 11, len(thr) == 11)
    add("site_all_thresholds_below_benchmark", bool(thr.union_max_below_required.all()), True, 0,
        bool(thr.union_max_below_required.all()) and float(thr.union_gc_max.max()) < BENCH)
    # JSON empty rows must contain null, not NaN
    empty_rows = [r for r in ss["threshold_table_rows"] if r["n_coord_observations"] == 0]
    add("site_empty_threshold_json_nulls", len(empty_rows), ">=1", len(empty_rows), len(empty_rows) >= 1 and
        all(r["coord_gc_min"] is None and r["coord_gc_max"] is None for r in empty_rows))
    add("site_threshold0_reproduces_all_union",
        [float(thr.loc[thr.min_support == 0, "union_gc_min"].iloc[0]), float(thr.loc[thr.min_support == 0, "union_gc_max"].iloc[0])],
        [0.304, 0.8433734939759037], 0,
        abs(float(thr.loc[thr.min_support == 0, "union_gc_min"].iloc[0]) - 0.304) < 1e-12 and
        abs(float(thr.loc[thr.min_support == 0, "union_gc_max"].iloc[0]) - 0.8433734939759037) < 1e-12)
    add("site_threshold5000_returns_representative", float(thr.loc[thr.min_support == 5000, "union_gc_max"].iloc[0]),
        str(b3["representative_site_set_envelope"][1]),
        abs(float(thr.loc[thr.min_support == 5000, "union_gc_max"].iloc[0]) - b3["representative_site_set_envelope"][1]),
        abs(float(thr.loc[thr.min_support == 5000, "union_gc_max"].iloc[0]) - b3["representative_site_set_envelope"][1]) < 1e-12)
    add("site_representative_gap", float(ss["gap_representative"]), str(BENCH - b3["representative_site_set_envelope"][1]),
        abs(ss["gap_representative"] - (BENCH - b3["representative_site_set_envelope"][1])),
        abs(ss["gap_representative"] - (BENCH - b3["representative_site_set_envelope"][1])) < 1e-12)
    add("site_all_gap", float(ss["gap_all_recovered"]), str(BENCH - b3["matched_empirical_envelope_union"][1]),
        abs(ss["gap_all_recovered"] - (BENCH - b3["matched_empirical_envelope_union"][1])),
        abs(ss["gap_all_recovered"] - (BENCH - b3["matched_empirical_envelope_union"][1])) < 1e-12)
    add("site_max_contributor_support", int(ss["max_contributor"]["support"]), "83",
        int(ss["max_contributor"]["support"]) - 83, int(ss["max_contributor"]["support"]) == 83)
    add("site_max_contributor_gc", float(ss["max_contributor"]["gc_fraction"]), "0.843373493976",
        abs(ss["max_contributor"]["gc_fraction"] - 0.843373493976),
        abs(ss["max_contributor"]["gc_fraction"] - 0.843373493976) < 1e-12)
    add("site_coord_total_callable", int(ss["total_coordinate_only_callable"]), "23876",
        int(ss["total_coordinate_only_callable"]) - 23876, int(ss["total_coordinate_only_callable"]) == 23876)
    add("site_scaled_all_counts", [ss["stage3_scaled_neutral_summary"]["all_recovered"]["positive_feasible_n"],
        ss["stage3_scaled_neutral_summary"]["all_recovered"]["s001_n"],
        ss["stage3_scaled_neutral_summary"]["all_recovered"]["infeasible_n"]], [513, 492, 95], 0,
        [ss["stage3_scaled_neutral_summary"]["all_recovered"]["positive_feasible_n"],
         ss["stage3_scaled_neutral_summary"]["all_recovered"]["s001_n"],
         ss["stage3_scaled_neutral_summary"]["all_recovered"]["infeasible_n"]] == [513, 492, 95])
    add("site_scaled_rep_counts", [ss["stage3_scaled_neutral_summary"]["representative"]["positive_feasible_n"],
        ss["stage3_scaled_neutral_summary"]["representative"]["s001_n"],
        ss["stage3_scaled_neutral_summary"]["representative"]["infeasible_n"]], [506, 158, 102], 0,
        [ss["stage3_scaled_neutral_summary"]["representative"]["positive_feasible_n"],
         ss["stage3_scaled_neutral_summary"]["representative"]["s001_n"],
         ss["stage3_scaled_neutral_summary"]["representative"]["infeasible_n"]] == [506, 158, 102])

    # 3 Residual exact-core bounds independently recomputed from direction rows
    ro = pd.read_csv(os.path.join(S3, "stage3_residual_overlap.tsv"), sep="\t")
    frozen_set = set(md.loc[md.is_frozen_gc_pair.astype(bool), "direction"])
    def metrics_from_rows(df):
        call = int(df.residual_exact_core_callable.sum())
        res_gc = float((df.residual_exact_core_query_gc.sum() + df.residual_exact_core_target_gc.sum()) / (2.0 * call))
        res_pi = float(df.residual_exact_core_mismatches.sum() / call)
        mcall = int(df.matched_outside_joint_callable.sum())
        mgc = float((df.matched_outside_joint_query_gc.sum() + df.matched_outside_joint_target_gc.sum()) / (2.0 * mcall))
        mpi = float(df.matched_outside_joint_mismatches.sum() / mcall)
        ucall = int(df.unmatched_residual_callable.sum())
        ugc = float((df.unmatched_residual_query_gc.sum() + df.unmatched_residual_target_gc.sum()) / (2.0 * ucall))
        upi = float(df.unmatched_residual_mismatches.sum() / ucall)
        return dict(exact_core_callable=int(df.exact_core_callable.sum()),
                    recovered_both_callable=int(df.recovered_both_core_callable.sum()),
                    residual_callable=call, residual_gc_frac=res_gc, residual_pi=res_pi,
                    matched_outside_joint_callable=mcall, matched_outside_joint_gc_frac=mgc, matched_outside_joint_pi=mpi,
                    unmatched_residual_callable=ucall, unmatched_residual_gc_frac=ugc, unmatched_residual_pi=upi,
                    direction_count=int(len(df)),
                    directions_with_matched_outside_joint=int((df.matched_outside_joint_callable > 0).sum()))
    for label, df_scope in [("all187", ro), ("frozen_pair_directions", ro[ro.direction.isin(frozen_set)])]:
        row = res[res.scope == label].iloc[0]
        exp = metrics_from_rows(df_scope)
        for col in ["exact_core_callable", "recovered_both_callable", "residual_callable",
                    "matched_outside_joint_callable", "unmatched_residual_callable",
                    "direction_count", "directions_with_matched_outside_joint"]:
            add("residual_" + label + "_" + col, int(row[col]), str(exp[col]), int(row[col]) - exp[col], int(row[col]) == exp[col])
        for col in ["residual_gc_frac", "residual_pi", "matched_outside_joint_gc_frac",
                    "matched_outside_joint_pi", "unmatched_residual_gc_frac", "unmatched_residual_pi"]:
            add("residual_" + label + "_" + col, float(row[col]), str(exp[col]), abs(float(row[col]) - exp[col]),
                abs(float(row[col]) - exp[col]) < 1e-12)
        add("residual_" + label + "_identity_sum", int(row.residual_callable),
            str(int(row.matched_outside_joint_callable) + int(row.unmatched_residual_callable)), 0,
            int(row.residual_callable) == int(row.matched_outside_joint_callable) + int(row.unmatched_residual_callable))
        add("residual_" + label + "_identity_total", int(row.exact_core_callable),
            str(int(row.recovered_both_callable) + int(row.residual_callable)), 0,
            int(row.exact_core_callable) == int(row.recovered_both_callable) + int(row.residual_callable))
        add("residual_" + label + "_upper_below_benchmark", bool(row.upper_below_required), True, 0, bool(row.upper_below_required))
        gap_err = abs(float(row.gap_required_minus_unmatched_upper) - (BENCH - float(row.unmatched_combined_bound_hi)))
        add("residual_" + label + "_gap", float(row.gap_required_minus_unmatched_upper), str(BENCH - float(row.unmatched_combined_bound_hi)),
            gap_err, gap_err < 1e-12)
    add("residual_direction_counts", [int(res[res.scope == "all187"].iloc[0].direction_count),
        int(res[res.scope == "frozen_pair_directions"].iloc[0].direction_count)], [187, 177], 0,
        int(res[res.scope == "all187"].iloc[0].direction_count) == 187 and int(res[res.scope == "frozen_pair_directions"].iloc[0].direction_count) == 177)
    add("residual_identity_flags", [rs["identities"]["all187_residual_sum_matches_residual"],
        rs["identities"]["all187_recovered_plus_residual_matches_exact_core"],
        rs["identities"]["frozen_pair_directions_residual_sum_matches_residual"],
        rs["identities"]["frozen_pair_directions_recovered_plus_residual_matches_exact_core"]], [True] * 4, 0,
        all(rs["identities"][k] for k in ["all187_residual_sum_matches_residual", "all187_recovered_plus_residual_matches_exact_core",
            "frozen_pair_directions_residual_sum_matches_residual", "frozen_pair_directions_recovered_plus_residual_matches_exact_core"]))
    add("residual_computed_matches_stage3_summary", bool(rs["computed_residuals_match_stage3_summary"]), True, 0,
        bool(rs["computed_residuals_match_stage3_summary"]))
    add("residual_all187_values", [int(res[res.scope == "all187"].iloc[0].residual_callable),
        int(res[res.scope == "frozen_pair_directions"].iloc[0].residual_callable)], [19531263137, 18507470274], 0,
        int(res[res.scope == "all187"].iloc[0].residual_callable) == 19531263137 and
        int(res[res.scope == "frozen_pair_directions"].iloc[0].residual_callable) == 18507470274)

    # 4 Focal bounds, conditional benchmark connection and strict inequality
    add("focal_stage3_benchmark_value", float(fs["stage3_aggregate_requirement_benchmark"]), str(BENCH),
        abs(fs["stage3_aggregate_requirement_benchmark"] - BENCH), abs(fs["stage3_aggregate_requirement_benchmark"] - BENCH) < 1e-15)
    add("focal_benchmark_explicitly_conditional", "conditional" in fs["comparison_scope"].lower() and "aggregate" in fs["stage3_definition"].lower() and "min_f" in fs["stage3_definition"], True, 0,
        "conditional" in fs["comparison_scope"].lower() and "aggregate" in fs["stage3_definition"].lower() and "min_f" in fs["stage3_definition"])
    add("focal_mapping_explicit", "p_f=p_copy" in fs["focal_benchmark_connection"] and "p_bg" in fs["focal_benchmark_connection"], True, 0,
        "p_f=p_copy" in fs["focal_benchmark_connection"] and "p_bg" in fs["focal_benchmark_connection"])
    rep_lo, rep_hi = b3["representative_site_set_envelope"]
    all_lo, all_hi = b3["matched_empirical_envelope_union"]
    P_lo, P_hi = b3["whole_genome_envelope"]
    add("focal_breakpoint_assumption_note", "0.119718" in fs["breakpoint_assumption_note"] and "0.464834" in fs["breakpoint_assumption_note"] and "0.855908" in fs["breakpoint_assumption_note"] and "run" not in fs["breakpoint_assumption_note"], True, 0,
        "0.119718" in fs["breakpoint_assumption_note"] and "0.464834" in fs["breakpoint_assumption_note"] and "0.855908" in fs["breakpoint_assumption_note"])
    for label, (E_lo, E_hi) in [("representative", (rep_lo, rep_hi)), ("all_recovered", (all_lo, all_hi))]:
        fb_env_exp = (E_hi - P_lo) / (BENCH - P_lo)
        fb_unc_exp = E_hi / BENCH
        fb_env = float(fs["nonfocal_envelope_breakpoints_strict_above"][label])
        fb_unc = float(fs["unconstrained_nonfocal_breakpoints_strict_above"][label])
        add("focal_" + label + "_nonfocal_envelope_breakpoint", fb_env, str(fb_env_exp), abs(fb_env - fb_env_exp), abs(fb_env - fb_env_exp) < 1e-12)
        add("focal_" + label + "_unconstrained_breakpoint", fb_unc, str(fb_unc_exp), abs(fb_unc - fb_unc_exp), abs(fb_unc - fb_unc_exp) < 1e-12)
        add("focal_" + label + "_nonfocal_envelope_breakpoint_upper", float(fs["breakpoint_upper_values"]["nonfocal_envelope"][label]),
            str(BENCH), abs(fs["breakpoint_upper_values"]["nonfocal_envelope"][label] - BENCH),
            abs(fs["breakpoint_upper_values"]["nonfocal_envelope"][label] - BENCH) < 1e-12)
        add("focal_" + label + "_unconstrained_breakpoint_upper", float(fs["breakpoint_upper_values"]["unconstrained_nonfocal"][label]),
            str(BENCH), abs(fs["breakpoint_upper_values"]["unconstrained_nonfocal"][label] - BENCH),
            abs(fs["breakpoint_upper_values"]["unconstrained_nonfocal"][label] - BENCH) < 1e-12)
        add("focal_" + label + "_strict_default_envelope_at_breakpoint_false", bool(fs["strict_exclusion_at_breakpoint"]["nonfocal_envelope"][label]), False, 0,
            bool(fs["strict_exclusion_at_breakpoint"]["nonfocal_envelope"][label]) is False)
        add("focal_" + label + "_strict_unconstrained_at_breakpoint_false", bool(fs["strict_exclusion_at_breakpoint"]["unconstrained_nonfocal"][label]), False, 0,
            bool(fs["strict_exclusion_at_breakpoint"]["unconstrained_nonfocal"][label]) is False)
        delta_f = 1e-7
        hi_env_above = min(max((E_hi - (1 - (fb_env + delta_f)) * P_lo) / (fb_env + delta_f), 0.0), 1.0)
        hi_unc_above = min(1.0, E_hi / (fb_unc + delta_f))
        add("focal_" + label + "_strict_env_above_breakpoint", float(hi_env_above < BENCH), True, 0, hi_env_above < BENCH)
        add("focal_" + label + "_strict_unc_above_breakpoint", float(hi_unc_above < BENCH), True, 0, hi_unc_above < BENCH)
    add("focal_unconstrained_model_declared", "max(0,(E_lo-(1-f))/f)" in fs["unconstrained_nonfocal_model"] and "f=1" in fs["unconstrained_nonfocal_model"], True, 0,
        "max(0,(E_lo-(1-f))/f)" in fs["unconstrained_nonfocal_model"] and "f=1" in fs["unconstrained_nonfocal_model"])
    ferr = uerr = 0.0
    strict_mismatch = 0
    strict_unc_mismatch = 0
    for r in foc.itertuples(index=False):
        E_lo, E_hi = (rep_lo, rep_hi) if r.envelope == "representative" else (all_lo, all_hi)
        lo = min(max((E_lo - (1 - r.f) * P_hi) / r.f, 0.0), 1.0)
        hi = min(max((E_hi - (1 - r.f) * P_lo) / r.f, 0.0), 1.0)
        ferr = max(ferr, abs(lo - r.p_f_lo), abs(hi - r.p_f_hi))
        lo_u = max(0.0, (E_lo - (1 - r.f)) / r.f) if r.f > 0 else 0.0
        hi_u = min(1.0, E_hi / r.f) if r.f > 0 else 1.0
        uerr = max(uerr, abs(lo_u - r.unconstrained_p_f_lo), abs(hi_u - r.unconstrained_p_f_hi))
        if bool(r.strictly_below_benchmark_with_nonfocal_envelope) != (bool(r.p_f_hi < BENCH)):
            strict_mismatch += 1
        if bool(r.strictly_below_benchmark_with_unconstrained_nonfocal) != (bool(hi_u < BENCH)):
            strict_unc_mismatch += 1
        if abs(r.breakpoint_nonfocal_envelope_strict_above - fs["nonfocal_envelope_breakpoints_strict_above"][r.envelope]) > 1e-12:
            strict_mismatch += 1
        if abs(r.breakpoint_unconstrained_nonfocal_strict_above - fs["unconstrained_nonfocal_breakpoints_strict_above"][r.envelope]) > 1e-12:
            strict_unc_mismatch += 1
    add("focal_grid_formula_error", ferr, "<1e-12", ferr, ferr < 1e-12)
    add("focal_unconstrained_grid_formula_error", uerr, "<1e-12", uerr, uerr < 1e-12)
    add("focal_strict_flags_match_inequalities", [strict_mismatch, strict_unc_mismatch], [0, 0], str([strict_mismatch, strict_unc_mismatch]), strict_mismatch == 0 and strict_unc_mismatch == 0)
    u1 = foc[(foc.envelope == "all_recovered") & (foc.f == 1.0)].iloc[0]
    u01 = foc[(foc.envelope == "representative") & (foc.f == 0.1)].iloc[0]
    r012 = foc[(foc.envelope == "representative") & (foc.f == 0.12)].iloc[0]
    add("focal_unconstrained_f1_equals_envelope", [float(u1.unconstrained_p_f_lo), float(u1.unconstrained_p_f_hi)], [all_lo, all_hi], 0,
        abs(u1.unconstrained_p_f_lo - all_lo) < 1e-12 and abs(u1.unconstrained_p_f_hi - all_hi) < 1e-12)
    add("focal_unconstrained_small_f_broad", [float(u01.unconstrained_p_f_lo), float(u01.unconstrained_p_f_hi)], [0.0, 1.0], 0,
        u01.unconstrained_p_f_lo == 0.0 and u01.unconstrained_p_f_hi == 1.0)
    add("focal_at_012_rep_interpretations_distinguished",
        [float(r012.p_f_hi), float(r012.unconstrained_p_f_lo), float(r012.unconstrained_p_f_hi),
         bool(r012.strictly_below_benchmark_with_nonfocal_envelope), bool(r012.strictly_below_benchmark_with_unconstrained_nonfocal)],
        [0.9839487275, 0.0, 1.0, True, False], 0,
        abs(r012.p_f_hi - 0.9839487275) < 1e-8 and r012.unconstrained_p_f_lo == 0.0 and r012.unconstrained_p_f_hi == 1.0 and
        bool(r012.strictly_below_benchmark_with_nonfocal_envelope) and not bool(r012.strictly_below_benchmark_with_unconstrained_nonfocal))

    # 5 Census endpoint
    add("census_rows_n", len(ep), "3", len(ep) - 3, len(ep) == 3)
    add("census_exact_endpoint_nc", int(eps["endpoint_nc"]), "1618744682", 0, int(eps["endpoint_nc"]) == 1618744682)
    add("census_exact_threshold", float(eps["exact_endpoint_threshold"]), "0.988627583271",
        abs(eps["exact_endpoint_threshold"] - 0.9886275832707766), abs(eps["exact_endpoint_threshold"] - 0.9886275832707766) < 1e-12)
    add("census_truncated_threshold", float(eps["truncated_threshold"]), "0.988624759330",
        abs(eps["truncated_threshold"] - 0.9886247593296352), abs(eps["truncated_threshold"] - 0.9886247593296352) < 1e-12)
    add("census_endpoint_shift", float(eps["endpoint_minus_truncated"]), "2.82394114137e-06",
        abs(eps["endpoint_minus_truncated"] - 2.8239411413721882e-06), abs(eps["endpoint_minus_truncated"] - 2.8239411413721882e-06) < 1e-12)
    add("census_refined_matches_exact", float(eps["refined_minus_exact"]), "0.0", abs(eps["refined_minus_exact"]), abs(eps["refined_minus_exact"]) < 1e-12)
    add("census_endpoint_grid_membership", [eps["endpoint_in_truncated_grid"], eps["endpoint_in_exact_grid"], eps["endpoint_in_refined_grid"]], [False, True, True], 0,
        eps["endpoint_in_truncated_grid"] is False and eps["endpoint_in_exact_grid"] is True and eps["endpoint_in_refined_grid"] is True)
    add("census_shift_small_vs_gap", float(eps["endpoint_shift_fraction_of_gap"]), "<1e-4", float(eps["endpoint_shift_fraction_of_gap"]), float(eps["endpoint_shift_fraction_of_gap"]) < 1e-4)
    add("census_grid_mask_counts", [int(ep.loc[ep.grid == "truncated_4001", "mask_points"].iloc[0]),
        int(ep.loc[ep.grid == "exact_endpoint_4002", "mask_points"].iloc[0]),
        int(ep.loc[ep.grid == "refined_8002", "mask_points"].iloc[0])], [968, 969, 1936], 0,
        [int(ep.loc[ep.grid == "truncated_4001", "mask_points"].iloc[0]),
         int(ep.loc[ep.grid == "exact_endpoint_4002", "mask_points"].iloc[0]),
         int(ep.loc[ep.grid == "refined_8002", "mask_points"].iloc[0])] == [968, 969, 1936])

    # 6 Carried-forward findings audit
    add("carried_findings_audit_rows_n", len(audit), "3", len(audit) - 3, len(audit) == 3)
    add("carried_findings_audit_ids", ";".join(audit.audit_id.tolist()),
        "T7_c_assay_and_provenance;T8_all187_denominator_accounting;T9_exact_source_mask_reconciliation", 0,
        audit.audit_id.tolist() == ["T7_c_assay_and_provenance", "T8_all187_denominator_accounting", "T9_exact_source_mask_reconciliation"])
    add("carried_findings_all_identities_hold", bool(audit.all_identities_hold.all() and auditj["all_carried_finding_identities_hold"]), True, 0,
        bool(audit.all_identities_hold.all() and auditj["all_carried_finding_identities_hold"]))
    c_metrics = json.loads(audit.loc[audit.audit_id == "T7_c_assay_and_provenance", "key_metrics"].iloc[0])
    l_metrics = json.loads(audit.loc[audit.audit_id == "T8_all187_denominator_accounting", "key_metrics"].iloc[0])
    e_metrics = json.loads(audit.loc[audit.audit_id == "T9_exact_source_mask_reconciliation", "key_metrics"].iloc[0])
    add("audit_T7_provenance_counts", [c_metrics["matched_directions"], c_metrics["matched_assay_status_ok"],
        c_metrics["current_mask_present"], c_metrics["current_mask_relative_paths_existing"], c_metrics["exact_present"]],
        [187, 187, 185, 185, 185], 0,
        [c_metrics["matched_directions"], c_metrics["matched_assay_status_ok"], c_metrics["current_mask_present"],
         c_metrics["current_mask_relative_paths_existing"], c_metrics["exact_present"]] == [187, 187, 185, 185, 185])
    add("audit_T7_cigar_identity", bool(c_metrics["cigar_eq_plus_x_equals_raw"]) and c_metrics["raw_matched_sum"] == 350727852239, True, 0,
        bool(c_metrics["cigar_eq_plus_x_equals_raw"]) and c_metrics["raw_matched_sum"] == 350727852239)
    add("audit_T8_all187_values", [l_metrics["raw_matched"], l_metrics["repeat_excluded"], l_metrics["callable"],
        l_metrics["core_callable"], l_metrics["core_mismatches"], l_metrics["legacy_core_aligned"], l_metrics["legacy_core_mismatches"]],
        [350727852239, 16760000145, 333967852094, 283559000350, 664336994, 290918036364, 784842767], 0,
        [l_metrics["raw_matched"], l_metrics["repeat_excluded"], l_metrics["callable"], l_metrics["core_callable"],
         l_metrics["core_mismatches"], l_metrics["legacy_core_aligned"], l_metrics["legacy_core_mismatches"]] ==
        [350727852239, 16760000145, 333967852094, 283559000350, 664336994, 290918036364, 784842767])
    add("audit_T8_identities", [l_metrics["raw_minus_repeat_minus_ambiguous_equals_callable"],
        l_metrics["unique_equals_callable"], l_metrics["core_callable_le_callable"]], [True] * 3, 0,
        l_metrics["raw_minus_repeat_minus_ambiguous_equals_callable"] and l_metrics["unique_equals_callable"] and l_metrics["core_callable_le_callable"])
    add("audit_T8_fractions", [l_metrics["matched_callable_fraction"], l_metrics["mismatch_reduction"]],
        [283559000350 / 290918036364, 1 - 664336994 / 784842767], 0,
        abs(l_metrics["matched_callable_fraction"] - 283559000350 / 290918036364) < 1e-12 and
        abs(l_metrics["mismatch_reduction"] - (1 - 664336994 / 784842767)) < 1e-12)
    add("audit_T9_exact_mask_values", [e_metrics["n_directions_assessed"], e_metrics["masked_columns_total"],
        e_metrics["masked_runs_total"], e_metrics["directions_with_masked_columns"],
        e_metrics["aegotheles_forward_masked_columns"], e_metrics["aegotheles_forward_masked_runs"]],
        [185, 28909, 1028, 147, 776, 28], 0,
        [e_metrics["n_directions_assessed"], e_metrics["masked_columns_total"], e_metrics["masked_runs_total"],
         e_metrics["directions_with_masked_columns"], e_metrics["aegotheles_forward_masked_columns"],
         e_metrics["aegotheles_forward_masked_runs"]] == [185, 28909, 1028, 147, 776, 28])
    add("audit_T9_status_and_error", [e_metrics["all_status_recovered"], e_metrics["source_mask_x_run_parameter_all_20"],
        e_metrics["max_abs_source_pi_reconstruction_error"], e_metrics["target_cols_identity"]], [True, True, 0.0, True], 0,
        e_metrics["all_status_recovered"] and e_metrics["source_mask_x_run_parameter_all_20"] and
        e_metrics["max_abs_source_pi_reconstruction_error"] == 0.0 and e_metrics["target_cols_identity"])

    # 7 Dispositions, discovery note and report coverage
    add("dispositions_n", len(disp), "9", len(disp) - 9, len(disp) == 9)
    exp_ids = ["T1_coordinate_matching_dual_mask", "T2_benchmark_estimand_spread", "T3_sparse_site_set_influence",
               "T4_census_endpoint_discretization", "T5_residual_exact_core_composition", "T6_focal_site_composition",
               "T7_c_assay_and_provenance", "T8_all187_denominator_accounting", "T9_exact_source_mask_reconciliation"]
    add("dispositions_ids", ";".join(disp.id.tolist()), ";".join(exp_ids), 0, disp.id.tolist() == exp_ids)
    add("dispositions_all_populated", bool(disp.evidence.notna().all() and (disp.evidence.astype(str).str.len() > 0).all()
        and disp.finding.notna().all() and disp.remaining.notna().all()), True, 0,
        bool(disp.evidence.notna().all() and (disp.evidence.astype(str).str.len() > 0).all() and disp.finding.notna().all() and disp.remaining.notna().all()))
    t3 = disp.loc[disp.id == "T3_sparse_site_set_influence", "finding"].iloc[0]
    t5 = disp.loc[disp.id == "T5_residual_exact_core_composition", "finding"].iloc[0]
    t6 = disp.loc[disp.id == "T6_focal_site_composition", "finding"].iloc[0]
    add("disposition_T3_site_set_counts", "28" in t3 and "36" in t3, True, 0, "28" in t3 and "36" in t3)
    add("disposition_T5_frozen_177", "177" in t5, True, 0, "177" in t5)
    add("disposition_T6_conditional_strict", "conditional" in t6.lower() and "strict" in t6.lower() and "aggregate" in t6.lower(), True, 0,
        "conditional" in t6.lower() and "strict" in t6.lower() and "aggregate" in t6.lower())
    disc = os.path.join(REPO, ".pi", "dialectic", "runs", "d-20261229T121003-2056f532", "discoveries", "stage-4.md")
    dtxt = open(disc).read() if os.path.isfile(disc) else ""
    add("discovery_note_present_with_required_headings", os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]),
        True, 0, os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]))
    add("discovery_note_covers_all_findings_and_tensions", all(x in dtxt for x in ["T7", "T8", "T9", "benchmark", "census", "focal", "residual", "coordinate"]),
        True, 0, all(x in dtxt for x in ["T7", "T8", "T9", "benchmark", "census", "focal", "residual", "coordinate"]))
    add("discovery_note_conditional_focal_scope", "conditional" in dtxt.lower() and "strict" in dtxt.lower() and "177" in dtxt and "28" in dtxt and "36" in dtxt,
        True, 0, "conditional" in dtxt.lower() and "strict" in dtxt.lower() and "177" in dtxt and "28" in dtxt and "36" in dtxt)
    add("discovery_note_distinguishes_focal_breakpoint_models", all(x in dtxt for x in ["0.119718", "0.762987", "0.464834", "0.855908", "0.12"]), True, 0,
        all(x in dtxt for x in ["0.119718", "0.762987", "0.464834", "0.855908", "0.12"]))
    add("discovery_note_mask_threshold_language", "run-length threshold" in dtxt and "not a fixed run length" in dtxt, True, 0,
        "run-length threshold" in dtxt and "not a fixed run length" in dtxt)

    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(S4, "stage4_validation.tsv"), sep="\t", index=False)
    out = dict(all_validations_passed=True, n_checks=int(len(vdf)),
               benchmark_species_rows=int(len(bdf)),
               site_thresholds=int(len(thr)),
               residual_direction_counts=[187, 177],
               residual_upper_below_benchmark=bool(res[res.scope == "all187"].iloc[0].upper_below_required),
               focal_nonfocal_envelope_breakpoints_strict_above=fs["nonfocal_envelope_breakpoints_strict_above"],
               focal_unconstrained_nonfocal_breakpoints_strict_above=fs["unconstrained_nonfocal_breakpoints_strict_above"],
               endpoint_shift=float(eps["endpoint_minus_truncated"]),
               carried_findings_identities_hold=bool(audit.all_identities_hold.all()))
    with open(os.path.join(S4, "stage4_validation.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
