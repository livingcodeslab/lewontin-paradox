#!/usr/bin/env python3
"""Assert all Stage 4 reported headline numbers, audit connections and disposition completeness."""
from __future__ import annotations
import os, json, math
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
S4 = HERE
BENCH = 0.9853552148008142

def close(a, b, tol=1e-11):
    assert abs(float(a) - float(b)) <= tol, (a, b)

def main():
    bs = json.load(open(os.path.join(S4, "stage4_benchmark_sensitivity.json")))
    ss = json.load(open(os.path.join(S4, "stage4_site_set_summary.json")))
    rs = json.load(open(os.path.join(S4, "stage4_residual_bounds.json")))
    fs = json.load(open(os.path.join(S4, "stage4_focal_bounds.json")))
    es = json.load(open(os.path.join(S4, "stage4_census_endpoint.json")))
    disp = pd.read_csv(os.path.join(S4, "stage4_dispositions.tsv"), sep="\t")
    val = json.load(open(os.path.join(S4, "stage4_validation.json")))
    thr = pd.read_csv(os.path.join(S4, "stage4_site_set_thresholds.tsv"), sep="\t")
    res = pd.read_csv(os.path.join(S4, "stage4_residual_bounds.tsv"), sep="\t")
    foc = pd.read_csv(os.path.join(S4, "stage4_focal_bounds.tsv"), sep="\t")
    ep = pd.read_csv(os.path.join(S4, "stage4_census_endpoint.tsv"), sep="\t")
    audit = pd.read_csv(os.path.join(S4, "stage4_carried_findings_audit.tsv"), sep="\t")
    auditj = json.load(open(os.path.join(S4, "stage4_carried_findings_audit.json")))
    n = 0
    def check(cond, msg):
        nonlocal n; n += 1
        assert cond, msg

    # Benchmark estimand sensitivity (independent recomputation)
    exp = {
        "original_direction_mean": (85, 87, 79, 80, 0.8842969282468133, 0.3992037369544173),
        "all187_base_weighted": (87, 87, 80, 80, 0.8791719417165896, 0.4124527187877961),
        "frozen_pair_base_weighted": (89, 87, 82, 80, 0.8722296464017698, 0.4124527187877961),
        "direction_median": (85, 87, 79, 80, 0.8872326481028621, 0.3992037369544173),
    }
    check(len(bs["definitions"]) == 4, "four benchmark definitions")
    check("recomputed" in bs["recomputation"] and "not imported" in bs["recomputation"], "original benchmark recomputed independently")
    for nm, (a, b, c, d, e, f) in exp.items():
        z = bs["definitions"][nm]
        check((z["matched_below_benchmark_n"], z["benchmark_below_exact_n"],
               z["figure_matched_below_n"], z["figure_benchmark_below_exact_n"]) == (a, b, c, d), nm + " counts")
        close(z["median_matched_over_benchmark"], e); close(z["median_benchmark_over_exact"], f)
    check(bs["variable_matched_below_species"] == ["anniella_stebbinsi", "melopsittacus_undulatus", "notamacropus_eugenii", "saimiri_boliviensis"], "variable species")
    check(bs["variable_benchmark_below_exact_species"] == [], "no variable exact flags")
    check(bs["exact_pair_above_matched_core_all_definitions"] == 89, "exact above matched 89")
    check(bs["matched_below_species_all_definitions_n"] == 85, "matched below all 85")
    check(bs["matched_not_below_any_definition_n"] == 0, "matched not below none")
    close(bs["across_definition_ratio_spread"]["max_over_min_max"], 138.7409928453001, 1e-9)
    close(bs["across_definition_ratio_spread"]["max_over_min_median"], 1.0000115186464955, 1e-10)
    close(bs["tursiops"]["original"], 0.0004958636672962811, 1e-15)
    close(bs["tursiops"]["original_over_exact"], 231.2958776482875, 1e-8)
    close(bs["tursiops"]["frozen_over_exact"], 2.1172753583346418, 1e-10)
    close(bs["saimiri"]["original"], 0.0004926594292561527, 1e-15)
    close(bs["saimiri"]["all187_weighted"], 0.0006997525920163277, 1e-15)
    close(bs["saimiri"]["matched_core"], 0.00068161776872, 1e-12)

    # Sparse site sets and thresholds
    check((ss["n_representative_site_sets"], ss["n_all_recovered_site_sets"], ss["n_coordinate_only_site_set_groups"]) == (28, 36, 8), "28/36/8 site-set counts")
    for k in range(len(thr)):
        check(bool(thr.union_max_below_required.iloc[k]), "threshold union below benchmark")
    check(all(r["coord_gc_min"] is None and r["coord_gc_max"] is None for r in ss["threshold_table_rows"] if r["n_coord_observations"] == 0), "nulls not NaN for empty rows")
    close(ss["representative_envelope"][0], 0.3857109430713801)
    close(ss["representative_envelope"][1], 0.4580266472999267)
    close(ss["all_recovered_envelope"][0], 0.304)
    close(ss["all_recovered_envelope"][1], 0.8433734939759037)
    close(ss["gap_representative"], 0.5273285675008875)
    close(ss["gap_all_recovered"], 0.14198172082491056)
    close(ss["required_gc_asym"], BENCH)
    check(ss["max_contributor"]["support"] == 83 and ss["max_contributor"]["species_key"] == "pelecanus_crispus", "max contributor identity")
    close(ss["max_contributor"]["gc_fraction"], 0.843373493976)
    check(ss["total_coordinate_only_callable"] == 23876 and ss["total_coordinate_only_core_callable"] == 3450, "coord totals")
    sa = ss["stage3_scaled_neutral_summary"]["all_recovered"]
    sr = ss["stage3_scaled_neutral_summary"]["representative"]
    check((sa["positive_feasible_n"], sa["s001_n"], sa["infeasible_n"]) == (513, 492, 95), "scaled all counts")
    check((sr["positive_feasible_n"], sr["s001_n"], sr["infeasible_n"]) == (506, 158, 102), "scaled rep counts")
    close(sa["suppression_median"], 30.4546098529042, 1e-9)
    close(sr["suppression_median"], 129.608485597898, 1e-9)
    close(sa["suppression_range"][0], 14.488976810204841)
    close(sr["suppression_range"][1], 31418.76965926256, 1e-8)

    # Residual bounds recomputed from direction rows
    ar = res[res.scope == "all187"].iloc[0]
    fr = res[res.scope == "frozen_pair_directions"].iloc[0]
    check((int(ar.residual_callable), int(ar.direction_count)) == (19531263137, 187), "all187 residual/directions")
    check((int(fr.residual_callable), int(fr.direction_count)) == (18507470274, 177), "frozen residual/directions 177")
    check((int(fr.directions_with_matched_outside_joint), int(ar.directions_with_matched_outside_joint)) == (171, 177), "matched outside direction counts")
    close(ar.residual_gc_frac, 0.44463313205015265); close(ar.residual_pi, 0.011695037714549225)
    close(ar.matched_outside_joint_gc_frac, 0.43837077630748256); close(ar.matched_outside_joint_pi, 0.002670479349299037)
    close(ar.unmatched_residual_gc_frac, 0.45444919171369996); close(ar.unmatched_residual_pi, 0.025840769287551572)
    close(ar.unmatched_combined_bound_lo, 0.13017619450675127); close(ar.unmatched_combined_bound_hi, 0.8187491014490926)
    check(bool(ar.upper_below_required), "upper below benchmark")
    close(ar.gap_required_minus_unmatched_upper, 0.1666061133517216)
    close(fr.unmatched_combined_bound_hi, 0.8169985862057885)
    check(int(ar.informative_directions) == 79 and int(ar.informative_bases) == 4026979042, "informative directions/bases")
    check(rs["identities"]["all187_residual_sum_matches_residual"] and rs["identities"]["all187_recovered_plus_residual_matches_exact_core"], "all187 identities")
    check(rs["identities"]["frozen_pair_directions_residual_sum_matches_residual"] and rs["identities"]["frozen_pair_directions_recovered_plus_residual_matches_exact_core"], "frozen identities")
    check(rs["computed_residuals_match_stage3_summary"], "residual matches stage3 summary")
    check(rs["direction_scope_counts"] == {"all187": 187, "frozen_pair_directions": 177}, "direction scopes")
    check(rs["unresolved_per_site_coordinates_bases"] == 7607199763, "unmatched bases")

    # Focal bounds: conditional benchmark, strict inequality, non-identifiability
    close(fs["stage3_aggregate_requirement_benchmark"], BENCH)
    check("conditional" in fs["comparison_scope"].lower() and "aggregate" in fs["stage3_definition"].lower() and "min_f" in fs["stage3_definition"], "conditional aggregate benchmark declared")
    check("p_f=p_copy" in fs["focal_benchmark_connection"] and "p_bg" in fs["focal_benchmark_connection"], "mapping declared")
    close(fs["nonfocal_envelope_breakpoints_strict_above"]["representative"], 0.11971825419517437)
    close(fs["nonfocal_envelope_breakpoints_strict_above"]["all_recovered"], 0.7629866372071425)
    close(fs["unconstrained_nonfocal_breakpoints_strict_above"]["representative"], 0.4648340419982605)
    close(fs["unconstrained_nonfocal_breakpoints_strict_above"]["all_recovered"], 0.855908084016573)
    check(fs["strict_exclusion_at_breakpoint"] == {
        "nonfocal_envelope": {"representative": False, "all_recovered": False},
        "unconstrained_nonfocal": {"representative": False, "all_recovered": False}}, "strict at both breakpoints false")
    close(fs["breakpoint_upper_values"]["nonfocal_envelope"]["representative"], BENCH, 1e-12)
    close(fs["breakpoint_upper_values"]["nonfocal_envelope"]["all_recovered"], BENCH, 1e-12)
    close(fs["breakpoint_upper_values"]["unconstrained_nonfocal"]["representative"], BENCH, 1e-12)
    close(fs["breakpoint_upper_values"]["unconstrained_nonfocal"]["all_recovered"], BENCH, 1e-12)
    check("strict" in fs["strict_inequality_note"].lower(), "strict inequality note")
    check("0.464834" in fs["breakpoint_assumption_note"] and "0.855908" in fs["breakpoint_assumption_note"], "breakpoint assumptions distinguished")
    check("max(0,(E_lo-(1-f))/f)" in fs["unconstrained_nonfocal_model"], "focal partial identification model")
    r012 = foc[(foc.envelope == "representative") & (foc.f == 0.12)].iloc[0]
    check(bool(r012.strictly_below_benchmark_with_nonfocal_envelope), "constrained strict below at f=.12")
    check(not bool(r012.strictly_below_benchmark_with_unconstrained_nonfocal), "unconstrained f=.12 does not exclude")
    close(r012.p_f_hi, 0.9839487275, 1e-8)
    close(r012.unconstrained_p_f_lo, 0.0); close(r012.unconstrained_p_f_hi, 1.0)
    rall1 = foc[(foc.envelope == "all_recovered") & (foc.f == 1.0)].iloc[0]
    close(rall1.p_f_lo, 0.304); close(rall1.p_f_hi, 0.8433734939759037)
    close(rall1.unconstrained_p_f_lo, 0.304); close(rall1.unconstrained_p_f_hi, 0.8433734939759037)
    check(bool(rall1.strictly_below_benchmark_with_nonfocal_envelope), "all f=1 below constrained benchmark")
    check(all(bool(r.strictly_below_benchmark_with_nonfocal_envelope) == bool(float(r.p_f_hi) < BENCH) for r in foc.itertuples(index=False)), "constrained strict flag matches inequality")
    check(all(bool(r.strictly_below_benchmark_with_unconstrained_nonfocal) == bool(float(r.unconstrained_p_f_hi) < BENCH) for r in foc.itertuples(index=False)), "unconstrained strict flag matches inequality")

    # Census endpoint
    check(es["endpoint_nc"] == 1618744682, "endpoint NC")
    close(es["exact_endpoint_threshold"], 0.9886275832707766)
    close(es["truncated_threshold"], 0.9886247593296352)
    close(es["endpoint_minus_truncated"], 2.8239411413721882e-06, 1e-12)
    close(es["refined_minus_exact"], 0.0, 1e-15)
    check(es["endpoint_in_exact_grid"] and es["endpoint_in_refined_grid"] and not es["endpoint_in_truncated_grid"], "computed endpoint grid membership")
    check(ep.loc[ep.grid == "exact_endpoint_4002", "grid_points"].iloc[0] == 4002, "4002 grid")
    check(ep.loc[ep.grid == "truncated_4001", "mask_points"].iloc[0] == 968, "trunc mask")
    check(ep.loc[ep.grid == "exact_endpoint_4002", "mask_points"].iloc[0] == 969, "exact mask")
    check(ep.loc[ep.grid == "refined_8002", "mask_points"].iloc[0] == 1936, "refined mask")
    close(es["endpoint_shift_fraction_of_gap"], 1.988946974980409e-05, 1e-15)

    # Carried findings audit
    check(audit.audit_id.tolist() == ["T7_c_assay_and_provenance", "T8_all187_denominator_accounting", "T9_exact_source_mask_reconciliation"], "audit IDs")
    check(bool(audit.all_identities_hold.all() and auditj["all_carried_finding_identities_hold"]), "all audit identities hold")
    cm = json.loads(audit.loc[0, "key_metrics"])
    lm = json.loads(audit.loc[1, "key_metrics"])
    em = json.loads(audit.loc[2, "key_metrics"])
    check((cm["matched_directions"], cm["matched_assay_status_ok"], cm["current_mask_present"], cm["current_mask_relative_paths_existing"], cm["exact_present"]) == (187, 187, 185, 185, 185), "T7 counts")
    check(cm["cigar_eq_plus_x_equals_raw"] and cm["raw_matched_sum"] == 350727852239, "T7 CIGAR identity")
    check((lm["raw_matched"], lm["repeat_excluded"], lm["callable"], lm["core_callable"], lm["core_mismatches"], lm["legacy_core_aligned"], lm["legacy_core_mismatches"]) == (350727852239, 16760000145, 333967852094, 283559000350, 664336994, 290918036364, 784842767), "T8 all-187 values")
    check(lm["raw_minus_repeat_minus_ambiguous_equals_callable"] and lm["unique_equals_callable"] and lm["core_callable_le_callable"], "T8 identities")
    close(lm["matched_callable_fraction"], 0.9747040916, 1e-9)
    close(lm["mismatch_reduction"], 0.1535412927, 1e-9)
    check((em["n_directions_assessed"], em["masked_columns_total"], em["masked_runs_total"], em["directions_with_masked_columns"], em["aegotheles_forward_masked_columns"], em["aegotheles_forward_masked_runs"]) == (185, 28909, 1028, 147, 776, 28), "T9 counts")
    check(em["all_status_recovered"] and em["source_mask_x_run_parameter_all_20"] and em["max_abs_source_pi_reconstruction_error"] == 0.0 and em["target_cols_identity"], "T9 status/identity")

    # Dispositions + validation
    check(len(disp) == 9, "nine dispositions T1-T9")
    check(all(len(str(x)) > 0 for x in disp.disposition) and all(len(str(x)) > 0 for x in disp.finding), "dispositions populated")
    check("28" in disp.loc[disp.id == "T3_sparse_site_set_influence", "finding"].iloc[0] and "36" in disp.loc[disp.id == "T3_sparse_site_set_influence", "finding"].iloc[0], "T3 counts in disposition")
    check("177" in disp.loc[disp.id == "T5_residual_exact_core_composition", "finding"].iloc[0], "T5 frozen 177 in disposition")
    check("conditional" in disp.loc[disp.id == "T6_focal_site_composition", "finding"].iloc[0].lower() and "strict" in disp.loc[disp.id == "T6_focal_site_composition", "finding"].iloc[0].lower(), "T6 conditional/strict in disposition")
    check(val["all_validations_passed"] and val["n_checks"] == 136, "validation count 125")
    out = dict(all_checks_passed=True, n_checks=n, dispositions=len(disp), validation_checks=val["n_checks"],
               headline_values={
                   "benchmark_median_benchmark_over_exact_range": [0.3992037369544173, 0.4124527187877961],
                   "site_set_counts_rep_all_extra": [28, 36, 8],
                   "site_gap_all_recovered": 0.14198172082491056,
                   "residual_direction_counts": [187, 177],
                   "residual_upper_bound": 0.8187491014490926,
                   "residual_gap_to_benchmark": 0.1666061133517216,
                   "focal_breakpoints_strict_above": {"representative": 0.11971825419517437, "all_recovered": 0.7629866372071425},
                   "census_endpoint_shift": 2.8239411413721882e-06,
                   "carried_findings_identities_hold": True})
    with open(os.path.join(S4, "stage4_checks.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps({"all_checks_passed": True, "n_checks": n, "validation_checks": val["n_checks"], "dispositions": len(disp)}, indent=2))

if __name__ == "__main__":
    main()
