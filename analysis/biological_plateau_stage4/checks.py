#!/usr/bin/env python3
"""Assert all Stage 4 reported headline numbers and disposition completeness."""
from __future__ import annotations
import os, json, math
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
S4 = HERE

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
    n = 0
    def check(cond, msg):
        nonlocal n; n += 1
        assert cond, msg

    # Benchmark estimand sensitivity
    exp = {
        "original_direction_mean": (85, 87, 79, 80, 0.8842969282463846, 0.3992037369531553),
        "all187_base_weighted": (87, 87, 80, 80, 0.8791719417165896, 0.4124527187877961),
        "frozen_pair_base_weighted": (89, 87, 82, 80, 0.8722296464017698, 0.4124527187877961),
        "direction_median": (85, 87, 79, 80, 0.8872326481027536, 0.39920373695451516),
    }
    check(len(bs["definitions"]) == 4, "four benchmark definitions")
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
    close(bs["across_definition_ratio_spread"]["max_over_min_median"], 1.00001151865, 1e-8)
    close(bs["tursiops"]["original_over_exact"], 231.295877648, 1e-8)
    close(bs["tursiops"]["frozen_over_exact"], 2.11727535833, 1e-10)
    close(bs["saimiri"]["original"], 0.000492659429256, 1e-12)
    close(bs["saimiri"]["all187_weighted"], 0.000699752592016, 1e-12)
    close(bs["saimiri"]["matched_core"], 0.00068161776872, 1e-12)

    # Sparse site sets and thresholds
    check(n > 0, "")
    for k in range(len(thr)):
        check(bool(thr.union_max_below_required.iloc[k]), "threshold union below required")
    close(ss["representative_envelope"][0], 0.3857109430713801)
    close(ss["representative_envelope"][1], 0.4580266472999267)
    close(ss["all_recovered_envelope"][0], 0.304)
    close(ss["all_recovered_envelope"][1], 0.8433734939759037)
    close(ss["gap_representative"], 0.5273285675008875)
    close(ss["gap_all_recovered"], 0.14198172082491056)
    close(ss["required_gc_asym"], 0.9853552148008142)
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

    # Residual bounds
    ar = res[res.scope == "all187"].iloc[0]
    fr = res[res.scope == "frozen_pair_directions"].iloc[0]
    check((int(ar.residual_callable), int(fr.residual_callable)) == (19531263137, 18507470274), "residual sizes")
    close(ar.residual_gc_frac, 0.44463313205015265); close(ar.residual_pi, 0.011695037714549225)
    close(ar.matched_outside_joint_gc_frac, 0.43837077630748256); close(ar.matched_outside_joint_pi, 0.002670479349299037)
    close(ar.unmatched_residual_gc_frac, 0.45444919171369996); close(ar.unmatched_residual_pi, 0.025840769287551572)
    close(ar.unmatched_combined_bound_lo, 0.13017619450675127); close(ar.unmatched_combined_bound_hi, 0.8187491014490926)
    check(bool(ar.upper_below_required), "upper below required")
    close(ar.gap_required_minus_unmatched_upper, 0.1666061133517216)
    close(fr.unmatched_combined_bound_hi, 0.8169985862057885)
    check(rs["identities"]["all187_residual_sum"] == 19531263137 and rs["identities"]["all187_exact_core"] == 211262292748, "residual identity")
    check(rs["unresolved_per_site_coordinates_bases"] == 7607199763, "unmatched bases")

    # Focal bounds
    close(fs["f_min_to_exclude_required"]["representative"], 0.11971825419517437)
    close(fs["f_min_to_exclude_required"]["all_recovered"], 0.7629866372071425)
    check("max(0,(E_lo-(1-f))/f)" in fs["unconstrained_nonfocal_model"], "focal partial identification model")
    check(fs["unconstrained_interval_at_f1"]["representative"] == [0.3857109430713801, 0.4580266472999267], "focal unconstrained f=1 representative")
    r012 = foc[(foc.envelope == "representative") & (foc.f == 0.12)].iloc[0]
    close(r012.p_f_hi, 0.983949, 1e-5)
    check(bool(r012.excludes_required_gc), "0.12 excludes")
    close(r012.unconstrained_p_f_lo, 0.0); close(r012.unconstrained_p_f_hi, 1.0, 1e-9)
    rall1 = foc[(foc.envelope == "all_recovered") & (foc.f == 1.0)].iloc[0]
    close(rall1.p_f_lo, 0.304); close(rall1.p_f_hi, 0.8433734939759037)
    close(rall1.unconstrained_p_f_lo, 0.304); close(rall1.unconstrained_p_f_hi, 0.8433734939759037)
    check(bool(rall1.excludes_required_gc), "all f=1 excludes")

    # Census endpoint
    check(es["endpoint_nc"] == 1618744682, "endpoint NC")
    close(es["exact_endpoint_threshold"], 0.9886275832707766)
    close(es["truncated_threshold"], 0.9886247593296352)
    close(es["endpoint_minus_truncated"], 2.8239411413721882e-06, 1e-12)
    close(es["refined_minus_exact"], 0.0, 1e-15)
    check(es["endpoint_in_exact_grid"] and es["endpoint_in_refined_grid"] and not es["endpoint_in_truncated_grid"],
          "endpoint membership is computed and only present in exact/refined grids")
    check(ep.loc[ep.grid == "exact_endpoint_4002", "grid_points"].iloc[0] == 4002, "4002 grid")
    check(ep.loc[ep.grid == "truncated_4001", "mask_points"].iloc[0] == 968, "trunc mask")
    check(ep.loc[ep.grid == "exact_endpoint_4002", "mask_points"].iloc[0] == 969, "exact mask")
    check(ep.loc[ep.grid == "refined_8002", "mask_points"].iloc[0] == 1936, "refined mask")
    close(es["endpoint_shift_fraction_of_gap"], 1.988946974980409e-05, 1e-15)

    # Dispositions + validation
    check(len(disp) == 6, "six dispositions")
    check(all(len(str(x)) > 0 for x in disp.disposition) and all(len(str(x)) > 0 for x in disp.finding), "dispositions populated")
    check(val["all_validations_passed"] and val["n_checks"] == 65, "validation count")
    json.dump(dict(all_checks_passed=True, n_checks=n, dispositions=len(disp),
                   validation_checks=val["n_checks"],
                   headline_values={
                       "benchmark_median_ratio_range": [0.3992037369531553, 0.4124527187877961],
                       "site_gap_all_recovered": 0.14198172082491056,
                       "residual_upper_bound": 0.8187491014490926,
                       "residual_gap_to_required": 0.1666061133517216,
                       "focal_f_min_representative": 0.11971825419517437,
                       "focal_f_min_all_recovered": 0.7629866372071425,
                       "census_endpoint_shift": 2.8239411413721882e-06}),
              open(os.path.join(S4, "stage4_checks.json"), "w"), indent=2)
    print(json.dumps({"all_checks_passed": True, "n_checks": n, "validation_checks": val["n_checks"], "dispositions": len(disp)}, indent=2))

if __name__ == "__main__":
    main()
