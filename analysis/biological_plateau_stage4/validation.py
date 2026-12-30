#!/usr/bin/env python3
"""Independent checks for Stage 4 stress tests and dispositions."""
from __future__ import annotations
import os, json, math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = os.path.join(REPO, "analysis", "biological_plateau_stage3")
S4 = HERE
REQ_ASYM = 0.9853552148008142


def main():
    checks = []
    def add(name, val, ref, err, ok=True):
        checks.append(dict(check=name, value=str(val), reference=str(ref), error=str(err), ok=bool(ok)))
        if not ok:
            raise AssertionError((name, val, ref, err))

    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    cd = pd.read_csv(os.path.join(S2, "stage2_empirical_core_denominators.tsv"), sep="\t")
    bdf = pd.read_csv(os.path.join(S4, "stage4_benchmark_sensitivity.tsv"), sep="\t")
    bsum = json.load(open(os.path.join(S4, "stage4_benchmark_sensitivity.json")))
    thr = pd.read_csv(os.path.join(S4, "stage4_site_set_thresholds.tsv"), sep="\t")
    ss = json.load(open(os.path.join(S4, "stage4_site_set_summary.json")))
    res = pd.read_csv(os.path.join(S4, "stage4_residual_bounds.tsv"), sep="\t")
    rs = json.load(open(os.path.join(S4, "stage4_residual_bounds.json")))
    foc = pd.read_csv(os.path.join(S4, "stage4_focal_bounds.tsv"), sep="\t")
    fs = json.load(open(os.path.join(S4, "stage4_focal_bounds.json")))
    ep = pd.read_csv(os.path.join(S4, "stage4_census_endpoint.tsv"), sep="\t")
    eps = json.load(open(os.path.join(S4, "stage4_census_endpoint.json")))
    disp = pd.read_csv(os.path.join(S4, "stage4_dispositions.tsv"), sep="\t")
    b3 = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    s3s = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))

    # 1 Benchmark sensitivity independent recomputation
    msi = ms.set_index("species_key")
    b_orig = cd.set_index("species_key")["pi_core_mean"].reindex(msi.index)
    b_all = md.groupby("species_key").legacy_core_mm.sum() / md.groupby("species_key").legacy_core_aligned.sum()
    fr = md[md.is_frozen_gc_pair.astype(bool)]
    b_fr = fr.groupby("species_key").legacy_core_mm.sum() / fr.groupby("species_key").legacy_core_aligned.sum()
    b_med = md.groupby("species_key").legacy_pi_core.median()
    for nm, b in [("original_direction_mean", b_orig), ("all187_base_weighted", b_all),
                  ("frozen_pair_base_weighted", b_fr), ("direction_median", b_med)]:
        b = b.reindex(msi.index).astype(float)
        verr = float(np.max(np.abs(bdf[nm].to_numpy() - b.to_numpy())))
        add("benchmark_" + nm + "_value_error", verr, "<1e-12", verr, verr < 1e-12)
        exp = bsum["definitions"][nm]
        add("benchmark_" + nm + "_matched_below", int((msi.matched_core_pi < b).sum()),
            str(exp["matched_below_benchmark_n"]), int((msi.matched_core_pi < b).sum()) - exp["matched_below_benchmark_n"],
            int((msi.matched_core_pi < b).sum()) == exp["matched_below_benchmark_n"])
        add("benchmark_" + nm + "_below_exact", int((b < msi.exact_pair_pi_snv_mean).sum()),
            str(exp["benchmark_below_exact_n"]), int((b < msi.exact_pair_pi_snv_mean).sum()) - exp["benchmark_below_exact_n"],
            int((b < msi.exact_pair_pi_snv_mean).sum()) == exp["benchmark_below_exact_n"])
        add("benchmark_" + nm + "_median_over_exact",
            float((b / msi.exact_pair_pi_snv_mean).median()),
            str(exp["median_benchmark_over_exact"]),
            abs(float((b / msi.exact_pair_pi_snv_mean).median()) - exp["median_benchmark_over_exact"]),
            abs(float((b / msi.exact_pair_pi_snv_mean).median()) - exp["median_benchmark_over_exact"]) < 1e-12)
    add("benchmark_variable_species", ",".join(bsum["variable_matched_below_species"]),
        "anniella_stebbinsi,melopsittacus_undulatus,notamacropus_eugenii,saimiri_boliviensis", 0,
        bsum["variable_matched_below_species"] == ["anniella_stebbinsi", "melopsittacus_undulatus", "notamacropus_eugenii", "saimiri_boliviensis"])
    add("benchmark_exact_above_matched_all", int(bsum["exact_pair_above_matched_core_all_definitions"]), "89", 0,
        int(bsum["exact_pair_above_matched_core_all_definitions"]) == 89)
    add("benchmark_all_definitions_median_ratio_range",
        [min(v["median_benchmark_over_exact"] for v in bsum["definitions"].values()),
         max(v["median_benchmark_over_exact"] for v in bsum["definitions"].values())],
        [0.3992037369531553, 0.4124527187877961], 0,
        min(v["median_benchmark_over_exact"] for v in bsum["definitions"].values()) >= 0.3992 and
        max(v["median_benchmark_over_exact"] for v in bsum["definitions"].values()) <= 0.4125)
    tur = msi.loc["tursiops_truncatus"]; sai = msi.loc["saimiri_boliviensis"]
    add("benchmark_turs_original_over_exact", float(tur.legacy_pi_core_over_exact_pair_mean), "231.295877648",
        abs(float(tur.legacy_pi_core_over_exact_pair_mean) - 231.295877648),
        abs(float(tur.legacy_pi_core_over_exact_pair_mean) - 231.295877648) < 1e-8)
    add("benchmark_saimiri_original", float(sai.legacy_benchmark_pi_core_original), "0.000492659429256",
        abs(float(sai.legacy_benchmark_pi_core_original) - 0.000492659429256),
        abs(float(sai.legacy_benchmark_pi_core_original) - 0.000492659429256) < 1e-12)

    # 2 Sparse site-set thresholds and observation support
    add("site_threshold_rows_n", len(thr), "11", len(thr) - 11, len(thr) == 11)
    add("site_all_thresholds_below_required", bool(thr.union_max_below_required.all()), True, 0,
        bool(thr.union_max_below_required.all()) and float(thr.union_gc_max.max()) < REQ_ASYM)
    add("site_threshold0_reproduces_all_union",
        [float(thr.loc[thr.min_support == 0, "union_gc_min"].iloc[0]), float(thr.loc[thr.min_support == 0, "union_gc_max"].iloc[0])],
        [0.304, 0.8433734939759037], 0,
        abs(float(thr.loc[thr.min_support == 0, "union_gc_min"].iloc[0]) - 0.304) < 1e-12 and
        abs(float(thr.loc[thr.min_support == 0, "union_gc_max"].iloc[0]) - 0.8433734939759037) < 1e-12)
    add("site_threshold5000_returns_representative", float(thr.loc[thr.min_support == 5000, "union_gc_max"].iloc[0]),
        0.4580266472999267, abs(float(thr.loc[thr.min_support == 5000, "union_gc_max"].iloc[0]) - 0.4580266472999267),
        abs(float(thr.loc[thr.min_support == 5000, "union_gc_max"].iloc[0]) - 0.4580266472999267) < 1e-12)
    add("site_representative_gap", float(ss["gap_representative"]), "0.527328567501",
        abs(ss["gap_representative"] - 0.5273285675008875), abs(ss["gap_representative"] - 0.5273285675008875) < 1e-12)
    add("site_all_gap", float(ss["gap_all_recovered"]), "0.141981720825",
        abs(ss["gap_all_recovered"] - 0.14198172082491056), abs(ss["gap_all_recovered"] - 0.14198172082491056) < 1e-12)
    add("site_max_contributor_support", int(ss["max_contributor"]["support"]), "83",
        int(ss["max_contributor"]["support"]) - 83, int(ss["max_contributor"]["support"]) == 83)
    add("site_max_contributor_gc", float(ss["max_contributor"]["gc_fraction"]), "0.843373493976",
        abs(ss["max_contributor"]["gc_fraction"] - 0.843373493976),
        abs(ss["max_contributor"]["gc_fraction"] - 0.843373493976) < 1e-12)
    add("site_coord_total_callable", int(ss["total_coordinate_only_callable"]), "23876",
        int(ss["total_coordinate_only_callable"]) - 23876, int(ss["total_coordinate_only_callable"]) == 23876)
    add("site_scaled_all_positive", int(ss["stage3_scaled_neutral_summary"]["all_recovered"]["positive_feasible_n"]), "513",
        int(ss["stage3_scaled_neutral_summary"]["all_recovered"]["positive_feasible_n"]) - 513,
        int(ss["stage3_scaled_neutral_summary"]["all_recovered"]["positive_feasible_n"]) == 513)
    add("site_scaled_rep_s001", int(ss["stage3_scaled_neutral_summary"]["representative"]["s001_n"]), "158",
        int(ss["stage3_scaled_neutral_summary"]["representative"]["s001_n"]) - 158,
        int(ss["stage3_scaled_neutral_summary"]["representative"]["s001_n"]) == 158)
    add("site_scaled_rep_median", float(ss["stage3_scaled_neutral_summary"]["representative"]["suppression_median"]),
        "129.608485598", abs(ss["stage3_scaled_neutral_summary"]["representative"]["suppression_median"] - 129.608485597898),
        abs(ss["stage3_scaled_neutral_summary"]["representative"]["suppression_median"] - 129.608485597898) < 1e-9)

    # 3 Residual bounds
    allrow = res[res.scope == "all187"].iloc[0]
    froz = res[res.scope == "frozen_pair_directions"].iloc[0]
    add("residual_all_callable", int(allrow.residual_callable), "19531263137",
        int(allrow.residual_callable) - 19531263137, int(allrow.residual_callable) == 19531263137)
    add("residual_all_gc", float(allrow.residual_gc_frac), "0.444633132050",
        abs(allrow.residual_gc_frac - 0.44463313205015265), abs(allrow.residual_gc_frac - 0.44463313205015265) < 1e-12)
    add("residual_all_pi", float(allrow.residual_pi), "0.011695037715",
        abs(allrow.residual_pi - 0.011695037714549225), abs(allrow.residual_pi - 0.011695037714549225) < 1e-12)
    add("residual_unmatched_upper", float(allrow.unmatched_combined_bound_hi), "0.818749101449",
        abs(allrow.unmatched_combined_bound_hi - 0.8187491014490926), abs(allrow.unmatched_combined_bound_hi - 0.8187491014490926) < 1e-12)
    add("residual_upper_below_required", bool(allrow.upper_below_required), True, 0, bool(allrow.upper_below_required))
    add("residual_gap_to_required", float(allrow.gap_required_minus_unmatched_upper), "0.166606113352",
        abs(allrow.gap_required_minus_unmatched_upper - 0.1666061133517216), abs(allrow.gap_required_minus_unmatched_upper - 0.1666061133517216) < 1e-12)
    add("residual_identity_all", int(rs["identities"]["all187_residual_sum"]), "19531263137",
        int(rs["identities"]["all187_residual_sum"]) - 19531263137, int(rs["identities"]["all187_residual_sum"]) == 19531263137)
    add("residual_identity_recovered_plus", int(rs["identities"]["all187_recovered_plus_residual"]), "211262292748",
        int(rs["identities"]["all187_recovered_plus_residual"]) - 211262292748, int(rs["identities"]["all187_recovered_plus_residual"]) == 211262292748)
    add("residual_frozen_callable", int(froz.residual_callable), "18507470274",
        int(froz.residual_callable) - 18507470274, int(froz.residual_callable) == 18507470274)
    add("residual_inside_bounds", bool(allrow.unmatched_combined_bound_lo <= allrow.unmatched_residual_gc_frac <= allrow.unmatched_combined_bound_hi), True, 0,
        bool(allrow.unmatched_combined_bound_lo <= allrow.unmatched_residual_gc_frac <= allrow.unmatched_combined_bound_hi))
    add("residual_info_directions", int(allrow.informative_directions), "79", int(allrow.informative_directions) - 79, int(allrow.informative_directions) == 79)

    # 4 Focal bounds
    add("focal_unconstrained_model_declared", str(fs["unconstrained_nonfocal_model"]), "partial identification formula", 0,
        "max(0,(E_lo-(1-f))/f)" in fs["unconstrained_nonfocal_model"] and "f=1" in fs["unconstrained_nonfocal_model"])
    rep_lo, rep_hi = b3["representative_site_set_envelope"]
    all_lo, all_hi = b3["matched_empirical_envelope_union"]
    P_lo, P_hi = b3["whole_genome_envelope"]
    fmin_rep = (rep_hi - P_lo) / (REQ_ASYM - P_lo)
    fmin_all = (all_hi - P_lo) / (REQ_ASYM - P_lo)
    add("focal_fmin_rep", float(fs["f_min_to_exclude_required"]["representative"]), str(fmin_rep),
        abs(fs["f_min_to_exclude_required"]["representative"] - fmin_rep),
        abs(fs["f_min_to_exclude_required"]["representative"] - fmin_rep) < 1e-12)
    add("focal_fmin_all", float(fs["f_min_to_exclude_required"]["all_recovered"]), str(fmin_all),
        abs(fs["f_min_to_exclude_required"]["all_recovered"] - fmin_all),
        abs(fs["f_min_to_exclude_required"]["all_recovered"] - fmin_all) < 1e-12)
    # verify every grid row formula
    ferr = 0.0
    for r in foc.itertuples(index=False):
        E_lo, E_hi = (rep_lo, rep_hi) if r.envelope == "representative" else (all_lo, all_hi)
        lo = min(max((E_lo - (1-r.f)*P_hi)/r.f, 0.0), 1.0)
        hi = min(max((E_hi - (1-r.f)*P_lo)/r.f, 0.0), 1.0)
        ferr = max(ferr, abs(lo-r.p_f_lo), abs(hi-r.p_f_hi))
    add("focal_grid_formula_error", ferr, "<1e-12", ferr, ferr < 1e-12)
    uerr = 0.0
    for r in foc.itertuples(index=False):
        E_lo, E_hi = (rep_lo, rep_hi) if r.envelope == "representative" else (all_lo, all_hi)
        lo_u = max(0.0, (E_lo - (1.0 - r.f)) / r.f) if r.f > 0 else 0.0
        hi_u = min(1.0, E_hi / r.f) if r.f > 0 else 1.0
        uerr = max(uerr, abs(lo_u - r.unconstrained_p_f_lo), abs(hi_u - r.unconstrained_p_f_hi))
    add("focal_unconstrained_grid_formula_error", uerr, "<1e-12", uerr, uerr < 1e-12)
    u1 = foc[(foc.envelope == "all_recovered") & (foc.f == 1.0)].iloc[0]
    u01 = foc[(foc.envelope == "representative") & (foc.f == 0.1)].iloc[0]
    add("focal_unconstrained_f1_equals_envelope", [float(u1.unconstrained_p_f_lo), float(u1.unconstrained_p_f_hi)], [all_lo, all_hi], 0,
        abs(u1.unconstrained_p_f_lo - all_lo) < 1e-12 and abs(u1.unconstrained_p_f_hi - all_hi) < 1e-12)
    add("focal_unconstrained_small_f_not_point", [float(u01.unconstrained_p_f_lo), float(u01.unconstrained_p_f_hi)], [0.0, 1.0], 0,
        u01.unconstrained_p_f_lo == 0.0 and u01.unconstrained_p_f_hi == 1.0)
    r012 = foc[(foc.envelope == "representative") & (foc.f == 0.12)].iloc[0]
    r010 = foc[(foc.envelope == "representative") & (foc.f == 0.1)].iloc[0]
    add("focal_rep_012_excludes", bool(r012.excludes_required_gc), True, 0, bool(r012.excludes_required_gc))
    add("focal_rep_010_does_not_exclude", bool(r010.excludes_required_gc), False, 0, not bool(r010.excludes_required_gc))

    # 5 Census endpoint
    add("census_rows_n", len(ep), "3", len(ep) - 3, len(ep) == 3)
    add("census_exact_endpoint_nc", int(eps["endpoint_nc"]), "1618744682", 0, int(eps["endpoint_nc"]) == 1618744682)
    add("census_exact_threshold", float(eps["exact_endpoint_threshold"]), "0.988627583271",
        abs(eps["exact_endpoint_threshold"] - 0.9886275832707766),
        abs(eps["exact_endpoint_threshold"] - 0.9886275832707766) < 1e-12)
    add("census_truncated_threshold", float(eps["truncated_threshold"]), "0.988624759330",
        abs(eps["truncated_threshold"] - 0.9886247593296352),
        abs(eps["truncated_threshold"] - 0.9886247593296352) < 1e-12)
    add("census_endpoint_shift", float(eps["endpoint_minus_truncated"]), "2.82394114137e-06",
        abs(eps["endpoint_minus_truncated"] - 2.8239411413721882e-06),
        abs(eps["endpoint_minus_truncated"] - 2.8239411413721882e-06) < 1e-12)
    add("census_refined_matches_exact", float(eps["refined_minus_exact"]), "0.0", abs(eps["refined_minus_exact"]), abs(eps["refined_minus_exact"]) < 1e-12)
    add("census_exact_endpoint_in_grid", [bool(eps["endpoint_in_truncated_grid"]), bool(eps["endpoint_in_exact_grid"]), bool(eps["endpoint_in_refined_grid"])], [False, True, True], 0,
        eps["endpoint_in_truncated_grid"] is False and eps["endpoint_in_exact_grid"] is True and eps["endpoint_in_refined_grid"] is True)
    add("census_shift_small_vs_gap", float(eps["endpoint_shift_fraction_of_gap"]), "<1e-4", float(eps["endpoint_shift_fraction_of_gap"]),
        float(eps["endpoint_shift_fraction_of_gap"]) < 1e-4)

    # 6 Dispositions completeness
    add("dispositions_n", len(disp), "6", len(disp) - 6, len(disp) == 6)
    exp_ids = ["T1_coordinate_matching_dual_mask", "T2_benchmark_estimand_spread", "T3_sparse_site_set_influence",
               "T4_census_endpoint_discretization", "T5_residual_exact_core_composition", "T6_focal_site_composition"]
    add("dispositions_ids", ";".join(disp.id.tolist()), ";".join(exp_ids), 0, disp.id.tolist() == exp_ids)
    add("dispositions_all_have_evidence", bool(disp.evidence.notna().all() and (disp.evidence.astype(str).str.len() > 0).all()), True, 0,
        bool(disp.evidence.notna().all() and (disp.evidence.astype(str).str.len() > 0).all()))
    disc = os.path.join(REPO, ".pi", "dialectic", "runs", "d-20261229T121003-2056f532", "discoveries", "stage-4.md")
    dtxt = open(disc).read() if os.path.isfile(disc) else ""
    add("discovery_note_present_with_required_headings", os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]),
        True, 0, os.path.isfile(disc) and all(h in dtxt for h in ["## Findings", "## Surprises", "## Open questions"]))

    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(S4, "stage4_validation.tsv"), sep="\t", index=False)
    out = dict(all_validations_passed=True, n_checks=int(len(vdf)),
               benchmark_species_rows=int(len(bdf)),
               site_thresholds=int(len(thr)),
               residual_upper_below_required=bool(allrow.upper_below_required),
               focal_fmin_rep=float(fmin_rep), focal_fmin_all=float(fmin_all),
               endpoint_shift=float(eps["endpoint_minus_truncated"]))
    json.dump(out, open(os.path.join(S4, "stage4_validation.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
