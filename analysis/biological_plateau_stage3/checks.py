#!/usr/bin/env python3
"""Executable assertions for Stage 3 reported numbers (audit-rework version)."""
from __future__ import annotations
import os, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
S3 = HERE


def main():
    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    sc = pd.read_csv(os.path.join(S3, "stage3_crosswalk_species.tsv"), sep="\t")
    fdir = pd.read_csv(os.path.join(S3, "stage3_crosswalk_frozen_pair_directions.tsv"), sep="\t")
    cases = pd.read_csv(os.path.join(S3, "stage3_case_requirements.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(S3, "stage3_background_grid.tsv"), sep="\t")
    scaled = pd.read_csv(os.path.join(S3, "stage3_scaled_neutral.tsv"), sep="\t")
    disc = pd.read_csv(os.path.join(S3, "stage3_discrepancy.tsv"), sep="\t")
    syn = pd.read_csv(os.path.join(S3, "stage3_synthetic_matched_test.tsv"), sep="\t")
    bsyn = pd.read_csv(os.path.join(S3, "stage3_overlap_bound_tests.tsv"), sep="\t")
    bdf = pd.read_csv(os.path.join(S3, "stage3_overlap_bounds.tsv"), sep="\t")
    unav = pd.read_csv(os.path.join(S3, "stage3_unavailable_comparisons.tsv"), sep="\t")
    miss = pd.read_csv(os.path.join(S3, "stage3_missing_scenarios.tsv"), sep="\t")
    exact_sp = pd.read_csv(os.path.join(S3, "stage3_exact_matched_species.tsv"), sep="\t")
    shared_sp = pd.read_csv(os.path.join(S3, "stage3_shared_matched_species.tsv"), sep="\t")
    exact_dir = pd.read_csv(os.path.join(S3, "stage3_exact_matched_directions.tsv"), sep="\t")
    shared_dir = pd.read_csv(os.path.join(S3, "stage3_shared_matched_directions.tsv"), sep="\t")
    shared_rec = pd.read_csv(os.path.join(S3, "stage3_shared_record_summary.tsv"), sep="\t")
    emask = pd.read_csv(os.path.join(S3, "stage3_exact_mask_reconciliation.tsv"), sep="\t")
    s2c = pd.read_csv(os.path.join(S3, "..", "biological_plateau_stage2", "stage2_grid_classifications.tsv"), sep="\t")
    m_emp = json.load(open(os.path.join(S3, "stage3_matched_summary.json")))
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    dsum = json.load(open(os.path.join(S3, "stage3_discrepancy_summary.json")))
    msum = json.load(open(os.path.join(S3, "stage3_model_summary.json")))
    ssum = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))
    esum = json.load(open(os.path.join(S3, "stage3_exact_summary.json")))
    emsum = json.load(open(os.path.join(S3, "stage3_exact_mask_summary.json")))
    val = json.load(open(os.path.join(S3, "stage3_validation.json")))
    vdf = pd.read_csv(os.path.join(S3, "stage3_validation.tsv"), sep="\t")

    assert int(val["n_checks"]) == 225 and val["all_validations_passed"] and len(vdf) == 225
    assert bool(vdf.ok.astype(bool).all())
    # Provenance and local masks
    assert len(sc) == 89 and int(sc.in_figure_data_clean.sum()) == 82
    assert int(sc.in_primary_463.sum()) == 82 and int(sc.in_screened_192.sum()) == 51
    assert len(md) == 187 and (md.matched_assay_status == "ok").all()
    assert len(fdir) == 178 and int(fdir.matched_source_available.sum()) == 177
    assert list(fdir.loc[~fdir.matched_source_available, "direction"]) == ["GCF_029289425.2_vs_GCA_028858825.2"]
    assert int(md.current_mask_present.astype(bool).sum()) == 185
    assert int(md.exact_present.astype(bool).sum()) == 185
    assert md.loc[md.current_mask_present.astype(bool), "current_mask_path"].astype(str).str.startswith(
        "analysis/biological_plateau_stage3/current_masks/").all()
    assert int(md.is_frozen_gc_pair.astype(bool).sum()) == 177
    assert int((~md.is_frozen_gc_pair.astype(bool)).sum()) == 10
    assert int(ms.n_matched_directions.sum()) == 177
    assert len(ms) == 89 and (ms.matched_assay_status == "ok").all()
    # Matched assay totals and species aggregation
    assert int(md.raw_matched.sum()) == 350727852239
    assert int(md.repeat_excluded.sum()) == 16760000145
    assert int(md.unique_matched.sum()) == 333967852094
    assert int(md.callable.sum()) == 333967852094
    assert int(md.gap_query.sum()) == 512239561 and int(md.gap_target.sum()) == 501658422
    assert int(md.ambiguous.sum()) == 0
    assert int(md.core_callable.sum()) == 283559000350 and int(md.core_mismatches.sum()) == 664336994
    fmd = md[md.is_frozen_gc_pair.astype(bool)]
    assert int(fmd.raw_matched.sum()) == 330129730215
    assert int(fmd.repeat_excluded.sum()) == 16338031085
    assert int(fmd.callable.sum()) == 313791699130
    assert int(fmd.core_callable.sum()) == 268602311586
    assert int(fmd.core_mismatches.sum()) == 659154404
    assert abs(float(ms.matched_all_gc_frac.min()) - 0.38572230934816) < 1e-12
    assert abs(float(ms.matched_all_gc_frac.max()) - 0.4569452090875431) < 1e-12
    assert abs(float(ms.matched_core_gc_frac.min()) - 0.3875018068094753) < 1e-12
    assert abs(float(ms.matched_core_gc_frac.max()) - 0.45761472404344006) < 1e-12
    assert abs(float(ms.matched_primary_assembly_gc.median()) - 0.4201648670603994) < 1e-12
    assert abs(float(ms.matched_all_pi.min()) - 1.3410438288416025e-06) < 1e-15
    assert abs(float(ms.matched_all_pi.max()) - 0.011230500068084678) < 1e-12
    assert abs(float(ms.matched_core_pi.min()) - 4.474623344997312e-07) < 1e-15
    assert abs(float(ms.matched_core_pi.max()) - 0.009726065506061733) < 1e-12
    can = ms[ms.species_key == "canis_lupus_baileyi"].iloc[0]
    aeg = ms[ms.species_key == "aegotheles_albertisi"].iloc[0]
    tur = ms[ms.species_key == "tursiops_truncatus"].iloc[0]
    assert can.gc_pair_id == "GCA_048164845.1__GCF_048164855.1"
    assert abs(float(can.matched_core_pi) - 0.0011630997700538077) < 1e-12
    assert abs(float(aeg.matched_core_pi) - 0.005766495849728999) < 1e-12
    assert abs(float(tur.matched_core_pi) - 4.474623344997312e-07) < 1e-15
    assert int(tur.n_matched_directions) == 2 and int(tur.n_extra_legacy_directions) == 2
    assert abs(float(tur.legacy_all187_matched_core_pi) - 0.00054843057065) < 1e-12

    # Exact/shared branch, full-SweepGA shared uniqueness, exact mask reconciliation
    assert int(esum["exact_assay_ok"]) == 185 and int(esum["exact_source_or_mask_unavailable"]) == 2
    assert int(esum["directions_with_shared_records"]) == 185 and int(esum["directions_without_shared_records"]) == 2
    assert int(esum["shared_assay_ok"]) == 185
    assert int(esum["total_shared_records"]) == 2665888
    assert int(shared_rec.exact_records.sum()) == 5889591 and int(shared_rec.sweepga_records.sum()) == 6793190
    assert int(esum["exact_species_ok"]) == 89 and int(esum["shared_species_ok"]) == 89
    assert int(esum["aegotheles_forward_exact_records"]) == 18843
    assert int(esum["aegotheles_forward_shared_records"]) == 11680
    assert int(esum["shared_total_callable"]) == 248112146503
    assert int(esum["shared_total_repeat_excluded"]) == 6783527273
    assert int(esum["shared_total_mismatches"]) == 767417056
    assert int(esum["shared_directions_with_repeat_exclusion"]) == 185
    assert int(esum["aegotheles_forward_shared_repeat_excluded"]) == 9169504
    assert int(esum["aegotheles_forward_shared_callable"]) == 732531693
    assert int(esum["aegotheles_forward_shared_mismatches"]) == 4333330
    assert int(esum["directions_with_exact_core_windows_zero"]) == 10
    assert int(esum["directions_with_all_core_callable_zero"]) == 8
    assert esum["tursiops_frozen_exact_core_pi"] is None
    assert abs(float(esum["tursiops_frozen_shared_core_pi"]) - 4.474623344997312e-07) < 1e-15
    assert abs(float(esum["tursiops_frozen_exact_all_pi"]) - 2.143861833728137e-06) < 1e-15
    assert int(dsum["exact_branch_species_ok"]) == 89
    assert int(dsum["exact_branch_core_available_species_n"]) == 87
    assert dsum["exact_core_unavailable_species"] == ["sternotherus_odoratus", "tursiops_truncatus"]
    assert int(dsum["shared_recoverable_species_n"]) == 89
    assert int(len(unav)) == 191 and int(dsum["unavailable_or_nonidentifiable_n"]) == 102
    assert int(dsum["recoverable_shared_comparison_n"]) == 89
    assert int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()) == 0
    ub = dsum["unavailable_status_breakdown"]
    assert ub == {"focal_site_composition": 89, "cross_branch_diversity": 89,
                  "exact_branch_core_direction": 8, "exact_branch_direction": 2,
                  "exact_branch_core_diversity": 2, "frozen_pair_direction": 1}
    assert int(emsum["n_directions_assessed"]) == 185
    assert emsum["source_mask_x_run_values"] == [20]
    assert int(emsum["total_masked_columns"]) == 28909 and int(emsum["total_masked_runs"]) == 1028
    assert int(emsum["directions_with_masked_columns"]) == 147
    assert int(emsum["directions_with_unmasked_mismatch_count_difference"]) == 147
    assert int(emsum["source_matches_reproduced_n"]) == 185
    assert int(emsum["source_mask_columns_reproduced_n"]) == 185 if "source_mask_columns_reproduced_n" in emsum else int(emsum["source_masked_columns_reproduced_n"]) == 185
    assert int(emsum["source_masked_runs_reproduced_n"]) == 185
    assert int(emsum["source_mismatches_reproduced_n"]) == 185
    assert int(emsum["source_target_cols_reproduced_n"]) == 185
    assert int(emsum["source_pi_reproduced_n"]) == 185
    assert float(emsum["max_abs_source_pi_reconstruction_error"]) == 0.0
    assert emsum["reconciliation_status_counts"] == {"recovered_source_mask_x20_and_target_cols_rule": 185}
    assert int(emsum["aegotheles_forward"]["source_masked_columns"]) == 776
    assert int(emsum["aegotheles_forward"]["source_masked_runs"]) == 28
    assert bool((emask.reconciliation_status == "recovered_source_mask_x20_and_target_cols_rule").all())

    # Synthetic checks and bounds with exact/shared site sets
    assert bool(syn.loc[syn.all_ok.notna(), "all_ok"].astype(bool).all())
    assert bool(syn.loc[syn.ok.notna(), "ok"].astype(bool).all())
    assert int((syn.test == "synthetic_reverse_strand_descending_intervals").sum()) == 1
    assert int((syn.test == "synthetic_repeat_mask_from_full_paf").sum()) == 1
    assert int(syn.loc[syn.test == "repeat_field_repeat_excluded", "observed"].iloc[0]) == 10
    assert int(syn.loc[syn.test == "reverse_field_core_callable", "observed"].iloc[0]) == 30
    assert bsum["all_direct_inside_overlap_bound"] and bsum["all_core_direct_inside_overlap_bound"]
    assert abs(bsum["informative_fraction"] - 88 / 89) < 1e-12
    assert bsum["nonidentifiable_overlap_species"] == ["megaderma_spasma"]
    assert abs(bsum["empirical_conservative_upper"] - 0.8259873393877184) < 1e-12
    assert abs(bsum["informative_core_bound_envelope"][1] - 0.8259873393877184) < 1e-12
    assert abs(bsum["core_informative_fraction"] - 86 / 89) < 1e-12
    assert bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]
    assert bsum["synthetic_tests_all_ok"] and bsyn.ok.all()
    assert abs(bsum["exact_primary_envelope"][1] - 0.458008461589) < 1e-12
    assert abs(bsum["matched_empirical_envelope_union"][1] - 0.458008461589) < 1e-12
    assert abs(bsum["matched_empirical_envelope_union"][0] - 0.3857109430713801) < 1e-12
    assert len(bsum["site_set_envelopes"]) == 10
    assert int(bsum["focal_site_nonidentifiable_count"]) == 89
    assert int(bsum["unavailable_comparisons"]) == 90

    # Discrepancy with consistent all-187 and frozen-pair denominators
    assert abs(float(ms.matched_core_pi.median()) - 0.00191688035649) < 1e-12
    assert abs(float(ms.legacy_benchmark_pi_core.median()) - 0.00239193913979) < 1e-12
    assert abs(float(ms.exact_pair_pi_snv_mean.median()) - 0.00621619405) < 1e-12
    assert int((ms.matched_core_pi < ms.legacy_benchmark_pi_core).sum()) == 89
    assert int((ms.legacy_benchmark_pi_core < ms.exact_pair_pi_snv_mean).sum()) == 87
    assert int(dsum["matched_core_outside_exact_pair_range_n"]) == 89
    assert int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]) == 82
    assert int(dsum["exact_core_outside_exact_pair_range_n"]) == 87
    assert abs(float(dsum["matched_core_mm_below_legacy_fraction"]) - 0.15354129268544303) < 1e-12
    assert abs(float(dsum["matched_core_callable_fraction_of_legacy"]) - 0.9747040915510914) < 1e-12
    assert abs(float(dsum["frozen_matched_core_mm_below_legacy_fraction"]) - 0.15289841840707885) < 1e-12
    assert abs(float(dsum["frozen_matched_core_callable_fraction_of_legacy"]) - 0.9737142525342922) < 1e-12
    assert float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]) == 0.0
    assert abs(float(dsum["matched_core_over_legacy_median"]) - 0.8722296464027667) < 1e-12
    assert abs(float(dsum["matched_core_over_legacy_range"][0]) - 0.04849945498448399) < 1e-12
    assert abs(float(dsum["matched_core_over_legacy_range"][1]) - 0.9740839498089557) < 1e-12
    assert abs(float(dsum["legacy_over_exact_median"]) - 0.41245271878847906) < 1e-12
    assert abs(float(dsum["matched_core_over_exact_median"]) - 0.33902509811249487) < 1e-12
    assert abs(float(dsum["exact_core_over_exact_median"]) - 0.4576134899312579) < 1e-12
    assert abs(float(dsum["exact_all_over_exact_median"]) - 1.0016104701405926) < 1e-12
    assert abs(float(dsum["shared_core_pi_median"]) - 0.00175972886145) < 1e-12
    assert abs(float(dsum["shared_all_pi_median"]) - 0.00316897067758) < 1e-12
    assert abs(float(dsum["canis"]["shared_core_pi"]) - 0.00095460784795) < 1e-12
    assert abs(float(dsum["aegotheles"]["shared_core_pi"]) - 0.00557629488335) < 1e-12
    assert abs(float(dsum["tursiops"]["shared_core_pi"]) - 4.474623344997312e-07) < 1e-15
    assert int(dsum["exact_mask_reconciled_directions_n"]) == 185

    # Ordinary mutation-only background model and corrected pointwise relaxation
    assert len(cases) == 608 and len(miss) == 22
    assert int(msum["sym_feasible_n"]) == 343 and int(msum["asym_feasible_n"]) == 343
    assert int(msum["sym_pointwise_feasible_n"]) == 343 and int(msum["asym_pointwise_feasible_n"]) == 343
    assert int(msum["sym_feasible_empcensus_n"]) == 433 and int(msum["asym_feasible_empcensus_n"]) == 433
    assert abs(msum["sym_gc_min_range"][0] - 0.992012170290236) < 1e-12
    assert abs(msum["sym_gc_min_range"][1] - 0.9991179333028891) < 1e-12
    assert abs(msum["asym_gc_min_range"][0] - 0.9853552148008142) < 1e-12
    assert abs(msum["asym_gc_min_range"][1] - 0.9990928778940917) < 1e-12
    assert abs(msum["sym_gc_min_median"] - 0.9962498662596175) < 1e-12
    assert abs(msum["asym_gc_min_median"] - 0.9921109643555397) < 1e-12
    assert abs(msum["sym_gc_min_empcensus_range"][0] - 0.9915515898695193) < 1e-12
    assert abs(msum["asym_gc_min_empcensus_range"][0] - 0.9840995495765695) < 1e-12
    assert int(msum["witness_n"]) == 0 and msum["asym_pbg_values"] == [0.0]
    assert "Brent" in msum["asym_pbg_method"]
    assert int(msum["n_cases_pointwise_only_possible"]) == 0
    assert int(msum["n_cases_sym_pointwise_only_feasible"]) == 0 and int(msum["n_cases_asym_pointwise_only_feasible"]) == 0
    assert int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] +
               msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]) == 0
    assert float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]) > 0.52
    assert float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_conservative_upper"]) > 0.15
    assert msum["certification_status_counts"] == {"certified_feasible_conservative_envelopes": 343,
                                                     "not_certified_feasible_conservative_envelopes": 265}
    assert msum["stage2_primary_status_counts"] == {"supported": 343, "excluded": 168, "unresolved": 97}
    assert msum["certified_feasible_by_stage2_status"] == {"supported": 343}
    assert msum["not_certified_feasible_by_stage2_status"] == {"excluded": 168, "unresolved": 97}
    assert int(msum["T_optimistic_possible_pbg_grid_n"]) == 534
    assert len(grid) == 14063 and int(grid.joint_feasible.astype(bool).sum()) == 14063
    assert int((grid.joint_feasible.astype(bool) & ~grid.pointwise_feasible.astype(bool)).sum()) == 0
    assert int(grid.pointwise_feasible.astype(bool).sum()) == 14063
    c9 = cases[(cases.combo_idx == 9) & (cases.scenario == "permanent_g0.178")].iloc[0]
    assert abs(float(c9.asym_gc_min) - 0.9853552148008142) < 1e-12
    fail = s2c[s2c.primary_status != "supported"]
    counts = fail.groupby(["kind", "scenario"]).size().to_dict()
    assert counts == {("permanent", "permanent_g0.014"): 63, ("permanent", "permanent_g0.05"): 10,
                      ("permanent", "permanent_g0.178"): 1, ("switching", "sw_g0.05_full"): 80,
                      ("switching", "sw_g0.05_half"): 10, ("switching", "sw_g0.178_full"): 89,
                      ("switching", "sw_g0.178_half"): 12}
    assert sum(counts.values()) == 265
    assert float(msum["coupling_scale0_gc_min_difference_asym"]) < 3e-5
    assert float(msum["empirical_census_gc_min_difference_asym"]) < 0.003
    for pref in ["sym", "asym"]:
        sub = cases[cases[pref + "_feasible"].astype(bool)]
        fc = np.where(sub.p_c_mean_max > (0.5 if pref == "sym" else 0.0), sub[pref + "_f_lo"], sub[pref + "_f_hi"])
        calc = fc * sub.p_c_mean_max + (1.0 - fc) * (0.5 if pref == "sym" else 0.0)
        assert float(np.max(np.abs(calc - sub[pref + "_gc_min"]))) < 1e-12

    # Scaled-neutral suppression with union envelope
    ps = ssum["primary_matched_empirical"]; ws = ssum["whole_genome_sensitivity"]
    assert len(scaled[scaled.gc_bound_label == "matched_empirical_union"]) == 608
    assert int(ps["positive_feasible_n"]) == 506 and int(ps["s001_n"]) == 158 and int(ps["s1_n"]) == 0
    assert abs(ps["s_max_range"][0] - 3.182577485628834e-05) < 1e-15
    assert abs(ps["s_max_range"][1] - 0.01977489588876147) < 1e-12
    assert abs(ps["s_max_median"] - 0.007714987172243156) < 1e-12
    assert abs(ps["suppression_range"][0] - 50.56916636250525) < 1e-9
    assert abs(ps["suppression_range"][1] - 31421.07315581709) < 1e-7
    assert abs(ps["suppression_median"] - 129.61799656457464) < 1e-9
    assert int(ps["infeasible_n"]) == 102 and int(ps["scale0_positive_n"]) == 506
    assert abs(float(ps["max_scale0_diff"]) - 2.028594189004764e-05) < 1e-15
    assert int(ws["positive_feasible_n"]) == 506 and int(ws["s001_n"]) == 154 and int(ws["s1_n"]) == 0
    assert int(ssum["stage2_comparison"]["n_positive_changed"]) == 0
    assert abs(float(ssum["stage2_comparison"]["max_abs_delta"]) - 8.039804806147036e-05) < 1e-15
    assert abs(float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]) - 0.458008461589) < 1e-12

    # Shape/finite checks
    assert len(disc) == 89 and (disc.matched_assay_status == "ok").all()
    assert int(disc.exact_core_status.notna().sum()) == 89
    assert len(bdf) == 89 and len(exact_sp) == 89 and len(shared_sp) == 89
    assert len(shared_rec) == 187 and len(exact_dir) == 187 and len(shared_dir) == 185
    assert len(emask) == 185

    out = dict(all_checks_passed=True, n_defined_cases=int(len(cases)),
               n_species=int(len(ms)), n_legacy_directions=int(len(md)),
               empirical_matched_gc_envelope=[float(ms.matched_all_gc_frac.min()), float(ms.matched_all_gc_frac.max())],
               empirical_matched_core_gc_envelope=[float(ms.matched_core_gc_frac.min()), float(ms.matched_core_gc_frac.max())],
               empirical_union_envelope=bsum["matched_empirical_envelope_union"],
               empirical_conservative_overlap_upper=float(bsum["empirical_conservative_upper"]),
               exact_assay_ok=int(esum["exact_assay_ok"]),
               exact_mask_reconciled_n=int(dsum["exact_mask_reconciled_directions_n"]),
               shared_recoverable_species_n=int(dsum["shared_recoverable_species_n"]),
               shared_total_callable=int(esum["shared_total_callable"]),
               sym_feasible_n=int(msum["sym_feasible_n"]), asym_feasible_n=int(msum["asym_feasible_n"]),
               sym_gc_min_range=msum["sym_gc_min_range"], asym_gc_min_range=msum["asym_gc_min_range"],
               sym_gc_min_median=float(msum["sym_gc_min_median"]), asym_gc_min_median=float(msum["asym_gc_min_median"]),
               asym_feasible_empcensus_n=int(msum["asym_feasible_empcensus_n"]),
               witness_n=int(msum["witness_n"]),
               pointwise_grid_joint_feasible=int(grid.joint_feasible.astype(bool).sum()),
               pointwise_grid_joint_not_pointwise=int((grid.joint_feasible.astype(bool) & ~grid.pointwise_feasible.astype(bool)).sum()),
               scaled_neutral_positive_n=int(ps["positive_feasible_n"]),
               scaled_neutral_s001_n=int(ps["s001_n"]),
               scaled_neutral_suppression_range=ps["suppression_range"])
    json.dump(out, open(os.path.join(S3, "stage3_checks.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
