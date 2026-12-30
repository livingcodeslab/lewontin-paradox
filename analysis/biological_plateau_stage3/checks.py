#!/usr/bin/env python3
"""Executable assertions for Stage 3 reported numbers (third-audit rework)."""
from __future__ import annotations
import os, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
S3 = HERE


def main():
    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    cw = pd.read_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t")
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
    coord_dir = pd.read_csv(os.path.join(S3, "stage3_coordinate_overlap.tsv"), sep="\t")
    coord_sp = pd.read_csv(os.path.join(S3, "stage3_coordinate_overlap_species.tsv"), sep="\t")
    emask = pd.read_csv(os.path.join(S3, "stage3_exact_mask_reconciliation.tsv"), sep="\t")
    bmark = pd.read_csv(os.path.join(S3, "stage3_benchmark_reconciliation.tsv"), sep="\t")
    s2c = pd.read_csv(os.path.join(S3, "..", "biological_plateau_stage2", "stage2_grid_classifications.tsv"), sep="\t")
    full = pd.read_csv(os.path.join(S3, "..", "..", "results/vgp500/v1/variant_classes/full.tsv"), sep="\t")
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    dsum = json.load(open(os.path.join(S3, "stage3_discrepancy_summary.json")))
    msum = json.load(open(os.path.join(S3, "stage3_model_summary.json")))
    ssum = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))
    esum = json.load(open(os.path.join(S3, "stage3_exact_summary.json")))
    emsum = json.load(open(os.path.join(S3, "stage3_exact_mask_summary.json")))
    csum = json.load(open(os.path.join(S3, "stage3_coordinate_overlap_summary.json")))
    rsum = json.load(open(os.path.join(S3, "stage3_residual_summary.json")))
    val = json.load(open(os.path.join(S3, "stage3_validation.json")))
    vdf = pd.read_csv(os.path.join(S3, "stage3_validation.tsv"), sep="\t")

    assert int(val["n_checks"]) == 318 and val["all_validations_passed"] and len(vdf) == 318
    assert bool(vdf.ok.astype(bool).all())
    # Provenance
    assert len(sc) == 89 and int(sc.in_figure_data_clean.sum()) == 82
    assert int(sc.in_primary_463.sum()) == 82 and int(sc.in_screened_192.sum()) == 51
    assert len(md) == 187 and (md.matched_assay_status == "ok").all()
    assert len(fdir) == 178 and int(fdir.matched_source_available.sum()) == 177
    assert list(fdir.loc[~fdir.matched_source_available, "direction"]) == ["GCF_029289425.2_vs_GCA_028858825.2"]
    assert int(md.current_mask_present.astype(bool).sum()) == 185 and int(md.exact_present.astype(bool).sum()) == 185
    assert md.loc[md.current_mask_present.astype(bool), "current_mask_path"].astype(str).str.startswith(
        "analysis/biological_plateau_stage3/current_masks/").all()
    pair_by_set = {}
    for pid in full.pair_id.astype(str).unique():
        parts = pid.split("__")
        if len(parts) == 2:
            pair_by_set[frozenset(parts)] = pid
    for r in cw.itertuples(index=False):
        a, b = str(r.direction).split("_vs_")
        canon = pair_by_set.get(frozenset([a, b]))
        assert canon is None or str(r.assembly_pair_id) == canon
    assert int(md.is_frozen_gc_pair.astype(bool).sum()) == 177 and int((~md.is_frozen_gc_pair.astype(bool)).sum()) == 10
    coreden = pd.read_csv(os.path.join(S3, "..", "biological_plateau_stage2", "stage2_empirical_core_denominators.tsv"), sep="\t")
    can = ms[ms.species_key == "canis_lupus_baileyi"].iloc[0]
    aegm = ms[ms.species_key == "aegotheles_albertisi"].iloc[0]
    assert str(can.gc_pair_id) == "GCA_048164845.1__GCF_048164855.1"
    assert (str(can.gc_query_assembly), str(can.gc_target_assembly)) == ("GCA_048164845.1", "GCF_048164855.1")
    assert int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_min"].iloc[0]) == 2057082135
    assert int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_max"].iloc[0]) == 2063916362
    assert int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_min"].iloc[0]) == 991624786
    assert int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_max"].iloc[0]) == 991990865
    assert len(ms) == 89 and (ms.matched_assay_status == "ok").all() and int(ms.n_matched_directions.sum()) == 177
    # Matched assay
    assert int(md.raw_matched.sum()) == 350727852239 and int(md.repeat_excluded.sum()) == 16760000145
    assert int(md.callable.sum()) == 333967852094 and int(md.gap_query.sum()) == 512239561 and int(md.gap_target.sum()) == 501658422
    assert int(md.ambiguous.sum()) == 0 and int(md.core_callable.sum()) == 283559000350 and int(md.core_mismatches.sum()) == 664336994
    fmd = md[md.is_frozen_gc_pair.astype(bool)]
    assert int(fmd.raw_matched.sum()) == 330129730215 and int(fmd.repeat_excluded.sum()) == 16338031085
    assert int(fmd.callable.sum()) == 313791699130 and int(fmd.core_callable.sum()) == 268602311586 and int(fmd.core_mismatches.sum()) == 659154404
    assert abs(float(ms.matched_all_gc_frac.min()) - 0.38572230934816) < 1e-12
    assert abs(float(ms.matched_all_gc_frac.max()) - 0.4569452090875431) < 1e-12
    assert abs(float(ms.matched_core_gc_frac.min()) - 0.3875018068094753) < 1e-12
    assert abs(float(ms.matched_core_gc_frac.max()) - 0.45761472404344006) < 1e-12
    assert abs(float(ms.matched_primary_assembly_gc.median()) - 0.4201648670603994) < 1e-12
    assert abs(float(ms.matched_core_pi.min()) - 4.474623344997312e-07) < 1e-15
    assert abs(float(ms.matched_core_pi.max()) - 0.009726065506061733) < 1e-12
    # Benchmark estimands
    assert len(bmark) == 89
    turs = ms[ms.species_key == "tursiops_truncatus"].iloc[0]
    sai = ms[ms.species_key == "saimiri_boliviensis"].iloc[0]
    assert abs(float(turs.legacy_benchmark_pi_core_original) - 0.000495863667296) < 1e-12
    assert abs(float(turs.legacy_benchmark_pi_core_frozen_weighted) - 4.53912077697e-06) < 1e-15
    assert abs(float(turs.legacy_pi_core_over_exact_pair_mean) - 231.295877648) < 1e-8
    assert abs(float(turs.legacy_frozen_weighted_over_exact_pair_mean) - 2.11727535834) < 1e-8
    assert abs(float(sai.legacy_benchmark_pi_core_original) - 0.000492659429256) < 1e-12
    assert abs(float(sai.legacy_benchmark_pi_core_all187_weighted) - 0.000699752592016) < 1e-12
    for k, exp in [("matched_core_below_legacy_benchmark_n", 85), ("legacy_benchmark_below_exact_pair_n", 87),
                   ("matched_core_below_frozen_weighted_benchmark_n", 89), ("frozen_weighted_benchmark_below_exact_pair_n", 87),
                   ("matched_core_below_all187_weighted_benchmark_n", 87), ("all187_weighted_benchmark_below_exact_pair_n", 87),
                   ("figure_data_matched_core_below_legacy_benchmark_n", 79), ("figure_data_legacy_benchmark_below_exact_pair_n", 80),
                   ("figure_data_matched_core_below_frozen_weighted_n", 82), ("figure_data_frozen_weighted_below_exact_pair_n", 80),
                   ("benchmark_weighting_changed_frozen_n", 88), ("benchmark_weighting_changed_all187_n", 88)]:
        assert int(dsum[k]) == exp, (k, dsum[k])
    assert abs(dsum["matched_core_over_legacy_median"] - 0.8842969282463846) < 1e-12
    assert abs(dsum["matched_core_over_frozen_weighted_median"] - 0.8722296464027667) < 1e-12
    assert abs(dsum["legacy_over_exact_median"] - 0.3992037369531553) < 1e-12
    assert abs(dsum["frozen_weighted_over_exact_median"] - 0.41245271878847906) < 1e-12

    # Exact/shared branch, mask intersection, exact mask, coordinate overlap
    assert int(esum["exact_assay_ok"]) == 185 and int(esum["exact_source_or_mask_unavailable"]) == 2
    assert int(esum["directions_with_shared_records"]) == 185 and int(esum["total_shared_records"]) == 2665888
    assert int(shared_rec.exact_records.sum()) == 5889591 and int(shared_rec.sweepga_records.sum()) == 6793190
    assert int(esum["aegotheles_forward_exact_records"]) == 18843 and int(esum["aegotheles_forward_shared_records"]) == 11680
    assert int(esum["shared_total_callable"]) == 248112146503 and int(esum["shared_total_repeat_excluded"]) == 6783527273
    assert int(esum["aegotheles_forward_shared_repeat_excluded"]) == 9169504
    assert int(esum["aegotheles_forward_shared_callable"]) == 732531693 and int(esum["aegotheles_forward_shared_mismatches"]) == 4333330
    assert int(exact_dir.intersect_core_windows_path.notna().sum()) == 185
    mcore = exact_dir[["direction", "core_callable"]].merge(shared_dir[["direction", "core_callable"]], on="direction", suffixes=("_exact", "_shared"))
    assert int((mcore.core_callable_shared > mcore.core_callable_exact).sum()) == 0
    aeg_sh = shared_sp[shared_sp.species_key == "aegotheles_albertisi"].iloc[0]
    assert abs(float(aeg_sh.shared_core_pi) - 0.00555047149742) < 1e-12
    assert int(aeg_sh.shared_core_callable) == 1409462422
    tsh = shared_sp[shared_sp.species_key == "tursiops_truncatus"].iloc[0]
    assert np.isnan(tsh.shared_core_pi) and int(tsh.shared_core_callable) == 0
    assert np.isnan(exact_sp.loc[exact_sp.species_key == "tursiops_truncatus", "exact_core_pi"].iloc[0])
    assert bool((unav.status.astype(str).isin(["recoverable_shared_and_coordinate_overlap", "partially_recoverable_shared_coordinates"])).sum() == 89)
    assert len(unav) == 191 and int(dsum["unavailable_or_nonidentifiable_n"]) == 102
    assert int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()) == 0
    assert int(emsum["n_directions_assessed"]) == 185 and emsum["source_mask_x_run_values"] == [20]
    assert int(emsum["total_masked_columns"]) == 28909 and int(emsum["total_masked_runs"]) == 1028
    assert int(emsum["directions_with_masked_columns"]) == 147 and int(emsum["directions_with_unmasked_mismatch_count_difference"]) == 147
    for k in ["source_matches_reproduced_n", "source_masked_columns_reproduced_n", "source_masked_runs_reproduced_n",
              "source_mismatches_reproduced_n", "source_target_cols_reproduced_n", "source_pi_reproduced_n"]:
        assert int(emsum[k]) == 185
    assert float(emsum["max_abs_source_pi_reconstruction_error"]) == 0.0
    assert int(emsum["aegotheles_forward"]["source_masked_columns"]) == 776 and int(emsum["aegotheles_forward"]["source_masked_runs"]) == 28
    assert bool((emask.reconciliation_status == "recovered_source_mask_x20_and_target_cols_rule").all())
    assert int(csum["directions_with_coordinate_only_columns"]) == 56
    assert int(csum["total_coordinate_only_callable"]) == 23876 and int(csum["total_coordinate_only_core_callable"]) == 3450
    assert int(csum["total_coordinate_only_mismatches"]) == 625 and int(csum["total_coordinate_only_core_mismatches"]) == 100
    assert int(csum["species_with_coordinate_only_core"]) == 11
    assert int(csum["species_with_coordinate_only_callable"]) == 35 and int(csum["species_without_coordinate_only_callable"]) == 54
    assert "matched-outside-joint" in csum.get("note", "") and "7,607,199,763" in csum.get("note", "")
    assert int(csum["total_shared_core_callable"]) == 191731026161 and int(csum["total_coordinate_only_core_callable_including_shared"]) == 191731029611
    assert int(csum["total_residual_exact_core_callable"]) == 19531263137
    assert int(csum["shared_core_exceeds_exact_core_directions"]) == 0
    assert int(coord_dir[coord_dir.core_callable > 0].shape[0]) == 15
    ae = csum["aegotheles_forward"]
    assert int(ae["coordinate_only_raw"]) == 314 and int(ae["coordinate_only_callable"]) == 314 and int(ae["coordinate_only_core_callable"]) == 112
    assert int(ae["coordinate_only_mismatches"]) == 4 and int(ae["coordinate_only_core_mismatches"]) == 3
    assert int(ae["shared_core_callable"]) == 704686657 and int(ae["exact_core_callable"]) == 726248951
    assert int(ae["residual_exact_core_callable"]) == 21562182
    assert abs(float(csum["exact_core_recovered_fraction"]) - 0.9075496962427768) < 1e-12
    assert int(coord_sp.residual_exact_core_callable.sum()) == 18507470274

    # Bounds and site-set uncertainty
    assert bool(syn.loc[syn.all_ok.notna(), "all_ok"].astype(bool).all())
    assert bool(syn.loc[syn.ok.notna(), "ok"].astype(bool).all())
    assert int(syn.loc[syn.test == "repeat_field_repeat_excluded", "observed"].iloc[0]) == 10
    assert int(syn.loc[syn.test == "reverse_field_core_callable", "observed"].iloc[0]) == 30
    assert bsum["all_direct_inside_overlap_bound"] and bsum["all_core_direct_inside_overlap_bound"] and bsyn.ok.all()
    assert bool((bsyn.informative.astype(bool) == bsyn.expected_informative.astype(bool)).all())
    assert bool(bsyn.loc[bsyn.test_id == 2, "informative"].iloc[0]) and bool(bsyn.loc[bsyn.test_id == 3, "informative"].iloc[0])
    assert abs(bsum["informative_fraction"] - 88 / 89) < 1e-12 and bsum["nonidentifiable_overlap_species"] == ["megaderma_spasma"]
    assert abs(bsum["core_informative_fraction"] - 86 / 89) < 1e-12
    assert bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]
    assert abs(bsum["representative_site_set_envelope"][0] - 0.3857109430713801) < 1e-12
    assert abs(bsum["representative_site_set_envelope"][1] - 0.4580266472999267) < 1e-12
    assert abs(bsum["matched_empirical_envelope_union"][0] - 0.304) < 1e-12
    assert abs(bsum["matched_empirical_envelope_union"][1] - 0.8433734939759037) < 1e-12
    assert abs(bsum["empirical_conservative_upper"] - 0.8433734939759037) < 1e-12
    assert abs(bsum["opisthocomus_forward_exact_target_gc"] - 0.4580266472999267) < 1e-12
    assert abs(bsum["opisthocomus_forward_exact_combined_gc"] - 0.45801755444445597) < 1e-12
    assert len(bsum["site_set_envelopes"]) == 36

    # Discrepancy summary
    assert abs(float(ms.matched_core_pi.median()) - 0.00191688035649) < 1e-12
    assert abs(float(ms.exact_pair_pi_snv_mean.median()) - 0.00621619405) < 1e-12
    assert int((ms.matched_core_pi < ms.exact_pair_pi_snv_mean).sum()) > 0
    for k, exp in [("matched_core_outside_exact_pair_range_n", 89), ("figure_data_matched_core_outside_exact_pair_range_n", 82),
                   ("exact_core_outside_exact_pair_range_n", 87)]:
        assert int(dsum[k]) == exp
    assert int(dsum["coordinate_only_recovered_species_n"]) == 11
    assert int(dsum["shared_core_exceeds_exact_core_directions"]) == 0
    assert int(dsum["residual_exact_core_callable_total"]) == 18507470274
    assert abs(dsum["matched_core_callable_fraction_of_legacy"] - 0.9747040915510914) < 1e-12
    assert abs(dsum["matched_core_mm_below_legacy_fraction"] - 0.15354129268544303) < 1e-12
    assert abs(dsum["frozen_matched_core_callable_fraction_of_legacy"] - 0.9737142525342922) < 1e-12
    assert abs(dsum["frozen_matched_core_mm_below_legacy_fraction"] - 0.15289841840707885) < 1e-12
    assert abs(dsum["shared_core_pi_median"] - 0.00189477053805) < 1e-12
    assert abs(dsum["shared_all_pi_median"] - 0.00316897067758) < 1e-12

    # Ordinary-background model with endpoint-corrected empirical census range
    assert len(cases) == 608 and len(miss) == 22
    assert int(msum["sym_feasible_n"]) == 343 and int(msum["asym_feasible_n"]) == 343
    assert int(msum["sym_pointwise_feasible_n"]) == 343 and int(msum["asym_pointwise_feasible_n"]) == 343
    assert int(msum["sym_feasible_empcensus_n"]) == 433 and int(msum["asym_feasible_empcensus_n"]) == 433
    assert abs(msum["sym_gc_min_range"][0] - 0.992012170290236) < 1e-12 and abs(msum["sym_gc_min_range"][1] - 0.9991179333028891) < 1e-12
    assert abs(msum["asym_gc_min_range"][0] - 0.9853552148008142) < 1e-12 and abs(msum["asym_gc_min_range"][1] - 0.9990928778940917) < 1e-12
    assert abs(msum["sym_gc_min_empcensus_range"][0] - 0.9915515962506221) < 1e-12
    assert abs(msum["asym_gc_min_empcensus_range"][0] - 0.9840995559337952) < 1e-12
    assert abs(msum["empirical_matched_gc_envelope"][0] - 0.304) < 1e-12
    assert abs(msum["empirical_matched_gc_envelope"][1] - 0.8433734939759037) < 1e-12
    assert abs(msum["empirical_matched_gc_conservative_upper"] - 0.8433734939759037) < 1e-12
    assert abs((msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]) - 0.14198172082491056) < 1e-12
    assert int(msum["witness_n"]) == 0 and msum["asym_pbg_values"] == [0.0] and "Brent" in msum["asym_pbg_method"]
    assert int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] + msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]) == 0
    assert int(msum["n_cases_pointwise_only_possible"]) == 0
    assert msum["certification_status_counts"] == {"certified_feasible_conservative_envelopes": 343, "not_certified_feasible_conservative_envelopes": 265}
    assert msum["not_certified_feasible_by_stage2_status"] == {"excluded": 168, "unresolved": 97}
    assert msum["certified_feasible_by_stage2_status"] == {"supported": 343}
    assert int(msum["empirical_census_endpoint_nc"]) == 1618744682 and msum["empirical_census_endpoint_in_grid"]
    assert int(msum["XD_points"]) == 4002
    c60 = cases[(cases.combo_idx == 60) & (cases.scenario == "permanent_g0.014")].iloc[0]
    assert abs(float(c60.asym_gc_min_empcensus) - 0.988627583271) < 1e-9
    c9 = cases[(cases.combo_idx == 9) & (cases.scenario == "permanent_g0.178")].iloc[0]
    assert abs(float(c9.asym_gc_min) - 0.9853552148008142) < 1e-12
    assert len(grid) == 14063 and int(grid.joint_feasible.astype(bool).sum()) == 14063
    assert int((grid.joint_feasible.astype(bool) & ~grid.pointwise_feasible.astype(bool)).sum()) == 0
    fail = s2c[s2c.primary_status != "supported"]
    counts = fail.groupby(["kind", "scenario"]).size().to_dict()
    assert counts == {("permanent", "permanent_g0.014"): 63, ("permanent", "permanent_g0.05"): 10,
                      ("permanent", "permanent_g0.178"): 1, ("switching", "sw_g0.05_full"): 80,
                      ("switching", "sw_g0.05_half"): 10, ("switching", "sw_g0.178_full"): 89,
                      ("switching", "sw_g0.178_half"): 12} and sum(counts.values()) == 265
    for pref in ["sym", "asym"]:
        sub = cases[cases[pref + "_feasible"].astype(bool)]
        fc = np.where(sub.p_c_mean_max > (0.5 if pref == "sym" else 0.0), sub[pref + "_f_lo"], sub[pref + "_f_hi"])
        calc = fc * sub.p_c_mean_max + (1 - fc) * (0.5 if pref == "sym" else 0.0)
        assert float(np.max(np.abs(calc - sub[pref + "_gc_min"]))) < 1e-12
    assert float(msum["coupling_scale0_gc_min_difference_asym"]) < 3e-5
    assert float(msum["empirical_census_gc_min_difference_asym"]) < 0.003

    # Scaled-neutral suppression under all-recovered envelope
    ps = ssum["primary_matched_empirical"]; ws = ssum["whole_genome_sensitivity"]; scmp = ssum["stage2_comparison"]
    assert len(scaled[scaled.gc_bound_label == "matched_empirical_union"]) == 608
    assert int(ps["positive_feasible_n"]) == 513 and int(ps["s001_n"]) == 492 and int(ps["s1_n"]) == 0 and int(ps["infeasible_n"]) == 95
    assert abs(ps["s_max_range"][0] - 0.00020359784319733874) < 1e-12
    assert abs(ps["s_max_range"][1] - 0.06901798609379252) < 1e-12
    assert abs(ps["s_max_median"] - 0.032835751461929776) < 1e-12
    assert abs(ps["suppression_range"][0] - 14.488976810204841) < 1e-9
    assert abs(ps["suppression_range"][1] - 4911.643386274689) < 1e-7
    assert abs(ps["suppression_median"] - 30.4546098529042) < 1e-9
    assert abs(float(ps["max_scale0_diff"]) - 0.0001297744999042554) < 1e-12
    assert int(ps["scale0_positive_n"]) == 513
    assert int(ws["positive_feasible_n"]) == 506 and int(ws["s001_n"]) == 154 and int(ws["s1_n"]) == 0
    assert int(scmp["n_positive_changed"]) == 7
    assert abs(float(scmp["max_abs_delta"]) - 0.05839620696329252) < 1e-12
    assert abs(float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]) - 0.8433734939759037) < 1e-12
    assert float(ssum.get("background_p_bg_fixed", -1)) == 0.0 and "p_bg=0" in str(ssum.get("background_scope_note", ""))
    assert "p_bg_fixed" in scaled.columns and (scaled.p_bg_fixed == 0.0).all()

    # Fourth-audit residual, ledger, grid export and representative suppression checks
    ra = rsum["all187"]
    assert int(ra["residual"]["callable"]) == 19531263137
    assert abs(ra["residual"]["gc_frac"] - 0.44463313205015265) < 1e-12
    assert abs(ra["residual"]["pi"] - 0.011695037714549225) < 1e-12
    assert int(ra["matched_outside_joint"]["callable"]) == 11924063374
    assert int(ra["matched_outside_joint"]["callable"]) >= 4929204967 and int(ra["directions_with_matched_outside"]) >= 66
    assert abs(ra["matched_outside_joint"]["gc_frac"] - 0.43837077630748256) < 1e-12
    assert abs(ra["matched_outside_joint"]["pi"] - 0.002670479349299037) < 1e-12
    assert int(ra["unmatched_residual"]["callable"]) == 7607199763
    assert abs(ra["unmatched_residual"]["gc_frac"] - 0.45444919171369996) < 1e-12
    assert abs(ra["unmatched_residual"]["pi"] - 0.025840769287551572) < 1e-12
    rb = bsum["residual_cross_branch_analysis"]["all187"]
    assert abs(rb["unmatched_residual_combined_gc_bound"][0] - 0.13017619450675127) < 1e-12
    assert abs(rb["unmatched_residual_combined_gc_bound"][1] - 0.8187491014490926) < 1e-12
    assert int(rb["directions_with_informative_unmatched_target_bound"]) == 79
    assert (ra["unmatched_residual"]["gc_frac"] >= rb["unmatched_residual_combined_gc_bound"][0] - 1e-12 and
            ra["unmatched_residual"]["gc_frac"] <= rb["unmatched_residual_combined_gc_bound"][1] + 1e-12)
    # comparison ledger sums in unavailable table
    assert int(unav.shared_core_callable.sum()) == 185290112302
    assert int(unav.coord_only_callable.sum()) == 23876
    assert int(unav.coord_only_core_callable.sum()) == 3450
    assert int(unav.residual_exact_core_callable.sum()) == 18507470274
    assert int(unav.matched_outside_joint_callable.sum()) == 10973037813
    assert int(unav.unmatched_residual_callable.sum()) == 7534432461
    assert int((unav.status == "recoverable_shared_and_coordinate_overlap").sum()) == 35
    assert int((unav.status == "partially_recoverable_shared_coordinates").sum()) == 54
    assert int((unav.shared_core_callable > 0).sum()) == 87
    # background grid distinguishes minimum-over-census from common required upper envelope
    assert "gc_required_upper_envelope" in grid.columns and "gc_min_over_census" in grid.columns
    g0 = grid[grid.p_bg == 0].merge(cases, on=["combo_idx", "scenario"], suffixes=("_grid", "_case"))
    assert len(g0) == 343 and float((g0.gc_required_upper_envelope - g0.asym_gc_min).abs().max()) < 1e-12
    assert abs(float(g0.gc_min_over_census.min()) - 0.985246412624) < 1e-9
    assert float(g0.gc_min_over_census.min()) < float(g0.gc_required_upper_envelope.min()) - 1e-4
    g05 = grid[grid.p_bg == 0.5].merge(cases, on=["combo_idx", "scenario"], suffixes=("_grid", "_case"))
    assert len(g05) == 343 and float((g05.gc_required_upper_envelope - g05.sym_gc_min).abs().max()) < 1e-12
    # representative site-set unaffected suppresion sensitivity
    rs = ssum["representative_matched_empirical"]
    assert int(rs["positive_feasible_n"]) == 506 and int(rs["s001_n"]) == 158 and int(rs["s1_n"]) == 0 and int(rs["infeasible_n"]) == 102
    assert abs(float(rs["suppression_median"]) - 129.608485597898) < 1e-9
    assert abs(float(rs["suppression_range"][0]) - 50.56545201301987) < 1e-9
    assert len(unav) == 191
    assert len(disc) == 89 and (disc.matched_assay_status == "ok").all()
    assert len(bdf) == 89 and len(exact_sp) == 89 and len(shared_sp) == 89 and len(shared_rec) == 187
    assert len(exact_dir) == 187 and len(shared_dir) == 185 and len(emask) == 185 and len(coord_dir) == 187 and len(coord_sp) == 89

    out = dict(all_checks_passed=True, n_defined_cases=int(len(cases)), n_species=int(len(ms)),
               n_legacy_directions=int(len(md)), empirical_union_envelope=bsum["matched_empirical_envelope_union"],
               representative_site_set_envelope=bsum["representative_site_set_envelope"],
               empirical_conservative_overlap_upper=float(bsum["empirical_conservative_upper"]),
               benchmark_original_matched_below_n=int(dsum["matched_core_below_legacy_benchmark_n"]),
               benchmark_frozen_matched_below_n=int(dsum["matched_core_below_frozen_weighted_benchmark_n"]),
               exact_mask_reconciled_n=int(dsum["exact_mask_reconciled_directions_n"]),
               coordinate_only_core_callable=int(csum["total_coordinate_only_core_callable"]),
               shared_core_exceeds_exact_core_directions=int(csum["shared_core_exceeds_exact_core_directions"]),
               sym_feasible_n=int(msum["sym_feasible_n"]), asym_feasible_n=int(msum["asym_feasible_n"]),
               asym_gc_min_range=msum["asym_gc_min_range"], witness_n=int(msum["witness_n"]),
               empirical_census_endpoint_nc=int(msum["empirical_census_endpoint_nc"]),
               scaled_neutral_positive_n=int(ps["positive_feasible_n"]), scaled_neutral_s001_n=int(ps["s001_n"]),
               scaled_neutral_suppression_range=ps["suppression_range"])
    json.dump(out, open(os.path.join(S3, "stage3_checks.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
