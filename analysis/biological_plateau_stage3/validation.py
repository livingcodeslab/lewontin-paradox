#!/usr/bin/env python3
"""Independent numerical/analytic checks for Stage 3."""
from __future__ import annotations
import os, sys, json, math
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = HERE
sys.path.insert(0, S2)
import model as sm


def main():
    checks = []
    def add(name, value, reference, err, ok=True):
        checks.append(dict(check=name, value=str(value), reference=str(reference),
                           error=str(err), ok=bool(ok)))
        if not ok:
            raise AssertionError((name, value, reference, err))

    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    sc = pd.read_csv(os.path.join(S3, "stage3_crosswalk_species.tsv"), sep="\t")
    fdir = pd.read_csv(os.path.join(S3, "stage3_crosswalk_frozen_pair_directions.tsv"), sep="\t")
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    dsum = json.load(open(os.path.join(S3, "stage3_discrepancy_summary.json")))
    msum = json.load(open(os.path.join(S3, "stage3_model_summary.json")))
    ssum = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))
    esum = json.load(open(os.path.join(S3, "stage3_exact_summary.json")))
    cases = pd.read_csv(os.path.join(S3, "stage3_case_requirements.tsv"), sep="\t")
    scaled = pd.read_csv(os.path.join(S3, "stage3_scaled_neutral.tsv"), sep="\t")
    syn = pd.read_csv(os.path.join(S3, "stage3_synthetic_matched_test.tsv"), sep="\t")
    bsyn = pd.read_csv(os.path.join(S3, "stage3_overlap_bound_tests.tsv"), sep="\t")
    coreden = pd.read_csv(os.path.join(S2, "stage2_empirical_core_denominators.tsv"), sep="\t")
    coredir = pd.read_csv(os.path.join(S2, "stage2_empirical_core_directions.tsv"), sep="\t")
    miss = pd.read_csv(os.path.join(S3, "stage3_missing_scenarios.tsv"), sep="\t")
    bdf = pd.read_csv(os.path.join(S3, "stage3_overlap_bounds.tsv"), sep="\t")
    unav = pd.read_csv(os.path.join(S3, "stage3_unavailable_comparisons.tsv"), sep="\t")
    exact_sp = pd.read_csv(os.path.join(S3, "stage3_exact_matched_species.tsv"), sep="\t")
    shared_sp = pd.read_csv(os.path.join(S3, "stage3_shared_matched_species.tsv"), sep="\t")
    exact_dir = pd.read_csv(os.path.join(S3, "stage3_exact_matched_directions.tsv"), sep="\t")
    shared_rec = pd.read_csv(os.path.join(S3, "stage3_shared_record_summary.tsv"), sep="\t")

    # 1. provenance crosswalk
    add("crosswalk_species_n", int(len(sc)), "89", int(len(sc)) - 89, int(len(sc)) == 89)
    add("crosswalk_figure_data_n", int(sc.in_figure_data_clean.sum()), "82",
        int(sc.in_figure_data_clean.sum()) - 82, int(sc.in_figure_data_clean.sum()) == 82)
    add("crosswalk_primary_n", int(sc.in_primary_463.sum()), "82",
        int(sc.in_primary_463.sum()) - 82, int(sc.in_primary_463.sum()) == 82)
    add("crosswalk_screened_n", int(sc.in_screened_192.sum()), "51",
        int(sc.in_screened_192.sum()) - 51, int(sc.in_screened_192.sum()) == 51)
    add("legacy_window_directions_n", int(len(md)), "187", int(len(md)) - 187, int(len(md)) == 187)
    add("frozen_pair_directions_total", int(len(fdir)), "178", int(len(fdir)) - 178, int(len(fdir)) == 178)
    add("frozen_pair_directions_available", int(fdir.matched_source_available.sum()), "177",
        int(fdir.matched_source_available.sum()) - 177, int(fdir.matched_source_available.sum()) == 177)
    add("frozen_pair_missing_one_pan_paniscus",
        ",".join(fdir.loc[~fdir.matched_source_available, "direction"]),
        "GCF_029289425.2_vs_GCA_028858825.2", int((~fdir.matched_source_available).sum()),
        list(fdir.loc[~fdir.matched_source_available, "direction"]) == ["GCF_029289425.2_vs_GCA_028858825.2"])
    add("matched_directions_ok", int((md.matched_assay_status == "ok").sum()), "187",
        int((md.matched_assay_status == "ok").sum()) - 187, int((md.matched_assay_status == "ok").sum()) == 187)
    add("matched_species_ok", int((ms.matched_assay_status == "ok").sum()), "89",
        int((ms.matched_assay_status == "ok").sum()) - 89, int((ms.matched_assay_status == "ok").sum()) == 89)
    add("current_masks_present", int(md.current_mask_present.astype(bool).sum()), "185",
        int(md.current_mask_present.astype(bool).sum()) - 185,
        int(md.current_mask_present.astype(bool).sum()) == 185)
    add("exact_pafs_present", int(md.exact_present.astype(bool).sum()), "185",
        int(md.exact_present.astype(bool).sum()) - 185, int(md.exact_present.astype(bool).sum()) == 185)
    add("is_frozen_directions_n", int(md.is_frozen_gc_pair.astype(bool).sum()), "177",
        int(md.is_frozen_gc_pair.astype(bool).sum()) - 177,
        int(md.is_frozen_gc_pair.astype(bool).sum()) == 177)
    add("extra_legacy_directions_n", int((~md.is_frozen_gc_pair.astype(bool)).sum()), "10",
        int((~md.is_frozen_gc_pair.astype(bool)).sum()) - 10,
        int((~md.is_frozen_gc_pair.astype(bool)).sum()) == 10)
    extra_sp = sorted(ms.loc[ms.n_extra_legacy_directions > 0, "species_key"].tolist())
    add("extra_legacy_direction_species", ",".join(extra_sp),
        "anniella_stebbinsi,melopsittacus_undulatus,pan_paniscus,tursiops_truncatus",
        len(extra_sp), extra_sp == ["anniella_stebbinsi", "melopsittacus_undulatus",
                                     "pan_paniscus", "tursiops_truncatus"])
    add("frozen_directions_in_species_sum", int(ms.n_matched_directions.sum()), "177",
        int(ms.n_matched_directions.sum()) - 177, int(ms.n_matched_directions.sum()) == 177)
    add("exact_species_ok", int(esum["exact_species_ok"]), "89",
        int(esum["exact_species_ok"]) - 89, int(esum["exact_species_ok"]) == 89)
    add("shared_species_ok", int(esum["shared_species_ok"]), "89",
        int(esum["shared_species_ok"]) - 89, int(esum["shared_species_ok"]) == 89)

    # 2. matched coordinate/count relations and frozen-only aggregation
    chk = md.merge(coredir[["pair_id", "aligned_total", "aligned_core", "core_mm"]],
                   left_on="direction", right_on="pair_id", how="left")
    rel_err = float((chk.raw_matched + chk.gap_target - chk.aligned_total).abs().max())
    add("matched_raw_plus_target_gap_equals_legacy_aligned", rel_err, "0", rel_err, rel_err == 0.0)
    add("matched_repeat_le_raw", bool((md.repeat_excluded <= md.raw_matched).all()), True,
        int((md.repeat_excluded > md.raw_matched).sum()), bool((md.repeat_excluded <= md.raw_matched).all()))
    add("matched_unique_eq_raw_minus_repeat", bool((md.unique_matched == md.raw_matched - md.repeat_excluded).all()),
        True, int((md.unique_matched != md.raw_matched - md.repeat_excluded).sum()),
        bool((md.unique_matched == md.raw_matched - md.repeat_excluded).all()))
    add("matched_callable_plus_ambiguous_eq_unique", bool((md.callable + md.ambiguous == md.unique_matched).all()),
        True, int((md.callable + md.ambiguous != md.unique_matched).sum()),
        bool((md.callable + md.ambiguous == md.unique_matched).all()))
    # Independent base-weighted species aggregation check over FROZEN directions only.
    agg_err = 0.0
    for r in ms.itertuples(index=False):
        sub = md[(md.species_key == r.species_key) & (md.matched_assay_status == "ok") &
                 (md.is_frozen_gc_pair.astype(bool))]
        if len(sub) == 0:
            continue
        agg_err = max(agg_err,
                      abs(r.matched_all_gc_frac - (sub.query_gc.sum() + sub.target_gc.sum()) / (2.0 * sub.callable.sum())),
                      abs(r.matched_all_pi - sub.mismatches.sum() / sub.callable.sum()),
                      abs(r.matched_core_pi - sub.core_mismatches.sum() / sub.core_callable.sum()),
                      abs(r.matched_core_callable - sub.core_callable.sum()))
    add("matched_species_frozen_aggregation_error", agg_err, "<1e-9", agg_err, agg_err < 1e-9)
    add("matched_total_raw_all187", int(md.raw_matched.sum()), "350727852239",
        int(md.raw_matched.sum()) - 350727852239, int(md.raw_matched.sum()) == 350727852239)
    add("matched_total_repeat_excluded_all187", int(md.repeat_excluded.sum()), "16760000145",
        int(md.repeat_excluded.sum()) - 16760000145, int(md.repeat_excluded.sum()) == 16760000145)
    add("matched_total_callable_all187", int(md.callable.sum()), "333967852094",
        int(md.callable.sum()) - 333967852094, int(md.callable.sum()) == 333967852094)
    add("matched_total_gap_query_all187", int(md.gap_query.sum()), "512239561",
        int(md.gap_query.sum()) - 512239561, int(md.gap_query.sum()) == 512239561)
    add("matched_total_gap_target_all187", int(md.gap_target.sum()), "501658422",
        int(md.gap_target.sum()) - 501658422, int(md.gap_target.sum()) == 501658422)
    add("matched_total_ambiguous_all187", int(md.ambiguous.sum()), "0",
        int(md.ambiguous.sum()), int(md.ambiguous.sum()) == 0)
    add("matched_total_core_callable_all187", int(md.core_callable.sum()), "283559000350",
        int(md.core_callable.sum()) - 283559000350, int(md.core_callable.sum()) == 283559000350)
    add("matched_total_core_mismatches_all187", int(md.core_mismatches.sum()), "664336994",
        int(md.core_mismatches.sum()) - 664336994, int(md.core_mismatches.sum()) == 664336994)
    fmd = md[md.is_frozen_gc_pair.astype(bool)]
    add("matched_total_raw_frozen", int(fmd.raw_matched.sum()), "330129730215",
        int(fmd.raw_matched.sum()) - 330129730215, int(fmd.raw_matched.sum()) == 330129730215)
    add("matched_total_repeat_frozen", int(fmd.repeat_excluded.sum()), "16338031085",
        int(fmd.repeat_excluded.sum()) - 16338031085, int(fmd.repeat_excluded.sum()) == 16338031085)
    add("matched_total_callable_frozen", int(fmd.callable.sum()), "313791699130",
        int(fmd.callable.sum()) - 313791699130, int(fmd.callable.sum()) == 313791699130)
    add("matched_total_core_callable_frozen", int(fmd.core_callable.sum()), "268602311586",
        int(fmd.core_callable.sum()) - 268602311586, int(fmd.core_callable.sum()) == 268602311586)
    add("matched_total_core_mm_frozen", int(fmd.core_mismatches.sum()), "659154404",
        int(fmd.core_mismatches.sum()) - 659154404, int(fmd.core_mismatches.sum()) == 659154404)
    add("matched_gc_range_min", float(ms.matched_all_gc_frac.min()), "0.385722309348",
        abs(float(ms.matched_all_gc_frac.min()) - 0.38572230934816),
        abs(float(ms.matched_all_gc_frac.min()) - 0.38572230934816) < 1e-12)
    add("matched_gc_range_max", float(ms.matched_all_gc_frac.max()), "0.456945209088",
        abs(float(ms.matched_all_gc_frac.max()) - 0.4569452090875431),
        abs(float(ms.matched_all_gc_frac.max()) - 0.4569452090875431) < 1e-12)
    add("matched_core_gc_range_min", float(ms.matched_core_gc_frac.min()), "0.387501806809",
        abs(float(ms.matched_core_gc_frac.min()) - 0.3875018068094753),
        abs(float(ms.matched_core_gc_frac.min()) - 0.3875018068094753) < 1e-12)
    add("matched_core_gc_range_max", float(ms.matched_core_gc_frac.max()), "0.457614724043",
        abs(float(ms.matched_core_gc_frac.max()) - 0.45761472404344006),
        abs(float(ms.matched_core_gc_frac.max()) - 0.45761472404344006) < 1e-12)
    add("matched_primary_gc_median", float(ms.matched_primary_assembly_gc.median()), "0.420164867060",
        abs(float(ms.matched_primary_assembly_gc.median()) - 0.4201648670603994),
        abs(float(ms.matched_primary_assembly_gc.median()) - 0.4201648670603994) < 1e-12)
    add("matched_all_pi_range_min", float(ms.matched_all_pi.min()), "1.34104382884e-06",
        abs(float(ms.matched_all_pi.min()) - 1.3410438288416025e-06),
        abs(float(ms.matched_all_pi.min()) - 1.3410438288416025e-06) < 1e-15)
    add("matched_all_pi_range_max", float(ms.matched_all_pi.max()), "0.0112305000681",
        abs(float(ms.matched_all_pi.max()) - 0.011230500068084678),
        abs(float(ms.matched_all_pi.max()) - 0.011230500068084678) < 1e-12)
    add("matched_core_pi_range_min", float(ms.matched_core_pi.min()), "4.474623345e-07",
        abs(float(ms.matched_core_pi.min()) - 4.474623344997312e-07),
        abs(float(ms.matched_core_pi.min()) - 4.474623344997312e-07) < 1e-15)
    add("matched_core_pi_range_max", float(ms.matched_core_pi.max()), "0.00972606550606",
        abs(float(ms.matched_core_pi.max()) - 0.009726065506061733),
        abs(float(ms.matched_core_pi.max()) - 0.009726065506061733) < 1e-12)
    canis_core = [int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_min"].iloc[0]),
                  int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_max"].iloc[0])]
    aeg_core = [int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_min"].iloc[0]),
                int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_max"].iloc[0])]
    add("canis_core_regression", str(canis_core), "[2057082135, 2063916362]",
        str(canis_core), canis_core == [2057082135, 2063916362])
    add("aegotheles_core_regression", str(aeg_core), "[991624786, 991990865]",
        str(aeg_core), aeg_core == [991624786, 991990865])
    add("canis_matched_gc_pair", str(ms.loc[ms.species_key == "canis_lupus_baileyi", "gc_pair_id"].iloc[0]),
        "GCA_048164845.1__GCF_048164855.1",
        str(ms.loc[ms.species_key == "canis_lupus_baileyi", "gc_pair_id"].iloc[0]),
        str(ms.loc[ms.species_key == "canis_lupus_baileyi", "gc_pair_id"].iloc[0]) == "GCA_048164845.1__GCF_048164855.1")
    # Tursiops frozen-pair regression: pooled extra directions must not leak in
    tur = ms[ms.species_key == "tursiops_truncatus"].iloc[0]
    add("tursiops_frozen_core_pi", float(tur.matched_core_pi), "4.474623345e-07",
        abs(float(tur.matched_core_pi) - 4.474623344997312e-07),
        abs(float(tur.matched_core_pi) - 4.474623344997312e-07) < 1e-15)
    add("tursiops_extra_legacy_directions_n", int(tur.n_extra_legacy_directions), "2",
        int(tur.n_extra_legacy_directions) - 2, int(tur.n_extra_legacy_directions) == 2)
    add("tursiops_pooled_all187_core_pi", float(tur.legacy_all187_matched_core_pi), "0.00054843057065",
        abs(float(tur.legacy_all187_matched_core_pi) - 0.00054843057065),
        abs(float(tur.legacy_all187_matched_core_pi) - 0.00054843057065) < 1e-12)

    # 3. synthetic and exact/shared branch checks
    syn_summary = syn[syn.all_ok.notna()]
    add("synthetic_c_matched_test_all_ok", bool(syn_summary.all_ok.astype(bool).all()), True,
        int((~syn_summary.all_ok.astype(bool)).sum()), bool(syn_summary.all_ok.astype(bool).all()))
    add("synthetic_c_all_field_rows_ok", bool(syn.loc[syn.ok.notna(), "ok"].astype(bool).all()), True,
        int((~syn.loc[syn.ok.notna(), "ok"].astype(bool)).sum()), bool(syn.loc[syn.ok.notna(), "ok"].astype(bool).all()))
    add("synthetic_c_ambiguous_observed", int(syn.loc[syn.test == "field_ambiguous", "observed"].iloc[0]), "1",
        0, int(syn.loc[syn.test == "field_ambiguous", "observed"].iloc[0]) == 1)
    add("synthetic_c_repeat_observed", int(syn.loc[syn.test == "field_repeat_excluded", "observed"].iloc[0]), "26",
        0, int(syn.loc[syn.test == "field_repeat_excluded", "observed"].iloc[0]) == 26)
    add("synthetic_reverse_case_present",
        bool((syn.test == "synthetic_reverse_strand_descending_intervals").any()), True, 0,
        bool((syn.test == "synthetic_reverse_strand_descending_intervals").any()))
    add("synthetic_reverse_raw_matched",
        int(syn.loc[syn.test == "reverse_field_raw_matched", "observed"].iloc[0]), "80", 0,
        int(syn.loc[syn.test == "reverse_field_raw_matched", "observed"].iloc[0]) == 80)
    add("synthetic_reverse_unique_matched",
        int(syn.loc[syn.test == "reverse_field_unique_matched", "observed"].iloc[0]), "40", 0,
        int(syn.loc[syn.test == "reverse_field_unique_matched", "observed"].iloc[0]) == 40)
    add("synthetic_reverse_core_callable",
        int(syn.loc[syn.test == "reverse_field_core_callable", "observed"].iloc[0]), "30", 0,
        int(syn.loc[syn.test == "reverse_field_core_callable", "observed"].iloc[0]) == 30)

    add("exact_assay_ok_directions", int(esum["exact_assay_ok"]), "185",
        int(esum["exact_assay_ok"]) - 185, int(esum["exact_assay_ok"]) == 185)
    add("exact_source_or_mask_unavailable_directions", int(esum["exact_source_or_mask_unavailable"]), "2",
        int(esum["exact_source_or_mask_unavailable"]) - 2,
        int(esum["exact_source_or_mask_unavailable"]) == 2)
    add("directions_with_shared_records", int(esum["directions_with_shared_records"]), "185",
        int(esum["directions_with_shared_records"]) - 185,
        int(esum["directions_with_shared_records"]) == 185)
    add("total_shared_records", int(esum["total_shared_records"]), "2665888",
        int(esum["total_shared_records"]) - 2665888, int(esum["total_shared_records"]) == 2665888)
    add("total_exact_records", int(shared_rec.exact_records.sum()), "5889591",
        int(shared_rec.exact_records.sum()) - 5889591, int(shared_rec.exact_records.sum()) == 5889591)
    add("total_sweepga_records", int(shared_rec.sweepga_records.sum()), "6793190",
        int(shared_rec.sweepga_records.sum()) - 6793190, int(shared_rec.sweepga_records.sum()) == 6793190)
    add("aegotheles_forward_exact_records", int(esum["aegotheles_forward_exact_records"]), "18843",
        int(esum["aegotheles_forward_exact_records"]) - 18843,
        int(esum["aegotheles_forward_exact_records"]) == 18843)
    add("aegotheles_forward_shared_records", int(esum["aegotheles_forward_shared_records"]), "11680",
        int(esum["aegotheles_forward_shared_records"]) - 11680,
        int(esum["aegotheles_forward_shared_records"]) == 11680)
    add("exact_species_core_available_n", int(dsum["exact_branch_core_available_species_n"]), "87",
        int(dsum["exact_branch_core_available_species_n"]) - 87,
        int(dsum["exact_branch_core_available_species_n"]) == 87)
    add("exact_core_unavailable_species", ",".join(dsum["exact_core_unavailable_species"]),
        "sternotherus_odoratus,tursiops_truncatus", len(dsum["exact_core_unavailable_species"]),
        dsum["exact_core_unavailable_species"] == ["sternotherus_odoratus", "tursiops_truncatus"])
    add("exact_core_zero_callable_directions", int(dsum["exact_core_zero_callable_directions"]), "8",
        int(dsum["exact_core_zero_callable_directions"]) - 8,
        int(dsum["exact_core_zero_callable_directions"]) == 8)
    add("tursiops_shared_core_pi", float(esum["tursiops_frozen_shared_core_pi"]), "4.4734010446e-07",
        abs(float(esum["tursiops_frozen_shared_core_pi"]) - 4.4734010446139096e-07),
        abs(float(esum["tursiops_frozen_shared_core_pi"]) - 4.4734010446139096e-07) < 1e-16)
    add("tursiops_exact_core_pi_none", esum["tursiops_frozen_exact_core_pi"] is None, True, 0,
        esum["tursiops_frozen_exact_core_pi"] is None)
    add("shared_recoverable_species_n", int(dsum["shared_recoverable_species_n"]), "89",
        int(dsum["shared_recoverable_species_n"]) - 89, int(dsum["shared_recoverable_species_n"]) == 89)
    add("unavailable_rows_n", int(len(unav)), "191", int(len(unav)) - 191, int(len(unav)) == 191)
    add("unavailable_or_nonidentifiable_n", int(dsum["unavailable_or_nonidentifiable_n"]), "102",
        int(dsum["unavailable_or_nonidentifiable_n"]) - 102,
        int(dsum["unavailable_or_nonidentifiable_n"]) == 102)
    add("recoverable_shared_comparison_n", int(dsum["recoverable_shared_comparison_n"]), "89",
        int(dsum["recoverable_shared_comparison_n"]) - 89,
        int(dsum["recoverable_shared_comparison_n"]) == 89)
    add("cross_branch_blanket_irreconcilable_zero",
        int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()), "0", 0,
        int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()) == 0)
    ub = dsum["unavailable_status_breakdown"]
    add("unavailable_breakdown_focal", int(ub["focal_site_composition"]), "89",
        int(ub["focal_site_composition"]) - 89, int(ub["focal_site_composition"]) == 89)
    add("unavailable_breakdown_cross_branch", int(ub["cross_branch_diversity"]), "89",
        int(ub["cross_branch_diversity"]) - 89, int(ub["cross_branch_diversity"]) == 89)
    add("unavailable_breakdown_exact_core_dir", int(ub["exact_branch_core_direction"]), "8",
        int(ub["exact_branch_core_direction"]) - 8, int(ub["exact_branch_core_direction"]) == 8)
    add("unavailable_breakdown_exact_core_sp", int(ub["exact_branch_core_diversity"]), "2",
        int(ub["exact_branch_core_diversity"]) - 2, int(ub["exact_branch_core_diversity"]) == 2)
    add("unavailable_breakdown_exact_branch_dir", int(ub["exact_branch_direction"]), "2",
        int(ub["exact_branch_direction"]) - 2, int(ub["exact_branch_direction"]) == 2)
    add("unavailable_breakdown_frozen_pair", int(ub["frozen_pair_direction"]), "1",
        int(ub["frozen_pair_direction"]) - 1, int(ub["frozen_pair_direction"]) == 1)

    # 4. overlap bounds
    add("overlap_bound_synthetic_all_ok", bool(bsyn.ok.all()), True,
        int((~bsyn.ok).sum()), bool(bsyn.ok.all()))
    add("direct_inside_overlap_bounds", bool(bdf.direct_inside_bound.all()), True,
        int((~bdf.direct_inside_bound).sum()), bool(bdf.direct_inside_bound.all()))
    add("core_direct_inside_overlap_bounds", bool(bdf.core_direct_inside_bound.all()), True,
        int((~bdf.core_direct_inside_bound).sum()), bool(bdf.core_direct_inside_bound.all()))
    add("overlap_informative_fraction", float(bsum["informative_fraction"]), "88/89",
        abs(float(bsum["informative_fraction"]) - 88 / 89),
        abs(float(bsum["informative_fraction"]) - 88 / 89) < 1e-12)
    add("overlap_nonidentifiable_species", ",".join(bsum["nonidentifiable_overlap_species"]), "megaderma_spasma",
        len(bsum["nonidentifiable_overlap_species"]), bsum["nonidentifiable_overlap_species"] == ["megaderma_spasma"])
    add("empirical_conservative_upper", float(bsum["empirical_conservative_upper"]), "0.825987339388",
        abs(float(bsum["empirical_conservative_upper"]) - 0.8259873393877184),
        abs(float(bsum["empirical_conservative_upper"]) - 0.8259873393877184) < 1e-12)
    add("informative_core_bound_upper", float(bsum["informative_core_bound_envelope"][1]), "0.825987339388",
        abs(float(bsum["informative_core_bound_envelope"][1]) - 0.8259873393877184),
        abs(float(bsum["informative_core_bound_envelope"][1]) - 0.8259873393877184) < 1e-12)
    add("core_informative_fraction", float(bsum["core_informative_fraction"]), "86/89",
        abs(float(bsum["core_informative_fraction"]) - 86 / 89),
        abs(float(bsum["core_informative_fraction"]) - 86 / 89) < 1e-12)
    add("aegotheles_gc_count_rounding_interval", bool(bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]),
        True, 0, bool(bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]))
    add("unavailable_focal_nonidentifiable_n", int(bsum["focal_site_nonidentifiable_count"]), "89",
        int(bsum["focal_site_nonidentifiable_count"]) - 89, int(bsum["focal_site_nonidentifiable_count"]) == 89)
    add("bounds_summary_unavailable_n", int(bsum["unavailable_comparisons"]), "90",
        int(bsum["unavailable_comparisons"]) - 90, int(bsum["unavailable_comparisons"]) == 90)

    # 5. discrepancy
    add("discrepancy_n_species", int(dsum["n_species"]), "89",
        int(dsum["n_species"]) - 89, int(dsum["n_species"]) == 89)
    add("discrepancy_matched_core_below_legacy", int(dsum["matched_core_below_legacy_benchmark_n"]), "85",
        int(dsum["matched_core_below_legacy_benchmark_n"]) - 85,
        int(dsum["matched_core_below_legacy_benchmark_n"]) == 85)
    add("discrepancy_legacy_below_exact", int(dsum["legacy_benchmark_below_exact_pair_n"]), "87",
        int(dsum["legacy_benchmark_below_exact_pair_n"]) - 87,
        int(dsum["legacy_benchmark_below_exact_pair_n"]) == 87)
    add("discrepancy_matched_outside_exact", int(dsum["matched_core_outside_exact_pair_range_n"]), "89",
        int(dsum["matched_core_outside_exact_pair_range_n"]) - 89,
        int(dsum["matched_core_outside_exact_pair_range_n"]) == 89)
    add("discrepancy_fig_matched_outside_exact", int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]), "82",
        int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]) - 82,
        int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]) == 82)
    add("discrepancy_exact_core_outside_exact", int(dsum["exact_core_outside_exact_pair_range_n"]), "87",
        int(dsum["exact_core_outside_exact_pair_range_n"]) - 87,
        int(dsum["exact_core_outside_exact_pair_range_n"]) == 87)
    add("discrepancy_matched_core_mm_below_legacy_fraction",
        float(dsum["matched_core_mm_below_legacy_fraction"]), "0.160144640793",
        abs(float(dsum["matched_core_mm_below_legacy_fraction"]) - 0.16014464079274615),
        abs(float(dsum["matched_core_mm_below_legacy_fraction"]) - 0.16014464079274615) < 1e-12)
    add("discrepancy_matched_core_callable_fraction_of_legacy",
        float(dsum["matched_core_callable_fraction_of_legacy"]), "0.923292054845",
        abs(float(dsum["matched_core_callable_fraction_of_legacy"]) - 0.9232920548450344),
        abs(float(dsum["matched_core_callable_fraction_of_legacy"]) - 0.9232920548450344) < 1e-12)
    add("discrepancy_raw_plus_gap_error", float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]), "0",
        0, float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]) == 0.0)
    add("discrepancy_matched_core_over_legacy_median", float(dsum["matched_core_over_legacy_median"]), "0.884296928246",
        abs(float(dsum["matched_core_over_legacy_median"]) - 0.8842969282463846),
        abs(float(dsum["matched_core_over_legacy_median"]) - 0.8842969282463846) < 1e-12)
    add("discrepancy_legacy_over_exact_median", float(dsum["legacy_over_exact_median"]), "0.399203736953",
        abs(float(dsum["legacy_over_exact_median"]) - 0.3992037369531553),
        abs(float(dsum["legacy_over_exact_median"]) - 0.3992037369531553) < 1e-12)
    add("discrepancy_matched_core_over_exact_median", float(dsum["matched_core_over_exact_median"]), "0.339025098112",
        abs(float(dsum["matched_core_over_exact_median"]) - 0.33902509811249487),
        abs(float(dsum["matched_core_over_exact_median"]) - 0.33902509811249487) < 1e-12)
    add("discrepancy_exact_core_over_exact_median", float(dsum["exact_core_over_exact_median"]), "0.457613489931",
        abs(float(dsum["exact_core_over_exact_median"]) - 0.4576134899312579),
        abs(float(dsum["exact_core_over_exact_median"]) - 0.4576134899312579) < 1e-12)
    add("discrepancy_exact_all_over_exact_median", float(dsum["exact_all_over_exact_median"]), "1.001610470141",
        abs(float(dsum["exact_all_over_exact_median"]) - 1.0016104701405926),
        abs(float(dsum["exact_all_over_exact_median"]) - 1.0016104701405926) < 1e-12)
    add("discrepancy_canis_matched_core_pi", float(dsum["canis"]["matched_core_pi"]), "0.00116309977005",
        abs(float(dsum["canis"]["matched_core_pi"]) - 0.0011630997700538077),
        abs(float(dsum["canis"]["matched_core_pi"]) - 0.0011630997700538077) < 1e-12)
    add("discrepancy_aegotheles_matched_core_pi", float(dsum["aegotheles"]["matched_core_pi"]), "0.00576649584973",
        abs(float(dsum["aegotheles"]["matched_core_pi"]) - 0.005766495849728999),
        abs(float(dsum["aegotheles"]["matched_core_pi"]) - 0.005766495849728999) < 1e-12)
    add("discrepancy_canis_exact_core_pi", float(dsum["canis"]["exact_core_pi"]), "0.00111489751414",
        abs(float(dsum["canis"]["exact_core_pi"]) - 0.00111489751414),
        abs(float(dsum["canis"]["exact_core_pi"]) - 0.00111489751414) < 1e-12)
    add("discrepancy_aegotheles_exact_core_pi", float(dsum["aegotheles"]["exact_core_pi"]), "0.00627101790789",
        abs(float(dsum["aegotheles"]["exact_core_pi"]) - 0.00627101790789),
        abs(float(dsum["aegotheles"]["exact_core_pi"]) - 0.00627101790789) < 1e-12)

    # 6. ordinary-background model requirements
    add("model_cases_n", int(len(cases)), "608", int(len(cases)) - 608, int(len(cases)) == 608)
    add("missing_switching_scenarios_n", int(len(miss)), "22", int(len(miss)) - 22, int(len(miss)) == 22)
    add("model_sym_feasible_n", int(msum["sym_feasible_n"]), "343",
        int(msum["sym_feasible_n"]) - 343, int(msum["sym_feasible_n"]) == 343)
    add("model_asym_feasible_n", int(msum["asym_feasible_n"]), "343",
        int(msum["asym_feasible_n"]) - 343, int(msum["asym_feasible_n"]) == 343)
    add("model_sym_pointwise_feasible_n", int(msum["sym_pointwise_feasible_n"]), "343",
        int(msum["sym_pointwise_feasible_n"]) - 343, int(msum["sym_pointwise_feasible_n"]) == 343)
    add("model_asym_pointwise_feasible_n", int(msum["asym_pointwise_feasible_n"]), "343",
        int(msum["asym_pointwise_feasible_n"]) - 343, int(msum["asym_pointwise_feasible_n"]) == 343)
    add("model_sym_gc_min_lo", float(msum["sym_gc_min_range"][0]), "0.992012170290",
        abs(float(msum["sym_gc_min_range"][0]) - 0.992012170290236),
        abs(float(msum["sym_gc_min_range"][0]) - 0.992012170290236) < 1e-12)
    add("model_asym_gc_min_lo", float(msum["asym_gc_min_range"][0]), "0.985355214801",
        abs(float(msum["asym_gc_min_range"][0]) - 0.9853552148008142),
        abs(float(msum["asym_gc_min_range"][0]) - 0.9853552148008142) < 1e-12)
    add("model_sym_gc_min_hi", float(msum["sym_gc_min_range"][1]), "0.999117933303",
        abs(float(msum["sym_gc_min_range"][1]) - 0.9991179333028891),
        abs(float(msum["sym_gc_min_range"][1]) - 0.9991179333028891) < 1e-12)
    add("model_asym_gc_min_hi", float(msum["asym_gc_min_range"][1]), "0.999092877894",
        abs(float(msum["asym_gc_min_range"][1]) - 0.9990928778940917),
        abs(float(msum["asym_gc_min_range"][1]) - 0.9990928778940917) < 1e-12)
    add("model_sym_gc_min_median", float(msum["sym_gc_min_median"]), "0.996249866260",
        abs(float(msum["sym_gc_min_median"]) - 0.9962498662596175),
        abs(float(msum["sym_gc_min_median"]) - 0.9962498662596175) < 1e-12)
    add("model_asym_gc_min_median", float(msum["asym_gc_min_median"]), "0.992110964356",
        abs(float(msum["asym_gc_min_median"]) - 0.9921109643555397),
        abs(float(msum["asym_gc_min_median"]) - 0.9921109643555397) < 1e-12)
    add("model_sym_feasible_empcensus_n", int(msum["sym_feasible_empcensus_n"]), "433",
        int(msum["sym_feasible_empcensus_n"]) - 433, int(msum["sym_feasible_empcensus_n"]) == 433)
    add("model_asym_feasible_empcensus_n", int(msum["asym_feasible_empcensus_n"]), "433",
        int(msum["asym_feasible_empcensus_n"]) - 433, int(msum["asym_feasible_empcensus_n"]) == 433)
    add("model_sym_gc_min_empcensus_lo", float(msum["sym_gc_min_empcensus_range"][0]), "0.991551589870",
        abs(float(msum["sym_gc_min_empcensus_range"][0]) - 0.9915515898695193),
        abs(float(msum["sym_gc_min_empcensus_range"][0]) - 0.9915515898695193) < 1e-12)
    add("model_asym_gc_min_empcensus_lo", float(msum["asym_gc_min_empcensus_range"][0]), "0.984099549577",
        abs(float(msum["asym_gc_min_empcensus_range"][0]) - 0.9840995495765695),
        abs(float(msum["asym_gc_min_empcensus_range"][0]) - 0.9840995495765695) < 1e-12)
    add("model_gap_above_direct_empirical_max",
        float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]),
        "0.5277401", float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]),
        float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]) > 0.52)
    add("model_gap_above_conservative_overlap_upper",
        float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_conservative_upper"]),
        "0.1593679", float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_conservative_upper"]),
        float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_conservative_upper"]) > 0.15)
    add("model_empirical_overlaps_zero",
        int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] + msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]),
        "0", 0,
        int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] + msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]) == 0)
    add("model_common_parameter_witness_n", int(msum["witness_n"]), "0",
        int(msum["witness_n"]), int(msum["witness_n"]) == 0)
    add("model_asym_pbg_only_zero", str(msum["asym_pbg_values"]), "[0.0]",
        len(msum["asym_pbg_values"]), msum["asym_pbg_values"] == [0.0])
    add("model_asym_pbg_continuous_method", str(msum["asym_pbg_method"]), "Brent", 0,
        "Brent" in str(msum["asym_pbg_method"]))
    pw_diff = float(max((cases.sym_pointwise_gc_min - cases.sym_gc_min).abs().max(),
                        (cases.asym_pointwise_gc_min - cases.asym_gc_min).abs().max()))
    add("model_pointwise_vs_joint_diff_max", pw_diff, "<2e-4", pw_diff, pw_diff < 2e-4)
    add("model_pointwise_only_possible_n", int(msum["n_cases_pointwise_only_possible"]), "0",
        int(msum["n_cases_pointwise_only_possible"]), int(msum["n_cases_pointwise_only_possible"]) == 0)
    add("model_certification_status_feasible", int(msum["certification_status_counts"]["certified_feasible_conservative_envelopes"]),
        "343", 0, int(msum["certification_status_counts"]["certified_feasible_conservative_envelopes"]) == 343)
    add("model_certification_status_not_feasible", int(msum["certification_status_counts"]["not_certified_feasible_conservative_envelopes"]),
        "265", 0, int(msum["certification_status_counts"]["not_certified_feasible_conservative_envelopes"]) == 265)
    add("model_certified_feasible_all_stage2_supported",
        int(msum["certified_feasible_by_stage2_status"].get("supported", 0)), "343", 0,
        int(msum["certified_feasible_by_stage2_status"].get("supported", 0)) == 343 and
        set(msum["certified_feasible_by_stage2_status"]) == {"supported"})
    add("model_not_feasible_stage2_split",
        f"{msum['not_certified_feasible_by_stage2_status'].get('excluded',0)}/{msum['not_certified_feasible_by_stage2_status'].get('unresolved',0)}",
        "168/97", 0,
        msum["not_certified_feasible_by_stage2_status"] == {"excluded": 168, "unresolved": 97})
    add("model_T_optimistic_possible_pbg_grid_n", int(msum["T_optimistic_possible_pbg_grid_n"]), "534",
        int(msum["T_optimistic_possible_pbg_grid_n"]) - 534,
        int(msum["T_optimistic_possible_pbg_grid_n"]) == 534)
    add("model_coupling_scale0_diff", float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])),
        "<3e-5", float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])),
        float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])) < 3e-5)
    add("model_empirical_census_diff", float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])),
        "<0.003", float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])),
        float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])) < 0.003)
    # Direct common-envelope composition formula validation across all feasible rows:
    # for p_bg=.5, min feasible GC is min over f of f*max_x p_copy(x)+(1-f)*.5,
    # which for linear f is achieved at f_lo if p_c_max>.5 else f_hi.
    for mask, pref in [(cases.sym_feasible.astype(bool), "sym"), (cases.asym_feasible.astype(bool), "asym")]:
        sub = cases[mask]
        if pref == "sym":
            fcand = np.where(sub.p_c_mean_max > 0.5, sub.sym_f_lo, sub.sym_f_hi)
            calc = fcand * sub.p_c_mean_max + (1.0 - fcand) * 0.5
            obs = sub.sym_gc_min
        else:
            # best asymmetric p_bg is 0.0 in every feasible case
            fcand = np.where(sub.p_c_mean_max > 0.0, sub.asym_f_lo, sub.asym_f_hi)
            calc = fcand * sub.p_c_mean_max
            obs = sub.asym_gc_min
        err = float(np.max(np.abs(calc - obs))) if len(sub) else 0.0
        add(f"model_{pref}_gc_req_formula_error", err, "<1e-12", err, err < 1e-12)
    # Independent direct feasibility replay for a supported baseline case at p_bg=.5
    st2 = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid2 = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_grid.tsv"), sep="\t")[
        ["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    gd = grid2.iloc[49]
    gm = sm.GeneralModel(float(gd.mu), float(gd.U), float(gd.delta))
    d0 = st2[(st2.combo_idx == 49) & (st2.scenario == "permanent_g0.014")].sort_values("log10Nc")
    xd = np.linspace(8, 13, 4001); x0 = d0.log10Nc.to_numpy(float)
    lx0 = x0 * np.log(10); logNd = xd * np.log(10)
    Td = CubicSpline(lx0, d0["T"].to_numpy(float), bc_type="not-a-knot")(logNd)
    Bd = CubicSpline(lx0, d0.beta.to_numpy(float), bc_type="not-a-knot")(logNd)
    eT = np.interp(xd, x0, d0.T_err_base.to_numpy(float)); eB = np.interp(xd, x0, d0.beta_err_base.to_numpy(float))
    cv = float(d0.coupling_err.iloc[0]); sv = sm.E_COUPLING_SLOPE_DEX if cv > 0 else 0.0
    cb = sm.coherent_bounds(Td, Bd, eT, eB, 1.0, coupling=cv, coupling_slope_dex=sv)
    row = cases[(cases.combo_idx == 49) & (cases.scenario == "permanent_g0.014")].iloc[0]
    fw = 0.5 * (row.sym_f_lo + row.sym_f_hi); pb = 0.5
    bg = gm.mutation_only_background_vec(10.0 ** xd, pb)["T"]
    Tagg_hi = fw * cb["Thi"] + (1 - fw) * bg
    pl = np.minimum.reduce([cb["Tlo"] * cb["beta_lo"], cb["Tlo"] * cb["beta_hi"], cb["Thi"] * cb["beta_lo"], cb["Thi"] * cb["beta_hi"]])
    ph = np.maximum.reduce([cb["Tlo"] * cb["beta_lo"], cb["Tlo"] * cb["beta_hi"], cb["Thi"] * cb["beta_lo"], cb["Thi"] * cb["beta_hi"]])
    bbg = gm.mutation_only_background_beta_vec(10.0 ** xd, pb, h=5e-4)
    be = np.abs(bbg - gm.mutation_only_background_beta_vec(10.0 ** xd, pb, h=1e-3)) + 1e-13
    TloA = fw * cb["Tlo"] + (1 - fw) * bg; ThiA = fw * cb["Thi"] + (1 - fw) * bg
    Nlo = fw * pl + (1 - fw) * bg * (bbg - be); Nhi = fw * ph + (1 - fw) * bg * (bbg + be)
    rd = np.vstack([Nlo / ThiA, Nlo / TloA, Nhi / ThiA, Nhi / TloA])
    add("model_direct_example_Tmax", float(Tagg_hi.max()), "<=0.01643", float(Tagg_hi.max()) - 0.01643,
        float(Tagg_hi.max()) <= 0.01643 + 1e-12)
    add("model_direct_example_beta_abs", float(np.max(np.abs(rd))), "<=0.1", float(np.max(np.abs(rd))) - 0.1,
        float(np.max(np.abs(rd))) <= 0.1 + 1e-9)

    # 7. scaled-neutral suppression
    ps = ssum["primary_matched_empirical"]; ws = ssum["whole_genome_sensitivity"]; scmp = ssum["stage2_comparison"]
    add("scaled_neutral_cases_n", int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])), "608",
        int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])) - 608,
        int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])) == 608)
    add("scaled_neutral_positive_n", int(ps["positive_feasible_n"]), "506", int(ps["positive_feasible_n"]) - 506,
        int(ps["positive_feasible_n"]) == 506)
    add("scaled_neutral_s001_n", int(ps["s001_n"]), "155", int(ps["s001_n"]) - 155, int(ps["s001_n"]) == 155)
    add("scaled_neutral_s1_n", int(ps["s1_n"]), "0", int(ps["s1_n"]), int(ps["s1_n"]) == 0)
    add("scaled_neutral_smax_min", float(ps["s_max_range"][0]), "3.17752943807e-05",
        abs(float(ps["s_max_range"][0]) - 3.177529438065048e-05),
        abs(float(ps["s_max_range"][0]) - 3.177529438065048e-05) < 1e-15)
    add("scaled_neutral_smax_max", float(ps["s_max_range"][1]), "0.0197434699864",
        abs(float(ps["s_max_range"][1]) - 0.019743469986438004),
        abs(float(ps["s_max_range"][1]) - 0.019743469986438004) < 1e-12)
    add("scaled_neutral_smax_median", float(ps["s_max_median"]), "0.00770273898817",
        abs(float(ps["s_max_median"]) - 0.007702738988174085),
        abs(float(ps["s_max_median"]) - 0.007702738988174085) < 1e-12)
    add("scaled_neutral_supp_min", float(ps["suppression_range"][0]), "50.6496578710",
        abs(float(ps["suppression_range"][0]) - 50.64965787102827),
        abs(float(ps["suppression_range"][0]) - 50.64965787102827) < 1e-9)
    add("scaled_neutral_supp_max", float(ps["suppression_range"][1]), "31470.9908906",
        abs(float(ps["suppression_range"][1]) - 31470.990890613073),
        abs(float(ps["suppression_range"][1]) - 31470.990890613073) < 1e-7)
    add("scaled_neutral_supp_median", float(ps["suppression_median"]), "129.824103195",
        abs(float(ps["suppression_median"]) - 129.82410319463816),
        abs(float(ps["suppression_median"]) - 129.82410319463816) < 1e-9)
    add("scaled_neutral_scale0_diff", float(ps["max_scale0_diff"]), "2.02537653288e-05",
        abs(float(ps["max_scale0_diff"]) - 2.02537653287543e-05),
        abs(float(ps["max_scale0_diff"]) - 2.02537653287543e-05) < 1e-15)
    add("scaled_neutral_stage2_positive_changed", int(scmp["n_positive_changed"]), "0",
        int(scmp["n_positive_changed"]), int(scmp["n_positive_changed"]) == 0)
    add("scaled_neutral_stage2_max_abs_delta", float(scmp["max_abs_delta"]), "4.8972145738e-05",
        abs(float(scmp["max_abs_delta"]) - 4.897214573800282e-05),
        abs(float(scmp["max_abs_delta"]) - 4.897214573800282e-05) < 1e-15)
    add("scaled_neutral_infeasible_n", int(ps["infeasible_n"]), "102", int(ps["infeasible_n"]) - 102,
        int(ps["infeasible_n"]) == 102)
    add("scaled_neutral_whole_genome_s001", int(ws["s001_n"]), "154", int(ws["s001_n"]) - 154,
        int(ws["s001_n"]) == 154)

    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(S3, "stage3_validation.tsv"), sep="\t", index=False)
    out = dict(all_validations_passed=True, n_checks=int(len(vdf)),
               matched_species=int(len(ms)), legacy_directions=int(len(md)),
               model_cases=int(len(cases)),
               empirical_gc_range=[float(ms.matched_all_gc_frac.min()), float(ms.matched_all_gc_frac.max())],
               empirical_core_gc_range=[float(ms.matched_core_gc_frac.min()), float(ms.matched_core_gc_frac.max())],
               empirical_conservative_upper=float(bsum["empirical_conservative_upper"]),
               model_sym_gc_min_range=msum["sym_gc_min_range"],
               model_asym_gc_min_range=msum["asym_gc_min_range"],
               witness_n=int(msum["witness_n"]))
    json.dump(out, open(os.path.join(S3, "stage3_validation.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
