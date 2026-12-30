#!/usr/bin/env python3
"""Independent numerical/analytic checks for Stage 3 (audit-rework version)."""
from __future__ import annotations
import os, sys, json, math, glob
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
    emsum = json.load(open(os.path.join(S3, "stage3_exact_mask_summary.json")))
    cases = pd.read_csv(os.path.join(S3, "stage3_case_requirements.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(S3, "stage3_background_grid.tsv"), sep="\t")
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
    shared_dir = pd.read_csv(os.path.join(S3, "stage3_shared_matched_directions.tsv"), sep="\t")
    shared_rec = pd.read_csv(os.path.join(S3, "stage3_shared_record_summary.tsv"), sep="\t")
    emask = pd.read_csv(os.path.join(S3, "stage3_exact_mask_reconciliation.tsv"), sep="\t")
    s2c = pd.read_csv(os.path.join(S2, "stage2_grid_classifications.tsv"), sep="\t")

    # 1. Provenance crosswalk and local mask reproducibility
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
    # current masks are tracked inside the repository and addressed relatively
    local_masks = md.loc[md.current_mask_present.astype(bool), "current_mask_path"].astype(str)
    add("current_mask_paths_local_relative",
        int(local_masks.str.startswith("analysis/biological_plateau_stage3/current_masks/").sum()), "185", 0,
        int(local_masks.str.startswith("analysis/biological_plateau_stage3/current_masks/").sum()) == 185 and
        all(os.path.exists(os.path.join(REPO, p)) for p in local_masks))
    add("current_mask_files_tracked_dir_n", len(glob.glob(os.path.join(HERE, "current_masks", "*.core.bed"))), "185", 0,
        len(glob.glob(os.path.join(HERE, "current_masks", "*.core.bed"))) == 185)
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

    # 2. Matched coordinate/count relations and frozen-only aggregation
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
    for name, val, exp in [
        ("matched_total_raw_all187", int(md.raw_matched.sum()), 350727852239),
        ("matched_total_repeat_all187", int(md.repeat_excluded.sum()), 16760000145),
        ("matched_total_callable_all187", int(md.callable.sum()), 333967852094),
        ("matched_total_gap_query_all187", int(md.gap_query.sum()), 512239561),
        ("matched_total_gap_target_all187", int(md.gap_target.sum()), 501658422),
        ("matched_total_ambiguous_all187", int(md.ambiguous.sum()), 0),
        ("matched_total_core_callable_all187", int(md.core_callable.sum()), 283559000350),
        ("matched_total_core_mm_all187", int(md.core_mismatches.sum()), 664336994)]:
        add(name, val, str(exp), val - exp, val == exp)
    fmd = md[md.is_frozen_gc_pair.astype(bool)]
    for name, val, exp in [
        ("matched_total_raw_frozen", int(fmd.raw_matched.sum()), 330129730215),
        ("matched_total_repeat_frozen", int(fmd.repeat_excluded.sum()), 16338031085),
        ("matched_total_callable_frozen", int(fmd.callable.sum()), 313791699130),
        ("matched_total_core_callable_frozen", int(fmd.core_callable.sum()), 268602311586),
        ("matched_total_core_mm_frozen", int(fmd.core_mismatches.sum()), 659154404)]:
        add(name, val, str(exp), val - exp, val == exp)
    for name, val, exp in [
        ("matched_gc_min", float(ms.matched_all_gc_frac.min()), 0.38572230934816),
        ("matched_gc_max", float(ms.matched_all_gc_frac.max()), 0.4569452090875431),
        ("matched_core_gc_min", float(ms.matched_core_gc_frac.min()), 0.3875018068094753),
        ("matched_core_gc_max", float(ms.matched_core_gc_frac.max()), 0.45761472404344006),
        ("matched_primary_gc_median", float(ms.matched_primary_assembly_gc.median()), 0.4201648670603994),
        ("matched_all_pi_min", float(ms.matched_all_pi.min()), 1.3410438288416025e-06),
        ("matched_all_pi_max", float(ms.matched_all_pi.max()), 0.011230500068084678),
        ("matched_core_pi_min", float(ms.matched_core_pi.min()), 4.474623344997312e-07),
        ("matched_core_pi_max", float(ms.matched_core_pi.max()), 0.009726065506061733)]:
        add(name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-12)
    canis_core = [int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_min"].iloc[0]),
                  int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_max"].iloc[0])]
    aeg_core = [int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_min"].iloc[0]),
                int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_max"].iloc[0])]
    add("canis_core_regression", str(canis_core), "[2057082135, 2063916362]", 0,
        canis_core == [2057082135, 2063916362])
    add("aegotheles_core_regression", str(aeg_core), "[991624786, 991990865]", 0,
        aeg_core == [991624786, 991990865])
    can = ms[ms.species_key == "canis_lupus_baileyi"].iloc[0]
    aeg = ms[ms.species_key == "aegotheles_albertisi"].iloc[0]
    tur = ms[ms.species_key == "tursiops_truncatus"].iloc[0]
    add("canis_matched_gc_pair", can.gc_pair_id, "GCA_048164845.1__GCF_048164855.1", 0,
        can.gc_pair_id == "GCA_048164845.1__GCF_048164855.1")
    add("canis_matched_core_pi", float(can.matched_core_pi), "0.0011630997700538077",
        abs(float(can.matched_core_pi) - 0.0011630997700538077), abs(float(can.matched_core_pi) - 0.0011630997700538077) < 1e-12)
    add("aegotheles_matched_core_pi", float(aeg.matched_core_pi), "0.005766495849728999",
        abs(float(aeg.matched_core_pi) - 0.005766495849728999), abs(float(aeg.matched_core_pi) - 0.005766495849728999) < 1e-12)
    add("tursiops_frozen_core_pi", float(tur.matched_core_pi), "4.474623344997312e-07",
        abs(float(tur.matched_core_pi) - 4.474623344997312e-07), abs(float(tur.matched_core_pi) - 4.474623344997312e-07) < 1e-15)
    add("tursiops_extra_directions", int(tur.n_extra_legacy_directions), "2", 0, int(tur.n_extra_legacy_directions) == 2)
    add("tursiops_pooled_all187_pi", float(tur.legacy_all187_matched_core_pi), "0.00054843057065",
        abs(float(tur.legacy_all187_matched_core_pi) - 0.00054843057065), abs(float(tur.legacy_all187_matched_core_pi) - 0.00054843057065) < 1e-12)
    # species legacy benchmark must equal frozen legacy mm/aligned exactly
    lb_err = 0.0
    for r in ms.sort_values("species_key").itertuples(index=False):
        sub = fmd[fmd.species_key == r.species_key]
        exp = sub.legacy_core_mm.sum() / sub.legacy_core_aligned.sum()
        lb_err = max(lb_err, abs(float(r.legacy_benchmark_pi_core) - exp))
    add("species_frozen_legacy_benchmark_error", lb_err, "<1e-12", lb_err, lb_err < 1e-12)

    # 3. Synthetic C tests, shared full-alignment repeats, exact branch
    syn_summary = syn[syn.all_ok.notna()]
    add("synthetic_c_summary_all_ok", bool(syn_summary.all_ok.astype(bool).all()), True,
        int((~syn_summary.all_ok.astype(bool)).sum()), bool(syn_summary.all_ok.astype(bool).all()))
    add("synthetic_c_fields_all_ok", bool(syn.loc[syn.ok.notna(), "ok"].astype(bool).all()), True,
        int((~syn.loc[syn.ok.notna(), "ok"].astype(bool)).sum()), bool(syn.loc[syn.ok.notna(), "ok"].astype(bool).all()))
    for name, rowtest, exp in [
        ("synthetic_ambiguous", "field_ambiguous", 1),
        ("synthetic_repeat_excluded", "field_repeat_excluded", 26),
        ("synthetic_reverse_present", "synthetic_reverse_strand_descending_intervals", True),
        ("synthetic_reverse_raw", "reverse_field_raw_matched", 80),
        ("synthetic_reverse_unique", "reverse_field_unique_matched", 40),
        ("synthetic_reverse_core", "reverse_field_core_callable", 30),
        ("synthetic_repeat_paf_excluded", "repeat_field_repeat_excluded", 10),
        ("synthetic_repeat_paf_summary", "synthetic_repeat_mask_from_full_paf", True)]:
        if isinstance(exp, bool):
            val = bool(syn.loc[syn.test == rowtest, "all_ok"].iloc[0])
            add(name, val, exp, 0, val == exp)
        else:
            val = int(syn.loc[syn.test == rowtest, "observed"].iloc[0])
            add(name, val, exp, val - exp, val == exp)

    add("exact_assay_ok_directions", int(esum["exact_assay_ok"]), "185", int(esum["exact_assay_ok"]) - 185, int(esum["exact_assay_ok"]) == 185)
    add("exact_source_or_mask_unavailable", int(esum["exact_source_or_mask_unavailable"]), "2",
        int(esum["exact_source_or_mask_unavailable"]) - 2, int(esum["exact_source_or_mask_unavailable"]) == 2)
    add("directions_with_shared_records", int(esum["directions_with_shared_records"]), "185",
        int(esum["directions_with_shared_records"]) - 185, int(esum["directions_with_shared_records"]) == 185)
    add("total_shared_records", int(esum["total_shared_records"]), "2665888", int(esum["total_shared_records"]) - 2665888, int(esum["total_shared_records"]) == 2665888)
    add("total_exact_records", int(shared_rec.exact_records.sum()), "5889591", int(shared_rec.exact_records.sum()) - 5889591, int(shared_rec.exact_records.sum()) == 5889591)
    add("total_sweepga_records", int(shared_rec.sweepga_records.sum()), "6793190", int(shared_rec.sweepga_records.sum()) - 6793190, int(shared_rec.sweepga_records.sum()) == 6793190)
    add("aeg_forward_exact_records", int(esum["aegotheles_forward_exact_records"]), "18843",
        int(esum["aegotheles_forward_exact_records"]) - 18843, int(esum["aegotheles_forward_exact_records"]) == 18843)
    add("aeg_forward_shared_records", int(esum["aegotheles_forward_shared_records"]), "11680",
        int(esum["aegotheles_forward_shared_records"]) - 11680, int(esum["aegotheles_forward_shared_records"]) == 11680)
    add("shared_total_callable", int(esum["shared_total_callable"]), "248112146503",
        int(esum["shared_total_callable"]) - 248112146503, int(esum["shared_total_callable"]) == 248112146503)
    add("shared_total_repeat_excluded", int(esum["shared_total_repeat_excluded"]), "6783527273",
        int(esum["shared_total_repeat_excluded"]) - 6783527273, int(esum["shared_total_repeat_excluded"]) == 6783527273)
    add("shared_directions_with_repeat", int(esum["shared_directions_with_repeat_exclusion"]), "185",
        int(esum["shared_directions_with_repeat_exclusion"]) - 185, int(esum["shared_directions_with_repeat_exclusion"]) == 185)
    # Independent text-level identity from direction-level shared totals
    add("shared_repeat_eq_raw_minus_unique",
        int(shared_dir.repeat_excluded.sum()), int((shared_dir.raw_matched - shared_dir.unique_matched).sum()), 0,
        int(shared_dir.repeat_excluded.sum()) == int((shared_dir.raw_matched - shared_dir.unique_matched).sum()))
    aeg_sh = shared_dir[shared_dir.direction == "GCA_039906465.1_vs_GCA_039906565.1"].iloc[0]
    add("aeg_forward_shared_repeat_excluded", int(aeg_sh.repeat_excluded), "9169504",
        int(aeg_sh.repeat_excluded) - 9169504, int(aeg_sh.repeat_excluded) == 9169504)
    add("aeg_forward_shared_callable", int(aeg_sh.callable), "732531693",
        int(aeg_sh.callable) - 732531693, int(aeg_sh.callable) == 732531693)
    add("aeg_forward_shared_mismatches", int(aeg_sh.mismatches), "4333330",
        int(aeg_sh.mismatches) - 4333330, int(aeg_sh.mismatches) == 4333330)
    add("shared_callable_le_raw", bool((shared_dir.callable <= shared_dir.raw_matched).all()), True, 0,
        bool((shared_dir.callable <= shared_dir.raw_matched).all()))
    add("exact_species_ok", int(esum["exact_species_ok"]), "89", int(esum["exact_species_ok"]) - 89, int(esum["exact_species_ok"]) == 89)
    add("shared_species_ok", int(esum["shared_species_ok"]), "89", int(esum["shared_species_ok"]) - 89, int(esum["shared_species_ok"]) == 89)
    add("exact_core_available_species", int(dsum["exact_branch_core_available_species_n"]), "87",
        int(dsum["exact_branch_core_available_species_n"]) - 87, int(dsum["exact_branch_core_available_species_n"]) == 87)
    add("exact_core_unavailable_species", ",".join(dsum["exact_core_unavailable_species"]),
        "sternotherus_odoratus,tursiops_truncatus", 0,
        dsum["exact_core_unavailable_species"] == ["sternotherus_odoratus", "tursiops_truncatus"])
    add("exact_core_zero_directions", int(dsum["exact_core_zero_callable_directions"]), "8",
        int(dsum["exact_core_zero_callable_directions"]) - 8, int(dsum["exact_core_zero_callable_directions"]) == 8)
    add("tursiops_shared_core_pi", float(esum["tursiops_frozen_shared_core_pi"]), "4.474623344997312e-07",
        abs(float(esum["tursiops_frozen_shared_core_pi"]) - 4.474623344997312e-07),
        abs(float(esum["tursiops_frozen_shared_core_pi"]) - 4.474623344997312e-07) < 1e-15)
    add("tursiops_shared_matches_frozen_core",
        float(esum["tursiops_frozen_shared_core_pi"]), float(esum["tursiops_frozen_shared_core_pi"]), 0,
        abs(float(esum["tursiops_frozen_shared_core_pi"]) - float(tur.matched_core_pi)) < 1e-15)
    add("tursiops_exact_core_none", esum["tursiops_frozen_exact_core_pi"] is None, True, 0,
        esum["tursiops_frozen_exact_core_pi"] is None)
    add("shared_recoverable_species_n", int(dsum["shared_recoverable_species_n"]), "89",
        int(dsum["shared_recoverable_species_n"]) - 89, int(dsum["shared_recoverable_species_n"]) == 89)
    add("unavailable_rows_n", int(len(unav)), "191", int(len(unav)) - 191, int(len(unav)) == 191)
    add("unavailable_or_nonidentifiable_n", int(dsum["unavailable_or_nonidentifiable_n"]), "102",
        int(dsum["unavailable_or_nonidentifiable_n"]) - 102, int(dsum["unavailable_or_nonidentifiable_n"]) == 102)
    add("recoverable_shared_comparison_n", int(dsum["recoverable_shared_comparison_n"]), "89",
        int(dsum["recoverable_shared_comparison_n"]) - 89, int(dsum["recoverable_shared_comparison_n"]) == 89)
    add("no_blanket_irreconcilable", int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()), "0", 0,
        int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()) == 0)
    ub = dsum["unavailable_status_breakdown"]
    for typ, exp in [("focal_site_composition", 89), ("cross_branch_diversity", 89),
                     ("exact_branch_core_direction", 8), ("exact_branch_direction", 2),
                     ("exact_branch_core_diversity", 2), ("frozen_pair_direction", 1)]:
        add("unavailable_" + typ, int(ub.get(typ, 0)), str(exp), int(ub.get(typ, 0)) - exp, int(ub.get(typ, 0)) == exp)

    # 4. Exact-pair source masking reconciliation
    add("exact_mask_directions_n", int(emsum["n_directions_assessed"]), "185",
        int(emsum["n_directions_assessed"]) - 185, int(emsum["n_directions_assessed"]) == 185)
    add("exact_mask_x_run_values", str(emsum["source_mask_x_run_values"]), "[20]", 0,
        emsum["source_mask_x_run_values"] == [20])
    add("exact_mask_total_columns", int(emsum["total_masked_columns"]), "28909",
        int(emsum["total_masked_columns"]) - 28909, int(emsum["total_masked_columns"]) == 28909)
    add("exact_mask_total_runs", int(emsum["total_masked_runs"]), "1028",
        int(emsum["total_masked_runs"]) - 1028, int(emsum["total_masked_runs"]) == 1028)
    add("exact_mask_directions_with_columns", int(emsum["directions_with_masked_columns"]), "147",
        int(emsum["directions_with_masked_columns"]) - 147, int(emsum["directions_with_masked_columns"]) == 147)
    add("exact_mask_unmasked_diff_dirs", int(emsum["directions_with_unmasked_mismatch_count_difference"]), "147",
        int(emsum["directions_with_unmasked_mismatch_count_difference"]) - 147,
        int(emsum["directions_with_unmasked_mismatch_count_difference"]) == 147)
    for key, nm in [("source_matches_reproduced_n", "matches"), ("source_masked_columns_reproduced_n", "maskcols"),
                    ("source_masked_runs_reproduced_n", "maskruns"), ("source_mismatches_reproduced_n", "mismatches"),
                    ("source_target_cols_reproduced_n", "targetcols"), ("source_pi_reproduced_n", "pi")]:
        add("exact_mask_%s_reproduced" % nm, int(emsum[key]), "185", int(emsum[key]) - 185, int(emsum[key]) == 185)
    add("exact_mask_max_pi_error", float(emsum["max_abs_source_pi_reconstruction_error"]), "0", 0,
        float(emsum["max_abs_source_pi_reconstruction_error"]) == 0.0)
    add("exact_mask_all_recovered_status", int(emsum["reconciliation_status_counts"].get("recovered_source_mask_x20_and_target_cols_rule", 0)),
        "185", 0, int(emsum["reconciliation_status_counts"].get("recovered_source_mask_x20_and_target_cols_rule", 0)) == 185)
    add("exact_mask_aeg_forward_cols", int(emsum["aegotheles_forward"]["source_masked_columns"]), "776",
        int(emsum["aegotheles_forward"]["source_masked_columns"]) - 776,
        int(emsum["aegotheles_forward"]["source_masked_columns"]) == 776)
    add("exact_mask_aeg_forward_runs", int(emsum["aegotheles_forward"]["source_masked_runs"]), "28",
        int(emsum["aegotheles_forward"]["source_masked_runs"]) - 28,
        int(emsum["aegotheles_forward"]["source_masked_runs"]) == 28)
    # direction-level identities across all assessed rows
    add("exact_mask_rows_status_all", bool((emask.reconciliation_status == "recovered_source_mask_x20_and_target_cols_rule").all()), True, 0,
        bool((emask.reconciliation_status == "recovered_source_mask_x20_and_target_cols_rule").all()))
    add("exact_mask_direction_cols_sum", int(emask.masked_x20_columns.sum()), "28909",
        int(emask.masked_x20_columns.sum()) - 28909, int(emask.masked_x20_columns.sum()) == 28909)
    add("exact_mask_target_formula_all",
        int((emask.reconstructed_target_cols == emask.source_target_cols).sum()), "185", 0,
        int((emask.reconstructed_target_cols == emask.source_target_cols).sum()) == 185)
    add("exact_mask_mismatch_formula_all",
        int((emask.cigar_x_columns - emask.masked_x20_columns == emask.source_mismatches).sum()), "185", 0,
        int((emask.cigar_x_columns - emask.masked_x20_columns == emask.source_mismatches).sum()) == 185)

    # 5. Bounds including exact/shared site sets and rounding
    add("overlap_bound_synthetic_all_ok", bool(bsyn.ok.all()), True, int((~bsyn.ok).sum()), bool(bsyn.ok.all()))
    add("direct_inside_overlap_bounds", bool(bdf.direct_inside_bound.all()), True, int((~bdf.direct_inside_bound).sum()), bool(bdf.direct_inside_bound.all()))
    add("core_direct_inside_overlap_bounds", bool(bdf.core_direct_inside_bound.all()), True, int((~bdf.core_direct_inside_bound).sum()), bool(bdf.core_direct_inside_bound.all()))
    add("overlap_informative_fraction", float(bsum["informative_fraction"]), "88/89",
        abs(float(bsum["informative_fraction"]) - 88 / 89), abs(float(bsum["informative_fraction"]) - 88 / 89) < 1e-12)
    add("overlap_nonidentifiable", ",".join(bsum["nonidentifiable_overlap_species"]), "megaderma_spasma", 0,
        bsum["nonidentifiable_overlap_species"] == ["megaderma_spasma"])
    for name, val, exp in [
        ("conservative_upper", float(bsum["empirical_conservative_upper"]), 0.8259873393877184),
        ("exact_primary_max", float(bsum["exact_primary_envelope"][1]), 0.458008461589),
        ("exact_primary_min", float(bsum["exact_primary_envelope"][0]), 0.386755621734),
        ("union_max", float(bsum["matched_empirical_envelope_union"][1]), 0.458008461589),
        ("union_min", float(bsum["matched_empirical_envelope_union"][0]), 0.3857109430713801),
        ("informative_core_upper", float(bsum["informative_core_bound_envelope"][1]), 0.8259873393877184)]:
        add("bounds_" + name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-12)
    add("bounds_core_informative_fraction", float(bsum["core_informative_fraction"]), "86/89",
        abs(float(bsum["core_informative_fraction"]) - 86 / 89), abs(float(bsum["core_informative_fraction"]) - 86 / 89) < 1e-12)
    add("bounds_aeg_count_rounding", bool(bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]), True, 0,
        bool(bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]))
    add("bounds_focal_nonidentifiable_n", int(bsum["focal_site_nonidentifiable_count"]), "89",
        int(bsum["focal_site_nonidentifiable_count"]) - 89, int(bsum["focal_site_nonidentifiable_count"]) == 89)
    add("bounds_unavailable_summary_n", int(bsum["unavailable_comparisons"]), "90",
        int(bsum["unavailable_comparisons"]) - 90, int(bsum["unavailable_comparisons"]) == 90)
    add("bounds_site_set_envelopes_n", int(len(bsum["site_set_envelopes"])), "10",
        int(len(bsum["site_set_envelopes"])) - 10, len(bsum["site_set_envelopes"]) == 10)
    # union must equal min/max over all included site-set envelopes
    envs = bsum["site_set_envelopes"]
    add("bounds_union_formula",
        [float(bsum["matched_empirical_envelope_union"][0]), float(bsum["matched_empirical_envelope_union"][1])],
        [min(v[0] for v in envs.values()), max(v[1] for v in envs.values())], 0.0,
        abs(bsum["matched_empirical_envelope_union"][0] - min(v[0] for v in envs.values())) < 1e-12 and
        abs(bsum["matched_empirical_envelope_union"][1] - max(v[1] for v in envs.values())) < 1e-12)

    # 6. Discrepancy with consistent all-187 and frozen-pair denominators
    add("discrepancy_n_species", int(dsum["n_species"]), "89", 0, int(dsum["n_species"]) == 89)
    add("discrepancy_matched_below_legacy", int(dsum["matched_core_below_legacy_benchmark_n"]), "89",
        int(dsum["matched_core_below_legacy_benchmark_n"]) - 89, int(dsum["matched_core_below_legacy_benchmark_n"]) == 89)
    add("discrepancy_legacy_below_exact", int(dsum["legacy_benchmark_below_exact_pair_n"]), "87",
        int(dsum["legacy_benchmark_below_exact_pair_n"]) - 87, int(dsum["legacy_benchmark_below_exact_pair_n"]) == 87)
    add("discrepancy_matched_outside_exact", int(dsum["matched_core_outside_exact_pair_range_n"]), "89",
        int(dsum["matched_core_outside_exact_pair_range_n"]) - 89, int(dsum["matched_core_outside_exact_pair_range_n"]) == 89)
    add("discrepancy_fig_outside_exact", int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]), "82",
        int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]) - 82, int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]) == 82)
    add("discrepancy_exact_core_outside_exact", int(dsum["exact_core_outside_exact_pair_range_n"]), "87",
        int(dsum["exact_core_outside_exact_pair_range_n"]) - 87, int(dsum["exact_core_outside_exact_pair_range_n"]) == 87)
    for name, key, exp in [
        ("all187_callable_fraction", "matched_core_callable_fraction_of_legacy", 0.9747040915510914),
        ("all187_mm_reduction", "matched_core_mm_below_legacy_fraction", 0.15354129268544303),
        ("frozen_callable_fraction", "frozen_matched_core_callable_fraction_of_legacy", 0.9737142525342922),
        ("frozen_mm_reduction", "frozen_matched_core_mm_below_legacy_fraction", 0.15289841840707885),
        ("matched_over_legacy_median", "matched_core_over_legacy_median", 0.8722296464027667),
        ("legacy_over_exact_median", "legacy_over_exact_median", 0.41245271878847906),
        ("matched_over_exact_median", "matched_core_over_exact_median", 0.33902509811249487),
        ("exact_core_over_exact_median", "exact_core_over_exact_median", 0.4576134899312579),
        ("exact_all_over_exact_median", "exact_all_over_exact_median", 1.0016104701405926)]:
        add("discrepancy_" + name, float(dsum[key]), str(exp), abs(float(dsum[key]) - exp), abs(float(dsum[key]) - exp) < 1e-12)
    # Independently recompute all-187 ratios from direction table and frozen-pair ratios
    all_ratio = md.core_callable.sum() / md.legacy_core_aligned.sum()
    all_mm = 1.0 - md.core_mismatches.sum() / md.legacy_core_mm.sum()
    fr_ratio = fmd.core_callable.sum() / fmd.legacy_core_aligned.sum()
    fr_mm = 1.0 - fmd.core_mismatches.sum() / fmd.legacy_core_mm.sum()
    add("discrepancy_all187_ratio_independent", all_ratio, 0.9747040915510914, abs(all_ratio - 0.9747040915510914),
        abs(all_ratio - 0.9747040915510914) < 1e-12)
    add("discrepancy_all187_mm_independent", all_mm, 0.15354129268544303, abs(all_mm - 0.15354129268544303),
        abs(all_mm - 0.15354129268544303) < 1e-12)
    add("discrepancy_frozen_ratio_independent", fr_ratio, 0.9737142525342922, abs(fr_ratio - 0.9737142525342922),
        abs(fr_ratio - 0.9737142525342922) < 1e-12)
    add("discrepancy_frozen_mm_independent", fr_mm, 0.15289841840707885, abs(fr_mm - 0.15289841840707885),
        abs(fr_mm - 0.15289841840707885) < 1e-12)
    add("discrepancy_all187_denominators",
        f"{dsum['legacy_aligned_core_total']}/{dsum['matched_core_callable_total']}/{dsum['legacy_core_mm_total']}/{dsum['matched_core_mm_total']}",
        "290918036364/283559000350/784842767/664336994", 0,
        (dsum["legacy_aligned_core_total"], dsum["matched_core_callable_total"], dsum["legacy_core_mm_total"], dsum["matched_core_mm_total"]) ==
        (290918036364, 283559000350, 784842767, 664336994))
    add("discrepancy_frozen_denominators",
        f"{dsum['frozen_legacy_aligned_core_total']}/{dsum['frozen_matched_core_callable_total']}/{dsum['frozen_legacy_core_mm_total']}/{dsum['frozen_matched_core_mm_total']}",
        "275853322355/268602311586/778129115/659154404", 0,
        (dsum["frozen_legacy_aligned_core_total"], dsum["frozen_matched_core_callable_total"], dsum["frozen_legacy_core_mm_total"], dsum["frozen_matched_core_mm_total"]) ==
        (275853322355, 268602311586, 778129115, 659154404))
    add("discrepancy_raw_plus_gap_error", float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]), "0", 0,
        float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]) == 0.0)
    add("discrepancy_matched_ratio_range",
        [float(dsum["matched_core_over_legacy_range"][0]), float(dsum["matched_core_over_legacy_range"][1])],
        [0.04849945498448399, 0.9740839498089557], 0,
        abs(dsum["matched_core_over_legacy_range"][0] - 0.04849945498448399) < 1e-12 and
        abs(dsum["matched_core_over_legacy_range"][1] - 0.9740839498089557) < 1e-12)
    for name, val, exp in [
        ("canis_shared_core", float(dsum["canis"]["shared_core_pi"]), 0.00095460784795),
        ("aeg_shared_core", float(dsum["aegotheles"]["shared_core_pi"]), 0.00557629488335),
        ("aeg_matched_core", float(dsum["aegotheles"]["matched_core_pi"]), 0.005766495849728999),
        ("canis_exact_core", float(dsum["canis"]["exact_core_pi"]), 0.00111489751414),
        ("aeg_exact_core", float(dsum["aegotheles"]["exact_core_pi"]), 0.00627101790789),
        ("tursiops_legacy_frozen", float(dsum["tursiops"]["legacy_pi_core"]), 4.539120776965721e-06)]:
        add("discrepancy_" + name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-12)
    add("discrepancy_tursiops_shared_core", float(dsum["tursiops"]["shared_core_pi"]), "4.474623344997312e-07",
        abs(float(dsum["tursiops"]["shared_core_pi"]) - 4.474623344997312e-07),
        abs(float(dsum["tursiops"]["shared_core_pi"]) - 4.474623344997312e-07) < 1e-15)
    add("discrepancy_exact_mask_reconciled_n", int(dsum["exact_mask_reconciled_directions_n"]), "185",
        int(dsum["exact_mask_reconciled_directions_n"]) - 185, int(dsum["exact_mask_reconciled_directions_n"]) == 185)

    # 7. Ordinary-background model, common envelope and corrected pointwise relaxation
    add("model_cases_n", int(len(cases)), "608", int(len(cases)) - 608, int(len(cases)) == 608)
    add("missing_switching_scenarios_n", int(len(miss)), "22", int(len(miss)) - 22, int(len(miss)) == 22)
    for name, key, exp in [
        ("sym_feasible_n", "sym_feasible_n", 343), ("asym_feasible_n", "asym_feasible_n", 343),
        ("sym_pointwise_feasible_n", "sym_pointwise_feasible_n", 343),
        ("asym_pointwise_feasible_n", "asym_pointwise_feasible_n", 343),
        ("sym_feasible_empcensus_n", "sym_feasible_empcensus_n", 433),
        ("asym_feasible_empcensus_n", "asym_feasible_empcensus_n", 433),
        ("witness_n", "witness_n", 0),
        ("pointwise_only_possible_n", "n_cases_pointwise_only_possible", 0),
        ("sym_pointwise_only_feasible", "n_cases_sym_pointwise_only_feasible", 0),
        ("asym_pointwise_only_feasible", "n_cases_asym_pointwise_only_feasible", 0),
        ("T_optimistic_possible_n", "T_optimistic_possible_pbg_grid_n", 534)]:
        add("model_" + name, int(msum[key]), str(exp), int(msum[key]) - exp, int(msum[key]) == exp)
    for name, key, exp in [
        ("sym_gc_min_lo", "sym_gc_min_range", [0.992012170290236, 0.9991179333028891]),
        ("asym_gc_min_range", "asym_gc_min_range", [0.9853552148008142, 0.9990928778940917]),
        ("sym_gc_min_empcensus_range", "sym_gc_min_empcensus_range", [0.9915515898695193, 0.9991173937690597]),
        ("asym_gc_min_empcensus_range", "asym_gc_min_empcensus_range", [0.9840995495765695, 0.9990923383670246])]:
        val = msum[key]; ok = abs(val[0] - exp[0]) < 1e-12 and abs(val[1] - exp[1]) < 1e-12
        add("model_" + name, val, exp, 0.0, ok)
    for name, key, exp in [
        ("sym_gc_min_median", "sym_gc_min_median", 0.9962498662596175),
        ("asym_gc_min_median", "asym_gc_min_median", 0.9921109643555397)]:
        val = float(msum[key]); add("model_" + name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-12)
    add("model_empirical_overlap_total_zero",
        int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] + msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]),
        "0", 0, int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] + msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]) == 0)
    add("model_asym_pbg_zero", str(msum["asym_pbg_values"]), "[0.0]", 0, msum["asym_pbg_values"] == [0.0])
    add("model_asym_brent", "Brent" in msum["asym_pbg_method"], True, 0, "Brent" in msum["asym_pbg_method"])
    add("model_cert_status", str(msum["certification_status_counts"]),
        "{'certified_feasible_conservative_envelopes': 343, 'not_certified_feasible_conservative_envelopes': 265}", 0,
        msum["certification_status_counts"] == {"certified_feasible_conservative_envelopes": 343,
                                                  "not_certified_feasible_conservative_envelopes": 265})
    add("model_stage2_status_split", str(msum["not_certified_feasible_by_stage2_status"]),
        "{'excluded': 168, 'unresolved': 97}", 0,
        msum["not_certified_feasible_by_stage2_status"] == {"excluded": 168, "unresolved": 97})
    add("model_certified_all_supported",
        str(msum["certified_feasible_by_stage2_status"]), "{'supported': 343}", 0,
        msum["certified_feasible_by_stage2_status"] == {"supported": 343})
    add("model_empirical_envelope_hi", float(msum["empirical_matched_gc_envelope"][1]), "0.458008461589",
        abs(float(msum["empirical_matched_gc_envelope"][1]) - 0.458008461589),
        abs(float(msum["empirical_matched_gc_envelope"][1]) - 0.458008461589) < 1e-12)
    gap_direct = float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1])
    gap_cons = float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_conservative_upper"])
    add("model_gap_direct", gap_direct, "0.527346753212", abs(gap_direct - 0.5273467532118142),
        abs(gap_direct - 0.5273467532118142) < 1e-12)
    add("model_gap_conservative", gap_cons, "0.159367875413", abs(gap_cons - 0.15936787541309583),
        abs(gap_cons - 0.15936787541309583) < 1e-12)
    pw_diff = float(max((cases.sym_pointwise_gc_min - cases.sym_gc_min).abs().max(),
                        (cases.asym_pointwise_gc_min - cases.asym_gc_min).abs().max()))
    add("model_pointwise_vs_joint_diff", pw_diff, "4.99473110001e-05", abs(pw_diff - 4.9947311000053674e-05),
        abs(pw_diff - 4.9947311000053674e-05) < 1e-15)
    add("model_grid_rows_n", int(len(grid)), "14063", int(len(grid)) - 14063, int(len(grid)) == 14063)
    add("model_grid_joint_implies_pointwise",
        int((grid.joint_feasible.astype(bool) & ~grid.pointwise_feasible.astype(bool)).sum()), "0", 0,
        int((grid.joint_feasible.astype(bool) & ~grid.pointwise_feasible.astype(bool)).sum()) == 0)
    add("model_grid_joint_n", int(grid.joint_feasible.astype(bool).sum()), "14063", 0,
        int(grid.joint_feasible.astype(bool).sum()) == 14063)
    # pointwise relaxation must not require one constant GC across x: independent
    # recomputation from case trajectories on a supported case
    for pref in ["sym", "asym"]:
        sub = cases[cases[pref + "_feasible"].astype(bool)]
        fc = np.where(sub.p_c_mean_max > (0.5 if pref == "sym" else 0.0), sub[pref + "_f_lo"], sub[pref + "_f_hi"])
        calc = fc * sub.p_c_mean_max + (1.0 - fc) * (0.5 if pref == "sym" else 0.0)
        obs = sub[pref + "_gc_min"]
        err = float(np.max(np.abs(calc - obs)))
        add("model_%s_gc_req_formula_error" % pref, err, "<1e-12", err, err < 1e-12)
    add("model_coupling_scale0_diff",
        float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])), "<3e-5",
        float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])),
        float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])) < 3e-5)
    add("model_empirical_census_diff",
        float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])), "<0.003",
        float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])),
        float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])) < 0.003)
    # scenario failure counts
    fail = s2c[s2c.primary_status != "supported"]
    counts = fail.groupby(["kind", "scenario"]).size().to_dict()
    exp_counts = {("permanent", "permanent_g0.014"): 63, ("permanent", "permanent_g0.05"): 10,
                  ("permanent", "permanent_g0.178"): 1, ("switching", "sw_g0.05_full"): 80,
                  ("switching", "sw_g0.05_half"): 10, ("switching", "sw_g0.178_full"): 89,
                  ("switching", "sw_g0.178_half"): 12}
    add("model_failure_scenario_counts", str(counts), str(exp_counts), 0,
        counts == exp_counts and sum(counts.values()) == 265)
    c9 = cases[(cases.combo_idx == 9) & (cases.scenario == "permanent_g0.178")].iloc[0]
    add("model_combo9_asym_gc_min", float(c9.asym_gc_min), "0.9853552148008142",
        abs(float(c9.asym_gc_min) - 0.9853552148008142), abs(float(c9.asym_gc_min) - 0.9853552148008142) < 1e-12)
    # Independent direct feasible replay (baseline supported case, p_bg=.5)
    st2 = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid2 = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_grid.tsv"), sep="\t")[
        ["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    gd = grid2.iloc[49]; gm = sm.GeneralModel(float(gd.mu), float(gd.U), float(gd.delta))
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
    add("model_direct_Tmax", float(Tagg_hi.max()), "<=0.01643", float(Tagg_hi.max()) - 0.01643,
        float(Tagg_hi.max()) <= 0.01643 + 1e-12)
    add("model_direct_beta_abs", float(np.max(np.abs(rd))), "<=0.1", float(np.max(np.abs(rd))) - 0.1,
        float(np.max(np.abs(rd))) <= 0.1 + 1e-9)

    # 8. Scaled-neutral suppression (matched union envelope including exact/shared)
    ps = ssum["primary_matched_empirical"]; ws = ssum["whole_genome_sensitivity"]; scmp = ssum["stage2_comparison"]
    add("scaled_cases_n", int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])), "608",
        int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])) - 608,
        int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])) == 608)
    for key, exp, nm in [("positive_feasible_n", 506, "positive"), ("s001_n", 158, "s001"),
                         ("s1_n", 0, "s1"), ("infeasible_n", 102, "infeasible"),
                         ("scale0_positive_n", 506, "scale0_positive")]:
        add("scaled_" + nm, int(ps[key]), str(exp), int(ps[key]) - exp, int(ps[key]) == exp)
    for name, val, exp in [
        ("smax_min", float(ps["s_max_range"][0]), 3.182577485628834e-05),
        ("smax_max", float(ps["s_max_range"][1]), 0.01977489588876147),
        ("smax_median", float(ps["s_max_median"]), 0.007714987172243156),
        ("supp_min", float(ps["suppression_range"][0]), 50.56916636250525),
        ("supp_max", float(ps["suppression_range"][1]), 31421.07315581709),
        ("supp_median", float(ps["suppression_median"]), 129.61799656457464),
        ("scale0_diff", float(ps["max_scale0_diff"]), 2.028594189004764e-05),
        ("stage2_max_delta", float(scmp["max_abs_delta"]), 8.039804806147036e-05)]:
        add("scaled_" + name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-9)
    add("scaled_stage2_status_changed", int(scmp["n_positive_changed"]), "0", 0, int(scmp["n_positive_changed"]) == 0)
    add("scaled_whole_genome_s001", int(ws["s001_n"]), "154", int(ws["s001_n"]) - 154, int(ws["s001_n"]) == 154)
    add("scaled_whole_genome_positive", int(ws["positive_feasible_n"]), "506", int(ws["positive_feasible_n"]) - 506,
        int(ws["positive_feasible_n"]) == 506)
    # scaled neutral matched envelope must use exact/shared union upper bound
    add("scaled_envelope_hi", float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]),
        "0.458008461589", abs(float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]) - 0.458008461589),
        abs(float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]) - 0.458008461589) < 1e-12)

    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(S3, "stage3_validation.tsv"), sep="\t", index=False)
    out = dict(all_validations_passed=True, n_checks=int(len(vdf)),
               matched_species=int(len(ms)), legacy_directions=int(len(md)), model_cases=int(len(cases)),
               empirical_gc_range=[float(ms.matched_all_gc_frac.min()), float(ms.matched_all_gc_frac.max())],
               empirical_union_range=bsum["matched_empirical_envelope_union"],
               empirical_conservative_upper=float(bsum["empirical_conservative_upper"]),
               model_sym_gc_min_range=msum["sym_gc_min_range"], model_asym_gc_min_range=msum["asym_gc_min_range"],
               witness_n=int(msum["witness_n"]))
    json.dump(out, open(os.path.join(S3, "stage3_validation.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
