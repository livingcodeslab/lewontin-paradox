#!/usr/bin/env python3
"""Independent numerical/analytic checks for Stage 3 (third-audit rework)."""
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
    cw = pd.read_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t")
    fdir = pd.read_csv(os.path.join(S3, "stage3_crosswalk_frozen_pair_directions.tsv"), sep="\t")
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    dsum = json.load(open(os.path.join(S3, "stage3_discrepancy_summary.json")))
    msum = json.load(open(os.path.join(S3, "stage3_model_summary.json")))
    ssum = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))
    esum = json.load(open(os.path.join(S3, "stage3_exact_summary.json")))
    emsum = json.load(open(os.path.join(S3, "stage3_exact_mask_summary.json")))
    csum = json.load(open(os.path.join(S3, "stage3_coordinate_overlap_summary.json")))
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
    coord_dir = pd.read_csv(os.path.join(S3, "stage3_coordinate_overlap.tsv"), sep="\t")
    coord_sp = pd.read_csv(os.path.join(S3, "stage3_coordinate_overlap_species.tsv"), sep="\t")
    emask = pd.read_csv(os.path.join(S3, "stage3_exact_mask_reconciliation.tsv"), sep="\t")
    bmark = pd.read_csv(os.path.join(S3, "stage3_benchmark_reconciliation.tsv"), sep="\t")
    rsum = json.load(open(os.path.join(S3, "stage3_residual_summary.json")))
    rdir = pd.read_csv(os.path.join(S3, "stage3_residual_overlap.tsv"), sep="\t")
    s2c = pd.read_csv(os.path.join(S2, "stage2_grid_classifications.tsv"), sep="\t")
    full = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/full.tsv"), sep="\t")

    # 1. Provenance crosswalk, local masks and pair IDs
    add("crosswalk_species_n", int(len(sc)), "89", int(len(sc)) - 89, int(len(sc)) == 89)
    add("crosswalk_figure_data_n", int(sc.in_figure_data_clean.sum()), "82", int(sc.in_figure_data_clean.sum()) - 82, int(sc.in_figure_data_clean.sum()) == 82)
    add("crosswalk_primary_n", int(sc.in_primary_463.sum()), "82", int(sc.in_primary_463.sum()) - 82, int(sc.in_primary_463.sum()) == 82)
    add("crosswalk_screened_n", int(sc.in_screened_192.sum()), "51", int(sc.in_screened_192.sum()) - 51, int(sc.in_screened_192.sum()) == 51)
    add("legacy_window_directions_n", int(len(md)), "187", int(len(md)) - 187, int(len(md)) == 187)
    add("frozen_pair_directions_total", int(len(fdir)), "178", int(len(fdir)) - 178, int(len(fdir)) == 178)
    add("frozen_pair_directions_available", int(fdir.matched_source_available.sum()), "177", int(fdir.matched_source_available.sum()) - 177, int(fdir.matched_source_available.sum()) == 177)
    add("frozen_missing_pan", ",".join(fdir.loc[~fdir.matched_source_available, "direction"]),
        "GCF_029289425.2_vs_GCA_028858825.2", 0,
        list(fdir.loc[~fdir.matched_source_available, "direction"]) == ["GCF_029289425.2_vs_GCA_028858825.2"])
    add("matched_directions_ok", int((md.matched_assay_status == "ok").sum()), "187", 0, int((md.matched_assay_status == "ok").sum()) == 187)
    add("matched_species_ok", int((ms.matched_assay_status == "ok").sum()), "89", 0, int((ms.matched_assay_status == "ok").sum()) == 89)
    add("current_masks_present", int(md.current_mask_present.astype(bool).sum()), "185", 0, int(md.current_mask_present.astype(bool).sum()) == 185)
    add("exact_pafs_present", int(md.exact_present.astype(bool).sum()), "185", 0, int(md.exact_present.astype(bool).sum()) == 185)
    local_masks = md.loc[md.current_mask_present.astype(bool), "current_mask_path"].astype(str)
    add("current_mask_paths_local_relative", int(local_masks.str.startswith("analysis/biological_plateau_stage3/current_masks/").sum()),
        "185", 0, int(local_masks.str.startswith("analysis/biological_plateau_stage3/current_masks/").sum()) == 185 and
        all(os.path.exists(os.path.join(REPO, p)) for p in local_masks))
    add("current_mask_files_n", len(glob.glob(os.path.join(HERE, "current_masks", "*.core.bed"))), "185", 0,
        len(glob.glob(os.path.join(HERE, "current_masks", "*.core.bed"))) == 185)
    # assembly_pair_id must agree with full.tsv canonical unordered pair id for all directions
    pair_by_set = {}
    for pid in full.pair_id.astype(str).unique():
        parts = pid.split("__")
        if len(parts) == 2:
            pair_by_set[frozenset(parts)] = pid
    pbad = []
    for r in cw.itertuples(index=False):
        a, b = str(r.direction).split("_vs_")
        canon = pair_by_set.get(frozenset([a, b]))
        if canon is not None and str(r.assembly_pair_id) != canon:
            pbad.append(r.direction)
    add("assembly_pair_ids_match_full_tsv", len(pbad), "0", len(pbad), len(pbad) == 0)
    add("is_frozen_directions_n", int(md.is_frozen_gc_pair.astype(bool).sum()), "177", 0, int(md.is_frozen_gc_pair.astype(bool).sum()) == 177)
    add("extra_legacy_directions_n", int((~md.is_frozen_gc_pair.astype(bool)).sum()), "10", 0, int((~md.is_frozen_gc_pair.astype(bool)).sum()) == 10)
    add("frozen_directions_in_species_sum", int(ms.n_matched_directions.sum()), "177", 0, int(ms.n_matched_directions.sum()) == 177)
    # Required Canis assembly-collision and original core-denominator regressions
    canis_core = [int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_min"].iloc[0]),
                  int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_max"].iloc[0])]
    aeg_core = [int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_min"].iloc[0]),
                int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_max"].iloc[0])]
    canis_row = ms[ms.species_key == "canis_lupus_baileyi"].iloc[0]
    add("canis_core_denominator_regression", str(canis_core), "[2057082135, 2063916362]", 0,
        canis_core == [2057082135, 2063916362])
    add("aegotheles_core_denominator_regression", str(aeg_core), "[991624786, 991990865]", 0,
        aeg_core == [991624786, 991990865])
    add("canis_assembly_pair_identity", str(canis_row.gc_pair_id), "GCA_048164845.1__GCF_048164855.1", 0,
        str(canis_row.gc_pair_id) == "GCA_048164845.1__GCF_048164855.1")
    add("canis_assembly_collision_avoided",
        (str(canis_row.gc_query_assembly), str(canis_row.gc_target_assembly)),
        ("GCA_048164845.1", "GCF_048164855.1"), 0,
        (str(canis_row.gc_query_assembly), str(canis_row.gc_target_assembly)) == ("GCA_048164845.1", "GCF_048164855.1"))

    # 2. Matched coordinate/count relations and frozen-pair aggregation
    chk = md.merge(coredir[["pair_id", "aligned_total"]], left_on="direction", right_on="pair_id", how="left")
    rel_err = float((chk.raw_matched + chk.gap_target - chk.aligned_total).abs().max())
    add("matched_raw_plus_gap_target_equals_legacy", rel_err, "0", rel_err, rel_err == 0.0)
    add("matched_unique_eq_raw_minus_repeat", bool((md.unique_matched == md.raw_matched - md.repeat_excluded).all()), True, 0,
        bool((md.unique_matched == md.raw_matched - md.repeat_excluded).all()))
    add("matched_callable_plus_ambiguous_eq_unique", bool((md.callable + md.ambiguous == md.unique_matched).all()), True, 0,
        bool((md.callable + md.ambiguous == md.unique_matched).all()))
    agg_err = 0.0
    for r in ms.itertuples(index=False):
        sub = md[(md.species_key == r.species_key) & (md.matched_assay_status == "ok") & md.is_frozen_gc_pair.astype(bool)]
        if len(sub) == 0:
            continue
        agg_err = max(agg_err,
                      abs(r.matched_all_gc_frac - (sub.query_gc.sum() + sub.target_gc.sum()) / (2.0 * sub.callable.sum())),
                      abs(r.matched_all_pi - sub.mismatches.sum() / sub.callable.sum()),
                      abs(r.matched_core_pi - sub.core_mismatches.sum() / sub.core_callable.sum()),
                      abs(r.matched_core_callable - sub.core_callable.sum()))
    add("matched_species_frozen_aggregation_error", agg_err, "<1e-9", agg_err, agg_err < 1e-9)
    sums = {
        "all187_raw": (int(md.raw_matched.sum()), 350727852239),
        "all187_repeat": (int(md.repeat_excluded.sum()), 16760000145),
        "all187_callable": (int(md.callable.sum()), 333967852094),
        "all187_gap_query": (int(md.gap_query.sum()), 512239561),
        "all187_gap_target": (int(md.gap_target.sum()), 501658422),
        "all187_ambiguous": (int(md.ambiguous.sum()), 0),
        "all187_core_callable": (int(md.core_callable.sum()), 283559000350),
        "all187_core_mm": (int(md.core_mismatches.sum()), 664336994),
    }
    fmd = md[md.is_frozen_gc_pair.astype(bool)]
    sums.update({
        "frozen_raw": (int(fmd.raw_matched.sum()), 330129730215),
        "frozen_repeat": (int(fmd.repeat_excluded.sum()), 16338031085),
        "frozen_callable": (int(fmd.callable.sum()), 313791699130),
        "frozen_core_callable": (int(fmd.core_callable.sum()), 268602311586),
        "frozen_core_mm": (int(fmd.core_mismatches.sum()), 659154404),
    })
    for k, (v, e) in sums.items():
        add("matched_" + k, v, str(e), v - e, v == e)
    for k, val, exp in [
        ("gc_min", float(ms.matched_all_gc_frac.min()), 0.38572230934816),
        ("gc_max", float(ms.matched_all_gc_frac.max()), 0.4569452090875431),
        ("core_gc_min", float(ms.matched_core_gc_frac.min()), 0.3875018068094753),
        ("core_gc_max", float(ms.matched_core_gc_frac.max()), 0.45761472404344006),
        ("primary_gc_median", float(ms.matched_primary_assembly_gc.median()), 0.4201648670603994),
        ("all_pi_min", float(ms.matched_all_pi.min()), 1.3410438288416025e-06),
        ("all_pi_max", float(ms.matched_all_pi.max()), 0.011230500068084678),
        ("core_pi_min", float(ms.matched_core_pi.min()), 4.474623344997312e-07),
        ("core_pi_max", float(ms.matched_core_pi.max()), 0.009726065506061733)]:
        add("matched_" + k, val, str(exp), abs(val - exp), abs(val - exp) < 1e-12)

    # 3. Benchmark estimands: original + frozen/all weighted replacements
    bcol = ms.set_index("species_key")
    # independently recompute original and weighted benchmarks per species from direction tables/coreden
    b_err = 0.0
    for r in ms.itertuples(index=False):
        sub_all = md[md.species_key == r.species_key]
        sub_fr = sub_all[sub_all.is_frozen_gc_pair.astype(bool)]
        orig = float(coreden.loc[coreden.species_key == r.species_key, "pi_core_mean"].iloc[0])
        allw = sub_all.legacy_core_mm.sum() / sub_all.legacy_core_aligned.sum()
        fw = sub_fr.legacy_core_mm.sum() / sub_fr.legacy_core_aligned.sum()
        b_err = max(b_err, abs(float(r.legacy_benchmark_pi_core_original) - orig),
                    abs(float(r.legacy_benchmark_pi_core_all187_weighted) - allw),
                    abs(float(r.legacy_benchmark_pi_core_frozen_weighted) - fw))
    add("benchmark_columns_recomputed_error", b_err, "<1e-12", b_err, b_err < 1e-12)
    add("benchmark_reconciliation_table_n", len(bmark), "89", len(bmark) - 89, len(bmark) == 89)
    for name, val, exp in [
        ("matched_original_below_n", int((ms.matched_core_pi < ms.legacy_benchmark_pi_core_original).sum()), 85),
        ("original_below_exact_n", int((ms.legacy_benchmark_pi_core_original < ms.exact_pair_pi_snv_mean).sum()), 87),
        ("matched_frozen_below_n", int((ms.matched_core_pi < ms.legacy_benchmark_pi_core_frozen_weighted).sum()), 89),
        ("frozen_below_exact_n", int((ms.legacy_benchmark_pi_core_frozen_weighted < ms.exact_pair_pi_snv_mean).sum()), 87),
        ("matched_allweighted_below_n", int((ms.matched_core_pi < ms.legacy_benchmark_pi_core_all187_weighted).sum()), 87),
        ("allweighted_below_exact_n", int((ms.legacy_benchmark_pi_core_all187_weighted < ms.exact_pair_pi_snv_mean).sum()), 87),
        ("fig_matched_original_below_n", int((ms[ms.in_figure_data.astype(bool)].matched_core_pi < ms[ms.in_figure_data.astype(bool)].legacy_benchmark_pi_core_original).sum()), 79),
        ("fig_original_below_exact_n", int((ms[ms.in_figure_data.astype(bool)].legacy_benchmark_pi_core_original < ms[ms.in_figure_data.astype(bool)].exact_pair_pi_snv_mean).sum()), 80),
        ("fig_matched_frozen_below_n", int((ms[ms.in_figure_data.astype(bool)].matched_core_pi < ms[ms.in_figure_data.astype(bool)].legacy_benchmark_pi_core_frozen_weighted).sum()), 82),
        ("weighting_changed_all187_n", int((ms.legacy_benchmark_pi_core_all187_weighted != ms.legacy_benchmark_pi_core_original).sum()), 88),
        ("weighting_changed_frozen_n", int((ms.legacy_benchmark_pi_core_frozen_weighted != ms.legacy_benchmark_pi_core_original).sum()), 88)]:
        add("benchmark_" + name, val, str(exp), val - exp, val == exp)
    turs = ms[ms.species_key == "tursiops_truncatus"].iloc[0]
    sai = ms[ms.species_key == "saimiri_boliviensis"].iloc[0]
    for name, val, exp in [
        ("turs_original", float(turs.legacy_benchmark_pi_core_original), 0.000495863667296),
        ("turs_frozen", float(turs.legacy_benchmark_pi_core_frozen_weighted), 4.53912077697e-06),
        ("turs_ratio_orig_exact", float(turs.legacy_pi_core_over_exact_pair_mean), 231.295877648),
        ("turs_ratio_frozen_exact", float(turs.legacy_frozen_weighted_over_exact_pair_mean), 2.11727535834),
        ("saimiri_original", float(sai.legacy_benchmark_pi_core_original), 0.000492659429256),
        ("saimiri_allweighted", float(sai.legacy_benchmark_pi_core_all187_weighted), 0.000699752592016),
        ("saimiri_matched", float(sai.matched_core_pi), 0.00068161776872)]:
        add("benchmark_" + name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-8)
    add("benchmark_orig_median_ratio", float(ms.matched_core_over_legacy_pi_core.median()), "0.884296928246",
        abs(float(ms.matched_core_over_legacy_pi_core.median()) - 0.8842969282463846),
        abs(float(ms.matched_core_over_legacy_pi_core.median()) - 0.8842969282463846) < 1e-12)
    add("benchmark_frozen_median_ratio", float(ms.matched_core_over_legacy_pi_core_frozen_weighted.median()), "0.872229646403",
        abs(float(ms.matched_core_over_legacy_pi_core_frozen_weighted.median()) - 0.8722296464027667),
        abs(float(ms.matched_core_over_legacy_pi_core_frozen_weighted.median()) - 0.8722296464027667) < 1e-12)

    # 4. Exact/shared branch, intersection masks, coordinate overlap, mask reconciliation
    add("exact_assay_ok", int(esum["exact_assay_ok"]), "185", 0, int(esum["exact_assay_ok"]) == 185)
    add("exact_source_unavailable", int(esum["exact_source_or_mask_unavailable"]), "2", 0, int(esum["exact_source_or_mask_unavailable"]) == 2)
    add("shared_records_directions", int(esum["directions_with_shared_records"]), "185", 0, int(esum["directions_with_shared_records"]) == 185)
    add("shared_records_total", int(esum["total_shared_records"]), "2665888", 0, int(esum["total_shared_records"]) == 2665888)
    add("exact_records_total", int(shared_rec.exact_records.sum()), "5889591", 0, int(shared_rec.exact_records.sum()) == 5889591)
    add("sweepga_records_total", int(shared_rec.sweepga_records.sum()), "6793190", 0, int(shared_rec.sweepga_records.sum()) == 6793190)
    add("aeg_exact_records", int(esum["aegotheles_forward_exact_records"]), "18843", 0, int(esum["aegotheles_forward_exact_records"]) == 18843)
    add("aeg_shared_records", int(esum["aegotheles_forward_shared_records"]), "11680", 0, int(esum["aegotheles_forward_shared_records"]) == 11680)
    for name, val, exp in [
        ("shared_total_callable", int(esum["shared_total_callable"]), 248112146503),
        ("shared_total_repeat", int(esum["shared_total_repeat_excluded"]), 6783527273),
        ("shared_total_mismatches", int(esum["shared_total_mismatches"]), 767417056),
        ("shared_repeat_dirs", int(esum["shared_directions_with_repeat_exclusion"]), 185),
        ("aeg_shared_repeat", int(esum["aegotheles_forward_shared_repeat_excluded"]), 9169504),
        ("aeg_shared_callable", int(esum["aegotheles_forward_shared_callable"]), 732531693),
        ("aeg_shared_mismatches", int(esum["aegotheles_forward_shared_mismatches"]), 4333330)]:
        add("exact_" + name, val, str(exp), val - exp, val == exp)
    # intersection masks and shared core <= exact core all directions
    add("intersect_core_windows_present", int(exact_dir.intersect_core_windows_path.notna().sum()), "185", 0,
        int(exact_dir.intersect_core_windows_path.notna().sum()) == 185)
    mcore = exact_dir[["direction", "core_callable"]].merge(
        shared_dir[["direction", "core_callable"]], on="direction", suffixes=("_exact", "_shared"))
    add("shared_core_exceeds_exact_core_dirs", int((mcore.core_callable_shared > mcore.core_callable_exact).sum()), "0", 0,
        int((mcore.core_callable_shared > mcore.core_callable_exact).sum()) == 0)
    aeg_sh = shared_sp[shared_sp.species_key == "aegotheles_albertisi"].iloc[0]
    add("aeg_shared_core_pi", float(aeg_sh.shared_core_pi), "0.00555047149742",
        abs(float(aeg_sh.shared_core_pi) - 0.00555047149742),
        abs(float(aeg_sh.shared_core_pi) - 0.00555047149742) < 1e-12)
    add("aeg_shared_core_callable", int(aeg_sh.shared_core_callable), "1409462422",
        int(aeg_sh.shared_core_callable) - 1409462422, int(aeg_sh.shared_core_callable) == 1409462422)
    cans = shared_sp[shared_sp.species_key == "canis_lupus_baileyi"].iloc[0]
    add("canis_shared_core_pi", float(cans.shared_core_pi), "0.000922671105888",
        abs(float(cans.shared_core_pi) - 0.000922671105888),
        abs(float(cans.shared_core_pi) - 0.000922671105888) < 1e-12)
    tsh = shared_sp[shared_sp.species_key == "tursiops_truncatus"].iloc[0]
    add("turs_shared_core_unavailable", bool(np.isnan(tsh.shared_core_pi) and int(tsh.shared_core_callable) == 0), True, 0,
        bool(np.isnan(tsh.shared_core_pi) and int(tsh.shared_core_callable) == 0))
    add("turs_exact_core_unavailable", bool(np.isnan(exact_sp.loc[exact_sp.species_key == "tursiops_truncatus", "exact_core_pi"].iloc[0])), True, 0,
        bool(np.isnan(exact_sp.loc[exact_sp.species_key == "tursiops_truncatus", "exact_core_pi"].iloc[0])))
    # coordinate-only overlap
    for name, val, exp in [
        ("coord_assessed_ok", int(csum["directions_assessed_ok"]), 185),
        ("coord_unavailable", int(csum["exact_source_or_mask_unavailable"]), 2),
        ("coord_dirs_with_columns", int(csum["directions_with_coordinate_only_columns"]), 56),
        ("coord_total_raw", int(csum["total_coordinate_only_raw"]), 23876),
        ("coord_total_callable", int(csum["total_coordinate_only_callable"]), 23876),
        ("coord_total_core_callable", int(csum["total_coordinate_only_core_callable"]), 3450),
        ("coord_total_mismatches", int(csum["total_coordinate_only_mismatches"]), 625),
        ("coord_total_core_mismatches", int(csum["total_coordinate_only_core_mismatches"]), 100),
        ("coord_species_core_n", int(csum["species_with_coordinate_only_core"]), 11),
        ("coord_exact_core_total", int(csum["total_exact_core_callable"]), 211262292748),
        ("coord_shared_core_total", int(csum["total_shared_core_callable"]), 191731026161),
        ("coord_recovered_core_total", int(csum["total_coordinate_only_core_callable_including_shared"]), 191731029611),
        ("coord_residual_core_all187", int(csum["total_residual_exact_core_callable"]), 19531263137),
        ("coord_shared_exceeds_exact", int(csum["shared_core_exceeds_exact_core_directions"]), 0),
        ("coord_rows_with_core", int((coord_dir.core_callable > 0).sum()), 15),
        ("coord_species_with_callable", int(csum["species_with_coordinate_only_callable"]), 35),
        ("coord_species_without_callable", int(csum["species_without_coordinate_only_callable"]), 54)]:
        add("coord_" + name, val, str(exp), val - exp, val == exp)
    add("coord_summary_note_reconciled", ("matched-outside-joint" in csum.get("note", "") and "7,607,199,763" in csum.get("note", "")), True, 0,
        ("matched-outside-joint" in csum.get("note", "") and "7,607,199,763" in csum.get("note", "")))
    ae = csum["aegotheles_forward"]
    for name, val, exp in [("raw", int(ae["coordinate_only_raw"]), 314), ("callable", int(ae["coordinate_only_callable"]), 314),
                           ("core_callable", int(ae["coordinate_only_core_callable"]), 112),
                           ("mismatches", int(ae["coordinate_only_mismatches"]), 4),
                           ("core_mismatches", int(ae["coordinate_only_core_mismatches"]), 3),
                           ("shared_core_callable", int(ae["shared_core_callable"]), 704686657),
                           ("exact_core_callable", int(ae["exact_core_callable"]), 726248951),
                           ("remaining_exact_core", int(ae["residual_exact_core_callable"]), 21562182)]:
        add("coord_aeg_" + name, val, str(exp), val - exp, val == exp)
    add("coord_recovered_fraction", float(csum["exact_core_recovered_fraction"]), "0.907549696243",
        abs(float(csum["exact_core_recovered_fraction"]) - 0.9075496962427768),
        abs(float(csum["exact_core_recovered_fraction"]) - 0.9075496962427768) < 1e-12)
    add("coord_species_residual_core_sum", int(coord_sp.residual_exact_core_callable.sum()), "18507470274",
        int(coord_sp.residual_exact_core_callable.sum()) - 18507470274,
        int(coord_sp.residual_exact_core_callable.sum()) == 18507470274)
    # exact source mask reconciliation
    add("exactmask_dirs", int(emsum["n_directions_assessed"]), "185", 0, int(emsum["n_directions_assessed"]) == 185)
    add("exactmask_columns", int(emsum["total_masked_columns"]), "28909", 0, int(emsum["total_masked_columns"]) == 28909)
    add("exactmask_runs", int(emsum["total_masked_runs"]), "1028", 0, int(emsum["total_masked_runs"]) == 1028)
    add("exactmask_dirs_with_columns", int(emsum["directions_with_masked_columns"]), "147", 0, int(emsum["directions_with_masked_columns"]) == 147)
    add("exactmask_umasked_diff_dirs", int(emsum["directions_with_unmasked_mismatch_count_difference"]), "147", 0,
        int(emsum["directions_with_unmasked_mismatch_count_difference"]) == 147)
    for key in ["source_matches_reproduced_n", "source_masked_columns_reproduced_n", "source_masked_runs_reproduced_n",
                "source_mismatches_reproduced_n", "source_target_cols_reproduced_n", "source_pi_reproduced_n"]:
        add("exactmask_" + key, int(emsum[key]), "185", int(emsum[key]) - 185, int(emsum[key]) == 185)
    add("exactmask_max_pi_error", float(emsum["max_abs_source_pi_reconstruction_error"]), "0", 0,
        float(emsum["max_abs_source_pi_reconstruction_error"]) == 0.0)
    add("exactmask_aeg_cols", int(emsum["aegotheles_forward"]["source_masked_columns"]), "776", 0,
        int(emsum["aegotheles_forward"]["source_masked_columns"]) == 776)
    add("exactmask_aeg_runs", int(emsum["aegotheles_forward"]["source_masked_runs"]), "28", 0,
        int(emsum["aegotheles_forward"]["source_masked_runs"]) == 28)
    add("exactmask_all_recovered", bool((emask.reconciliation_status == "recovered_source_mask_x20_and_target_cols_rule").all()), True, 0,
        bool((emask.reconciliation_status == "recovered_source_mask_x20_and_target_cols_rule").all()))

    # 5. Bounds and site-set uncertainty
    add("bounds_synthetic_ok", bool(bsyn.ok.all()), True, 0, bool(bsyn.ok.all()))
    add("bounds_synthetic_identifiability_matches",
        bool((bsyn.informative.astype(bool) == bsyn.expected_informative.astype(bool)).all()), True, 0,
        bool((bsyn.informative.astype(bool) == bsyn.expected_informative.astype(bool)).all()))
    add("bounds_singleton_zero_informative",
        bool(bsyn.loc[bsyn.test_id == 2, "informative"].iloc[0]), True, 0,
        bool(bsyn.loc[bsyn.test_id == 2, "informative"].iloc[0]))
    add("bounds_singleton_one_informative",
        bool(bsyn.loc[bsyn.test_id == 3, "informative"].iloc[0]), True, 0,
        bool(bsyn.loc[bsyn.test_id == 3, "informative"].iloc[0]))
    add("bounds_direct_inside", bool(bdf.direct_inside_bound.all()), True, 0, bool(bdf.direct_inside_bound.all()))
    add("bounds_core_inside", bool(bdf.core_direct_inside_bound.all()), True, 0, bool(bdf.core_direct_inside_bound.all()))
    add("bounds_informative_fraction", float(bsum["informative_fraction"]), "88/89",
        abs(float(bsum["informative_fraction"]) - 88 / 89), abs(float(bsum["informative_fraction"]) - 88 / 89) < 1e-12)
    add("bounds_nonident", ",".join(bsum["nonidentifiable_overlap_species"]), "megaderma_spasma", 0,
        bsum["nonidentifiable_overlap_species"] == ["megaderma_spasma"])
    for name, val, exp in [
        ("conservative_upper", float(bsum["empirical_conservative_upper"]), 0.8433734939759037),
        ("representative_lo", float(bsum["representative_site_set_envelope"][0]), 0.3857109430713801),
        ("representative_hi", float(bsum["representative_site_set_envelope"][1]), 0.4580266472999267),
        ("all_recovered_lo", float(bsum["matched_empirical_envelope_union"][0]), 0.304),
        ("all_recovered_hi", float(bsum["matched_empirical_envelope_union"][1]), 0.8433734939759037),
        ("exact_dir_target_max", float(bsum["exact_direction_target_envelope"][1]), 0.4580266472999267),
        ("exact_dir_combined_max", float(bsum["exact_direction_combined_envelope"][1]), 0.45801755444445597),
        ("opistho_target", float(bsum["opisthocomus_forward_exact_target_gc"]), 0.4580266472999267),
        ("opistho_combined", float(bsum["opisthocomus_forward_exact_combined_gc"]), 0.45801755444445597)]:
        add("bounds_" + name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-12)
    add("bounds_site_sets_n", int(len(bsum["site_set_envelopes"])), "36", len(bsum["site_set_envelopes"]) - 36,
        len(bsum["site_set_envelopes"]) == 36)
    add("bounds_core_informative_fraction", float(bsum["core_informative_fraction"]), "86/89",
        abs(float(bsum["core_informative_fraction"]) - 86 / 89), abs(float(bsum["core_informative_fraction"]) - 86 / 89) < 1e-12)
    add("bounds_aeg_count_interval", bool(bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]), True, 0,
        bool(bsum["aegotheles_gc_count_447140136_inside_rounded_interval"]))
    add("bounds_focal_nonident", int(bsum["focal_site_nonidentifiable_count"]), "89", 0,
        int(bsum["focal_site_nonidentifiable_count"]) == 89)
    add("bounds_summary_unavailable", int(bsum["unavailable_comparisons"]), "90", 0,
        int(bsum["unavailable_comparisons"]) == 90)

    # 6. Discrepancy summary and regressions
    for name, key, exp in [
        ("matched_original_below", "matched_core_below_legacy_benchmark_n", 85),
        ("original_below_exact", "legacy_benchmark_below_exact_pair_n", 87),
        ("matched_frozen_below", "matched_core_below_frozen_weighted_benchmark_n", 89),
        ("frozen_below_exact", "frozen_weighted_benchmark_below_exact_pair_n", 87),
        ("matched_allweighted_below", "matched_core_below_all187_weighted_benchmark_n", 87),
        ("allweighted_below_exact", "all187_weighted_benchmark_below_exact_pair_n", 87),
        ("fig_matched_original_below", "figure_data_matched_core_below_legacy_benchmark_n", 79),
        ("fig_original_below_exact", "figure_data_legacy_benchmark_below_exact_pair_n", 80),
        ("fig_matched_frozen_below", "figure_data_matched_core_below_frozen_weighted_n", 82),
        ("fig_frozen_below_exact", "figure_data_frozen_weighted_below_exact_pair_n", 80),
        ("weighting_changed_frozen", "benchmark_weighting_changed_frozen_n", 88),
        ("weighting_changed_all187", "benchmark_weighting_changed_all187_n", 88),
        ("matched_outside_exact", "matched_core_outside_exact_pair_range_n", 89),
        ("fig_matched_outside_exact", "figure_data_matched_core_outside_exact_pair_range_n", 82),
        ("exact_core_outside_exact", "exact_core_outside_exact_pair_range_n", 87),
        ("coord_recovered_species", "coordinate_only_recovered_species_n", 11),
        ("shared_core_exceeds_exact_dirs", "shared_core_exceeds_exact_core_directions", 0),
        ("remaining_unmatched_species_sum", "residual_exact_core_callable_total", 18507470274)]:
        add("discrepancy_" + name, int(dsum[key]), str(exp), int(dsum[key]) - exp, int(dsum[key]) == exp)
    for name, key, exp in [
        ("coordinate_only_callable_species", "coordinate_only_callable_species_n", 35),
        ("shared_records_only_species", "shared_records_only_species_n", 54),
        ("ledger_shared_core_total", "ledger_shared_core_callable_total", 185290112302),
        ("ledger_coord_core_total", "ledger_coord_only_core_callable_total", 3450),
        ("ledger_residual_total", "residual_exact_core_callable_total", 18507470274),
        ("ledger_matched_outside_total", "matched_outside_joint_callable_total", 10973037813),
        ("ledger_unmatched_total", "unmatched_residual_callable_total", 7534432461)]:
        add("discrepancy_" + name, int(dsum[key]), str(exp), int(dsum[key]) - exp, int(dsum[key]) == exp)
    for name, key, exp in [
        ("all187_callable_fraction", "matched_core_callable_fraction_of_legacy", 0.9747040915510914),
        ("all187_mm_reduction", "matched_core_mm_below_legacy_fraction", 0.15354129268544303),
        ("frozen_callable_fraction", "frozen_matched_core_callable_fraction_of_legacy", 0.9737142525342922),
        ("frozen_mm_reduction", "frozen_matched_core_mm_below_legacy_fraction", 0.15289841840707885),
        ("matched_over_original_median", "matched_core_over_legacy_median", 0.8842969282463846),
        ("matched_over_frozen_median", "matched_core_over_frozen_weighted_median", 0.8722296464027667),
        ("legacy_over_exact_median", "legacy_over_exact_median", 0.3992037369531553),
        ("frozen_over_exact_median", "frozen_weighted_over_exact_median", 0.41245271878847906),
        ("matched_over_exact_median", "matched_core_over_exact_median", 0.33902509811249487),
        ("exact_core_over_exact_median", "exact_core_over_exact_median", 0.4576134899312579),
        ("exact_all_over_exact_median", "exact_all_over_exact_median", 1.0016104701405926),
        ("shared_core_median", "shared_core_pi_median", 0.00189477053805),
        ("shared_all_median", "shared_all_pi_median", 0.00316897067758)]:
        add("discrepancy_" + name, float(dsum[key]), str(exp), abs(float(dsum[key]) - exp), abs(float(dsum[key]) - exp) < 1e-12)
    # independently recompute all-187 and frozen ratios from direction table
    for name, val, exp in [
        ("all187_callable", md.core_callable.sum() / md.legacy_core_aligned.sum(), 0.9747040915510914),
        ("all187_mm", 1 - md.core_mismatches.sum() / md.legacy_core_mm.sum(), 0.15354129268544303),
        ("frozen_callable", fmd.core_callable.sum() / fmd.legacy_core_aligned.sum(), 0.9737142525342922),
        ("frozen_mm", 1 - fmd.core_mismatches.sum() / fmd.legacy_core_mm.sum(), 0.15289841840707885)]:
        add("discrepancy_independent_" + name, float(val), str(exp), abs(float(val) - exp), abs(float(val) - exp) < 1e-12)
    add("discrepancy_denom_all", (dsum["legacy_aligned_core_total"], dsum["matched_core_callable_total"], dsum["legacy_core_mm_total"], dsum["matched_core_mm_total"]),
        (290918036364, 283559000350, 784842767, 664336994), 0,
        (dsum["legacy_aligned_core_total"], dsum["matched_core_callable_total"], dsum["legacy_core_mm_total"], dsum["matched_core_mm_total"]) ==
        (290918036364, 283559000350, 784842767, 664336994))
    add("discrepancy_denom_frozen", (dsum["frozen_legacy_aligned_core_total"], dsum["frozen_matched_core_callable_total"], dsum["frozen_legacy_core_mm_total"], dsum["frozen_matched_core_mm_total"]),
        (275853322355, 268602311586, 778129115, 659154404), 0,
        (dsum["frozen_legacy_aligned_core_total"], dsum["frozen_matched_core_callable_total"], dsum["frozen_legacy_core_mm_total"], dsum["frozen_matched_core_mm_total"]) ==
        (275853322355, 268602311586, 778129115, 659154404))
    add("discrepancy_raw_gap_error", float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]), "0", 0,
        float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]) == 0.0)
    add("discrepancy_orig_ratio_range", [float(dsum["matched_core_over_legacy_range"][0]), float(dsum["matched_core_over_legacy_range"][1])],
        [0.0009023898381989997, 1.7714375524864048], 0,
        abs(dsum["matched_core_over_legacy_range"][0] - 0.0009023898381989997) < 1e-12 and
        abs(dsum["matched_core_over_legacy_range"][1] - 1.7714375524864048) < 1e-12)
    add("discrepancy_frozen_ratio_range", [float(dsum["matched_core_over_frozen_weighted_range"][0]), float(dsum["matched_core_over_frozen_weighted_range"][1])],
        [0.04849945498448399, 0.9740839498089557], 0,
        abs(dsum["matched_core_over_frozen_weighted_range"][0] - 0.04849945498448399) < 1e-12 and
        abs(dsum["matched_core_over_frozen_weighted_range"][1] - 0.9740839498089557) < 1e-12)
    # unavailable classification
    add("unavailable_rows_n", int(len(unav)), "191", 0, int(len(unav)) == 191)
    add("unavailable_nonident_n", int(dsum["unavailable_or_nonidentifiable_n"]), "102", 0, int(dsum["unavailable_or_nonidentifiable_n"]) == 102)
    add("recoverable_n", int(dsum["recoverable_shared_comparison_n"]), "89", 0, int(dsum["recoverable_shared_comparison_n"]) == 89)
    add("no_blanket_irreconcilable", int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()), "0", 0,
        int((unav.status == "irreconcilable_coordinate_sets_without_shared_mask").sum()) == 0)
    ub = dsum["unavailable_status_breakdown"]
    for typ, exp in [("focal_site_composition", 89), ("cross_branch_diversity", 89),
                     ("exact_branch_core_direction", 8), ("exact_branch_direction", 2),
                     ("exact_branch_core_diversity", 2), ("frozen_pair_direction", 1)]:
        add("unavailable_" + typ, int(ub.get(typ, 0)), str(exp), int(ub.get(typ, 0)) - exp, int(ub.get(typ, 0)) == exp)

    # 7. Ordinary-background model and corrected pointwise relaxation
    add("model_cases_n", int(len(cases)), "608", 0, int(len(cases)) == 608)
    add("missing_switching_scenarios_n", int(len(miss)), "22", 0, int(len(miss)) == 22)
    for name, key, exp in [
        ("sym_feasible", "sym_feasible_n", 343), ("asym_feasible", "asym_feasible_n", 343),
        ("sym_pointwise", "sym_pointwise_feasible_n", 343), ("asym_pointwise", "asym_pointwise_feasible_n", 343),
        ("sym_empcensus", "sym_feasible_empcensus_n", 433), ("asym_empcensus", "asym_feasible_empcensus_n", 433),
        ("witness", "witness_n", 0), ("pointwise_only_possible", "n_cases_pointwise_only_possible", 0),
        ("sym_pointwise_only", "n_cases_sym_pointwise_only_feasible", 0),
        ("asym_pointwise_only", "n_cases_asym_pointwise_only_feasible", 0),
        ("T_optimistic", "T_optimistic_possible_pbg_grid_n", 534)]:
        add("model_" + name, int(msum[key]), str(exp), int(msum[key]) - exp, int(msum[key]) == exp)
    for name, key, exp in [
        ("sym_gc_min_range", "sym_gc_min_range", [0.992012170290236, 0.9991179333028891]),
        ("asym_gc_min_range", "asym_gc_min_range", [0.9853552148008142, 0.9990928778940917]),
        ("sym_gc_min_empcensus_range", "sym_gc_min_empcensus_range", [0.9915515962506221, 0.9991173943017084]),
        ("asym_gc_min_empcensus_range", "asym_gc_min_empcensus_range", [0.9840995559337952, 0.9990923388996665])]:
        val = msum[key]; ok = abs(val[0] - exp[0]) < 1e-12 and abs(val[1] - exp[1]) < 1e-12
        add("model_" + name, val, exp, 0.0, ok)
    add("model_empirical_envelope", [float(x) for x in msum["empirical_matched_gc_envelope"]], [0.304, 0.8433734939759037], 0,
        abs(msum["empirical_matched_gc_envelope"][0] - 0.304) < 1e-12 and
        abs(msum["empirical_matched_gc_envelope"][1] - 0.8433734939759037) < 1e-12)
    add("model_conservative_upper", float(msum["empirical_matched_gc_conservative_upper"]), "0.8433734939759037",
        abs(msum["empirical_matched_gc_conservative_upper"] - 0.8433734939759037),
        abs(msum["empirical_matched_gc_conservative_upper"] - 0.8433734939759037) < 1e-12)
    add("model_gap_above_empirical", float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]), "0.141981720825",
        abs((msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]) - 0.14198172082491056),
        abs((msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]) - 0.14198172082491056) < 1e-12)
    add("model_asym_pbg_zero", msum["asym_pbg_values"], [0.0], 0, msum["asym_pbg_values"] == [0.0])
    add("model_brent", "Brent" in msum["asym_pbg_method"], True, 0, "Brent" in msum["asym_pbg_method"])
    add("model_cert_status", str(msum["certification_status_counts"]),
        "{'certified_feasible_conservative_envelopes': 343, 'not_certified_feasible_conservative_envelopes': 265}", 0,
        msum["certification_status_counts"] == {"certified_feasible_conservative_envelopes": 343,
                                                  "not_certified_feasible_conservative_envelopes": 265})
    add("model_not_certified_split", str(msum["not_certified_feasible_by_stage2_status"]), "{'excluded': 168, 'unresolved': 97}", 0,
        msum["not_certified_feasible_by_stage2_status"] == {"excluded": 168, "unresolved": 97})
    add("model_certified_supported", str(msum["certified_feasible_by_stage2_status"]), "{'supported': 343}", 0,
        msum["certified_feasible_by_stage2_status"] == {"supported": 343})
    add("model_overlap_total", int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] + msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]), "0", 0,
        int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] + msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]) == 0)
    add("model_endpoint_nc", int(msum["empirical_census_endpoint_nc"]), "1618744682", 0,
        int(msum["empirical_census_endpoint_nc"]) == 1618744682)
    add("model_endpoint_in_grid", bool(msum["empirical_census_endpoint_in_grid"]), True, 0, bool(msum["empirical_census_endpoint_in_grid"]))
    add("model_xd_points", int(msum["XD_points"]), "4002", 0, int(msum["XD_points"]) == 4002)
    c60 = cases[(cases.combo_idx == 60) & (cases.scenario == "permanent_g0.014")].iloc[0]
    add("model_combo60_empcensus_threshold", float(c60.asym_gc_min_empcensus), "0.988627583271",
        abs(float(c60.asym_gc_min_empcensus) - 0.988627583271),
        abs(float(c60.asym_gc_min_empcensus) - 0.988627583271) < 1e-9)
    c9 = cases[(cases.combo_idx == 9) & (cases.scenario == "permanent_g0.178")].iloc[0]
    add("model_combo9_asym", float(c9.asym_gc_min), "0.9853552148008142",
        abs(float(c9.asym_gc_min) - 0.9853552148008142), abs(float(c9.asym_gc_min) - 0.9853552148008142) < 1e-12)
    pw_diff = float(max((cases.sym_pointwise_gc_min - cases.sym_gc_min).abs().max(),
                        (cases.asym_pointwise_gc_min - cases.asym_gc_min).abs().max()))
    add("model_pointwise_joint_diff", pw_diff, "4.99473110001e-05",
        abs(pw_diff - 4.9947311000053674e-05), abs(pw_diff - 4.9947311000053674e-05) < 1e-15)
    add("model_grid_rows", len(grid), "14063", len(grid) - 14063, len(grid) == 14063)
    add("model_grid_joint_implies_pointwise", int((grid.joint_feasible.astype(bool) & ~grid.pointwise_feasible.astype(bool)).sum()), "0", 0,
        int((grid.joint_feasible.astype(bool) & ~grid.pointwise_feasible.astype(bool)).sum()) == 0)
    add("model_grid_joint_n", int(grid.joint_feasible.astype(bool).sum()), "14063", 0, int(grid.joint_feasible.astype(bool).sum()) == 14063)
    for pref in ["sym", "asym"]:
        sub = cases[cases[pref + "_feasible"].astype(bool)]
        fc = np.where(sub.p_c_mean_max > (0.5 if pref == "sym" else 0.0), sub[pref + "_f_lo"], sub[pref + "_f_hi"])
        calc = fc * sub.p_c_mean_max + (1 - fc) * (0.5 if pref == "sym" else 0.0)
        err = float(np.max(np.abs(calc - sub[pref + "_gc_min"])))
        add("model_%s_gc_formula_error" % pref, err, "<1e-12", err, err < 1e-12)
    add("model_coupling_scale0_diff", float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])), "<3e-5",
        float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])),
        float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])) < 3e-5)
    add("model_empcensus_diff", float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])), "<0.003",
        float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])),
        float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])) < 0.003)
    fail = s2c[s2c.primary_status != "supported"]
    counts = fail.groupby(["kind", "scenario"]).size().to_dict()
    exp_counts = {("permanent", "permanent_g0.014"): 63, ("permanent", "permanent_g0.05"): 10,
                  ("permanent", "permanent_g0.178"): 1, ("switching", "sw_g0.05_full"): 80,
                  ("switching", "sw_g0.05_half"): 10, ("switching", "sw_g0.178_full"): 89,
                  ("switching", "sw_g0.178_half"): 12}
    add("model_failure_counts", str(counts), str(exp_counts), 0, counts == exp_counts and sum(counts.values()) == 265)
    # Independent direct feasible replay (baseline supported case, p_bg=.5)
    st2 = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid2 = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_grid.tsv"), sep="\t")[["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    gd = grid2.iloc[49]; gm = sm.GeneralModel(float(gd.mu), float(gd.U), float(gd.delta))
    d0 = st2[(st2.combo_idx == 49) & (st2.scenario == "permanent_g0.014")].sort_values("log10Nc")
    xd = np.unique(np.concatenate([np.linspace(8, 13, 4001), [math.log10(1618744682.0)]]))
    x0 = d0.log10Nc.to_numpy(float); lx0 = x0 * np.log(10); logNd = xd * np.log(10)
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
    add("model_direct_Tmax", float(Tagg_hi.max()), "<=0.01643", float(Tagg_hi.max()) - 0.01643, float(Tagg_hi.max()) <= 0.01643 + 1e-12)
    add("model_direct_beta_abs", float(np.max(np.abs(rd))), "<=0.1", float(np.max(np.abs(rd))) - 0.1, float(np.max(np.abs(rd))) <= 0.1 + 1e-9)

    # 8. Scaled-neutral suppression under all-recovered envelope
    ps = ssum["primary_matched_empirical"]; ws = ssum["whole_genome_sensitivity"]; scmp = ssum["stage2_comparison"]
    add("scaled_cases_n", int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])), "608", 0,
        int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])) == 608)
    for key, exp, nm in [("positive_feasible_n", 513, "positive"), ("s001_n", 492, "s001"), ("s1_n", 0, "s1"),
                         ("infeasible_n", 95, "infeasible"), ("scale0_positive_n", 513, "scale0_positive")]:
        add("scaled_" + nm, int(ps[key]), str(exp), int(ps[key]) - exp, int(ps[key]) == exp)
    for name, val, exp in [
        ("smax_min", float(ps["s_max_range"][0]), 0.00020359784319733874),
        ("smax_max", float(ps["s_max_range"][1]), 0.06901798609379252),
        ("smax_median", float(ps["s_max_median"]), 0.032835751461929776),
        ("supp_min", float(ps["suppression_range"][0]), 14.488976810204841),
        ("supp_max", float(ps["suppression_range"][1]), 4911.643386274689),
        ("supp_median", float(ps["suppression_median"]), 30.4546098529042),
        ("scale0_diff", float(ps["max_scale0_diff"]), 0.0001297744999042554),
        ("stage2_max_delta", float(scmp["max_abs_delta"]), 0.05839620696329252),
        ("stage2_max_delta_median", float(scmp["median_abs_delta"]), 0.022317142195894254)]:
        add("scaled_" + name, val, str(exp), abs(val - exp), abs(val - exp) < 1e-9)
    add("scaled_stage2_changed_n", int(scmp["n_positive_changed"]), "7", 0, int(scmp["n_positive_changed"]) == 7)
    add("scaled_whole_s001", int(ws["s001_n"]), "154", 0, int(ws["s001_n"]) == 154)
    add("scaled_whole_positive", int(ws["positive_feasible_n"]), "506", 0, int(ws["positive_feasible_n"]) == 506)
    add("scaled_envelope_hi", float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]), "0.8433734939759037",
        abs(float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]) - 0.8433734939759037),
        abs(float(scaled[scaled.gc_bound_label == "matched_empirical_union"].gc_bound_hi.iloc[0]) - 0.8433734939759037) < 1e-12)

    # 9. Fourth-audit residual composition, ledger, grid-export and representative-suppression checks
    ra = rsum["all187"]; rf = rsum["frozen_species_direction_sums"]
    add("residual_all187_callable", int(ra["residual"]["callable"]), "19531263137", int(ra["residual"]["callable"]) - 19531263137, int(ra["residual"]["callable"]) == 19531263137)
    add("residual_all187_gc", float(ra["residual"]["gc_frac"]), "0.444633132050", abs(ra["residual"]["gc_frac"] - 0.44463313205015265), abs(ra["residual"]["gc_frac"] - 0.44463313205015265) < 1e-12)
    add("residual_all187_pi", float(ra["residual"]["pi"]), "0.011695037715", abs(ra["residual"]["pi"] - 0.011695037714549225), abs(ra["residual"]["pi"] - 0.011695037714549225) < 1e-12)
    for nm, key, exp in [("callable", "callable", 11924063374), ("gc", "gc_frac", 0.43837077630748256), ("pi", "pi", 0.002670479349299037)]:
        v = ra["matched_outside_joint"][key]
        add("residual_matched_outside_" + nm, v, str(exp), abs(v - exp), abs(v - exp) < 1e-12)
    add("residual_matched_outside_dirs", int(ra["directions_with_matched_outside"]), "177", int(ra["directions_with_matched_outside"]) - 177, int(ra["directions_with_matched_outside"]) == 177)
    add("residual_matched_outside_exceeds_audit_lower_bound", int(ra["matched_outside_joint"]["callable"]) >= 4929204967, True, 0, int(ra["matched_outside_joint"]["callable"]) >= 4929204967)
    add("residual_matched_outside_dirs_exceed_66", int(ra["directions_with_matched_outside"]) >= 66, True, 0,
        int(ra["directions_with_matched_outside"]) >= 66)
    add("residual_frozen_callable", int(rf["residual"]["callable"]), "18507470274", int(rf["residual"]["callable"]) - 18507470274, int(rf["residual"]["callable"]) == 18507470274)
    add("residual_frozen_gc", float(rf["residual"]["gc_frac"]), "0.445004282113", abs(rf["residual"]["gc_frac"] - 0.4450042821125106), abs(rf["residual"]["gc_frac"] - 0.4450042821125106) < 1e-12)
    add("residual_frozen_pi", float(rf["residual"]["pi"]), "0.012230653604", abs(rf["residual"]["pi"] - 0.012230653603588222), abs(rf["residual"]["pi"] - 0.012230653603588222) < 1e-12)
    add("residual_unmatched_all187_callable", int(ra["unmatched_residual"]["callable"]), "7607199763",
        int(ra["unmatched_residual"]["callable"]) - 7607199763, int(ra["unmatched_residual"]["callable"]) == 7607199763)
    add("residual_unmatched_all187_gc", float(ra["unmatched_residual"]["gc_frac"]), "0.454449191714",
        abs(ra["unmatched_residual"]["gc_frac"] - 0.45444919171369996), abs(ra["unmatched_residual"]["gc_frac"] - 0.45444919171369996) < 1e-12)
    add("residual_unmatched_all187_pi", float(ra["unmatched_residual"]["pi"]), "0.025840769288",
        abs(ra["unmatched_residual"]["pi"] - 0.025840769287551572), abs(ra["unmatched_residual"]["pi"] - 0.025840769287551572) < 1e-12)
    rb = bsum["residual_cross_branch_analysis"]["all187"]
    add("residual_bounds_combined_lo", float(rb["unmatched_residual_combined_gc_bound"][0]), "0.130176194507",
        abs(rb["unmatched_residual_combined_gc_bound"][0] - 0.13017619450675127),
        abs(rb["unmatched_residual_combined_gc_bound"][0] - 0.13017619450675127) < 1e-12)
    add("residual_bounds_combined_hi", float(rb["unmatched_residual_combined_gc_bound"][1]), "0.818749101449",
        abs(rb["unmatched_residual_combined_gc_bound"][1] - 0.8187491014490926),
        abs(rb["unmatched_residual_combined_gc_bound"][1] - 0.8187491014490926) < 1e-12)
    add("residual_bounds_informative_dirs", int(rb["directions_with_informative_unmatched_target_bound"]), "79",
        int(rb["directions_with_informative_unmatched_target_bound"]) - 79, int(rb["directions_with_informative_unmatched_target_bound"]) == 79)
    add("residual_direct_inside_combined_bounds",
        bool(rb["unmatched_residual_combined_gc_bound"][0] - 1e-12 <= ra["unmatched_residual"]["gc_frac"] <= rb["unmatched_residual_combined_gc_bound"][1] + 1e-12), True, 0,
        bool(rb["unmatched_residual_combined_gc_bound"][0] - 1e-12 <= ra["unmatched_residual"]["gc_frac"] <= rb["unmatched_residual_combined_gc_bound"][1] + 1e-12))
    add("residual_direct_inside_per_direction_bounds",
        bool(rdir.loc[rdir.unmatched_residual_callable > 0, "unmatched_residual_direct_inside_target_bound"].all()), True, 0,
        bool(rdir.loc[rdir.unmatched_residual_callable > 0, "unmatched_residual_direct_inside_target_bound"].all()))
    # comparison ledger corrected in unavailable table
    for nm, col, exp in [("shared_core", "shared_core_callable", 185290112302),
                         ("coord_callable", "coord_only_callable", 23876),
                         ("coord_core", "coord_only_core_callable", 3450),
                         ("residual", "residual_exact_core_callable", 18507470274),
                         ("matched_outside", "matched_outside_joint_callable", 10973037813),
                         ("unmatched_residual", "unmatched_residual_callable", 7534432461)]:
        add("ledger_" + nm + "_sum", int(unav[col].sum()), str(exp), int(unav[col].sum()) - exp, int(unav[col].sum()) == exp)
    add("ledger_status_both_n", int((unav.status == "recoverable_shared_and_coordinate_overlap").sum()), "35",
        int((unav.status == "recoverable_shared_and_coordinate_overlap").sum()) - 35,
        int((unav.status == "recoverable_shared_and_coordinate_overlap").sum()) == 35)
    add("ledger_status_shared_only_n", int((unav.status == "partially_recoverable_shared_coordinates").sum()), "54",
        int((unav.status == "partially_recoverable_shared_coordinates").sum()) - 54,
        int((unav.status == "partially_recoverable_shared_coordinates").sum()) == 54)
    add("ledger_species_nonzero_shared", int((unav.shared_core_callable > 0).sum()), "87",
        int((unav.shared_core_callable > 0).sum()) - 87, int((unav.shared_core_callable > 0).sum()) == 87)
    # background-grid export distinguishes both GC quantities
    add("model_grid_required_column_present", "gc_required_upper_envelope" in grid.columns, True, 0,
        "gc_required_upper_envelope" in grid.columns and "gc_min_over_census" in grid.columns)
    g0 = grid[grid.p_bg == 0].merge(cases, on=["combo_idx", "scenario"], suffixes=("_grid", "_case"))
    add("model_grid_pbg0_rows", len(g0), "343", len(g0) - 343, len(g0) == 343)
    add("model_grid_pbg0_required_matches_case", float((g0.gc_required_upper_envelope - g0.asym_gc_min).abs().max()), "0",
        float((g0.gc_required_upper_envelope - g0.asym_gc_min).abs().max()),
        float((g0.gc_required_upper_envelope - g0.asym_gc_min).abs().max()) < 1e-12)
    add("model_grid_pbg0_census_min_is_lower", float(g0.gc_min_over_census.min()), "0.985246412624",
        abs(float(g0.gc_min_over_census.min()) - 0.985246412624),
        abs(float(g0.gc_min_over_census.min()) - 0.985246412624) < 1e-9 and
        float(g0.gc_min_over_census.min()) < float(g0.gc_required_upper_envelope.min()) - 1e-4)
    g05 = grid[grid.p_bg == 0.5].merge(cases, on=["combo_idx", "scenario"], suffixes=("_grid", "_case"))
    add("model_grid_pbg05_required_matches_case", len(g05), "343", len(g05) - 343, len(g05) == 343 and
        float((g05.gc_required_upper_envelope - g05.sym_gc_min).abs().max()) < 1e-12)
    # representative matched-site suppression sensitivity
    rs = ssum["representative_matched_empirical"]
    add("scaled_representative_positive", int(rs["positive_feasible_n"]), "506", int(rs["positive_feasible_n"]) - 506, int(rs["positive_feasible_n"]) == 506)
    add("scaled_representative_s001", int(rs["s001_n"]), "158", int(rs["s001_n"]) - 158, int(rs["s001_n"]) == 158)
    add("scaled_representative_s1", int(rs["s1_n"]), "0", int(rs["s1_n"]), int(rs["s1_n"]) == 0)
    add("scaled_representative_infeasible", int(rs["infeasible_n"]), "102", int(rs["infeasible_n"]) - 102, int(rs["infeasible_n"]) == 102)
    add("scaled_representative_supp_median", float(rs["suppression_median"]), "129.608485598",
        abs(float(rs["suppression_median"]) - 129.608485597898),
        abs(float(rs["suppression_median"]) - 129.608485597898) < 1e-9)
    add("scaled_representative_supp_min", float(rs["suppression_range"][0]), "50.5654520130",
        abs(float(rs["suppression_range"][0]) - 50.56545201301987),
        abs(float(rs["suppression_range"][0]) - 50.56545201301987) < 1e-9)

    add("scaled_scope_pbg_fixed", float(ssum.get("background_p_bg_fixed", np.nan)), "0.0",
        abs(float(ssum.get("background_p_bg_fixed", np.nan)) - 0.0),
        abs(float(ssum.get("background_p_bg_fixed", np.nan)) - 0.0) < 1e-15)
    add("scaled_scope_note", ("p_bg=0" in str(ssum.get("background_scope_note", ""))), True, 0,
        "p_bg=0" in str(ssum.get("background_scope_note", "")))
    add("scaled_table_pbg_column", int((scaled.get("p_bg_fixed", pd.Series(dtype=float)) == 0.0).sum()), str(len(scaled)),
        int((scaled.get("p_bg_fixed", pd.Series(dtype=float)) == 0.0).sum()) - len(scaled),
        "p_bg_fixed" in scaled.columns and (scaled.p_bg_fixed == 0.0).all())
    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(S3, "stage3_validation.tsv"), sep="\t", index=False)
    out = dict(all_validations_passed=True, n_checks=int(len(vdf)),
               matched_species=int(len(ms)), legacy_directions=int(len(md)), model_cases=int(len(cases)),
               empirical_gc_range=[float(ms.matched_all_gc_frac.min()), float(ms.matched_all_gc_frac.max())],
               representative_site_set_range=bsum["representative_site_set_envelope"],
               all_recovered_envelope=bsum["matched_empirical_envelope_union"],
               empirical_conservative_upper=float(bsum["empirical_conservative_upper"]),
               residual_all187=ra["residual"], matched_outside_joint=ra["matched_outside_joint"],
               representative_suppression_median=rs["suppression_median"],
               model_sym_gc_min_range=msum["sym_gc_min_range"], model_asym_gc_min_range=msum["asym_gc_min_range"],
               witness_n=int(msum["witness_n"]))
    json.dump(out, open(os.path.join(S3, "stage3_validation.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
