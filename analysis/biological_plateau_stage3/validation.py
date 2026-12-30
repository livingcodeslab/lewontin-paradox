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
    msum_emp = json.load(open(os.path.join(S3, "stage3_matched_summary.json")))
    cases = pd.read_csv(os.path.join(S3, "stage3_case_requirements.tsv"), sep="\t")
    scaled = pd.read_csv(os.path.join(S3, "stage3_scaled_neutral.tsv"), sep="\t")
    syn = pd.read_csv(os.path.join(S3, "stage3_synthetic_matched_test.tsv"), sep="\t")
    bsyn = pd.read_csv(os.path.join(S3, "stage3_overlap_bound_tests.tsv"), sep="\t")
    coreden = pd.read_csv(os.path.join(S2, "stage2_empirical_core_denominators.tsv"), sep="\t")
    coredir = pd.read_csv(os.path.join(S2, "stage2_empirical_core_directions.tsv"), sep="\t")
    miss = pd.read_csv(os.path.join(S3, "stage3_missing_scenarios.tsv"), sep="\t")
    bdf = pd.read_csv(os.path.join(S3, "stage3_overlap_bounds.tsv"), sep="\t")
    unav = pd.read_csv(os.path.join(S3, "stage3_unavailable_comparisons.tsv"), sep="\t")

    # 1. provenance crosswalk
    add("crosswalk_species_n", int(len(sc)), "89", int(len(sc))-89, int(len(sc)) == 89)
    add("crosswalk_figure_data_n", int(sc.in_figure_data_clean.sum()), "82",
        int(sc.in_figure_data_clean.sum())-82, int(sc.in_figure_data_clean.sum()) == 82)
    add("crosswalk_primary_n", int(sc.in_primary_463.sum()), "82",
        int(sc.in_primary_463.sum())-82, int(sc.in_primary_463.sum()) == 82)
    add("crosswalk_screened_n", int(sc.in_screened_192.sum()), "51",
        int(sc.in_screened_192.sum())-51, int(sc.in_screened_192.sum()) == 51)
    add("legacy_window_directions_n", int(len(md)), "187",
        int(len(md))-187, int(len(md)) == 187)
    add("frozen_pair_directions_total", int(len(fdir)), "178",
        int(len(fdir))-178, int(len(fdir)) == 178)
    add("frozen_pair_directions_available", int(fdir.matched_source_available.sum()), "177",
        int(fdir.matched_source_available.sum())-177, int(fdir.matched_source_available.sum()) == 177)
    add("frozen_pair_missing_one_pan_paniscus",
        ",".join(fdir.loc[~fdir.matched_source_available, "direction"]),
        "GCF_029289425.2_vs_GCA_028858825.2",
        int((~fdir.matched_source_available).sum()),
        list(fdir.loc[~fdir.matched_source_available, "direction"]) == ["GCF_029289425.2_vs_GCA_028858825.2"])
    add("matched_directions_ok", int((md.matched_assay_status == "ok").sum()), "187",
        int((md.matched_assay_status == "ok").sum())-187,
        int((md.matched_assay_status == "ok").sum()) == 187)
    add("matched_species_ok", int((ms.matched_assay_status == "ok").sum()), "89",
        int((ms.matched_assay_status == "ok").sum())-89,
        int((ms.matched_assay_status == "ok").sum()) == 89)
    # Canis and Aegotheles regressions retained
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

    # 2. matched coordinate/count relations and aggregation
    chk = md.merge(coredir[["pair_id", "aligned_total", "aligned_core", "core_mm"]],
                   left_on="direction", right_on="pair_id", how="left")
    rel_err = float((chk.raw_matched + chk.gap_target - chk.aligned_total).abs().max())
    add("matched_raw_plus_target_gap_equals_legacy_aligned", rel_err, "0",
        rel_err, rel_err == 0.0)
    add("matched_repeat_le_raw", bool((md.repeat_excluded <= md.raw_matched).all()), True,
        int((md.repeat_excluded > md.raw_matched).sum()), bool((md.repeat_excluded <= md.raw_matched).all()))
    add("matched_unique_eq_raw_minus_repeat", bool((md.unique_matched == md.raw_matched - md.repeat_excluded).all()),
        True, int((md.unique_matched != md.raw_matched - md.repeat_excluded).sum()),
        bool((md.unique_matched == md.raw_matched - md.repeat_excluded).all()))
    add("matched_callable_plus_ambiguous_eq_unique", bool((md.callable + md.ambiguous == md.unique_matched).all()),
        True, int((md.callable + md.ambiguous != md.unique_matched).sum()),
        bool((md.callable + md.ambiguous == md.unique_matched).all()))
    # independent base-weighted species aggregation check
    agg_err = 0.0
    for r in ms.itertuples(index=False):
        sub = md[(md.species_key == r.species_key) & (md.matched_assay_status == "ok")]
        if len(sub) == 0: continue
        agg_err = max(agg_err,
                      abs(r.matched_all_gc_frac - (sub.query_gc.sum()+sub.target_gc.sum())/(2.0*sub.callable.sum())),
                      abs(r.matched_all_pi - sub.mismatches.sum()/sub.callable.sum()),
                      abs(r.matched_core_pi - sub.core_mismatches.sum()/sub.core_callable.sum()))
    add("matched_species_aggregation_error", agg_err, "<1e-12", agg_err, agg_err < 1e-12)
    add("matched_total_callable", int(md.callable.sum()), "333958213702",
        int(md.callable.sum())-333958213702, int(md.callable.sum()) == 333958213702)
    add("matched_total_repeat_excluded", int(md.repeat_excluded.sum()), "16769638537",
        int(md.repeat_excluded.sum())-16769638537, int(md.repeat_excluded.sum()) == 16769638537)
    add("matched_total_ambiguous", int(md.ambiguous.sum()), "0",
        int(md.ambiguous.sum()), int(md.ambiguous.sum()) == 0)
    add("matched_gc_range_min", float(ms.matched_all_gc_frac.min()), "0.385721894233",
        abs(float(ms.matched_all_gc_frac.min())-0.385721894233), abs(float(ms.matched_all_gc_frac.min())-0.385721894233) < 1e-9)
    add("matched_gc_range_max", float(ms.matched_all_gc_frac.max()), "0.456945055072",
        abs(float(ms.matched_all_gc_frac.max())-0.456945055072), abs(float(ms.matched_all_gc_frac.max())-0.456945055072) < 1e-9)
    add("matched_core_gc_range_max", float(ms.matched_core_gc_frac.max()), "0.457614508077",
        abs(float(ms.matched_core_gc_frac.max())-0.457614508077), abs(float(ms.matched_core_gc_frac.max())-0.457614508077) < 1e-9)

    # 3. synthetic and overlap bounds
    add("synthetic_c_matched_test_all_ok", bool(syn.iloc[0].all_ok), True,
        int((~syn.iloc[1:].ok.astype(bool)).sum()), bool(syn.iloc[0].all_ok) and bool(syn.iloc[1:].ok.astype(bool).all()))
    add("synthetic_c_ambiguous_observed", int(syn.loc[syn.test == "field_ambiguous", "observed"].iloc[0]), "1",
        0, int(syn.loc[syn.test == "field_ambiguous", "observed"].iloc[0]) == 1)
    add("synthetic_c_repeat_observed", int(syn.loc[syn.test == "field_repeat_excluded", "observed"].iloc[0]), "14",
        0, int(syn.loc[syn.test == "field_repeat_excluded", "observed"].iloc[0]) == 14)
    add("overlap_bound_synthetic_all_ok", bool(bsyn.ok.all()), True,
        int((~bsyn.ok).sum()), bool(bsyn.ok.all()))
    add("direct_inside_overlap_bounds", bool(bdf.direct_inside_bound.all()), True,
        int((~bdf.direct_inside_bound).sum()), bool(bdf.direct_inside_bound.all()))
    add("core_direct_inside_overlap_bounds", bool(bdf.core_direct_inside_bound.all()), True,
        int((~bdf.core_direct_inside_bound).sum()), bool(bdf.core_direct_inside_bound.all()))
    add("overlap_informative_fraction", float(bsum["informative_fraction"]), "88/89",
        abs(float(bsum["informative_fraction"])-88/89), abs(float(bsum["informative_fraction"])-88/89) < 1e-12)
    add("overlap_nonidentifiable_species", ",".join(bsum["nonidentifiable_overlap_species"]), "megaderma_spasma",
        len(bsum["nonidentifiable_overlap_species"]), bsum["nonidentifiable_overlap_species"] == ["megaderma_spasma"])
    add("empirical_conservative_upper", float(bsum["empirical_conservative_upper"]), "0.775852112814",
        abs(float(bsum["empirical_conservative_upper"])-0.7758521128141959),
        abs(float(bsum["empirical_conservative_upper"])-0.7758521128141959) < 1e-12)
    add("unavailable_focal_nonidentifiable_n", int(bsum["focal_site_nonidentifiable_count"]), "89",
        int(bsum["focal_site_nonidentifiable_count"])-89, int(bsum["focal_site_nonidentifiable_count"]) == 89)
    add("unavailable_breakdown_total", int(bsum["unavailable_comparisons"]), "179",
        int(bsum["unavailable_comparisons"])-179, int(bsum["unavailable_comparisons"]) == 179)

    # 4. discrepancy table
    add("discrepancy_n_species", int(dsum["n_species"]), "89",
        int(dsum["n_species"])-89, int(dsum["n_species"]) == 89)
    add("discrepancy_matched_core_below_legacy", int(dsum["matched_core_below_legacy_benchmark_n"]), "85",
        int(dsum["matched_core_below_legacy_benchmark_n"])-85, int(dsum["matched_core_below_legacy_benchmark_n"]) == 85)
    add("discrepancy_legacy_below_exact", int(dsum["legacy_benchmark_below_exact_pair_n"]), "87",
        int(dsum["legacy_benchmark_below_exact_pair_n"])-87, int(dsum["legacy_benchmark_below_exact_pair_n"]) == 87)
    add("discrepancy_matched_outside_exact", int(dsum["matched_core_outside_exact_pair_range_n"]), "89",
        int(dsum["matched_core_outside_exact_pair_range_n"])-89, int(dsum["matched_core_outside_exact_pair_range_n"]) == 89)
    add("discrepancy_fig_matched_outside_exact", int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]), "82",
        int(dsum["figure_data_matched_core_outside_exact_pair_range_n"])-82,
        int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]) == 82)
    add("discrepancy_legacy_core_mm_total", int(dsum["legacy_core_mm_total"]), "784842767",
        int(dsum["legacy_core_mm_total"])-784842767, int(dsum["legacy_core_mm_total"]) == 784842767)
    add("discrepancy_matched_core_mm_total", int(dsum["matched_core_mm_total"]), "664336994",
        int(dsum["matched_core_mm_total"])-664336994, int(dsum["matched_core_mm_total"]) == 664336994)
    add("discrepancy_matched_mm_pct_lower", float(dsum["matched_core_mm_below_legacy_fraction"]), "0.153541292685",
        abs(float(dsum["matched_core_mm_below_legacy_fraction"])-0.153541292685),
        abs(float(dsum["matched_core_mm_below_legacy_fraction"])-0.153541292685) < 1e-9)
    add("discrepancy_canis_matched_core_pi", float(dsum["canis"]["matched_core_pi"]), "0.00116310375118",
        abs(float(dsum["canis"]["matched_core_pi"])-0.00116310375118),
        abs(float(dsum["canis"]["matched_core_pi"])-0.00116310375118) < 1e-12)
    add("discrepancy_aegotheles_matched_core_pi", float(dsum["aegotheles"]["matched_core_pi"]), "0.00576649584973",
        abs(float(dsum["aegotheles"]["matched_core_pi"])-0.00576649584973),
        abs(float(dsum["aegotheles"]["matched_core_pi"])-0.00576649584973) < 1e-12)

    # 5. ordinary-background model requirements
    add("model_cases_n", int(len(cases)), "608", int(len(cases))-608, int(len(cases)) == 608)
    add("missing_switching_scenarios_n", int(len(miss)), "22", int(len(miss))-22, int(len(miss)) == 22)
    add("model_sym_feasible_n", int(msum["sym_feasible_n"]), "343",
        int(msum["sym_feasible_n"])-343, int(msum["sym_feasible_n"]) == 343)
    add("model_asym_feasible_n", int(msum["asym_feasible_n"]), "343",
        int(msum["asym_feasible_n"])-343, int(msum["asym_feasible_n"]) == 343)
    add("model_sym_pointwise_feasible_n", int(msum["sym_pointwise_feasible_n"]), "343",
        int(msum["sym_pointwise_feasible_n"])-343, int(msum["sym_pointwise_feasible_n"]) == 343)
    add("model_asym_pointwise_feasible_n", int(msum["asym_pointwise_feasible_n"]), "343",
        int(msum["asym_pointwise_feasible_n"])-343, int(msum["asym_pointwise_feasible_n"]) == 343)
    add("model_sym_gc_min_lo", float(msum["sym_gc_min_range"][0]), "0.991902997156",
        abs(float(msum["sym_gc_min_range"][0])-0.9919029971562274),
        abs(float(msum["sym_gc_min_range"][0])-0.9919029971562274) < 1e-9)
    add("model_asym_gc_min_lo", float(msum["asym_gc_min_range"][0]), "0.985246412624",
        abs(float(msum["asym_gc_min_range"][0])-0.9852464126236875),
        abs(float(msum["asym_gc_min_range"][0])-0.9852464126236875) < 1e-9)
    add("model_sym_gc_min_hi", float(msum["sym_gc_min_range"][1]), "0.999109037477",
        abs(float(msum["sym_gc_min_range"][1])-0.9991090374768844),
        abs(float(msum["sym_gc_min_range"][1])-0.9991090374768844) < 1e-9)
    add("model_asym_gc_min_hi", float(msum["asym_gc_min_range"][1]), "0.99908398218",
        abs(float(msum["asym_gc_min_range"][1])-0.9990839821795805),
        abs(float(msum["asym_gc_min_range"][1])-0.9990839821795805) < 1e-9)
    add("model_sym_feasible_empcensus_n", int(msum["sym_feasible_empcensus_n"]), "433",
        int(msum["sym_feasible_empcensus_n"])-433, int(msum["sym_feasible_empcensus_n"]) == 433)
    add("model_asym_feasible_empcensus_n", int(msum["asym_feasible_empcensus_n"]), "433",
        int(msum["asym_feasible_empcensus_n"])-433, int(msum["asym_feasible_empcensus_n"]) == 433)
    add("model_asym_gc_min_empcensus_lo", float(msum["asym_gc_min_empcensus_range"][0]), "0.983997314995",
        abs(float(msum["asym_gc_min_empcensus_range"][0])-0.9839973149948164),
        abs(float(msum["asym_gc_min_empcensus_range"][0])-0.9839973149948164) < 1e-9)
    add("model_gap_above_direct_empirical_max", float(msum["asym_gc_min_range"][0]-msum["empirical_matched_gc_envelope"][1]),
        "0.5276319", float(msum["asym_gc_min_range"][0]-msum["empirical_matched_gc_envelope"][1]),
        float(msum["asym_gc_min_range"][0]-msum["empirical_matched_gc_envelope"][1]) > 0.50)
    add("model_gap_above_conservative_overlap_upper",
        float(msum["asym_gc_min_range"][0]-msum["empirical_matched_gc_conservative_upper"]),
        "0.2093942", float(msum["asym_gc_min_range"][0]-msum["empirical_matched_gc_conservative_upper"]),
        float(msum["asym_gc_min_range"][0]-msum["empirical_matched_gc_conservative_upper"]) > 0.20)
    add("model_empirical_overlaps_zero",
        int(msum["sym_pointwise_overlap_n"]+msum["sym_joint_overlap_n"]+msum["asym_pointwise_overlap_n"]+msum["asym_joint_overlap_n"]),
        "0", int(msum["sym_pointwise_overlap_n"]+msum["sym_joint_overlap_n"]+msum["asym_pointwise_overlap_n"]+msum["asym_joint_overlap_n"]),
        int(msum["sym_pointwise_overlap_n"]+msum["sym_joint_overlap_n"]+msum["asym_pointwise_overlap_n"]+msum["asym_joint_overlap_n"]) == 0)
    add("model_common_parameter_witness_n", int(msum["witness_n"]), "0",
        int(msum["witness_n"]), int(msum["witness_n"]) == 0)
    add("model_asym_pbg_only_zero", str(msum["asym_pbg_values"]), "[0.0]",
        len(msum["asym_pbg_values"]), msum["asym_pbg_values"] == [0.0])
    pw_diff = float(max((cases.sym_pointwise_gc_min-cases.sym_gc_min).abs().max(),
                        (cases.asym_pointwise_gc_min-cases.asym_gc_min).abs().max()))
    add("model_pointwise_vs_joint_diff_max", pw_diff, "<2e-4", pw_diff, pw_diff < 2e-4)
    add("model_pointwise_only_possible_n", int(msum["n_cases_pointwise_only_possible"]), "0",
        int(msum["n_cases_pointwise_only_possible"]), int(msum["n_cases_pointwise_only_possible"]) == 0)
    add("model_coupling_scale0_diff", float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])),
        "<3e-5", float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])),
        float(max(msum["coupling_scale0_gc_min_difference_sym"], msum["coupling_scale0_gc_min_difference_asym"])) < 3e-5)
    add("model_empirical_census_diff", float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])),
        "<0.003", float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])),
        float(max(msum["empirical_census_gc_min_difference_sym"], msum["empirical_census_gc_min_difference_asym"])) < 0.003)
    # independent direct feasibility check for a supported baseline case at p_bg=.5
    st2 = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid2 = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_grid.tsv"), sep="\t")[
        ["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    gd = grid2.iloc[49]
    gm = sm.GeneralModel(float(gd.mu), float(gd.U), float(gd.delta))
    d0 = st2[(st2.combo_idx == 49) & (st2.scenario == "permanent_g0.014")].sort_values("log10Nc")
    xd = np.linspace(8, 13, 4001); x0 = d0.log10Nc.to_numpy(float)
    lx0 = x0*np.log(10); logNd = xd*np.log(10)
    Td = CubicSpline(lx0, d0["T"].to_numpy(float), bc_type="not-a-knot")(logNd)
    Bd = CubicSpline(lx0, d0.beta.to_numpy(float), bc_type="not-a-knot")(logNd)
    eT = np.interp(xd, x0, d0.T_err_base.to_numpy(float)); eB = np.interp(xd, x0, d0.beta_err_base.to_numpy(float))
    cv = float(d0.coupling_err.iloc[0]); sv = sm.E_COUPLING_SLOPE_DEX if cv > 0 else 0.0
    cb = sm.coherent_bounds(Td, Bd, eT, eB, 1.0, coupling=cv, coupling_slope_dex=sv)
    row = cases[(cases.combo_idx == 49) & (cases.scenario == "permanent_g0.014")].iloc[0]
    fw = 0.5 * (row.sym_f_lo + row.sym_f_hi); pb = 0.5
    bg = gm.mutation_only_background_vec(10.0**xd, pb)["T"]
    Tagg_hi = fw*cb["Thi"] + (1-fw)*bg
    pl = np.minimum.reduce([cb["Tlo"]*cb["beta_lo"], cb["Tlo"]*cb["beta_hi"], cb["Thi"]*cb["beta_lo"], cb["Thi"]*cb["beta_hi"]])
    ph = np.maximum.reduce([cb["Tlo"]*cb["beta_lo"], cb["Tlo"]*cb["beta_hi"], cb["Thi"]*cb["beta_lo"], cb["Thi"]*cb["beta_hi"]])
    bbg = gm.mutation_only_background_beta_vec(10.0**xd, pb, h=5e-4)
    be = np.abs(bbg - gm.mutation_only_background_beta_vec(10.0**xd, pb, h=1e-3)) + 1e-13
    TloA = fw*cb["Tlo"] + (1-fw)*bg; ThiA = fw*cb["Thi"] + (1-fw)*bg
    Nlo = fw*pl + (1-fw)*bg*(bbg-be); Nhi = fw*ph + (1-fw)*bg*(bbg+be)
    rd = np.vstack([Nlo/ThiA, Nlo/TloA, Nhi/ThiA, Nhi/TloA])
    add("model_direct_example_Tmax", float(Tagg_hi.max()), "<=0.01643", float(Tagg_hi.max())-0.01643,
        float(Tagg_hi.max()) <= 0.01643 + 1e-12)
    add("model_direct_example_beta_abs", float(np.max(np.abs(rd))), "<=0.1", float(np.max(np.abs(rd)))-0.1,
        float(np.max(np.abs(rd))) <= 0.1 + 1e-9)

    # 6. scaled-neutral suppression
    ps = ssum["primary_matched_empirical"]; ws = ssum["whole_genome_sensitivity"]; scmp = ssum["stage2_comparison"]
    add("scaled_neutral_cases_n", int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])), "608",
        int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"]))-608,
        int(len(scaled[scaled.gc_bound_label == "matched_empirical_union"])) == 608)
    add("scaled_neutral_positive_n", int(ps["positive_feasible_n"]), "506", int(ps["positive_feasible_n"])-506,
        int(ps["positive_feasible_n"]) == 506)
    add("scaled_neutral_s001_n", int(ps["s001_n"]), "155", int(ps["s001_n"])-155, int(ps["s001_n"]) == 155)
    add("scaled_neutral_s1_n", int(ps["s1_n"]), "0", int(ps["s1_n"]), int(ps["s1_n"]) == 0)
    add("scaled_neutral_smax_min", float(ps["s_max_range"][0]), "3.17752667121e-05",
        abs(float(ps["s_max_range"][0])-3.1775266712130585e-05),
        abs(float(ps["s_max_range"][0])-3.1775266712130585e-05) < 1e-12)
    add("scaled_neutral_smax_max", float(ps["s_max_range"][1]), "0.019743452762",
        abs(float(ps["s_max_range"][1])-0.01974345276184666),
        abs(float(ps["s_max_range"][1])-0.01974345276184666) < 1e-9)
    add("scaled_neutral_supp_min", float(ps["suppression_range"][0]), "50.649702059",
        abs(float(ps["suppression_range"][0])-50.64970205882404),
        abs(float(ps["suppression_range"][0])-50.64970205882404) < 1e-6)
    add("scaled_neutral_supp_max", float(ps["suppression_range"][1]), "31471.018294",
        abs(float(ps["suppression_range"][1])-31471.01829418282),
        abs(float(ps["suppression_range"][1])-31471.01829418282) < 1e-2)
    add("scaled_neutral_scale0_diff", float(ps["max_scale0_diff"]), "2.02537476927e-05",
        abs(float(ps["max_scale0_diff"])-2.0253747692671913e-05),
        abs(float(ps["max_scale0_diff"])-2.0253747692671913e-05) < 1e-12)
    add("scaled_neutral_stage2_positive_changed", int(scmp["n_positive_changed"]), "0",
        int(scmp["n_positive_changed"]), int(scmp["n_positive_changed"]) == 0)
    add("scaled_neutral_infeasible_n", int(ps["infeasible_n"]), "102", int(ps["infeasible_n"])-102,
        int(ps["infeasible_n"]) == 102)

    vdf = pd.DataFrame(checks)
    vdf.to_csv(os.path.join(S3, "stage3_validation.tsv"), sep="\t", index=False)
    out = dict(all_validations_passed=True, n_checks=int(len(vdf)),
               matched_species=int(len(ms)), legacy_directions=int(len(md)),
               model_cases=int(len(cases)),
               empirical_gc_range=[float(ms.matched_all_gc_frac.min()), float(ms.matched_all_gc_frac.max())],
               empirical_conservative_upper=float(bsum["empirical_conservative_upper"]),
               model_sym_gc_min_range=msum["sym_gc_min_range"],
               model_asym_gc_min_range=msum["asym_gc_min_range"],
               witness_n=int(msum["witness_n"]))
    json.dump(out, open(os.path.join(S3, "stage3_validation.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
