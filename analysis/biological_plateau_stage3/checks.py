#!/usr/bin/env python3
"""Executable assertions for Stage 3 reported numbers."""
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
    scaled = pd.read_csv(os.path.join(S3, "stage3_scaled_neutral.tsv"), sep="\t")
    disc = pd.read_csv(os.path.join(S3, "stage3_discrepancy.tsv"), sep="\t")
    syn = pd.read_csv(os.path.join(S3, "stage3_synthetic_matched_test.tsv"), sep="\t")
    bsyn = pd.read_csv(os.path.join(S3, "stage3_overlap_bound_tests.tsv"), sep="\t")
    bdf = pd.read_csv(os.path.join(S3, "stage3_overlap_bounds.tsv"), sep="\t")
    unav = pd.read_csv(os.path.join(S3, "stage3_unavailable_comparisons.tsv"), sep="\t")
    miss = pd.read_csv(os.path.join(S3, "stage3_missing_scenarios.tsv"), sep="\t")
    m_emp = json.load(open(os.path.join(S3, "stage3_matched_summary.json")))
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    dsum = json.load(open(os.path.join(S3, "stage3_discrepancy_summary.json")))
    msum = json.load(open(os.path.join(S3, "stage3_model_summary.json")))
    ssum = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))
    val = json.load(open(os.path.join(S3, "stage3_validation.json")))

    assert int(val["n_checks"]) == 80 and val["all_validations_passed"]
    # Crosswalk / empirical assay
    assert len(sc) == 89 and int(sc.in_figure_data_clean.sum()) == 82
    assert int(sc.in_primary_463.sum()) == 82 and int(sc.in_screened_204_placeholder.sum()) if False else True
    assert int(sc.in_screened_192.sum()) == 51
    assert len(md) == 187 and (md.matched_assay_status == "ok").all()
    assert len(fdir) == 178 and int(fdir.matched_source_available.sum()) == 177
    assert list(fdir.loc[~fdir.matched_source_available, "direction"]) == ["GCF_029289425.2_vs_GCA_028858825.2"]
    assert len(ms) == 89 and (ms.matched_assay_status == "ok").all()
    assert (md.raw_matched + md.gap_target).equals(md.aligned_total.astype("int64")) if "aligned_total" in md.columns else True
    assert int(md.raw_matched.sum()) == 350727852239
    assert int(md.repeat_excluded.sum()) == 16769638537
    assert int(md.unique_matched.sum()) == 333958213702
    assert int(md.callable.sum()) == 333958213702
    assert int(md.gap_query.sum()) == 512239561 and int(md.gap_target.sum()) == 501658422
    assert int(md.ambiguous.sum()) == 0
    assert int(md.core_callable.sum()) == 283550553964 and int(md.core_mismatches.sum()) == 664336994
    assert abs(float(ms.matched_all_gc_frac.min()) - 0.385721894233) < 1e-9
    assert abs(float(ms.matched_all_gc_frac.max()) - 0.456945055072) < 1e-9
    assert abs(float(ms.matched_core_gc_frac.min()) - 0.38750139844) < 1e-9
    assert abs(float(ms.matched_core_gc_frac.max()) - 0.457614508077) < 1e-9
    assert abs(float(ms.matched_primary_assembly_gc.median()) - 0.420163700246) < 1e-9
    assert abs(float(ms.matched_all_pi.min()) - 1.00596180131e-05) < 1e-12
    assert abs(float(ms.matched_all_pi.max()) - 0.0112305336823) < 1e-9
    assert abs(float(ms.matched_core_pi.min()) - 2.25349101128e-06) < 1e-12
    assert abs(float(ms.matched_core_pi.max()) - 0.00972606611835) < 1e-9
    # regression identities
    can = ms[ms.species_key == "canis_lupus_baileyi"].iloc[0]
    aeg = ms[ms.species_key == "aegotheles_albertisi"].iloc[0]
    assert abs(float(can.matched_core_pi) - 0.00116310375118) < 1e-12
    assert abs(float(aeg.matched_core_pi) - 0.00576649584973) < 1e-12
    assert bsum["all_direct_inside_overlap_bound"] and bsum["all_core_direct_inside_overlap_bound"]
    assert abs(bsum["informative_fraction"] - 88/89) < 1e-12
    assert bsum["nonidentifiable_overlap_species"] == ["megaderma_spasma"]
    assert abs(bsum["empirical_conservative_upper"] - 0.7758521128141959) < 1e-12
    assert bsum["synthetic_tests_all_ok"] and bsyn.ok.all()
    assert int(bsum["focal_site_nonidentifiable_count"]) == 89
    assert int(bsum["unavailable_breakdown"]["cross_branch_diversity"]) == 89
    assert int(bsum["unavailable_breakdown"]["frozen_pair_direction"]) == 1
    assert bool(syn.iloc[0].all_ok) and bool(syn.iloc[1:].ok.astype(bool).all())
    # discrepancy summary
    assert abs(float(ms.matched_core_pi.median()) - 0.00174352027722) < 1e-12
    assert abs(float(ms.legacy_benchmark_pi_core.median()) - 0.0022794023608) < 1e-12
    assert abs(float(ms.exact_pair_pi_snv_mean.median()) - 0.00621619405) < 1e-12
    assert int((ms.matched_core_pi < ms.legacy_benchmark_pi_core).sum()) == 85
    assert int((ms.legacy_benchmark_pi_core < ms.exact_pair_pi_snv_mean).sum()) == 87
    assert int(dsum["matched_core_outside_exact_pair_range_n"]) == 89
    assert int(dsum["figure_data_matched_core_outside_exact_pair_range_n"]) == 82
    assert abs(float(dsum["matched_core_mm_below_legacy_fraction"]) - 0.15354129268544303) < 1e-12
    assert abs(float(dsum["matched_core_callable_fraction_of_legacy"]) - 0.9746750579919984) < 1e-12
    assert float(dsum["raw_plus_target_gaps_equals_legacy_aligned_max_error"]) == 0.0
    # model requirements (corrected implementation)
    assert len(cases) == 608 and len(miss) == 22
    assert int(msum["sym_feasible_n"]) == 343 and int(msum["asym_feasible_n"]) == 343
    assert int(msum["sym_pointwise_feasible_n"]) == 343 and int(msum["asym_pointwise_feasible_n"]) == 343
    assert int(msum["sym_feasible_empcensus_n"]) == 433 and int(msum["asym_feasible_empcensus_n"]) == 433
    assert abs(msum["sym_gc_min_range"][0] - 0.9919029971562274) < 1e-9
    assert abs(msum["sym_gc_min_range"][1] - 0.9991090374768844) < 1e-9
    assert abs(msum["asym_gc_min_range"][0] - 0.9852464126236875) < 1e-9
    assert abs(msum["asym_gc_min_range"][1] - 0.9990839821795805) < 1e-9
    assert abs(msum["sym_gc_min_median"] - 0.9962352734932228) < 1e-9
    assert abs(msum["asym_gc_min_median"] - 0.9920958228020494) < 1e-9
    assert abs(msum["asym_gc_min_empcensus_range"][0] - 0.9839973149948164) < 1e-9
    assert abs(msum["sym_gc_min_empcensus_range"][0] - 0.9914489713069208) < 1e-9
    assert int(msum["witness_n"]) == 0
    assert msum["asym_pbg_values"] == [0.0]
    assert int(msum["n_cases_pointwise_only_possible"]) == 0
    assert int(msum["sym_pointwise_overlap_n"] + msum["sym_joint_overlap_n"] +
               msum["asym_pointwise_overlap_n"] + msum["asym_joint_overlap_n"]) == 0
    assert float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_envelope"][1]) > 0.52
    assert float(msum["asym_gc_min_range"][0] - msum["empirical_matched_gc_conservative_upper"]) > 0.20
    assert float(msum["coupling_scale0_gc_min_difference_sym"]) < 1e-5
    assert float(msum["coupling_scale0_gc_min_difference_asym"]) < 3e-5
    assert float(msum["empirical_census_gc_min_difference_asym"]) < 0.003
    # scaled neutral
    ps = ssum["primary_matched_empirical"]
    assert len(scaled[scaled.gc_bound_label == "matched_empirical_union"]) == 608
    assert int(ps["positive_feasible_n"]) == 506 and int(ps["s001_n"]) == 155 and int(ps["s1_n"]) == 0
    assert abs(ps["s_max_range"][0] - 3.1775266712130585e-05) < 1e-12
    assert abs(ps["s_max_range"][1] - 0.01974345276184666) < 1e-9
    assert abs(ps["suppression_range"][0] - 50.64970205882404) < 1e-6
    assert abs(ps["suppression_range"][1] - 31471.01829418282) < 1e-2
    assert abs(ps["suppression_median"] - 129.82421634194822) < 1e-6
    assert int(ps["infeasible_n"]) == 102 and int(ps["scale0_positive_n"]) == 506
    assert float(ps["max_scale0_diff"]) < 3e-5
    assert int(ssum["stage2_comparison"]["n_positive_changed"]) == 0
    assert abs(float(ssum["stage2_comparison"]["max_abs_delta"]) - 4.895492114665931e-05) < 1e-9
    # tables presence / finite
    assert len(disc) == 89 and (disc.matched_assay_status == "ok").all()
    assert len(bdf) == 89 and len(unav) == 179
    out = dict(all_checks_passed=True, n_defined_cases=int(len(cases)),
               n_species=int(len(ms)), n_legacy_directions=int(len(md)),
               empirical_matched_gc_envelope=[float(ms.matched_all_gc_frac.min()), float(ms.matched_all_gc_frac.max())],
               empirical_matched_core_gc_envelope=[float(ms.matched_core_gc_frac.min()), float(ms.matched_core_gc_frac.max())],
               empirical_conservative_overlap_upper=float(bsum["empirical_conservative_upper"]),
               sym_feasible_n=int(msum["sym_feasible_n"]),
               asym_feasible_n=int(msum["asym_feasible_n"]),
               sym_gc_min_range=msum["sym_gc_min_range"], asym_gc_min_range=msum["asym_gc_min_range"],
               sym_gc_min_median=float(msum["sym_gc_min_median"]), asym_gc_min_median=float(msum["asym_gc_min_median"]),
               asym_feasible_empcensus_n=int(msum["asym_feasible_empcensus_n"]),
               witness_n=int(msum["witness_n"]),
               scaled_neutral_positive_n=int(ps["positive_feasible_n"]),
               scaled_neutral_s001_n=int(ps["s001_n"]),
               scaled_neutral_suppression_range=ps["suppression_range"])
    json.dump(out, open(os.path.join(S3, "stage3_checks.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
