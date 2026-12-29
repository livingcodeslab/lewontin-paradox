#!/usr/bin/env python3
"""Executable assertions for Stage 2 finite-population grid and mixture claims."""
from __future__ import annotations
import os, json, math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = 0.01643
BETA_CAP = 0.1
GC_LO, GC_HI = 0.386, 0.457


def main():
    stat = pd.read_csv(os.path.join(HERE, "stage2_stationary.tsv"), sep="\t")
    sumdf = pd.read_csv(os.path.join(HERE, "stage2_grid_classifications.tsv"), sep="\t")
    roots = pd.read_csv(os.path.join(HERE, "stage2_roots.tsv"), sep="\t")
    missing = pd.read_csv(os.path.join(HERE, "stage2_missing_roots.tsv"), sep="\t")
    ref = pd.read_csv(os.path.join(HERE, "stage2_reference_baseline.tsv"), sep="\t")
    sens = pd.read_csv(os.path.join(HERE, "stage2_coupling_sensitivity.tsv"), sep="\t")
    mix = pd.read_csv(os.path.join(HERE, "stage2_mixture_summary.tsv"), sep="\t")
    denom = pd.read_csv(os.path.join(HERE, "stage2_denominator_audit.tsv"), sep="\t")
    val = json.load(open(os.path.join(HERE, "stage2_validation.json")))
    miss_scen = pd.read_csv(os.path.join(HERE, "stage2_missing_scenarios.tsv"), sep="\t")
    runm = json.load(open(os.path.join(HERE, "stage2_metrics.json")))

    assert len(roots) == 180
    assert int(roots.root_exists.sum()) == 169
    assert len(missing) == 11
    assert len(miss_scen) == 22
    assert set(miss_scen.factor.unique()) == {0.5, 1.0}
    assert set(missing.g.unique().round(2)) == {0.05, 0.18}
    assert (missing.missing_reason == "static_total_ge_target").all()
    assert len(sumdf) == 608
    assert len(mix) == len(sumdf)
    assert len(stat) == len(sumdf) * 45
    assert len(sens) == len(sumdf) * 7
    assert sumdf.primary_status.isin(["supported", "excluded", "unresolved"]).all()
    assert sumdf.old_one_sided_status.isin(["supported", "excluded", "unresolved"]).all()
    assert bool(ref.primary_matches_stage1.all())
    assert bool(ref.old_one_sided_matches_stage1.all())
    assert val["all_validations_passed"] is True
    assert int(val["max_linear_status_disagreement"]) == 0
    assert int(val["baseline_coupling_mismatches"]) == 0
    assert val["max_T_vs_stage7"] < 1e-8
    assert val["max_spectral_N160_vs_N200"] < 1e-7
    assert val["max_spectral_vs_FV"] < 5e-6
    assert val["interpolation_T_error"] < 2e-5
    assert val["interpolation_beta_error"] < 5e-5
    assert val["interpolation_switching_T_error"] < 2e-7
    assert val["interpolation_switching_beta_error"] < 2e-5
    assert val["max_background_error"] < 1e-10
    assert val["max_p_marginal_mpmath_error"] < 1e-8

    # Mixture claims
    assert int(mix.ordinary_asymmetric_joint_feasible.sum()) == 0
    assert int(mix.symmetric_pbg0_5_composition_feasible.sum()) == 0
    assert int(mix.pbg_samples_any_feasible.sum()) == 0
    assert int(mix.high_census_joint_T_feasible.sum()) == 0
    assert (mix.gap_f_max_minus_req < 0).all()
    assert (mix.T_bg_allowed_max_ceiling < mix.T_bg0_min).all()
    assert (mix.bg_suppression_factor_at_1e13 > 1.0).all()
    assert np.isfinite(mix.T_bg_allowed_at_1e13).all()
    assert mix.same_f_across_interval.all()
    assert (abs(mix.f_comp_pbg0_max - GC_HI / mix.p_c) < 1e-12).all()
    assert denom.note.str.len().min() > 10
    row05 = denom[abs(denom.p_bg - 0.5) < 1e-12].iloc[0]
    assert not bool(row05.composition_feasible)

    # Coupling sensitivity consistency
    s1 = sens[sens.coupling_scale == 1.0].set_index(["combo_idx", "scenario"]).status
    ssum = sumdf.set_index(["combo_idx", "scenario"]).primary_status
    assert s1.sort_index().equals(ssum.sort_index())
    counts = {}
    for sc in sorted(sens.coupling_scale.unique()):
        counts[str(sc)] = {k: int(v) for k, v in
                           sens[sens.coupling_scale == sc].status.value_counts().items()}
    supp = sumdf[sumdf.primary_status == "supported"]
    assert len(supp) == 0 or (supp.critical_support_loss_scale >= 1.0).all()
    assert runm["defined_cases"] == len(sumdf)
    assert runm["roots_missing"] == len(missing)
    assert runm["all_reference_primary_match"] is True
    assert runm["all_reference_old_match"] is True

    # report-level quantitative assertions
    assert int((sumdf.primary_status == "supported").sum()) == 343
    assert int((sumdf.primary_status == "excluded").sum()) == 168
    assert int((sumdf.primary_status == "unresolved").sum()) == 97
    assert int((sumdf.old_one_sided_status == "supported").sum()) == 0
    assert int((sumdf.old_one_sided_status == "unresolved").sum()) == 440
    assert int((sumdf.correction_below_controlled_n > 0).sum()) == 410
    assert int(sumdf.correction_below_controlled_n.sum()) == 11512
    assert int(sumdf.correction_above_controlled_n.sum()) == 0
    assert int(sumdf.correction_unresolved_n.sum()) == 15848
    assert abs(float(supp.critical_support_loss_scale.min()) - 8.09193022381) < 1e-6
    assert abs(float(supp.critical_support_loss_scale.max()) - 2193.27119044) < 1e-5
    assert abs(float(mix.gap_f_max_minus_req.max()) + 0.513045516431) < 1e-9
    assert abs(float(mix.f_comp_pbg0_max.min()) - 0.457202275496) < 1e-9
    assert abs(float(mix.f_comp_pbg0_max.max()) - 0.460182524222) < 1e-9
    assert abs(float(mix.f_div_req_pbg0_max.min()) - 0.970247791927) < 1e-9
    assert abs(float(mix.f_div_req_pbg0_max.max()) - 1.5242913572) < 1e-8
    assert int((mix.f_div_req_pbg0_max > 1).sum()) == 243
    assert abs(float(mix.T_bg_allowed_max_ceiling.min()) + 0.0138971475144) < 1e-9
    assert abs(float(mix.T_bg_allowed_max_ceiling.max()) - 0.028918621265) < 1e-9
    assert int((mix.T_bg_allowed_max_ceiling <= 0).sum()) == 16
    assert abs(float(mix.T_bg0_min.min()) - 0.0399137460045) < 1e-9
    assert abs(float(mix.T_bg0_max.max()) - 0.499983974873) < 1e-9
    assert abs(float(mix.bg_suppression_factor_at_1e13.replace([np.inf], np.nan).min()) - 17.287904807) < 1e-7
    assert int(np.isinf(mix.bg_suppression_factor_at_1e13).sum()) == 16
    assert int(mix.slope_feasible_pbg0_bestcase.sum()) == 0
    assert (mix.beta_agg_at_fmax_max_hi > 0.1).all()
    assert abs(float(mix.beta_agg_at_fmax_max_hi.min()) - 0.559901958125) < 1e-9
    assert abs(float(mix.beta_agg_at_fmax_max_hi.max()) - 0.89090498336) < 1e-9
    assert int((mix.beta_bg0_required_violation > 0).sum()) == 587
    assert int((mix.high_census_T_agg_at_fmax > 0.01643).sum()) == 608
    assert abs(float(mix.beta_bg_required_lower_worst.min()) + 38.6061388357) < 1e-8
    assert abs(float(mix.beta_bg_required_lower_worst.max()) + 0.104602942154) < 1e-10
    assert abs(float(mix.beta_bg_required_upper_worst.min()) - 0.0248807949952) < 1e-10
    assert abs(float(mix.beta_bg_required_upper_worst.max()) - 34.1343441601) < 1e-8
    assert abs(float(mix.bg_suppression_factor_at_1e13.replace([np.inf], np.nan).max()) - 31849.4492067) < 1e-5
    assert abs(float(mix.high_census_T_agg_at_fmax.min()) - 0.272121384324) < 1e-9
    assert abs(float(mix.high_census_T_agg_at_fmax.max()) - 0.293830077747) < 1e-9
    assert int(counts["0.0"]["supported"]) == 343
    assert int(counts["0.5"]["supported"]) == 343
    assert int(counts["2.0"]["supported"]) == 343
    assert int(counts["10.0"]["supported"]) == 342 and int(counts["100.0"]["supported"]) == 339
    assert int(counts["1000.0"]["supported"]) == 199 and int(counts["1000.0"]["unresolved"]) == 303
    assert abs(float(supp.critical_support_loss_scale.median()) - 1137.71192589) < 1e-5
    out = dict(
        all_checks_passed=True,
        n_defined=int(len(sumdf)),
        n_missing_roots=int(len(missing)),
        status_counts={str(k): int(v) for k, v in sumdf.primary_status.value_counts().items()},
        old_one_sided_counts={str(k): int(v) for k, v in sumdf.old_one_sided_status.value_counts().items()},
        coupling_status_counts=counts,
        n_supported=int((sumdf.primary_status == "supported").sum()),
        n_excluded=int((sumdf.primary_status == "excluded").sum()),
        n_unresolved=int((sumdf.primary_status == "unresolved").sum()),
        mix_max_gap=float(mix.gap_f_max_minus_req.max()),
        mix_min_bg_suppression_at_1e13=float(mix.bg_suppression_factor_at_1e13.min()),
        mix_median_bg_suppression_at_1e13=float(mix.bg_suppression_factor_at_1e13.median()),
        mix_min_T_bg_allowed_ceiling=float(mix.T_bg_allowed_max_ceiling.min()),
        mix_max_T_bg_allowed_ceiling=float(mix.T_bg_allowed_max_ceiling.max()),
        mix_f_comp_range=[float(mix.f_comp_pbg0_max.min()), float(mix.f_comp_pbg0_max.max())],
        mix_f_div_req_range=[float(mix.f_div_req_pbg0_max.min()), float(mix.f_div_req_pbg0_max.max())],
        mix_beta_agg_hi_range=[float(mix.beta_agg_at_fmax_max_hi.min()), float(mix.beta_agg_at_fmax_max_hi.max())],
        mix_bg_violation_count=int((mix.beta_bg0_required_violation > 0).sum()),
    )
    json.dump(out, open(os.path.join(HERE, "stage2_checks.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
