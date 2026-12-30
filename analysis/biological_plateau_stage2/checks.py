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
    ex = pd.read_csv(os.path.join(HERE, "stage2_mixture_examples.tsv"), sep="\t")
    hc = pd.read_csv(os.path.join(HERE, "stage2_high_census_comparison.tsv"), sep="\t")
    denom = pd.read_csv(os.path.join(HERE, "stage2_denominator_audit.tsv"), sep="\t")
    dassump = pd.read_csv(os.path.join(HERE, "stage2_denominator_assumptions.tsv"), sep="\t")
    val = json.load(open(os.path.join(HERE, "stage2_validation.json")))
    miss_scen = pd.read_csv(os.path.join(HERE, "stage2_missing_scenarios.tsv"), sep="\t")
    runm = json.load(open(os.path.join(HERE, "stage2_metrics.json")))
    emp = json.load(open(os.path.join(HERE, "stage2_empirical_denominator_summary.json")))
    emp_per = pd.read_csv(os.path.join(HERE, "stage2_empirical_denominator_per_species.tsv"), sep="\t")
    emp_pg = pd.read_csv(os.path.join(HERE, "stage2_empirical_pgls.tsv"), sep="\t")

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
    assert int(val["n_checks"]) == 111
    assert int(val["max_linear_status_disagreement"]) == 0
    assert int(val["baseline_coupling_mismatches"]) == 0
    assert val["max_T_vs_stage7"] < 1e-6
    assert val["max_spectral_N160_vs_N200"] < 1e-7
    assert val["max_spectral_vs_FV"] < 5e-6
    assert val["interpolation_T_error"] < 2e-5
    assert val["interpolation_beta_error"] < 5e-5
    assert val["interpolation_switching_T_error"] < 2e-7
    assert val["interpolation_switching_beta_error"] < 2e-5
    assert val["max_background_error"] < 1e-12
    assert val["max_p_marginal_mpmath_error"] < 1e-8
    assert abs(val["coherent_1000x_baseline_g005_beta_hi"] - 0.14234543746379263) < 1e-10
    assert int(val["coherent_1000x_supported_count"]) == 111

    # Grid statuses and report-level counts (scale-1 coherent envelope)
    assert int((sumdf.primary_status == "supported").sum()) == 343
    assert int((sumdf.primary_status == "excluded").sum()) == 168
    assert int((sumdf.primary_status == "unresolved").sum()) == 97
    assert int((sumdf.old_one_sided_status == "supported").sum()) == 0
    assert int((sumdf.old_one_sided_status == "unresolved").sum()) == 440
    assert int((sumdf.old_one_sided_status == "excluded").sum()) == 168
    assert int((sumdf.correction_below_controlled_n > 0).sum()) == 410
    assert int(sumdf.correction_below_controlled_n.sum()) == 11398
    assert int(sumdf.correction_above_controlled_n.sum()) == 0
    assert int(sumdf.correction_unresolved_n.sum()) == 15962
    scen_counts = sumdf.groupby(["scenario", "primary_status"]).size().unstack(fill_value=0)
    expected = {
        "permanent_g0.014": (27, 63, 0),
        "permanent_g0.05": (80, 10, 0),
        "permanent_g0.178": (89, 1, 0),
        "sw_g0.05_half": (70, 9, 1),
        "sw_g0.05_full": (0, 31, 49),
        "sw_g0.178_half": (77, 12, 0),
        "sw_g0.178_full": (0, 42, 47),
    }
    for scn, (s, e, u) in expected.items():
        assert int(scen_counts.loc[scn, "supported"]) == s
        assert int(scen_counts.loc[scn, "excluded"]) == e
        assert int(scen_counts.loc[scn, "unresolved"]) == u

    # Coherent coupling sensitivity
    counts = {}
    for sc in sorted(sens.coupling_scale.unique()):
        vc = sens[sens.coupling_scale == sc].status.value_counts().to_dict()
        counts[str(sc)] = {k: int(v) for k, v in vc.items()}
    assert counts["0.0"]["supported"] == 343 and counts["0.0"]["excluded"] == 168 and counts["0.0"]["unresolved"] == 97
    assert counts["0.5"]["supported"] == 343 and counts["1.0"]["supported"] == 343 and counts["2.0"]["supported"] == 343
    assert counts["1.0"]["excluded"] == 168 and counts["1.0"]["unresolved"] == 97
    assert counts["10.0"]["supported"] == 341 and counts["10.0"]["unresolved"] == 99
    assert counts["100.0"]["supported"] == 338 and counts["100.0"]["excluded"] == 161 and counts["100.0"]["unresolved"] == 109
    assert counts["1000.0"]["supported"] == 111 and counts["1000.0"]["excluded"] == 92 and counts["1000.0"]["unresolved"] == 405
    s1 = sens[sens.coupling_scale == 1.0].set_index(["combo_idx", "scenario"]).status
    ssum = sumdf.set_index(["combo_idx", "scenario"]).primary_status
    assert s1.sort_index().equals(ssum.sort_index())
    supp = sumdf[sumdf.primary_status == "supported"]
    assert len(supp) == 343 and (supp.critical_support_loss_scale >= 1.0).all()
    assert abs(float(supp.critical_support_loss_scale.min()) - 4.71683945096) < 1e-9
    assert abs(float(supp.critical_support_loss_scale.max()) - 1565.19124887) < 1e-7
    assert abs(float(supp.critical_support_loss_scale.median()) - 784.133938399) < 1e-6
    # baseline permanent g0.05 at 1000x is not supported under coherent propagation
    assert str(sens[(sens.coupling_scale == 1000.0) &
                    (sens.combo_idx == 49) &
                    (sens.scenario == "permanent_g0.05")].status.iloc[0]) != "supported"

    # Mixture: finite p_mean, ordinary backgrounds, endpoint vs full interval
    assert int(mix.ordinary_background_fails_diversity.sum()) == 608
    assert int(mix.bg_min_at_pbg0.sum()) == 608
    assert int(mix.bg_pointwise_monotone_in_pbg.sum()) == 608
    assert int(mix.symmetric_pbg0_5_composition_feasible.sum()) == 0
    assert int(mix.pbg_samples_any_feasible.sum()) == 0
    assert int(mix.high_census_joint_T_feasible.sum()) == 0
    assert mix.same_f_across_interval.all()
    assert abs(float(mix.ordinary_T_lower_bound.min()) - 0.0400764797661) < 1e-9
    assert abs(float(mix.ordinary_T_lower_bound.max()) - 0.104180437263) < 1e-9
    assert (mix.ordinary_T_lower_bound > TARGET).all()
    assert abs(float(mix.bg0_min.min()) - 0.0739261526491) < 1e-9
    assert abs(float(mix.bg0_min.max()) - 0.192118226601) < 1e-9
    assert abs(float(mix.bg0_max.min()) - 0.499971184129) < 1e-9
    assert abs(float(mix.bg0_max.max()) - 0.499991987308) < 1e-9
    assert abs(float(mix.p_c_mean_min.min()) - 0.992923622295) < 1e-12
    assert abs(float(mix.p_c_mean_max.max()) - 0.999557579835) < 1e-12
    assert abs(float(mix.f_comp_pbg0_min.min()) - 0.386171730478) < 1e-9
    assert abs(float(mix.f_comp_pbg0_min.max()) - 0.388750948545) < 1e-9
    assert abs(float(mix.f_comp_pbg0_max.min()) - 0.457202275506) < 1e-9
    assert abs(float(mix.f_comp_pbg0_max.max()) - 0.460182524933) < 1e-9
    assert abs(float(mix.f_div_req_pbg0_max.min()) - 0.970249512016) < 1e-9
    assert abs(float(mix.f_div_req_pbg0_max.max()) - 1.25096581422) < 1e-8
    assert (mix.gap_fcmax_minus_divreq < 0).all()
    assert abs(float(mix.gap_fcmax_minus_divreq.max()) + 0.51304723651) < 1e-8
    assert abs(float(mix.const_T_bg_allowed_at_fmax_pbg0.min()) + 0.0138971476011) < 1e-9
    assert abs(float(mix.const_T_bg_allowed_at_fmax_pbg0.max()) - 0.0289186212655) < 1e-9
    assert int((mix.const_T_bg_allowed_at_fmax_pbg0 < 0).sum()) == 16
    assert abs(float(mix.const_T_bg_allowed_max_pbg0.min()) + 0.00619568025129) < 1e-9
    assert abs(float(mix.const_T_bg_allowed_max_pbg0.max()) - 0.0289186212655) < 1e-9
    assert int((mix.const_T_bg_allowed_max_pbg0 > mix.const_T_bg_allowed_at_fmax_pbg0 + 1e-9).sum()) == 243
    assert int(((mix.const_T_bg_allowed_at_fmax_pbg0 <= 0) &
                (mix.const_T_bg_allowed_max_pbg0 > 0)).sum()) == 9
    # full-interval constant background joint feasibility (p_bg=0 interval)
    assert int(mix.const_joint_feasible_pbg0.sum()) == 601
    assert int((~mix.const_joint_feasible_pbg0).sum()) == 7
    assert int(mix.const_endpoint_fmax_feasible.sum()) == 592
    assert abs(float(mix.const_T_bg_joint_max_pbg0.min()) - 0.000159755776706) < 1e-9
    assert abs(float(mix.const_T_bg_joint_max_pbg0.median()) - 0.0193124607037) < 1e-9
    assert abs(float(mix.const_T_bg_joint_max_pbg0.max()) - 0.0289186212655) < 1e-9
    assert abs(float(mix.const_T_bg_zero_slope_min_at_fmax_pbg0.max()) - 0.0146706942722) < 1e-9
    assert abs(float(mix.const_T_bg_zero_slope_min_conservative_at_fmax_pbg0.max()) - 0.0146761194916) < 1e-9
    assert int((mix.const_T_bg_zero_slope_min_at_fmax_pbg0 > 0).sum()) == 95
    assert int((mix.const_T_bg_legacy_free_slope_min_at_fmax_not_valid <
                mix.const_T_bg_zero_slope_min_at_fmax_pbg0 - 1e-15).sum()) == 95
    assert int(((mix.const_T_bg_legacy_free_slope_min_at_fmax_not_valid == 0) &
                (mix.const_T_bg_zero_slope_min_at_fmax_pbg0 > 0)).sum()) == 92
    assert mix.const_background_beta_forced_zero.all()
    # all-composition union including f=0 pure-background boundary
    assert int(mix.const_joint_feasible_all_composition.sum()) == 608
    assert int(mix.const_max_at_zero_copying.sum()) == 243
    assert abs(float(mix.const_T_bg_joint_max_all_composition.min()) - TARGET) < 1e-12
    assert abs(float(mix.const_T_bg_joint_max_all_composition.max()) - 0.0289186212655) < 1e-9
    # scaled neutral background retaining elasticity (continuous LP, conservative envelope)
    assert int(mix.scaled_neutral_positive_feasible.sum()) == 506
    assert int(mix.scaled_neutral_s1_feasible.sum()) == 0
    assert int(mix.scaled_neutral_s001_feasible.sum()) == 154
    assert float(mix.scaled_neutral_dense_max_violation.max()) < 1e-8
    c55 = mix[(mix.combo_idx == 55) & (mix.scenario == "permanent_g0.014")].iloc[0]
    assert abs(float(c55.scaled_neutral_s_max_pbg0) - 0.018003957334) < 1e-9
    assert float(c55.scaled_neutral_s_max_pbg0) > 0.01799
    assert abs(float(c55.scaled_neutral_f_at_smax_pbg0) - 0.405093207338) < 1e-8
    c7 = mix[(mix.combo_idx == 7) & (mix.scenario == "permanent_g0.014")].iloc[0]
    assert bool(c7.scaled_neutral_positive_feasible)
    assert abs(float(c7.scaled_neutral_s_max_pbg0) - 0.0196944978407) < 1e-9
    assert float(c7.scaled_neutral_s_max_pbg0) > 0.01968
    assert abs(float(c7.scaled_neutral_f_at_smax_pbg0) - 0.458430047964) < 1e-9
    audit = pd.read_csv(os.path.join(HERE, "stage2_scaled_neutral_audit.tsv"), sep="\t")
    assert len(audit) == 608
    assert audit.status_match.all() and audit.reported_point_direct_feasible.all()
    assert float(audit.s_max_difference.abs().max()) < 1e-6
    c77 = mix[(mix.combo_idx == 77) & (mix.scenario == "sw_g0.178_full")].iloc[0]
    assert abs(float(c77.const_T_bg_zero_slope_min_at_fmax_pbg0) - 0.0146706942722) < 1e-9
    assert abs(float(c77.const_T_bg_zero_slope_min_conservative_at_fmax_pbg0) - 0.0146761194916) < 1e-9
    assert abs(float(c77.f_comp_pbg0_max) - 0.457202275506) < 1e-9
    assert int(mix.uniform_example_joint_feasible.sum()) == 608
    assert abs(float(mix.uniform_example_composition_min.min()) - 0.4142923622295) < 1e-9
    assert abs(float(mix.uniform_example_composition_max.max()) - 0.4149557579835) < 1e-9
    assert abs(float(mix.uniform_example_T_agg_hi_max.max()) - 0.009700528449482118) < 1e-10
    assert abs(float(np.max(np.maximum(abs(mix.uniform_example_beta_lo),abs(mix.uniform_example_beta_hi)))) - 0.0522819984569) < 1e-9
    smax_pos = mix.loc[mix.scaled_neutral_positive_feasible, "scaled_neutral_s_max_pbg0"]
    assert abs(float(smax_pos.min()) - 3.16966281777e-05) < 1e-12
    assert abs(float(smax_pos.median()) - 0.007683652111815) < 1e-9
    assert abs(float(smax_pos.max()) - 0.0196944978407) < 1e-9
    supp_fac = mix.scaled_neutral_required_suppression_factor.replace([np.inf], np.nan)
    assert abs(float(supp_fac.min()) - 50.775602815) < 1e-6
    assert abs(float(supp_fac.median()) - 130.146597933) < 1e-6
    assert abs(float(supp_fac.max()) - 31549.0970962) < 1e-4
    assert int(np.isinf(mix.scaled_neutral_required_suppression_factor).sum()) == 102
    # independent feasible examples requested by the audit
    assert len(ex) == 2
    e9 = ex.iloc[0]; e49 = ex.iloc[1]
    assert bool(e9.jointly_feasible) and bool(e49.jointly_feasible)
    assert abs(float(e9.composition_min) - 0.3881157379784628) < 1e-9
    assert abs(float(e9.T_agg_hi_max) - 0.016405806173293) < 1e-10
    assert float(e9.beta_agg_hi) < 0.009071
    assert abs(float(e49.composition_max) - 0.4495070546987579) < 1e-9
    assert abs(float(e49.T_agg_hi_max) - 0.009932584417871098) < 1e-10
    assert float(e49.beta_agg_hi) < 0.081553
    # asymptotic high-census separation
    assert abs(float(mix.high_census_T_agg_hi_at_fhi_pbg0.min()) - 0.272121384324) < 1e-9
    assert abs(float(mix.high_census_T_agg_hi_at_fhi_pbg0.max()) - 0.293830077747) < 1e-9
    assert (mix.high_census_T_agg_hi_at_fhi_pbg0 > TARGET).all()
    assert abs(float(mix.high_census_T_bg_allowed_at_fhi_pbg0.min()) + 0.0138775423062) < 1e-9
    assert abs(float(mix.high_census_T_bg_allowed_at_fhi_pbg0.max()) - 0.0289379951662) < 1e-9
    hc_supp = mix.high_census_suppression_factor.replace([np.inf], np.nan)
    assert abs(float(hc_supp.median()) - 25.8222583286) < 1e-6
    assert abs(float(hc_supp.min()) - 17.2783220513) < 1e-6
    assert abs(float(hc_supp.max()) - 14226.7454647) < 1e-4
    assert int(np.isinf(mix.high_census_suppression_factor).sum()) == 16
    nf_sup = hc[hc.group == "non_full_root_supported"].iloc[0]
    assert int(nf_sup.n_cases) == 343 and int(nf_sup.n_Tinf_le_cap) == 343
    nf_exc = hc[hc.group == "non_full_root_excluded"].iloc[0]
    assert int(nf_exc.n_cases) == 95 and int(nf_exc.n_Tinf_le_cap) == 21 and int(nf_exc.n_Tinf_gt_cap) == 74
    nf_unr = hc[hc.group == "non_full_root_unresolved"].iloc[0]
    assert int(nf_unr.n_cases) == 1 and int(nf_unr.n_Tinf_le_cap) == 1
    fr = hc[hc.group == "full_root_high_census_limit"].iloc[0]
    assert int(fr.n_cases) == 169 and bool(fr.all_within_root_uncertainty)
    assert abs(float(fr.max_abs_residual) - 9.93470000015817e-09) < 1e-14
    assert abs(float(fr.max_residual_over_root_err) - 0.510705386986) < 1e-9
    assert abs(float(fr.max_root_quad_err) - 8.24807302185e-09) < 1e-15

    # Empirical denominator audit
    assert emp["counts"]["gc_computed_assemblies"] == 162
    assert emp["counts"]["gc_comparison_species"] == 89
    assert emp["counts"]["tree_contrasts_pooled"] == 88
    assert emp["counts"]["species_in_analysis_dataset_514"] == 89
    assert emp["counts"]["species_in_primary_463"] == 82
    assert emp["counts"]["species_in_figure_data_458"] == 82
    assert emp["counts"]["species_in_screened_192"] == 51
    assert emp["counts"]["species_missing_from_primary_463"] == 7
    assert emp["counts"]["species_with_reported_clade"] == 82
    assert emp["counts"]["species_missing_reported_clade"] == 7
    assert emp["gc_assembly_role_counts"] == {"assembly_a_query": 52, "assembly_alt_query": 37}
    assert emp["gc_fasta_source_counts"] == {"asm_alt": 72, "asm_ncbi": 17}
    assert emp["gc_fasta_gz_total_bytes"] == 54464769129
    assert abs(emp["genome_gc_range"][0] - 0.38631) < 1e-12
    assert abs(emp["genome_gc_range"][1] - 0.457133) < 1e-12
    assert emp["genome_gc_rounded_to_3dp"] == [0.386, 0.457]
    assert abs(emp["census_nc_range"][0] - 100.0) < 1e-9
    assert abs(emp["census_nc_range"][1] - 1618744682.0) < 1e-3
    assert abs(emp["census_orders_of_magnitude"] - 7.209178354660001) < 1e-9
    bcd=emp["benchmark_core_denominator"]
    assert emp["genome_fasta_bases"]["min"] == 311325839
    assert emp["genome_fasta_bases"]["max"] == 8945609516
    assert bcd["directions"] == 187 and bcd["core_aligned_direction_min"] == 86002732
    assert bcd["core_aligned_direction_max"] == 5906298072
    assert abs(bcd["core_over_genome_min"] - 0.1727505801710342) < 1e-12
    assert abs(bcd["core_over_genome_min_median"] - 0.7970678946844214) < 1e-12
    assert abs(bcd["core_over_genome_max_median"] - 0.8168789431317173) < 1e-12
    assert bcd["canis_lupus_baileyi_core_aligned"] == [2057082135, 2063916362]
    assert abs(bcd["canis_lupus_baileyi_pi_core"] - 0.00135615999011) < 1e-12
    assert abs(bcd["core_over_genome_max"] - 0.9634258181151916) < 1e-12
    assert bcd["n_species_core_frac_below_095"] == 88
    assert abs(bcd["max_benchmark_pi_core_rel_diff"]) < 1e-11
    assert abs(bcd["max_benchmark_aligned_rel_diff"]) < 1e-10
    assert bcd["aegotheles_core_aligned"] == [991624786, 991990865]
    assert emp["counts"]["benchmark_core_directions"] == 187
    assert emp["counts"]["benchmark_pi_core_outside_exact_pair_directional_pisnv_range"] == 82
    assert emp["denominator_comparability"]["comparable"] is False
    assert emp["denominator_comparability"]["matched_site_set_available"] is False
    assert abs(emp["pgls_reproduced"]["all"]["slope"] - 0.000793180205611919) < 1e-9
    assert abs(emp["pgls_reproduced"]["all"]["p"] - 0.0757567709862141) < 1e-6
    assert abs(emp["pgls_reproduced"]["mammalia"]["slope"] - 0.000913417421688279) < 1e-9
    assert abs(emp["pgls_reproduced"]["mammalia"]["p"] - 0.0331817189673206) < 1e-6
    assert abs(emp["pgls_reproduced"]["aves"]["slope"] - 0.0003304653) < 1e-9
    assert abs(emp["pgls_reproduced"]["aves"]["p"] - 0.80171536) < 1e-6
    assert len(emp_per) == 89 and len(emp_pg) == 8
    # denominator assumptions
    assert bool(dassump[dassump.assumption == "matched_denominators"].iloc[0].comparable)
    assert not bool(dassump[dassump.assumption == "genome_wide_GC_vs_aligned_core_diversity"].iloc[0].comparable)
    assert not bool(dassump[dassump.assumption == "audited_empirical_gc_vs_diversity"].iloc[0].comparable)
    assert denom.note.str.len().min() > 10
    base_pstar = float(mix[(mix.combo_idx == 49) & (mix.scenario == "permanent_g0.014")].pstar.iloc[0])
    assert (abs(denom.baseline_pstar - base_pstar) < 1e-12).all()
    assert not bool(denom[abs(denom.p_bg - 0.5) < 1e-12].iloc[0].composition_feasible)

    assert runm["defined_cases"] == 608
    assert runm["roots_missing"] == 11
    assert runm["missing_scenarios"] == 22
    assert runm["status_counts"] == {"supported": 343, "excluded": 168, "unresolved": 97}
    assert runm["old_one_sided_counts"] == {"unresolved": 440, "excluded": 168}
    assert runm["all_reference_primary_match"] is True and runm["all_reference_old_match"] is True

    out = dict(
        all_checks_passed=True,
        n_defined=int(len(sumdf)),
        n_missing_roots=int(len(missing)),
        status_counts=runm["status_counts"],
        old_one_sided_counts=runm["old_one_sided_counts"],
        coupling_status_counts=counts,
        n_supported=int((sumdf.primary_status == "supported").sum()),
        n_excluded=int((sumdf.primary_status == "excluded").sum()),
        n_unresolved=int((sumdf.primary_status == "unresolved").sum()),
        critical_support_loss_scale=[float(supp.critical_support_loss_scale.min()),
                                     float(supp.critical_support_loss_scale.median()),
                                     float(supp.critical_support_loss_scale.max())],
        ordinary_T_lower_bound=[float(mix.ordinary_T_lower_bound.min()), float(mix.ordinary_T_lower_bound.max())],
        f_comp_pbg0_min_range=[float(mix.f_comp_pbg0_min.min()), float(mix.f_comp_pbg0_min.max())],
        f_comp_pbg0_max_range=[float(mix.f_comp_pbg0_max.min()), float(mix.f_comp_pbg0_max.max())],
        f_div_req_range=[float(mix.f_div_req_pbg0_max.min()), float(mix.f_div_req_pbg0_max.max())],
        gap_f_max=float(mix.gap_fcmax_minus_divreq.max()),
        const_T_bg_endpoint_range=[float(mix.const_T_bg_allowed_at_fmax_pbg0.min()),
                                   float(mix.const_T_bg_allowed_at_fmax_pbg0.max())],
        const_T_bg_over_interval_range=[float(mix.const_T_bg_allowed_max_pbg0.min()),
                                        float(mix.const_T_bg_allowed_max_pbg0.max())],
        const_endpoint_negative_n=int((mix.const_T_bg_allowed_at_fmax_pbg0 < 0).sum()),
        const_max_above_endpoint_n=int((mix.const_T_bg_allowed_max_pbg0 > mix.const_T_bg_allowed_at_fmax_pbg0 + 1e-9).sum()),
        const_joint_feasible_n=int(mix.const_joint_feasible_pbg0.sum()),
        const_joint_max_range=[float(mix.const_T_bg_joint_max_pbg0.min()), float(mix.const_T_bg_joint_max_pbg0.max())],
        const_zero_slope_min_at_fmax_max=float(mix.const_T_bg_zero_slope_min_at_fmax_pbg0.max()),
        const_zero_slope_min_conservative_at_fmax_max=float(mix.const_T_bg_zero_slope_min_conservative_at_fmax_pbg0.max()),
        legacy_slope_understated_n=int((mix.const_T_bg_legacy_free_slope_min_at_fmax_not_valid <
                                        mix.const_T_bg_zero_slope_min_at_fmax_pbg0 - 1e-15).sum()),
        legacy_slope_zero_understated_n=int(((mix.const_T_bg_legacy_free_slope_min_at_fmax_not_valid == 0) &
                                             (mix.const_T_bg_zero_slope_min_at_fmax_pbg0 > 0)).sum()),
        scaled_neutral_positive_feasible_n=int(mix.scaled_neutral_positive_feasible.sum()),
        scaled_neutral_smax_range=[float(smax_pos.min()), float(smax_pos.max())],
        scaled_neutral_s001_feasible_n=int(mix.scaled_neutral_s001_feasible.sum()),
        scaled_neutral_dense_max_violation=float(mix.scaled_neutral_dense_max_violation.max()),
        scaled_neutral_rows_audited=int(len(audit)),
        scaled_neutral_status_disagreements=int((~audit.status_match).sum()),
        scaled_neutral_suppression_range=[float(supp_fac.min()), float(supp_fac.max())],
        high_census_Tagg_range=[float(mix.high_census_T_agg_hi_at_fhi_pbg0.min()),
                                float(mix.high_census_T_agg_hi_at_fhi_pbg0.max())],
        empirical_n=int(emp["counts"]["gc_comparison_species"]),
        empirical_census_orders=float(emp["census_orders_of_magnitude"]),
        empirical_core_fraction_range=[float(emp["benchmark_core_denominator"]["core_over_genome_min"]),
                                       float(emp["benchmark_core_denominator"]["core_over_genome_max"])],
    )
    json.dump(out, open(os.path.join(HERE, "stage2_checks.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
