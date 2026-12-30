#!/usr/bin/env python3
"""Stage 5 calibrated predictions vs independent observations and missing-data ledger."""
from __future__ import annotations
import os, json, math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S5 = HERE

def safe(obj):
    if isinstance(obj, dict): return {str(k): safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)): return [safe(v) for v in obj]
    if isinstance(obj, (np.bool_,)): return bool(obj)
    if isinstance(obj, (np.integer,)): return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj); return None if (math.isnan(v) or math.isinf(v)) else v
    return obj

def main():
    reg = pd.read_csv(os.path.join(S5, "stage5_evidence_register.tsv"), sep="\t")
    joint = json.load(open(os.path.join(S5, "stage5_joint_summary.json")))
    focal = json.load(open(os.path.join(S5, "stage5_focal_boundary_tests.json")))
    grid = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_grid.tsv"), sep="\t")
    pranges = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv"), sep="\t")
    p1 = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_testable_predictions.tsv"), sep="\t")
    ctx = json.load(open(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_context_metrics.json")))
    agg = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_aggregate_observations.tsv"), sep="\t")
    scr = agg[agg.dataset == "screened_census_species"].iloc[0]
    tgt = agg[agg.dataset == "screened_target_census_range"].iloc[0]
    sc3 = json.load(open(os.path.join(REPO, "analysis/biological_plateau_stage3/stage3_scaled_neutral_summary.json")))
    bsum = json.load(open(os.path.join(REPO, "analysis/biological_plateau_stage3/stage3_bounds_summary.json")))
    wg = [float(x) for x in bsum["whole_genome_envelope"]]
    rep = [float(x) for x in bsum["representative_site_set_envelope"]]
    allr = [float(x) for x in bsum["matched_empirical_envelope_union"]]
    pstar_lo = float(grid.pstar.min()); pstar_hi = float(grid.pstar.max())
    base = joint["baseline_p_bg_0"]
    wcov = joint["williams_conversion_coverage_sensitivity"]
    mua = joint["mu_aggregate_mapping"]
    b0 = joint["status_by_pbg_envelope_suppression"]
    regions = pd.read_csv(os.path.join(S5, "stage5_parameter_region_summary.tsv"), sep="\t")
    regrow = regions[(regions.parameter_region == "all_90_grid_combinations") & (regions.p_bg_label == "p_bg_0_audited_baseline")]
    row_all = regrow[regrow.envelope == "all_recovered"].iloc[0]
    row_rep = regrow[regrow.envelope == "representative"].iloc[0]
    sa = sc3["primary_matched_empirical"]; sr = sc3["representative_matched_empirical"]

    cols = ["prediction_id", "topic", "model_scope", "predicted_quantity", "predicted_low", "predicted_high",
            "predicted_value_text", "predicted_units", "observation_id", "observation_available", "observed_quantity", "observed_low",
            "observed_high", "observed_value_text", "observed_units", "observation_source",
            "observation_independent_of_model_fit", "comparison_status", "model_relative_conclusion",
            "missing_measurement", "caveat"]
    rows = []
    def add(**kw):
        row = {c: None for c in cols}; row.update(kw); rows.append(row)

    add(prediction_id="P01_copying_class_frequency_vs_observed_GC", observation_available=True, topic="composition_sanity_check",
        model_scope="Stage 1/2 copying equilibrium over 90 (delta,mu,U) combinations with symmetric mutation",
        predicted_quantity="stationary S-class GC frequency p*", predicted_low=pstar_lo, predicted_high=pstar_hi,
        predicted_value_text=f"{pstar_lo:.12f}--{pstar_hi:.12f}", predicted_units="GC fraction",
        observation_id="O01_whole_genome_GC_envelope", observed_quantity="whole-genome GC across 89 frozen species",
        observed_low=wg[0], observed_high=wg[1], observed_value_text=f"{wg[0]:.6f}--{wg[1]:.6f}", observed_units="GC fraction",
        observation_source="analysis/biological_plateau_stage3/stage3_bounds_summary.json whole_genome_envelope; Stage 2 empirical_gc tables",
        observation_independent_of_model_fit=True, comparison_status="incompatible_bare_genome_wide_equilibrium",
        model_relative_conclusion="Model-relative incompatibility of the bare genome-wide equilibrium with observed aggregate GC; rescue requires focal/spatial restriction or opposing mutation/conversion, not a biological refutation of a focal mechanism.",
        missing_measurement="Independent focal/spatial restriction fraction and opposing mutation-flux measurement.",
        caveat="Bare equilibrium p* comparison; Stage 5 mixture feasibility separately tests p_bg alternatives and finds no empirical joint witness for ordinary neutral backgrounds (s=1), while uncalibrated scaled-neutral suppressed alternatives (s<1) yield model-relative witnesses that are not validation.")
    add(prediction_id="P02_delta_human_marker_calibration", observation_available=True, topic="copying_bias_calibration",
        model_scope="human noncrossover converted SNP marker transmission (cross-class W/S)",
        predicted_quantity="delta=b[S,W] from human marker transmission 67.6-68%", predicted_low=0.176, predicted_high=0.18,
        predicted_value_text="0.176--0.18 (delta=q-0.5)", predicted_units="transmission excess",
        observation_id="O02_human_converted_marker_GC_transmission", observed_quantity="GC transmission fraction 67.6-68%",
        observed_low=0.676, observed_high=0.68, observed_value_text="0.676--0.68", observed_units="transmission probability",
        observation_source="supplement-content.typ lines 1386-1392; references.bib williams2015/halldorsson2016; analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv delta row",
        observation_independent_of_model_fit=False, comparison_status="calibration_source_not_independent_validation",
        model_relative_conclusion="Human marker-level GC bias is the calibration provenance for delta=0.178, not an independent validation; marker-level cross-class proxy only.",
        missing_measurement="Independent tract/event-level and cross-species transmission estimate; direct persistent within-class |b_GC| or |b_AT| estimate.",
        caveat="Marker observations can include multiple converted sites per tract and are not tract-event bias.")
    add(prediction_id="P03_delta_avian_external_check", observation_available=True, topic="copying_bias_calibration",
        model_scope="avian cross-class noncrossover transmission",
        predicted_quantity="human-calibrated delta proxy range", predicted_low=0.176, predicted_high=0.18,
        predicted_value_text="human marker proxy 0.176--0.18", predicted_units="transmission excess",
        observation_id="O03_avian_cross_class_transmission", observed_quantity="avian noncrossover GC transmission 59% -> excess 0.09",
        observed_low=0.09, observed_high=0.09, observed_value_text="0.09", observed_units="transmission excess",
        observation_source="Smeds et al. 2016 PLoS Genet 12:e1006044 doi:10.1371/journal.pgen.1006044; analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv smeds2016 row",
        observation_independent_of_model_fit=True, comparison_status="qualitative_direction_agrees_magnitude_lower",
        model_relative_conclusion="Independent avian cross-class evidence supports the sign of S-over-W bias but not the human magnitude and does not measure within-class bias.",
        missing_measurement="Event-level tract-resolved transmission bias and within-class b_AT/b_GC measurements across taxa.",
        caveat="Cross-class only; avian value lower than human marker proxy.")
    add(prediction_id="P04_U_conversion_coverage_calibration", observation_available=True, topic="copying_conversion_calibration",
        model_scope="human marker-level conversion coverage endpoints",
        predicted_quantity="copying/conversion coverage U", predicted_low=7.0e-6, predicted_high=8.75e-6,
        predicted_value_text="7.0e-6--8.75e-6; midpoint7.875e-6 rounded baseline7.87e-6", predicted_units="per base per generation",
        observation_id="O04_human_marker_conversion_coverage", observed_quantity="Halldorsson/Narasimhan marker-level estimates",
        observed_low=7.0e-6, observed_high=8.75e-6, observed_value_text="7.0e-6; 8.75e-6", observed_units="per base per generation",
        observation_source="supplement-content.typ lines 1378-1384; references.bib halldorsson2016/narasimhan2017; stage1_parameter_ranges.tsv U row",
        observation_independent_of_model_fit=False, comparison_status="calibration_source_not_independent_validation",
        model_relative_conclusion="Human marker-level conversion coverage calibrates the U range; the endpoints are not tract-resolved event coverage and are not independent validation.",
        missing_measurement="Tract-resolved event coverage and cross-species universal conversion rate; event denominator and marker weighting.",
        caveat=("Halldorsson and Narasimhan identify events with different ascertainment/denominators. E04 measures aggregate marker-level coverage; Stage2 component coverage U requires f_copy mapping (U_aggregate=f_copy*U_component), so component U is unidentified without independent f_copy (E23); at headline combo49 f=.45 U=7.87e-6 implied aggregate is 3.5415e-6, below the 7.0e-6-8.75e-6 aggregate range. Using stored empirical witness midpoints, 18 of 10344 witness rows fall in the aggregate range; 309 configurations admit a common fraction satisfying coverage and conservative GC/model constraints (156 calibrated delta-point; all all-recovered, none representative); minimum-GC fw is not used for coverage. Williams et al. 2015 pedigree rate 5.9e-6 per bp per meiosis (E24) is additionally evaluated only under a comparable-denominator aggregate-coverage sensitivity: 3,188 empirical-witness configurations accommodate f=5.9e-6/U_component (2,912 outside the 309-row E04 screen; 276 overlap; 1,523 calibrated delta-point), with per-meiosis vs per-generation and ascertainment denominator differences; under general p_bg aggregate mutation mapping, 339/3,188 Williams rows (141 calibrated-delta) fall below E05 lower and are explicit unresolved scope diagnoses; Palamara E26 ~6e-6 (independent external but not independent of human consensus) accommodates 2,895 rows (2,617 outside E04 screen; 278 overlap; 1,406 calibrated), of which 296 (123 calibrated) fall below E05 lower and 43 are outside both E04/Williams screens, with explicit mutation-scope classifications; this is conditional, not independent validation."))

    add(prediction_id="P05_mu_clade_calibration", observation_available=True, topic="mutation_rate_calibration",
        model_scope="clade neutral calibration range for symmetric per-base mutation mu",
        predicted_quantity="symmetric mutation rate mu", predicted_low=3.2532279809856056e-9, predicted_high=1.17e-8,
        predicted_value_text="3.253e-9--1.17e-8; geometric bird/fish baseline4.6087e-9", predicted_units="per base per generation",
        observation_id="O05_clade_neutral_mutation_calibration", observed_quantity="clade neutral mutation-rate calibration table",
        observed_low=3.2532279809856056e-9, observed_high=1.17e-8, observed_value_text="fish3.253e-9, birds5.9105e-9, mammals7.97e-9, reptiles1.17e-8",
        observed_units="per base per generation",
        observation_source="analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv; DOI10.1371/journal.pbio.3003799 and DOI10.1038/s41586-023-05752-y; stage1_parameter_ranges.tsv mu row",
        observation_independent_of_model_fit=False, comparison_status="calibration_source_not_independent_validation",
        model_relative_conclusion="Clade mutation calibration supplies the mu sensitivity range; it is a clade-level proxy and not independent validation of the symmetric-mutation mapping.",
        missing_measurement="Species-specific mutation rates and direct separation of symmetric-JC mutation from context/strand-dependent mutation.",
        caveat="Human GC-changing mutation context (E06) is an assumed non-empirical sensitivity range (manuscript-content.typ line 915; primary citation unresolved), distinct from symmetric mu; independent Icelandic de novo mutation-spectrum fractions 80.69-84.24% exceed both the symmetric component prediction 66.67% and the calibrated-mixture prediction 57.14-59.55% for the 267 E04/E05-compatible configurations (E25/P15), so symmetric mu is a clade-calibrated proxy rather than a literal human mutation spectrum.")
    add(prediction_id="P06_within_class_bias_required_vs_missing_measurement", observation_available=False, topic="within_class_bias",
        model_scope="Stage 1 baseline static high-census threshold and Stage 5 repeated scenarios",
        predicted_quantity="required persistent within-S bias g threshold", predicted_low=0.013510013192933611,
        predicted_high=0.013510013192933611, predicted_value_text="static high-census g_cap=0.013510013; scenarios g=.014,.05,.178 exploratory",
        predicted_units="transmission-probability excess",
        observation_id="O06_direct_persistent_within_class_bias", observed_quantity="direct persistent b_GC measurement",
        observed_low=None, observed_high=None, observed_value_text="not available",
        observed_units="transmission-probability excess",
        observation_source="analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv; stage1_testable_predictions.tsv P1",
        observation_independent_of_model_fit=None, comparison_status="not_testable_missing_independent_data",
        model_relative_conclusion="Qualitative repair/thermodynamic evidence (E20) does not establish directional persistent propagation; required magnitude ~1.3% transmission excess remains empirically unsupported.",
        missing_measurement="Paired reciprocal-orientation, generation-persistent b_GC assay; Stage 1 P1 requires an adequately powered design (n=11738 balanced transmissions for 80% power per stratum; 90% n=14858) and site/orientation stratification.",
        caveat="g and lambda scenarios are hypothetical sensitivity ranges, not calibrated biological parameters.")
    add(prediction_id="P07_focal_fraction_and_GC_partial_identification", observation_available=False, topic="focal_annotation",
        model_scope="Stage 4 focal decomposition E=f_focal*p_f+(1-f_focal)*P",
        predicted_quantity="focal fraction and focal GC; constrained vs unconstrained boundary",
        predicted_low=focal["constrained_breakpoints"]["representative"], predicted_high=focal["unconstrained_breakpoints"]["all_recovered"],
        predicted_value_text=f"constrained breakpoints {focal['constrained_breakpoints']['representative']:.12f}/{focal['constrained_breakpoints']['all_recovered']:.12f}; unconstrained {focal['unconstrained_breakpoints']['representative']:.12f}/{focal['unconstrained_breakpoints']['all_recovered']:.12f}; f=0.12 unconstrained interval [0,1]",
        predicted_units="breakpoint fraction / GC fraction",
        observation_id="O07_independent_focal_annotation", observed_quantity="independent per-site focal copying/dispatching annotation and focal fraction",
        observed_low=None, observed_high=None, observed_value_text="not available",
        observed_units="annotation",
        observation_source="analysis/biological_plateau_stage4/stage4_focal_bounds.json; Stage 5 focal boundary tests",
        observation_independent_of_model_fit=None, comparison_status="nonidentifiable_missing_data",
        model_relative_conclusion="Focal fraction and focal GC are not identified by aggregate matched-core composition; strict boundary equality is analytic, and no focal annotation is inferred from aggregate GC.",
        missing_measurement="Independent per-site focal copying/dispatching annotation or independently measured focal fraction plus nonfocal composition.",
        caveat="Unconstrained focal interval at f=0.12 is [0,1] and can equal 1; constrained upper is 0.983949 under whole-genome envelope.")
    add(prediction_id="P08_background_suppression_vs_missing_measurement", observation_available=False, topic="background_suppression",
        model_scope="Stage 3 scaled-neutral LP at fixed p_bg=0; all-recovered vs representative envelope",
        predicted_quantity="model-derived background suppression factor", predicted_low=sa["suppression_range"][0], predicted_high=sa["suppression_range"][1],
        predicted_value_text=f"all-recovered {sa['suppression_range'][0]:.2f}--{sa['suppression_range'][1]:.2f}x (median {sa['suppression_median']:.2f}x); representative {sr['suppression_range'][0]:.2f}--{sr['suppression_range'][1]:.2f}x (median {sr['suppression_median']:.2f}x)",
        predicted_units="fold suppression (model-derived)",
        observation_id="O08_independent_background_suppression", observed_quantity="independent measured background diversity suppression",
        observed_low=None, observed_high=None, observed_value_text="not available",
        observed_units="fold suppression",
        observation_source="analysis/biological_plateau_stage3/stage3_scaled_neutral_summary.json; Stage 3 scaled-neutral LP",
        observation_independent_of_model_fit=None, comparison_status="not_testable_missing_independent_data",
        model_relative_conclusion="Suppression magnitudes are model-derived at fixed p_bg=0 only; no independent empirical measurement establishes background suppression or separates it from demography/linked selection.",
        missing_measurement="Matched copying-versus-control assay or independent empirical background suppression measurement at fixed p_bg/GC/recombination; independent p_bg>0 mixtures remain untested by this LP.",
        caveat="p_bg=0 scope only; impossible to interpret 'infeasible' as general p_bg>0 infeasibility.")
    add(prediction_id="P09a_joint_feasibility_baseline_all_recovered", observation_available=True, topic="joint_feasibility_baseline",
        model_scope="p_bg=0 audited baseline; all-recovered envelope; all 90 grid combinations and 608 cases",
        predicted_quantity="minimum required aggregate GC vs all-recovered empirical upper bound",
        predicted_low=base["recomputed_min_required_gc"], predicted_high=base["recomputed_min_required_gc"],
        predicted_value_text=f"required upper envelope minimum {base['recomputed_min_required_gc']:.12f}; Stage4 baseline {base['baseline_BENCH_from_Stage4']:.12f}; model-feasible cases {base['model_feasible_cases']}/608",
        predicted_units="GC fraction",
        observation_id="O09_all_recovered_GC_envelope", observed_quantity="all-recovered matched-site GC envelope",
        observed_low=allr[0], observed_high=allr[1], observed_value_text=f"{allr[0]:.6f}--{allr[1]:.6f}", observed_units="GC fraction",
        observation_source="analysis/biological_plateau_stage3/stage3_bounds_summary.json; stage5_joint_summary.json baseline_p_bg_0",
        observation_independent_of_model_fit=True, comparison_status="model_relative_exclusion_not_biological_validation",
        model_relative_conclusion=f"All {base['model_feasible_cases']} model-feasible p_bg=0 cases have empirical gap <0 for all-recovered envelope (range {row_all.empirical_gap_min:.6f} to {row_all.empirical_gap_max:.6f}); zero empirical containment witness. Model-relative conditional exclusion.",
        missing_measurement="Per-site composition for 7,607,199,763 unmatched exact-core bases and independent focal annotations; no biological validation claimed.",
        caveat="Conditional on Stage 2/3 conservative envelopes and all-recovered empirical envelope; no historical classifications changed.")
    add(prediction_id="P09b_joint_feasibility_baseline_representative", observation_available=True, topic="joint_feasibility_baseline",
        model_scope="p_bg=0 audited baseline; representative envelope; all 90 grid combinations and 608 cases",
        predicted_quantity="minimum required aggregate GC vs representative empirical upper bound",
        predicted_low=base["recomputed_min_required_gc"], predicted_high=base["recomputed_min_required_gc"],
        predicted_value_text=f"required upper envelope minimum {base['recomputed_min_required_gc']:.12f}; representative envelope gap range {row_rep.empirical_gap_min:.6f} to {row_rep.empirical_gap_max:.6f}",
        predicted_units="GC fraction",
        observation_id="O10_representative_matched_GC_envelope", observed_quantity="representative matched-core GC envelope",
        observed_low=rep[0], observed_high=rep[1], observed_value_text=f"{rep[0]:.6f}--{rep[1]:.6f}", observed_units="GC fraction",
        observation_source="analysis/biological_plateau_stage3/stage3_bounds_summary.json representative_site_set_envelope",
        observation_independent_of_model_fit=True, comparison_status="model_relative_exclusion_not_biological_validation",
        model_relative_conclusion=f"All {base['model_feasible_cases']} model-feasible p_bg=0 cases have negative gap for representative envelope (range {row_rep.empirical_gap_min:.6f} to {row_rep.empirical_gap_max:.6f}); no empirical containment witness.",
        missing_measurement="Independent focal annotations, p_bg component measurement, and unmatched-residual per-site coordinates.",
        caveat="Model-relative conditional exclusion; representative envelope differs from all-recovered sparse-sensitive envelope.")
    ord_joint = joint["ordinary_unscaled_neutral"]
    sup_joint = joint["suppressed_background_alternatives"]
    ce = joint["counterexample_fixed_f"]
    add(prediction_id="P10a_ordinary_neutral_p_bg_joint_sweep", observation_available=True, topic="joint_feasibility_pbg_ordinary",
        model_scope="ordinary unscaled neutral background s=1: 608 cases x 11 p_bg options x 2 empirical envelopes = 13376 rows; p_bg alternatives labelled model/theory/measured-GC sensitivity",
        predicted_quantity="number of ordinary model-feasible configurations and empirical containment witnesses",
        predicted_low=0, predicted_high=ord_joint["empirical_containment_witness_n"],
        predicted_value_text=f"ordinary s=1 model-feasible rows {ord_joint['model_feasible_rows']}; empirical containment witnesses {ord_joint['empirical_containment_witness_n']}; statuses {ord_joint['status_counts']}",
        predicted_units="configuration count",
        observation_id="O11_empirical_GC_envelopes_and_p_bg_mapping", observed_quantity="empirical envelope constraints vs p_bg alternatives",
        observed_low=allr[0], observed_high=allr[1], observed_value_text="whole-genome/representative/all-recovered envelopes; no independent p_bg measurement",
        observed_units="GC fraction",
        observation_source="stage5_joint_summary.json ordinary_unscaled_neutral; stage5_evidence_register.tsv E12-E16",
        observation_independent_of_model_fit=False, comparison_status="model_relative_exclusion_no_empirical_joint_witness_ordinary_neutral",
        model_relative_conclusion="For ordinary unscaled neutral backgrounds (s=1), across p_bg=0, symmetric p_bg=0.5, and measured-GC sensitivity mappings, no configuration has a joint model-feasible witness inside either empirical GC envelope; unresolved cases are not certified rather than excluded.",
        missing_measurement="Independent measurement of background-component composition p_bg, focal annotations, and unmatched residual per-site coordinates; p_bg alternatives using measured nonfocal GC are sensitivity mappings, not calibration.",
        caveat="GC envelopes are reused both to construct measured-GC p_bg sensitivity mappings and to evaluate them, so this is not an independent validation comparison; measured GC is not p_bg; model-relative classification only.")
    add(prediction_id="P10b_suppressed_background_alternatives", observation_available=True, topic="joint_feasibility_pbg_suppressed",
        model_scope="scaled-neutral backgrounds s<1 (s=0.1,0.01,0.001 retained-elasticity): 40128 rows; uncalibrated alternatives",
        predicted_quantity="suppressed-background model-feasible configurations requiring empirical association",
        predicted_low=0, predicted_high=sup_joint["empirical_containment_witness_n"],
        predicted_value_text=f"suppressed rows {sup_joint['n_rows']}; model-feasible rows {sup_joint['model_feasible_rows']}; empirical containment witnesses {sup_joint['empirical_containment_witness_n']}; counterexample combo49 permanent_g0.014 p_bg=0 s=0.01 f_copy=0.45 maxT={ce['max_T_upper']:.6f} max|beta|={ce['max_abs_beta']:.6f} satisfies both envelopes={ce['satisfies_both_envelopes']}",
        predicted_units="configuration count",
        observation_id="O11b_empirical_GC_envelopes_suppressed_mapping", observed_quantity="empirical envelopes reused for suppressed-background sensitivity mapping",
        observed_low=allr[0], observed_high=allr[1], observed_value_text="all-recovered/representative envelopes; no independent empirical suppression-scale s or p_bg estimate",
        observed_units="GC fraction",
        observation_source="stage5_joint_summary.json suppressed_background_alternatives and counterexample_fixed_f; stage5_evidence_register.tsv E15-E16",
        observation_independent_of_model_fit=False, comparison_status="uncalibrated_suppressed_alternatives_empirical_witnesses_not_validation",
        model_relative_conclusion="Scaled-neutral backgrounds with s<1 include model-relative empirical witnesses (10344 rows overall; s=0.01 gives 3878; s=0.001 gives6466; s=0.1 gives0), explicitly including the reproduced combo49 counterexample; they are uncalibrated alternatives, not biological validation, and do not rescue ordinary unscaled neutral backgrounds.",
        missing_measurement="Independent empirical estimate of background suppression scale s and background-component p_bg; independent focal annotations and unmatched residual per-site coordinates.",
        caveat="Same empirical envelopes are used to construct sensitivity mapping and evaluate it, so not independent validation; suppression scale has no independent empirical measurement; model-relative only.")
    add(prediction_id="P11_empirical_diversity_context", observation_available=True, topic="aggregate_context",
        model_scope="benchmark-compatible species-level pi_total summaries (not a species-level joint fit)",
        predicted_quantity="diversity ceiling benchmark T<=0.01643", predicted_low=None, predicted_high=0.01643,
        predicted_value_text="cap 0.01643; observed screened192/192 below; target census33/33 below",
        predicted_units="pairwise diversity",
        observation_id="O12_screened_species_pi_total", observed_quantity="species-level core-masked pi_total",
        observed_low=float(scr.pi_total_min), observed_high=float(scr.pi_total_max), observed_value_text=f"{int(scr.n_rows)}/{int(scr.n_rows)} below cap; target {int(scr.target_range_n)}/{int(scr.target_range_n)} below cap; mean pi_total={ctx['mean_pi_total']:.9f}",
        observed_units="pairwise diversity",
        observation_source="analysis/biological_plateau_stage1/stage1_aggregate_observations.tsv; results/vgp500/v1/swdef_audit/figure_data_species.tsv",
        observation_independent_of_model_fit=False, comparison_status="compatible_context_not_independent_of_benchmark",
        model_relative_conclusion="Observed aggregate diversity is compatible with the benchmark ceiling at the species level but is not an independent validation: its maximum contributes to the ceiling benchmark and it does not validate copying parameters.",
        missing_measurement="Independent focal copying assays, species-specific demography/recombination covariates, and matched copying-vs-control contrasts.",
        caveat="Species summaries not windows; screened diversity maximum contributes to the benchmark ceiling, so this comparison is not independent of benchmark construction; context only, not causal test.")
    add(prediction_id="P12_strict_focal_boundary_equality", observation_available=False, topic="focal_analytic_identity",
        model_scope="Stage 4/5 focal aggregate benchmark and constrained vs unconstrained nonfocal assumptions",
        predicted_quantity="strict boundary equality and breakpoint distinction",
        predicted_low=focal["constrained_breakpoints"]["representative"], predicted_high=focal["unconstrained_breakpoints"]["all_recovered"],
        predicted_value_text=f"equality holds at all breakpoints; constrained {focal['constrained_breakpoints']['representative']:.12f}/{focal['constrained_breakpoints']['all_recovered']:.12f}; unconstrained {focal['unconstrained_breakpoints']['representative']:.12f}/{focal['unconstrained_breakpoints']['all_recovered']:.12f}; strict exclusion at equality={focal['strict_exclusion_at_equality_any']}",
        predicted_units="fraction / GC fraction",
        observation_id="O13_no_focal_annotation", observed_quantity="independent focal validity test",
        observed_low=None, observed_high=None, observed_value_text="not available",
        observed_units="annotation",
        observation_source="stage5_focal_boundary_tests.json",
        observation_independent_of_model_fit=None, comparison_status="analytic_identity_verified_no_biological_observation",
        model_relative_conclusion="Strict boundary equality verified for both nonfocal models; equality does not exclude, and aggregate matched-core GC cannot identify focal composition.",
        missing_measurement="Independent per-site focal annotation/measurement.",
        caveat="Analytic partial-identification result, not biological validation.")

    add(prediction_id="P13_schweiger2026_sperm_converted_SNP_GC_bias", observation_available=True, topic="independent_human_observation",
        model_scope="human sperm noncrossover converted-SNP cross-class GC bias (Schweiger et al. 2026); marker-level not tract-event",
        predicted_quantity="calibrated human marker-level delta and GC transmission", predicted_low=0.176, predicted_high=0.18,
        predicted_value_text="calibrated human marker delta 0.176-0.18 (q=67.6-68%); broad CI sensitivity delta 0.08-0.28", predicted_units="transmission excess",
        observation_id="O14_schweiger2026_sperm_1815_converted_SNPs", observed_quantity="human sperm NCO converted-SNP GC transmission",
        observed_low=0.084, observed_high=0.130, observed_value_text="60.7% GC transmission = delta 0.107, 95% CI 58.4-63.0% (excess 0.084-0.130); 1,815 converted SNPs in 1,692 NCOs, 15 sperm samples/13 donors; multi-SNP subset 62.3% (n=218), DSB-PRDM9 motif subset 65.7% (n=841), blood NCOs 44.4%",
        observed_units="transmission excess (delta=q-0.5)",
        observation_source="supplement-content.typ lines 576-598; references.bib schweiger2026 doi:10.1038/s41586-026-10901-0; stage5_evidence_register.tsv E21",
        observation_independent_of_model_fit=True, comparison_status="independent_observation_lower_than_point_calibration_within_CI_sensitivity",
        model_relative_conclusion="Independent human sperm converted-SNP observation supports positive S-over-W bias sign, but delta=0.107 is lower than calibrated marker point 0.176-0.18 (q67.8% lies outside CI58.4-63.0%) and lies within the broad CI sensitivity 0.08-0.28; converted-SNP marker unit, multiple SNPs per NCO, sperm and blood subsets, and no within-class identity bias limit direct use as a universal event-level delta validation.",
        missing_measurement="Event-level whole-tract copying probability, cross-species replication, and direct persistent within-class b_GC/b_AT measurement.",
        caveat="Independent human sperm observation with ascertainment limitations; tests cross-class marker prediction, not within-class copying bias or whole-tract event bias.")
    add(prediction_id="P14_palsson2025_icelandic_pedigree_cotransmission", observation_available=True, topic="independent_conditional_human_observation",
        model_scope="Icelandic pedigree conditional S-linked passenger co-transmission when both SNPs converted from same source (Palsson et al. 2025)",
        predicted_quantity="S-over-W copying transmission prediction", predicted_low=0.676, predicted_high=0.68,
        predicted_value_text="calibrated marker transmission q=0.676-0.68 (delta 0.176-0.18); broad CI sensitivity q=0.58-0.78; applicable only as conditional co-transmission comparison under model mapping",
        predicted_units="transmission probability",
        observation_id="O15_palsson2025_icelandic_459_cotransmission", observed_quantity="conditional S-linked passenger allele transmission",
        observed_low=0.578, observed_high=0.668, observed_value_text="286/459=62.3% S-linked allele transmission, approximate 95% clustered-by-proband CI57.8-66.8%; A/T 51/79 and 25/66, C/G 103/158 and 65/156; 33 three-SNP events 20/33=60.6% Wilson43.7-75.3%; interior marker 17/38",
        observed_units="conditional co-transmission probability",
        observation_source="supplement-content.typ lines 481-522; references.bib palsson2025 doi:10.1038/s41586-024-08450-5; pinned release github.com/DecodeGenetics/PalssonEtAl_Nature_2024; stage5_evidence_register.tsv E22",
        observation_independent_of_model_fit=True, comparison_status="conditional_cotransmission_observation_not_direct_bias_test",
        model_relative_conclusion="Conditional co-transmission is 62.3% (CI57.8-66.8%): lower than calibrated point q67.8% and CI slightly excludes it, within broad sensitivity q58-78%; because both markers were converted from the same source, copying the S-linked passenger equals copying S and is not a direct unselected transmission-bias test; ascertainment includes proband clustering, small event count and possible Icelandic cohort overlap with calibration pedigrees; no within-class bias.",
        missing_measurement="Unselected event-level directional transmission estimate, direct within-class b_GC/b_AT, and cohort-overlap audit relative to human calibration pedigrees.",
        caveat="Conditional co-copying and pedigree ascertainment limitations; tests conditional passenger co-transmission prediction, not independent direct delta validation.")
    add(prediction_id="P15_mutation_spectrum_GC_changing_fraction", observation_available=True, topic="mutation_rate_calibration",
        model_scope="Stage 2 calibrated copying/background mixture for 267 E04/E05-compatible common-f witnesses (all p_bg=0; symmetric component prediction also noted)",
        predicted_quantity="expected GC-class-changing mutation fraction in the calibrated mixture (and symmetric component context)",
        predicted_low=mua["mixture_gc_changing_fraction_min"], predicted_high=mua["mixture_gc_changing_fraction_max"],
        predicted_value_text=f"calibrated mixture {100*mua['mixture_gc_changing_fraction_min']:.2f}%-{100*mua['mixture_gc_changing_fraction_max']:.2f}% (267 E04/E05-compatible configs, p_bg=0); symmetric component 2/3=66.67%",
        predicted_units="fraction of single-base substitutions changing GC class",
        observation_id="O16_icelandic_de_novo_mutation_spectrum", observed_quantity="GC-class-changing fraction among Icelandic de novo single-base substitutions",
        observed_low=0.8069, observed_high=0.8424, observed_value_text="520,763/618,192=84.24% GC-class-changing; excluding CpG-to-TpG 407,157/504,586=80.69%",
        observed_units="fraction of substitutions",
        observation_source="analysis/passenger/passenger_check.py lines 93-99 on pinned Pálsson release DNMs/dnms.tsv; supplement-content.typ lines 480-522, 1369-1374; stage5_evidence_register.tsv E25",
        observation_independent_of_model_fit=True, comparison_status="independent_observation_exceeds_calibrated_mixture_prediction_context_limited",
        model_relative_conclusion="Human de novo GC-changing fractions 80.69-84.24% exceed the calibrated-mixture prediction 57.14-59.55% for the 267 E04/E05-compatible configurations as well as the symmetric-component 66.67%; the mismatch is larger for the calibrated mixture, evidencing asymmetric/context mutation spectrum (CpG-to-TpG etc) and conditioning literal mutation-spectrum interpretation, but not directly validating/invalidating copying or Stage 2 mu as a clade proxy.",
        missing_measurement="Stage-2-compatible asymmetric/context mutation rates by class, clade-comparable mutation spectra, confidence intervals, and standing-diversity mapping.",
        caveat="De novo Icelandic substitutions from pinned Pálsson release vs standing diversity/clade neutral calibration; CpG-to-TpG and site-comparison context; human-specific; mixture prediction computed only for E04/E05-compatible p_bg=0 configurations; not a direct joint-feasibility constraint.")
    df = pd.DataFrame(rows)[cols]
    df.to_csv(os.path.join(S5, "stage5_predictions_vs_observations.tsv"), sep="\t", index=False)
    status_counts = df.comparison_status.value_counts().to_dict()
    avail = df.observation_available.astype(bool)
    ind = df.observation_independent_of_model_fit.fillna(False).astype(bool)
    out = dict(n_rows=int(len(df)),
               status_counts={str(k): int(v) for k, v in sorted(status_counts.items())},
               observation_available_rows=int(avail.sum()),
               observation_unavailable_rows=int((~avail).sum()),
               independent_observation_rows=int((avail & ind).sum()),
               calibration_source_rows=int((df.comparison_status == "calibration_source_not_independent_validation").sum()),
               missing_data_rows=int((df.missing_measurement.str.len() > 5).sum()),
               rows=safe(rows))
    with open(os.path.join(S5, "stage5_predictions_vs_observations.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False); f.write("\n")
    print(json.dumps(dict(n_rows=len(df), status_counts=out["status_counts"],
                          observation_available_rows=out["observation_available_rows"],
                          observation_unavailable_rows=out["observation_unavailable_rows"],
                          independent_rows=out["independent_observation_rows"]), indent=2))

if __name__ == "__main__":
    main()
