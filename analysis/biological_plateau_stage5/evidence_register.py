#!/usr/bin/env python3
"""Stage 5 evidence register, parameter calibration summary and source manifest."""
from __future__ import annotations
import os, json, math, hashlib
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S5 = HERE

def sha(rel):
    return hashlib.sha256(open(os.path.join(REPO, rel), "rb").read()).hexdigest()

def jload(rel):
    return json.load(open(os.path.join(REPO, rel)))

def safe(obj):
    if isinstance(obj, dict): return {str(k): safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)): return [safe(v) for v in obj]
    if isinstance(obj, (np.bool_,)): return bool(obj)
    if isinstance(obj, (np.integer,)): return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    return obj

def write_json(rel, obj):
    path = rel if os.path.isabs(rel) else os.path.join(REPO, rel)
    with open(path, "w") as f:
        json.dump(safe(obj), f, indent=2, allow_nan=False); f.write("\n")

def main():
    S1 = "analysis/biological_plateau_stage1"
    S2 = "analysis/biological_plateau_stage2"
    S3 = "analysis/biological_plateau_stage3"
    S4 = "analysis/biological_plateau_stage4"
    pranges = pd.read_csv(os.path.join(REPO, S1, "stage1_parameter_ranges.tsv"), sep="\t")
    # Sanity-check that the calibrated values match Stage 1 parameter range table.
    def prow(name):
        return pranges[pranges.parameter == name].iloc[0]
    delta_row = prow("delta"); mu_row = prow("mu"); U_row = prow("U"); g_row = prow("g"); lam_row = prow("lambda")
    assert abs(float(delta_row.baseline) - 0.178) < 1e-12
    assert abs(float(delta_row.low) - 0.08) < 1e-12 and abs(float(delta_row.high) - 0.28) < 1e-12
    assert abs(float(U_row.low) - 7.0e-6) < 1e-15 and abs(float(U_row.high) - 8.75e-6) < 1e-15
    assert abs(float(mu_row.low) - 3.2532279809856056e-9) < 1e-22
    assert abs(float(mu_row.high) - 1.17e-8) < 1e-20
    bsum = jload(os.path.join(S3, "stage3_bounds_summary.json"))
    sc = jload(os.path.join(S3, "stage3_scaled_neutral_summary.json"))
    focal4 = jload(os.path.join(S4, "stage4_focal_bounds.json"))
    s4res = jload(os.path.join(S4, "stage4_residual_bounds.json"))
    agg = pd.read_csv(os.path.join(REPO, S1, "stage1_aggregate_observations.tsv"), sep="\t")
    cal = pd.read_csv(os.path.join(REPO, "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv"), sep="\t")
    cal_mut = cal[cal.parameter == "mutation_per_generation"].set_index("clade")
    assert abs(float(cal_mut.loc["Birds", "value"]) - 5.9105043914831656e-9) < 1e-22
    assert abs(float(cal_mut.loc["Fish", "value"]) - 3.2532279809856056e-9) < 1e-22
    assert abs(float(cal_mut.loc["Birds_and_Fish", "value"]) - 4.608702686559481e-9) < 1e-22
    assert abs(float(cal_mut.loc["Mammals", "value"]) - 7.97e-9) < 1e-20
    assert abs(float(cal_mut.loc["Reptiles", "value"]) - 1.17e-8) < 1e-20
    scr = agg[agg.dataset == "screened_census_species"].iloc[0]
    tgt = agg[agg.dataset == "screened_target_census_range"].iloc[0]
    s3 = jload(os.path.join(S3, "stage3_model_summary.json"))
    endpoint_nc = int(s3["empirical_census_endpoint_nc"])
    figd = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/figure_data_species.tsv"), sep="\t")
    scr_nc = pd.to_numeric(figd.loc[(figd["has_census"] == True) & (figd["flag"] == 0), "nc"], errors="coerce")  # noqa: E712
    screened_exceed = int((scr_nc > endpoint_nc).sum())
    screened_max = float(scr_nc.max())

    src_files = [
        f"{S1}/stage1_parameter_ranges.tsv",
        f"{S1}/stage1_parameter_grid.tsv",
        f"{S1}/stage1_aggregate_observations.tsv",
        f"{S1}/stage1_context_metrics.json",
        f"{S1}/stage1_testable_predictions.tsv",
        "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv",
        "analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv",
        "supplement-content.typ", "references.bib", "DIRECTION.md",
        f"{S2}/stage2_stationary.tsv",
        f"{S3}/stage3_bounds_summary.json",
        f"{S3}/stage3_matched_summary.json",
        f"{S3}/stage3_scaled_neutral_summary.json",
        f"{S3}/stage3_model_summary.json",
        f"{S3}/stage3_case_requirements.tsv",
        f"{S3}/stage3_residual_summary.json",
        f"{S4}/stage4_focal_bounds.json",
        f"{S4}/stage4_residual_bounds.json",
        "results/vgp500/v1/swdef_audit/figure_data_species.tsv",
        "main.md",
        "analysis/passenger/passenger_check.py",
        "manuscript-content.typ",
    ]
    hashes = {rel: sha(rel) for rel in src_files}
    write_json("analysis/biological_plateau_stage5/stage5_source_manifest.json", dict(
        stage="biological_plateau_stage5",
        note="SHA-256 of every historical source file used by the Stage 5 evidence register and joint-feasibility analysis.",
        source_files=hashes))

    rows = []
    def add(**kw):
        row = dict(evidence_id="", category="", quantity="", model_role="", value_low=None, value_high=None,
                   median_or_baseline=None, unit="", measurement_scope="", evidence_class="",
                   range_kind="", empirical_constraint=False, hypothetical_sensitivity_range=False,
                   independent_of_fitted_observations=None, parameter_mapping="", uncertainty="",
                   provenance_file="", provenance_sha256="", provenance_locator="", published_source="",
                   missing_evidence="", notes="")
        row.update(kw)
        row["provenance_sha256"] = hashes.get(row["provenance_file"], "")
        rows.append(row)

    add(evidence_id="E01_delta_human_marker_point", category="copying_bias", quantity="delta",
        model_role="b[S,W] cross-class S-over-W copying preference", value_low=0.176, value_high=0.18,
        median_or_baseline=0.178, unit="transmission-probability excess over 1/2",
        measurement_scope="human noncrossover converted SNP markers; marker-level transmission fraction 67.6-68%",
        evidence_class="empirical_external", range_kind="empirical_marker_estimate",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="delta = b[S,W] = P(GC allele transmitted at converted marker) - 1/2; q=1/2+delta for S-over-W copy choice. Marker-level proxy, not tract-event or within-class bias.",
        uncertainty="range from reported marker excess 0.676-0.68; CI sensitivity reported separately in E02",
        provenance_file=f"{S1}/stage1_parameter_ranges.tsv", provenance_locator="delta row (evidence_basis)",
        published_source="Williams et al. 2015 eLife 4:e04637; Halldorsson et al. 2016 Nat Genet 48:1377-1384 (references.bib)",
        missing_evidence="No independent event-level tract-resolved or cross-species transmission estimate; within-class persistent b_GC is unmeasured.",
        notes="Cross-class human marker proxy only; not a within-class or universal genome-wide rate.")
    add(evidence_id="E02_delta_human_CI_sensitivity", category="copying_bias", quantity="delta",
        model_role="b[S,W] sensitivity range", value_low=0.08, value_high=0.28, median_or_baseline=0.178,
        unit="transmission-probability excess", measurement_scope="human GC transmission 95% CI 58-78% converted to excess",
        evidence_class="empirical_external_uncertainty", range_kind="reported_CI_sensitivity",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="delta = q - 0.5 with q in 0.58-0.78 reported CI; used as sensitivity range, not primary point constraint",
        uncertainty="reported 95% CI", provenance_file=f"{S1}/stage1_parameter_ranges.tsv",
        provenance_locator="delta row", published_source="Williams et al. 2015; Halldorsson et al. 2016 (references.bib)",
        missing_evidence="Tract/event-level confidence interval and independent cross-species estimate not available.")
    add(evidence_id="E03_delta_avian_cross_class", category="copying_bias", quantity="delta",
        model_role="b[S,W] cross-class external check", value_low=0.09, value_high=0.09,
        median_or_baseline=0.09, unit="transmission-probability excess",
        measurement_scope="avian cross-class GC transmission 59% (cross-class only)",
        evidence_class="empirical_external_secondary", range_kind="external_cross_class_check",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="delta = 0.59 - 0.5 = 0.09; cross-class only, not within-class",
        uncertainty="single point cross-class proxy", provenance_file=f"{S1}/stage1_parameter_ranges.tsv",
        provenance_locator="delta row (avian 59% note)",
        published_source="Smeds et al. 2016 PLoS Genet 12:e1006044 doi:10.1371/journal.pgen.1006044 (documented in analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv); cross-class 59% transmission",
        missing_evidence="Avian cross-class event-level denominator and within-class persistent bias are not measured.")
    add(evidence_id="E04_U_human_marker_coverage", category="copying_conversion_coverage", quantity="U_aggregate_marker_coverage",
        model_role="human marker-level aggregate noncrossover conversion coverage per base per generation", value_low=7.0e-6,
        value_high=8.75e-6, median_or_baseline=7.875e-6, unit="per base per generation (aggregate across sites)",
        measurement_scope=("human marker-level noncrossover conversion estimates: Halldorsson 7.0e-6 derived from rate 7.0 SNP noncrossover conversions per megabase per generation (3,176 is the converted SNP marker observation count, not the rate; marker observations not tracts); "
                           "Narasimhan 8.75e-6 (autozygous exome segments in 3,222 individuals); aggregate per-base coverage across sampled sites, not coverage conditional on copying-affected sites"),
        evidence_class="empirical_external", range_kind="empirical_marker_endpoints_aggregate_coverage",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping=("Under equal site sampling and copying-affected fraction f_copy with background not copied, "
                           "U_aggregate = f_copy * U_component. E04 constrains aggregate marker-level coverage only; "
                           "it is NOT a direct constraint on component U_component unless f_copy is independently known (see E23)."),
        uncertainty="endpoint range across two studies with different event ascertainment and denominators; midpoint 7.875e-6 rounded to 7.87e-6 grid baseline",
        provenance_file=f"{S1}/stage1_parameter_ranges.tsv", provenance_locator="U row",
        published_source="Halldorsson et al. 2016 Nat Genet 48:1377-1384; Narasimhan et al. 2017 Nat Commun 8:303 (references.bib); supplement-content.typ lines 1378-1384",
        missing_evidence="No tract-resolved event coverage, no independent f_copy measurement, and no cross-species universal conversion rate; marker-level aggregate endpoints are not component coverage.",
        notes="Aggregate-coverage evidence, not component-coverage calibration. At headline combo49 f_copy=.45 and grid U=7.87e-6, implied aggregate coverage is 3.5415e-6, below 7.0e-6-8.75e-6.")
    add(evidence_id="E23_U_copying_component_unidentified", category="copying_conversion_coverage", quantity="U_component_copying_coverage",
        model_role="copying-component conversion coverage conditional on copying-affected sites", value_low=None, value_high=None,
        median_or_baseline=None, unit="per copying-affected base per generation",
        measurement_scope="not directly measured; must be inferred from aggregate marker coverage and independent f_copy under U_aggregate=f_copy*U_component",
        evidence_class="missing_evidence", range_kind="unmeasured_component_calibration",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=None,
        parameter_mapping=("U_component is the Stage2 copying-event budget per copying-affected site; E04 aggregate U_aggregate = f_copy*U_component. "
                           "For f_copy=.45, aggregate 7.0e-6-8.75e-6 implies U_component=15.56e-6-19.44e-6; conversely component 7.0e-6-8.75e-6 implies aggregate 3.15e-6-3.94e-6. Without independent f_copy, component calibration is unidentified."),
        uncertainty="depends inversely on unmeasured f_copy; no independent component measurement",
        provenance_file="supplement-content.typ", provenance_locator="supplement-content.typ lines 1378-1384; derived mixture mapping",
        published_source="Halldorsson et al. 2016; Narasimhan et al. 2017; mixture-denominator derivation in Stage 5",
        missing_evidence="Independent measurement of f_copy and/or component-level copying-event coverage; tract-resolved event counts.",
        notes="Diagnosed as unidentified rather than silently treating E04 as a direct constraint on copying-component U.")
    add(evidence_id="E24_williams2015_pedigree_conversion_rate", category="copying_conversion_coverage",
        quantity="U_aggregate_pedigree_meiosis", model_role="human pedigree NCO conversion-rate estimate per bp per meiosis; comparable-denominator aggregate-coverage sensitivity observation",
        value_low=5.9e-6, value_high=5.9e-6, median_or_baseline=5.9e-6,
        unit="per base per meiosis (reported); conditional comparable-denominator sensitivity treats as aggregate per generation",
        measurement_scope=("Williams et al. 2015 pedigree-based noncrossover conversion rate: 5.9e-6 per bp per meiosis from 34 three-generation pedigrees/98 meioses on SNP arrays; "
                           "observable heterozygous conversions corrected for tract length and heterozygosity; silent IBD-to-IBD conversions are not counted. "
                           "Denominator reconciliation: E04 Halldorsson has rate 7.0 SNP noncrossover conversions per megabase per generation (7.0e-6 per base per generation) from 3,176 converted SNP marker observations (3,176 is the observation count, not the rate; markers not tracts); "
                           "Narasimhan 8.75e-6 uses autozygous exome segments (3,222 individuals); per-meiosis vs per-generation and event ascertainment are not identical."),
        evidence_class="empirical_external_denominator_sensitivity", range_kind="empirical_pedigree_point_rate_conditional_denominator",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping=("Reported per bp per meiosis. Under the explicit comparable-denominator sensitivity assumption (one transmitting meiosis per generation, treated as aggregate coverage per bp per generation), "
                           "U_aggregate = f_copy * U_component gives required f_copy = U_aggregate / U_component = 5.9e-6 / U_component. "
                           "This is not a component-U measurement and is not averaged into E04 endpoints; treating 5.9e-6 as component U cannot reach E04 aggregate 7.0e-6 for f<=1."),
        uncertainty=("Point estimate; no confidence interval recorded in repository; per-meiosis vs per-generation denominator and SNP-array/heterozygosity/tract-length corrections differ from E04 studies; "
                     "true rate could be higher if silent IBD conversions are substantial (main.md lines 399-415)."),
        provenance_file="main.md", provenance_locator="main.md lines 163, 195, 393-415, 410 (Williams et al. 2015 conversion-rate estimates and denominator discussion)",
        published_source="Williams et al. 2015 eLife 4:e04637 (references.bib williams2015); main.md lines 163,195,393-415",
        missing_evidence="Published confidence interval/aspects and explicit per-generation denominator reconciliation; tract-resolved event counts; correction for silent IBD conversions.",
        notes=("Conditional comparable-denominator sensitivity evaluation: among 10,344 conservative empirical witnesses, 3,188 rows accommodate 5.9e-6 as aggregate coverage at f=5.9e-6/U_component "
               "(2,912 outside the 309-row E04 reported-coverage screen; 276 overlap; 1,523 calibrated delta-point rows). Applying general p_bg aggregate mutation mapping mu*[1-(1-f)(2p_bg-1)^2/3], 339 of 3,188 rows (141 calibrated-delta) fall below E05 lower and are explicitly classified unresolved_williams_mu_aggregate_below_E05_lower_scope. Conditional model-relative assessment only, not independent validation."))
    add(evidence_id="E26_palamara2015_ibd_tmrca_conversion_rate", category="copying_conversion_coverage",
        quantity="U_aggregate_ibd_tmrca_estimate", model_role="IBD-segment tMRCA-regression conversion-rate estimate ~6e-6 per bp per meiosis; consensus context and comparability assessment",
        value_low=6.0e-6, value_high=6.0e-6, median_or_baseline=6.0e-6,
        unit="per base per meiosis (approximate consensus estimate)",
        measurement_scope=("Palamara et al. 2015 tMRCA regression within IBD segments estimates ~6e-6 conversion events per bp per meiosis (main.md lines 359, 411, 605-616, 1075); "
                           "approximate consensus value, not a direct trace-resolved component-U measurement; no confidence interval/aspects tabulated in main.md."),
        evidence_class="empirical_external_consensus_assessment", range_kind="empirical_ibd_tmrca_approximate_point",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping=("Reported per bp per meiosis; denominator reconciliation follows E24's per-meiosis vs per-generation issue. Independence assessment: external published human estimate independent of Stage 1-4 fitted observations, "
                           "but NOT independent of the Williams/Halldorsson ~6e-6 human consensus in data/calibration scope (both human studies, overlapping correction assumptions, no cohort-independence audit in main.md). "
                           "Applicability: comparable-denominator aggregate-coverage sensitivity only; cannot constrain component U directly and is not an independent validation datum."),
        uncertainty="Approximate ~6e-6 consensus; no CI/aspects recorded in main.md; tMRCA-regression/IBD segment assumptions; shared human consensus limitations with Williams.",
        provenance_file="main.md", provenance_locator="main.md lines 359, 411, 605-616, 1075 (Palamara et al. 2015 estimate and method)",
        published_source="Palamara et al. 2015 American Journal of Human Genetics 97:546-558 (main.md reference 31)",
        missing_evidence="Primary-paper confidence interval, cohort-overlap/independence audit relative to Williams/Halldorsson, and explicit per-generation denominator reconciliation.",
        notes=("Recorded for completeness and consensus context; assessed as NOT independent of the Williams/Halldorsson human conversion consensus despite separate IBD tMRCA-regression method. "
               "Conditional 6e-6 comparable-denominator sensitivity accommodates 2,895 empirical-witness rows (2,617 outside the 309-row E04 screen; 278 overlap; 1,406 calibrated delta-point)."))
    add(evidence_id="E05_mu_clade_neutral", category="mutation_rate", quantity="mu",
        model_role="symmetric per-base mutation rate; rate mu/3 to each other base", value_low=3.2532279809856056e-9,
        value_high=1.17e-8, median_or_baseline=4.608702686559481e-9, unit="per base per generation",
        measurement_scope="clade neutral calibration table: fish 3.253e-9, birds 5.9105e-9, bird/fish geometric-mean baseline 4.6087e-9, mammals 7.97e-9, reptiles 1.17e-8",
        evidence_class="empirical_clade_calibration", range_kind="clade_neutral_calibration_range",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="mu = symmetric total per-base mutation rate; mutation to each other base mu/3; not the GC-changing mutation rate E06",
        uncertainty="range across clades in Stage 1 neutral calibration; baseline geometric mean of bird/fish; scenario normalization not species fit",
        provenance_file="analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv", provenance_locator="mutation_per_generation rows: Birds, Fish, Birds_and_Fish, Mammals, Reptiles",
        published_source="Birds/fish/baseline: DOI 10.1371/journal.pbio.3003799; Mammals/Reptiles: Bergeron et al. 2023 Nature doi:10.1038/s41586-023-05752-y (CIs: mammals 7.04e-9-8.9e-9, reptiles 5.34e-9-1.8e-8); recorded in stage1_neutral_calibration.tsv",
        missing_evidence="Clade calibration values have published DOI provenance in stage1_neutral_calibration.tsv; they remain clade-level proxies, not species-specific mutation estimates.",
        notes="Clade calibration range, not a species fit; keep separate from GC-changing rate E06.")
    add(evidence_id="E06_mu_GC_changing_human_context", category="mutation_rate", quantity="mu_GC_changing",
        model_role="assumed GC-to-AT mutation context sensitivity range (not empirical constraint and not symmetric mu)", value_low=0.72e-8, value_high=0.87e-8,
        median_or_baseline=0.795e-8, unit="per site per generation (assumed sensitivity range)",
        measurement_scope="assumed context sensitivity range: GC-to-AT mutation rate approximately 0.6 x (1.2-1.45)e-8 per site per generation, not a primary empirical measurement",
        evidence_class="assumed_context_sensitivity_not_empirical", range_kind="assumed_mutation_context_sensitivity",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=None,
        parameter_mapping="Assumed GC-changing mutation context sensitivity range, not symmetric mu and not directly the Stage 2 parameter; manuscript-content.typ line 915 explicitly states 'We assume a GC-to-AT mutation rate because the exome study measures total coding mutation per base per generation.'",
        uncertainty="Assumed range from supplement-content.typ lines 1403-1405; primary citation unresolved; not measured here",
        provenance_file="supplement-content.typ", provenance_locator="supplement-content.typ lines 1403-1405 (0.6 x 1.2-1.45e-8); assumption explicit in manuscript-content.typ line 915",
        published_source="Assumption stated in manuscript-content.typ line 915 and supplement-content.typ lines 1403-1405; primary citation unresolved in Stage 5 source files",
        missing_evidence="Primary empirical citation/measurement for the GC-to-AT range; not a symmetric-mutation estimate; no direct mapping to Stage 2 symmetric mu without mutation-spectrum assumptions; treated as an assumed sensitivity, not an empirical constraint.")
    add(evidence_id="E25_icelandic_de_novo_mutation_spectrum", category="mutation_spectrum", quantity="GC_class_changing_fraction",
        model_role="independent human de novo mutation-spectrum observation confronting the symmetric-mutation prediction of 2/3 GC-class-changing substitutions",
        value_low=0.8069, value_high=0.8424, median_or_baseline=0.8424,
        unit="fraction of single-base de novo substitutions changing GC class",
        measurement_scope=("Icelandic de novo mutation release: 520,763 of 618,192 single-base substitutions (84.24%) changed GC class; "
                           "excluding CpG-to-TpG category, 407,157 of 504,586 (80.69%)."),
        evidence_class="empirical_external_independent_observation", range_kind="independent_mutation_spectrum_fractions",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping=("Under the Stage 2 symmetric mutation model (equal rate to each of the three other bases), the expected GC-class-changing fraction is 2/3 = 66.67%. "
                           "Observed human de novo fractions 80.69-84.24% exceed 66.67%, demonstrating asymmetric/context mutation spectrum; this is not a direct Stage 2 mu estimate and standing diversity also depends on population history and site comparison."),
        uncertainty="Counts have no CI computed in source; CpG-to-TpG context and mutation-spectrum composition; de novo human substitutions vs clade neutral calibration/standing diversity.",
        provenance_file="analysis/passenger/passenger_check.py",
        provenance_locator="analysis/passenger/passenger_check.py lines 93-99: reads DNMs/dnms.tsv from pinned Pálsson release, restricts SNVs to ACGT Ref/Alt differences, computes GC-class-changing w.ws.mean(); release pinned in supplement-content.typ lines 480-522",
        published_source="Pálsson et al. 2025 Nature 639:700-707 doi:10.1038/s41586-024-08450-5; pinned public Icelandic pedigree release github.com/DecodeGenetics/PalssonEtAl_Nature_2024 tree eb30d9114012a17710d1d5f0e8088de97466316d (data/DNMs/dnms.tsv); calculation passenger_check.py lines 93-99; release pin supplement-content.typ lines 480-522",
        missing_evidence="Per-class/context mutation rates mapped to the Stage 2 symmetric model, clade-comparable mutation spectra, and confidence intervals; primary mutation data are from the pinned Pálsson release and calculation is in passenger_check.py lines 93-99.",
        notes="Confronts symmetric component prediction 66.67% and calibrated-mixture prediction 57.14-59.55% (267 E04/E05-compatible configs; P15): 84.24% overall and 80.69% excluding CpG-to-TpG both exceed them; context/spectrum asymmetry (E06) means Stage 2 symmetric mu is a clade-calibrated proxy, not a literal human mutation spectrum.")
    add(evidence_id="E07_g_within_class_bias", category="within_class_copying_bias", quantity="g",
        model_role="persistent within-S copying bias |b[G,C]|", value_low=0.0, value_high=0.5,
        median_or_baseline=0.05, unit="transmission-probability excess",
        measurement_scope="no direct germline/population estimate; exploratory model range and scenarios g=0.014,0.05,0.178; 0.5 physical admissibility bound",
        evidence_class="hypothetical_sensitivity", range_kind="model_scenario_and_admissibility",
        empirical_constraint=False, hypothetical_sensitivity_range=True, independent_of_fitted_observations=None,
        parameter_mapping="b[G,C] = g*sigma(t), shared symmetric sign flips lambda; required static high-census threshold g_cap=0.013510013 at baseline",
        uncertainty="unmeasured; scenario grid only", provenance_file=f"{S1}/stage1_parameter_ranges.tsv",
        provenance_locator="g row; stage1_testable_predictions.tsv P1",
        published_source="No direct persistent germline/population measurement in repository",
        missing_evidence="Direct reciprocal-orientation/generation-persistent b_GC transmission assay with adequate power (Stage 1 P1: n=11738 balanced transmissions for 80% power); no population-level persistent estimate.",
        notes="Exploratory/hypothetical; required magnitude ~0.013 is ~1.3% transmission excess and empirically unsupported.")
    add(evidence_id="E08_lambda_shared_sign_flip", category="switching_rate", quantity="lambda",
        model_role="shared symmetric sign-flip rate per generation", value_low=0.0, value_high=None,
        median_or_baseline=2.22411117097e-9, unit="per generation",
        measurement_scope="no direct measurement; model-derived root scales for g=.05/.178 and half-root baseline; 2Ugp is model-derived not empirical bound",
        evidence_class="hypothetical_sensitivity", range_kind="model_scenario_sensitivity",
        empirical_constraint=False, hypothetical_sensitivity_range=True, independent_of_fitted_observations=None,
        parameter_mapping="shared symmetric sign-flip rate lambda; dimensionless rho=lambda/(U*g*p*) in Stage 1/6; no independent estimate",
        uncertainty="exploratory; switching roots depend on g", provenance_file=f"{S1}/stage1_parameter_ranges.tsv",
        provenance_locator="lambda row",
        published_source="No direct measurement in repository",
        missing_evidence="Direct persistent/sign-reversal transmission-passage or pedigree/tetrad measurement of within-class preference turnover.")
    add(evidence_id="E09_f_copy_mixture_fraction", category="focal_mixture", quantity="f_copy",
        model_role="copying-affected fraction in Stage 3 mixture model", value_low=None, value_high=None,
        median_or_baseline=None, unit="fraction", measurement_scope="free mixture parameter constrained only by model T/beta and empirical GC bounds",
        evidence_class="missing_evidence", range_kind="unmeasured_model_free_parameter",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=None,
        parameter_mapping="f_copy is the Stage 3 mixture weight f in f*T_copy+(1-f)*T_bg; NOT the Stage 4 focal fraction f_focal",
        uncertainty="feasible interval computed in Stage5 joint table", provenance_file=f"{S3}/stage3_model_summary.json",
        provenance_locator="Stage 3 mixture formulation; stage3_case_requirements.tsv",
        published_source="Model parameter, not empirically measured",
        missing_evidence="Independent measurement of copying-affected site fraction and covariance with census/GC/masks.")
    add(evidence_id="E10_f_focal_fraction", category="focal_annotation", quantity="f_focal",
        model_role="focal fraction in Stage 4 decomposition E=f_focal*p_f+(1-f_focal)*P", value_low=None, value_high=None,
        median_or_baseline=None, unit="fraction", measurement_scope="no independent per-site focal annotation; Stage 4 partial-identification only",
        evidence_class="missing_evidence", range_kind="unmeasured_nonidentifiable",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=None,
        parameter_mapping="f_focal = focal fraction; cannot be inferred from aggregate matched-core GC; distinct from Stage 3 f_copy",
        uncertainty="partial-identification interval conditional on f_focal", provenance_file=f"{S4}/stage4_focal_bounds.json",
        provenance_locator="focal_bounds.json missing_data / grid_rows",
        published_source="No independent focal annotation in repository",
        missing_evidence="Independent per-site focal copying/dispatching annotation or independently measured focal fraction plus nonfocal composition.")
    add(evidence_id="E11_p_f_focal_GC", category="focal_annotation", quantity="p_f_focal",
        model_role="focal-site GC composition in Stage 4 decomposition", value_low=None, value_high=None,
        median_or_baseline=None, unit="GC fraction", measurement_scope="no independent focal-site composition; aggregate matched-core GC cannot identify it",
        evidence_class="missing_evidence", range_kind="unmeasured_nonidentifiable",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=None,
        parameter_mapping="p_f_focal is focal-site GC fraction; partial identification only, not equal to aggregate envelope or p_bg",
        uncertainty="partial-identification interval conditional on f_focal and nonfocal P", provenance_file=f"{S4}/stage4_focal_bounds.json",
        provenance_locator="focal_bounds.json missing_data / grid_rows",
        published_source="No independent focal composition in repository",
        missing_evidence="Independent per-site focal GC annotation; do not infer focal annotations from aggregate composition.")
    wg = [float(x) for x in bsum["whole_genome_envelope"]]
    add(evidence_id="E12_P_nonfocal_whole_genome_GC", category="nonfocal_GC", quantity="P_nonfocal_whole_genome",
        model_role="measured whole-genome GC envelope used as nonfocal/aggregate composition proxy", value_low=wg[0], value_high=wg[1],
        median_or_baseline=0.5*(wg[0]+wg[1]), unit="GC fraction",
        measurement_scope="whole-genome assembly GC over 89 species (frozen GC survey); aggregate species envelope",
        evidence_class="empirical_aggregate_observation", range_kind="empirical_aggregate_envelope",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="observed whole-genome GC range; used in Stage 4 focal partial identification as nonfocal P only under explicit composition decomposition; NOT the background model parameter p_bg and NOT focal annotation",
        uncertainty="cross-species envelope; genome assembly/GC rounding ±0.0000005 per Stage 3 bounds", provenance_file=f"{S3}/stage3_bounds_summary.json",
        provenance_locator="whole_genome_envelope; Stage 2 empirical GC source tables",
        published_source="VGP assembled genomes / Stage 3 bounds summary (Stage 2 empirical_gc provenance)",
        missing_evidence="No independent per-site focal/nonfocal decomposition; aggregate whole-genome GC does not measure p_bg.",
        notes="Measured aggregate composition, not background model parameter p_bg.")
    rep = [float(x) for x in bsum["representative_site_set_envelope"]]
    add(evidence_id="E13_P_representative_matched_core_GC", category="matched_core_GC", quantity="P_representative_matched_core",
        model_role="representative 28-site-set matched-core GC envelope used as empirical aggregate envelope", value_low=rep[0], value_high=rep[1],
        median_or_baseline=0.5*(rep[0]+rep[1]), unit="GC fraction",
        measurement_scope="28 representative named site-set envelopes (non-sparse matched-core species/directions)",
        evidence_class="empirical_aggregate_observation", range_kind="empirical_aggregate_envelope",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="matched-core aggregate GC envelope; empirical aggregate constraint for Stage5 representative-envelope feasibility; NOT p_copy focal composition or p_bg",
        uncertainty="site-set envelope across 28 representative groups; matched-site callable weights from Stage 3", provenance_file=f"{S3}/stage3_bounds_summary.json",
        provenance_locator="representative_site_set_envelope; representative_site_set_envelopes (28 keys); Stage 3 matched tables",
        published_source="VGP matched-site assay Stage 3 (analysis/biological_plateau_stage3)",
        missing_evidence="No focal annotation; aggregate envelope only; unmatched residual per-site coordinates remain.")
    allr = [float(x) for x in bsum["matched_empirical_envelope_union"]]
    add(evidence_id="E14_P_all_recovered_GC", category="matched_core_GC", quantity="P_all_recovered",
        model_role="all-recovered 36-site-set GC envelope including sparse coordinate-only groups", value_low=allr[0], value_high=allr[1],
        median_or_baseline=0.5*(allr[0]+allr[1]), unit="GC fraction",
        measurement_scope="all-recovered union including 8 extra coordinate-only directional/species group envelopes; extreme 0.843373 from 83-base Pelecanus crispus target observation",
        evidence_class="empirical_aggregate_observation", range_kind="empirical_aggregate_envelope",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="conservative all-recovered aggregate GC envelope; empirical constraint for all-recovered feasibility; NOT focal composition or p_bg",
        uncertainty="sparse-subset extreme supported by only 83 bases; representative envelope differs; both reported", provenance_file=f"{S3}/stage3_bounds_summary.json",
        provenance_locator="matched_empirical_envelope_union; site_set_envelopes (36 keys); stage4_site_set_summary.json",
        published_source="VGP matched-site assay Stage 3 / Stage 4 sparse sensitivity",
        missing_evidence="Unmatched-residual per-site coordinates (7,607,199,763 bases) and sparse-subset composition; no focal annotation.")
    sa = sc["primary_matched_empirical"]; sr = sc["representative_matched_empirical"]
    add(evidence_id="E15a_background_suppression_all_recovered", category="background_suppression", quantity="suppression_factor_all_recovered",
        model_role="model-derived scaled-neutral suppression factor at fixed p_bg=0", value_low=sa["suppression_range"][0], value_high=sa["suppression_range"][1],
        median_or_baseline=sa["suppression_median"], unit="fold suppression (model-derived)",
        measurement_scope="Stage 3 scaled-neutral LP at fixed p_bg=0, all-recovered envelope; positive-scale cases 513/608, s_max <=0.069018",
        evidence_class="model_derived_not_empirical", range_kind="model_derived_range",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=False,
        parameter_mapping="suppression factor = s^{-1} at fixed p_bg=0 in Stage 3 scaled-neutral LP; background model parameter-dependent, not an observed suppression",
        uncertainty="model-derived across 608 cases; p_bg=0 scope only; does not exclude p_bg>0 mixtures", provenance_file=f"{S3}/stage3_scaled_neutral_summary.json",
        provenance_locator="primary_matched_empirical.suppression_range/median; positive_feasible_n/s001_n/s1_n/infeasible_n",
        published_source="Stage 3 scaled-neutral LP",
        missing_evidence="No independent empirical measurement of background diversity suppression or persistence; no assay separating background suppression from demographic/linked effects.",
        notes="Model-derived sensitivity range at p_bg=0; not empirical calibration. Stage 5 joint feasibility assesses scaled-neutral backgrounds s<1 as uncalibrated alternatives (s=0.1,0.01,0.001); no independent empirical estimate of s exists.")
    add(evidence_id="E15b_background_suppression_representative", category="background_suppression", quantity="suppression_factor_representative",
        model_role="model-derived scaled-neutral suppression factor at fixed p_bg=0", value_low=sr["suppression_range"][0], value_high=sr["suppression_range"][1],
        median_or_baseline=sr["suppression_median"], unit="fold suppression (model-derived)",
        measurement_scope="Stage 3 scaled-neutral LP at fixed p_bg=0, representative envelope; positive-scale cases 506/608, s_max <=0.019776",
        evidence_class="model_derived_not_empirical", range_kind="model_derived_range",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=False,
        parameter_mapping="suppression factor = s^{-1} at fixed p_bg=0; representative envelope; model parameter-dependent, not observed",
        uncertainty="model-derived; p_bg=0 scope only", provenance_file=f"{S3}/stage3_scaled_neutral_summary.json",
        provenance_locator="representative_matched_empirical.suppression_range/median",
        published_source="Stage 3 scaled-neutral LP",
        missing_evidence="No independent empirical suppression measurement or estimate of suppression scale s.",
        notes="Model-derived at p_bg=0 only; s<1 alternatives in joint feasibility are uncalibrated sensitivity mappings, not empirical calibration.")
    add(evidence_id="E16_p_bg_background_parameter", category="background_model_parameter", quantity="p_bg",
        model_role="mutation-only background composition model parameter in Stage 2/3 mixture", value_low=0.0, value_high=1.0,
        median_or_baseline=0.0, unit="GC fraction",
        measurement_scope="model parameter domain [0,1]; audited Stage 3 optimum p_bg=0; symmetric p_bg=0.5 and measured-GC-envelope values tested only as labelled alternatives",
        evidence_class="model_parameter_policy", range_kind="model_parameter_domain_and_sensitivity",
        empirical_constraint=False, hypothetical_sensitivity_range=True, independent_of_fitted_observations=None,
        parameter_mapping="p_bg is the mutation-only background composition parameter; NOT equal to measured nonfocal GC P; Stage5 alternatives mapping p_bg to measured P values are sensitivity assumptions, not independent calibration",
        uncertainty="no independent p_bg measurement; Stage 3 continuous search selects p_bg=0 for all feasible baseline cases",
        provenance_file=f"{S3}/stage3_model_summary.json", provenance_locator="asym_pbg_values; asym_pbg_method; stage3_case_requirements.tsv",
        published_source="Stage 3 model parameter optimization; no empirical measurement",
        missing_evidence="Direct background-component composition measurement or joint decomposition of aggregate GC into copy/background components.")
    add(evidence_id="E17_screened_aggregate_diversity_context", category="aggregate_diversity_context", quantity="pi_total_screened_species",
        model_role="benchmark-compatible empirical diversity context, not a model fit", value_low=float(scr.pi_total_min), value_high=float(scr.pi_total_max),
        median_or_baseline=float(scr.pi_total_median), unit="pairwise diversity",
        measurement_scope=f"{int(scr.n_rows)} screened census-bearing species, {int(scr.n_rows)}/{int(scr.n_rows)} below 0.01643; {int(scr.target_range_n)}/{int(scr.target_range_n)} target census range below cap",
        evidence_class="empirical_aggregate_context_not_independent_of_benchmark", range_kind="empirical_aggregate_context",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=False,
        parameter_mapping="species-level core-masked pi_total context from figure_data_species.tsv; not a joint species-level model fit or direct copying measurement",
        uncertainty="species distribution; benchmark-compatible mask; not a causal test", provenance_file=f"{S1}/stage1_aggregate_observations.tsv",
        provenance_locator="screened_census_species and screened_target_census_range rows",
        published_source="results/vgp500/v1/swdef_audit/figure_data_species.tsv (SHA-256 in Stage 1 aggregate observations)",
        missing_evidence="Independent focal copying assays and species-specific demographic/recombination covariates; aggregate context cannot validate the copying parameters. Its maximum contributes to the ceiling benchmark, so it is not an independent test of that benchmark.",
        notes="Not independent of the ceiling-benchmark construction: the screened maximum supplies the benchmark ceiling; reported only as context, not as independent validation.")
    add(evidence_id="E18_unmatched_residual_coordinate_limitation", category="measurement_limitation", quantity="unmatched_exact_core_bases",
        model_role="unmatched residual exact-core bases after shared/coordinate recovery", value_low=float(s4res["scopes"][0]["unmatched_residual_callable"]),
        value_high=float(s4res["scopes"][0]["unmatched_residual_callable"]),
        median_or_baseline=float(s4res["scopes"][0]["unmatched_residual_callable"]), unit="bases",
        measurement_scope="all-187 residual exact-core unmatched at base-pair level; 79 informative per-direction overlap bounds; frozen scope 7,534,432,461 bases / 177 available directions",
        evidence_class="measurement_limitation", range_kind="missing_per_site_identity",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=None,
        parameter_mapping="preserve limitation: per-base target/query coordinates unavailable for unmatched residual; direct GC/pi and overlap bounds only",
        uncertainty="per-direction overlap bounds; direct values inside bounds", provenance_file=f"{S4}/stage4_residual_bounds.json",
        provenance_locator="scopes[0].unmatched_residual_callable; stage3_residual_summary.json",
        published_source="Stage 3/4 residual exact-core accounting",
        missing_evidence="Complete cross-branch coordinate/mask crosswalk with per-base target/query coordinates for 7,607,199,763 unmatched bases.")
    add(evidence_id="E19_empirical_census_endpoint", category="census_sampling", quantity="Nc_endpoint",
        model_role="exact empirical census endpoint included in dense analysis grid", value_low=float(endpoint_nc), value_high=float(endpoint_nc),
        median_or_baseline=float(endpoint_nc), unit="census individuals",
        measurement_scope=("maximum census in the 89-species frozen GC matched subset (Passer domesticus, 1,618,744,682); "
                           "endpoint of the Stage 3 empirical-census mask/grid; NOT the global maximum among screened diversity "
                           f"observations ({screened_exceed} screened species exceed it; max {screened_max:.6g})"),
        evidence_class="empirical_design_anchor", range_kind="empirical_census_anchor_frozen_GC_subset",
        empirical_constraint=True, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="Nc evaluation anchor from the frozen 89-species GC subset; included as explicit 4002nd dense grid point (log10=9.209178354657)",
        uncertainty="census estimate uncertainty not propagated in model-requirements grid",
        provenance_file=f"{S3}/stage3_model_summary.json", provenance_locator="empirical_census_endpoint_nc/log10/grid points; frozen matched species max; screened species max",
        published_source="Stage 3 empirical census endpoint (frozen GC subset) and Stage 1 aggregate observations (screened diversity context)",
        missing_evidence="Census uncertainty per species not propagated here; scope is the frozen GC subset, not the global empirical maximum (seven screened species exceed it).",
        notes=f"Frozen GC subset endpoint; {screened_exceed} screened diversity observations exceed it (max {screened_max:.6g}).")
    add(evidence_id="E20_observed_GC_envelope_source", category="nonfocal_GC", quantity="P_observed_GC_context",
        model_role="context bridge for representative/all-recovered/whole-genome GC envelopes", value_low=wg[0], value_high=wg[1],
        median_or_baseline=0.5*(wg[0]+wg[1]), unit="GC fraction",
        measurement_scope="whole-genome GC envelope [0.38631,0.457133]; representative and all-recovered matched-site envelopes are alternative aggregate observations (E12-E14)",
        evidence_class="empirical_aggregate_observation", range_kind="empirical_aggregate_envelope",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="observed aggregate GC context; do not equate to p_bg or focal composition without an explicit mixture mapping",
        uncertainty="cross-species envelope", provenance_file=f"{S3}/stage3_bounds_summary.json",
        provenance_locator="whole_genome_envelope; direct matched envelopes",
        published_source="VGP genome GC / Stage 3 bounds",
        missing_evidence="No per-site focal/nonfocal decomposition or independent background parameter estimate.")

    add(evidence_id="E21_schweiger2026_sperm_converted_SNP_GC_bias", category="copying_bias", quantity="delta_sperm_converted_SNP",
        model_role="independent human sperm converted-SNP cross-class S-over-W bias observation", value_low=0.084,
        value_high=0.130, median_or_baseline=0.107, unit="transmission-probability excess (delta=q-0.5)",
        measurement_scope=("human sperm noncrossovers: 60.7% GC transmission among 1,815 converted SNPs in 1,692 NCOs from 15 sperm samples/13 donors; "
                           "95% CI 58.4-63.0% -> delta=0.107 [0.084,0.130]; multi-SNP tract subset 62.3% (n=218 converted SNPs, CI55.7-68.6%); "
                           "DSB-PRDM9 motif overlap 65.7% (n=841, CI62.4-68.9%); blood NCOs 44.4% (CI40.9-47.9%)"),
        evidence_class="empirical_external_independent_observation", range_kind="independent_marker_observation_CI",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping=("delta = GC transmission fraction - 0.5; converted-SNP marker-level cross-class observation, not whole-tract copying probability; "
                           "compare with calibrated human marker point range 0.176-0.18 and CI sensitivity 0.08-0.28"),
        uncertainty="95% CI 58.4-63.0% transmission; multiple converted SNPs per NCO and sperm/blood ascertainment",
        provenance_file="supplement-content.typ", provenance_locator="supplement-content.typ lines 576-598 (Schweiger et al. 2026 table)",
        published_source="Schweiger et al. 2026 Nature doi:10.1038/s41586-026-10901-0 (references.bib schweiger2026)",
        missing_evidence="Event-level whole-tract copying probability, non-human/cross-species replication, and direct persistent within-class b_GC/b_AT measurement.",
        notes="Independent human sperm converted-SNP observation: sign positive, delta 0.107 lower than calibrated human marker point 0.178 (q67.8% outside CI58.4-63.0%), within broad CI sensitivity 0.08-0.28; marker-level vs event-level and sperm vs pedigree ascertainment limitations; does not measure within-class bias.")
    add(evidence_id="E22_palsson2025_icelandic_pedigree_cotransmission", category="copying_bias", quantity="S_linked_passenger_cotransmission",
        model_role="conditional S-linked passenger co-transmission observation within converted two-marker noncrossovers", value_low=0.578,
        value_high=0.668, median_or_baseline=286.0/459.0, unit="conditional co-transmission probability",
        measurement_scope=("Icelandic pedigree public release (Palsson et al. 2025): 459 noncrossovers converting two SNPs (one W/S and one A/T or C/G); "
                           "S-linked allele transmitted 286/459=62.3% (approximately 95% clustered-by-proband CI57.8-66.8%); A/T counts 51/79 and 25/66; "
                           "C/G counts 103/158 and 65/156; 33 three-SNP events, center follows S flanks 20/33 (60.6%, Wilson43.7-75.3%); interior marker 17/38"),
        evidence_class="empirical_external_conditional_observation", range_kind="conditional_cotransmission_CI",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping=("Conditional co-transmission at a GC-conserving marker when both markers converted from same source: copying S-linked passenger equals copying S; "
                           "observed excess 0.123 is conditional co-transmission, not a direct unselected copying-preference delta and not within-class bias"),
        uncertainty="clustered-by-proband approximate CI57.8-66.8%; small event count; co-copying ascertainment; possible Icelandic cohort overlap with calibration-pedigree population",
        provenance_file="supplement-content.typ", provenance_locator="supplement-content.typ lines 481-522 (Icelandic pedigree conditional co-transmission)",
        published_source="Palsson et al. 2025 Nature 639:700-707 doi:10.1038/s41586-024-08450-5; pinned data release github.com/DecodeGenetics/PalssonEtAl_Nature_2024 (references.bib palsson2025)",
        missing_evidence="Unselected event-level directional transmission estimate, direct within-class b_GC/b_AT, and cohort-overlap audit relative to human calibration pedigrees.",
        notes="Evaluated as conditional co-transmission against delta=0.178 (q67.8%) and CI sensitivity; 62.3% is lower than point calibration, CI excludes 67.8% slightly, within broad sensitivity 0.08-0.28; recorded limitations prevent treating as a clean independent direct bias test.")
    add(evidence_id="E20_experimental_within_class_repair_evidence", category="within_class_copying_bias", quantity="mismatch_identity_repair_direction",
        model_role="qualitative evidence for candidate |b_AT| or |b_GC| identity-dependent repair, not directional persistent transmission", value_low=None, value_high=None,
        median_or_baseline=None, unit="qualitative/multiple assay-specific effect sizes",
        measurement_scope="yeast HIS4 PMS/heteroduplex repair, mammalian viral mismatch correction and DNA thermodynamics; e.g. C/C inefficient vs G/G (Detloff1991), C.C/G.G physical asymmetry (Lichten1990), Stahl2016 opposing DSB/MMR disparities, Allawi/SantaLucia context thermodynamics",
        evidence_class="empirical_external_limited", range_kind="qualitative_experimental_evidence",
        empirical_constraint=False, hypothetical_sensitivity_range=False, independent_of_fitted_observations=True,
        parameter_mapping="supports physical plausibility of identity-dependent repair/thermodynamics but does NOT establish directional persistent copying preference b_AT or b_GC magnitude/sign",
        uncertainty="assay/locus/system-specific; Stahl2016 Table1 vs Table4 disparity reverses direction with genetic background; no population persistence",
        provenance_file="analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv", provenance_locator="detloff1991; lichten1990; brown1988/1989; stahl2016; allawi1998/1999; smeds2016 rows",
        published_source="Detloff et al.1991 doi:10.1128/mcb.11.2.737-745; Lichten et al.1990 doi:10.1073/pnas.87.19.7653; Stahl et al.2016 doi:10.1534/genetics.116.191635; Brown & Jiricny1988 doi:10.1016/S0092-8674(88)80015-1; Allawi & SantaLucia1998 doi:10.1021/bi9724873",
        missing_evidence="No direct population/germline persistent directional within-class transmission estimate |b_AT| or |b_GC| of required magnitude ~0.013; conversion disparity mixes DSB and MMR components and may reverse.",
        notes="Moderate evidence for mismatch-identity/context repair asymmetry; not a calibrated directional copying parameter.")

    # IDs are assigned in list order above.
    for i, r in enumerate(rows, 1):
        if not r["evidence_id"]:
            r["evidence_id"] = f"E{i:02d}"
    cols = ["evidence_id", "category", "quantity", "model_role", "value_low", "value_high",
            "median_or_baseline", "unit", "measurement_scope", "evidence_class", "range_kind",
            "empirical_constraint", "hypothetical_sensitivity_range", "independent_of_fitted_observations",
            "parameter_mapping", "uncertainty", "provenance_file", "provenance_sha256",
            "provenance_locator", "published_source", "missing_evidence", "notes"]
    rdf = pd.DataFrame(rows)[cols]
    rdf.to_csv(os.path.join(S5, "stage5_evidence_register.tsv"), sep="\t", index=False)
    write_json(os.path.join(S5, "stage5_evidence_register.json"), dict(
        evidence_count=len(rows), columns=cols, evidence_classes=sorted(rdf.evidence_class.unique().tolist()),
        evidence_rows=rows,
        summary=dict(
            empirical_constraint_rows=int(rdf.empirical_constraint.sum()),
            hypothetical_sensitivity_rows=int(rdf.hypothetical_sensitivity_range.sum()),
            model_derived_rows=int((rdf.evidence_class == "model_derived_not_empirical").sum()),
            missing_evidence_rows=int((rdf.evidence_class == "missing_evidence").sum()),
            parameter_measurements_present=sorted(set(rdf.quantity.tolist())))))

    # Calibration summary table (human-readable machine-readable parameter map)
    cal = [
        dict(parameter="delta", symbol="delta", baseline=0.178, empirical_low=0.176, empirical_high=0.18,
             empirical_range_kind="human marker point range; CI sensitivity 0.08-0.28", hypothetical_low=None, hypothetical_high=None,
             evidence_status="empirical cross-class human marker proxy; independent sperm/E21 and Icelandic conditional E22 observations also recorded", evidence_ids="E01;E02;E03;E21;E22",
             used_in_stage5="parameter grid range check; cross-class proxy only"),
        dict(parameter="U", symbol="U", baseline=7.87e-6, empirical_low=7.0e-6, empirical_high=8.75e-6,
             empirical_range_kind="human marker-level aggregate conversion coverage; component U unidentified without f_copy mapping", hypothetical_low=None, hypothetical_high=None,
             evidence_status="empirical aggregate marker coverage; component calibration unidentified (E23); Williams 5.9e-6 per-meiosis point enters comparable-denominator sensitivity only (E24); Palamara ~6e-6 recorded as non-independent consensus assessment (E26)", evidence_ids="E04;E23;E24;E26",
             used_in_stage5="mixture-denominator mapping test; not treated as direct copying-component constraint"),
        dict(parameter="mu", symbol="mu", baseline=4.608702686559481e-9, empirical_low=3.2532279809856056e-9, empirical_high=1.17e-8,
             empirical_range_kind="clade neutral calibration range", hypothetical_low=None, hypothetical_high=None,
             evidence_status="clade calibration; primary clade citations not in Stage 1 table; independent human mutation spectrum 80.69-84.24% vs symmetric 66.67% recorded (E25); E06 GC-to-AT context range is an explicit assumption in manuscript-content.typ line 915, not empirical", evidence_ids="E05;E06;E25",
             used_in_stage5="parameter grid range check; keep separate from GC-changing rate"),
        dict(parameter="g", symbol="g", baseline=0.05, empirical_low=None, empirical_high=None,
             empirical_range_kind="none", hypothetical_low=0.0, hypothetical_high=0.5,
             evidence_status="hypothetical/exploratory; no direct persistent within-class estimate (qualitative repair evidence E20 only)", evidence_ids="E07;E20",
             used_in_stage5="scenario g=.014,.05,.178 retained as hypothetical sensitivity; not empirical calibration"),
        dict(parameter="lambda", symbol="lambda", baseline=2.22411117097e-9, empirical_low=None, empirical_high=None,
             empirical_range_kind="none", hypothetical_low=0.0, hypothetical_high=None,
             evidence_status="hypothetical/model-derived root scale; no direct measurement", evidence_ids="E08",
             used_in_stage5="scenario switching definitions; no biological validation"),
        dict(parameter="f_copy", symbol="f_copy", baseline=None, empirical_low=None, empirical_high=None,
             empirical_range_kind="none", hypothetical_low=0.0, hypothetical_high=1.0,
             evidence_status="unmeasured mixture parameter; free interval solved in joint feasibility", evidence_ids="E09",
             used_in_stage5="feasible interval per case; not focal fraction"),
        dict(parameter="f_focal", symbol="f_focal", baseline=None, empirical_low=None, empirical_high=None,
             empirical_range_kind="none", hypothetical_low=None, hypothetical_high=None,
             evidence_status="unmeasured; Stage 4 partial identification only", evidence_ids="E10;E11",
             used_in_stage5="focal boundary equality and nonidentifiability tests; not inferred from aggregate"),
        dict(parameter="p_f", symbol="p_f", baseline=None, empirical_low=None, empirical_high=None,
             empirical_range_kind="none", hypothetical_low=None, hypothetical_high=None,
             evidence_status="unmeasured focal GC; cannot infer from aggregate matched-core GC", evidence_ids="E11",
             used_in_stage5="partial interval only"),
        dict(parameter="P_nonfocal", symbol="P_nonfocal", baseline=0.4217215, empirical_low=0.38631, empirical_high=0.457133,
             empirical_range_kind="whole-genome assembly aggregate envelope", hypothetical_low=None, hypothetical_high=None,
             evidence_status="measured aggregate GC; mapping to nonfocal component only under decomposition assumption", evidence_ids="E12;E20",
             used_in_stage5="constrained vs unconstrained nonfocal focal tests"),
        dict(parameter="p_bg", symbol="p_bg", baseline=0.0, empirical_low=None, empirical_high=None,
             empirical_range_kind="none (model parameter; alternatives sensitivity only)", hypothetical_low=0.0, hypothetical_high=1.0,
             evidence_status="model parameter; p_bg=0 audited baseline; measured-GC alternatives are sensitivity assumptions", evidence_ids="E16;E12;E13;E14",
             used_in_stage5="joint feasibility p_bg sweep"),
        dict(parameter="background_suppression", symbol="suppression_factor", baseline=30.4546098529042, empirical_low=None, empirical_high=None,
             empirical_range_kind="model-derived range 14.49-4911.64 all recovered; 50.57-31418.77 representative", hypothetical_low=None, hypothetical_high=None,
             evidence_status="model-derived at fixed p_bg=0; no independent empirical measurement", evidence_ids="E15a;E15b",
             used_in_stage5="reported model-relative context; no empirical validation"),
    ]
    cdf = pd.DataFrame(cal)
    cdf.to_csv(os.path.join(S5, "stage5_calibration_summary.tsv"), sep="\t", index=False)
    write_json(os.path.join(S5, "stage5_calibration_summary.json"), dict(
        parameter_rows=cal,
        summary="Empirical constraints (delta,U,mu,P envelopes) are separated from hypothetical sensitivity ranges (g,lambda,p_bg alternatives) and missing quantities (focal fraction/GC, f_copy, f_focal, direct suppression)."))
    print(json.dumps(dict(evidence_rows=len(rows), source_files=len(hashes),
                          empirical_constraint_rows=int(rdf.empirical_constraint.sum()),
                          hypothetical_sensitivity_rows=int(rdf.hypothetical_sensitivity_range.sum()),
                          calibration_rows=len(cal)), indent=2))

if __name__ == "__main__":
    main()
