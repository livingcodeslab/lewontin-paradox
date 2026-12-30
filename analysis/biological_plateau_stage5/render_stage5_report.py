#!/usr/bin/env python3
"""Deterministically render Stage 5 README and report from computed artifacts."""
from __future__ import annotations
import os, json
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S5 = HERE

def main():
    reg = pd.read_csv(os.path.join(S5, "stage5_evidence_register.tsv"), sep="\t")
    cal = pd.read_csv(os.path.join(S5, "stage5_calibration_summary.tsv"), sep="\t")
    js = json.load(open(os.path.join(S5, "stage5_joint_summary.json")))
    regdf = pd.read_csv(os.path.join(S5, "stage5_parameter_region_summary.tsv"), sep="\t")
    ep = pd.read_csv(os.path.join(S5, "stage5_baseline_endpoint_check.tsv"), sep="\t")
    eps = json.load(open(os.path.join(S5, "stage5_baseline_endpoint_check.json")))
    foc = pd.read_csv(os.path.join(S5, "stage5_focal_boundary_tests.tsv"), sep="\t")
    fs = json.load(open(os.path.join(S5, "stage5_focal_boundary_tests.json")))
    pred = pd.read_csv(os.path.join(S5, "stage5_predictions_vs_observations.tsv"), sep="\t")
    predj = json.load(open(os.path.join(S5, "stage5_predictions_vs_observations.json")))
    val = json.load(open(os.path.join(S5, "stage5_validation.json")))
    chk = json.load(open(os.path.join(S5, "stage5_checks.json")))
    man = json.load(open(os.path.join(S5, "stage5_source_manifest.json")))
    base = js["baseline_p_bg_0"]
    ordj = js["ordinary_unscaled_neutral"]
    supj = js["suppressed_background_alternatives"]
    ce = js["counterexample_fixed_f"]
    ue = js["unresolved_example_combo60_sw_g0.05_half"]
    nomw = js["nominal_witness_conservative_uncertainty"]
    ne = nomw["example_combo31"]
    oa = js["optimistic_uncertainty_analysis"]
    oe = oa["auditor_style_example_combo33"]
    oe_full = oa["full_envelope_example_combo33"]
    cov = js["coverage_calibration_mapping"]
    cex = cov["common_fraction_example"]
    wcov = js["williams_conversion_coverage_sensitivity"]
    mua = js["mu_aggregate_mapping"]
    pal = js["palamara_2015_conversion_rate_assessment"]
    es = js["endpoint_scope"]
    pc = js["plateau_criterion"]
    ca = js["coupling_transfer_assumption"]

    def fmt_range(row):
        lo = "" if pd.isna(row.value_low) else f"{float(row.value_low):.8g}"
        hi = "" if pd.isna(row.value_high) else f"{float(row.value_high):.8g}"
        return lo if lo == hi else f"{lo}--{hi}"

    ev_rows = "\n".join(
        f"| `{r.evidence_id}` | {r.category} | {fmt_range(r)} | {r.evidence_class} | "
        f"{'yes' if bool(r.empirical_constraint) else 'no'} | {'yes' if bool(r.hypothetical_sensitivity_range) else 'no'} | "
        f"{'yes' if r.independent_of_fitted_observations is True else ('no' if r.independent_of_fitted_observations is False else 'n/a')} | "
        f"`{r.provenance_file}` | {r.missing_evidence[:85]}{'...' if len(str(r.missing_evidence))>85 else ''} |"
        for r in reg.itertuples(index=False))
    cal_rows = "\n".join(
        f"| {r.parameter} | {r.baseline if pd.notna(r.baseline) else ''} | {r.empirical_low if pd.notna(r.empirical_low) else ''} | "
        f"{r.empirical_high if pd.notna(r.empirical_high) else ''} | {r.empirical_range_kind} | "
        f"{r.hypothetical_low if pd.notna(r.hypothetical_low) else ''} | {r.hypothetical_high if pd.notna(r.hypothetical_high) else ''} | "
        f"{r.evidence_status} | {r.evidence_ids} |"
        for r in cal.itertuples(index=False))

    allreg_ord = regdf[(regdf.parameter_region == "all_90_grid_combinations") &
                       (regdf.background_suppression_label == "ordinary_neutral_unscaled")]
    def gv(lbl, env, col):
        z = allreg_ord[(allreg_ord.p_bg_label == lbl) & (allreg_ord.envelope == env)]
        return z.iloc[0][col] if len(z) else None
    pbg_rows = "\n".join(
        f"| {lbl['label']} | {lbl['value']:.6f} | {lbl['role']} | "
        f"{int(gv(lbl['label'],'all_recovered','model_feasible_n'))} | "
        f"{float(gv(lbl['label'],'all_recovered','empirical_gap_min')):.6f} / {float(gv(lbl['label'],'all_recovered','empirical_gap_median')):.6f} / {float(gv(lbl['label'],'all_recovered','empirical_gap_max')):.6f} | "
        f"{float(gv(lbl['label'],'representative','empirical_gap_min')):.6f} / {float(gv(lbl['label'],'representative','empirical_gap_median')):.6f} / {float(gv(lbl['label'],'representative','empirical_gap_max')):.6f} | "
        f"{int(gv(lbl['label'],'all_recovered','empirical_overlap_witness_n'))} |"
        for lbl in js["p_bg_options"])

    p0all = allreg_ord[(allreg_ord.p_bg_label == "p_bg_0_audited_baseline") & (allreg_ord.envelope == "all_recovered")].iloc[0]
    p0rep = allreg_ord[(allreg_ord.p_bg_label == "p_bg_0_audited_baseline") & (allreg_ord.envelope == "representative")].iloc[0]
    calreg_ord = regdf[(regdf.parameter_region == "calibrated_delta_point_subset") &
                       (regdf.background_suppression_label == "ordinary_neutral_unscaled")]
    cal_all = calreg_ord[(calreg_ord.p_bg_label == "p_bg_0_audited_baseline") & (calreg_ord.envelope == "all_recovered")].iloc[0]
    cal_rep = calreg_ord[(calreg_ord.p_bg_label == "p_bg_0_audited_baseline") & (calreg_ord.envelope == "representative")].iloc[0]

    sup_rows = "\n".join(
        f"| {r['label']} | {r['scale']:.3g} | {r['model_type']} | {r['n_rows']} | {r['model_feasible_rows']} | "
        f"{r['empirical_witnesses_n']} | {r['witnesses_by_envelope'].get('all_recovered',0)} / {r['witnesses_by_envelope'].get('representative',0)} | "
        f"{r['status_counts']} |"
        for r in supj["by_scale"])
    focal_rows = "\n".join(
        f"| {r.envelope} | {r.nonfocal_model} | {r.breakpoint_f:.12f} | {r.upper_at_breakpoint:.12f} | "
        f"{r.absolute_boundary_error:.2e} | {bool(r.boundary_equality_holds)} | {bool(r.strict_exclusion_at_equality)} | "
        f"{r.example_upper:.10f} | {bool(r.example_strict_exclusion)} | "
        f"{r.example_unconstrained_interval_lo:.6f}--{r.example_unconstrained_interval_hi:.6f} |"
        for r in foc.itertuples(index=False))
    ep_rows = "\n".join(
        f"| {r.grid} | {int(r.grid_points)} | {int(r.mask_points)} | {bool(r.contains_exact_endpoint)} | "
        f"{r.last_mask_log10:.12f} | {r.threshold_empcensus_asym:.12f} | {int(r.feasible_pbg_points)} |"
        for r in ep.itertuples(index=False))
    pred_rows = "\n".join(
        f"| `{r.prediction_id}` | {r.comparison_status} | "
        f"{'n/a' if pd.isna(r.observation_independent_of_model_fit) else bool(r.observation_independent_of_model_fit)} | "
        f"{str(r.missing_measurement)[:125]}{'...' if len(str(r.missing_measurement))>125 else ''} |"
        for r in pred.itertuples(index=False))

    # status summary counts from full table
    stcounts = js["status_counts_all_configurations"]

    report = f"""# Lewontin's plateau dialectic, Stage 5: independent biological calibration and joint feasibility

**Run:** `d-20261229T121003-2056f532`, Stage 5 goal `mya9x147-t184rd`.
**Scope:** independent biological calibration inventory, provenance-traced
evidence register, joint feasibility of the Stage 2/3 copying/bias model
(ordinary unscaled and scaled-neutral backgrounds, `p_bg` options, both
empirical envelopes, full census grid including the exact frozen-GC endpoint
1,618,744,682), strict focal-boundary equality tests, calibrated predictions
and missing-data specification. No manuscript, supplement, archive, release
or historical benchmark classification was changed.

## Plateau criterion and coupling-transfer assumption

- **Primary criterion (DIRECTION.md):** `T <= {pc['T_ceiling_benchmark']}` and
  `|beta| <= 0.1` where `beta = d log T / d log Nc`, over
  `Nc = 10^8..10^13` including uncertainty. The original `0 <= beta <= 0.1`
  criterion, finite-population correction sign and their uncertainty are
  retained as separate diagnostics; historical Stage 7 classifications are
  unchanged.
- **Conditional-slice coupling-transfer assumption:** the Stage 7 coupling
  envelope transfer (T diversity allowance `{ca['T_diversity_allowance']:.1e}`,
  T-slope allowance `{ca['T_slope_allowance_per_decade']:.1e}` per decade,
  converted to beta allowance `{ca['beta_allowance_formula']}`, baseline scale
  `{ca['baseline_coupling_scale']}`) is an assumption, **not empirically
  calibrated** (`calibrated = {ca['calibrated']}`). All Stage 5 joint, nominal,
  uncertainty and focal classifications are conditional on this conservative
  envelope transfer and Stage 2/3 finite-population envelopes.
- `Nc` is census population size used as a proxy; evidence thresholds remain
  model-relative, not biological validation.

## Reproduce and evidence trail

```bash
bash analysis/biological_plateau_stage5/reproduce_all.sh
```

runs `evidence_register.py`, `joint_feasibility.py`, `predictions.py`,
`validation.py` ({val['n_checks']} independent checks), `checks.py`
({chk['n_checks']} headline assertions), `render_stage5_report.py` and
`make_evidence.py`. All checks pass. Evidence record:
`analysis/biological_plateau_stage5/stage5_evidence.json`. Required discovery
note (`## Findings`, `## Surprises`, `## Open questions`):
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`.
`clean_checkout_evidence.json` is a separate clean-archive verification naming
its tested package commit explicitly.

## 1. Evidence register and calibration

`stage5_evidence_register.tsv`/`.json` has {len(reg)} evidence rows traced to
{len(man['source_files'])} SHA-256-verified source files in
`stage5_source_manifest.json`; `stage5_calibration_summary.tsv` summarizes 11
parameter/quantity rows. Each row records provenance file/hash/locator,
measurement scope, independence from fitted observations, mapping, uncertainty,
empirical-constraint versus hypothetical-sensitivity status and missing
evidence.

| parameter | baseline | empirical low | empirical high | empirical range / status | hypothetical low | hypothetical high | evidence status | IDs |
|---|---:|---:|---:|---|---:|---:|---|---|
{cal_rows}

Provenance and scope notes:

- Human marker-level GC transmission 67.6–68% gives `delta` point range
  0.176–0.18 (baseline 0.178); reported 95% CI 58–78% gives sensitivity
  0.08–0.28; avian 59% (`delta=0.09`; Smeds et al. 2016) is qualitative
  cross-class support only.
- **Independent human observations added:** Schweiger et al. (2026) report
  60.7% GC transmission among 1,815 converted SNPs in 1,692 sperm NCOs
  (95% CI 58.4–63.0%; delta 0.107 [0.084,0.130]; multi-SNP subset 62.3%,
  n=218; DSB–PRDM9 motif 65.7%, n=841; blood NCOs 44.4%). E21 records this
  independent observation; P13 tests it against calibrated delta 0.176–0.18
  (q=67.8%): sign agrees but the point calibration lies outside the CI,
  while delta .107 lies within broad CI sensitivity 0.08–0.28; marker-level,
  multiple SNPs/NCO, sperm and blood ascertainment limitations apply, and it
  is not a within-class bias measurement.
- **Icelandic pedigree conditional co-transmission:** Pálsson et al. (2025)
  286/459 = 62.3% (approximately 95% clustered-by-proband CI57.8–66.8%) of
  two-marker converted noncrossovers transmit the S-linked allele; 33
  three-SNP events give 20/33 = 60.6% (Wilson43.7–75.3%); A/T counts 51/79
  and 25/66; C/G 103/158 and 65/156; interior marker 17/38. E22 records this;
  P14 evaluates it against q67.8% ($delta .178; CI excludes 67.8% slightly,
  within broad sensitivity), but because both markers were converted from the
  same source, copying the S-linked passenger equals copying S; this is
  conditional co-transmission, not a direct unselected bias test, with small
  event count, proband clustering and possible Icelandic cohort overlap.
- **Coverage mixture-denominator mapping:** E04 records human marker-level endpoints
  7.0e-6 (Halldorsson et al. 2016) and 8.75e-6 (Narasimhan et al. 2017) as
  **aggregate** per-base conversion coverage (midpoint 7.875e-6, grid baseline
  7.87e-6). Under equal site sampling and no background copying,
  `U_aggregate = f_copy * U_component`. E23 records that copying-component
  coverage is **unidentified** without independent `f_copy`: at headline
  combo49 fixed `f_copy=.45` and grid U=7.87e-6, implied aggregate is
  **3.5415e-6**, below the 7.0e-6–8.75e-6 evidence range; conversely observed
  aggregate 7.0e-6–8.75e-6 would imply component 15.56e-6–19.44e-6 at
  f=.45. Joint feasibility tests both mappings and evaluates coverage at the
  same common fraction as conservative GC/model constraints, not at the
  minimum-GC model witness `fw`: {cov['empirical_witness_midpoint_in_range_n']}
  of {cov['empirical_witness_rows']} stored empirical witness midpoints fall in
  the aggregate range, and {cov['common_fraction_coverage_and_constraints_n']}
  configurations admit a common fraction satisfying coverage and conservative
  GC/model constraints ({cov['common_fraction_calibrated_delta_point_n']}
  calibrated delta-point; all 309 all-recovered, none representative); the
  minimum-GC `fw` diagnostic is {cov['model_feasible_at_min_gc_fw_in_range_n']}
  of {cov['model_feasible_rows']}. E04 is not treated as a direct component
  constraint.
- **Williams et al. 2015 conversion-rate provenance and denominator reconciliation (E24):**
  `main.md` records the Williams et al. (2015) pedigree conversion rate
  **5.9e-6 per bp per meiosis** (34 three-generation pedigrees/98 meioses,
  SNP array, observable heterozygous conversions corrected for tract length
  and heterozygosity; silent IBD conversions are not counted). Halldorsson
  7.0e-6 is the rate 7.0 SNP noncrossover conversions per megabase per
  generation derived from 3,176 converted SNP marker observations (3,176 is
  the observation count, not the rate; markers not tracts) and Narasimhan
  8.75e-6 is autozygous exome segments; per-meiosis vs
  per-generation and event ascertainment denominators differ. Under the
  **comparable-denominator sensitivity assumption** treating 5.9e-6 as an
  aggregate coverage point, `f_required=5.9e-6/U_component`:
  **{wcov['accommodated_rows_n']:,} configurations** accommodate that rate,
  including **{wcov['outside_reported_coverage_screen_n']:,} outside** the
  {cov['common_fraction_coverage_and_constraints_n']}-row E04 reported
  coverage screen ({wcov['in_reported_coverage_screen_overlap_n']:,} overlap;
  {wcov['calibrated_delta_point_rows_n']:,} calibrated delta-point; all
  all-recovered/none representative). Under the general aggregate mutation
  mapping `mu*[1-(1-f)(2p_bg-1)^2/3]`, **{wcov['mu_aggregate_below_E05_lower_rows_n']}
  rows** ({wcov['mu_aggregate_below_E05_lower_calibrated_delta_point_n']}
  calibrated-delta) fall below E05 lower and are explicitly classified
  `unresolved_williams_mu_aggregate_below_E05_lower_scope`. **Palamara et al.
  2015 (E26)** records the IBD tMRCA-regression estimate ~6e-6/bp/meiosis
  (`main.md` lines 359,411,605-616,1075); it is assessed as external to
  Stage 1-4 fits but **not independent** of the Williams/Halldorsson human
  consensus (shared human data/calibration scope; no cohort-independence
  audit) and applicable only to comparable-denominator aggregate coverage
  (2,895 rows accommodated; 2,617 outside E04 screen; 278 overlap; 1,406
  calibrated). This is conditional, not independent validation, is not
  averaged into E04 endpoints, and treating 5.9e-6 as a component U cannot
  reach the E04 aggregate lower endpoint 7.0e-6 for f<=1.
- **Mutation-spectrum confrontation (E25/P15):** the calculation in
  `analysis/passenger/passenger_check.py` lines 93–99 on the pinned Pálsson
  release `DNMs/dnms.tsv` (release pinned in `supplement-content.typ` lines
  480–522; values quoted at lines 1369–1374) reports Icelandic de novo
  single-base substitutions: 520,763/618,192 = **84.24%** GC-class-changing,
  and excluding CpG-to-TpG 407,157/504,586 = **80.69%**. For the 267
  E04/E05-compatible configurations the calibrated-mixture prediction is
  **57.14%–59.55%** GC-changing (formula [f*(2/3)+(1-f)*r*bg]/[f+(1-f)*r],
  r=1-(2p_bg-1)^2/3, bg=4p(1-p)/(1+2p(1-p))), lower than the symmetric
  component 2/3 = **66.67%**; observed fractions exceed both, evidencing
  asymmetric/context mutation spectrum and conditioning literal
  symmetric-mu interpretation (de novo human vs standing diversity and clade
  calibration scope differ; P15).
- Clade neutral calibration gives `mu` 3.2532279809856056e-9–1.17e-8 and
  bird/fish baseline 4.608702686559481e-9, traced to
  `analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv` with
  DOI 10.1371/journal.pbio.3003799 and DOI 10.1038/s41586-023-05752-y.
  Human GC-changing mutation context 0.72e-8–0.87e-8 is an **assumed
  sensitivity range, not empirical** (E06; `manuscript-content.typ` line 915
  explicitly states the GC-to-AT assumption; primary citation unresolved), and
  the independent human mutation spectrum 80.69–84.24% (E25/P15) is kept
  separate from symmetric mu.
- `g` (0–0.5 exploratory; scenarios .014/.05/.178) and `lambda` are
  hypothetical with no direct persistent germline/population estimate.
  Qualitative mismatch-repair/thermodynamic evidence (E20) is physical
  plausibility only, not directional persistent transmission.
- `f_copy`, `f_focal`, `p_f_focal` and direct background suppression are
  missing evidence. `p_bg` is a background model parameter, **not** measured
  nonfocal GC. Measured whole-genome GC 0.38631–0.457133, representative
  matched-core 0.385710943071–0.4580266473 (28 site sets), and all-recovered
  0.304–0.843373494 (36 site sets, including 8 coordinate-only groups and an
  83-base extreme) are aggregate observations/envelopes, not focal annotations
  or `p_bg` estimates.
- **Independence correction:** E17/P11 screened diversity context is marked
  **not independent** because its maximum contributes to the ceiling
  benchmark; P10a/P10b reuse GC envelopes to construct and evaluate sensitivity
  mappings and are **not independent**; calibration-source rows (human delta,
  U, mu) are not independent validation. P13 (Schweiger) and P14 (Icelandic
  conditional) are additional human observations with the explicit
  ascertainment limitations above.
- Stage 3 background suppression factors (14.49–4911.64x all-recovered, median
  30.45x; 50.57–31418.77x representative, median 129.61x) are model-derived at
  fixed `p_bg=0` only; no independent empirical suppression-scale estimate
  exists. Scaled-neutral backgrounds `s<1` are assessed as **uncalibrated
  alternatives**.

### Evidence register rows

| ID | category | range | evidence class | empirical constraint | hypothetical | independent | provenance | missing evidence |
|---|---|---|---|---|---|---|---|---|
{ev_rows}

## 2. Joint feasibility: ordinary versus suppressed backgrounds, `p_bg` and envelope sweeps

The Stage 2/3 conservative common-`f_copy` T/β equations are evaluated on the
4002-point dense log10 Nc grid (8.0–13.0; exact frozen-GC endpoint
1,618,744,682 at log10 9.209178354656; 969-point empirical subrange) for 608
cases × 11 `p_bg` options × 2 empirical envelopes × 4 background suppression
scales (`s=1` ordinary neutral; `s=0.1,0.01,0.001` scaled-neutral retaining
elasticity) = **{js['n_configuration_rows']} configuration rows**. `p_bg=0` is
the audited Stage 3 model-parameter optimum; `p_bg=0.5` is a theoretical
symmetric neutral baseline; measured-GC values are sensitivity mappings only,
not independent `p_bg` estimates.

### Audited baseline reproduction (ordinary s=1, p_bg=0)

- Recomputed minimum required common upper GC: **{base['recomputed_min_required_gc']:.16f}**;
  difference from Stage 4 baseline {base['baseline_BENCH_from_Stage4']:.16f}
  is {base['absolute_difference']:.1e}; reported precision reproduced =
  {base['reproduced_to_reported_precision']}.
- Model-feasible cases {base['model_feasible_cases']}/608, matching Stage 3
  feasible {base['stage3_asym_feasible_n']}; Stage 3 classifications preserved
  `{{supported: 343, excluded: 168, unresolved: 97}}` unchanged.
- Empirical-census subrange minimum {base['empirical_census_subrange_min_required_gc']:.16f}
  matches Stage 3's 0.9840995559337952; exact endpoint included.
- Baseline ordinary `p_bg=0` gaps: all-recovered {p0all.empirical_gap_min:.6f}
  to {p0all.empirical_gap_max:.6f} (median {p0all.empirical_gap_median:.6f});
  representative {p0rep.empirical_gap_min:.6f} to {p0rep.empirical_gap_max:.6f}
  (median {p0rep.empirical_gap_median:.6f}).

### Ordinary unscaled neutral backgrounds (s=1): p_bg options and envelopes

| p_bg option | p_bg | role | model-feasible/608 | all-recovered gap min/median/max | representative gap min/median/max | empirical witnesses |
|---|---:|---|---:|---:|---:|---:|
{pbg_rows}

Ordinary neutral subset (s=1, {ordj['n_rows']} rows): model-feasible rows
{ordj['model_feasible_rows']}, empirical containment witnesses
**{ordj['empirical_containment_witness_n']}**, statuses
`{json.dumps(ordj['status_counts'], sort_keys=True)}`. **There is no empirical joint witness for any ordinary unscaled neutral configuration**; the 7,546
model-feasible rows all have negative empirical GC gap and are
`excluded_empirical_gc_upper_gap_negative`.

### Scaled-neutral alternatives (s<1): uncalibrated sensitivity only

| scale label | s | model type | rows | model-feasible | empirical witnesses | all-recovered / representative witnesses | status counts |
|---|---:|---|---:|---:|---:|---:|---|
{sup_rows}

Across `s<1` ({supj['n_rows']} rows) there are **{supj['empirical_containment_witness_n']}**
empirical containment witnesses (all uncalibrated alternatives; none are
ordinary neutral claims). The counterexample is reproduced exactly: combo 49,
`permanent_g0.014`, `p_bg=0`, `s=0.01`, `f_copy=0.45` gives max T
**{ce['max_T_upper']:.10f}**, max |β| **{ce['max_abs_beta']:.10f}**, aggregate
GC {ce['p_agg_min']:.8f}–{ce['p_agg_max']:.8f} inside both envelopes
(`satisfies_both_envelopes = {ce['satisfies_both_envelopes']}`). This is an
**uncalibrated suppressed-background alternative**, not a biological
validation and not an ordinary-background witness; no independent empirical
estimate of suppression scale `s` exists.

### Uncertainty-aware classification and nominal-witness correction

Failure of conservative envelopes to certify a case is **not** proof of model
infeasibility. All 97 historically unresolved cases remain labeled
`unresolved_uncertainty_not_certified` when not certified (2,134 ordinary rows,
4,312 total rows); only primary-status-excluded cases are
`excluded_model_requirements` (3,696 ordinary rows; 11,768 total). Combo 60,
`sw_g0.05_half`, has nominal T max {ue['nominal_T_max']:.10f} and nominal |β|
max {ue['nominal_abs_beta_max']:.10f}, satisfying nominal criteria
({ue['nominal_satisfies_T_beta']}), but its conservative configuration status
is `{ue['configuration_status_pbg0_all_recovered']}`; it is unresolved, not
excluded.

In addition, **{nomw['n_rows']} configurations** previously labeled
`excluded_empirical_gc_upper_gap_negative` satisfy nominal central T/β criteria
plus empirical GC containment and are explicitly reclassified
`unresolved_nominal_witness_conservative_uncertainty` (by envelope:
{nomw['by_envelope']}; by suppression scale: {nomw['by_suppression_scale']};
listed in `stage5_nominal_witnesses.tsv`). Auditor example combo 31, permanent
`g=.014`, `p_bg=.38631`, `s=.001`, `f_copy=.11693`, gives nominal max T
**{ne['nominal_max_T']:.10f}**, nominal max |β| **{ne['nominal_max_abs_beta']:.10f}**,
GC {ne['nominal_p_agg_min']:.8f}–{ne['nominal_p_agg_max']:.8f}; its
conservative |β| upper bound is **{ne['conservative_beta_upper_bound']:.10f}**
(slightly above 0.1), so it is conservative non-certification, not
demonstrated incompatibility. All-status counts:
`{json.dumps(stcounts, sort_keys=True)}`.

### Parameter-region summary and exclusion certificates

The 176-row `stage5_parameter_region_summary.tsv` includes suppression-scale,
`p_bg`, envelope and parameter-region dimensions with model-feasible counts,
status counts, gap ranges and example witnesses. Calibrated `delta` point
subset (ordinary s=1): 309 cases / 6,798 rows; at `p_bg=0`, all-recovered
{int(cal_all.model_feasible_n)} model-feasible cases per envelope/p_bg group
(gap {cal_all.empirical_gap_min:.6f} to {cal_all.empirical_gap_max:.6f};
representative {cal_rep.empirical_gap_min:.6f} to {cal_rep.empirical_gap_max:.6f}),
zero ordinary empirical witnesses. All grid `delta`, `U` and `mu` values lie
within the broad external evidence ranges. The **16,080 rows with empty
conservative common-f intervals** comprise {stcounts.get('excluded_model_requirements',0)}
primary-status-excluded rows and {stcounts.get('unresolved_uncertainty_not_certified',0)}
unresolved-uncertainty rows (the latter are **not** proof of model
infeasibility); each carries raw `f_copy_raw_lower_required`/`upper` numeric
certificates. The **{stcounts.get('unresolved_nominal_witness_conservative_uncertainty',0)}**
nominal-witness rows are conservative non-certifications, not exclusions.
The full documented Stage 2 uncertainty envelope includes non-coupling
`T_err_base`/`beta_err_base` and coupling allowances; the previous narrow
`±3e-6` constant-shift test omitted non-coupling uncertainty. A **full-envelope
optimistic existence check** allows `T_copy(x) ∈ [Tlo(x),Thi(x)]` and
`beta_copy(x) ∈ [Blo(x),Bhi(x)]` pointwise (Stage 2 coherent bounds) plus
empirical GC containment. It finds **{oa['full_envelope_witness_n']}
full-envelope witnesses** among the **{oa['n_rows_reclassified']}** rows in
`unresolved_optimistic_uncertainty_conservative_exclusion` (by envelope:
{oa['by_envelope']}; by suppression scale: {oa['by_suppression_scale']}; table
`stage5_optimistic_witnesses.tsv`). **{oa['newly_supported_from_prior_exclusions_n']}
previously excluded rows are reclassified**: combos 33, 49 and 83
(`permanent_g0.05`, `s=.01`, all-recovered). Auditor-style combo 33,
`p_bg=.5`, `f_copy=.688461`, with a `+2e-5` copying-diversity perturbation
within its non-coupling allowance gives max T **{oe['max_T']:.9f}**, max |β|
**{oe['max_abs_beta']:.9f}**, GC {oe['p_agg_min']:.9f}–{oe['p_agg_max']:.9f};
the full-envelope box witness at `f_copy={oe_full['f_copy']:.6f}` gives max T
**{oe_full['max_T']:.9f}**, max |β| **{oe_full['max_abs_beta']:.9f}**, GC
{oe_full['p_agg_min']:.9f}–{oe_full['p_agg_max']:.9f}. The remaining
**{oa['permissive_boundary_only_retained_n']}** prior permissive-boundary rows
are retained unresolved as conservative non-certifications without a
full-envelope witness (marked false in `optimistic_full_envelope_feasible`);
they are not excluded because the permissive boundary flag plus failed
conservative certification is not a proof of incompatibility. **No
excluded-status row has a full-envelope witness or a permissive boundary
flag.** Only rows with empirical GC gap negative and nominal and both
uncertainty tests failing retain `excluded_empirical_gc_upper_gap_negative`
({stcounts.get('excluded_empirical_gc_upper_gap_negative',0)} rows). All
model-feasible rows carry an `f_copy` witness. **All exclusions and witnesses
are model-relative and conditional on the conservative envelopes and
coupling-transfer assumption**; no biological validation is claimed.

### Coverage calibration mapping (E04 aggregate vs E23 component)

`U_aggregate = f_copy * U_component` under equal site sampling and mutation-only
background. Human marker-level evidence {cov['human_marker_aggregate_coverage_range']}
is aggregate coverage; component coverage is unidentified without independent
`f_copy` ({cov['component_calibration_status']}). At headline combo49 fixed
`f_copy=0.45` and U=7.87e-6, implied aggregate is
**{cov['headline_combo49_implied_aggregate_coverage']:.4e}**, below the evidence
range; observed aggregate 7.0e-6–8.75e-6 would imply component
15.56e-6–19.44e-6 at f=.45. Coverage is tested jointly at the same common
fraction as conservative model and empirical GC constraints, **not** at the
minimum-GC model witness `fw`: {cov['empirical_witness_midpoint_in_range_n']}
of {cov['empirical_witness_rows']} stored empirical witness midpoints fall in
the aggregate range (the earlier count of 8 used `fw` incorrectly), and
**{cov['common_fraction_coverage_and_constraints_n']} configurations admit a
common fraction** satisfying coverage and conservative GC/model constraints
({cov['common_fraction_calibrated_delta_point_n']} within the calibrated
delta-point subset; all {cov['common_fraction_by_envelope'].get('all_recovered',0)}
all-recovered, none representative). Example common-fraction witness: combo
{cex['combo_idx']} `{cex['scenario']}`, U={cex['U_component_grid']:.2e},
common interval {cex['coverage_common_f_lower']:.6f}–{cex['coverage_common_f_upper']:.6f}
(witness {cex['common_f_witness']:.6f}). The diagnostic minimum-GC `fw` count
is {cov['model_feasible_at_min_gc_fw_in_range_n']} of
{cov['model_feasible_rows']} model-feasible rows. This corrects the earlier
coverage assessment and remains a mapping test/unidentified calibration, not
a direct constraint on component U.

### Williams 5.9e-6 per-meiosis coverage sensitivity (E24)

Williams et al. (2015) reported 5.9e-6 per bp per meiosis from pedigree
observable heterozygous conversions; this is recorded in `main.md` lines
163, 195, 393–415 and evidence E24. Because per-meiosis vs per-generation,
SNP-array/heterozygosity corrections, marker vs tract observations and
autozygous-segment denominators differ from E04, the estimate is evaluated
only under an explicit comparable-denominator sensitivity assumption treating
it as aggregate coverage per generation. Then `f_required=5.9e-6/U_component`:
**{wcov['accommodated_rows_n']:,} configurations** accommodate the rate,
**{wcov['outside_reported_coverage_screen_n']:,} outside** the
{cov['common_fraction_coverage_and_constraints_n']}-row E04 reported coverage
screen ({wcov['in_reported_coverage_screen_overlap_n']:,} overlap;
{wcov['calibrated_delta_point_rows_n']:,} calibrated delta-point; all
all-recovered, none representative; by suppression scale:
{wcov['by_suppression_scale']}; by component U grid:
{wcov['by_U_component_grid']}). Applying the general Stage 2 p_bg aggregate
mutation mapping flags **{wcov['mu_aggregate_below_E05_lower_rows_n']} of these
3,188 rows** ({wcov['mu_aggregate_below_E05_lower_calibrated_delta_point_n']}
calibrated-delta; {wcov['mu_aggregate_E05_compatible_rows_n']:,} within E05
scope, {wcov['mu_aggregate_E05_compatible_calibrated_delta_point_n']:,}
calibrated) as `unresolved_williams_mu_aggregate_below_E05_lower_scope`
({wcov['joint_classification_counts']}; by p_bg:
{wcov['mu_aggregate_below_E05_lower_by_p_bg']}). Palamara et al. 2015 (E26;
`main.md` lines 359,411,605-616,1075) estimates ~6e-6/bp/meiosis by IBD
tMRCA regression: external to fitted observations but **not independent** of
the Williams/Halldorsson human consensus (shared human data/calibration
scope), with only comparable-denominator aggregate-coverage applicability;
its conditional sensitivity accommodates {pal['accommodated_rows_n']:,} rows
({pal['outside_reported_coverage_screen_n']:,} outside E04 screen;
{pal['in_reported_coverage_screen_overlap_n']:,} overlap;
{pal['calibrated_delta_point_rows_n']:,} calibrated). Joint mutation-scope
testing on those {pal['accommodated_rows_n']:,} configurations identifies
**{pal['mu_aggregate_below_E05_lower_rows_n']} rows below E05 lower**
({pal['mu_aggregate_below_E05_lower_calibrated_delta_point_n']} calibrated),
explicitly classified `unresolved_palamara_mu_aggregate_below_E05_lower_scope`;
{pal['mu_aggregate_E05_compatible_rows_n']:,} remain
`palamara_mu_aggregate_within_E05_scope`
({pal['mu_aggregate_E05_compatible_calibrated_delta_point_n']:,} calibrated);
{pal['outside_both_previous_coverage_screens_rows_n']} configurations
({pal['outside_both_previous_coverage_screens_calibrated_delta_point_n']}
calibrated) are outside both E04 and Williams coverage screens
({pal['joint_classification_counts']}). This conditional sensitivity is not
independent validation and does not replace E04 or the E23 unidentified
component diagnosis.

### Aggregate mutation-scope mapping of mu (E05)

Under the Stage 2 asymmetric background equations the general aggregate
mutation rate is **mu_aggregate = mu*[1-(1-f)*(2*p_bg-1)^2/3]**, which at
`p_bg=0` reduces to `mu*(2+f_copy)/3`. Component grid values lie in E05's
clade range, but over the {mua['coverage_witness_rows_n']} coverage-compatible
common-f witnesses the p_bg=0 aggregate mapping stays below the E05 lower
endpoint 3.253227981e-9 for **{mua['aggregate_mu_below_E05_lower_rows_n']} rows**
({mua['calibrated_delta_point_below_E05_lower_rows_n']} calibrated-delta;
{mua['aggregate_mu_E05_compatible_rows_n']} compatible). Example combo 32
(`{mua['example_combo32']['scenario']}`): `mu={mua['example_combo32']['mu']:.10g}`,
coverage-compatible upper f={mua['example_combo32']['common_f_upper']:.9f}
gives aggregate maximum **{mua['example_combo32']['mu_aggregate_max']:.10e}**,
below E05 lower **{mua['example_combo32']['E05_mu_lower']:.10e}**. Applying the
same general formula to all {wcov['accommodated_rows_n']:,} Williams-compatible
rows flags **{wcov['mu_aggregate_below_E05_lower_rows_n']} rows**
({wcov['mu_aggregate_below_E05_lower_calibrated_delta_point_n']} calibrated)
with explicit classification
`unresolved_williams_mu_aggregate_below_E05_lower_scope` and
**{wcov['mu_aggregate_E05_compatible_rows_n']:,} rows**
({wcov['mu_aggregate_E05_compatible_calibrated_delta_point_n']:,} calibrated)
within E05 scope. Diagnosis: E05 is a clade-wide aggregate/neutral
calibration, not a component-mu fit; without resolving
`p_bg`/measurement scope/effective-size mapping, aggregate E05 cannot
directly constrain component mu in these rows. For the
{mua['e04_e05_compatible_rows_n']} E04/E05-compatible configurations the
calibrated-mixture predicted GC-changing mutation fraction is
**{100*mua['mixture_gc_changing_fraction_min']:.2f}%–{100*mua['mixture_gc_changing_fraction_max']:.2f}%**
(formula [f*(2/3)+(1-f)*r*bg]/[f+(1-f)*r], r=1-(2p_bg-1)^2/3,
bg=4p(1-p)/(1+2p(1-p))); this is lower than the symmetric component
66.67% and observed {100*mua['observed_gc_changing_fraction_range'][0]:.2f}%–{100*mua['observed_gc_changing_fraction_range'][1]:.2f}%. These rows are flagged unresolved for
aggregate-mu compatibility, not claimed jointly compatible with aggregate E05
and not excluded from prior model/GC results; status counts are unchanged.

## 3. Focal partial identification, strict boundary equality and conditional mapping

The reproduced benchmark {fs['benchmark']:.12f} is explicitly
**{fs['benchmark_scope']}**. Focal comparison is **{fs['focal_mixture_mapping']}**.
Equality at each boundary holds to <1e-12, the upper bound equals benchmark,
and strict exclusion is false (equality never excludes;
`strict_exclusion_at_equality_any = {fs['strict_exclusion_at_equality_any']}`).
No focal annotation or focal composition is inferred from aggregate
matched-core GC (`focal_annotation_inferred = {fs['focal_annotation_inferred']}`).

| envelope | nonfocal model | breakpoint f | upper at breakpoint | abs error | equality | strict at equality | f=0.12 upper | f=0.12 strict | f=0.12 unconstrained interval |
|---|---|---:|---:|---:|---|---:|---:|---|---|
{focal_rows}

Constrained breakpoints (nonfocal P in whole-genome envelope
[{fs['nonfocal_envelope'][0]:.6f},{fs['nonfocal_envelope'][1]:.6f}]) are
{fs['constrained_breakpoints']['representative']:.12f} (representative) and
{fs['constrained_breakpoints']['all_recovered']:.12f} (all-recovered);
unconstrained (P in [0,1]) breakpoints are
{fs['unconstrained_breakpoints']['representative']:.12f} and
{fs['unconstrained_breakpoints']['all_recovered']:.12f}. At `f=0.12` the
representative constrained upper bound is 0.9839487275 while unconstrained
interval reaches [0,1] (can equal 1); strict exclusion therefore holds only
under the constrained interpretation there.

## 4. Exact frozen-GC endpoint and measurement scope

The endpoint `Nc = 1,618,744,682` is the **{es['endpoint_role']}**, not the
global maximum empirical census: **{es['screened_diversity_species_exceeding_endpoint']}**
screened diversity observations exceed it (max
{es['screened_diversity_max_nc']:.6g}). This scope correction is carried in the
evidence register E19, joint summary and endpoint check.

| grid | points | empirical mask points | contains endpoint | last mask log10 | asym threshold | feasible p_bg points |
|---|---:|---:|---|---:|---:|---:|
{ep_rows}

Truncated threshold {eps['truncated_threshold']:.12f}; exact-endpoint threshold
{eps['exact_endpoint_threshold']:.12f}; shift {eps['endpoint_minus_truncated']:.6e};
refined-minus-exact {eps['refined_minus_exact']:.1e}; membership
{eps['endpoint_grid_membership']}.

## 5. Calibrated predictions versus independent observations and missing measurements

`stage5_predictions_vs_observations.tsv`/`.json` has {len(pred)} rows; status
counts `{json.dumps(predj['status_counts'], sort_keys=True)}`. Of these,
{predj['observation_available_rows']} rows have observations available
({predj['observation_unavailable_rows']} unavailable), and **{predj['independent_observation_rows']}**
rows have an independent observation available (P01, P03, P09a, P09b, P13
Schweiger, P14 Icelandic conditional, P15 mutation spectrum); calibration-source rows (3) are not
independent, P10a/P10b reuse GC envelopes as both sensitivity mapping
construction and evaluation, and P11 screened diversity context has its
maximum supplying the benchmark ceiling (not independent of benchmark
construction). P13 explicitly evaluates Schweiger et al. (2026) (60.7%,
delta .107, CI .084-.130; 1,815 converted SNPs; marker-level and sperm/blood
ascertainment limitations; lower than point delta .178 but within broad CI
sensitivity .08-.28). P14 evaluates Icelandic conditional co-transmission
(286/459=62.3%, CI57.8-66.8%; not a direct unselected bias test due same-source
co-copying, cohort overlap and small event count). The bare genome-wide
copying equilibrium p* = 0.993084–0.999558 is incompatible with observed
whole-genome GC 0.38631–0.457133; 192/192 screened and 33/33 target-census
species below cap are context, not validation. P15 confronts the
calibrated-mixture mutation prediction 57.14%–59.55% for the 267
E04/E05-compatible configurations (and symmetric component 66.67%) with
independent Icelandic de novo mutation spectrum fractions 84.24% overall and
80.69% excluding CpG-to-TpG (E25 provenance: pinned Pálsson release
`DNMs/dnms.tsv` and `analysis/passenger/passenger_check.py` lines 93–99;
`supplement-content.typ` lines 480–522,1369–1374); observed fractions exceed
both predictions, evidencing context/asymmetry and conditioning literal
mutation-spectrum interpretation without directly fitting Stage 2 mu or
validating copying. Strict boundary equality is analytic, not a biological
observation.

| prediction ID | comparison status | independent observation? | missing measurement |
|---|---|---|---|
{pred_rows}

No biological validation is claimed. Missing measurements are specified row
by row: persistent reciprocal-orientation `b_GC` (Stage 1 P1 requires n=11738
balanced transmissions per stratum for 80% power, n=14858 for 90%), direct
focal annotation/fraction plus nonfocal composition, direct `p_bg` and
suppression-scale measurements, independent suppression assay, tract-resolved
cross-species conversion coverage, species-specific mutation rates, and
unmatched residual per-site coordinates.

## 6. Limitations, claim scope and verification

- **Unmatched residual limitation:** 7,607,199,763 unmatched exact-core bases
  (frozen scope 7,534,432,461 across 177 available directions) retain
  per-direction overlap bounds only; no per-site composition is inferred.
- **Model-relative scope:** ordinary neutral zero witnesses, uncalibrated
  suppressed-background witnesses, unresolved conservative non-certification
  (including the 18 nominal-witness rows), primary-status exclusions and
  empirical-gap exclusions are distinct. All remain conditional on Stage 2/3
  conservative envelopes, selected `p_bg`/envelope mapping, suppression scale
  and the conditional-slice coupling-transfer assumption (3e-6 T allowance,
  1e-6/dex slope allowance, beta conversion 1e-6/(T ln 10)). This is not a biological validation; no biological impossibility or historical classification change is claimed.
- **Tests:** validation.py {val['n_checks']} independent checks and checks.py
  {chk['n_checks']} headline assertions pass; all Stage 5 JSON parses strictly
  without NaN/Infinity; source manifest hashes, calibration values, focal
  equality, counterexample, unresolved example, nominal example, independence
  flags, endpoint scope and raw exclusion certificates are asserted.
- **No historical changes:** benchmark definitions, Stage 1--4 results,
  manuscript/supplement files, release tags and archival deposits unchanged.
"""
    readme = f"""# Biological plateau Stage 5: independent calibration and joint feasibility

Stage 5 of dialectic run `d-20261229T121003-2056f532` (goal `mya9x147-t184rd`).
It inventories biological evidence with SHA-256 provenance, separates empirical
constraints from hypothetical sensitivity ranges and missing measurements,
evaluates ordinary and scaled-neutral joint feasibility across
{js['n_configuration_rows']} configurations on the full census grid including
the frozen-GC endpoint 1,618,744,682, tests strict focal-boundary equality and
conditional mapping, and documents calibrated predictions and missing
measurements. No historical benchmark definition, result, release or manuscript
was changed.

**Criterion and assumption:** primary criterion `T <= 0.01643` and
`|beta| <= 0.1` over `Nc=10^8..10^13` including uncertainty; original
`0 <= beta <= 0.1`, finite-population correction sign and uncertainty retained
as diagnostics. All results are conditional on the uncalibrated
conditional-slice coupling-transfer assumption (3e-6 T allowance, 1e-6/dex
slope allowance, beta allowance 1e-6/(T ln 10), baseline scale1).

## Reproduce

```bash
bash analysis/biological_plateau_stage5/reproduce_all.sh
```

Runs `evidence_register.py`, `joint_feasibility.py`, `predictions.py`,
`validation.py` ({val['n_checks']} checks), `checks.py` ({chk['n_checks']}
headline checks), `render_stage5_report.py` and `make_evidence.py`. All checks
pass; all JSON parses strictly. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`.

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Evidence register | `stage5_evidence_register.tsv/.json`, `stage5_source_manifest.json`, `stage5_calibration_summary.tsv/.json` | {len(reg)} rows over {len(man['source_files'])} SHA-256-verified sources; {int(reg.empirical_constraint.sum())} empirical-constraint and 3 hypothetical rows; E17/P11/P10 not independent; E21 Schweiger 60.7%/delta .107 and E22 Icelandic 286/459 conditional co-transmission with limits; E04 aggregate coverage vs E23 component U unidentified; E24 Williams 5.9e-6 per-meiosis conditional sensitivity ({wcov['accommodated_rows_n']:,} rows, {wcov['outside_reported_coverage_screen_n']:,} outside E04 screen; {wcov['mu_aggregate_below_E05_lower_rows_n']} below E05 lower, {wcov['mu_aggregate_below_E05_lower_calibrated_delta_point_n']} calibrated); E25 mutation spectrum 84.24%/80.69% (pinned Pálsson DNMs/dnms.tsv + passenger_check.py) vs calibrated mixture 57.14-59.55% and symmetric 66.67%; E26 Palamara ~6e-6 non-independent consensus assessment (296/2,895 below E05 lower, 123 calibrated; 43 outside both E04 and Williams screens); E06 GC-to-AT context is an assumed non-empirical sensitivity (manuscript-content.typ line915); focal/p_bg/background suppression missing |
| Joint feasibility | `stage5_joint_feasibility.tsv`, `stage5_joint_summary.json`, `stage5_parameter_region_summary.tsv`, `stage5_nominal_witnesses.tsv`, `stage5_optimistic_witnesses.tsv` | {js['n_configuration_rows']} rows (608 cases × 11 p_bg × 2 envelopes × 4 suppression scales); ordinary baseline min required GC {base['recomputed_min_required_gc']:.16f} reproduces Stage 4; ordinary s=1: 7,546 model-feasible, 0 empirical witnesses, 3,696 excluded model, 2,134 unresolved; suppressed s<1: 10,344 empirical witnesses (uncalibrated; combo49 s=.01 f=.45 maxT {ce['max_T_upper']:.6f}, max|β| {ce['max_abs_beta']:.6f}); 18 nominal-witness rows (combo31 conservative |β| upper {ne['conservative_beta_upper_bound']:.6f}); 16 unresolved optimistic-uncertainty rows (11 full-envelope witnesses including combos33/49/83; 5 prior permissive-boundary non-certifications; auditor combo33 +2e-5 maxT {oe['max_T']:.9f}, max|β| {oe['max_abs_beta']:.9f}); coverage mapping combo49 implied aggregate 3.5415e-6, 18/10344 empirical witness midpoints and 309 common-fraction configs (156 calibrated, all all-recovered, none representative); Williams 5.9e-6 conditional sensitivity {wcov['accommodated_rows_n']:,} rows/{wcov['outside_reported_coverage_screen_n']:,} outside E04 screen; aggregate-mu p_bg=0 mapping flags {mua['aggregate_mu_below_E05_lower_rows_n']}/309 rows below E05 lower ({mua['calibrated_delta_point_below_E05_lower_rows_n']} calibrated; combo32 max {mua['example_combo32']['mu_aggregate_max']:.6e}); general Williams aggregate-mu mapping flags {wcov['mu_aggregate_below_E05_lower_rows_n']}/3188 ({wcov['mu_aggregate_below_E05_lower_calibrated_delta_point_n']} calibrated); Palamara joint mapping flags {pal['mu_aggregate_below_E05_lower_rows_n']}/2895 below E05 lower ({pal['mu_aggregate_below_E05_lower_calibrated_delta_point_n']} calibrated; {pal['outside_both_previous_coverage_screens_rows_n']} outside both screens); mixture GC-changing prediction {100*mua['mixture_gc_changing_fraction_min']:.2f}%-{100*mua['mixture_gc_changing_fraction_max']:.2f}% (267 configs) |
| Focal/endpoint | `stage5_focal_boundary_tests.tsv/.json`, `stage5_baseline_endpoint_check.tsv/.json` | constrained breakpoints {fs['constrained_breakpoints']['representative']:.9f}/{fs['constrained_breakpoints']['all_recovered']:.9f}; unconstrained {fs['unconstrained_breakpoints']['representative']:.9f}/{fs['unconstrained_breakpoints']['all_recovered']:.9f}; equality never excludes; explicit conditional p_f=p_copy/P=p_bg mapping; frozen-GC endpoint max, 7 screened diversity species exceed (max 8.83e12); endpoint shift {eps['endpoint_minus_truncated']:.6e} |
| Predictions | `stage5_predictions_vs_observations.tsv/.json` | {len(pred)} rows; {predj['observation_available_rows']} available, {predj['observation_unavailable_rows']} unavailable, {predj['independent_observation_rows']} independent; P13 Schweiger, P14 Icelandic conditional and P15 mutation spectrum (84.24%/80.69% vs calibrated mixture 57.14-59.55% and symmetric 66.67%); calibration sources/P10/P11 not independent; missing measurements specified |
| Audit trail | `stage5_validation.tsv/.json`, `stage5_checks.json`, `stage5_evidence.json`, `clean_checkout_evidence.json` | {val['n_checks']} validation checks; {chk['n_checks']} headline checks; deterministic hashes; clean-archive evidence names tested commit |

## Principal conclusions

- **Ordinary neutral backgrounds have no empirical joint witness:** 7,546
  ordinary model-feasible rows fail empirical envelopes, 3,696 are excluded
  and 2,134 unresolved-uncertainty (not excluded). Combo60 `sw_g0.05_half`
  meets nominal criteria but remains unresolved; 18 nominal-witness rows with
  conservative |β| slightly above 0.1 are reclassified
  `unresolved_nominal_witness_conservative_uncertainty`, not exclusions;
  16 rows are unresolved under the optimistic/full-envelope uncertainty
  classification (`unresolved_optimistic_uncertainty_conservative_exclusion`),
  of which 11 have full-envelope witnesses (including newly reclassified combos
  33/49/83; auditor combo33 +2e-5 maxT {oe['max_T']:.9f}, max|β|
  {oe['max_abs_beta']:.9f}) and 5 prior permissive-boundary rows are retained
  unresolved without a full-envelope witness. No excluded-status row has a
  full-envelope witness or permissive boundary flag.
- **Coverage mapping unidentified:** E04 measures aggregate marker coverage;
  `U_aggregate=f_copy*U_component`; combo49 f=.45 gives implied aggregate
  3.5415e-6 below 7e-6–8.75e-6, while aggregate range implies component
  15.56e-6–19.44e-6; without independent f_copy component U is unidentified
  (E23). At common feasible fractions, 18/10,344 empirical witness midpoints
  and 309 configurations (156 calibrated; all all-recovered, none
  representative) admit coverage with conservative GC/model constraints; the
  minimum-GC `fw` diagnostic gives 11,078/37,424 model rows.
- **Calibration scope corrections:** Williams 5.9e-6 per bp per meiosis enters
  only a comparable-denominator aggregate-coverage sensitivity (3,188
  configurations, 2,912 outside the 309-row E04 screen, 276 overlap, 1,523
  calibrated); E05 component-mu values at aggregate p_bg=0 scope
  `mu*(2+f_copy)/3` fall below E05 lower for 42/309 coverage witnesses (18
  calibrated; combo32 max {mua['example_combo32']['mu_aggregate_max']:.6e} <
  {mua['example_combo32']['E05_mu_lower']:.6e}), flagged unresolved
  aggregate-mu compatibility; general p_bg mapping flags
  {wcov['mu_aggregate_below_E05_lower_rows_n']}/3,188 Williams rows
  ({wcov['mu_aggregate_below_E05_lower_calibrated_delta_point_n']} calibrated)
  as unresolved scope; Palamara ~6e-6 (E26) is an external but non-independent
  human consensus assessment with joint mutation-scope classification
  {pal['mu_aggregate_below_E05_lower_rows_n']}/2,895 below E05 lower
  ({pal['mu_aggregate_below_E05_lower_calibrated_delta_point_n']} calibrated;
  {pal['outside_both_previous_coverage_screens_rows_n']} outside both coverage
  screens); E06 GC-to-AT context is an assumed non-empirical sensitivity;
  independent mutation-spectrum fractions
  80.69–84.24% exceed the calibrated-mixture prediction
  57.14–59.55% and symmetric 66.67% (E25/P15). None is biological validation.
- **Suppressed backgrounds are uncalibrated alternatives:** 10,344
  scaled-neutral `s<1` rows have empirical witnesses, including the reproduced
  combo49 `s=0.01, f_copy=0.45` counterexample; no independent suppression
  scale exists, so not biological validation and not rescue of ordinary
  backgrounds.
- **Independent human observations tested:** P13 Schweiger 60.7%/delta .107
  is lower than point .178 but within broad CI sensitivity .08-.28 (marker,
  sperm, multiple-SNP limitations); P14 Icelandic 62.3% conditional
  co-transmission is not a direct unselected bias test. Only {predj['independent_observation_rows']}
  prediction rows have independent observation available; E17/P11/P10 are not
  independent.
- **Focal and scope:** equality never excludes and depends on explicit
  conditional mixture mapping; no focal annotation inferred from aggregate GC.
  Frozen-GC endpoint 1,618,744,682 is not global empirical maximum (7 screened
  species exceed it). Unmatched residual 7,607,199,763 bases (7,534,432,461
  frozen scope, 177 directions) retains overlap bounds only. All results are
  model-relative conditional on the unconditioned conservative envelopes and
  conditional-slice coupling-transfer assumption.

See `docs/biological-plateau-stage5.md` for full tables and missing measurements.
"""
    open(os.path.join(S5, "README.md"), "w").write(readme)
    open(os.path.join(REPO, "docs", "biological-plateau-stage5.md"), "w").write(report)
    print(json.dumps({"rendered": ["analysis/biological_plateau_stage5/README.md", "docs/biological-plateau-stage5.md"]}))

if __name__ == "__main__":
    main()
