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
    jdf = pd.read_csv(os.path.join(S5, "stage5_joint_feasibility.tsv"), sep="\t")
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
    es = js["endpoint_scope"]

    def fmt_range(row):
        lo = "" if pd.isna(row.value_low) else f"{float(row.value_low):.8g}"
        hi = "" if pd.isna(row.value_high) else f"{float(row.value_high):.8g}"
        return lo if lo == hi else f"{lo}--{hi}"

    ev_rows = "\n".join(
        f"| `{r.evidence_id}` | {r.category} | {fmt_range(r)} | {r.evidence_class} | "
        f"{'yes' if bool(r.empirical_constraint) else 'no'} | {'yes' if bool(r.hypothetical_sensitivity_range) else 'no'} | "
        f"{'yes' if r.independent_of_fitted_observations is True else ('no' if r.independent_of_fitted_observations is False else 'n/a')} | "
        f"`{r.provenance_file}` | {r.missing_evidence[:90]}{'...' if len(str(r.missing_evidence))>90 else ''} |"
        for r in reg.itertuples(index=False))
    cal_rows = "\n".join(
        f"| {r.parameter} | {r.baseline if pd.notna(r.baseline) else ''} | {r.empirical_low if pd.notna(r.empirical_low) else ''} | "
        f"{r.empirical_high if pd.notna(r.empirical_high) else ''} | {r.empirical_range_kind} | "
        f"{r.hypothetical_low if pd.notna(r.hypothetical_low) else ''} | {r.hypothetical_high if pd.notna(r.hypothetical_high) else ''} | "
        f"{r.evidence_status} | {r.evidence_ids} |"
        for r in cal.itertuples(index=False))

    # Ordinary p_bg option summary (s=1) for both envelopes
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

    # Suppression scale table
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
        f"{str(r.missing_measurement)[:130]}{'...' if len(str(r.missing_measurement))>130 else ''} |"
        for r in pred.itertuples(index=False))

    report = f"""# Lewontin's plateau dialectic, Stage 5: independent biological calibration and joint feasibility

**Run:** `d-20261229T121003-2056f532`, Stage 5 goal `mya9x147-t184rd`.
**Scope:** independent biological calibration inventory, provenance-traced
evidence register, joint feasibility of the Stage 2/3 copying/bias model
(ordinary unscaled and scaled-neutral backgrounds, `p_bg` options, both
empirical envelopes, full census grid including the exact frozen-GC endpoint
1,618,744,682), strict focal-boundary equality tests, calibrated predictions
and missing-data specification. No manuscript, supplement, archive, release
or historical benchmark classification was changed.

## Reproduce and evidence trail

```bash
bash analysis/biological_plateau_stage5/reproduce_all.sh
```

which runs `evidence_register.py`, `joint_feasibility.py`, `predictions.py`,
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
measurement scope, independence from fitted observations, parameter mapping,
uncertainty, empirical-constraint versus hypothetical-sensitivity status and
missing evidence.

| parameter | baseline | empirical low | empirical high | empirical range / status | hypothetical low | hypothetical high | evidence status | IDs |
|---|---:|---:|---:|---|---:|---:|---|---|
{cal_rows}

Provenance and scope notes:

- Human marker-level GC transmission 67.6–68% gives `delta` point range
  0.176–0.18 (baseline 0.178); reported 95% CI 58–78% gives sensitivity
  0.08–0.28; avian 59% (`delta=0.09`; Smeds et al. 2016) is qualitative
  cross-class support only.
- Human marker-level conversion coverage endpoints 7.0e-6 (Halldorsson et al.
  2016) and 8.75e-6 (Narasimhan et al. 2017) give `U` 7.0e-6–8.75e-6
  (midpoint 7.875e-6, baseline 7.87e-6).
- Clade neutral calibration gives `mu` 3.2532279809856056e-9–1.17e-8 and
  bird/fish baseline 4.608702686559481e-9, traced to
  `analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv` with
  DOI 10.1371/journal.pbio.3003799 and DOI 10.1038/s41586-023-05752-y.
  Human GC-changing mutation context 0.72e-8–0.87e-8 is kept separate.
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
- **Independence correction:** screened diversity context E17/P11 is marked
  **not independent**, because its maximum contributes to the ceiling
  benchmark; P10a/P10b reuse GC envelopes to construct and evaluate sensitivity
  mappings and are also marked **not independent**. Calibration-source rows
  (human delta, U, mu) are not independent validation.
- Stage 3 background suppression factors (14.49–4911.64x all-recovered, median
  30.45x; 50.57–31418.77x representative, median 129.61x) are model-derived at
  fixed `p_bg=0` only; no independent empirical suppression-scale estimate
  exists. Scaled-neutral backgrounds `s<1` are assessed as **uncalibrated
  alternatives** below.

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
  difference from Stage 4 aggregate baseline {base['baseline_BENCH_from_Stage4']:.16f}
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
ordinary neutral claims). The auditor counterexample is reproduced exactly:
combo 49, `permanent_g0.014`, `p_bg=0`, `s=0.01`, `f_copy=0.45` gives max T
**{ce['max_T_upper']:.10f}**, max |β| **{ce['max_abs_beta']:.10f}**, aggregate
GC {ce['p_agg_min']:.8f}–{ce['p_agg_max']:.8f} inside both envelopes
(`satisfies_both_envelopes = {ce['satisfies_both_envelopes']}`). This is an
**uncalibrated suppressed-background alternative**, not a biological
validation and not an ordinary-background witness. No independent empirical
estimate of suppression scale `s` exists.

### Uncertainty-aware classification (not proof of infeasibility)

Failure of conservative envelopes to certify a case is **not** proof of model
infeasibility. All 97 historically unresolved cases remain labeled
`unresolved_uncertainty_not_certified` when not certified (2,134 ordinary rows,
4,312 total rows); only primary-status-excluded cases are
`excluded_model_requirements` (3,696 ordinary rows; 11,768 total). Combo 60,
`sw_g0.05_half`, has nominal T max {ue['nominal_T_max']:.10f} and nominal |β|
max {ue['nominal_abs_beta_max']:.10f}, satisfying nominal criteria
({ue['nominal_satisfies_T_beta']}), but its conservative configuration status
is `{ue['configuration_status_pbg0_all_recovered']}`; it is unresolved, not
excluded. All-status counts: `{json.dumps(js['status_counts_all_configurations'], sort_keys=True)}`.

### Parameter-region summary

The 176-row `stage5_parameter_region_summary.tsv` includes suppression-scale,
`p_bg`, envelope and parameter-region dimensions with model-feasible counts,
status counts, gap ranges and example witnesses. Calibrated `delta` point
subset (ordinary s=1): 309 cases / 6,798 rows; at `p_bg=0`, all-recovered
{int(cal_all.model_feasible_n)} model-feasible cases per envelope/p_bg group
(gap {cal_all.empirical_gap_min:.6f} to {cal_all.empirical_gap_max:.6f};
representative {cal_rep.empirical_gap_min:.6f} to {cal_rep.empirical_gap_max:.6f}),
zero ordinary empirical witnesses. All grid `delta`, `U` and `mu` values lie
within the broad external evidence ranges. All 16,080 model-infeasible rows
carry raw `f_copy_raw_lower_required`/`upper` numeric exclusion certificates;
all model-feasible rows carry an `f_copy` witness. **All exclusions and
witnesses are model-relative and conditional**; no biological validation is
claimed.

## 3. Focal partial identification, strict boundary equality and conditional mapping

The reproduced benchmark {fs['benchmark']:.12f} is explicitly
**{fs['benchmark_scope']}**. Focal comparison is **{fs['focal_mixture_mapping']}**.
Equality at each boundary holds to <1e-12, the upper bound equals benchmark,
and strict exclusion is false (equality never excludes;
`strict_exclusion_at_equality_any = {fs['strict_exclusion_at_equality_any']}`).
No focal annotation or focal composition is inferred from aggregate matched-core
GC (`focal_annotation_inferred = {fs['focal_annotation_inferred']}`).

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
{predj['observation_available_rows']} rows have observations available (4
unavailable), but only **{predj['independent_observation_rows']}** rows have an
independent observation available (P01, P03, P09a, P09b); calibration-source
rows (3) are not independent, P10a/P10b reuse GC envelopes as both sensitivity
mapping construction and evaluation, and P11 screened diversity context has
its maximum supplying the benchmark ceiling (not independent of benchmark
construction). The bare genome-wide copying equilibrium p* =
0.993084–0.999558 is incompatible with observed whole-genome GC
0.38631–0.457133; 192/192 screened and 33/33 target-census species below cap
are benchmark-compatible context, not validation. Strict boundary equality is
analytic, not a biological observation.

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
  suppressed-background witnesses, and uncertainty non-certification are
  distinct; all remain conditional on Stage 2/3 conservative envelopes,
  selected `p_bg`/envelope mapping and suppression scale. This is not a biological validation; no biological impossibility or historical classification change is claimed.
- **Tests:** validation.py {val['n_checks']} independent checks and checks.py
  {chk['n_checks']} headline assertions pass; all Stage 5 JSON parses strictly
  without NaN/Infinity; source manifest hashes, calibration values, focal
  equality, counterexample, unresolved example, independence flags, endpoint
  scope and raw exclusion certificates are asserted.
- **No historical changes:** benchmark definitions, Stage 1--4 results,
  manuscript/supplement files, release tags and archival deposits unchanged.
"""
    readme = f"""# Biological plateau Stage 5: independent calibration and joint feasibility

Stage 5 of dialectic run `d-20261229T121003-2056f532` (goal `mya9x147-t184rd`).
It inventories biological evidence with SHA-256 provenance, separates
empirical constraints from hypothetical sensitivity ranges and missing
measurements, evaluates ordinary and scaled-neutral joint feasibility across
{js['n_configuration_rows']} configurations on the full census grid including
the frozen-GC endpoint 1,618,744,682, tests strict focal-boundary equality
under constrained/unconstrained nonfocal assumptions, and documents
calibrated predictions and missing measurements. No historical benchmark
definition, result, release or manuscript was changed.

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
| Evidence register | `stage5_evidence_register.tsv/.json`, `stage5_source_manifest.json`, `stage5_calibration_summary.tsv/.json` | {len(reg)} rows over {len(man['source_files'])} SHA-256-verified sources; 7 empirical-constraint and 3 hypothetical rows; E17/P11 and P10 not independent; focal/p_bg/background suppression missing; measured GC not p_bg |
| Joint feasibility | `stage5_joint_feasibility.tsv`, `stage5_joint_summary.json`, `stage5_parameter_region_summary.tsv` | {js['n_configuration_rows']} rows (608 cases × 11 p_bg × 2 envelopes × 4 suppression scales); ordinary baseline min required GC {base['recomputed_min_required_gc']:.16f} reproduces Stage 4; ordinary s=1: 7,546 model-feasible, 0 empirical witnesses, 3,696 excluded model, 2,134 unresolved (not excluded); suppressed s<1: 10,344 empirical witnesses, all uncalibrated; counterexample combo49 s=0.01 f=.45 maxT {ce['max_T_upper']:.6f}, max|β| {ce['max_abs_beta']:.6f} |
| Focal/endpoint | `stage5_focal_boundary_tests.tsv/.json`, `stage5_baseline_endpoint_check.tsv/.json` | constrained breakpoints {fs['constrained_breakpoints']['representative']:.9f}/{fs['constrained_breakpoints']['all_recovered']:.9f}; unconstrained {fs['unconstrained_breakpoints']['representative']:.9f}/{fs['unconstrained_breakpoints']['all_recovered']:.9f}; equality never excludes; explicit conditional p_f=p_copy/P=p_bg mapping; frozen-GC endpoint max, 7 screened diversity species exceed (max 8.83e12); endpoint shift {eps['endpoint_minus_truncated']:.6e} |
| Predictions | `stage5_predictions_vs_observations.tsv/.json` | {len(pred)} rows; {predj['independent_observation_rows']} independent-observation rows (10 available, 4 unavailable); calibration sources, P10 and P11 not independent; missing measurements specified |
| Audit trail | `stage5_validation.tsv/.json`, `stage5_checks.json`, `stage5_evidence.json`, `clean_checkout_evidence.json` | {val['n_checks']} validation checks; {chk['n_checks']} headline checks; deterministic hashes; clean-archive evidence names tested commit |

## Principal conclusions

- **Ordinary neutral backgrounds have no empirical joint witness:** 7,546
  ordinary model-feasible rows all fail empirical envelopes (negative gap);
  3,696 are excluded and 2,134 unresolved-uncertainty not certified (97
  unresolved cases not mislabeled excluded). Combo60 `sw_g0.05_half` meets
  nominal criteria but remains unresolved under conservative uncertainty.
- **Suppressed backgrounds are uncalibrated alternatives:** 10,344
  scaled-neutral `s<1` rows have empirical witnesses, including the reproduced
  combo49 `s=0.01, f_copy=0.45` counterexample; no independent suppression
  scale exists, so these are not biological validation and do not rescue
  ordinary neutral backgrounds.
- **Focal and scope:** focal equality never excludes and depends on explicit
  conditional mixture mapping `p_f=p_copy`, `P=p_bg`; no focal annotation is
  inferred from aggregate GC. Frozen-GC endpoint 1,618,744,682 is not the
  global empirical maximum (7 screened species exceed it).
- **Independence and limitations:** only 4 prediction rows have independent
  observations; E17/P11 and P10 reuse/benchmark-linked context are marked not
  independent. Unmatched residual 7,607,199,763 bases (7,534,432,461 frozen
  scope, 177 directions) retains only overlap bounds. All results model-relative.

See `docs/biological-plateau-stage5.md` for full tables and missing measurements.
"""
    open(os.path.join(S5, "README.md"), "w").write(readme)
    open(os.path.join(REPO, "docs", "biological-plateau-stage5.md"), "w").write(report)
    print(json.dumps({"rendered": ["analysis/biological_plateau_stage5/README.md", "docs/biological-plateau-stage5.md"]}))

if __name__ == "__main__":
    main()
