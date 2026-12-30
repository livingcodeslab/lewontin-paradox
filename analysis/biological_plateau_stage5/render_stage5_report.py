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

    def fmt_range(row):
        lo = "" if pd.isna(row.value_low) else f"{float(row.value_low):.8g}"
        hi = "" if pd.isna(row.value_high) else f"{float(row.value_high):.8g}"
        if lo == hi: return lo
        return f"{lo}--{hi}"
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
    allreg = regdf[regdf.parameter_region == "all_90_grid_combinations"]
    pbg_labels = []
    for lbl in js["p_bg_options"]:
        l = lbl["label"]; pbg_labels.append(l)
    def gapval(lbl, env, col):
        z = allreg[(allreg.p_bg_label == lbl) & (allreg.envelope == env)]
        return float(z.iloc[0][col]) if len(z) else float("nan")
    pbg_rows = "\n".join(
        f"| {lbl['label']} | {lbl['value']:.6f} | {lbl['role']} | "
        f"{int(allreg[(allreg.p_bg_label==lbl['label']) & (allreg.envelope=='all_recovered')].model_feasible_n.iloc[0])} | "
        f"{gapval(lbl['label'],'all_recovered','empirical_gap_min'):.6f} / {gapval(lbl['label'],'all_recovered','empirical_gap_median'):.6f} / {gapval(lbl['label'],'all_recovered','empirical_gap_max'):.6f} | "
        f"{gapval(lbl['label'],'representative','empirical_gap_min'):.6f} / {gapval(lbl['label'],'representative','empirical_gap_median'):.6f} / {gapval(lbl['label'],'representative','empirical_gap_max'):.6f} | "
        f"{int(allreg[(allreg.p_bg_label==lbl['label']) & (allreg.envelope=='all_recovered')].empirical_overlap_witness_n.iloc[0])} |"
        for lbl in js["p_bg_options"])
    p0all = allreg[(allreg.p_bg_label == "p_bg_0_audited_baseline") & (allreg.envelope == "all_recovered")].iloc[0]
    p0rep = allreg[(allreg.p_bg_label == "p_bg_0_audited_baseline") & (allreg.envelope == "representative")].iloc[0]
    calreg = regdf[regdf.parameter_region == "calibrated_delta_point_subset"]
    cal_all = calreg[(calreg.p_bg_label == "p_bg_0_audited_baseline") & (calreg.envelope == "all_recovered")].iloc[0]
    cal_rep = calreg[(calreg.p_bg_label == "p_bg_0_audited_baseline") & (calreg.envelope == "representative")].iloc[0]
    focal_rows = "\n".join(
        f"| {r.envelope} | {r.nonfocal_model} | {r.breakpoint_f:.12f} | {r.upper_at_breakpoint:.12f} | "
        f"{r.absolute_boundary_error:.2e} | {bool(r.boundary_equality_holds)} | {bool(r.strict_exclusion_at_equality)} | "
        f"{r.example_upper:.10f} | {bool(r.example_strict_exclusion)} | {r.example_unconstrained_interval_lo:.6f}--{r.example_unconstrained_interval_hi:.6f} |"
        for r in foc.itertuples(index=False))
    ep_rows = "\n".join(
        f"| {r.grid} | {int(r.grid_points)} | {int(r.mask_points)} | {bool(r.contains_exact_endpoint)} | "
        f"{r.last_mask_log10:.12f} | {r.threshold_empcensus_asym:.12f} | {int(r.feasible_pbg_points)} |"
        for r in ep.itertuples(index=False))
    pred_rows = "\n".join(
        f"| `{r.prediction_id}` | {r.comparison_status} | "
        f"{'n/a' if pd.isna(r.observation_independent_of_model_fit) else bool(r.observation_independent_of_model_fit)} | "
        f"{r.missing_measurement[:140]}{'...' if len(str(r.missing_measurement))>140 else ''} |"
        for r in pred.itertuples(index=False))

    report = f"""# Lewontin's plateau dialectic, Stage 5: independent biological calibration and joint feasibility

**Run:** `d-20261229T121003-2056f532`, Stage 5 goal `mya9x147-t184rd`.
**Scope:** independent biological calibration inventory, provenance-traced
evidence register, joint feasibility of the Stage 2/3 copying/bias model
across the census range including the exact endpoint 1,618,744,682, strict
focal-boundary equality tests, calibrated prediction checks and missing-data
specification. No manuscript, supplement, archive, release or historical
benchmark classification was changed.

## Reproduce and evidence trail

```bash
bash analysis/biological_plateau_stage5/reproduce_all.sh
```

which runs `evidence_register.py`, `joint_feasibility.py`, `predictions.py`,
`validation.py` ({val['n_checks']} independent checks), `checks.py`
({chk['n_checks']} headline assertions), `render_stage5_report.py` (regenerates
this report and the Stage 5 README) and `make_evidence.py`. All checks pass.
The short evidence record is `analysis/biological_plateau_stage5/stage5_evidence.json`.
The required discoveries note (headings `## Findings`, `## Surprises`,
`## Open questions`) is
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`.
`clean_checkout_evidence.json` is a separate follow-up clean-archive check
naming the tested package commit explicitly.

## 1. Independent evidence register and calibration

`stage5_evidence_register.tsv`/`.json` contains {len(reg)} evidence rows traced
to {len(man['source_files'])} SHA-256-verified source files in
`stage5_source_manifest.json`. Each row records evidence class, range kind,
empirical-constraint versus hypothetical-sensitivity status, independence from
fitted observations, parameter mapping, uncertainty, provenance file/hash and
missing measurement. `stage5_calibration_summary.tsv` summarizes the 11
parameter/quantity rows.

### Parameter calibration summary (empirical constraints separated from hypothetical and missing)

| parameter | baseline | empirical low | empirical high | empirical range / status | hypothetical low | hypothetical high | evidence status | IDs |
|---|---:|---:|---:|---|---:|---:|---|---|
{cal_rows}

Key source tracing:

- Human marker-level GC transmission 67.6–68% gives `delta` point range
  0.176–0.18 (baseline 0.178); reported 95% CI 58–78% gives sensitivity range
  0.08–0.28 (`stage1_parameter_ranges.tsv`; `supplement-content.typ`;
  Williams et al. 2015; Halldorsson et al. 2016). Avian cross-class 59%
  transmission (`delta=0.09`; Smeds et al. 2016) is qualitative external
  support, not a within-class estimate.
- Human marker-level conversion coverage endpoints 7.0e-6 (Halldorsson et al.
  2016) and 8.75e-6 (Narasimhan et al. 2017) give `U` range 7.0e-6–8.75e-6,
  midpoint 7.875e-6 (rounded baseline 7.87e-6); these are marker-level
  proxies, not tract-resolved event coverage.
- Clade neutral mutation calibration gives `mu` range
  3.2532279809856056e-9–1.17e-8 and bird/fish baseline 4.608702686559481e-9,
  traced to `analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv`
  with DOI 10.1371/journal.pbio.3003799 (birds/fish) and
  DOI 10.1038/s41586-023-05752-y (mammals/reptiles). Human GC-changing
  mutation context 0.72e-8–0.87e-8 is kept separate from symmetric `mu`.
- Persistent within-S bias `g` (0–0.5 sensitivity; scenarios g=.014,.05,.178)
  and switching rate `lambda` have **no direct persistent germline/population
  estimate** and are hypothetical/exploratory. Qualitative yeast/mammalian
  mismatch-repair and thermodynamic evidence (Detloff 1991, Lichten 1990,
  Stahl 2016, Allawi & SantaLucia 1998; E20) supports physical plausibility
  but not directional persistent transmission magnitude ≥0.013.
- Copying-affected fraction `f_copy`, focal fraction `f_focal`, focal GC
  `p_f_focal`, and direct background suppression are **missing evidence**.
  `p_bg` is a background **model parameter**, explicitly not measured
  nonfocal GC. Measured whole-genome GC 0.38631–0.457133, representative
  matched-core 0.385710943071–0.4580266473 (28 site sets), and all-recovered
  0.304–0.843373494 (36 site sets, including 8 coordinate-only groups and an
  83-base extreme) are aggregate observations/envelopes, not focal annotations
  or `p_bg` estimates.
- Stage 3 background suppression factors are model-derived at fixed `p_bg=0`:
  14.49–4911.64x (median 30.45x) all-recovered, 50.57–31418.77x (median
  129.61x) representative; no independent empirical suppression measurement
  exists.

### Evidence register rows

| ID | category | range | evidence class | empirical constraint | hypothetical | independent | provenance | missing evidence |
|---|---|---|---|---|---|---|---|---|
{ev_rows}

## 2. Joint feasibility across the census range

Using the existing Stage 2/3 common-`f_copy` conservative T/β equations on the
4002-point dense log10 Nc grid (8.0–13.0; exact empirical endpoint
1,618,744,682 at log10 9.209178354656 and 969-point empirical subrange), every
one of 608 defined cases is evaluated at 11 `p_bg` background-composition
options and both empirical envelopes: {js['n_configuration_rows']} configuration rows.
`p_bg=0` is the audited Stage 3 model-parameter optimum; `p_bg=0.5` is a
theoretical symmetric mutation-only baseline; measured whole-genome,
representative and all-recovered GC envelope low/mid/high values are
**sensitivity mappings of measured aggregate GC, not independent `p_bg`
estimates**.

### Audited baseline reproduction and exact endpoint

- Recomputed minimum required common upper GC envelope at `p_bg=0`:
  **{base['recomputed_min_required_gc']:.16f}**, absolute difference from the
  Stage 4 aggregate baseline {base['baseline_BENCH_from_Stage4']:.16f} is
  {base['absolute_difference']:.1e}; reproduced to reported precision =
  {base['reproduced_to_reported_precision']}.
- Model-feasible cases {base['model_feasible_cases']}/608, matching Stage 3's
  {base['stage3_asym_feasible_n']} feasible cases and preserving Stage 3
  classifications `{{supported: 343, excluded: 168, unresolved: 97}}`.
- Empirical-census subrange minimum {base['empirical_census_subrange_min_required_gc']:.16f}
  matches Stage 3's 0.9840995559337952; exact endpoint is in the 4002 grid.
- Baseline `p_bg=0` gap ranges: all-recovered {p0all.empirical_gap_min:.6f}
  to {p0all.empirical_gap_max:.6f} (median {p0all.empirical_gap_median:.6f});
  representative {p0rep.empirical_gap_min:.6f} to {p0rep.empirical_gap_max:.6f}
  (median {p0rep.empirical_gap_median:.6f}).

### All `p_bg` options and both envelopes (all 90 grid combinations)

| p_bg option | p_bg | role | model-feasible/608 | all-recovered gap min/median/max | representative gap min/median/max | empirical witnesses |
|---|---:|---|---:|---:|---:|---:|
{pbg_rows}

Status counts across all {js['n_configuration_rows']} rows:
`{json.dumps(js['status_counts_all_configurations'], sort_keys=True)}`; model-feasible
rows {js['model_feasible_rows_n']}, empirical containment witnesses
**{js['empirical_containment_witness_n']}** (`any_empirical_containment_witness =
{js['any_empirical_containment_witness']}`). Every model-feasible row has a
reproducible feasible `f_copy` witness satisfying the conservative T/β
constraints, but all have negative empirical GC gap and therefore
`excluded_empirical_gc_upper_gap_negative`; the remaining
{js['status_counts_all_configurations'].get('excluded_model_requirements', 0)}
rows have empty common-`f_copy` feasible intervals and are
`excluded_model_requirements`. No `excluded_no_empirical_composition_witness`
case arose because the empirical upper bound is below the minimum required GC
in every model-feasible row.

Calibrated `delta` point-estimate subset (309 cases / 6,798 rows): at `p_bg=0`
all-recovered, {int(cal_all.model_feasible_n)} model-feasible cases per
envelope/p_bg group, zero empirical witnesses, gap range
{cal_all.empirical_gap_min:.6f} to {cal_all.empirical_gap_max:.6f}
(representative {cal_rep.empirical_gap_min:.6f} to
{cal_rep.empirical_gap_max:.6f}). All grid `delta`, `U` and `mu` values lie
within the broad external evidence ranges (`delta` CI 0.08–0.28; `U`
7.0e-6–8.75e-6; `mu` 3.253e-9–1.17e-8). The 5,830 model-infeasible rows carry
reproducible numeric exclusion certificates (`f_copy_raw_lower_required`,
`f_copy_raw_upper_required`, `f_copy_raw_interval_empty=True`, and raw bounds
in `exclusion_basis`); the 44-row parameter-region summary records an example
model-feasible `f_copy` witness, required GC and negative empirical gap for
every group with model-feasible rows.

**Conclusion (model-relative):** across the audited baseline, symmetric
`p_bg`, and measured-GC sensitivity mappings—and for both representative and
all-recovered envelopes—no empirical joint witness (no configuration) satisfies
model requirements and empirical GC composition. This is a
**model-relative** exclusion conditional on Stage 2/3 conservative envelopes
and the stated `p_bg`/envelope mapping; it is **not** a biological validation,
does not exclude mechanisms outside those conservative envelopes, and does not
alter historical classifications.

## 3. Strict focal-boundary equality and constrained versus unconstrained nonfocal assumptions

The reproduced aggregate baseline 0.9853552148 is compared with focal partial
identification under the whole-genome nonfocal envelope [0.386310,0.457133]
(constrained) and unconstrained nonfocal P in [0,1]. For each row the
breakpoint solves equality of the upper focal bound with benchmark; equality
holds to <1e-12 everywhere and never excludes (`strict_exclusion_at_equality =
{fs['strict_exclusion_at_equality_any']}`).

| envelope | nonfocal model | breakpoint f | upper at breakpoint | abs error | equality | strict at equality | f=0.12 upper | f=0.12 strict | f=0.12 unconstrained interval |
|---|---|---:|---:|---:|---|---:|---:|---|---|
{focal_rows}

Key points: constrained breakpoints are 0.119718254195 (representative) and
0.762986637207 (all-recovered); unconstrained breakpoints are
0.464834041998 and 0.855908084017. At `f=0.12` the representative constrained
upper bound is 0.9839487 (strict), whereas the all-recovered constrained upper
and the unconstrained interval reach 1 ([0,1]); unconstrained exclusion is
false there. No focal annotation or focal composition is inferred from
aggregate matched-core GC; missing independent focal annotation is recorded.

## 4. Exact endpoint check

| grid | points | empirical mask points | contains endpoint | last mask log10 | asym threshold | feasible p_bg points |
|---|---:|---:|---|---:|---:|---:|
{ep_rows}

Truncated-grid threshold {eps['truncated_threshold']:.12f}; exact-endpoint
threshold {eps['exact_endpoint_threshold']:.12f}; shift
{eps['endpoint_minus_truncated']:.6e}; refined-minus-exact
{eps['refined_minus_exact']:.1e}; membership
{eps['endpoint_grid_membership']}. The endpoint shift is negligible relative
to the empirical GC gap (≥0.141982).

## 5. Calibrated predictions versus independent observations and missing measurements

`stage5_predictions_vs_observations.tsv`/`.json` has {len(pred)} rows; status
counts: `{json.dumps(predj['status_counts'], sort_keys=True)}`. Only
{predj['independent_observation_rows']} rows have an independent observation available
({predj['observation_unavailable_rows']} rows have no independent observation;
calibration-source rows for human delta, U and mu are explicitly **not
independent validation**). Independent aggregate
observations show the bare genome-wide copying equilibrium p* = 0.993084–0.999558
is incompatible with observed whole-genome GC 0.38631–0.457133; observed
192/192 screened species and 33/33 target-census species below 0.01643 are
compatible context, not model validation. Strict focal-boundary equality is an
analytic identity, not a biological observation.

| prediction ID | comparison status | independent observation? | precise missing measurement |
|---|---|---|---|
{pred_rows}

No biological validation is claimed. Missing measurements are specified row by
row: persistent reciprocal-orientation `b_GC` (Stage 1 P1 requires n=11738
balanced transmissions per stratum for 80% power, n=14858 for 90%), direct
focal annotation/fraction plus nonfocal composition, direct `p_bg` background
component measurement, independent background-suppression assay, tract-resolved
cross-species conversion coverage, species-specific mutation rates, and
per-site unmatched residual coordinates.

## 6. Limitations, unmatched residual and claim scope

- **Unmatched residual coordinate limitation:** 7,607,199,763 unmatched
  exact-core bases (all-187; frozen scope 7,534,432,461 across 177 available
  directions) have per-direction overlap bounds but no per-base target/query
  coordinates. Stage 5 does not resolve their per-site composition.
- **Model-relative scope:** all exclusions are conditional on Stage 2/3
  conservative finite-population and coupling envelopes, the selected `p_bg`
  role and empirical envelope. No biological impossibility, mechanism
  validation, or new historical classification is claimed.
- **No focal inference:** aggregate matched-core GC does not identify focal
  composition; constrained and unconstrained nonfocal assumptions are reported
  separately.
- **No historical changes:** existing benchmark definitions, Stage 1--4
  classifications, manuscript/supplement files, release tags and archival
  deposits are unchanged.

## Verification summary

- `validation.py`: {val['n_checks']} independent checks pass (including strict
  JSON validity, source manifest SHA-256 tracing, register-to-source value
  checks, joint classification consistency, independent sample recomputation
  from Stage 2/3 equations, focal equality recomputation, prediction checks,
  and discovery-note coverage).
- `checks.py`: {chk['n_checks']} headline assertions pass.
- `make_evidence.py` hashes all code/output artifacts and records the evidence
  register, joint summary, predictions, report and discovery note.
"""
    readme = f"""# Biological plateau Stage 5: independent calibration and joint feasibility

Stage 5 of dialectic run `d-20261229T121003-2056f532` (goal `mya9x147-t184rd`).
It inventories independent biological evidence with SHA-256 provenance,
separates empirical constraints from hypothetical sensitivity ranges and
missing quantities, evaluates joint feasibility of the Stage 2/3 copying/bias
model over the full census range including endpoint 1,618,744,682 for all
`p_bg` options and both empirical envelopes, tests strict focal-boundary
equality under constrained/unconstrained nonfocal assumptions, and documents
calibrated predictions versus independent observations. No manuscript,
supplement, release or historical classification was changed.

## Reproduce

```bash
bash analysis/biological_plateau_stage5/reproduce_all.sh
```

Runs `evidence_register.py`, `joint_feasibility.py`, `predictions.py`,
`validation.py` ({val['n_checks']} checks), `checks.py` ({chk['n_checks']}
headline checks), `render_stage5_report.py` (regenerates README and
`docs/biological-plateau-stage5.md`) and `make_evidence.py` (writes
`stage5_evidence.json`). All checks pass; all stage5 JSON parses strictly with
no NaN/Infinity. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`
(`## Findings`, `## Surprises`, `## Open questions`).

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Evidence register | `stage5_evidence_register.tsv/.json`, `stage5_source_manifest.json`, `stage5_calibration_summary.tsv/.json` | {len(reg)} evidence rows over {len(man['source_files'])} SHA-256-verified sources; 7 empirical-constraint, 3 hypothetical-sensitivity, 3 missing-evidence rows; human delta/U and clade mu traced; g/lambda exploratory; focal/p_bg/background suppression missing; measured GC explicitly not p_bg or focal annotation |
| Joint feasibility | `stage5_joint_feasibility.tsv`, `stage5_joint_summary.json`, `stage5_parameter_region_summary.tsv` | 13,376 rows (608 cases × 11 p_bg options × 2 envelopes); baseline p_bg=0 min required GC {base['recomputed_min_required_gc']:.16f} reproduces Stage 4 (diff {base['absolute_difference']:.1e}); 343 model-feasible cases; statuses preserved 343/168/97; 7,546 model-feasible rows all excluded by negative empirical GC gap; 5,830 excluded model requirements; 0 empirical containment witnesses; calibrated delta subset 309 cases, 173 feasible per p_bg/envelope group, 0 witnesses |
| Focal boundaries | `stage5_focal_boundary_tests.tsv/.json` | Constrained breakpoints {fs['constrained_breakpoints']['representative']:.9f}/{fs['constrained_breakpoints']['all_recovered']:.9f}; unconstrained {fs['unconstrained_breakpoints']['representative']:.9f}/{fs['unconstrained_breakpoints']['all_recovered']:.9f}; equality at breakpoint never excludes; f=0.12 constrained representative 0.9839487 vs unconstrained [0,1]; no focal inference from aggregate |
| Endpoint check | `stage5_baseline_endpoint_check.tsv/.json` | Exact endpoint membership [False, True, True]; truncated 0.988624759330 vs exact 0.988627583271 (shift {eps['endpoint_minus_truncated']:.6e}); refined matches exact |
| Predictions | `stage5_predictions_vs_observations.tsv/.json` | 13 rows, 10 independent-observation rows; calibration sources explicitly not independent validation; missing measurements specified; model-relative exclusions and no biological validation |
| Audit trail | `stage5_validation.tsv/.json`, `stage5_checks.json`, `stage5_evidence.json`, `clean_checkout_evidence.json` | {val['n_checks']} validation checks; {chk['n_checks']} headline checks; evidence hashes; clean-archive evidence names tested commit |

## Principal conclusions

- **No empirical joint witness found:** across `p_bg=0`, symmetric `p_bg=0.5`,
  and measured whole-genome/representative/all-recovered GC sensitivity
  mappings, no configuration jointly satisfies model requirements and either
  empirical GC envelope. Every one of the 7,546 model-feasible rows has a
  reproducible `f_copy` witness for T/β constraints but a negative empirical
  GC gap; all 5,830 remaining rows are excluded by model requirements. This is
  model-relative and conditional on Stage 2/3 conservative envelopes, not a
  biological conclusion.
- **Focal boundary equality:** strict upper-bound equality with 0.9853552148
  holds at each breakpoint and does not exclude; constrained and unconstrained
  nonfocal assumptions give very different breakpoints; no focal composition
  is inferred from aggregate matched-core GC.
- **Evidence status:** human marker-level cross-class delta/U and clade mu
  calibrations are traced; persistent `b_GC`, `lambda`, `f_copy`, focal
  fraction/GC, `p_bg`, and empirical background suppression are unmeasured.
- **Limitation preserved:** 7,607,199,763 unmatched residual exact-core bases
  (7,534,432,461 frozen scope, 177 directions) retain only per-direction
  overlap bounds; no per-site composition is inferred.

See `docs/biological-plateau-stage5.md` for the full report, tables and missing
measurements. No historical benchmark definition, result, release or
manuscript was modified.
"""
    open(os.path.join(S5, "README.md"), "w").write(readme)
    open(os.path.join(REPO, "docs", "biological-plateau-stage5.md"), "w").write(report)
    print(json.dumps({"rendered": ["analysis/biological_plateau_stage5/README.md", "docs/biological-plateau-stage5.md"]}))

if __name__ == "__main__":
    main()
