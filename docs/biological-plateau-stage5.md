# Lewontin's plateau dialectic, Stage 5: independent biological calibration and joint feasibility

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
`validation.py` (103 independent checks), `checks.py`
(59 headline assertions), `render_stage5_report.py` (regenerates
this report and the Stage 5 README) and `make_evidence.py`. All checks pass.
The short evidence record is `analysis/biological_plateau_stage5/stage5_evidence.json`.
The required discoveries note (headings `## Findings`, `## Surprises`,
`## Open questions`) is
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`.
`clean_checkout_evidence.json` is a separate follow-up clean-archive check
naming the tested package commit explicitly.

## 1. Independent evidence register and calibration

`stage5_evidence_register.tsv`/`.json` contains 22 evidence rows traced
to 20 SHA-256-verified source files in
`stage5_source_manifest.json`. Each row records evidence class, range kind,
empirical-constraint versus hypothetical-sensitivity status, independence from
fitted observations, parameter mapping, uncertainty, provenance file/hash and
missing measurement. `stage5_calibration_summary.tsv` summarizes the 11
parameter/quantity rows.

### Parameter calibration summary (empirical constraints separated from hypothetical and missing)

| parameter | baseline | empirical low | empirical high | empirical range / status | hypothetical low | hypothetical high | evidence status | IDs |
|---|---:|---:|---:|---|---:|---:|---|---|
| delta | 0.178 | 0.176 | 0.18 | human marker point range; CI sensitivity 0.08-0.28 |  |  | empirical cross-class human marker proxy; not within-class/universal | E01;E02;E03 |
| U | 7.87e-06 | 7e-06 | 8.75e-06 | human marker-level conversion coverage endpoints |  |  | empirical human proxy; marker-level not tract-resolved | E04 |
| mu | 4.608702686559481e-09 | 3.253227980985605e-09 | 1.17e-08 | clade neutral calibration range |  |  | clade calibration; primary clade citations not in Stage 1 table | E05;E06 |
| g | 0.05 |  |  | none | 0.0 | 0.5 | hypothetical/exploratory; no direct persistent within-class estimate (qualitative repair evidence E20 only) | E07;E20 |
| lambda | 2.22411117097e-09 |  |  | none | 0.0 |  | hypothetical/model-derived root scale; no direct measurement | E08 |
| f_copy |  |  |  | none | 0.0 | 1.0 | unmeasured mixture parameter; free interval solved in joint feasibility | E09 |
| f_focal |  |  |  | none |  |  | unmeasured; Stage 4 partial identification only | E10;E11 |
| p_f |  |  |  | none |  |  | unmeasured focal GC; cannot infer from aggregate matched-core GC | E11 |
| P_nonfocal | 0.4217215 | 0.38631 | 0.457133 | whole-genome assembly aggregate envelope |  |  | measured aggregate GC; mapping to nonfocal component only under decomposition assumption | E12;E20 |
| p_bg | 0.0 |  |  | none (model parameter; alternatives sensitivity only) | 0.0 | 1.0 | model parameter; p_bg=0 audited baseline; measured-GC alternatives are sensitivity assumptions | E16;E12;E13;E14 |
| background_suppression | 30.4546098529042 |  |  | model-derived range 14.49-4911.64 all recovered; 50.57-31418.77 representative |  |  | model-derived at fixed p_bg=0; no independent empirical measurement | E15a;E15b |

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
| `E01_delta_human_marker_point` | copying_bias | 0.176--0.18 | empirical_external | yes | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | No independent event-level tract-resolved or cross-species transmission estimate; within-c... |
| `E02_delta_human_CI_sensitivity` | copying_bias | 0.08--0.28 | empirical_external_uncertainty | no | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Tract/event-level confidence interval and independent cross-species estimate not available... |
| `E03_delta_avian_cross_class` | copying_bias | 0.09 | empirical_external_secondary | no | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Avian cross-class event-level denominator and within-class persistent bias are not measure... |
| `E04_U_human_marker_coverage` | copying_conversion_coverage | 7e-06--8.75e-06 | empirical_external | yes | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | No tract-resolved event coverage or cross-species universal conversion rate; marker-level ... |
| `E05_mu_clade_neutral` | mutation_rate | 3.253228e-09--1.17e-08 | empirical_clade_calibration | yes | no | yes | `analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv` | Clade calibration values have published DOI provenance in stage1_neutral_calibration.tsv; ... |
| `E06_mu_GC_changing_human_context` | mutation_rate | 7.2e-09--8.7e-09 | empirical_external_context | no | no | yes | `supplement-content.typ` | Not a symmetric-mutation estimate; no direct mapping to Stage 2 symmetric mu without mutat... |
| `E07_g_within_class_bias` | within_class_copying_bias | 0--0.5 | hypothetical_sensitivity | no | yes | n/a | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Direct reciprocal-orientation/generation-persistent b_GC transmission assay with adequate ... |
| `E08_lambda_shared_sign_flip` | switching_rate | 0-- | hypothetical_sensitivity | no | yes | n/a | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Direct persistent/sign-reversal transmission-passage or pedigree/tetrad measurement of wit... |
| `E09_f_copy_mixture_fraction` | focal_mixture |  | missing_evidence | no | no | n/a | `analysis/biological_plateau_stage3/stage3_model_summary.json` | Independent measurement of copying-affected site fraction and covariance with census/GC/ma... |
| `E10_f_focal_fraction` | focal_annotation |  | missing_evidence | no | no | n/a | `analysis/biological_plateau_stage4/stage4_focal_bounds.json` | Independent per-site focal copying/dispatching annotation or independently measured focal ... |
| `E11_p_f_focal_GC` | focal_annotation |  | missing_evidence | no | no | n/a | `analysis/biological_plateau_stage4/stage4_focal_bounds.json` | Independent per-site focal GC annotation; do not infer focal annotations from aggregate co... |
| `E12_P_nonfocal_whole_genome_GC` | nonfocal_GC | 0.38631--0.457133 | empirical_aggregate_observation | yes | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | No independent per-site focal/nonfocal decomposition; aggregate whole-genome GC does not m... |
| `E13_P_representative_matched_core_GC` | matched_core_GC | 0.38571094--0.45802665 | empirical_aggregate_observation | yes | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | No focal annotation; aggregate envelope only; unmatched residual per-site coordinates rema... |
| `E14_P_all_recovered_GC` | matched_core_GC | 0.304--0.84337349 | empirical_aggregate_observation | yes | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | Unmatched-residual per-site coordinates (7,607,199,763 bases) and sparse-subset compositio... |
| `E15a_background_suppression_all_recovered` | background_suppression | 14.488977--4911.6434 | model_derived_not_empirical | no | no | no | `analysis/biological_plateau_stage3/stage3_scaled_neutral_summary.json` | No independent empirical measurement of background diversity suppression or persistence; n... |
| `E15b_background_suppression_representative` | background_suppression | 50.565452--31418.77 | model_derived_not_empirical | no | no | no | `analysis/biological_plateau_stage3/stage3_scaled_neutral_summary.json` | No independent empirical suppression measurement. |
| `E16_p_bg_background_parameter` | background_model_parameter | 0--1 | model_parameter_policy | no | yes | n/a | `analysis/biological_plateau_stage3/stage3_model_summary.json` | Direct background-component composition measurement or joint decomposition of aggregate GC... |
| `E17_screened_aggregate_diversity_context` | aggregate_diversity_context | 1.8197878e-05--0.016426698 | empirical_aggregate_observation | no | no | yes | `analysis/biological_plateau_stage1/stage1_aggregate_observations.tsv` | Independent focal copying assays and species-specific demographic/recombination covariates... |
| `E18_unmatched_residual_coordinate_limitation` | measurement_limitation | 7.6071998e+09 | measurement_limitation | no | no | n/a | `analysis/biological_plateau_stage4/stage4_residual_bounds.json` | Complete cross-branch coordinate/mask crosswalk with per-base target/query coordinates for... |
| `E19_empirical_census_endpoint` | census_sampling | 1.6187447e+09 | empirical_design_anchor | yes | no | yes | `analysis/biological_plateau_stage3/stage3_model_summary.json` | Census uncertainty per species not propagated here; endpoint is the maximum observed censu... |
| `E20_observed_GC_envelope_source` | nonfocal_GC | 0.38631--0.457133 | empirical_aggregate_observation | no | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | No per-site focal/nonfocal decomposition or independent background parameter estimate. |
| `E20_experimental_within_class_repair_evidence` | within_class_copying_bias |  | empirical_external_limited | no | no | yes | `analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv` | No direct population/germline persistent directional within-class transmission estimate |b... |

## 2. Joint feasibility across the census range

Using the existing Stage 2/3 common-`f_copy` conservative T/β equations on the
4002-point dense log10 Nc grid (8.0–13.0; exact empirical endpoint
1,618,744,682 at log10 9.209178354656 and 969-point empirical subrange), every
one of 608 defined cases is evaluated at 11 `p_bg` background-composition
options and both empirical envelopes: 13376 configuration rows.
`p_bg=0` is the audited Stage 3 model-parameter optimum; `p_bg=0.5` is a
theoretical symmetric mutation-only baseline; measured whole-genome,
representative and all-recovered GC envelope low/mid/high values are
**sensitivity mappings of measured aggregate GC, not independent `p_bg`
estimates**.

### Audited baseline reproduction and exact endpoint

- Recomputed minimum required common upper GC envelope at `p_bg=0`:
  **0.9853552148008142**, absolute difference from the
  Stage 4 aggregate baseline 0.9853552148008142 is
  0.0e+00; reproduced to reported precision =
  True.
- Model-feasible cases 343/608, matching Stage 3's
  343 feasible cases and preserving Stage 3
  classifications `{supported: 343, excluded: 168, unresolved: 97}`.
- Empirical-census subrange minimum 0.9840995559337952
  matches Stage 3's 0.9840995559337952; exact endpoint is in the 4002 grid.
- Baseline `p_bg=0` gap ranges: all-recovered -0.155719
  to -0.141982 (median -0.148737);
  representative -0.541066 to -0.527329
  (median -0.534084).

### All `p_bg` options and both envelopes (all 90 grid combinations)

| p_bg option | p_bg | role | model-feasible/608 | all-recovered gap min/median/max | representative gap min/median/max | empirical witnesses |
|---|---:|---|---:|---:|---:|---:|
| p_bg_0_audited_baseline | 0.000000 | model_parameter_baseline_audited_Stage3 | 343 | -0.155719 / -0.148737 / -0.141982 | -0.541066 / -0.534084 / -0.527329 | 0 |
| p_bg_0.5_symmetric_neutral | 0.500000 | theoretical_symmetric_background_model | 343 | -0.155744 / -0.152876 / -0.148639 | -0.541091 / -0.538223 / -0.533986 | 0 |
| measured_whole_genome_gc_low | 0.386310 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155741 / -0.152268 / -0.147817 | -0.541088 / -0.537615 / -0.533164 | 0 |
| measured_whole_genome_gc_mid | 0.421721 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155742 / -0.152469 / -0.148091 | -0.541089 / -0.537816 / -0.533438 | 0 |
| measured_whole_genome_gc_high | 0.457133 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155743 / -0.152657 / -0.148347 | -0.541090 / -0.538004 / -0.533694 | 0 |
| measured_representative_matched_gc_low | 0.385711 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155741 / -0.152265 / -0.147813 | -0.541088 / -0.537612 / -0.533159 | 0 |
| measured_representative_matched_gc_mid | 0.421869 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155742 / -0.152470 / -0.148092 | -0.541089 / -0.537816 / -0.533439 | 0 |
| measured_representative_matched_gc_high | 0.458027 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155743 / -0.152662 / -0.148353 | -0.541090 / -0.538009 / -0.533700 | 0 |
| measured_all_recovered_gc_low | 0.304000 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155739 / -0.151879 / -0.147096 | -0.541085 / -0.537225 / -0.532443 | 0 |
| measured_all_recovered_gc_mid | 0.573687 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155746 / -0.153168 / -0.149104 | -0.541093 / -0.538515 / -0.534451 | 0 |
| measured_all_recovered_gc_high | 0.843373 | measured_aggregate_GC_sensitivity_mapping_not_p_bg_estimate | 343 | -0.155995 / -0.154214 / -0.150135 | -0.541342 / -0.539561 / -0.535482 | 0 |

Status counts across all 13376 rows:
`{"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 5830}`; model-feasible
rows 7546, empirical containment witnesses
**0** (`any_empirical_containment_witness =
False`). Every model-feasible row has a
reproducible feasible `f_copy` witness satisfying the conservative T/β
constraints, but all have negative empirical GC gap and therefore
`excluded_empirical_gc_upper_gap_negative`; the remaining
5830
rows have empty common-`f_copy` feasible intervals and are
`excluded_model_requirements`. No `excluded_no_empirical_composition_witness`
case arose because the empirical upper bound is below the minimum required GC
in every model-feasible row.

Calibrated `delta` point-estimate subset (309 cases / 6,798 rows): at `p_bg=0`
all-recovered, 173 model-feasible cases per
envelope/p_bg group, zero empirical witnesses, gap range
-0.155719 to -0.144320
(representative -0.541066 to
-0.529667). All grid `delta`, `U` and `mu` values lie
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
False`).

| envelope | nonfocal model | breakpoint f | upper at breakpoint | abs error | equality | strict at equality | f=0.12 upper | f=0.12 strict | f=0.12 unconstrained interval |
|---|---|---:|---:|---:|---|---:|---:|---|---|
| representative | constrained_whole_genome_envelope | 0.119718254195 | 0.985355214801 | 1.11e-16 | True | False | 0.9839487275 | True | 0.000000--1.000000 |
| representative | unconstrained_[0,1] | 0.464834041998 | 0.985355214801 | 0.00e+00 | True | False | 1.0000000000 | False | 0.000000--1.000000 |
| all_recovered | constrained_whole_genome_envelope | 0.762986637207 | 0.985355214801 | 0.00e+00 | True | False | 1.0000000000 | False | 0.000000--1.000000 |
| all_recovered | unconstrained_[0,1] | 0.855908084017 | 0.985355214801 | 0.00e+00 | True | False | 1.0000000000 | False | 0.000000--1.000000 |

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
| truncated_4001 | 4001 | 968 | False | 9.208750000000 | 0.988624759330 | 41 |
| exact_endpoint_4002 | 4002 | 969 | True | 9.209178354657 | 0.988627583271 | 41 |
| refined_8002 | 8002 | 1936 | True | 9.209178354657 | 0.988627583271 | 41 |

Truncated-grid threshold 0.988624759330; exact-endpoint
threshold 0.988627583271; shift
2.823941e-06; refined-minus-exact
0.0e+00; membership
[False, True, True]. The endpoint shift is negligible relative
to the empirical GC gap (≥0.141982).

## 5. Calibrated predictions versus independent observations and missing measurements

`stage5_predictions_vs_observations.tsv`/`.json` has 13 rows; status
counts: `{"analytic_identity_verified_no_biological_observation": 1, "calibration_source_not_independent_validation": 3, "compatible_context_not_model_validation": 1, "incompatible_bare_genome_wide_equilibrium": 1, "model_relative_exclusion_no_empirical_joint_witness": 1, "model_relative_exclusion_not_biological_validation": 2, "nonidentifiable_missing_data": 1, "not_testable_missing_independent_data": 2, "qualitative_direction_agrees_magnitude_lower": 1}`. Only
6 rows have an independent observation available
(4 rows have no independent observation;
calibration-source rows for human delta, U and mu are explicitly **not
independent validation**). Independent aggregate
observations show the bare genome-wide copying equilibrium p* = 0.993084–0.999558
is incompatible with observed whole-genome GC 0.38631–0.457133; observed
192/192 screened species and 33/33 target-census species below 0.01643 are
compatible context, not model validation. Strict focal-boundary equality is an
analytic identity, not a biological observation.

| prediction ID | comparison status | independent observation? | precise missing measurement |
|---|---|---|---|
| `P01_copying_class_frequency_vs_observed_GC` | incompatible_bare_genome_wide_equilibrium | True | Independent focal/spatial restriction fraction and opposing mutation-flux measurement. |
| `P02_delta_human_marker_calibration` | calibration_source_not_independent_validation | False | Independent tract/event-level and cross-species transmission estimate; direct persistent within-class |b_GC| or |b_AT| estimate. |
| `P03_delta_avian_external_check` | qualitative_direction_agrees_magnitude_lower | True | Event-level tract-resolved transmission bias and within-class b_AT/b_GC measurements across taxa. |
| `P04_U_conversion_coverage_calibration` | calibration_source_not_independent_validation | False | Tract-resolved event coverage and cross-species universal conversion rate; event denominator and marker weighting. |
| `P05_mu_clade_calibration` | calibration_source_not_independent_validation | False | Species-specific mutation rates and direct separation of symmetric-JC mutation from context/strand-dependent mutation. |
| `P06_within_class_bias_required_vs_missing_measurement` | not_testable_missing_independent_data | n/a | Paired reciprocal-orientation, generation-persistent b_GC assay; Stage 1 P1 requires an adequately powered design (n=11738 balanced transmis... |
| `P07_focal_fraction_and_GC_partial_identification` | nonidentifiable_missing_data | n/a | Independent per-site focal copying/dispatching annotation or independently measured focal fraction plus nonfocal composition. |
| `P08_background_suppression_vs_missing_measurement` | not_testable_missing_independent_data | n/a | Matched copying-versus-control assay or independent empirical background suppression measurement at fixed p_bg/GC/recombination; independent... |
| `P09a_joint_feasibility_baseline_all_recovered` | model_relative_exclusion_not_biological_validation | True | Per-site composition for 7,607,199,763 unmatched exact-core bases and independent focal annotations; no biological validation claimed. |
| `P09b_joint_feasibility_baseline_representative` | model_relative_exclusion_not_biological_validation | True | Independent focal annotations, p_bg component measurement, and unmatched-residual per-site coordinates. |
| `P10_p_bg_alternatives_joint_sweep` | model_relative_exclusion_no_empirical_joint_witness | True | Independent measurement of background-component composition p_bg, focal annotations, and unmatched residual per-site coordinates; p_bg alter... |
| `P11_empirical_diversity_context` | compatible_context_not_model_validation | True | Independent focal copying assays, species-specific demography/recombination covariates, and matched copying-vs-control contrasts. |
| `P12_strict_focal_boundary_equality` | analytic_identity_verified_no_biological_observation | n/a | Independent per-site focal annotation/measurement. |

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

- `validation.py`: 103 independent checks pass (including strict
  JSON validity, source manifest SHA-256 tracing, register-to-source value
  checks, joint classification consistency, independent sample recomputation
  from Stage 2/3 equations, focal equality recomputation, prediction checks,
  and discovery-note coverage).
- `checks.py`: 59 headline assertions pass.
- `make_evidence.py` hashes all code/output artifacts and records the evidence
  register, joint summary, predictions, report and discovery note.
