# Lewontin's plateau dialectic, Stage 5: independent biological calibration and joint feasibility

**Run:** `d-20261229T121003-2056f532`, Stage 5 goal `mya9x147-t184rd`.
**Scope:** independent biological calibration inventory, provenance-traced
evidence register, joint feasibility of the Stage 2/3 copying/bias model
(ordinary unscaled and scaled-neutral backgrounds, `p_bg` options, both
empirical envelopes, full census grid including the exact frozen-GC endpoint
1,618,744,682), strict focal-boundary equality tests, calibrated predictions
and missing-data specification. No manuscript, supplement, archive, release
or historical benchmark classification was changed.

## Plateau criterion and coupling-transfer assumption

- **Primary criterion (DIRECTION.md):** `T <= 0.01643` and
  `|beta| <= 0.1` where `beta = d log T / d log Nc`, over
  `Nc = 10^8..10^13` including uncertainty. The original `0 <= beta <= 0.1`
  criterion, finite-population correction sign and their uncertainty are
  retained as separate diagnostics; historical Stage 7 classifications are
  unchanged.
- **Conditional-slice coupling-transfer assumption:** the Stage 7 coupling
  envelope transfer (T diversity allowance `3.0e-06`,
  T-slope allowance `1.0e-06` per decade,
  converted to beta allowance `1e-6/(T*ln(10))`, baseline scale
  `1.0`) is an assumption, **not empirically
  calibrated** (`calibrated = False`). All Stage 5 joint, nominal,
  uncertainty and focal classifications are conditional on this conservative
  envelope transfer and Stage 2/3 finite-population envelopes.
- `Nc` is census population size used as a proxy; evidence thresholds remain
  model-relative, not biological validation.

## Reproduce and evidence trail

```bash
bash analysis/biological_plateau_stage5/reproduce_all.sh
```

runs `evidence_register.py`, `joint_feasibility.py`, `predictions.py`,
`validation.py` (174 independent checks), `checks.py`
(124 headline assertions), `render_stage5_report.py` and
`make_evidence.py`. All checks pass. Evidence record:
`analysis/biological_plateau_stage5/stage5_evidence.json`. Required discovery
note (`## Findings`, `## Surprises`, `## Open questions`):
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`.
`clean_checkout_evidence.json` is a separate clean-archive verification naming
its tested package commit explicitly.

## 1. Evidence register and calibration

`stage5_evidence_register.tsv`/`.json` has 28 evidence rows traced to
23 SHA-256-verified source files in
`stage5_source_manifest.json`; `stage5_calibration_summary.tsv` summarizes 11
parameter/quantity rows. Each row records provenance file/hash/locator,
measurement scope, independence from fitted observations, mapping, uncertainty,
empirical-constraint versus hypothetical-sensitivity status and missing
evidence.

| parameter | baseline | empirical low | empirical high | empirical range / status | hypothetical low | hypothetical high | evidence status | IDs |
|---|---:|---:|---:|---|---:|---:|---|---|
| delta | 0.178 | 0.176 | 0.18 | human marker point range; CI sensitivity 0.08-0.28 |  |  | empirical cross-class human marker proxy; independent sperm/E21 and Icelandic conditional E22 observations also recorded | E01;E02;E03;E21;E22 |
| U | 7.87e-06 | 7e-06 | 8.75e-06 | human marker-level aggregate conversion coverage; component U unidentified without f_copy mapping |  |  | empirical aggregate marker coverage; component calibration unidentified (E23); Williams 5.9e-6 per-meiosis point enters comparable-denominator sensitivity only (E24); Palamara ~6e-6 recorded as non-independent consensus assessment (E26) | E04;E23;E24;E26 |
| mu | 4.608702686559481e-09 | 3.253227980985605e-09 | 1.17e-08 | clade neutral calibration range |  |  | clade calibration; primary clade citations not in Stage 1 table; independent human mutation spectrum 80.69-84.24% vs symmetric 66.67% recorded (E25); E06 GC-to-AT context range is an explicit assumption in manuscript-content.typ line 915, not empirical | E05;E06;E25 |
| g | 0.05 |  |  | none | 0.0 | 0.5 | hypothetical/exploratory; no direct persistent within-class estimate (qualitative repair evidence E20 only) | E07;E20 |
| lambda | 2.22411117097e-09 |  |  | none | 0.0 |  | hypothetical/model-derived root scale; no direct measurement | E08 |
| f_copy |  |  |  | none | 0.0 | 1.0 | unmeasured mixture parameter; free interval solved in joint feasibility | E09 |
| f_focal |  |  |  | none |  |  | unmeasured; Stage 4 partial identification only | E10;E11 |
| p_f |  |  |  | none |  |  | unmeasured focal GC; cannot infer from aggregate matched-core GC | E11 |
| P_nonfocal | 0.4217215 | 0.38631 | 0.457133 | whole-genome assembly aggregate envelope |  |  | measured aggregate GC; mapping to nonfocal component only under decomposition assumption | E12;E20 |
| p_bg | 0.0 |  |  | none (model parameter; alternatives sensitivity only) | 0.0 | 1.0 | model parameter; p_bg=0 audited baseline; measured-GC alternatives are sensitivity assumptions | E16;E12;E13;E14 |
| background_suppression | 30.4546098529042 |  |  | model-derived range 14.49-4911.64 all recovered; 50.57-31418.77 representative |  |  | model-derived at fixed p_bg=0; no independent empirical measurement | E15a;E15b |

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
  minimum-GC model witness `fw`: 18
  of 10344 stored empirical witness midpoints fall in
  the aggregate range, and 309
  configurations admit a common fraction satisfying coverage and conservative
  GC/model constraints (156
  calibrated delta-point; all 309 all-recovered, none representative); the
  minimum-GC `fw` diagnostic is 11078
  of 37424. E04 is not treated as a direct component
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
  **3,188 configurations** accommodate that rate,
  including **2,912 outside** the
  309-row E04 reported
  coverage screen (276 overlap;
  1,523 calibrated delta-point; all
  all-recovered/none representative). Under the general aggregate mutation
  mapping `mu*[1-(1-f)(2p_bg-1)^2/3]`, **339
  rows** (141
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
| `E01_delta_human_marker_point` | copying_bias | 0.176--0.18 | empirical_external | yes | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | No independent event-level tract-resolved or cross-species transmission estimate; wit... |
| `E02_delta_human_CI_sensitivity` | copying_bias | 0.08--0.28 | empirical_external_uncertainty | no | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Tract/event-level confidence interval and independent cross-species estimate not avai... |
| `E03_delta_avian_cross_class` | copying_bias | 0.09 | empirical_external_secondary | no | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Avian cross-class event-level denominator and within-class persistent bias are not me... |
| `E04_U_human_marker_coverage` | copying_conversion_coverage | 7e-06--8.75e-06 | empirical_external | yes | no | yes | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | No tract-resolved event coverage, no independent f_copy measurement, and no cross-spe... |
| `E23_U_copying_component_unidentified` | copying_conversion_coverage |  | missing_evidence | no | no | n/a | `supplement-content.typ` | Independent measurement of f_copy and/or component-level copying-event coverage; trac... |
| `E24_williams2015_pedigree_conversion_rate` | copying_conversion_coverage | 5.9e-06 | empirical_external_denominator_sensitivity | yes | no | yes | `main.md` | Published confidence interval/aspects and explicit per-generation denominator reconci... |
| `E26_palamara2015_ibd_tmrca_conversion_rate` | copying_conversion_coverage | 6e-06 | empirical_external_consensus_assessment | yes | no | yes | `main.md` | Primary-paper confidence interval, cohort-overlap/independence audit relative to Will... |
| `E05_mu_clade_neutral` | mutation_rate | 3.253228e-09--1.17e-08 | empirical_clade_calibration | yes | no | yes | `analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv` | Clade calibration values have published DOI provenance in stage1_neutral_calibration.... |
| `E06_mu_GC_changing_human_context` | mutation_rate | 7.2e-09--8.7e-09 | assumed_context_sensitivity_not_empirical | no | no | n/a | `supplement-content.typ` | Primary empirical citation/measurement for the GC-to-AT range; not a symmetric-mutati... |
| `E25_icelandic_de_novo_mutation_spectrum` | mutation_spectrum | 0.8069--0.8424 | empirical_external_independent_observation | yes | no | yes | `analysis/passenger/passenger_check.py` | Per-class/context mutation rates mapped to the Stage 2 symmetric model, clade-compara... |
| `E07_g_within_class_bias` | within_class_copying_bias | 0--0.5 | hypothetical_sensitivity | no | yes | n/a | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Direct reciprocal-orientation/generation-persistent b_GC transmission assay with adeq... |
| `E08_lambda_shared_sign_flip` | switching_rate | 0-- | hypothetical_sensitivity | no | yes | n/a | `analysis/biological_plateau_stage1/stage1_parameter_ranges.tsv` | Direct persistent/sign-reversal transmission-passage or pedigree/tetrad measurement o... |
| `E09_f_copy_mixture_fraction` | focal_mixture |  | missing_evidence | no | no | n/a | `analysis/biological_plateau_stage3/stage3_model_summary.json` | Independent measurement of copying-affected site fraction and covariance with census/... |
| `E10_f_focal_fraction` | focal_annotation |  | missing_evidence | no | no | n/a | `analysis/biological_plateau_stage4/stage4_focal_bounds.json` | Independent per-site focal copying/dispatching annotation or independently measured f... |
| `E11_p_f_focal_GC` | focal_annotation |  | missing_evidence | no | no | n/a | `analysis/biological_plateau_stage4/stage4_focal_bounds.json` | Independent per-site focal GC annotation; do not infer focal annotations from aggrega... |
| `E12_P_nonfocal_whole_genome_GC` | nonfocal_GC | 0.38631--0.457133 | empirical_aggregate_observation | yes | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | No independent per-site focal/nonfocal decomposition; aggregate whole-genome GC does ... |
| `E13_P_representative_matched_core_GC` | matched_core_GC | 0.38571094--0.45802665 | empirical_aggregate_observation | yes | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | No focal annotation; aggregate envelope only; unmatched residual per-site coordinates... |
| `E14_P_all_recovered_GC` | matched_core_GC | 0.304--0.84337349 | empirical_aggregate_observation | yes | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | Unmatched-residual per-site coordinates (7,607,199,763 bases) and sparse-subset compo... |
| `E15a_background_suppression_all_recovered` | background_suppression | 14.488977--4911.6434 | model_derived_not_empirical | no | no | no | `analysis/biological_plateau_stage3/stage3_scaled_neutral_summary.json` | No independent empirical measurement of background diversity suppression or persisten... |
| `E15b_background_suppression_representative` | background_suppression | 50.565452--31418.77 | model_derived_not_empirical | no | no | no | `analysis/biological_plateau_stage3/stage3_scaled_neutral_summary.json` | No independent empirical suppression measurement or estimate of suppression scale s. |
| `E16_p_bg_background_parameter` | background_model_parameter | 0--1 | model_parameter_policy | no | yes | n/a | `analysis/biological_plateau_stage3/stage3_model_summary.json` | Direct background-component composition measurement or joint decomposition of aggrega... |
| `E17_screened_aggregate_diversity_context` | aggregate_diversity_context | 1.8197878e-05--0.016426698 | empirical_aggregate_context_not_independent_of_benchmark | no | no | no | `analysis/biological_plateau_stage1/stage1_aggregate_observations.tsv` | Independent focal copying assays and species-specific demographic/recombination covar... |
| `E18_unmatched_residual_coordinate_limitation` | measurement_limitation | 7.6071998e+09 | measurement_limitation | no | no | n/a | `analysis/biological_plateau_stage4/stage4_residual_bounds.json` | Complete cross-branch coordinate/mask crosswalk with per-base target/query coordinate... |
| `E19_empirical_census_endpoint` | census_sampling | 1.6187447e+09 | empirical_design_anchor | yes | no | yes | `analysis/biological_plateau_stage3/stage3_model_summary.json` | Census uncertainty per species not propagated here; scope is the frozen GC subset, no... |
| `E20_observed_GC_envelope_source` | nonfocal_GC | 0.38631--0.457133 | empirical_aggregate_observation | no | no | yes | `analysis/biological_plateau_stage3/stage3_bounds_summary.json` | No per-site focal/nonfocal decomposition or independent background parameter estimate... |
| `E21_schweiger2026_sperm_converted_SNP_GC_bias` | copying_bias | 0.084--0.13 | empirical_external_independent_observation | no | no | yes | `supplement-content.typ` | Event-level whole-tract copying probability, non-human/cross-species replication, and... |
| `E22_palsson2025_icelandic_pedigree_cotransmission` | copying_bias | 0.578--0.668 | empirical_external_conditional_observation | no | no | yes | `supplement-content.typ` | Unselected event-level directional transmission estimate, direct within-class b_GC/b_... |
| `E20_experimental_within_class_repair_evidence` | within_class_copying_bias |  | empirical_external_limited | no | no | yes | `analysis/molecular_origins_stage5/stage5_evidence_matrix.tsv` | No direct population/germline persistent directional within-class transmission estima... |

## 2. Joint feasibility: ordinary versus suppressed backgrounds, `p_bg` and envelope sweeps

The Stage 2/3 conservative common-`f_copy` T/β equations are evaluated on the
4002-point dense log10 Nc grid (8.0–13.0; exact frozen-GC endpoint
1,618,744,682 at log10 9.209178354656; 969-point empirical subrange) for 608
cases × 11 `p_bg` options × 2 empirical envelopes × 4 background suppression
scales (`s=1` ordinary neutral; `s=0.1,0.01,0.001` scaled-neutral retaining
elasticity) = **53504 configuration rows**. `p_bg=0` is
the audited Stage 3 model-parameter optimum; `p_bg=0.5` is a theoretical
symmetric neutral baseline; measured-GC values are sensitivity mappings only,
not independent `p_bg` estimates.

### Audited baseline reproduction (ordinary s=1, p_bg=0)

- Recomputed minimum required common upper GC: **0.9853552148008142**;
  difference from Stage 4 baseline 0.9853552148008142
  is 0.0e+00; reported precision reproduced =
  True.
- Model-feasible cases 343/608, matching Stage 3
  feasible 343; Stage 3 classifications preserved
  `{supported: 343, excluded: 168, unresolved: 97}` unchanged.
- Empirical-census subrange minimum 0.9840995559337952
  matches Stage 3's 0.9840995559337952; exact endpoint included.
- Baseline ordinary `p_bg=0` gaps: all-recovered -0.155719
  to -0.141982 (median -0.148737);
  representative -0.541066 to -0.527329
  (median -0.534084).

### Ordinary unscaled neutral backgrounds (s=1): p_bg options and envelopes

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

Ordinary neutral subset (s=1, 13376 rows): model-feasible rows
7546, empirical containment witnesses
**0**, statuses
`{"excluded_empirical_gc_upper_gap_negative": 7546, "excluded_model_requirements": 3696, "unresolved_uncertainty_not_certified": 2134}`. **There is no empirical joint witness for any ordinary unscaled neutral configuration**; the 7,546
model-feasible rows all have negative empirical GC gap and are
`excluded_empirical_gc_upper_gap_negative`.

### Scaled-neutral alternatives (s<1): uncalibrated sensitivity only

| scale label | s | model type | rows | model-feasible | empirical witnesses | all-recovered / representative witnesses | status counts |
|---|---:|---|---:|---:|---:|---:|---|
| ordinary_neutral_unscaled | 1 | ordinary_neutral_unscaled | 13376 | 7546 | 0 | 0 / 0 | {'excluded_empirical_gc_upper_gap_negative': 7546, 'excluded_model_requirements': 3696, 'unresolved_uncertainty_not_certified': 2134} |
| scaled_neutral_s0.001_uncalibrated | 0.001 | scaled_neutral_uncalibrated_alternative | 13376 | 11286 | 6466 | 5082 / 1384 | {'excluded_empirical_gc_upper_gap_negative': 4795, 'excluded_model_requirements': 2068, 'excluded_no_empirical_composition_witness': 9, 'feasible_joint_witness_and_empirical_overlap': 6466, 'unresolved_nominal_witness_conservative_uncertainty': 7, 'unresolved_optimistic_uncertainty_conservative_exclusion': 9, 'unresolved_uncertainty_not_certified': 22} |
| scaled_neutral_s0.01_uncalibrated | 0.01 | scaled_neutral_uncalibrated_alternative | 13376 | 11046 | 3878 | 3720 / 158 | {'excluded_empirical_gc_upper_gap_negative': 7124, 'excluded_model_requirements': 2308, 'excluded_no_empirical_composition_witness': 26, 'feasible_joint_witness_and_empirical_overlap': 3878, 'unresolved_nominal_witness_conservative_uncertainty': 11, 'unresolved_optimistic_uncertainty_conservative_exclusion': 7, 'unresolved_uncertainty_not_certified': 22} |
| scaled_neutral_s0.1_uncalibrated | 0.1 | scaled_neutral_uncalibrated_alternative | 13376 | 7546 | 0 | 0 / 0 | {'excluded_empirical_gc_upper_gap_negative': 7546, 'excluded_model_requirements': 3696, 'unresolved_uncertainty_not_certified': 2134} |

Across `s<1` (40128 rows) there are **10344**
empirical containment witnesses (all uncalibrated alternatives; none are
ordinary neutral claims). The counterexample is reproduced exactly: combo 49,
`permanent_g0.014`, `p_bg=0`, `s=0.01`, `f_copy=0.45` gives max T
**0.0099325844**, max |β| **0.0815517945**, aggregate
GC 0.44950258–0.44950705 inside both envelopes
(`satisfies_both_envelopes = True`). This is an
**uncalibrated suppressed-background alternative**, not a biological
validation and not an ordinary-background witness; no independent empirical
estimate of suppression scale `s` exists.

### Uncertainty-aware classification and nominal-witness correction

Failure of conservative envelopes to certify a case is **not** proof of model
infeasibility. All 97 historically unresolved cases remain labeled
`unresolved_uncertainty_not_certified` when not certified (2,134 ordinary rows,
4,312 total rows); only primary-status-excluded cases are
`excluded_model_requirements` (3,696 ordinary rows; 11,768 total). Combo 60,
`sw_g0.05_half`, has nominal T max 0.0108254817 and nominal |β|
max 0.0999797666, satisfying nominal criteria
(True), but its conservative configuration status
is `unresolved_uncertainty_not_certified`; it is unresolved, not
excluded.

In addition, **18 configurations** previously labeled
`excluded_empirical_gc_upper_gap_negative` satisfy nominal central T/β criteria
plus empirical GC containment and are explicitly reclassified
`unresolved_nominal_witness_conservative_uncertainty` (by envelope:
{'all_recovered': 13, 'representative': 5}; by suppression scale: {'0.01': 11, '0.001': 7};
listed in `stage5_nominal_witnesses.tsv`). Auditor example combo 31, permanent
`g=.014`, `p_bg=.38631`, `s=.001`, `f_copy=.11693`, gives nominal max T
**0.0019732444**, nominal max |β| **0.0999351565**,
GC 0.45797646–0.45797730; its
conservative |β| upper bound is **0.1001759531**
(slightly above 0.1), so it is conservative non-certification, not
demonstrated incompatibility. All-status counts:
`{"excluded_empirical_gc_upper_gap_negative": 27011, "excluded_model_requirements": 11768, "excluded_no_empirical_composition_witness": 35, "feasible_joint_witness_and_empirical_overlap": 10344, "unresolved_nominal_witness_conservative_uncertainty": 18, "unresolved_optimistic_uncertainty_conservative_exclusion": 16, "unresolved_uncertainty_not_certified": 4312}`.

### Parameter-region summary and exclusion certificates

The 176-row `stage5_parameter_region_summary.tsv` includes suppression-scale,
`p_bg`, envelope and parameter-region dimensions with model-feasible counts,
status counts, gap ranges and example witnesses. Calibrated `delta` point
subset (ordinary s=1): 309 cases / 6,798 rows; at `p_bg=0`, all-recovered
173 model-feasible cases per envelope/p_bg group
(gap -0.155719 to -0.144320;
representative -0.541066 to -0.529667),
zero ordinary empirical witnesses. All grid `delta`, `U` and `mu` values lie
within the broad external evidence ranges. The **16,080 rows with empty
conservative common-f intervals** comprise 11768
primary-status-excluded rows and 4312
unresolved-uncertainty rows (the latter are **not** proof of model
infeasibility); each carries raw `f_copy_raw_lower_required`/`upper` numeric
certificates. The **18**
nominal-witness rows are conservative non-certifications, not exclusions.
The full documented Stage 2 uncertainty envelope includes non-coupling
`T_err_base`/`beta_err_base` and coupling allowances; the previous narrow
`±3e-6` constant-shift test omitted non-coupling uncertainty. A **full-envelope
optimistic existence check** allows `T_copy(x) ∈ [Tlo(x),Thi(x)]` and
`beta_copy(x) ∈ [Blo(x),Bhi(x)]` pointwise (Stage 2 coherent bounds) plus
empirical GC containment. It finds **11
full-envelope witnesses** among the **16** rows in
`unresolved_optimistic_uncertainty_conservative_exclusion` (by envelope:
{'representative': 9, 'all_recovered': 7}; by suppression scale: {'0.001': 9, '0.01': 7}; table
`stage5_optimistic_witnesses.tsv`). **3
previously excluded rows are reclassified**: combos 33, 49 and 83
(`permanent_g0.05`, `s=.01`, all-recovered). Auditor-style combo 33,
`p_bg=.5`, `f_copy=.688461`, with a `+2e-5` copying-diversity perturbation
within its non-coupling allowance gives max T **0.007071971**, max |β|
**0.099960574**, GC 0.843364228–0.843373098;
the full-envelope box witness at `f_copy=0.688241` gives max T
**0.007074173**, max |β| **0.099915836**, GC
0.843254552–0.843263419. The remaining
**5** prior permissive-boundary rows
are retained unresolved as conservative non-certifications without a
full-envelope witness (marked false in `optimistic_full_envelope_feasible`);
they are not excluded because the permissive boundary flag plus failed
conservative certification is not a proof of incompatibility. **No
excluded-status row has a full-envelope witness or a permissive boundary
flag.** Only rows with empirical GC gap negative and nominal and both
uncertainty tests failing retain `excluded_empirical_gc_upper_gap_negative`
(27011 rows). All
model-feasible rows carry an `f_copy` witness. **All exclusions and witnesses
are model-relative and conditional on the conservative envelopes and
coupling-transfer assumption**; no biological validation is claimed.

### Coverage calibration mapping (E04 aggregate vs E23 component)

`U_aggregate = f_copy * U_component` under equal site sampling and mutation-only
background. Human marker-level evidence [7e-06, 8.75e-06]
is aggregate coverage; component coverage is unidentified without independent
`f_copy` (unidentified_without_independent_f_copy). At headline combo49 fixed
`f_copy=0.45` and U=7.87e-6, implied aggregate is
**3.5415e-06**, below the evidence
range; observed aggregate 7.0e-6–8.75e-6 would imply component
15.56e-6–19.44e-6 at f=.45. Coverage is tested jointly at the same common
fraction as conservative model and empirical GC constraints, **not** at the
minimum-GC model witness `fw`: 18
of 10344 stored empirical witness midpoints fall in
the aggregate range (the earlier count of 8 used `fw` incorrectly), and
**309 configurations admit a
common fraction** satisfying coverage and conservative GC/model constraints
(156 within the calibrated
delta-point subset; all 309
all-recovered, none representative). Example common-fraction witness: combo
2 `permanent_g0.014`, U=8.75e-06,
common interval 0.800000–0.844680
(witness 0.822340). The diagnostic minimum-GC `fw` count
is 11078 of
37424 model-feasible rows. This corrects the earlier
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
**3,188 configurations** accommodate the rate,
**2,912 outside** the
309-row E04 reported coverage
screen (276 overlap;
1,523 calibrated delta-point; all
all-recovered, none representative; by suppression scale:
{'0.001': 1927, '0.01': 1261}; by component U grid:
{'8.75e-06': 2278, '7.87e-06': 624, '7e-06': 286}). Applying the general Stage 2 p_bg aggregate
mutation mapping flags **339 of these
3,188 rows** (141
calibrated-delta; 2,849 within E05
scope, 1,382
calibrated) as `unresolved_williams_mu_aggregate_below_E05_lower_scope`
({'williams_mu_aggregate_within_E05_scope': 2849, 'unresolved_williams_mu_aggregate_below_E05_lower_scope': 339}; by p_bg:
{'p_bg_0_audited_baseline': 112, 'measured_all_recovered_gc_low': 59, 'measured_whole_genome_gc_low': 28, 'measured_whole_genome_gc_mid': 28, 'measured_whole_genome_gc_high': 28, 'measured_representative_matched_gc_low': 28, 'measured_representative_matched_gc_mid': 28, 'measured_representative_matched_gc_high': 28}). Palamara et al. 2015 (E26;
`main.md` lines 359,411,605-616,1075) estimates ~6e-6/bp/meiosis by IBD
tMRCA regression: external to fitted observations but **not independent** of
the Williams/Halldorsson human consensus (shared human data/calibration
scope), with only comparable-denominator aggregate-coverage applicability;
its conditional sensitivity accommodates 2,895 rows
(2,617 outside E04 screen;
278 overlap;
1,406 calibrated). Joint mutation-scope
testing on those 2,895 configurations identifies
**296 rows below E05 lower**
(123 calibrated),
explicitly classified `unresolved_palamara_mu_aggregate_below_E05_lower_scope`;
2,599 remain
`palamara_mu_aggregate_within_E05_scope`
(1,283 calibrated);
43 configurations
(24
calibrated) are outside both E04 and Williams coverage screens
({'palamara_mu_aggregate_within_E05_scope': 2599, 'unresolved_palamara_mu_aggregate_below_E05_lower_scope': 296}). This conditional sensitivity is not
independent validation and does not replace E04 or the E23 unidentified
component diagnosis.

### Aggregate mutation-scope mapping of mu (E05)

Under the Stage 2 asymmetric background equations the general aggregate
mutation rate is **mu_aggregate = mu*[1-(1-f)*(2*p_bg-1)^2/3]**, which at
`p_bg=0` reduces to `mu*(2+f_copy)/3`. Component grid values lie in E05's
clade range, but over the 309 coverage-compatible
common-f witnesses the p_bg=0 aggregate mapping stays below the E05 lower
endpoint 3.253227981e-9 for **42 rows**
(18 calibrated-delta;
267 compatible). Example combo 32
(`permanent_g0.178`): `mu=3.253227981e-09`,
coverage-compatible upper f=0.843967365
gives aggregate maximum **3.0840247365e-09**,
below E05 lower **3.2532279810e-09**. Applying the
same general formula to all 3,188 Williams-compatible
rows flags **339 rows**
(141 calibrated)
with explicit classification
`unresolved_williams_mu_aggregate_below_E05_lower_scope` and
**2,849 rows**
(1,382 calibrated)
within E05 scope. Diagnosis: E05 is a clade-wide aggregate/neutral
calibration, not a component-mu fit; without resolving
`p_bg`/measurement scope/effective-size mapping, aggregate E05 cannot
directly constrain component mu in these rows. For the
267 E04/E05-compatible configurations the
calibrated-mixture predicted GC-changing mutation fraction is
**57.14%–59.55%**
(formula [f*(2/3)+(1-f)*r*bg]/[f+(1-f)*r], r=1-(2p_bg-1)^2/3,
bg=4p(1-p)/(1+2p(1-p))); this is lower than the symmetric component
66.67% and observed 80.69%–84.24%. These rows are flagged unresolved for
aggregate-mu compatibility, not claimed jointly compatible with aggregate E05
and not excluded from prior model/GC results; status counts are unchanged.

## 3. Focal partial identification, strict boundary equality and conditional mapping

The reproduced benchmark 0.985355214801 is explicitly
**Stage 3 aggregate mixture requirement gc_req_joint=min_f[f*max_x p_copy(x)+(1-f)*p_bg] at p_bg=0; NOT a focal-site composition requirement**. Focal comparison is **Conditional benchmark only: E=f*p_f+(1-f)*P matches Stage 3 aggregate p_agg=f*p_copy+(1-f)*p_bg only under declared mapping p_f=p_copy, P=p_bg (or explicitly equivalent mixture-component mapping); otherwise numeric comparison only; strict exclusion requires p_f_hi < benchmark and f strictly above breakpoint under that mapping**.
Equality at each boundary holds to <1e-12, the upper bound equals benchmark,
and strict exclusion is false (equality never excludes;
`strict_exclusion_at_equality_any = False`).
No focal annotation or focal composition is inferred from aggregate
matched-core GC (`focal_annotation_inferred = False`).

| envelope | nonfocal model | breakpoint f | upper at breakpoint | abs error | equality | strict at equality | f=0.12 upper | f=0.12 strict | f=0.12 unconstrained interval |
|---|---|---:|---:|---:|---|---:|---:|---|---|
| representative | constrained_whole_genome_envelope | 0.119718254195 | 0.985355214801 | 1.11e-16 | True | False | 0.9839487275 | True | 0.000000--1.000000 |
| representative | unconstrained_[0,1] | 0.464834041998 | 0.985355214801 | 0.00e+00 | True | False | 1.0000000000 | False | 0.000000--1.000000 |
| all_recovered | constrained_whole_genome_envelope | 0.762986637207 | 0.985355214801 | 0.00e+00 | True | False | 1.0000000000 | False | 0.000000--1.000000 |
| all_recovered | unconstrained_[0,1] | 0.855908084017 | 0.985355214801 | 0.00e+00 | True | False | 1.0000000000 | False | 0.000000--1.000000 |

Constrained breakpoints (nonfocal P in whole-genome envelope
[0.386310,0.457133]) are
0.119718254195 (representative) and
0.762986637207 (all-recovered);
unconstrained (P in [0,1]) breakpoints are
0.464834041998 and
0.855908084017. At `f=0.12` the
representative constrained upper bound is 0.9839487275 while unconstrained
interval reaches [0,1] (can equal 1); strict exclusion therefore holds only
under the constrained interpretation there.

## 4. Exact frozen-GC endpoint and measurement scope

The endpoint `Nc = 1,618,744,682` is the **maximum census in the 89-species frozen GC matched subset (Passer domesticus 1,618,744,682); endpoint of Stage 3 empirical census mask**, not the
global maximum empirical census: **7**
screened diversity observations exceed it (max
8.83e+12). This scope correction is carried in the
evidence register E19, joint summary and endpoint check.

| grid | points | empirical mask points | contains endpoint | last mask log10 | asym threshold | feasible p_bg points |
|---|---:|---:|---|---:|---:|---:|
| truncated_4001 | 4001 | 968 | False | 9.208750000000 | 0.988624759330 | 41 |
| exact_endpoint_4002 | 4002 | 969 | True | 9.209178354657 | 0.988627583271 | 41 |
| refined_8002 | 8002 | 1936 | True | 9.209178354657 | 0.988627583271 | 41 |

Truncated threshold 0.988624759330; exact-endpoint threshold
0.988627583271; shift 2.823941e-06;
refined-minus-exact 0.0e+00; membership
[False, True, True].

## 5. Calibrated predictions versus independent observations and missing measurements

`stage5_predictions_vs_observations.tsv`/`.json` has 17 rows; status
counts `{"analytic_identity_verified_no_biological_observation": 1, "calibration_source_not_independent_validation": 3, "compatible_context_not_independent_of_benchmark": 1, "conditional_cotransmission_observation_not_direct_bias_test": 1, "incompatible_bare_genome_wide_equilibrium": 1, "independent_observation_exceeds_calibrated_mixture_prediction_context_limited": 1, "independent_observation_lower_than_point_calibration_within_CI_sensitivity": 1, "model_relative_exclusion_no_empirical_joint_witness_ordinary_neutral": 1, "model_relative_exclusion_not_biological_validation": 2, "nonidentifiable_missing_data": 1, "not_testable_missing_independent_data": 2, "qualitative_direction_agrees_magnitude_lower": 1, "uncalibrated_suppressed_alternatives_empirical_witnesses_not_validation": 1}`. Of these,
13 rows have observations available
(4 unavailable), and **7**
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
| `P01_copying_class_frequency_vs_observed_GC` | incompatible_bare_genome_wide_equilibrium | True | Independent focal/spatial restriction fraction and opposing mutation-flux measurement. |
| `P02_delta_human_marker_calibration` | calibration_source_not_independent_validation | False | Independent tract/event-level and cross-species transmission estimate; direct persistent within-class |b_GC| or |b_AT| estima... |
| `P03_delta_avian_external_check` | qualitative_direction_agrees_magnitude_lower | True | Event-level tract-resolved transmission bias and within-class b_AT/b_GC measurements across taxa. |
| `P04_U_conversion_coverage_calibration` | calibration_source_not_independent_validation | False | Tract-resolved event coverage and cross-species universal conversion rate; event denominator and marker weighting. |
| `P05_mu_clade_calibration` | calibration_source_not_independent_validation | False | Species-specific mutation rates and direct separation of symmetric-JC mutation from context/strand-dependent mutation. |
| `P06_within_class_bias_required_vs_missing_measurement` | not_testable_missing_independent_data | n/a | Paired reciprocal-orientation, generation-persistent b_GC assay; Stage 1 P1 requires an adequately powered design (n=11738 ba... |
| `P07_focal_fraction_and_GC_partial_identification` | nonidentifiable_missing_data | n/a | Independent per-site focal copying/dispatching annotation or independently measured focal fraction plus nonfocal composition. |
| `P08_background_suppression_vs_missing_measurement` | not_testable_missing_independent_data | n/a | Matched copying-versus-control assay or independent empirical background suppression measurement at fixed p_bg/GC/recombinati... |
| `P09a_joint_feasibility_baseline_all_recovered` | model_relative_exclusion_not_biological_validation | True | Per-site composition for 7,607,199,763 unmatched exact-core bases and independent focal annotations; no biological validation... |
| `P09b_joint_feasibility_baseline_representative` | model_relative_exclusion_not_biological_validation | True | Independent focal annotations, p_bg component measurement, and unmatched-residual per-site coordinates. |
| `P10a_ordinary_neutral_p_bg_joint_sweep` | model_relative_exclusion_no_empirical_joint_witness_ordinary_neutral | False | Independent measurement of background-component composition p_bg, focal annotations, and unmatched residual per-site coordina... |
| `P10b_suppressed_background_alternatives` | uncalibrated_suppressed_alternatives_empirical_witnesses_not_validation | False | Independent empirical estimate of background suppression scale s and background-component p_bg; independent focal annotations... |
| `P11_empirical_diversity_context` | compatible_context_not_independent_of_benchmark | False | Independent focal copying assays, species-specific demography/recombination covariates, and matched copying-vs-control contra... |
| `P12_strict_focal_boundary_equality` | analytic_identity_verified_no_biological_observation | n/a | Independent per-site focal annotation/measurement. |
| `P13_schweiger2026_sperm_converted_SNP_GC_bias` | independent_observation_lower_than_point_calibration_within_CI_sensitivity | True | Event-level whole-tract copying probability, cross-species replication, and direct persistent within-class b_GC/b_AT measurem... |
| `P14_palsson2025_icelandic_pedigree_cotransmission` | conditional_cotransmission_observation_not_direct_bias_test | True | Unselected event-level directional transmission estimate, direct within-class b_GC/b_AT, and cohort-overlap audit relative to... |
| `P15_mutation_spectrum_GC_changing_fraction` | independent_observation_exceeds_calibrated_mixture_prediction_context_limited | True | Stage-2-compatible asymmetric/context mutation rates by class, clade-comparable mutation spectra, confidence intervals, and s... |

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
- **Tests:** validation.py 174 independent checks and checks.py
  124 headline assertions pass; all Stage 5 JSON parses strictly
  without NaN/Infinity; source manifest hashes, calibration values, focal
  equality, counterexample, unresolved example, nominal example, independence
  flags, endpoint scope and raw exclusion certificates are asserted.
- **No historical changes:** benchmark definitions, Stage 1--4 results,
  manuscript/supplement files, release tags and archival deposits unchanged.
