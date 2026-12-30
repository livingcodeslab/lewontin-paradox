# Biological plateau Stage 5: independent calibration and joint feasibility

Stage 5 of dialectic run `d-20261229T121003-2056f532` (goal `mya9x147-t184rd`).
It inventories biological evidence with SHA-256 provenance, separates empirical
constraints from hypothetical sensitivity ranges and missing measurements,
evaluates ordinary and scaled-neutral joint feasibility across
53504 configurations on the full census grid including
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
`validation.py` (174 checks), `checks.py` (124
headline checks), `render_stage5_report.py` and `make_evidence.py`. All checks
pass; all JSON parses strictly. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`.

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Evidence register | `stage5_evidence_register.tsv/.json`, `stage5_source_manifest.json`, `stage5_calibration_summary.tsv/.json` | 28 rows over 23 SHA-256-verified sources; 10 empirical-constraint and 3 hypothetical rows; E17/P11/P10 not independent; E21 Schweiger 60.7%/delta .107 and E22 Icelandic 286/459 conditional co-transmission with limits; E04 aggregate coverage vs E23 component U unidentified; E24 Williams 5.9e-6 per-meiosis conditional sensitivity (3,188 rows, 2,912 outside E04 screen; 339 below E05 lower, 141 calibrated); E25 mutation spectrum 84.24%/80.69% (pinned Pálsson DNMs/dnms.tsv + passenger_check.py) vs calibrated mixture 57.14-59.55% and symmetric 66.67%; E26 Palamara ~6e-6 non-independent consensus assessment (296/2,895 below E05 lower, 123 calibrated; 43 outside both E04 and Williams screens); E06 GC-to-AT context is an assumed non-empirical sensitivity (manuscript-content.typ line915); focal/p_bg/background suppression missing |
| Joint feasibility | `stage5_joint_feasibility.tsv`, `stage5_joint_summary.json`, `stage5_parameter_region_summary.tsv`, `stage5_nominal_witnesses.tsv`, `stage5_optimistic_witnesses.tsv` | 53504 rows (608 cases × 11 p_bg × 2 envelopes × 4 suppression scales); ordinary baseline min required GC 0.9853552148008142 reproduces Stage 4; ordinary s=1: 7,546 model-feasible, 0 empirical witnesses, 3,696 excluded model, 2,134 unresolved; suppressed s<1: 10,344 empirical witnesses (uncalibrated; combo49 s=.01 f=.45 maxT 0.009933, max|β| 0.081552); 18 nominal-witness rows (combo31 conservative |β| upper 0.100176); 16 unresolved optimistic-uncertainty rows (11 full-envelope witnesses including combos33/49/83; 5 prior permissive-boundary non-certifications; auditor combo33 +2e-5 maxT 0.007071971, max|β| 0.099960574); coverage mapping combo49 implied aggregate 3.5415e-6, 18/10344 empirical witness midpoints and 309 common-fraction configs (156 calibrated, all all-recovered, none representative); Williams 5.9e-6 conditional sensitivity 3,188 rows/2,912 outside E04 screen; aggregate-mu p_bg=0 mapping flags 42/309 rows below E05 lower (18 calibrated; combo32 max 3.084025e-09); general Williams aggregate-mu mapping flags 339/3188 (141 calibrated); Palamara joint mapping flags 296/2895 below E05 lower (123 calibrated; 43 outside both screens); mixture GC-changing prediction 57.14%-59.55% (267 configs) |
| Focal/endpoint | `stage5_focal_boundary_tests.tsv/.json`, `stage5_baseline_endpoint_check.tsv/.json` | constrained breakpoints 0.119718254/0.762986637; unconstrained 0.464834042/0.855908084; equality never excludes; explicit conditional p_f=p_copy/P=p_bg mapping; frozen-GC endpoint max, 7 screened diversity species exceed (max 8.83e12); endpoint shift 2.823941e-06 |
| Predictions | `stage5_predictions_vs_observations.tsv/.json` | 17 rows; 13 available, 4 unavailable, 7 independent; P13 Schweiger, P14 Icelandic conditional and P15 mutation spectrum (84.24%/80.69% vs calibrated mixture 57.14-59.55% and symmetric 66.67%); calibration sources/P10/P11 not independent; missing measurements specified |
| Audit trail | `stage5_validation.tsv/.json`, `stage5_checks.json`, `stage5_evidence.json`, `clean_checkout_evidence.json` | 174 validation checks; 124 headline checks; deterministic hashes; clean-archive evidence names tested commit |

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
  33/49/83; auditor combo33 +2e-5 maxT 0.007071971, max|β|
  0.099960574) and 5 prior permissive-boundary rows are retained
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
  calibrated; combo32 max 3.084025e-09 <
  3.253228e-09), flagged unresolved
  aggregate-mu compatibility; general p_bg mapping flags
  339/3,188 Williams rows
  (141 calibrated)
  as unresolved scope; Palamara ~6e-6 (E26) is an external but non-independent
  human consensus assessment with joint mutation-scope classification
  296/2,895 below E05 lower
  (123 calibrated;
  43 outside both coverage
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
  co-transmission is not a direct unselected bias test. Only 7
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
