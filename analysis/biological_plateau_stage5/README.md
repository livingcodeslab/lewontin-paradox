# Biological plateau Stage 5: independent calibration and joint feasibility

Stage 5 of dialectic run `d-20261229T121003-2056f532` (goal `mya9x147-t184rd`).
It inventories biological evidence with SHA-256 provenance, separates
empirical constraints from hypothetical sensitivity ranges and missing
measurements, evaluates ordinary and scaled-neutral joint feasibility across
53504 configurations on the full census grid including
the frozen-GC endpoint 1,618,744,682, tests strict focal-boundary equality
under constrained/unconstrained nonfocal assumptions, and documents
calibrated predictions and missing measurements. No historical benchmark
definition, result, release or manuscript was changed.

## Reproduce

```bash
bash analysis/biological_plateau_stage5/reproduce_all.sh
```

Runs `evidence_register.py`, `joint_feasibility.py`, `predictions.py`,
`validation.py` (121 checks), `checks.py` (73
headline checks), `render_stage5_report.py` and `make_evidence.py`. All checks
pass; all JSON parses strictly. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`.

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Evidence register | `stage5_evidence_register.tsv/.json`, `stage5_source_manifest.json`, `stage5_calibration_summary.tsv/.json` | 22 rows over 20 SHA-256-verified sources; 7 empirical-constraint and 3 hypothetical rows; E17/P11 and P10 not independent; focal/p_bg/background suppression missing; measured GC not p_bg |
| Joint feasibility | `stage5_joint_feasibility.tsv`, `stage5_joint_summary.json`, `stage5_parameter_region_summary.tsv` | 53504 rows (608 cases × 11 p_bg × 2 envelopes × 4 suppression scales); ordinary baseline min required GC 0.9853552148008142 reproduces Stage 4; ordinary s=1: 7,546 model-feasible, 0 empirical witnesses, 3,696 excluded model, 2,134 unresolved (not excluded); suppressed s<1: 10,344 empirical witnesses, all uncalibrated; counterexample combo49 s=0.01 f=.45 maxT 0.009933, max|β| 0.081552 |
| Focal/endpoint | `stage5_focal_boundary_tests.tsv/.json`, `stage5_baseline_endpoint_check.tsv/.json` | constrained breakpoints 0.119718254/0.762986637; unconstrained 0.464834042/0.855908084; equality never excludes; explicit conditional p_f=p_copy/P=p_bg mapping; frozen-GC endpoint max, 7 screened diversity species exceed (max 8.83e12); endpoint shift 2.823941e-06 |
| Predictions | `stage5_predictions_vs_observations.tsv/.json` | 14 rows; 4 independent-observation rows (10 available, 4 unavailable); calibration sources, P10 and P11 not independent; missing measurements specified |
| Audit trail | `stage5_validation.tsv/.json`, `stage5_checks.json`, `stage5_evidence.json`, `clean_checkout_evidence.json` | 121 validation checks; 73 headline checks; deterministic hashes; clean-archive evidence names tested commit |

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
