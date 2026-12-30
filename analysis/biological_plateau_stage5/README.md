# Biological plateau Stage 5: independent calibration and joint feasibility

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
`validation.py` (103 checks), `checks.py` (59
headline checks), `render_stage5_report.py` (regenerates README and
`docs/biological-plateau-stage5.md`) and `make_evidence.py` (writes
`stage5_evidence.json`). All checks pass; all stage5 JSON parses strictly with
no NaN/Infinity. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-5.md`
(`## Findings`, `## Surprises`, `## Open questions`).

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Evidence register | `stage5_evidence_register.tsv/.json`, `stage5_source_manifest.json`, `stage5_calibration_summary.tsv/.json` | 22 evidence rows over 20 SHA-256-verified sources; 7 empirical-constraint, 3 hypothetical-sensitivity, 3 missing-evidence rows; human delta/U and clade mu traced; g/lambda exploratory; focal/p_bg/background suppression missing; measured GC explicitly not p_bg or focal annotation |
| Joint feasibility | `stage5_joint_feasibility.tsv`, `stage5_joint_summary.json`, `stage5_parameter_region_summary.tsv` | 13,376 rows (608 cases × 11 p_bg options × 2 envelopes); baseline p_bg=0 min required GC 0.9853552148008142 reproduces Stage 4 (diff 0.0e+00); 343 model-feasible cases; statuses preserved 343/168/97; 7,546 model-feasible rows all excluded by negative empirical GC gap; 5,830 excluded model requirements; 0 empirical containment witnesses; calibrated delta subset 309 cases, 173 feasible per p_bg/envelope group, 0 witnesses |
| Focal boundaries | `stage5_focal_boundary_tests.tsv/.json` | Constrained breakpoints 0.119718254/0.762986637; unconstrained 0.464834042/0.855908084; equality at breakpoint never excludes; f=0.12 constrained representative 0.9839487 vs unconstrained [0,1]; no focal inference from aggregate |
| Endpoint check | `stage5_baseline_endpoint_check.tsv/.json` | Exact endpoint membership [False, True, True]; truncated 0.988624759330 vs exact 0.988627583271 (shift 2.823941e-06); refined matches exact |
| Predictions | `stage5_predictions_vs_observations.tsv/.json` | 13 rows, 10 independent-observation rows; calibration sources explicitly not independent validation; missing measurements specified; model-relative exclusions and no biological validation |
| Audit trail | `stage5_validation.tsv/.json`, `stage5_checks.json`, `stage5_evidence.json`, `clean_checkout_evidence.json` | 103 validation checks; 59 headline checks; evidence hashes; clean-archive evidence names tested commit |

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
