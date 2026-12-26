# Stage 4 reproducibility

Run from the repository root:

```sh
python3 analysis/plateau_stage4.py
python3 analysis/plateau_stage4_sensitivity.py
python3 analysis/plateau_stage4_checks.py
```

`stage4_design.json` is the frozen protocol (estimands, inner 75% forward split,
OLS-through-origin slope, fallback, tolerances, paired bootstrap, comparison
margins and decision rules). `plateau_stage4.py` writes:

* `stage4_inner_splits.tsv` — training-only inner splits and slope estimates;
* `stage4_predictions.tsv` — deterministic six-quantile predictions for
  `continuing_growth`, `held_T` and `corrected`;
* `stage4_decomposition_terms.tsv`, `stage4_decomposition_summary.tsv` —
  observation-level `g(T_obs)`, term A, term B and identity checks;
* `stage4_conditional_residuals.tsv`, `stage4_residual_summary.tsv` — logit-p
  conditional residual location, dispersion and z_T association;
* `stage4_fold_scores.tsv`, `stage4_six_quantile_fold_scores.tsv`,
  `stage4_region_summary.tsv`, `stage4_threshold_holdout.tsv` — q90/q95 and
  six-quantile loss/coverage by region, equal-fold and observation-pooled;
* `stage4_paired_uncertainty.tsv` — paired 500-replicate bootstrap intervals;
* `stage4_integration_checks.tsv`, `stage4_validation.json`,
  `stage4_prediction_validation.tsv`, `stage4_baseline_reconciliation.tsv`;
* `stage4_decision_evaluation.tsv`, `stage4_decision_components.tsv`,
  `stage4_decision.json` — explicit application of the frozen decision rule plus audit-qualified strict-overall decision and fields; `stage4_design_provenance.json`, `stage4_design_freeze_evidence.json`, extracted command evidence files and `stage4_design_prepilot_reconstructed.json` record contemporaneous freeze provenance and the reconstructed pre-pilot protocol.

`plateau_stage4_sensitivity.py` reuses the three audited 89-interval endpoint
fits and four cutoff fits for slope/decomposition sensitivity
(`stage4_census_sensitivity_slopes.tsv`,
`stage4_census_sensitivity_decomposition.tsv`). `plateau_stage4_checks.py`
performs independent identity, ordering, coherence, training-only slope,
baseline-reconciliation and direct SciPy-quadrature checks, and writes
`stage4_direct_integration_checks.tsv`.

The marginal integration check uses transition-centred composite
Gauss-Legendre panels (order 12 production, checked against order 8), because
the initially drafted adaptive Gauss-Hermite check failed at `pi_ch` sharp
transitions; the fallback and its pre-full-run detection are recorded in the
design. No manuscript, supplement, release or deposit files are modified.
