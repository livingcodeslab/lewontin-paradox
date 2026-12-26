# Stage 3 reproducibility

Run from the repository root:

```sh
python3 analysis/plateau_stage3.py
python3 analysis/plateau_stage3_intervals.py
python3 analysis/plateau_stage3_heldout.py
python3 analysis/plateau_stage3_convergence_all.py
python3 analysis/plateau_stage3_bootstrap_grid_check.py
python3 analysis/plateau_stage3_checks.py
```

`plateau_stage3.py` writes the frozen protocol (`stage3_design.json`), the
multi-fit numerical convergence audit (`stage3_numerical_convergence.tsv`),
validation (`stage3_validation.json`), full-sample six-quantile deterministic
quantiles (`stage3_deterministic_quantiles_full.tsv`), fixed-parameter
six-quantile `k` profiles (`stage3_k_profiles.tsv`,
`stage3_near_optimal.tsv`), simulation-seed reconciliation
(`stage3_seed_reconciliation.tsv`), training-only bootstrap
(`stage3_bootstrap.tsv`, `stage3_bootstrap_summary.tsv`), and the frozen
two-by-two extrapolation diagnostic (`stage3_extrap_fold_scores.tsv`,
`stage3_negative_control.tsv`, `stage3_region_summary.tsv`,
`stage3_extrap_effects.tsv`, `stage3_region_model_comparison.tsv`,
`stage3_threshold_holdout.tsv`, `stage3_threshold_holdout_effects.tsv`).

The deterministic component CDF conditions on `Z_p`. It uses Gauss-Hermite
orders 48 and 80 with a per-element 1e-7 convergence guard; flagged elements
are recomputed with a multi-panel Gauss-Legendre rule that splits at the
saturation boundary and at detected 50% transitions. Production uses robust
order 8; the reference audit uses GH orders 80/128 and robust order 16.

`plateau_stage3_intervals.py` substitutes the documented point/low/high
endpoint censuses for the 89 interval taxa and writes
`stage3_interval_sensitivity.tsv`, and evaluates the four audited cutoff
fits on their `Nc >= cutoff` subsets in `stage3_cutoff_sensitivity.tsv`.
`plateau_stage3_heldout.py` writes deterministic held-out growth and fitted-cap
scores (`stage3_deterministic_heldout_fold_scores.tsv`,
`stage3_deterministic_heldout_summary.tsv`). `plateau_stage3_convergence_all.py` reruns the production/reference
convergence comparison over all 30 training sets at `k=50,100,1000,10000`
(`stage3_numerical_convergence_all_fits.tsv`). `plateau_stage3_checks.py` runs
independent convergence/ordering/negative-control and direct SciPy-quadrature
checks, including the current-PAF Greenspoon *Coregonus lavaretus* blocker,
and writes `stage3_direct_quadrature_checks.tsv`.
`plateau_stage3_bootstrap_grid_check.py` documents the off-grid `k=12.5`
near-optimal classification sensitivity for legacy bootstrap replicate 11
(`stage3_bootstrap_grid_resolution.tsv`).

All profiles and bootstrap loss values use the Stage 2 audited six-quantile
grid `[0.10, 0.25, 0.50, 0.75, 0.90, 0.95]`. Protocol, numerical tolerances
and perturbation definitions were frozen before the final profiles and
bootstrap. No manuscript, supplement, release or deposit files are modified
by these scripts.
