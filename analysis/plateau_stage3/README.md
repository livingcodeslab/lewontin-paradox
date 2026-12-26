# Stage 3 reproducibility

Run from the repository root:

```sh
python3 analysis/plateau_stage3.py
python3 analysis/plateau_stage3_intervals.py
python3 analysis/plateau_stage3_checks.py
```

`plateau_stage3.py` writes the frozen protocol (`stage3_design.json`),
convergence audit (`stage3_numerical_convergence.tsv`), validation
(`stage3_validation.json`), full-sample deterministic quantiles
(`stage3_deterministic_quantiles_full.tsv`), fixed-parameter `k` profiles
(`stage3_k_profiles.tsv`, `stage3_near_optimal.tsv`), simulation-seed
reconciliation (`stage3_seed_reconciliation.tsv`), training-only bootstrap
(`stage3_bootstrap.tsv`, `stage3_bootstrap_summary.tsv`), and the frozen
two-by-two extrapolation diagnostic (`stage3_extrap_fold_scores.tsv`,
`stage3_negative_control.tsv`, `stage3_region_summary.tsv`,
`stage3_extrap_effects.tsv`, `stage3_region_model_comparison.tsv`).
`plateau_stage3_intervals.py` writes the 89-interval endpoint sensitivity
(`stage3_interval_sensitivity.tsv`). `plateau_stage3_checks.py` runs the
independent convergence/ordering/negative-control and direct SciPy-quadrature
checks (`stage3_direct_quadrature_checks.tsv`, requires SciPy).

The protocol, numerical tolerances and perturbation definitions were frozen
before the final profiles and bootstrap. No manuscript, supplement, release or
deposit files are modified by these scripts.
