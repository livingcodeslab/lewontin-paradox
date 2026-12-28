# Stage 3 molecular-origins analysis: controlled rescaled-WF simulation and exact generator

Stage 3 on `research/plateau-dialectic-2026-12` from Stage 2 baseline
`b4889f3`. Minimal explicit eight-haplotype model with corrected tract mixture
and finite-N/rate scaling Monte Carlo across `Nc=1e4–1e13` (37 points).

- `model.py` — exact focal-generator decomposition, matched Stage 2 unlinked
  predictions (with `s_scale`), tract/recombination kernel, deterministic
  limits and rigorous `pi_co` lower bound.
- `wf_mc.cpp`, `simulate.py`, `simulate_extras.py`,
  `simulate_sensitivity_elasticity.py`, `simulate_linkage_off.py` —
  deterministic-seed rescaled Wright–Fisher MC (8-haplotype and matched
  4-base controls; GSL binomial sampling after the initial libstdc++
  binomial path failed exact neutral validation), rate-halving convergence,
  three-census sensitivity and conservative physical r=0.5 grid control.
- `run.py` — component log-ratio control-variate spline calibration (with 256
  bootstrap draws), primary prediction table/summary, suppression budget,
  derivative relation, required population-dependent suppression profile,
  convergence/sensitivity merges and figures inputs; writes all TSVs/JSON.
- `checks.py` — symbolic exact generator, exact finite-M chains including
  weak-selection O(s^2) and direct simulator-vs-exact stationary validation,
  exact and grid-wide physical-r linkage-off controls, exact Kummer/Bessel
  Stage 2 validation, finite-difference/raw-MC elasticity validation,
  spline/budget/derivative/sensitivity assertions and deterministic limits.
- `plot_stage3.R`, `figures/` — two 2×2 R/ggplot2/theme_lewontin figures with
  component `pi_ch`/`pi_co` panels, distinct labeled colors, MC bands and
  sensitivity elasticity responses.
- `stage3_design.json`, `stage3_metrics.json`, `stage3_validation.json`,
  `clean_checkout_evidence.json`, `lean_build_evidence.json`; historical
  reviews `adversarial_review_round1*`–`round8*` concern prior versions; current
  review is `adversarial_review_round9*`.

Run:
```sh
python3 analysis/molecular_origins_stage3/run.py
python3 analysis/molecular_origins_stage3/checks.py
Rscript analysis/molecular_origins_stage3/plot_stage3.R
```
MC outputs `stage3_simulation_*.tsv` are tracked deterministic fixed-seed
artifacts; regenerate with the three `simulate*.py` commands documented in
`stage3_simulation_manifest.json`. Benchmarks `pi_total<=0.01643` and total
elasticity in `[0,0.1]` are diagnostics, not empirical confidence bounds.
