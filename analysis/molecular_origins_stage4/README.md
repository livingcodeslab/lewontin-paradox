# Stage 4 molecular-origins analysis: collective phase-dependent tract transmission

Stage 4 on `research/plateau-dialectic-2026-12` from audited Stage 3 baseline
`2497408`. Minimal tract-level model: four-nucleotide focal site plus two
flanking W/S neighbor polymorphisms (16 states; single-neighbor 8; unlinked 4),
whole-tract `sign(S_h-S_h')` copying with fixed event budget `U=7.87e-6`,
`delta=0.178`, focal JC mutation, neighbor flips `2mu/3`, corrected tract
mixture and interval-break recombination; `Ne=0.1Nc`, `M=0.2Nc`.

- `model.py` — collective focal generator drift, phase-independent factor
  `G_k(H)`, universal `Q_co` lower bound / necessary thresholds, deterministic
  map and Stage 2 exact baselines.
- `wf_mc4.cpp`, `simulate.py` — rescaled 16/8/4-state WF primary simulations
  (R=128, 37 `Nc`, five scenarios: neutral, unlinked-biased, single-neighbor,
  multi-site, phase-independent control; GSL binomial; splitmix seeds).
- `simulate_extras4.py` — half-rate convergence, duration and recombination
  sensitivity runs.
- `run.py` — component control-variate spline calibration to exact Stage 2
  unlinked baseline with 256 bootstrap draws, predictions, mismatch/phase
  tables, suppression budget, universal necessary thresholds, site-density
  extension and independent FD elasticity validation.
- `checks.py` — independent quadrature Stage 2 validation (74 controls), exact
  small-population 16/8-state chains, exact copying-drift bound and 200 random
  state algebraic checks, universal bound on predictions, budget/threshold
  assertions, convergence/duration/recombination and seed audit, deterministic
  limits.
- `plot_stage4.R`, `figures/` — three labelled ggplot2 figures (diversity and
  elasticity; mismatch/phase/budget; site-density extension and recombination).
- `stage4_design.json`, `stage4_metrics.json`, `stage4_validation.json`,
  `stage4_simulation_manifest.json`, `lean_build_evidence.json`.

Run all from repository root:
```sh
bash analysis/molecular_origins_stage4/reproduce_all.sh
```
Benchmarks `pi_total<=0.01643` and total elasticity in `[0,0.1]` are diagnostic
thresholds, not empirical confidence bounds.
