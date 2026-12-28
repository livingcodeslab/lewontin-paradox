# Stage 4 molecular-origins analysis: collective phase-dependent tract transmission

Stage 4 on `research/plateau-dialectic-2026-12` from audited Stage 3 baseline
`2497408`. Minimal tract-level model: four-nucleotide focal site plus two
flanking W/S neighbour polymorphisms (16 states; single-neighbour 8; focal-only
unlinked 4), bounded microscopic whole-tract sign-rule copying with fixed event
budget `U=7.87e-6`, `delta=0.178`, focal JC mutation, neighbour flips
`2mu/3`, corrected tract mixture and interval-break recombination;
`Ne=0.1Nc`, `M=0.2Nc`. After audit revision the seven primary scenarios are
`neutral`, `neutral_linkage_off`, `unlinked_biased` (focal-only), `single_neighbor`,
`multi_site`, `phase_independent` (post-sampling projection; exploratory control,
not linkage-off), and `linkage_off` (both neighbours retained in mutation and
copying score; conservative compressed-`M_sim` `r_sim=0.5` finite-population
chain with sampling associations retained).

- `model.py` — microscopic copying drift, corrected phase decomposition using
  neighbour-count `Q_k` and phase-dependent baseline `phi0`, phase-independent
  factor `G_k(H)`, universal `Q_co` lower bound / target-specific thresholds,
  exact first-order generator and root-solved deterministic fixed points, and
  Stage 2 exact baselines.
- `wf_mc4.cpp`, `simulate.py` — rescaled 16/8/4-state WF primary simulations
  (R=128, 37 `Nc`, seven scenarios; GSL binomial; splitmix seeds; corrected
  monomorphic waiting-time accumulation; bounded phase correlation
  `corr(F,K=y1+y2)`; optional raw replicate output).
- `simulate_extras4.py` — half-rate convergence (35 comparisons), duration
  (five linked scenarios at `Nc=1e9`) and recombination sensitivity runs.
- `run.py` — component control-variate spline calibration to exact Stage 2
  unlinked baseline, joint replicate bootstrap (H,Q resampled together and
  total/elasticity recomputed from each resampled curve), predictions,
  mismatch/phase tables, suppression budget, benchmark-only versus conditional
  anchor-profile thresholds, site-density extension and FD elasticity validation.
- `checks.py` — independent quadrature Stage 2 validation (74 controls), exact
  small-population chains including linkage-off and neutral linkage-off,
  microscopic pairwise drift bound, phase decomposition independent check,
  bounds/threshold/budget assertions, convergence/duration/recombination,
  deterministic exact-generator and independent BDF checks, seed audit.
- `plot_stage4.R`, `figures/` — three labelled ggplot2 figures (diversity and
  elasticity; mismatch/phase/budget; site-density extension and recombination).
- `stage4_design.json`, `stage4_metrics.json`, `stage4_validation.json`,
  `stage4_simulation_manifest.json`, `clean_checkout_evidence.json`,
  `lean_build_evidence.json`.

Run all from repository root:
```sh
bash analysis/molecular_origins_stage4/reproduce_all.sh
```
Benchmarks `pi_total<=0.01643` and total elasticity in `[0,0.1]` are diagnostic
thresholds, not empirical confidence bounds. The 6.36–6.51× event-rate values
apply only to the explicitly defined auxiliary control-anchored profile; the
benchmark-only necessary event-rate threshold is `8.74e-8` at `delta_max=1/2`
(`0.0111x U`).
