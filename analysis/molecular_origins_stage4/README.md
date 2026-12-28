# Stage 4 molecular-origins analysis: coverage-dependent collective tract transmission

Stage 4 on `research/plateau-dialectic-2026-12` from audited Stage 3 baseline
`2497408`. Minimal tract-level model: four-nucleotide focal site plus two
flanking W/S neighbour polymorphisms (16 states; single-neighbour 8;
focal-only 4), bounded microscopic coverage-dependent joint copying with fixed
event budget `U=7.87e-6`, `delta=0.178`, focal JC mutation, neighbour flips
`2mu/3`, corrected tract mixture and interval-break recombination;
`Ne=0.1Nc`, `M=0.2Nc`.

**Coverage-dependent joint copying.** Conditional on focal coverage, both
flanks at `-d,+d` are covered with probability `wB=K(2d)`; exactly one flank
with probability `wL=wR=K(d)-K(2d)`; focal only with
`w0=1-2K(d)+K(2d)`.  Within each covered mask `C`, recipient covered alleles
are replaced by donor covered alleles with probability
`1/2+delta*sgn(S_C(a)-S_C(r))`; uncovered recipient alleles remain.  The
drift numerator `D_C` and coverage mixture are implemented identically in
C++ and Python.  At d=1 `wB=0.905843`; d=20 `wB=0.245724`; d=2000
`wB=0.000736817`.

Seven primary scenarios: `neutral`, `neutral_linkage_off`, `unlinked_biased`
(focal-only; not a retained-neighbour linkage-off limit), `single_neighbor`,
`multi_site`, `phase_independent` (post-sampling product projection;
exploratory control, not linkage-off), and `linkage_off` (both neighbours
retained in mutation and coverage-dependent copying; compressed-M_sim
`r_sim=0.5`, no post-sampling projection; compressed ratio not claimed as a
conservative actual-M sampling-LD estimate).

- `model.py` — coverage weights, coverage-mixture copying drift `D_C` and
  phase decomposition using focal-neighbour independent baseline `p0=x_b q_y`,
  `Q_k` neighbour-count distribution and phase-dependent `phi0`; fair-phase
  factor `G_k(H)`; universal `Q_co` bound/target-specific thresholds; exact
  first-order generator and product-manifold deterministic fixed points;
  deterministic one-generation map fixed points; Stage 2 exact baselines.
- `wf_mc4.cpp`, `simulate.py` — rescaled 16/8/4-state WF primary simulations
  (R=128, 37 `Nc`, seven scenarios; explicit coverage weights; GSL binomial;
  splitmix seeds; fully time-weighted monomorphic waiting intervals; bounded
  Cauchy–Schwarz phase correlation; signed and unsigned phase covariance
  moments; raw replicate output).
- `simulate_extras4.py` — half-rate convergence (35 comparisons), duration
  (five linked scenarios at `Nc=1e9`) and distance/recombination sensitivity
  (`d=1,20,2000 bp`; coverage weights and r_eff both vary).
- `run.py` — component control-variate spline calibration to exact Stage 2
  unlinked baseline, joint replicate bootstrap (H,Q resampled together; total
  and elasticity recomputed per draw), coverage weights table, predictions,
  mismatch/phase tables, suppression budget, benchmark-only versus conditional
  anchor-profile thresholds, deterministic limits, uncompressed deterministic
  phase table and sampling-LD separation (`stage4_sampling_ld.tsv`).
- `checks.py` — independent coverage-mixture ordered-pair implementation,
  exact small-population chains (including coverage-dependent copying,
  linkage-off and neutral linkage-off), microscopic/coverage drift bounds,
  coverage-mixture phase decomposition, product-manifold and exact-generator
  residual checks, BDF independent generator integration, sampling-LD
  assertions, threshold/budget assertions, convergence/duration/recombination,
  seed audit.
- `plot_stage4.R`, `figures/` — three figures: diversity and elasticity;
  mismatch/phase/budget; site-density extension, distance/recombination
  sensitivity and coverage-class weights.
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
(`0.0111x U`) and the universal bound alone does not exclude rescue.
