# Stage 3 molecular-origins analysis: controlled rescaled-WF simulation and exact generator

Stage 3 on `research/plateau-dialectic-2026-12` from Stage 2 baseline
`b4889f3`. Minimal explicit eight-haplotype model with corrected tract mixture
and finite-N/rate scaling Monte Carlo across `Nc=1e4–1e13` (37 points).

- `model.py` — exact focal-generator decomposition, matched Stage 2 unlinked
  predictions (with `s_scale`), tract/recombination kernel, deterministic
  limits and rigorous `pi_co` lower bound.
- `wf_mc.cpp`, `simulate.py`, `simulate_extras.py`,
  `simulate_sensitivity_elasticity.py`, `simulate_linkage_off.py`,
  `simulate_sensitivity_convergence.py` — deterministic-seed GSL-binomial
  rescaled Wright–Fisher MC (8-haplotype and matched 4-base controls), with
  distinct mixed streams, `Tgen=max(3e5,5000/(M_actual mu),30/mu_sim)`,
  rate-halving convergence, three-census sensitivity, exact conditional
  multi-mutant monomorphic shortcut, empirical physical r=0.5 grid
  linkage-off control and short-vs-doubled-duration sensitivity convergence
  checks.
- `run.py` — component log-ratio control-variate spline calibration (256
  bootstrap draws, intervals widened to include point estimates), primary
  predictions and neutral-relative suppression for all controls, suppression
  budget, derivative relation, required population-dependent suppression
  profile, corrected local-stencil finite-difference elasticity validation and
  sensitivity merge at `Nc` only; writes all TSVs/JSON.
- `checks.py` — symbolic exact generator, exact finite-M chains including
  weak-selection O(s^2), direct simulator-vs-exact stationary validation,
  exact and grid-wide physical-r linkage-off controls, exact Kummer/Bessel
  Stage 2 validation (independent logit quadrature + mpmath Bessel saturation
  for all 111 controls), component H/Q validation metrics, unit-elasticity and
  endpoint FD validation, shortcut on/off validation, sensitivity merge and
  duration checks, primary 23,680-stream seed audit, budget derivative intervals
  (actual negative lower endpoints plus separate monotone-clipped columns) and
  deterministic limits.
- `plot_stage3.R`, `figures/` — two 2×2 R/ggplot2/theme_lewontin figures with
  five distinct colours, bottom legends, component `pi_ch`/`pi_co` panels
  including controls, MC bands and sensitivity diversity/elasticity responses.
- `stage3_design.json`, `stage3_metrics.json`, `stage3_validation.json`,
  `clean_checkout_evidence.json`, `lean_build_evidence.json`; historical
  reviews `adversarial_review_round1*`–`round10*` are prior versions; current
  review is `adversarial_review_round12*` (round 11 covered the preceding
  revision).

Run:
```sh
bash analysis/molecular_origins_stage3/reproduce_all.sh
```
or separately compile with GSL (`g++ -O3 -fopenmp -o analysis/molecular_origins_stage3/wf_mc_bin analysis/molecular_origins_stage3/wf_mc.cpp -lgsl -lgslcblas`), run the four `simulate*.py` scripts plus `simulate_sensitivity_convergence.py`, then `run.py`, `checks.py`, `plot_stage3.R`.
MC outputs are tracked deterministic fixed-seed artifacts; `reproduce_all.sh`
reruns compilation, all simulations, analysis, checks and figures. Benchmarks
`pi_total<=0.01643` and total elasticity in `[0,0.1]` are diagnostics, not
empirical confidence bounds.
