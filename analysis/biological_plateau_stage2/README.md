# Stage 2 — finite-population robustness map and focal-mixture feasibility

This directory contains the deterministic Stage 2 calculation for the
biologically resolved plateau direction (`DIRECTION.md`).  No random
simulations are used.

## Files

* `model.py` — generalized minimal four-base model with explicit `(mu, U,
  delta)`, generalized p-marginal quadrature, exact permanent 1D within-S
  solution, vectorized fixed-p telegraph finite-volume solver, converged
  Jacobi-spectral switching reference, large-census limits and limiting-cap
  roots, and mutation-only background moments.
* `run.py` — scans the 90-combination Stage 1 `(delta, mu, U)` grid across
  permanent g=0.014/0.05/0.178 and half/full switching at g=0.05/0.178 where
  row-specific roots exist; propagates truncation, quadrature, root, coupling
  and interpolation error budgets; computes two-sided and retained old
  one-sided classifications and correction-sign diagnostics; scales the
  conditional-slice coupling envelope; reproduces the eight audited reference
  classifications.
* `mixture.py` — fixed-site copying/noncopying-background mixture equations,
  composition/diversity/slope feasibility, high-census limits and denominator
  audit.
* `validation.py` — independent numerical/analytic checks and mixture algebra
  checks; writes `stage2_validation.tsv` and `stage2_validation.json`.
* `checks.py` — executable assertions for principal quantitative claims;
  writes `stage2_checks.json`.
* `plot_stage2.R` — two vector PDF/PNG figures (grid classification and
  coupling; mixture feasibility and background-suppression constraints).
* `reproduce_all.sh` — deterministic end-to-end reproduction from the
  repository root.
* `stage2_missing_scenarios.tsv` — explicit 22 missing switching
  scenario-combinations (11 missing roots × half/full).
* `lean_build_evidence.json` — cached Lean build and fresh non-cached attempt.

## Key results

* 608 defined grid cases: 343 supported, 168 excluded, 97 unresolved under
  `T <= 0.01643` and `|beta| <= 0.1` with uncertainty.  Eleven roots are
  missing (10 at g=.05, 1 at g=.178), recorded separately; no switching
  case is silently dropped.  The eight Stage 1 reference classifications
  are reproduced exactly, including old one-sided statuses.
* Finite-population classification differs from the high-census level
  screen: some cases with high-census T_inf <= cap are excluded or
  unresolved over the full Nc interval, and high-census T_inf > cap cases
  can only be classified with the full interval and uncertainty budget.
* Coupling-scale sensitivity is explicit: supported counts remain 343 at
  scales 0–2x, then 342 at 10x, 339 at 100x and 199 at 1000x; the baseline
  reference statuses match the Stage 1 coupling table exactly.
* Fixed-site mixtures of a copying-affected fraction f and any ordinary
  mutation-only background fail joint feasibility for all 608 cases:
  symmetric p_bg=0.5 cannot lower composition below GC_high=0.457;
  admissibly asymmetric backgrounds still require f >= 0.970–1.524 while
  composition permits f <= 0.457–0.460 at best (p_bg=0; lower endpoint 0.3862–0.3887), and high-census
  aggregate diversity at f_comp_max is 0.272–0.294 > cap.  Maximum allowed
  background diversity at the composition boundary is -0.0139 to 0.0289
  (16 cases allow no positive background diversity), versus 0.0399–0.5000
  for neutral mutation-only backgrounds; required suppression is >=17.3x
  (median ~26x, plus 16 infinite cases).  Associated aggregate slope at
  f_comp_max exceeds 0.1 in all cases (upper envelope 0.560–0.891).
* Further mechanism suppressing background diversity and altering its
  census slope is therefore required if the copying mechanism is to survive
  the composition constraint; this is a conditional necessity result, not
  an empirical identification.

## Reproduce

```bash
cd /moosefs/erikg/lewontin-paradox
S2_WORKERS=96 analysis/biological_plateau_stage2/reproduce_all.sh
```

The full run is deterministic and takes several minutes on 96 workers.
PDFs are Cairo-generated and not bitwise reproducible; PNGs, TSVs/JSONs and
scripts are hash-tracked in clean-checkout evidence.
