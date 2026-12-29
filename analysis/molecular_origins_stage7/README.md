# Stage 7 — finite-population stationary sensitivity

This directory contains the reproducible Stage 7 calculation for the four-
nucleotide switching copying model.  No random simulations are used.

## Files

* `model.py` — reduced generator, exact p-marginal quadrature, fixed-p
  telegraph finite-volume solver, converged Jacobi spectral reference,
  stationary linear-response derivative and limiting-cap roots.
* `run.py` — scans 8 scenarios over a 45-point Nc grid (0.05 dex to 1e9.5,
  0.25 dex above), integrates the exact p marginal, budgets truncation /
  quadrature / root / coupling / interpolation errors, computes stationary
  sensitivities and writes `stage7_stationary.tsv`, `stage7_scenarios.tsv`,
  `stage7_sensitivity_validation.tsv` and `stage7_design.json`.
* `validation.py` — static/fast limits, reduced p=1 spectral vs FV check,
  exact M=4 small-population chains and full-joint envelope.
* `full2d_validation.py` — mpmath 2D (p,v) full-joint stationary validation at
  Nc=1e8 and 1e9 (pN=8, vN=60/80/100 extrapolated).
* `checks.py` — executable assertions for all principal classifications and
  numerical validations.
* `plot_stage7.R` — correction-sign, sensitivity, cap and bounds figures.
* `reproduce_all.sh` — full deterministic reproduction from repository root.

## Key outcomes

* Finite-M stationary corrections are controlled **below** the large-census
  limit in the low/mid-census controlled region (no controlled above-limit
  point).  High-census nominal corrections turn to ~1e-8–1e-7 positive but
  are inside the conservative 3e-6 conditional-slice vs full-joint envelope,
  so their sign is unresolved.
* Permanent g=.014, .05 and .178 controls are supported over the full five
  decades [1e8, 1e13]; switching half-root scenarios are unresolved only at
  high census because the coupling-slope budget crosses beta=0; switching
  full-root scenarios are excluded by controlled beta>0.1 at low census;
  W/S-only is excluded by T≫0.01643.
* Exact permanent/small-population (M=4 semantics-level inflated-rate)/p=1/static/fast
  validations and the full-joint envelope (measured at sw_g0.05_half Nc=1e8,1e9;
  transferred to other switching scenarios as an explicit assumption) are recorded
  in `stage7_validation.tsv` and `stage7_validation_summary.json`.

## Reproduce

```bash
cd /moosefs/erikg/lewontin-paradox
S7_WORKERS=24 analysis/molecular_origins_stage7/reproduce_all.sh
```

The full run takes several minutes on 24 workers (deterministic; no RNG).
PDFs are Cairo-generated and not bitwise reproducible; PNGs, TSVs/JSONs and
scripts are hash-tracked in clean-checkout evidence.
