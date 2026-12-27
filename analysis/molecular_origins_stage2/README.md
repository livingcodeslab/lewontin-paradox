# Stage 2 molecular-origins analysis: four-nucleotide finite-population model

This directory contains the Stage 2 model, matched scenario comparisons,
component-elasticity interval diagnostics, figures, independent checks and
formalization evidence.

## Files

- `model.py` — four-nucleotide class/identity diffusion model, exact stationary
  class moments, exact conditional-Dirichlet stationary law for GC-conserving diversity, exact
  identity-class association bounds, Stage 1 event-weighted tract saturation, and
  converged five-point log-census derivatives.
- `run.py` — generates `stage2_predictions.tsv` (135 rows: 3 scenarios × 45 census
  points), `stage2_summary.tsv`, `stage2_interval_diagnostics.tsv` and
  `stage2_metrics.json`.
- `checks.py` — independent verification: exact neutral recovery, independent
  SciPy/quadrature moments, direct Poisson-binomial/Bessel saturation, independent
  exact-law evaluator with 7-point continuous derivatives and component identity, interval algebra, exact
  finite-M four-allele Wright–Fisher Markov chains, high-population limits and
  programmatic report assertions. Writes `stage2_validation.json`.
- `plot_stage2.R` — R/ggplot2 vector figures using `analysis/theme_lewontin.R`.
- `stage2_design.json` — explicit model, calibration, mapping and diagnostic
  specification.
- `stage2_validation.json`, `stage2_small_markov_validation.tsv`,
  `lean_build_stage2.log`, `lean_fresh_build_attempt.log` — validation and
  formalization evidence.
- `figures/` — vector PDFs and PNG previews.
- `adversarial_review.md`, `adversarial_review_raw.md`,
  `adversarial_review_round2.md`, `adversarial_review_round2_raw.md`,
  `adversarial_review_round3.md`, `adversarial_review_round3_raw.md` and
  `adversarial_review_evidence.json` — independent review reports and provenance
  (initial APPROVE; post-auditor repairs verified; round-3 APPROVE).
- `clean_checkout_evidence.json` — clean git-archive reproduction hashes.

## Run

```sh
python3 analysis/molecular_origins_stage2/run.py
python3 analysis/molecular_origins_stage2/checks.py
Rscript analysis/molecular_origins_stage2/plot_stage2.R
```

The proportional mapping is Ne = 0.1 Nc, M = 0.2 Nc; it cannot impose a shallow
total-diversity slope by construction. The admissible `pi_co` elasticity interval
is an algebraic diagnostic for a total-elasticity target of [0, 0.1], not an
empirical confidence interval.


## Scope of the moment balance and bounds

The exact π_co moment balance, Δ criterion and association bounds apply only to
the specified constant-size four-state Wright-Fisher diffusion with symmetric
mutation and identity-blind genic class selection. Mechanisms that change the
generator (for example asymmetric mutation, direct identity preference,
context-dependent repair or linked hitchhiking/background selection) introduce
additional terms and are not bounded by those inequalities.
