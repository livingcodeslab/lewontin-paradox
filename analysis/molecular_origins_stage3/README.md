# Stage 3 molecular-origins analysis: explicit eight-haplotype model and bounded linkage envelope

Built on the audited Stage 2 baseline `b4889f3`. Eight haplotypes `(b,y)` with
focal base `b in {A,T,G,C}` and one neighboring W/S polymorphism `y in {W,S}`;
class-only additive copying with Stage 2 marginal `s_eff` evaluated once;
symmetric focal Jukes-Cantor and neighbor class mutation; corrected shared-tract
kernel `K(d)` and effective uncoupling `r_eff(d)`.

- `model.py` — joint model, exact focal generator decomposition documented,
  Stage 2 matched unlinked evaluator with `s_scale` support, two-site BGS
  baseline and explicit 100x/cap-0.25 conservative linkage uncertainty envelope,
  matched sensitivity, continuous roots.
- `run.py` — writes `stage3_predictions.tsv` (225 rows), `stage3_summary.tsv`,
  `stage3_suppression_budget.tsv`, `stage3_linkage_sensitivity.tsv`,
  `stage3_metrics.json`, `stage3_deterministic_limits.tsv`.
- `checks.py` — symbolic exact generator identity; exact finite-M
  eight-haplotype WF chains and joint-haplotype covariance terms; weak-selection
  O(s^2) check; envelope containment; independent Kummer/Bessel evaluator and
  6-point elasticity; neutral/linkage-off/continuous-root checks; deterministic
  limits; matched sensitivity denominator assertions. Writes
  `stage3_validation.json` and `stage3_small_eight_haplotype*.tsv`.
- `plot_stage3.R`, `figures/` — R/ggplot2/theme_lewontin vector figures.
- `stage3_design.json`, `lean_build_evidence.json`, logs, historical review
  artifacts (`adversarial_review_round1*`–`round5*` belong to earlier rejected
  versions; current revision reviews are `round6*` and later).

Run:
```sh
python3 analysis/molecular_origins_stage3/run.py
python3 analysis/molecular_origins_stage3/checks.py
Rscript analysis/molecular_origins_stage3/plot_stage3.R
```
Mapping retained: `Ne=0.1Nc`, `M=0.2Nc`. Benchmarks `pi_total<=0.01643` and
total elasticity in `[0,0.1]` are diagnostics, not empirical confidence bounds.
The linked interval is a conservative decision envelope, not an exact
diffusion solution.
