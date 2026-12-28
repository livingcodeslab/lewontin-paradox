# Stage 3 molecular-origins analysis: explicit linked four-nucleotide/neighbor model

Minimal joint model built on the audited Stage 2 baseline `b4889f3`:
eight haplotypes `(b,y)` with focal base `b in {A,T,G,C}` and one neighboring
W/S polymorphism `y in {W,S}`; symmetric four-base mutation and neighbor class
mutation; additive class-only genic copying with the Stage 2 marginal `s_eff`;
tract co-coverage kernel `K(d)` and effective uncoupling `r_eff(d)`; and a
finite-N selection-efficacy linkage closure `B_N` scaling the focal effective
size `M_eff=B_N M`.

- `model.py` — explicit model specification, tract kernel, recombination,
  finite-N linkage closure, focal conditional-Dirichlet evaluation, covariance
  balance and matched predictions.
- `run.py` — writes `stage3_predictions.tsv` (225 rows), `stage3_summary.tsv`,
  `stage3_suppression_budget.tsv`, `stage3_linkage_sensitivity.tsv`,
  `stage3_constant_B_simultaneous.tsv` and `stage3_metrics.json`.
- `checks.py` — independent mpmath/scipy/Bessel evaluator, independent 6-point
  elasticity, exact covariance bound reconstruction, neutral/unlinked/
  linkage-off/no-double-counting checks, continuous budget roots, structural
  no-simultaneous assertions, and exact finite-M 8-haplotype Wright-Fisher
  chains with matched genic selection maps; writes `stage3_validation.json`,
  `stage3_small_eight_haplotype.tsv` and
  `stage3_small_eight_haplotype_validation.tsv`.
- `plot_stage3.R`, `figures/` — R/ggplot2/theme_lewontin vector figures.
- `stage3_design.json`, `lean_build_evidence.json`, logs and review artifacts.
  `adversarial_review_round1*` and `adversarial_review_round2*` are historical
  reviews of the superseded first model attempt; the revised model's review is
  recorded in `adversarial_review_round3*` through `round5*` (rounds 3 and 5
  APPROVE; round 4 REVISE for a single stale report sentence, corrected before
  round 5).

Run:
```sh
python3 analysis/molecular_origins_stage3/run.py
python3 analysis/molecular_origins_stage3/checks.py
Rscript analysis/molecular_origins_stage3/plot_stage3.R
```
Mapping retained: `Ne=0.1Nc`, `M=0.2Nc`. The target benchmarks
`pi_total<=0.01643` and total elasticity in `[0,0.1]` are diagnostics, not
empirical confidence bounds.
