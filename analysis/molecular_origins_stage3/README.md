# Stage 3 molecular-origins analysis: explicit eight-haplotype model (intermediate-M unresolved)

Built on Stage 2 baseline `b4889f3`. Explicit eight haplotypes `(b,y)` with
class-only additive copying, symmetric mutation, corrected shared-tract kernel
`K(d)` and effective recombination `r_eff(d)` capped at `1/2`.

- `model.py` — model, exact focal-generator decomposition, matched Stage 2
  unlinked predictions with `s_scale`, rigorous generator lower bound on
  `pi_co`, tract kernel, continuous Stage 2 roots. No multiplicative envelope.
- `run.py` — writes `stage3_predictions.tsv` (135 unlinked/neutral rows),
  , `stage3_suppression_budget.tsv` (diagnostic required
  suppression), `stage3_linkage_sensitivity.tsv` (d/r_eff kernel table),
  `stage3_deterministic_limits.tsv`, `stage3_metrics.json`.
- `checks.py` — symbolic exact generator identity; joint-haplotype covariance
  terms from exact chains; 10-case finite-M 8-haplotype WF validation including
  weak auditor case and `O(s^2)`; matched four-base/8-hap limitation; Kummer/
  Bessel pointwise and 6-point elasticity; lower bound; continuous roots;
  deterministic limits; writes `stage3_validation.json`,
  `stage3_small_eight_haplotype_validation.tsv`, `stage3_exact_chain_sensitivity.tsv`.
- `plot_stage3.R`, `figures/` — component diversity, elasticity, diagnostic
  suppression, and exact-chain sensitivity figures.
- Historical review artifacts `adversarial_review_round1*`–`round6*` concern
  superseded versions; round-7 review requested two textual fixes (both applied); current round-8 review `adversarial_review_round8*` is APPROVE.

Run:
```sh
python3 analysis/molecular_origins_stage3/run.py
python3 analysis/molecular_origins_stage3/checks.py
Rscript analysis/molecular_origins_stage3/plot_stage3.R
```
Mapping retained: `Ne=0.1Nc`, `M=0.2Nc`. Diagnostic benchmarks are not
empirical confidence bounds. Intermediate finite-population linked predictions
and linked elasticity are unresolved; no negative rescue claim is made.
