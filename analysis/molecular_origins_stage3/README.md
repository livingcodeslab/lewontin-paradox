# Stage 3 molecular-origins analysis: linked two-locus extension

Minimal explicit linked model (one neighboring W/S polymorphism linked to a
four-nucleotide focal GC-conserving identity factor) built on the audited
Stage 2 baseline `b4889f3`.

- `model.py` — tract coverage kernel K(d), physical/effective recombination,
  background-selection factor B=exp[-a/(s_eff+r_eff)], focal identity covariance
  balance and matched linked/unlinked/neutral predictions.
- `run.py` — writes `stage3_predictions.tsv` (225 rows), `stage3_summary.tsv`,
  `stage3_suppression_budget.tsv`, `stage3_linkage_sensitivity.tsv`,
  `stage3_constant_B_simultaneous.tsv` and `stage3_metrics.json`.
- `checks.py` — independent Kummer/mpmath/Bessel evaluation, exact covariance
  balance, exact finite-M 4-haplotype two-locus WF chains with matched genic
  selection map, linkage-off/neutral/high-M recovery, budget inversion and
  report assertions; writes `stage3_validation.json` and
  `stage3_small_two_locus.tsv`.
- `plot_stage3.R`, `figures/` — R/ggplot2/theme_lewontin vector figures.
- `stage3_design.json`, `lean_build_evidence.json`, logs and review artifacts
  (`adversarial_review.md`, `adversarial_review_round1_raw.md`,
  `adversarial_review_round2.md`, `adversarial_review_round2_raw.md`,
  `adversarial_review_evidence.json`).

Run:
```sh
python3 analysis/molecular_origins_stage3/run.py
python3 analysis/molecular_origins_stage3/checks.py
Rscript analysis/molecular_origins_stage3/plot_stage3.R
```

Mapping retained: `Ne=0.1Nc`, `M=0.2Nc`. The target benchmarks
`pi_total<=0.01643` and total elasticity in `[0,0.1]` are diagnostics, not
empirical confidence bounds.
