# Stage 1 effective-sampling reproducibility (revision 4)

Run from the repository root:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

`stage1_design.json` is the frozen revision-4 protocol; v1–v3 are retained as
superseded provenance. Revision 4 treats reciprocal alignments as shared-genome
technical measurements (no pseudoreplicated variance reduction), requires at
least five supported spatial lags and 20% lag-1 window coverage, excludes
zero-core directions, reports full versus partial spatial support explicitly,
and adds empirical-trend, clade, covariate and precision-scaling diagnostics.

Outputs under `analysis/plateau_effective_sampling/`:
- `stage1_rejection_scope.tsv`;
- `stage1_concentration_summary.tsv` (log and absolute dispersion, CV, range);
- `stage1_window_mapping_coverage.tsv`, `stage1_window_direction_precision.tsv`,
  `stage1_window_precision.tsv` (core-masked direction-averaged estimator,
  spatial covariance, DEFF/B_eff and full/partial support status);
- `stage1_high_census_taxa.tsv` (`Nc>=1e9` taxa with precision status);
- `stage1_measurement_variance.tsv` (all 20 groups including `[1e10,inf)`;
  full-support and partial-support sensitivity columns kept distinct);
- `stage1_null_concentration.tsv` (empirical linear-growth trend null and
  Gaussian sensitivity grid);
- `stage1_clade_sensitivity.tsv`, `stage1_covariate_sensitivity.tsv`,
  `stage1_precision_scaling.tsv`;
- `stage1_validation.json`.

`plateau_effective_sampling_checks.py` independently checks concentration
recomputation, core-masked primary reconstruction, direction core sums, a raw
window spatial recomputation, real B_eff bounds, high-census support/status,
open-ended measurement rows, empirical null probabilities/bootstrap intervals,
clade/covariate/precision-scaling tables and rejection-scope classifications.

No manuscript, supplement, release or deposit file is modified.
