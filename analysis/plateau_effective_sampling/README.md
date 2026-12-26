# Stage 1 effective-sampling reproducibility (revision 3)

Run from the repository root:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

`stage1_design.json` is the frozen revision-3 protocol (revision 1/2 are kept
as superseded provenance). It defines the core-masked direction-averaged
primary estimator, within-chromosome spatial autocovariance precision,
empirical lower-census growth-trend null, clade/covariate sensitivity and
absolute-versus-log dispersion interpretation.

`plateau_effective_sampling.py` writes:
- `stage1_rejection_scope.tsv`;
- `stage1_concentration_summary.tsv` (log and absolute dispersion, CV, range);
- `stage1_window_mapping_coverage.tsv` (direction files and reconstructed
  primary pi_total match);
- `stage1_window_direction_precision.tsv` (per-direction core pi, pair counts,
  lag autocorrelations, supported-lag spatial DEFF/B_eff/SE);
- `stage1_window_precision.tsv` (species direction-averaged precision and
  full/partial spatial-support status);
- `stage1_high_census_taxa.tsv` (`Nc>=1e9` taxa with precision status);
- `stage1_measurement_variance.tsv` (full-support and partial-support
  sensitivities, all opened/closed bins);
- `stage1_null_concentration.tsv` (empirical linear-growth trend null,
  Gaussian sensitivity grid, bootstrap variance ratios);
- `stage1_clade_sensitivity.tsv`, `stage1_covariate_sensitivity.tsv`;
- `stage1_validation.json`.

`plateau_effective_sampling_checks.py` independently checks primary-estimator
reconstruction, concentration summaries, direction core sums, one raw-window
spatial recomputation, high-census support/DEFF/B_eff bounds, open-ended
measurement rows, null probabilities and bootstrap intervals.

No manuscript, supplement, release or deposit file is modified.
