# Stage 1 effective-sampling reproducibility

Run from the repository root:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

The frozen protocol is `stage1_design.json`. `plateau_effective_sampling.py`
writes:
- `stage1_rejection_scope.tsv` — separation of the empirical phenomenon from
  prior model/cap/correction and audit rejections;
- `stage1_concentration_summary.tsv` — counts, log10 and absolute diversity
  spread by window and cumulative census regimes under both masks;
- `stage1_window_precision.tsv` and `stage1_window_block_sensitivity.tsv` —
  species-level genomic block precision, jackknife SE/design effect/B_eff for
  the chosen canonical window direction (10 Mb primary; 5/10/20 Mb sensitivity);
- `stage1_window_mapping_coverage.tsv` — candidate-file mapping and canonical
  direction diagnostics;
- `stage1_high_census_taxa.tsv` — all `Nc>=1e9` taxa with diversity components
  and genomic precision;
- `stage1_measurement_variance.tsv` — observed between-species log variance
  minus approximate within-window measurement variance;
- `stage1_null_concentration.tsv` — exploratory Gaussian lower-tail
  probabilities and variance ratios with species bootstrap intervals;
- `stage1_validation.json` and `stage1_validation` checks in
  `plateau_effective_sampling_checks.py`.

Window files are read from the legacy and current-PAF window directories
recorded in the frozen design; no manuscript, supplement, release or deposit
files are modified.
