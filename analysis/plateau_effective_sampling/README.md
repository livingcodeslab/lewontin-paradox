# Stage 1 effective-sampling reproducibility (revision 6)

Run from the repository root:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

`stage1_design.json` is the frozen revision-6 protocol; v1-v5 are retained as
superseded provenance. Revision 6 addresses the `3513e22` audit findings while
retaining the earlier audit corrections:

- current-PAF precision scaling uses current core-mask summary covariates
  (`aligned`, `n_win`, `ratio_core`, `ts_core`, `f_core`, `f_fringe`, `f_junk`);
  all 156 current complete cases are checked against legacy values;
- spatial precision uses a weighted Newey-West/Bartlett-kernel HAC variance
  that is positive semidefinite by construction, with 5/10/20 Mb lag-range
  sensitivity and largest-sequence PSD checks for every supported high-census
  direction;
- multiple assembly pairs and reciprocal directions are separated at pair and
  species level, and the combined variance is a descriptive conservative proxy,
  not an established lower bound;
- PGLS dispersion uses order-invariant response residuals (verified under
  input-row reversal); high-census phylogenetic independent contrasts use named
  trait vectors explicitly aligned to tree tip order; aligned length is
  explicitly a genome-length proxy, not genetic map length; no primary-panel
  genetic map or independent demographic/mutation calibration is available;
- covariate sensitivity reports systematic residual diagnostics and does not
  interpret increased residual SD as compression removal;
- the residual variance-ratio bootstrap refits the lower-census trend in every
  replicate (fixed-trend intervals retained only as reference columns);
- `B_eff` is labelled an effective 1 Mb window count under spatial HAC, not
  genealogical replication; individual representativeness is unidentified and
  the independent neutral-growth comparison remains deferred.

Outputs under `analysis/plateau_effective_sampling/`:
- `stage1_rejection_scope.tsv`;
- `stage1_concentration_summary.tsv` (log and absolute dispersion, CV, range);
- `stage1_window_mapping_coverage.tsv`,
  `stage1_window_direction_precision.tsv`,
  `stage1_window_precision.tsv`, `stage1_window_pair_precision.tsv`,
  `stage1_window_lag_sensitivity.tsv`, `stage1_spatial_psd_checks.tsv`
  (core-masked direction-averaged estimator, weighted Bartlett HAC covariance,
  DEFF/B_eff, lag-range sensitivity, pair components and full/partial support);
- `stage1_high_census_taxa.tsv` (`Nc>=1e9` taxa with precision status);
- `stage1_current_covariate_audit.tsv` (corrected current-mask covariates);
- `stage1_measurement_variance.tsv` (all 20 groups including `[1e10,inf)`;
  full-support and partial-support descriptive proxy columns kept distinct);
- `stage1_null_concentration.tsv` (empirical linear-growth trend null,
  Gaussian sensitivity grid, fixed-trend reference and trend-refit residual
  bootstrap intervals);
- `stage1_clade_sensitivity.tsv`, `stage1_covariate_sensitivity.tsv`
  (including high-residual sign/census diagnostic columns),
  `stage1_precision_scaling.tsv`;
- `stage1_phylogeny_input.tsv`, `stage1_phylogeny_sensitivity.tsv`,
  `stage1_phylogeny_high_pic.tsv`;
- `stage1_validation.json`.

The R helper `analysis/plateau_effective_phylogeny.R` performs the PGLS/PIC
sensitivity and is invoked by the main script. `plateau_effective_sampling_checks.py`
independently checks concentration recomputation, core-masked primary
reconstruction, direction core sums, weighted-HAC recomputation at 5/10/20 Mb
for all 22 supported high-census directions, largest-sequence Bartlett-kernel
PSD eigenvalues, B_eff bounds, high-census support/status, pair-level component
recomputation, current-covariate OLS, open-ended measurement rows, empirical
null probabilities and trend-refit/bootstrap intervals, covariate residual
diagnostics, PGLS/PIC reversal-invariance and named-vector alignment,
phylogenetic outputs, reporting claim boundaries and rejection-scope
classifications.

No manuscript, supplement, release or deposit file is modified.
