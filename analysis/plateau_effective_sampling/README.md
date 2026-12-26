# Stage 1 effective-sampling reproducibility (revision 7)

This directory contains the frozen Stage 1 sampling/observability analysis for
dialectic run `d-20261226T173537-aa575a53`. The working manuscript, supplement,
release tags and public deposits are not modified by these scripts.

## Requirements

- Python 3.12.3 with `numpy` 1.26.4, `pandas` 2.1.4 and `scipy` 1.11.4.
- `Rscript` (R 4.3.3) with `ape` 5.8.1 and `nlme` 3.1.164 (for PGLS/PIC).
- Bash/POSIX utilities for the staging examples.

The Python and R versions above are the versions used for the committed outputs;
later patch releases should be checked against `stage1_validation.json` and
the independent checks before mixing outputs.

## Input staging

Both required window directories are git-ignored because they are large. They
must be present (or pointed to by environment variables) before the analysis:

1. **Legacy windows** (`results/vgp500/v1/windowed_1mb/`, 1,053 `.win`
   entries). In the working archive these are symlinks to the external
   directory
   `/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win1/`. Restore
   the symlinks or copy the `.win` files into
   `results/vgp500/v1/windowed_1mb/`, or set:

   ```sh
   export VGP_LEGACY_WINDOWS=/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win1
   ```

   (`VGP_LEGACY_WINDOWS` must contain the flat `*_vs_*.win` files; a symlink
   directory such as `results/vgp500/v1/windowed_1mb` also works.)

2. **Current-PAF windows** (`results/vgp500/v1/tract_work/windows/`, 1,050
   `.win` files, about 308 MB in the working archive). Restore/copy the `.win`
   files into that directory from the project archive, or set:

   ```sh
   export VGP_CURRENT_WINDOWS=/path/to/tract_work/windows
   ```

3. All other inputs are tracked in the repository, including:
   - `results/vgp500/v1/pi_per_pair_qc.tsv` (pair/species mapping);
   - `results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv`
     (current core-mask covariates);
   - `results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk` (VGP phylogeny);
   - `results/vgp500/v1/greenspoon_full.csv` and surveyed census-interval
     inputs used by `plateau_target.build_census_intervals`;
   - approved Stage 1/3/4 outputs used by the rejection-scope table.

The main script resolves the two window directories from
`VGP_LEGACY_WINDOWS` / `VGP_CURRENT_WINDOWS` and fails if required mapped files
are missing. On the working archive the default paths contain 1,053 and 1,050
`.win` files respectively; the independent checks verify these counts.

## Run

From the repository root:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

The main script invokes `analysis/plateau_effective_phylogeny.R` for PGLS and
high-census phylogenetic independent contrasts.

## Frozen protocol and provenance

`stage1_design.json` is the frozen revision-7 protocol for the prospective
sensitivity suite; v1-v6 are retained as superseded design files. Revision 6
corrective analyses (current-mask covariates and trend-refit residual
bootstrap) were inspected before the v6 design document was written and are
explicitly documented as post-inspection corrective analyses in
`stage1_protocol_provenance.json` (not prospective confirmatory tests). Two
revision-7 scoping diagnostics (Scomber scombrus reclassified-mask jackknife
and the Birds+Fish clade-matched comparator) were also inspected before the
revision-7 freeze; the provenance file records them. Revision 7 freezes the
full sensitivity suite prospectively for the committed rerun.

Revision 7 includes:

- current-PAF precision scaling with current core-mask summary covariates
  (`stage1_current_covariate_audit.tsv`);
- weighted Newey-West/Bartlett spatial HAC precision with 5/10/20 Mb lag
  sensitivity and largest-sequence PSD checks (`stage1_spatial_psd_checks.tsv`);
- reclassified-mask 10 Mb delete-block jackknife sensitivity
  (`stage1_mask_reestimation_sensitivity.tsv`) alongside fixed-mask block
  jackknife; the primary spatial HAC precision remains conditional on the
  original core mask;
- assembly-pair and reciprocal-direction separation
  (`stage1_window_pair_precision.tsv`), with the combined variance labelled a
  descriptive conservative proxy, not an established lower bound;
- exploratory clade-matched lower-census comparator
  (`stage1_clade_matched_null.tsv`), census-source restriction/leave-one-out
  (`stage1_source_sensitivity.tsv`) and archived 89-interval endpoint
  sensitivities (`stage1_interval_sensitivity.tsv`);
- model-relative required-compensation summaries
  (`stage1_required_compensation.tsv`), explicitly not biological calibration;
- covariate residual diagnostics showing systematic negative high-census
  extrapolation, order-invariant PGLS response residuals and tree-tip-aligned
  named-vector PICs (`stage1_phylogeny_*`);
- trend-refit residual bootstrap intervals with fixed-trend reference columns
  only (`stage1_null_concentration.tsv`).

`B_eff` is an effective 1 Mb window count under spatial HAC, not an estimated
number of independent genealogies. Individual representativeness and an
independent neutral-growth comparison remain unidentified/deferred.

## Outputs

Under `analysis/plateau_effective_sampling/`:

- `stage1_rejection_scope.tsv`;
- `stage1_concentration_summary.tsv`;
- `stage1_window_mapping_coverage.tsv`,
  `stage1_window_direction_precision.tsv`,
  `stage1_window_precision.tsv`, `stage1_window_pair_precision.tsv`,
  `stage1_window_lag_sensitivity.tsv`, `stage1_spatial_psd_checks.tsv`,
  `stage1_mask_reestimation_sensitivity.tsv`;
- `stage1_high_census_taxa.tsv`;
- `stage1_current_covariate_audit.tsv`;
- `stage1_measurement_variance.tsv`;
- `stage1_null_concentration.tsv`, `stage1_clade_matched_null.tsv`,
  `stage1_source_sensitivity.tsv`, `stage1_interval_sensitivity.tsv`,
  `stage1_required_compensation.tsv`;
- `stage1_clade_sensitivity.tsv`, `stage1_covariate_sensitivity.tsv`,
  `stage1_precision_scaling.tsv`;
- `stage1_phylogeny_input.tsv`, `stage1_phylogeny_sensitivity.tsv`,
  `stage1_phylogeny_high_pic.tsv`;
- `stage1_protocol_provenance.json`, `stage1_validation.json`.

`plateau_effective_sampling_checks.py` independently checks input counts,
concentration recomputation, core-masked primary reconstruction, direction core
sums, weighted-HAC recomputation at 5/10/20 Mb for all 22 supported high-census
directions, largest-sequence Bartlett-kernel PSD eigenvalues, B_eff bounds,
high-census support/status, fixed and reclassified mask jackknife sensitivity,
pair-level component recomputation, current-covariate OLS, open-ended
measurement rows, empirical null probabilities and trend-refit/bootstrap
intervals, clade-matched/source/interval/required-compensation sensitivities,
covariate residual diagnostics, PGLS/PIC reversal-invariance and named-vector
alignment, phylogenetic outputs, protocol provenance and reporting claim
boundaries.

No manuscript, supplement, release or deposit file is modified.
