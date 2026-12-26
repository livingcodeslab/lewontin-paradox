# Stage 1 effective-sampling reproducibility (revision 47)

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

1. **Legacy windows.** The upstream frozen directory
   `/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win1/` contains
   **1,045** `.win` direction files. The git-ignored working directory
   `results/vgp500/v1/windowed_1mb/` contains **1,053** entries: 1,045 symlinks
   to that upstream directory plus 8 additional locally produced `.win` files
   (see `docs/alignment-provenance.md`). All **529 required legacy mapped
   direction files** for the primary analysis are present in the upstream 1,045
   files. Restore/copy the required files, or point directly at the upstream
   directory (this override is supported and independently checked):

   ```sh
   export VGP_LEGACY_WINDOWS=/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win1
   ```

   Users may restore **only the required mapped files** listed in
   `stage1_required_windows.tsv` (529 legacy + 527 current direction names).
   The checks verify that every file in the manifest exists and do not require
   any directory total (1,045/1,050/1,053 are reference counts only), so the
   1,045-file upstream override and a minimal 529-file legacy staging both
   pass.

2. **Current-PAF windows.** `results/vgp500/v1/tract_work/windows/` contains
   **1,050** `.win` files (about 308 MB), including all **527 required current
   mapped direction files**. Restore/copy the `.win` files into that directory
   from the project archive, or set:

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
are missing. The independent checks verify that all files in
`stage1_required_windows.tsv` (529 legacy + 527 current) exist in the selected
directories; they do not impose any directory-total lower bound, so required-
only staging or the 1,045-file upstream override passes.

## Run

From the repository root:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

The main script invokes `analysis/plateau_effective_phylogeny.R` for PGLS and
high-census phylogenetic independent contrasts.

## Frozen protocol and provenance

`stage1_design.json` is the current revision-47 protocol; v1-v46 are retained as
superseded design files. The revision-10 species-level break-even calculation
observed at 19:03:47 UTC is documented as an inspected corrective analysis;
revision-13 corrections were prospectively frozen before execution. Revision 13
requires exact (species,pair_id) QC associations, species-level mutation
dispersion, strict ordered within-species recombination contrasts with
consistent signs, proportional-slope margin, GC-conserving passenger evidence
for gBGC, and variance-consistency checks for the assumption-qualified
`G=min(B_eff,max(1,4NeM))` genealogy calibration.

Revision 13 includes:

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
  (`stage1_required_compensation.tsv`), clade-proportion-reweighted lower
  comparator and high-census interval-coverage qualification
  (`stage1_clade_matched_null.tsv`, `stage1_interval_sensitivity.tsv`),
  all explicitly exploratory and not biological calibration;
- decomposed species-level genealogical-replication sensitivity holding
  technical variance fixed while inflating genomic variance, with general
  effective-units `G` scenarios (`stage1_genealogical_sensitivity.tsv`),
  explicitly a sensitivity bound, not an estimate of true genealogical
  replication;
- mutation-ancestry covariance and genealogical-shortening bounds
  (`stage1_compensation_bounds.tsv`, distinct comparator IDs) and
  data-evaluated tracked-input mechanism/upper-edge discrimination tests
  (`stage1_discrimination_criteria.tsv`), explicitly model-relative and not
  independent biological calibration;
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
  `stage1_required_compensation.tsv`, `stage1_genealogical_sensitivity.tsv`,
  `stage1_compensation_bounds.tsv`, `stage1_discrimination_criteria.tsv`;
- `stage1_clade_sensitivity.tsv`, `stage1_covariate_sensitivity.tsv`,
  `stage1_precision_scaling.tsv`;
- `stage1_phylogeny_input.tsv`, `stage1_phylogeny_sensitivity.tsv`,
  `stage1_phylogeny_high_pic.tsv`;
- `stage1_census_neutral_null.tsv`, `stage1_census_neutral_null_summary.tsv`;
- `stage1_protocol_provenance.json`, `stage1_validation.json`,
  `stage1_required_windows.tsv`.

`plateau_effective_sampling_checks.py` independently checks required mapped
manifest window files (529/527; required-only staging or upstream legacy
override passes) and performs raw-window recomputations through the selected
VGP_LEGACY_WINDOWS/VGP_CURRENT_WINDOWS override directories, concentration recomputation, core-masked primary reconstruction,
direction core sums, weighted-HAC recomputation at 5/10/20 Mb for all 22
supported high-census directions, largest-sequence Bartlett-kernel PSD
eigenvalues, B_eff bounds, high-census support/status, fixed and reclassified
mask jackknife sensitivity, pair-level component recomputation,
current-covariate OLS, open-ended measurement rows, empirical null
probabilities and trend-refit/bootstrap intervals, clade-matched/rew eighted,
source, interval-coverage and required-compensation sensitivities, operational
genealogical phi sensitivity, mutation-ancestry compensation bounds,
discrimination criteria, covariate residual diagnostics, PGLS/PIC
reversal-invariance and named-vector alignment, phylogenetic outputs, protocol
provenance and reporting claim boundaries.

No manuscript, supplement, release or deposit file is modified.

## Superseded neutral-model explorations (revisions 40--45; not current)

Revisions 40--43 explored free-Ne recombination/demography and clade-proxy
calibration grids, including the now-removed `stage1_neutral_growth_sensitivity.tsv`
(2,160 combinations) and bounded-G/noncentral-chi-square diagnostics. They are
retained only in superseded design/provenance history and are not current
outputs or claims. Revision 44 introduced the user-directed census-proxy null
(Ne=Nc) but mislabelled `theta/(1+theta)` as finite-allele; revision 45
corrected that to the symmetric four-nucleotide expression and deduplicated the
mutation species table. The current revision 47 report separates these
superseded analyses from current findings.

## Current revision 47: census-proxy neutral null

`stage1_census_neutral_null.tsv` (per species and mask) and
`stage1_census_neutral_null_summary.tsv` (eight group summaries) implement the
current null. It assumes Ne=Nc as the best available unbiased census proxy.
Mutation calibration has two documented sources in
`stage1_neutral_calibration.tsv`: bird and fish clade means/SDs are reconstructed
from the deduplicated 12-species table `stage1_neutral_mutation_species.tsv`
(7 birds, 5 fish; duplicate zebra-finch observations geometrically combined;
PLOS Biology DOI:10.1371/journal.pbio.3003799); mammals and reptiles use
separately published Bergeron et al. 2023 clade means (7.97e-9 and 1.17e-8;
DOI:10.1038/s41586-023-05752-y). Of the 507 calibrated predictions, 215 of 507
use those mammal/reptile rates; all high-census Nc>=1e9 and Nc>=1e10 results use only
bird/fish calibration (2 amphibian species are uncalibrated). The primary
prediction is the symmetric four-nucleotide equilibrium `theta/(1+4*theta/3)`
with `theta=4*Nc*mu`; `theta/(1+theta)` is retained only as a labelled
infinite-alleles diagnostic and the low-diversity approximation is flagged
invalid at high theta. Required mutation is `pi/(4*Nc*(1-4*pi/3))`; required
Ne/Nc and implied census overestimate are reported alongside census-interval
endpoint sensitivity. The old free-Ne grid is removed. This null rejects the
specified census-proxy published-rate equilibrium model unless mutation
declines by orders of magnitude approximately as 1/Nc or census overestimates
effective size in a matching census-dependent way; it does not assert Ne=Nc is
true, prove a universal ceiling, or identify a mechanism.
