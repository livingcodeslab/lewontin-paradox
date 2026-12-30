# Biological plateau Stage 3

Matched-site empirical assay, assembly/direction/mask provenance crosswalk,
exact-branch/source-mask/shared-coordinate comparisons, composition bounds,
ordinary mutation-only background requirements, and residual scaled-neutral
suppression analysis.

## Files

* `empirical_core_rebuild.py` (Stage 2) supplies the exact-assembly core
  denominators/crosswalk baseline. `matched_site_stats.c` computes
  identical-callable-coordinate GC and diversity counts from PAF CIGAR strings
  and bgzip/faidx-indexed assembly FASTAs, excluding CIGAR gaps, non-ACGT bases,
  and coordinates covered by more than one alignment span.  Reverse-strand
  intervals are sorted before intersection; core-window contig names are
  canonicalised on both sides.  Optional repeat-mask PAF arguments evaluate
  uniqueness against complete alignment PAFs, and CIGAR token counters record
  `mask_x_run=20` masked columns/runs plus equality/X column totals for source
  exact-pair reconciliation.  `synthetic_test.py` includes reverse-strand
  descending-interval and full-PAF repeat-mask regressions.
* `run_empirical.py` builds `stage3_crosswalk_directions.tsv`,
  `stage3_crosswalk_frozen_pair_directions.tsv`,
  `stage3_crosswalk_species.tsv`, `stage3_matched_directions.tsv`,
  `stage3_matched_species.tsv` and `stage3_matched_summary.json` for all 89
  species, 82 figure-data species and 187 legacy window files.  Manifest
  lookups key on `raw_direction`, recovering 185/187 current masks (tracked
  locally under `analysis/biological_plateau_stage3/current_masks/` at relative
  paths) and 185/187 exact PAFs.  Species primary estimates aggregate
  frozen-pair directions only (177 directions), with all-187 sensitivity
  columns retained; legacy benchmarks use the matching frozen-pair legacy
  denominator, with an all-187 benchmark column retained.
* `exact_branch.py` runs the matched-site assay on recovered exact 1:1
  PAFs/current masks (185 directions), extracts exact/SweepGA records sharing
  coordinates, strand and CIGAR (185 directions, 2,665,888 shared records),
  and assays the shared coordinates with uniqueness evaluated against the
  complete SweepGA PAF.  Writes `stage3_exact_matched_*`,
  `stage3_shared_record_summary.tsv`, `stage3_shared_matched_*`,
  `stage3_cross_branch_crosswalk.tsv` and `stage3_exact_summary.json`.
* `exact_mask_reconcile.py` reproduces source per-direction exact-pair
  `mask_x_run=20` counts and `target_cols` denominators for all 185 exact
  directions, classifying every direction in
  `stage3_exact_mask_reconciliation.tsv` and `stage3_exact_mask_summary.json`.
* `bounds.py` derives and tests whole-assembly-to-subset overlap bounds with
  six-decimal rounding treated as ±0.0000005 × assembly length and separate
  lower/upper rounded GC counts, constructs the site-set empirical union
  including exact and shared branch measurements, classifies focal/missing
  comparisons and writes `stage3_overlap_bounds.tsv`,
  `stage3_overlap_bound_tests.tsv` and `stage3_bounds_summary.json`.
* `discrepancy.py` writes `stage3_discrepancy.tsv`,
  `stage3_discrepancy_summary.json`, `stage3_missing_scenarios.tsv` and the
  explicit `stage3_unavailable_comparisons.tsv` classification (191 rows).
  All-187 and frozen-pair ratios use matching denominators.
* `model_requirements.py` evaluates ordinary symmetric (`p_bg=0.5`) and best
  admissibly asymmetric mutation-only backgrounds over all 608 Stage 2 cases,
  using exact linear feasible-`f` intervals from conservative T/beta envelopes,
  common-upper-envelope minimum GC requirements, continuous bounded Brent
  `p_bg` search, corrected pointwise relaxation (no forced constant aggregate
  GC across census points), empirical comparison, coupling sensitivity,
  empirical-census subrange thresholds and witness search.
* `scaled_neutral_stage3.py` adapts Stage 2's continuous LP to the site-set
  empirical GC union envelope and writes `stage3_scaled_neutral.tsv` and
  summary.
* `synthetic_test.py`, `validation.py` (225 checks) and `checks.py` provide
  independent/synthetic coordinate, reverse-strand, repeat-mask,
  exact/shared-branch, source-mask, bound and feasibility tests and
  programmatic assertions.
* `plot_stage3.R` produces the empirical and feasibility figures using the
  shared `analysis/theme_lewontin.R`.

## Reproduce

```bash
S3_WORKERS=64 bash analysis/biological_plateau_stage3/reproduce_all.sh
```
