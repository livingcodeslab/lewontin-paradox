# Biological plateau Stage 3

Matched-site empirical assay, assembly/direction/mask provenance crosswalk,
exact-branch and shared-coordinate comparisons, composition bounds, ordinary
mutation-only background requirements, and residual scaled-neutral suppression
analysis.

## Files

* `empirical_core_rebuild.py` (Stage 2) supplies the exact-assembly core
  denominators/crosswalk baseline. `matched_site_stats.c` computes
  identical-callable-coordinate GC and diversity counts from PAF CIGAR strings
  and bgzip/faidx-indexed assembly FASTAs, explicitly excluding CIGAR gaps,
  non-ACGT bases, and coordinates covered by more than one alignment span.
  Reverse-strand intervals are sorted before intersection; core-window contig
  names are canonicalised on both sides; it separately accumulates legacy/core
  window counts. `synthetic_test.py` includes an explicit reverse-strand
  descending-interval regression.
* `run_empirical.py` builds `stage3_crosswalk_directions.tsv`,
  `stage3_crosswalk_frozen_pair_directions.tsv`,
  `stage3_crosswalk_species.tsv`, `stage3_matched_directions.tsv`,
  `stage3_matched_species.tsv` and `stage3_matched_summary.json` for all 89
  species, 82 figure-data species and 187 legacy window files.  Manifest
  lookups key on `raw_direction`, recovering 185/187 current masks and 185/187
  exact PAFs; species primary estimates aggregate frozen-pair directions only
  (177 directions), with all-187 sensitivity columns retained separately.
* `exact_branch.py` runs the same matched-site assay on recovered exact 1:1
  PAFs/current masks (185 directions), extracts exact/SweepGA records sharing
  coordinates, strand and CIGAR (185 directions, 2,665,888 shared records),
  assays those shared coordinates, and writes `stage3_exact_matched_*`,
  `stage3_shared_record_summary.tsv`, `stage3_shared_matched_*`,
  `stage3_cross_branch_crosswalk.tsv` and `stage3_exact_summary.json`.
* `bounds.py` derives and tests whole-assembly-to-subset overlap bounds with
  six-decimal rounding treated as ±0.0000005 × assembly length and separate
  lower/upper rounded GC counts; classifies focal/missing comparisons and
  writes `stage3_overlap_bounds.tsv`, `stage3_overlap_bound_tests.tsv` and
  `stage3_bounds_summary.json`.
* `discrepancy.py` writes `stage3_discrepancy.tsv`,
  `stage3_discrepancy_summary.json`, `stage3_missing_scenarios.tsv` and the
  explicit `stage3_unavailable_comparisons.tsv` classification (191 rows:
  focal, partially recoverable shared-coordinate cross-branch, exact-core
  unavailable directions/species, exact source/mask unavailable directions and
  missing frozen-pair direction).
* `model_requirements.py` evaluates ordinary symmetric (`p_bg=0.5`) and best
  admissibly asymmetric mutation-only backgrounds over all 608 Stage 2 cases,
  using exact linear feasible-`f` intervals from conservative T/beta envelopes,
  common-upper-envelope minimum GC requirements, continuous bounded Brent
  `p_bg` search, pointwise vs joint conditions, empirical comparison, coupling
  sensitivity, empirical-census subrange thresholds and witness search.
* `scaled_neutral_stage3.py` adapts Stage 2's continuous LP to the matched-site
  empirical GC envelope and writes `stage3_scaled_neutral.tsv` and summary.
* `synthetic_test.py`, `validation.py` (162 checks) and `checks.py` provide
  independent/synthetic coordinate, reverse-strand, exact/shared-branch,
  bound and feasibility tests and programmatic assertions.
* `plot_stage3.R` produces the empirical and feasibility figures using the
  shared `analysis/theme_lewontin.R`.

## Reproduce

```bash
S3_WORKERS=64 bash analysis/biological_plateau_stage3/reproduce_all.sh
```
