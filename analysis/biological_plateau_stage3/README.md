# Biological plateau Stage 3

Matched-site empirical assay, assembly/direction/mask provenance crosswalk,
composition bounds, ordinary mutation-only background requirements, and
residual scaled-neutral suppression analysis.

## Files

* `empirical_core_rebuild.py` (Stage 2) is reused to build the exact-assembly
  core denominators/crosswalk baseline. `matched_site_stats.c` computes
  identical-callable-coordinate GC and diversity counts from PAF CIGAR strings
  and bgzip/faidx-indexed assembly FASTAs, explicitly excluding CIGAR gaps,
  non-ACGT bases, and coordinates covered by more than one alignment span;
  it separately accumulates legacy two-compartment core-window counts.
* `run_empirical.py` builds `stage3_crosswalk_directions.tsv`,
  `stage3_crosswalk_frozen_pair_directions.tsv`,
  `stage3_crosswalk_species.tsv`, `stage3_matched_directions.tsv`,
  `stage3_matched_species.tsv` and `stage3_matched_summary.json` for all 89
  species, 82 figure-data species and 187 legacy window files.
* `bounds.py` derives and tests whole-assembly-to-subset overlap bounds,
  classifies unavailable/focal/cross-branch comparisons explicitly, and writes
  `stage3_overlap_bounds.tsv`, `stage3_overlap_bound_tests.tsv`,
  `stage3_unavailable_comparisons.tsv` and `stage3_bounds_summary.json`.
* `discrepancy.py` writes `stage3_discrepancy.tsv`,
  `stage3_discrepancy_summary.json` and `stage3_missing_scenarios.tsv`.
* `model_requirements.py` evaluates ordinary symmetric (`p_bg=0.5`) and best
  admissible asymmetric mutation-only backgrounds over all 608 Stage 2 cases,
  with exact linear feasible-f intervals from conservative T/beta envelopes,
  pointwise vs common-parameter joint GC requirements, empirical comparison,
  coupling-scale sensitivity, empirical-census subrange thresholds, and common
  parameter witness search.
* `scaled_neutral_stage3.py` adapts Stage 2's continuous LP to the matched-site
  empirical GC envelope and writes `stage3_scaled_neutral.tsv` and summary.
* `synthetic_test.py`, `validation.py` (80 checks) and `checks.py` provide
  independent/synthetic coordinate and bound tests and programmatic assertions.
* `plot_stage3.R` produces the empirical and feasibility figures using the
  shared `analysis/theme_lewontin.R`.

## Reproduce

```bash
S3_WORKERS=64 bash analysis/biological_plateau_stage3/reproduce_all.sh
```
