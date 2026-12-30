# Biological plateau Stage 3

Matched-site empirical assay, provenance crosswalk, original and weighted
benchmark reconciliation, exact/shared/coordinate-only branch comparisons,
composition bounds, ordinary mutation-only background requirements, and
residual scaled-neutral suppression.

## Files

* `empirical_core_rebuild.py` (Stage 2) supplies the exact-assembly core
  denominators/crosswalk baseline. `matched_site_stats.c` computes matched
  GC/diversity counts from PAF CIGAR strings and bgzip/faidx FASTAs, excluding
  CIGAR gaps, non-ACGT bases and coordinates covered by >1 alignment span.
  Reverse-strand intervals are sorted before intersection, core contigs
  canonicalised on both sides, optional repeat-mask PAFs evaluate uniqueness
  against complete alignments, and CIGAR token counters record source
  `mask_x_run=20` masked columns/runs plus equality/X totals.
* `run_empirical.py` builds the 89-species/82-figure-data/187-direction
  crosswalk, matched-direction and species tables for all 187 legacy directions
  and 177 frozen-pair primary directions. Manifest lookup uses `raw_direction`
  (185/187 current masks and exact PAFs); current masks are tracked at relative
  paths under `analysis/biological_plateau_stage3/current_masks/` (185 files).
  All direction `assembly_pair_id` values are canonicalised to
  `variant_classes/full.tsv` unordered pair identities. Species tables retain
  the original Stage 2/figure-data benchmark (unweighted directional legacy
  pi_core mean) plus all-187 and frozen-pair base-weighted replacement columns.
* `exact_branch.py` runs the exact 1:1 assay on 185 recovered directions with
  current masks, extracts identical coordinate/strand/CIGAR records (185
  directions, 2,665,888 records), builds the intersection of current exact and
  legacy SweepGA core masks, and assays shared records with full-SweepGA repeat
  uniqueness. Writes `stage3_exact_matched_*`, `stage3_shared_record_summary.tsv`,
  `stage3_shared_matched_*`, `stage3_cross_branch_crosswalk.tsv` and
  `stage3_exact_summary.json`.
* `coordinate_overlap.py` recovers base-pair columns aligned at identical query
  and target coordinates by non-identical exact/SweepGA records, unique in both
  full alignments and annotated by the both-mask core intersection. Writes
  `stage3_coordinate_overlap.tsv`, `stage3_coordinate_overlap_species.tsv` and
  `stage3_coordinate_overlap_summary.json`; residual exact-core columns are
  quantified and partitioned with `residual_overlap.py`, and per-species
  classifications distinguish 35 shared+coordinate-overlap species from 54
  shared-identical-only species.
* `residual_overlap.py` partitions exact-branch core bases into recovered both-mask subsets, residual exact-core bases with coordinate matches outside the joint core mask (measured under exact mask), and remaining unmatched residual bases; writes `stage3_residual_overlap.tsv`, `stage3_residual_species.tsv` and `stage3_residual_summary.json`, including per-direction overlap-based composition bounds for unmatched residual subsets.
* `exact_mask_reconcile.py` reproduces source `mask_x_run=20` and `target_cols`
  counts for all 185 exact directions in
  `stage3_exact_mask_reconciliation.tsv` and summary.
* `bounds.py` derives/tests whole-assembly overlap bounds with ±0.0000005 ×
  assembly-length rounding and separate lower/upper rounded counts, builds 36
  site-set envelopes (legacy/exact/shared/coordinate-only species and direction
  all/core query/target/combined values), reports representative and
  all-recovered union envelopes, incorporates residual cross-branch
  measurements/bounds, and treats singleton bounds `[0,0]`/`[1,1]` as fully
  identified/informative (only full `[0,1]` is nonidentifiable).
* `discrepancy.py` writes `stage3_discrepancy.tsv`,
  `stage3_discrepancy_summary.json`, `stage3_benchmark_reconciliation.tsv`,
  `stage3_missing_scenarios.tsv` and explicit
  `stage3_unavailable_comparisons.tsv` (191 rows), with matching all-187 and
  frozen-pair denominators and original-versus-replacement benchmark counts.
* `model_requirements.py` evaluates ordinary symmetric/asymmetric backgrounds
  over 608 cases with exact common-upper-envelope constraints, continuous
  bounded Brent `p_bg` search, corrected pointwise relaxation (no forced
  constant aggregate GC across census points), the exact empirical census
  endpoint 1,618,744,682 included in the 4,002-point grid, and explicit
  certified/not-certified status. `stage3_background_grid.tsv` distinguishes
  `gc_min_over_census`, `gc_required_upper_envelope` (matches case-table
  asymmetric/symmetric thresholds exactly at `p_bg=0`/`0.5`) and
  `gc_max_over_census`.
* `scaled_neutral_stage3.py` applies the Stage 2 continuous LP to the
  all-recovered union envelope, the representative site-set envelope
  (506 positive, 158 at `s=0.01`, median suppression 129.61x) and whole-genome
  sensitivity. All results fix background composition at `p_bg=0`; `p_bg_fixed`
  and `background_scope_note` explicitly restrict "infeasible" to no positive
  `s` at that tested background, not general `p_bg>0` infeasibility.
* `synthetic_test.py`, `validation.py` (318 checks) and `checks.py` provide
  independent coordinate/reverse-strand/repeat-mask, exact/shared/coordinate,
  source-mask, residual/ledger, bound, benchmark, Canis/Aegotheles regression,
  endpoint, grid-export and feasibility assertions.
* `plot_stage3.R` produces the empirical and feasibility figures through
  `analysis/theme_lewontin.R`.

## Reproduce

```bash
S3_WORKERS=64 bash analysis/biological_plateau_stage3/reproduce_all.sh
```
