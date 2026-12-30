# Stage 2 — finite-population robustness map and focal-mixture feasibility

This directory contains the deterministic Stage 2 calculation for the
biologically resolved plateau direction (`DIRECTION.md`).  No random
simulations are used.

## Files

* `model.py` — generalized minimal four-base model with explicit `(mu, U,
  delta)`, generalized p-marginal quadrature, exact permanent 1D within-S
  solution, vectorized fixed-p telegraph finite-volume solver, converged
  Jacobi-spectral switching reference, large-census limits and limiting-cap
  roots, exact asymmetric mutation-only background moments, and coherent
  conditional-slice coupling-envelope propagation.
* `run.py` — scans the 90-combination Stage 1 `(delta, mu, U)` grid across
  permanent g=0.014/0.05/0.178 and half/full switching at g=0.05/0.178 where
  row-specific roots exist; propagates truncation, quadrature, root,
  interpolation and coherent coupling error bounds; computes two-sided and
  retained old one-sided classifications, correction-sign diagnostics and
  coupling-scale sensitivity; reproduces the eight audited reference
  classifications.
* `empirical_audit.py` and `empirical_pgls.R` — audits the actual 89-species
  empirical genome-wide GC comparison against aligned-core diversity
  denominators, reproduces its phylogenetic slopes from frozen source tables,
  and records provenance.
* `mixture.py` — matched-denominator fixed-site copying/noncopying mixture
  equations using finite-population `p_mean`, ordinary-background lower
  bounds, full composition-permitted fraction-interval constant-background
  and scaled-neutral-background feasibility, high-census asymptotic
  separation and high-census comparison table.
* `validation.py` — 111 independent numerical/analytic checks and mixture
  algebra checks; writes `stage2_validation.tsv` and `stage2_validation.json`.
* `checks.py` — executable assertions for principal quantitative claims;
  writes `stage2_checks.json`.
* `plot_stage2.R` — two vector PDF/PNG figures (grid classification/coupling
  and mixture background constraints).
* `reproduce_all.sh` — deterministic end-to-end reproduction from the
  repository root.
* `stage2_empirical_gc_89.tsv`, `stage2_empirical_gc_all162_frozen.tsv`,
  `stage2_empirical_denominator_per_species.tsv`,
  `stage2_empirical_denominator_audit.tsv`,
  `stage2_empirical_denominator_summary.json`,
  `stage2_empirical_gc_provenance.json`, `stage2_empirical_pgls.tsv`,
  `empirical_gc_reference.sh` — empirical denominator audit evidence.
* `stage2_missing_scenarios.tsv` — explicit 22 missing switching
  scenario-combinations (11 missing roots x half/full).
* `lean_build_evidence.json` — cached Lean build and fresh non-cached attempt.

## Key results

* 608 defined grid cases: 343 supported, 168 excluded, 97 unresolved under
  `T <= 0.01643` and `|beta| <= 0.1` with finite-population coherent
  uncertainty.  Eleven roots are missing (10 at g=.05, 1 at g=.178),
  recorded separately; no switching case is silently dropped.  The eight
  Stage 1 reference classifications are reproduced exactly, including old
  one-sided statuses.  Corrected correction-sign diagnostics give 11,398
  below-controlled, 0 above-controlled and 15,962 unresolved rows (410 cases
  with a below-controlled point).  All 169 full-root high-census limits lie
  at the target within recorded root uncertainty and are never counted as
  above or below the cap.  Baseline T matches Stage 7 to 2.815e-7 max; the
  only differences are high-census switching rows whose Stage 7 solver used
  the biased power-law extrapolation now replaced by Nseg=16384.
* Coherent denominator-aware coupling sensitivity gives 343 supported cases at
  scales 0--2x, 341 at 10x, 338 at 100x and 111 at 1000x; at 100x the full
  split is 338 supported / 161 excluded / 109 unresolved.  Critical scales
  range 4.717--1565.191 (median 784.134); the permitted
  1000x perturbation gives `beta_hi = 0.14235` at the low endpoint for
  baseline permanent g=0.05, which is therefore unresolved, not supported.
  High-census switching uses the 16,384-segment FV solver with a
  conservative truncation floor of `1e-6` (plus the existing `2e-7`
  interpolation floor), correcting the earlier under-estimated convergence
  error in 580 high-census switching rows.
* Every ordinary neutral mutation-only background fails the plateau for all
  608 cases: the universal diversity lower bound
  `(1-f_comp_max) * bg_min` is 0.0401--0.1042 > 0.01643 everywhere (with
  `bg_min` attained at `p_bg=0`).  Finite `p_mean` composition permits
  `f=0.3862--0.3888` to `0.4572--0.4602` at `p_bg=0`; the ordinary-background
  diversity requirement is `f>=0.9702--1.2510`, leaving a negative gap in all
  cases (max gap -0.5130).
* Background feasibility is not decided at `f_max`: 243/608 cases have a
  larger constant-background ceiling over the permitted fraction interval
  than at `f_max`, and 16 cases have a negative endpoint ceiling while 9 of
  those admit a positive `f_min` ceiling.  A constant background diversity
  necessarily has zero elasticity (`beta_bg=0`); enforcing that zero-slope
  requirement gives a case-specific minimum background diversity (maximum at
  `f_max`: 0.0146706942722 paired / 0.0146761194916 conservative for
  combination 77; 50 feasible cases have maxima below that value; the earlier
  free-slope calculation understated this in 95 cases including 92 zeros).  With this
  constraint, 601/608 cases admit some joint constant-background fraction
  (max compatible constant background diversity 0.000160--0.028919; seven
  permanent g=.014 cases admit none).  With a neutral background scaled by
  `s` and retaining its original elasticity, continuous LP over the full
  fraction interval (conservative independent-corner envelope) gives
  **506/608** cases with some `s>0` up to `3.17e-5--0.0196945` (154 cases
  reach `s=0.01`; none reaches `s=1`; 102 have no positive feasible `s`).
  Endpoint fractions reconstructed from `t=1/(1-f)` are clamped to the closed
  composition interval and composition is checked with a `1e-12` tolerance;
  this corrects the earlier 380/122 false negatives from endpoint roundoff.
  The lower-slope bound uses `T_lo` for negative numerators, and an
  independent all-608-row dense LP/direct audit gives zero status
  disagreements (`stage2_scaled_neutral_audit.tsv`).  Thus a further
  background-diversity-suppressing mechanism is required, but a slope change
  is not required in general; this is a conditional necessity statement, not
  an empirical identification.  The zero-copying flag records only where the
  constant-background maximum is attained, not where feasibility is possible:
  all 608 cases admit a nondegenerate example with fixed `f=0.10`,
  `p_bg=0.35`, constant background diversity `0.005` (GC
  0.414292--0.414956, maximum diversity 0.009701, `|beta|<=0.0523`).
* Empirical denominator audit: the 89-species genome-wide GC values came from
  one haplotype assembly FASTA per species (all FASTA characters in the
  denominator, including ambiguous bases; 52 a-query, 37 alt-query) and range
  0.38631--0.457133 (rounded 0.386--0.457).  The plateau benchmark diversity
  denominator is the **core-masked aligned denominator** reconstructed from
  the 187 window files with the `two_compartment.R` core classification and
  verified exactly against `two_compartment_1mb.tsv` (max relative `pi_core`
  difference 4.77e-12 for all 89 species; the raw `variant_classes` target
  columns are 758,306,759 and 760,902,506 for Aegotheles albertisi instead of
  the true core denominators 991,624,786 and 991,990,865).  Per-direction
  core-aligned denominators span 86,002,732--5,906,298,072 bases;
  core/genome FASTA fractions span 0.1728--0.9634 (species median min
  0.7971, median max 0.8169; 88 species below 0.95).  Explicit assembly-
  identity matching resolves the wolf key collision: the frozen GC row is
  *Canis lupus baileyi* (`GCA_048164845.1`) with core denominators
  2,057,082,135 and 2,063,916,362 bases; previously used values
  1,079,195,458/1,340,249,395 belonged to a different wolf assembly pair.  The frozen sample spans
  7.209 orders of census size (100--1.62e9), not eleven; 89/89 are in the
  full survey, 82/89 in primary 463/figure data, 51/89 screened; all 82
  figure-data species have benchmark `pi_core` outside the exact-GC-pair
  directional `pi_snv` range.  With explicit assembly-species identity PGLS
  slopes are pooled 0.000793 (p=0.0758), mammals 0.000913 (p=0.0332), birds
  0.000330 (p=0.8017).
  The frozen GC table/provenance now label the raw `target_cols` ratios as
  `raw_target_cols_over_genome_*` rather than `aligned_core_*`; only the
  reconstructed core-masked denominators are called core.  Genome-wide GC and
  core-masked diversity denominators are not comparable, so the
  matched-denominator mixture does not use the empirical GC range.

## Reproduce

```bash
cd /moosefs/erikg/lewontin-paradox
S2_WORKERS=96 analysis/biological_plateau_stage2/reproduce_all.sh
```

The full run is deterministic and takes several minutes on 96 workers.
PDFs are Cairo-generated and not bitwise reproducible; PNGs, TSVs/JSONs and
scripts are hash-tracked in clean-checkout evidence.

## Successor objective

Stage 2 is deliberately closed as a model-relative result: the conditional
need for a background-suppressing mechanism is established without requiring
an empirically calibrated explanation of that mechanism.  Empirical
calibration of background suppression is a successor research objective,
alongside joint four-base tract-copying models.
