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
* `validation.py` — 78 independent numerical/analytic checks and mixture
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
  one-sided statuses.  All 169 full-root high-census limits lie at the target
  within recorded root uncertainty and are never counted as above or below
  the cap.
* Coherent denominator-aware coupling sensitivity gives 343 supported cases
  at scales 0--2x, 341 at 10x, 338 at 100x and 111 at 1000x; critical
  support-loss scales range 4.73--1565.19 (median 784.17).  The permitted
  1000x perturbation gives `beta_hi = 0.14235` at the low endpoint for
  baseline permanent g=0.05, which is therefore unresolved, not supported.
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
  those admit a positive interior ceiling.  With an arbitrary constant
  suppressed background, 601/608 cases admit some joint feasible fraction
  (max compatible background diversity 0.000160--0.028919; zero background
  slope is feasible for all 601).  With a neutral background scaled by `s`
  and retaining its original elasticity, 506/608 admit some `s>0` up to
  `4.15e-5--0.01969` (154 cases reach the `s=0.01` example; none reaches
  `s=1`).  Thus a further background-diversity-suppressing mechanism is
  required, but a slope change is not required in general; this is a
  conditional necessity statement, not an empirical identification.
* Empirical denominator audit: the 89-species genome-wide GC values came from
  one haplotype assembly FASTA per species (total FASTA character
  denominator, including ambiguous bases; 52 a-query, 37 alt-query) and range
  0.38631--0.457133 (rounded 0.386--0.457).  Diversity denominators are
  aligned one-to-one core columns (`target_cols`) from paired assemblies;
  aligned-core/genome fractions span 0.4812--0.99993 (median 0.7157).  The
  frozen 89-species sample spans 7.209 orders of census size (100--1.62e9),
  not eleven; 89/89 appear in the full 514 survey, 82/89 in the primary 463
  table and 51/89 in the screened 192.  Published PGLS slopes are reproduced
  (pooled 0.000794, p=0.0750; mammals 0.000915, p=0.0327; birds slope
  0.000330, p=0.802).  Genome-wide GC and aligned-core diversity denominators
  are not comparable, so the matched-denominator mixture does not use the
  empirical 89-species GC range.

## Reproduce

```bash
cd /moosefs/erikg/lewontin-paradox
S2_WORKERS=96 analysis/biological_plateau_stage2/reproduce_all.sh
```

The full run is deterministic and takes several minutes on 96 workers.
PDFs are Cairo-generated and not bitwise reproducible; PNGs, TSVs/JSONs and
scripts are hash-tracked in clean-checkout evidence.
