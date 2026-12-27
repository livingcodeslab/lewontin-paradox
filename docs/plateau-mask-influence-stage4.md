# Stage 4: mask influence and deletion stability

Base: audited Stage 3 (`56a24ed`; protocol `28c14b6` plus
`stage3_protocol_amendment.json`; report `docs/plateau-joint-calibration-stage3.md`),
extending Stage 2 (`52d2cc3` / `f46af5e`) and Stage 1 (`45a7049`). Frozen
Stage 4 protocol: `f97aefd`
(`analysis/plateau_mask_influence_stage4/stage4_design.json`). Post-audit
corrections are recorded transparently in
`stage4_protocol_amendment.json`; the frozen design file is retained unchanged.
Corrected analyses below are explicitly post-inspection reanalyses, not new
prospective confirmation. Both masks (`legacy_primary`, `current_paf_matched`),
both previously inspected cohorts (`Nc>=1e9`: 9 taxa, 2 birds and 7 fish;
nested `Nc>=1e10`: 5 fish), and the 63 paired lower-census Birds/Fish
reference species remain exploratory samples.

Stage 4 retains the Stage 3 transform, five core statistics, calibrated
omnibus (`p_omni>0.05` compatible), 19-value beta grid, paired-mask innovations
(`rho_mask=0.983785`), baseline bird/fish mutation calibration and shared-
location Gaussian nuisance refit. The sigma grid extends Stage 3's 24 values
by adding the legacy-only and current-only reference-scatter calibrations (26
values total). All new grids use matched master innovations and
`B_cal=B_test=2000`; consequential boundary cells use independent fresh
innovations with `B_cal=B_test=4000`; held-out size validation uses
`B_val=2000` and the frozen inclusive tolerance `|rate-0.05|<=0.02`.

Region emptiness/non-emptiness is calibrated omnibus compatibility under a
specified model and grid. It is **not** composite-model adequacy or rejection;
no composite-model test was performed for deletion or substitution designs.

## Baseline reproduction and matched baseline

The Stage 4 implementation reproduces the audited 1,824-cell Stage 3 primary
grid within numerical precision: maximum absolute `p_omni` difference
`1.11e-16`, maximum observed core-statistic difference `2.22e-16`, zero
calibrated/original flag mismatches, and exact agreement of all four
fixed-reference regions and four free-scatter summaries
(`stage4_baseline_reproduction.tsv`). All baseline reproduction gates passed
before new primary outputs were written.

For deletion and mask-attribution comparisons Stage 4 uses a separate matched
baseline computed on the 26-value Stage 4 grid with fixed master innovations
and `B_cal=B_test=2000` (`stage4_baseline_matched_grid.tsv`). At pooled
`sigma_ref=0.285397`:
- legacy `Nc>=1e9`: 3 compatible betas (`0.025|0.05|0.075`), 59 free-scatter pairs;
- current `Nc>=1e9`: 0 fixed-reference betas, 41 free-scatter pairs;
- legacy `Nc>=1e10`: 9 compatible betas (`-0.1|0|0.01|0.025|0.05|0.075|0.1|0.15|0.2`), 155 free-scatter pairs;
- current `Nc>=1e10`: 2 compatible betas (`-0.1|0.01`), 98 free-scatter pairs.

The matched baseline is distinct from the audited Stage 3 baseline because its
innovations, budgets and 26-value sigma grid differ; primary stability and
reconciliation use the matched baseline, while audited-baseline comparisons are
reported alongside.

## Mask-specific input inventory and reference calibrations

`stage4_mask_input_inventory.tsv` inventories 33 fields. Explicit primary model
inputs differ by mask:
- `H` (observed high-census diversity; legacy `pi_total` vs current `pi_core`)
  differs for all 9 full, 5 nested and 63 lower-reference species (maximum
  full-cohort absolute difference `1.014e-03`);
- `lower_h` (lower-reference H entering `upper_edge_T`) differs for all 63
  lower-reference species;
- `obs_var` (Stage 1 observation-variance proxy, active only in separate
  sensitivity) differs for all 9/5/63 species.

`nc`, `X`, `X_minus_X0`, `clade`, `log10_mu_clade`, `X0`, `rho_mask` and the
frozen reference-scatter values are identical across masks. Upstream mask
covariates (`n_win`, `aligned`, `f_core/fringe/junk`, `pi_core/fringe/junk`,
`ts_core/fringe/junk`, `ratio_core/fringe`, etc.) differ where present in both
sources but are **inventory only**: they are not explicit Stage 3 model inputs
and were not substituted. H encodes the entire legacy/current window-mask
definition, so H substitutions are functional input-component comparisons, not
biological counterfactuals or a causal decomposition of window construction.

Both masks are compared under pooled, legacy-only and current-only
reference-scatter calibrations (`stage4_mask_reference_calibrations.tsv`) and
all 17 common absolute sigma values (`stage4_mask_common_absolute.tsv`). With
matched standardized innovations across sigma, fixed-reference compatible
counts are:
- legacy full: pooled 3, legacy-only 0, current-only 3;
- current full: 0 under all three calibrations;
- legacy nested: pooled 9, legacy-only 10 (adding `0.25`), current-only 9;
- current nested: pooled 2 (`-0.1|0.01`), legacy-only 1 (`-0.1`), current-only 2.

Reference-scatter calibration can move legacy fixed-reference regions across
the compatibility threshold near `0.05` even with matched standardized
innovations, while current full remains empty under all three; these counts are
realization-sensitive and the earlier `5->0` claim was seed-confounded and is
withdrawn. Under common absolute scatter values both masks have compatible
fixed-reference cells over low-to-moderate ranges (legacy full and current full
0.10--0.275; legacy nested 0.05--0.35; current nested 0.05--0.275).

Mask-reference confirmation is now **two-sided and draw-aware**. Of 104
mask-reference rows, fixed statuses are `confirmed_no_conflict` (39, qualified),
`boundary_conflict` (26, not qualified) and `unconfirmed_no_draws` (39, not
qualified); all 104 rows have free-scatter status `boundary_conflict`. No row
is marked qualified when it contains a conflict or lacks confirmation draws.
Both conflict directions are recorded (`compat_to_incompat` and
`incompat_to_compat`), together with confirmation-adjusted compatible beta sets
and counts. Examples include current full at sigma=0.275, whose sole compatible
beta `0.075` changes from primary `p=0.050475` to incompatible `p=0.022494` on
confirmation; the empty legacy-full region at legacy-only scatter gaining beta
`0.05` (`p=0.049475`→`0.051987`); and the empty current-nested region at
sigma=0.30 gaining beta `0.1` (`p=0.037481`→`0.050237`). No beta=1 cell is
compatible in any baseline mask, deletion or substitution design.

## Complete deletion rescans and comparison-level stability

All 28 mask-cohort-specific deletions were rescanned over the complete
19 beta × 26 sigma grid (13,832 rows; `stage4_deletion_grid.tsv`), with shared
location refitted and a new calibration record built for every changed design
(`B_cal=B_test=2000`, fixed master paired innovations). The 28 designs cover
2 masks × (9 full-cohort deletions retaining 8 species + 5 nested-cohort
deletions retaining 4 species). Region summaries are in
`stage4_deletion_regions.tsv`; comparison-level classifications are in
`stage4_deletion_stability.tsv`.

Across the 28 deletion designs versus matched baseline:
- fixed pooled beta=0 compatible in 18/28 deletions versus 5/28 matched
  baselines; fixed pooled small-positive-growth compatible in 23/28 versus
  19/28; fixed pooled beta=1 compatible in 0/28 in both;
- free-scatter region nonempty, beta=0 compatible and small-positive compatible
  in 28/28 deletions and 28/28 matched baselines; free-scatter beta=1
  compatible in 0/28 in both;
- all 28 designs show descriptive projection shifts; deletion-only
  non-reference confirmation conflicts range 2--22 per design, baseline-only
  conflicts range 3--9, and combined free-scatter conflicts range 5--29, so all
  free-scatter projection endpoints are explicitly boundary-qualified.

Confirmation conflicts are propagated at comparison level: a design is
`simulation_limited_or_unresolved` if either the deletion design or its matched
baseline comparator has any confirmation conflict, including all supplemental
free-scatter boundary cells. With this propagation:
- **robust_change: 0/28**;
- **simulation_limited_or_unresolved: 28/28**;
- **no_key_change: 0/28** as a standalone class (20/28 designs have a primary
  key-indicator change, but all are confirmation-limited; 8/28 have no primary
  key change yet still have comparison-level conflicts).

Thus no deletion yields a robust key-indicator change after baseline, deletion
and supplemental free-scatter boundary conflicts are propagated. Decision-
specific outcomes are distinguished from this conservative overall class:
- all 13 prior candidate flips independently persist on confirmation (13/13);
- among those 13 designs, only current full *Hirundo rustica* changes pooled
  fixed-region emptiness against the matched baseline;
- across all 28 deletions, primary pooled fixed-region emptiness changes in 8
  designs (two legacy-full losses, *Electrona antarctica* and *Scomber
  scombrus*, plus six current-full gains); applying two-sided confirmation
  adjustment to both deletion and matched baseline leaves three confirmed
  emptiness contrasts (the two legacy-full losses plus the *Hirundo* gain);
- five of the six current-full region gains lose every compatible cell on
  confirmation (*Gymnoscopelus braueri*, *Protomyctophum bolini*, *Sardina
  pilchardus*, *Scomber scombrus*, *Sprattus sprattus*); only *Hirundo
  rustica* retains a confirmed nonempty set (`0|0.01|0.05`);
- among the 20 primary key-indicator changes, examples include legacy full
  *Electrona antarctica* and *Scomber scombrus* (fixed pooled region loses
  compatibility), current full *Hirundo rustica* (fixed pooled region gains
  `0|0.01|0.025|0.05|0.075`), and current nested *Sardina pilchardus* (fixed
  pooled region changes from two betas to 12 betas; free-scatter compatible
  count 98→205).

Every design has a baseline-confirmation conflict and a deletion-confirmation
conflict under the expanded confirmation set. Region emptiness is not
composite-model rejection; no composite-model adequacy p-value is computed for
deletions.

## Reconciliation of all 56 previous fixed-candidate checks

`stage4_deletion_reconciliation.tsv` contains all 56 previous Stage 3
fixed-candidate rows (28 deletion designs × beta 0 or 1 at pooled `sigma_ref`)
and reports candidate compatibility, actual fixed region and free-scatter
projection changes, region emptiness changes, beta=0/small-positive/beta=1
support changes, confirmation conflicts, confirmation-adjusted fixed regions
and candidate confirmation persistence. Candidate and region changes are
separated:
- **persisted_candidate_flip_with_region_change: 13** — all 13 prior flips
  persist against the matched baseline and are accompanied by actual region or
  projection changes; all have comparison-level confirmation conflicts;
- **no_candidate_flip_fixed_key_changed: 27** — no candidate-level flip at the
  old tested beta, but at least one primary fixed/free key indicator changed;
  for example current full *Protomyctophum bolini* gains fixed pooled
  `0.075|0.1` (free-scatter count 41→54) despite no candidate flip;
- **no_candidate_flip_projection_changed: 16** — no candidate flip and no
  primary key change, but descriptive beta/sigma projection or count changes;
- no rows lack region/projection change; all 56 are explicitly reconciled.

Confirmation-adjusted fixed-pooled sets and emptiness contrasts are recorded
for every row, along with deletion and matched-baseline confirmation
compatibility at the old candidate beta and
`candidate_flip_persists_on_confirmation`. All 13 prior flips have
`candidate_flip_persists_on_confirmation=true`; only one of the 13 changes
confirmed pooled fixed-region emptiness (*Hirundo rustica*).

## Paired order-aware mask substitutions and observation variance

`stage4_mask_substitution_grid.tsv` evaluates the four input states
`(H_source, lower_h_source)` with `L=legacy_primary`, `C=current_paf_matched`
(`LL`, `CL`, `LC`, `CC`), both cohorts and the full 19×26 map using a shared
canonical first paired innovation stream (`B_cal=B_test=2000`, location refit
per state and simulation). Raw summaries (`stage4_mask_substitution_summary.tsv`):
- full cohort: fixed pooled compatible count 0 in all four states; free-scatter
  counts `LL=48`, `LC=48`, `CL=32`, `CC=30`;
- nested cohort: fixed pooled compatible count is 9 for `LL`, 0 for `CL`, 9
  for `LC`, 0 for `CC`; free-scatter counts are `LL=136`, `CL=80`, `LC=140`,
  `CC=85`.

Fixed-reference attribution is classified separately from free-scatter
projections (`stage4_mask_attribution.tsv`; fixed classification uses only the
four fixed key indicators at that reference sigma, never free-scatter
projections). Nested legacy-only and current-only fixed-reference rows are
**H_localized** with no fixed-reference confirmation conflict: `LL` and `LC`
support the same nine betas while `CL` and `CC` support none. The nested pooled
fixed row and all three full-cohort fixed rows are
`simulation_limited_or_unresolved` because of fixed-reference conflicts. All
free-scatter attribution rows (both cohorts) are
`simulation_limited_or_unresolved` because all substitution cohorts have
free-scatter boundary conflicts; free-scatter order-dependence is reported
separately and is true whenever intermediate states `CL` and `LC` differ.
`stage4_mask_attribution_paths.tsv` reports 32 paths (three fixed references
plus free scatter, four order-aware paths, two cohorts); state evaluations are
paired and path-invariant. Under the full confirmation set there are 63
substitution conflict cells across all eight state×cohort datasets; fixed-
reference attribution uses only conflicts at the exact reference sigma while
free-scatter attribution uses all free-scatter conflicts. H encodes the whole
window-mask definition; upstream covariates remain inventory only and the
result is functional, not a causal decomposition.

Observation-variance proxy substitution uses the same canonical base
innovations as the zero-observation substitution grid plus standardized
observation-noise draws fixed across sigma and obs-var source. Under this
matched comparison **0/144 cells** flip compatibility
(`stage4_mask_obsvar_sensitivity.tsv`); earlier 12/144 flips were seed-
confounded and are withdrawn.

## Supplemental boundary confirmation, calibration tolerance and validation

The post-audit confirmation set contains **2,749 cells**: all 2,245
boundary-window cells (`0.025<=p_omni<=0.075`) across the full 26-sigma grid
for baseline-matched, deletion and substitution datasets, plus 840
reference-scatter key-beta cells and all prior 56 LOO cells (with overlaps;
1,804 key-beta-trigger rows and 991 reference-scatter-trigger rows overall).
Every confirmed cell is replayed with independent fresh innovations at frozen
`B_cal=B_test=4000`. There are **395/2,749 conflicts** (41 baseline matched,
291 deletion, 63 substitution). Non-reference rows are labelled
`sigma_role=other` (1,758 rows, 315 conflicts) rather than a reference
calibration (pooled 330 rows/31 conflicts, legacy-only 333/20, current-only
328/29). All 40 datasets have conflicts and 28/28 deletion comparisons have
comparison-level conflicts. Deletion-only non-reference conflicts range 2--22
per design (baseline-only 3--9; combined 5--29). The free-scatter conflicts are
propagated to stability and projection_status, and all fixed/free
compatible-cell flags, two-sided conflict directions, confirmation-adjusted
compatible sets and no-draw statuses are reported in
`stage4_mask_reference_summary.tsv`, `stage4_mask_common_absolute.tsv`,
`stage4_deletion_regions.tsv` and `stage4_deletion_reconciliation.tsv`.
Consequential free-scatter endpoints are therefore explicitly qualified
rather than treated as confirmed compatibility.

Held-out validation covers 360 rows (40 datasets × 9 frozen null settings;
`B_val=2000`). Mean calibrated rejection is 0.04642 (SD 0.00671). Applying the
frozen inclusive tolerance `|rate-0.05|<=0.02` (with a 1e-12 floating-point
guard, recorded in the amendment) gives **359/360 passing and one genuine
failure** (`stage4_validation.json` has `size_tolerance_pass=false`):
- `substitution|LL|Nc>=1e10`, true beta=0, sigma=0.285397: calibrated rejection
  0.0730 (MCSE 0.00582).

The current rate-0.0300 row (current full *Scomber japonicus*) lies exactly on
the inclusive boundary and is correctly counted as passing. Tolerance and
seeds were not changed to obtain this result. The single failure is retained as
a calibration deviation limiting strong boundary claims.

## Measurement priority and interpretation

`stage4_measurement_priority.tsv` ranks all 28 designs; under comparison-level
confirmation propagation all are tier 2 (`simulation_limited_or_unresolved`,
with descriptive projection shifts), with no tier-1 robust, tier-3 no-key, or
tier-4 designs. Ranks 1--9 are current full *Hirundo rustica*, legacy full
*Scomber scombrus*, current full *Gymnoscopelus braueri*, *Sprattus sprattus*,
*Protomyctophum bolini*, *Scomber scombrus*, legacy full *Electrona
antarctica*, current full *Sardina pilchardus*, and current nested *Sardina
pilchardus*. Ranks 26--28 are legacy nested *Protomyctophum bolini*, current
full *Electrona antarctica* and current full *Scomber japonicus*. Per-species
tallies and baseline/deletion/free-scatter conflict flags are reported with the
ranks. These are design-influence priorities in an exploratory model, not
causal biological orderings.

What Stage 4 establishes:
1. The Stage 3 baseline is reproduced exactly; the Stage 4 matched baseline
   distinguishes matched-innovation comparisons from audited Stage 3 boundary
   behavior.
2. All 28 mask-cohort-specific deletions have complete fixed-reference and
   free-scatter calibrated rescans. After comparison-level and supplemental
   boundary confirmation conflicts are propagated, all 28 designs are
   simulation-limited/unresolved; no robust deletion change remains.
3. Beta=1 is incompatible in every fixed-reference and free-scatter deletion
   and substitution design (0/28 fixed, 0/28 free, 0 compatible beta=1 cells);
   beta=0 and small-positive-growth support change in some fixed-reference
   designs, but all such changes are confirmation-limited.
4. Both masks differ in explicit inputs H, lower_h and obs_var; under common
   absolute scatter both have compatible free-scatter cells, while
   fixed-reference projections depend on reference calibration and realization.
   In fixed-reference attribution, nested legacy-only and current-only rows are
   H_localized for key indicators with no fixed conflicts, whereas all
   free-scatter attribution rows are simulation-limited because free-scatter
   boundary conflicts are pervasive. With matched innovation streams, obs-var
   substitution produces no compatibility flips.
5. All 56 old fixed-candidate checks reconcile with actual region and
   projection changes (13 persisted candidate flips with region change, 27 no
   candidate flip but fixed key change, 16 no candidate flip with projection
   change); all 13 prior flips persist on confirmation, though only *Hirundo
   rustica* among them changes pooled fixed-region emptiness, and consequential
   free-scatter boundary endpoints are confirmed and explicitly qualified.
6. Held-out size is assessed under the frozen inclusive tolerance: 359/360
   pass and one genuine failure is retained.

What Stage 4 does not establish: composite-model adequacy for any deletion
(region emptiness is not that test), a causal mechanism or asymptotic ceiling,
or unique biological attribution of mask differences. H encodes the entire
window/mask definition; upstream covariates are inventory-only and
inseparable; hybrid states are counterfactual alignments, not biological
samples. Small post-deletion sample sizes (8 full, 4 nested) limit power;
species-specific recombination, demography and mutation calibration remain
missing. All conclusions are model-relative and exploratory.

## Reproduction and evidence

`checks.py` independently replays all 1,824 baseline-reproduction cells, 1,976
baseline-matched cells, 13,832 deletion cells, 3,952 substitution cells, 144
obsvar sensitivity cells, 2,749 confirmation cells and 360 validation rows,
recomputes region/reconciliation/attribution invariants, two-sided confirmation
statuses, confirmation-adjusted regions and tie diagnostics, compares canonical
hashes, and verifies every repository/clean hash listed in
`clean_checkout_evidence.json`. Model routing, writing-worker review and
clean-checkout evidence are in `model_routing_evidence.json`,
`writing_worker_review.md` and `clean_checkout_evidence.json`. Protected
manuscript, supplement, release and deposit files were not modified.
