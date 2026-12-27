# Stage 4: mask influence and deletion stability

Base: audited Stage 3 (`56a24ed`; protocol `28c14b6` plus
`stage3_protocol_amendment.json`; report `docs/plateau-joint-calibration-stage3.md`),
extending Stage 2 (`52d2cc3` / `f46af5e`) and Stage 1 (`45a7049`). Frozen
Stage 4 protocol: `f97aefd`
(`analysis/plateau_mask_influence_stage4/stage4_design.json`). Both masks
(`legacy_primary`, `current_paf_matched`), both previously inspected cohorts
(`Nc>=1e9`: 9 taxa, 2 birds and 7 fish; nested `Nc>=1e10`: 5 fish), and the
63 paired lower-census Birds/Fish reference species are exploratory samples,
not new independent confirmation.

Stage 4 retains the Stage 3 transform, five core statistics, calibrated
omnibus (`p_omni>0.05` compatible), 19-value beta grid, paired-mask innovations
(`rho_mask=0.983785`), baseline bird/fish mutation calibration and shared-location
Gaussian nuisance refit. It extends the sigma grid to 26 values by adding the
legacy-only and current-only reference-scatter calibrations to the 24-value
Stage 3 grid. All new grids use matched master paired innovations with
`B_cal=B_test=2000`; consequential boundary cells use independent fresh
innovations with `B_cal=B_test=4000`; held-out size validation uses
`B_val=2000` and the frozen tolerance `|rate-0.05|<=0.02`.

Region emptiness/non-emptiness below is calibrated omnibus compatibility
under a specified model and grid. It is **not** composite-model adequacy or
rejection; no composite-model test was performed for deletion or substitution
designs.

## Baseline reproduction and matched baseline

The Stage 4 implementation reproduces the audited 1,824-cell Stage 3 primary
grid exactly within numerical precision: maximum absolute `p_omni` difference
`1.11e-16`, maximum observed core-statistic difference `2.22e-16`, zero
calibrated/original flag mismatches, and exact agreement of all four fixed-
reference regions and four free-scatter summaries (`stage4_baseline_reproduction.tsv`).
All baseline reproduction gates passed before new primary outputs were written.

For deletion comparisons Stage 4 uses a separate **matched baseline** computed
on the 26-value Stage 4 grid with the deletion master innovations and
`B_cal=B_test=2000` (`stage4_baseline_matched_grid.tsv`). At pooled
`sigma_ref=0.285397`, the matched baseline has:
- legacy `Nc>=1e9`: 5 compatible betas (`0|0.01|0.025|0.05|0.075`), 67 free-scatter pairs;
- current `Nc>=1e9`: 0 fixed-reference betas, 35 free-scatter pairs;
- legacy `Nc>=1e10`: 8 compatible betas (`-0.1` through `0.15`), 149 free-scatter pairs;
- current `Nc>=1e10`: 0 fixed-reference betas, 88 free-scatter pairs.

The matched baseline is not the audited Stage 3 baseline: at pooled scatter
legacy full beta=0 is compatible in the matched baseline (`p_omni=0.05347`)
but was incompatible in audited Stage 3 (`p_omni=0.04774`). Primary stability
classifications compare deletions to the matched baseline to isolate deletion
with matched innovations; audited-baseline comparisons and this boundary shift
are reported explicitly rather than hidden.

## Mask-specific input inventory and reference calibrations

`stage4_mask_input_inventory.tsv` inventories 33 fields. The explicit primary
model inputs differ by mask:
- `H` (observed high-census diversity; legacy `pi_total` vs current `pi_core`)
  differs for all 9 full, 5 nested, and 63 lower-reference species (maximum
  full-cohort absolute difference `1.014e-03`);
- `lower_h` (lower-reference H entering `upper_edge_T`) differs for all 63
  lower-reference species, while high/nested values are not applicable to it;
- `obs_var` (Stage 1 observation-variance proxy, active only in the separate
  sensitivity) differs for all 9/5/63 species.

`nc`, `X`, `X_minus_X0`, `clade`, `log10_mu_clade` and `X0` are identical
across masks (zero differing species). Upstream mask covariates (`n_win`,
`aligned`, `f_core/fringe/junk`, `pi_core/fringe/junk`,
`ts_core/fringe/junk`, `ratio_core/fringe`, etc.) also differ where present in
both source tables, but are **inventory only**: they are not explicit Stage 3
model inputs and were not substituted. H encodes the whole legacy/current
window-mask definition, so H substitutions are functional input-component
comparisons, not biological counterfactuals or causal decompositions.

Both masks are compared under the pooled, legacy-only and current-only
reference-scatter calibrations (`stage4_mask_reference_calibrations.tsv`) and
under all 17 common absolute sigma values (`stage4_mask_common_absolute.tsv`).
At reference calibrations:
- legacy full: pooled 5 betas, legacy-only 0 betas, current-only 5 betas;
- current full: 0 betas under all three calibrations;
- legacy nested: pooled 8, legacy-only 9 (adding beta `0.2`), current-only 8;
- current nested: 0 betas under all three calibrations.

Thus the pooled-versus-legacy-only reference calibration itself moves the
legacy full fixed-reference region across the compatibility threshold near
`0.05`, whereas current fixed-reference regions remain empty under all three.
Under common absolute scatter values, both masks have compatible cells over
low-to-moderate sigma ranges (for example legacy full at 0.10--0.30 and current
full at 0.10--0.225), and both masks have nonempty free-scatter regions; the
mask disagreement is not a global absence of compatible scatter. No beta=1
cell is compatible at any reference calibration or free-scatter grid in either
mask.

## Complete deletion rescans and stability classifications

All 28 mask-cohort-specific species deletions were rescanned over the complete
19 beta × 26 sigma grid (13,832 rows; `stage4_deletion_grid.tsv`), with shared
location refitted and a fresh calibration record built for every changed
design (`B_cal=B_test=2000`, master matched innovations). The 28 designs cover
2 masks × (9 full-cohort deletions retaining 8 species + 5 nested-cohort
deletions retaining 4 species). Region summaries are in
`stage4_deletion_regions.tsv`; classifications are in
`stage4_deletion_stability.tsv`.

Across the 28 deletion designs versus matched baseline:
- fixed pooled beta=0 compatible in 18/28 deletions versus 14/28 matched
  baselines; fixed pooled small-positive-growth compatible in 20/28 versus
  14/28; fixed pooled beta=1 compatible in 0/28 in both;
- free-scatter region nonempty, beta=0 compatible and small-positive compatible
  in 28/28 deletions and 28/28 matched baselines; free-scatter beta=1
  compatible in 0/28 in both;
- all 28 designs show some projection shift (compatible-beta set, free-scatter
  count or ranges); projection shift is descriptive and does not itself imply
  a key-indicator change.

Stability classes are:
- **robust_change: 2/28**;
- **simulation_limited_or_unresolved: 17/28**;
- **no_key_change: 9/28**.

The two robust key-indicator changes are:
1. `legacy_primary|Nc>=1e9|Scomber scombrus (Atlantic mackerel)`: deleting
   this species changes the fixed pooled region from five compatible betas
   (`0|0.01|0.025|0.05|0.075`) to empty, while free-scatter compatible pairs
   fall from 67 to 41; beta=1 remains rejected in fixed and free scatter; 21
   confirmation cells had zero conflicts.
2. `current_paf_matched|Nc>=1e10|Sardina pilchardus (European sardine)`:
   deleting this species changes the fixed pooled region from empty to 12
   compatible betas (`-0.25|-0.1|0|0.01|0.025|0.05|0.075|0.1|0.15|0.2|0.25|0.35`),
   while free-scatter compatible pairs rise from 88 to 201; beta=1 remains
   rejected in fixed and free scatter; 24 confirmation cells had zero conflicts.

Seven further designs change at least one primary key indicator but are
classified simulation-limited because independent confirmation conflicts:
legacy full *Electrona antarctica*; current full *Hirundo rustica* and
*Protomyctophum bolini*; current nested *Electrona antarctica*,
*Gymnoscopelus braueri*, *Protomyctophum bolini* and *Sprattus sprattus*.
Ten additional deletions with no primary key change also have confirmation
conflicts and are retained as simulation-limited rather than stable. The nine
`no_key_change` designs have no confirmation conflict but still show
descriptive projection shifts. Region emptiness is not composite-model
rejection; no composite-model adequacy p-value is computed for deletions.

## Reconciliation of all 56 previous fixed-candidate checks

`stage4_deletion_reconciliation.tsv` contains all 56 previous Stage 3
fixed-candidate rows (28 deletion designs × beta 0 or 1 at pooled
`sigma_ref`) and reconciles them with full-region rescans and the matched
baseline. All 13 prior flips are explicitly present:
- **persisted_region_flip: 6** — current full *Hirundo rustica* beta=0 and
  current nested beta=0 for *Electrona antarctica*, *Gymnoscopelus braueri*,
  *Protomyctophum bolini*, *Sardina pilchardus* and *Sprattus sprattus*;
  the new deletion remains compatible against an incompatible matched
  baseline;
- **old_flip_not_region_level: 7** — all seven legacy full beta=0 old flips
  (*Gymnoscopelus braueri*, *Hirundo rustica*, *Passer domesticus*,
  *Protomyctophum bolini*, *Sardina pilchardus*, *Scomber japonicus*,
  *Sprattus sprattus*). The new deletions are still compatible at beta=0, but
  the Stage 4 matched baseline is also compatible at beta=0 (`p=0.05347`), so
  these are not region-level flips relative to the matched baseline; the old
  Stage 3 baseline rejected beta=0 at `p=0.04774`;
- **new_region_flip_not_old: 2** — legacy full *Electrona antarctica* and
  *Scomber scombrus* beta=0 (new deletion incompatible, matched baseline
  compatible; old fixed-candidate LOO did not flip);
- **no_flip: 41**.

Eight rows are flips versus the matched baseline (6 persisted + 2 new); 13 are
flips versus the audited Stage 3 baseline. This difference is the boundary
shift between the matched Stage 4 baseline and audited Stage 3 baseline, not a
hidden reclassification. Old fixed-candidate checks used old seeds/budget and
only beta=0/1 at `sigma_ref`; they did not test full region stability.

## Paired order-aware mask substitutions

`stage4_mask_substitution_grid.tsv` evaluates all four input states
`(H_source, lower_h_source)` with `L=legacy_primary`, `C=current_paf_matched`
(`LL`, `CL`, `LC`, `CC`), both cohorts, and the full 19×26 grid using a shared
canonical first paired innovation stream (`B_cal=B_test=2000`, location refit
per state and simulation). Raw summaries (`stage4_mask_substitution_summary.tsv`):
- full cohort: fixed pooled compatible count 0 in all four states under the
  canonical stream; free-scatter counts decrease from `LL=60` to `LC=53`,
  `CL=38`, `CC=33`;
- nested cohort: fixed pooled compatible count is 9 for `LL`, 0 for `CL`, 9
  for `LC`, 0 for `CC`; free-scatter counts are `LL=159`, `CL=86`, `LC=161`,
  `CC=91`.

The nested fixed-reference pattern therefore tracks the high-census H source
(legacy H nonempty; current H empty) in these paired states, while the full
cohort shows interactions between H and lower-reference inputs and lower free-
scatter counts under current inputs. Paths `LL->CL->CC`, `LL->LC->CC`,
`CC->LC->LL`, `CC->CL->LL` are reported in
`stage4_mask_attribution_paths.tsv`; state evaluations are paired and
path-invariant, and `order_dependent` is true whenever the two intermediate
states `CL` and `LC` differ (true in all reported signatures).

All eight attribution rows (2 cohorts × 4 reference/free comparisons) are
classified **simulation_limited_or_unresolved** because independent
confirmation conflicts occur in substitution-state cells (14 substitution
conflicts across datasets: CC nested 3, LC pooled 3, LL pooled 5, LL nested 2,
LC nested 1). The raw nested H-source pattern and full free-scatter gradient
are descriptive; they do not establish a robust localized causal input effect,
and H still combines window definition and diversity estimation. Upstream
covariates remain inseparable inventory only.

Observation-variance proxy substitution (12/144 cells flip compatibility
versus zero-observation primary; `stage4_mask_obsvar_sensitivity.tsv`) is a
separate sensitivity only: it does not alter primary zero-observation
compatibility and shows that proxy assumptions can move borderline cells.

## Boundary confirmation, calibration uncertainty and validation

The frozen confirmation set contains 964 cells (840 key-beta triggers and 465
boundary-window triggers, overlapping): all key beta cells at the three
reference calibrations plus every cell with `0.025<=p_omni<=0.075`, including
every prior 56 LOO cell. Independent fresh-innovation confirmation
(`B_cal=B_test=4000`) gives **65/964 confirmation conflicts** (10 baseline
matched, 41 deletion, 14 substitution); 17 deletion designs have at least one
conflict and are classified simulation-limited. Conflicts are propagated, not
averaged away.

Held-out size validation covers 360 rows (40 datasets × 9 frozen null
settings; `B_val=2000`). The mean calibrated rejection rate is 0.04767
(SD 0.00679); **358/360 rows pass** the frozen tolerance
`|rate-0.05|<=0.02`. Two rows exceed it and are recorded without changing the
tolerance or seeds (`stage4_validation.json` has `size_tolerance_pass=false`):
- `current_paf_matched|Nc>=1e9|Electrona antarctica` deletion, true
  beta=0.5, sigma=0.285397: calibrated rejection 0.0715 (MCSE 0.00576);
- `substitution|CC|Nc>=1e10`, true beta=0.75, sigma=0.285397: rejection 0.0300
  (MCSE 0.00381).

Thus calibration is broadly near nominal but not uniformly within the frozen
two-percentage-point tolerance; the two failures are retained as calibration
deviations and limit strong claims about those boundary cells. Primary
`p_omni` MCSEs are recorded for every grid cell and confirmation comparison;
boundary confirmation and matched innovations distinguish simulation-limited
results from more stable changes.

## Measurement priority and interpretation

`stage4_measurement_priority.tsv` ranks the 28 designs by reproducible design
influence with frozen tiers: tier 1 = robust_change, tier 2 =
simulation_limited_or_unresolved, tier 3 = no_key_change with projection
shift, tier 4 = no_key_change with no projection shift. Rank 1 is current
nested *Sardina pilchardus*, rank 2 legacy full *Scomber scombrus*; tier 2
starts with current nested *Gymnoscopelus braueri*, *Sprattus sprattus*,
*Electrona antarctica* and current full *Hirundo rustica*. Per-species tallies
count designs across masks/cohorts; they are design-influence priorities, not
a causal biological ordering.

What Stage 4 establishes:
1. The Stage 3 baseline is reproduced exactly; the Stage 4 matched baseline
   identifies several threshold-adjacent differences from the audited baseline
   that explain the apparent old-flip excess.
2. All 28 mask-cohort-specific deletions have complete fixed-reference and
   free-scatter calibrated rescan coverage. Only two key-indicator changes are
   robust after boundary confirmation (*Scomber scombrus* legacy full;
   *Sardina pilchardus* current nested); 17 designs are simulation-limited or
   unresolved and 9 have no key-indicator change.
3. Beta=1 is rejected in every fixed-reference and free-scatter deletion and
   substitution design retained here (0/28 fixed and free; 0 compatible beta=1
   cells); beta=0 and small-positive-growth support change in some fixed-
   reference designs, but most such changes are boundary-confirmation-limited.
4. The masks differ in explicit inputs H, lower_h and obs_var; under common
   absolute scatter both masks have nonempty free-scatter regions, while
   fixed-reference/calibration projections differ. Paired substitutions show
   an H-associated nested fixed-reference pattern and an H/lower-reference
   gradient in free-scatter counts, but confirmation conflicts prevent robust
   attribution.
5. Held-out size is assessed against the frozen tolerance: 358/360 pass, two
   exceed; no tolerance was widened.

What Stage 4 does not establish: composite-model adequacy for any deletion
(region emptiness is not such a test), a causal mechanism or asymptotic
ceiling, or unique biological attribution of mask differences. H encodes the
entire window/mask definition; upstream covariates are inventoried only and
inseparable; hybrid input states are counterfactual alignments, not biological
samples. Small post-deletion sample sizes (8 full, 4 nested) limit power;
species-specific recombination, demography and mutation calibration remain
missing. All conclusions are model-relative and exploratory.

## Reproduction and evidence

`checks.py` independently replays all 1,824 baseline-reproduction cells, 1,976
baseline-matched cells, 13,832 deletion cells, 3,952 substitution cells, 144
obsvar sensitivity cells, 964 confirmation cells and 360 validation rows,
recomputes structured summaries/reconciliation/attribution invariants, and
compares canonical hashes (all PASS). Model routing, writing-worker review
and clean-checkout evidence are recorded in `model_routing_evidence.json`,
`writing_worker_review.md` and `clean_checkout_evidence.json`. Protected
manuscript, supplement, release and deposit files were not modified.
