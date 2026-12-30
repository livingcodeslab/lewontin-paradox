# Biological plateau Stage 3: denominator conversion, matched-site GC and ordinary mutation-only backgrounds

## Scope and model-relative conclusion

This stage asks whether matching the composition and diversity denominators can
rescue an ordinary symmetric or admissibly asymmetric mutation-only background
in the focal-copying mixture explanation of the diversity plateau.  It uses the
608 defined Stage 2 cases (22 missing switching-root scenarios retained
separately), the 89-species frozen GC survey, the 82 figure-data species and all
187 previously audited legacy window directions.

**Result.**  Denominator conversion alone does not rescue an ordinary
mutation-only background.  The representative full-branch site-set envelope is
`0.385711–0.458027` (legacy SweepGA, exact 1:1, and shared-coordinate
species/direction/core assays; exact forward *Opisthocomus hoazin* target
composition reaches `0.458027`).  Including the sparse coordinate-only matched
subsets (23,876 callable bases across 56 directions) gives the conservative
all-recovered site-set union `0.304000–0.843373`; this is the envelope
propagated to model and suppression calculations.  The conservative upper
value is `0.843373` (the legacy whole-genome overlap/core bound itself remains
`0.825987`).  In contrast, the minimum matched-site GC required by an ordinary
mutation-only background over the full census interval is
`0.985355–0.999093` (best admissibly asymmetric, attained at `p_bg=0` in every
feasible case; median `0.992111`) and `0.992012–0.999118` for the symmetric
`p_bg=0.5` control (median `0.996250`).  Only the 343 Stage 2 supported cases
are certified feasible under conservative Stage 2 envelopes; the remaining 265
(168 excluded, 97 unresolved) are not certified feasible.  No case has an
empirical overlap or common-parameter witness; the minimum required GC exceeds
the all-recovered union maximum by `0.141982`.  Residual scaled-neutral
suppression at fixed background composition `p_bg=0` (the Stage 2 retained-
elasticity LP) remains under the conservative envelope: 513/608 cases admit
some `s>0`, 492 reach `s=0.01`, none reaches `s=1`, and 95 admit no positive `s`
at `p_bg=0` (not a claim of general infeasibility for `p_bg>0` backgrounds),
with suppression factor `1/s` spanning `14.49–4911.6` (median `30.45`); under
the representative non-sparse envelope, 506 cases admit positive `s`, 158 reach
`s=0.01`, none reaches `s=1`, 102 admit no positive `s` at `p_bg=0`, and
suppression spans `50.57–31418.8` (median `129.61`).

## Matched-site assay and provenance crosswalk

`matched_site_stats.c` parses one-to-one census PAF CIGAR strings against the
bgzip/faidx-indexed assemblies for all 187 legacy window directions.  A matched
coordinate is callable only when both bases are A/C/G/T; CIGAR I/D gaps,
non-ACGT bases, and query/target coordinates covered by more than one PAF span
in that direction are excluded.  Reverse-strand intervals are sorted before
intersection; core-window contig names are canonicalised on both sides.
Optional full-alignment repeat-mask PAF arguments allow uniqueness to be
evaluated against complete alignments.  Species primary aggregation uses the
177 available frozen-pair directions; the 10 additional legacy directions in
four species remain all-187 sensitivity columns.

Across all 187 legacy directions: raw `=/X` matched bases
`350,727,852,239`; repeated-coordinate exclusions `16,760,000,145` (4.78%);
callable `333,967,852,094`; query/target gaps `512,239,561`/`501,658,422`;
non-ACGT `0`; core callable `283,559,000,350`, core mismatches `664,336,994`
versus legacy core `290,918,036,364`/`784,842,767`.  Matching all-187
denominators give callable fraction `97.4704%` and mismatch reduction
`15.3541%`.  Frozen-pair primary totals are raw `330,129,730,215`, repeat
`16,338,031,085`, callable `313,791,699,130`, core callable `268,602,311,586`
and core mismatches `659,154,404`, versus frozen-pair legacy core
`275,853,322,355`/`778,129,115` (callable fraction `97.3714%`, mismatch
reduction `15.2898%`).

Species matched all-callable GC is `0.385722–0.456945`; matched core GC
`0.387502–0.457615`; primary-assembly GC `0.385733–0.456950` (median
`0.420165`); all-direction GC `0.385711–0.456950`; matched minus genome-wide GC
median `-0.00303` (range `-0.02797` to `+0.00475`).

`stage3_crosswalk_species.tsv` accounts for 89 species, 82 figure-data, 82
primary-463 and 51 screened-192 species.  `stage3_crosswalk_directions.tsv`
accounts for all 187 legacy window files; manifest lookups use `raw_direction`,
recovering 185/187 current masks and 185/187 exact PAFs.  Current masks are
tracked at relative paths under
`analysis/biological_plateau_stage3/current_masks/` (185 files), so
reproduction does not depend on untracked original-checkout masks.
`stage3_crosswalk_frozen_pair_directions.tsv` accounts for all 178 frozen-pair
directions: 177 have matched PAF/FASTA source, and reverse *Pan paniscus*
`GCF_029289425.2_vs_GCA_028858825.2` is explicitly `paf_missing`.  The 10 extra
legacy directions occur in *Anniella stebbinsi* (4), *Melopsittacus undulatus*
(2), *Pan paniscus* (2) and *Tursiops truncatus* (2).  All 187 direction-level
`assembly_pair_id` values are canonicalised to the unordered assembly pair
identities in `variant_classes/full.tsv` (zero disagreements; five previous
reverse-direction ordering defects corrected).

### Canis, Aegotheles and Tursiops regression tests

*Canis lupus baileyi* retains pair `GCA_048164845.1__GCF_048164855.1` and core
denominators `2,057,082,135/2,063,916,362` (the required Canis assembly-collision
and original core-denominator regressions are explicitly asserted in
`validation.py` and `checks.py`); matched core pi `0.00116310`,
legacy original benchmark `0.00135616`, frozen/all-187 weighted
`0.0013561560`, exact-pair mean `0.00239003`, exact core `0.00111490`, and
shared-core pi `0.00092267`.  *Aegotheles albertisi* retains core denominators
`991,624,786/991,990,865`; matched core pi `0.00576650`, legacy benchmark
`0.00619549`, exact-pair mean `0.00729744`, exact core `0.00627102`, and
shared-core pi `0.00555047`.  Its forward exact PAF has 18,843 records, of
which 11,680 share identical coordinates/strand/CIGAR; the shared subset
excludes `9,169,504` repeated bases against the complete SweepGA alignment,
leaving `732,531,693` callable and `4,333,330` mismatches.

*Tursiops truncatus* has two frozen and two extra legacy directions.
Frozen-pair matched core pi is `4.4746×10^-7` (pooled all-187 sensitivity
`5.4843×10^-4`), and the frozen legacy benchmark is `4.5391×10^-6`.  Critically,
the original Stage 2/figure-data benchmark for *Tursiops* is an unweighted mean
of directional legacy pi_core (`4.9586×10^-4`), giving benchmark/exact-pair
ratio **231.30**, whereas the frozen-pair base-weighted replacement gives
`4.5391×10^-6` and ratio **2.12** (all-187 weighted `6.2976×10^-4`, ratio
293.75).  Both estimates are retained and analyzed: the original benchmark is
below the exact-pair mean in 87/89 species (matched core below it in 85/89;
median matched/original `0.884297`, range `0.000902–1.771438`), while the
frozen weighted replacement is below exact-pair in 87/89 and matched core is
below it in 89/89 (median matched/frozen `0.872230`, range
`0.048499–0.974084`).  Weighting alone changes the benchmark in 88/89 species;
for *Saimiri boliviensis* the original benchmark is `0.000492659`, the
base-weighted value is `0.000699753`, and matched core pi is `0.000681618`.
Figure-data counts are 79/82 matched below original benchmark and 80/82
original benchmark below exact pair, versus 82/82 and 80/82 under the frozen
weighted replacement.  Both estimands lead to the same qualitative discrepancy
conclusion, but are reported separately in
`stage3_benchmark_reconciliation.tsv`.

## Exact-branch, shared-mask intersection and coordinate-only overlap

The exact 1:1 branch is assayed for 185 directions/89 species; two lack an exact
PAF/current mask in synchronized source.  Eight exact directions have zero
callable core sites under current masks (exact-core unavailable for
*Sternotherus odoratus* and *Tursiops truncatus*), leaving 87 species with an
exact-core estimate.  Exact-pair source masking (`mask_x_run=20`; 147 directions,
28,909 masked columns in 1,028 runs, forward *Aegotheles* 776 columns/28 runs)
and its `target_cols` convention (matches + unmasked mismatches + target
deletions) are reproduced for all 185 directions with zero pi reconstruction
error in `stage3_exact_mask_reconciliation.tsv`.

Shared-identical records are extracted by exact equality of query/target
coordinates, strand and CIGAR (185 directions, 2,665,888 records out of
5,889,591 exact and 6,793,190 SweepGA records).  Their assay now applies the
**intersection of the current exact-branch core mask and the legacy SweepGA
core mask** and evaluates uniqueness against the complete SweepGA alignment;
shared-core callable counts are `≤` exact-core counts in every direction
(0 exceedances, previously 37).  Shared total callable is
`248,112,146,503` and shared mismatches `767,417,056` (total repeated bases
excluded `6,783,527,273`).

Coordinate-only recovery additionally matches base pairs aligned at identical
query and target coordinates by non-identical exact/SweepGA records, unique in
both full alignments, with both-mask core annotation: 56 directions have
recovered columns totaling 23,876 callable bases (0 ambiguous; 625 mismatches)
and 3,450 core bases (100 core mismatches) across 11 species/15 directions.
Forward *Aegotheles* contributes 314 unique shared columns (112 in the
both-mask core), recovering exact columns outside the identical-record subset.
Across all directions, shared-identical + coordinate-only recover
`191,731,029,611` of `211,262,292,748` exact-core callable bases (90.755%),
leaving `19,531,263,137` residual exact-core bases in the all-187 direction
table (`18,507,470,274` frozen-species sum).  These residual bases are further
partitioned by `residual_overlap.py`: `11,924,063,374` across 177 directions
have coordinate matches outside the joint core mask (measured under exact
mask), while `7,607,199,763` remain unmatched at base-pair level; see the
residual section below and `stage3_coordinate_overlap.tsv` for the reconciled
classification.

## Residual exact-core composition and comparison ledger

The comparison ledger in `stage3_unavailable_comparisons.tsv` now reports the
correct per-species values: frozen-species totals sum to `185,290,112,302`
shared both-mask core bases, `3,450` coordinate-only both-mask core bases,
`23,876` coordinate-only callable bases, `18,507,470,274` residual exact-core
bases, `10,973,037,813` matched-outside-joint bases and `7,534,432,461`
unmatched residual bases.  Per-species classifications reconcile exactly:
35 species have shared identical records plus coordinate-only callable columns
(`recoverable_shared_and_coordinate_overlap`) and 54 have shared identical
records but no coordinate-only callable columns
(`partially_recoverable_shared_coordinates`); 87 species have nonzero shared
both-mask core and two lack callable exact/shared core.  In `bounds.py`
and `stage3_residual_overlap.tsv`, residual exact-core is partitioned after
subtracting the recovered shared-identical and coordinate-only both-mask
subsets.  Across all 187 directions there are `19,531,263,137` residual
exact-core bases with aggregate GC `0.444633` and diversity `0.011695`; frozen
species sums are `18,507,470,274` with GC `0.445004` and diversity `0.012231`.
These directly subtract recovered counts and are not deferred as missing.

Of the residual exact-core bases, `11,924,063,374` across 177 directions have
identical query/target coordinates in both branches but lie outside the joint
core mask (measured under the exact core mask; this exceeds the auditor's
lower-bound subset of at least `4,929,204,967` bases across 66 directions).
Their aggregate GC is `0.438371` and diversity `0.002670`.  The remaining
`7,607,199,763` residual bases (`7,534,432,461` frozen) are unmatched at the
base-pair level; their directly subtracted GC is `0.454449` and diversity
`0.025841` (`0.454630`/`0.025874` frozen).  Applying the exact subset-overlap
inequality per direction gives combined both-assembly GC bounds
`0.130176–0.818749` (target `0.130174–0.818754`, query
`0.130179–0.818744`; frozen bounds `0.131433–0.816999`), with informative
per-direction target bounds in 79 directions covering `4,026,979,042` unmatched
bases; the direct estimate lies inside all per-direction target bounds.
Residual exact-core composition and diversity remain far below the ordinary
mutation-only requirement (`≥0.985`).

## Composition bounds and site-set uncertainty

For a whole-genome TC count `G` over `N` bases and callable subset `M`, the
exact overlap identity `max(0,G-(N-M))/M ≤ GC_subset/M ≤ min(G,M)/M` was
validated on six synthetic configurations with 200 random subsets each; all
direct matched/core values lie inside their bounds.  Singleton intervals
`[0,0]` and `[1,1]` are treated as fully identified/informative; only a full
`[0,1]` interval is classified nonidentifiable (validation asserts this
distinction explicitly).  Six-decimal frozen GC
fractions are treated as ±0.0000005 × assembly length with separate rounded
lower/upper counts; *Aegotheles* direct count `447,140,136` lies inside the
rounded interval.  Whole-genome overlap bounds are informative in 88/89 species
(*Megaderma spasma* nonidentifiable `[0,1]`, direct matched GC `0.403906`);
informative overlap bounds span `0.07220–0.77522`; core bounds are informative
in 86/89 and reach `0.825987`.  The 0.825987 value is the conservative
whole-genome overlap/core bound; the propagated empirical upper bound including
all recovered site sets is `0.843373`.

Site-set uncertainty spans 36 named envelopes: legacy SweepGA species
all/core/primary, legacy direction all/core query/target/combined, exact species
all/core/primary, exact direction all/core query/target/combined, shared species
all/core/primary, shared direction all/core query/target/combined, and
coordinate-only direction/species all/core envelopes.  The representative
(non-sparse) envelope is `0.385711–0.458027`; the exact direction target maximum
`0.458027` (*Opisthocomus hoazin*, combined assemblies `0.458018`) is included
rather than the earlier species-primary-only `0.458008`.  Including sparse
coordinate-only subsets gives the conservative all-recovered envelope
`0.304000–0.843373`, used in model and scaled-neutral calculations.  Focal-site
GC remains nonidentifiable in all 89 species without independent focal
annotation.

## Ordinary mutation-only background requirements

For fixed `f` and `p_bg`, constraints are linear in `f` under Stage 2
conservative T/beta envelopes.  Minimum required GC is the common upper
envelope over the interval, `min_f [f max_x p_copy(x) + (1-f) p_bg]`.
Symmetric uses `p_bg=0.5`; asymmetric uses continuous bounded Brent
optimisation over `p_bg∈[0,1]` and selects `p_bg=0` everywhere feasible.

| requirement | symmetric `p_bg=0.5` | best asymmetric (`p_bg=0`) |
|---|---:|---:|
| certified feasible cases / 608 | 343 | 343 |
| pointwise-feasible cases | 343 | 343 |
| minimum required GC, full interval | `0.992012–0.999118` (median `0.996250`) | `0.985355–0.999093` (median `0.992111`) |
| minimum required GC, empirical census coverage (`Nc≤1,618,744,682`) | `0.991552–0.999117` | `0.984100–0.999092` |
| certified feasible cases, empirical census coverage | 433 | 433 |
| empirical-overlap cases (pointwise or joint) | 0 | 0 |
| common-parameter witness | none | none |

The empirical-census endpoint is exactly `1,618,744,682` (`log10=9.2091783547`);
it is now an explicit 4,002nd evaluation grid point instead of stopping at the
previous grid truncation `1,617,148,864`.  For combination 60 permanent
`g=.014`, the asymmetric empirical-census threshold is `0.988627583271` (not
the truncated-grid `0.98862476`).  Pointwise relaxation allows different `f_x`
at each census point and does not require one constant aggregate GC across
census points; all 14,063 background-grid rows are jointly and pointwise
feasible (0 joint-but-not-pointwise; 0 pointwise-only cases), with maximum
pointwise-vs-joint diagnostic difference `4.99e-5`.  The background-grid export
now clearly distinguishes `gc_min_over_census` (minimum over census points;
minimum `0.9852464126` at `p_bg=0`) from `gc_required_upper_envelope` (the
required common upper envelope; all 343 `p_bg=0` asymmetric rows match the case
table exactly, minimum `0.9853552148`; all 343 `p_bg=0.5` symmetric rows match
too) and `gc_max_over_census`.  The 343 certified cases
are exactly Stage 2 supported; 265 are not certified feasible (168 excluded,
97 unresolved; failure counts by scenario sum to 265: 63+10+1 permanent,
80+10+89+12 switching).  Coupling scale 0 vs 1 changes minimum GC by at most
`7.97×10^-6`/`2.39×10^-5`; empirical-census restriction changes it by at most
`9.57×10^-4`/`2.83×10^-3`.

## Residual scaled-neutral suppression

These suppression calculations fix `p_bg=0` exactly as in the Stage 2
retained-elasticity LP; rows called infeasible mean no positive `s` exists at
`p_bg=0` only, not that all `p_bg>0` background mixtures are infeasible.
Using the conservative all-recovered GC union envelope (`0.304000–0.843373`)
gives 513/608 positive-scale cases at `p_bg=0`, 492 reaching `s=0.01`, none at
`s=1`, and 95 with no positive `s` at `p_bg=0`; `s_max` spans
`2.036×10^-4–0.069018` (median `0.032836`),
implying suppression `14.49–4911.6` (median `30.45`).  Homogeneous coupling
scale 0 retains 513 positive cases (max `|Δs|=1.30×10^-4`).  The representative
non-sparse site-set envelope (`0.385711–0.458027`) gives 506 positive cases,
158 reaching `s=0.01`, none at `s=1`, and 102 with no positive `s` at `p_bg=0`; `s_max` spans
`3.183×10^-5–0.019776` (median `0.007716`), implying suppression
`50.57–31418.8` (median `129.61`; scale-0 max difference `2.03×10^-5`).  The
whole-genome sensitivity envelope gives 506 positive and 154 at `s=0.01`;
compared with Stage 2's whole-genome analysis, positive status changes in 7
cases and `s_max` changes by at most `0.0584` (median `0.0223`).

## Interpretation and limitations

Denominator conversion cannot rescue an ordinary mutation-only background:
even the conservative all-recovered empirical GC union upper bound
`0.843` lies `0.142` below the minimum ordinary-background GC requirement
`0.985`.  No common-parameter witness exists; residual scaled-neutral
suppression remains at least about 14.5-fold (median 30.5) under the most
conservative all-recovered site-set envelope, or 50.6-fold (median 129.6) under
the representative non-sparse envelope.  This is a conditional model-relative result
under matched-site weights and the Stage 2 conditional-slice coupling envelope;
it does not identify a biological mechanism.  Both the original unweighted
directional benchmark and the frozen/all-187 base-weighted replacement are
reported because they differ substantially for some species (Tursiops
231.30 vs 2.12 benchmark/exact ratio; Saimiri weighting 0.000493 vs 0.000700),
and both support the benchmark-versus-exact discrepancy.  Exact-pair source
masking and both-mask shared-core/coordinate-only recovery are explicitly
reconciled; residual unmatched exact-core columns are quantified rather than
labeled globally missing.  Focal-site GC remains nonidentifiable without
independent annotation, missing switching roots remain separate, and empirical
census coverage is distinguished from extrapolation to `Nc=10^13`.

`stage3_validation.json` records 318 passed independent checks, including provenance/assembly-pair identity, benchmark recomputation, full-SweepGA
repeat-mask and both-mask intersection tests, source-mask reconciliation,
coordinate-only overlap and residual exact-core recovery/bounds, comparison
ledger sums, Canis assembly-collision and Canis/Aegotheles core-denominator
regressions, background-grid export consistency, singleton identifiability, `p_bg=0`
scaled-neutral scope qualification, overlap bounds, common-envelope formula,
endpoint inclusion and direct feasibility replay; `checks.py` asserts all
headline numbers.  The Lean module
`lean/src/LewontinParadox/BiologicalPlateauStage3.lean` formalizes only exact
finite-subset cardinal overlap bounds; empirical parsing and numerical
envelopes are not formalized.  The local cached Lean build succeeds (2,130
jobs); the fresh non-cached attempt timed out during Mathlib dependency
compilation (~287/1,398 jobs), not cloning.

Discovery note: `.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-3.md` (committed with this stage).
