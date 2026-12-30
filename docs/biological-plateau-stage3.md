# Biological plateau Stage 3: denominator conversion, matched-site GC and ordinary mutation-only backgrounds

## Scope and model-relative conclusion

This stage asks whether matching the composition and diversity denominators can
rescue an ordinary symmetric or admissibly asymmetric mutation-only background
in the focal-copying mixture explanation of the diversity plateau.  It uses the
608 defined Stage 2 cases (the 22 missing switching-root scenarios are retained
separately in `stage3_missing_scenarios.tsv` and are never counted in the 608),
the 89-species frozen GC survey, the 82 figure-data species and all 187
previously audited legacy window directions.

**Result.**  Denominator conversion alone does not rescue an ordinary
mutation-only background.  Across all measured site sets (legacy-matched
species all-callable, core, primary-assembly and directional assays, exact
1:1 branch all/core/primary assays, and exact/SweepGA shared-coordinate assays)
the empirical matched-site GC union envelope is
`0.385711–0.458008` (whole-genome FASTA envelope `0.38631–0.457133`).  Even the
most permissive conservative informative overlap/core bound has upper endpoint
`0.825987`.  In contrast, the minimum matched-site GC required by an ordinary
mutation-only background over the full census interval is
`0.985355–0.999093` (best admissibly asymmetric, attained at `p_bg=0` in
every feasible case; median `0.992111`) and `0.992012–0.999118` for the
symmetric `p_bg=0.5` control (median `0.996250`).  Only the 343 Stage 2
supported cases are certified feasible for ordinary backgrounds over
`Nc=10^8–10^13` under the conservative Stage 2 envelopes; the remaining 265
cases (168 Stage 2 excluded and 97 unresolved) are not certified feasible.  No
common-parameter witness exists in any of the 608 cases, and no case overlaps
the empirical site-set envelope; the minimum required GC exceeds the empirical
union maximum by `0.527347` and the conservative upper bound by `0.159368`.
Residual scaled-neutral suppression remains: 506/608 cases admit some `s>0`,
158 reach `s=0.01`, none reaches `s=1`, with suppression factor `1/s` spanning
`50.57–31421` (median `129.62`); 102 cases admit no positive `s`.

## Matched-site assay and provenance crosswalk

`matched_site_stats.c` parses the one-to-one census PAF CIGAR strings against
the bgzip/faidx-indexed query and target assemblies for all 187 legacy window
directions.  A matched coordinate is callable only when both bases are A/C/G/T;
CIGAR insertions/deletions, non-ACGT bases, and query/target coordinates covered
by more than one PAF alignment span in that direction are excluded and counted
separately.  Reverse-strand match runs are normalised to sorted disjoint
intervals before intersection, and core-window contig names are canonicalised
on both sides so full FASTA headers and canonical core-mask names match.
Base-weighted species primary aggregation uses only the 177 available
frozen-pair directions; the 10 additional legacy directions belonging to four
species are reported separately as the `legacy_all187_*` sensitivity columns.
All direction-level counts are in `stage3_matched_directions.tsv` and
species-level counts in `stage3_matched_species.tsv`.

Across all 187 legacy directions:

- raw `=/X` matched bases `350,727,852,239`; repeated-coordinate exclusions
  `16,760,000,145` (4.78%); unique matched/callable bases `333,967,852,094`;
  query/target gap bases `512,239,561` / `501,658,422`; non-ACGT matched bases
  `0` (the PAF `=/X` blocks avoid ambiguous assembly bases, which occur in
  unaligned/gap regions).
- core-masked callable bases `283,559,000,350`, core mismatches
  `664,336,994`, versus legacy core aligned bases `290,918,036,364` and legacy
  core mismatches `784,842,767` (all-187 callable fraction `97.47%`;
  all-187 mismatch reduction `15.35%`).
- Frozen-pair primary totals (177 directions) are raw `330,129,730,215`,
  repeated-coordinate exclusions `16,338,031,085`, callable
  `313,791,699,130`, core callable `268,602,311,586` and core mismatches
  `659,154,404` versus frozen-pair legacy core `275,853,322,355` /
  `778,129,115` (frozen callable fraction `97.37%`; mismatch reduction
  `15.29%`).
- matched-site all-callable species GC `0.385722–0.456945`; matched core GC
  `0.387502–0.457615`; matched primary-assembly GC `0.385733–0.456950`
  (median `0.420165`); all-direction all-callable GC
  `0.385711–0.456950`; matched minus genome-wide GC median `-0.00303`
  (range `-0.02797` to `+0.00475`).
- `stage3_crosswalk_species.tsv` accounts for all 89 species, 82 figure-data
  species, 82 primary-463 species and 51 screened-192 species.
  `stage3_crosswalk_directions.tsv` accounts for all 187 legacy window files
  with assembly, FASTA, PAF, legacy/current mask and core-window metadata;
  manifest lookups use `raw_direction` (not the `exact_direction` label), so
  185/187 current masks and 185/187 exact PAFs are explicitly recorded as
  present.  Current masks are tracked at relative paths under
  `analysis/biological_plateau_stage3/current_masks/` so reproduction does not
  depend on untracked files in the original checkout.
  `stage3_crosswalk_frozen_pair_directions.tsv` accounts for all 178 frozen GC
  pair directions: 177 have PAF/FASTA matched source; the reverse *Pan
  paniscus* direction `GCF_029289425.2_vs_GCA_028858825.2` is explicitly
  recorded as `paf_missing` and never silently substituted.  The 10 extra
  legacy directions occur in *Anniella stebbinsi* (4), *Melopsittacus
  undulatus* (2), *Pan paniscus* (2) and *Tursiops truncatus* (2); none enters
  the primary species estimates.

### Canis, Aegotheles and Tursiops regression tests

Explicit assembly-identity matching retains the Stage 2 *Canis lupus baileyi*
row (`GCA_048164845.1__GCF_048164855.1`, core bases `2,057,082,135` and
`2,063,916,362`) rather than the collided *Canis lupus* wolf assembly pair.
Its matched all-callable GC is `0.413611`, matched core pi `0.00116310`
(frozen primary), frozen legacy benchmark `0.00135616`, exact-pair directional
mean pi_snv `0.00239003`, exact-branch core pi `0.00111490` and shared-coordinate
core pi `0.00095461`.  *Aegotheles albertisi* retains core denominators
`991,624,786` and `991,990,865`; its matched core pi is `0.00576650`, frozen
legacy benchmark `0.00619549`, exact-pair mean `0.00729744`, exact-branch core
pi `0.00627102`, shared-coordinate core pi `0.00557629`, and matched GC
`0.421459`.  Its forward exact PAF has 18,843 records, of which 11,680 share
identical query/target coordinates, strand and CIGAR with the SweepGA PAF;
the shared subset has `9,169,504` repeated bases excluded against the complete
SweepGA alignment, leaving `732,531,693` callable shared bases and
`4,333,330` mismatches.

*Tursiops truncatus* has two frozen-pair directions and two extra legacy
directions; the frozen-pair matched core pi is `4.4746×10^-7` (not the pooled
all-187 value `5.4843×10^-4`, which is retained only as a sensitivity column),
and the shared-coordinate core pi is `4.4746×10^-7`, exactly matching the
frozen estimate after full-alignment repeat masking.  Its frozen legacy
benchmark is `4.5391×10^-6`.  Its frozen exact-branch current core masks have
zero callable core sites, so exact-branch core pi is explicitly reported as
unavailable rather than substituted; exact-branch all-site pi is
`2.1439×10^-6`.

## Exact-branch, source-mask reconciliation and shared-coordinate analysis

The exact one-to-one PAFs and current masks recovered through `raw_direction`
support an exact-branch matched assay for 185 directions (89 species) with the
same callable-coordinate rules and current core masks; two directions lack an
exact PAF/current mask in the synchronized source and are explicitly listed in
`stage3_unavailable_comparisons.tsv`.  Current masks for eight exact directions
produce zero callable core sites (zero exact-core callable species:
*Sternotherus odoratus* and *Tursiops truncatus*), leaving 87 species with an
exact-branch core estimate; this limitation is recorded explicitly.

The source exact-pair estimator uses `mask_x_run=20` (suppressing long CIGAR X
runs) and a `target_cols` denominator equal to matches plus unmasked mismatches
plus target deletions.  CIGAR token accounting in `matched_site_stats.c`
reproduces source per-direction `matches`, `masked_columns`, `masked_runs`,
`mismatches`, `target_cols` and `pi_snv` for all 185 directions: 147 directions
have masked columns totaling `28,909` columns in `1,028` runs (including 776
columns in 28 runs in forward *Aegotheles*), and 147/185 unmasked mismatch
counts differ from the source.  `stage3_exact_mask_reconciliation.tsv` classifies
all 185 directions as `recovered_source_mask_x20_and_target_cols_rule` with
zero reconstruction error; the source-masking difference is recoverable and
explicitly reconciled rather than treated as irreconcilable.

The cross-branch exact/SweepGA comparison uses exact and SweepGA PAF records
sharing identical query/target coordinates, strand and CIGAR: 185 directions
have shared records (two lack exact or SweepGA source files), totaling
2,665,888 shared records out of 5,889,591 exact records and 6,793,190 SweepGA
records.  Shared-coordinate callable sites now apply repeated-coordinate
exclusions from the **complete SweepGA PAF**, not just the extracted shared
subset: 6,783,527,273 shared bases are excluded across all 185 shared
directions, leaving 248,112,146,503 callable shared bases and 767,417,056
shared mismatches.  All 89 species have at least one frozen-pair shared record
and are classified `partially_recoverable_shared_coordinates` in
`stage3_unavailable_comparisons.tsv`, with the remaining non-shared records and
full cross-branch coordinate/mask crosswalk named as missing data.  The total
explicit unavailable/nonidentifiable table has 191 rows: 89 focal-site rows,
89 cross-branch rows (all partially recoverable), 8 exact-branch core
directions with zero callable current-core sites, 2 exact source/mask
unavailable directions, 2 species-level exact-core unavailability rows, and 1
missing frozen-pair direction (102 nonidentifiable/unavailable rows and 89
recoverable shared-coordinate rows).

On the legacy SweepGA branch, removing repeated coordinates, gaps and non-ACGT
bases lowers core diversity: matched core pi (frozen primary, compared with
the frozen-pair legacy benchmark) is below the legacy benchmark in 89/89
species, with median matched/benchmark ratio `0.872230` (range
`0.048499–0.974084`).  The exact one-to-one branch has higher diversity than
the legacy benchmark in 87/89 species (median ratio benchmark/exact `0.412453`;
matched core/exact `0.339025`).  Exact-branch all-site pi closely tracks the
exact-pair directional mean (median ratio `1.001610`), whereas exact-branch
core pi is much lower (median ratio `0.457613` over the 87 species with exact
core callable sites).  Shared-coordinate core pi has median `0.00175973` and
shared all-site pi median `0.00316897`; the corresponding frozen SweepGA
matched medians are `0.00191688` (core) and `0.00338368` (all).  All 89 species
and all 82 figure-data species have matched core pi outside the exact-pair
directional pi_snv range.

## Whole-genome-to-subset composition bounds and site-set uncertainty

For a whole-genome TC count `G` over `N` bases and a callable subset of `M`
bases, the exact overlap identity
`max(0,G-(N-M))/M ≤ GC_subset/M ≤ min(G,M)/M` was independently tested on
synthetic sets for sizes/counts `(N,M,G) = (100,40,42)`, `(100,95,42)`,
`(100,50,0)`, `(100,50,100)`, `(1000,900,420)` and `(1000,100,420)` with 200
random subsets each; all bounds equal the exact integer count bounds and all
random subsets lie inside (`stage3_overlap_bound_tests.tsv`).  Six-decimal
frozen GC fractions are treated as ±0.0000005 as a fraction of assembly length
(±0.5×10^-6 × N bases), and the upper subset bound uses the upper rounded GC
count while the lower bound uses the lower rounded count.  The direct FASTA
count for *Aegotheles* (447,140,136 GC bases) lies inside the rounded count
interval.  All 89 direct matched query GC values and all 89 direct core values
lie inside their whole-assembly overlap bounds.

The overlap bound width is informative in 88/89 species; one species,
*Megaderma spasma*, has the complete `[0,1]` nonidentifiable interval because
its callable fraction and genome count allow any subset GC, although its direct
matched GC is observed as `0.403906`.  Informative overlap bounds span
`0.07220–0.77522`; informative core bounds span `0.00000–0.825987` and are
informative in 86/89 species.  The conservative upper endpoint used throughout
is therefore `0.825987`, including informative core bounds and rounding
uncertainty.

Site-set uncertainty is propagated by including all measured branch/denominator
site sets in the empirical union envelope: legacy SweepGA species all/core/
primary and directional assays, exact-branch species all/core/primary assays
(exact primary maximum `0.458008`, *Opisthocomus hoazin*), and shared-coordinate
species all/core/primary assays.  The resulting empirical union is
`0.385711–0.458008`; all ordinary-background and scaled-neutral sensitivity
calculations use this union.  Focal-copying-site GC is explicitly
nonidentifiable in all 89 species without independent per-site focal
annotation; the missing data are specified in
`stage3_unavailable_comparisons.tsv`.

## Ordinary mutation-only background requirements

For fixed copying fraction `f` and fixed background composition `p_bg`, the
mixture constraints are linear in `f` under the Stage 2 conservative T/beta
envelopes.  We solved the exact feasible `f` interval for all 608 defined
cases.  The reported minimum required GC is the minimum **common upper
envelope** over the full census interval, not a pointwise minimum over census
points:

`min_{f in feasible interval} max_x GC_agg(x,f) = min_f [f max_x p_copy(x) + (1-f) p_bg]`.

The symmetric control uses `p_bg=0.5`.  The admissibly asymmetric search uses
continuous bounded Brent optimisation of the common upper envelope over
`p_bg ∈ [0,1]` (with grid-seeded local brackets and endpoint checks) and
selected `p_bg=0.0` in every feasible case.  The corrected combination-9
permanent `g=0.178` case requires `0.9853552148` (not `0.985246`) in the
asymmetric test.

| requirement | symmetric `p_bg=0.5` | best asymmetric (`p_bg=0`) |
|---|---:|---:|
| certified feasible cases / 608 | 343 | 343 |
| pointwise-feasible cases | 343 | 343 |
| minimum required GC, full interval | `0.992012–0.999118` (median `0.996250`) | `0.985355–0.999093` (median `0.992111`) |
| minimum required GC, empirical census coverage (`Nc≤1.6187e9`) | `0.991552–0.999117` | `0.984100–0.999092` |
| certified feasible cases, empirical census coverage | 433 | 433 |
| empirical-overlap cases (pointwise or joint) | 0 | 0 |
| common-parameter witness | none | none |

The pointwise relaxation is a necessary relaxation of joint feasibility: it
allows a different `f_x` at each census point and does **not** require one
constant aggregate GC across census points.  Of the 14,063 recorded
background-grid rows, every jointly feasible row is also pointwise feasible
(0 joint-but-not-pointwise rows); there are 0 pointwise-only feasible cases
and 0 pointwise or joint empirical-composition overlaps.  The largest
difference between pointwise and joint minimum-GC diagnostics is `4.99e-5`.
The 343 certified-feasible cases are exactly the 343 Stage 2 supported cases;
the remaining 265 are 168 Stage 2 excluded and 97 Stage 2 unresolved, which are
**not certified feasible** (conservative certification failure is not equated
with mathematical infeasibility of every unresolved case).  The scenario-level
failure counts sum to 265: permanent `g=.014` 63, permanent `g=.05` 10,
permanent `g=.178` 1 (74 permanent); switching `g=.05` full 80 (31 excluded/
49 unresolved), `g=.05` half 10 (9/1), `g=.178` full 89 (42/47), `g=.178` half
12 (12/0), totaling 191 switching failures.  At coupling scale 0 versus 1, the
maximum change in minimum required GC is `7.97×10^-6` (symmetric) and
`2.39×10^-5` (asymmetric).  Restricting to the empirical census coverage
changes the minimum-GC range by at most `9.57×10^-4` (symmetric) and
`2.84×10^-3` (asymmetric), while increasing feasible counts to 433 because
high-census `Nc>1.6e9` is theoretical extrapolation beyond the 89-species
empirical span.

## Residual scaled-neutral suppression

Adapting Stage 2's continuous LP to the site-set empirical GC union envelope
(`0.385711–0.458008`) gives **506/608** cases with positive neutral scale
`s`; **158** reach `s=0.01`, none reaches `s=1`, and **102** cases have no
positive feasible `s`.  Among positive cases `s_max` ranges
`3.1826×10^-5–0.0197749` (median `0.0077150`), implying suppression factors
`50.57–31421` (median `129.62`).  Homogeneous coupling scale 0 retains 506
positive cases with maximum `|Δs_max|=2.029×10^-5`.  The whole-genome GC
sensitivity envelope gives 506 positive, 154 at `s=0.01`, with
`s_max=3.1714×10^-5–0.0197051`; comparison with Stage 2's whole-genome
analysis changes positive status in zero cases and changes `s_max` by at most
`8.04×10^-5`.

## Interpretation and limitations

Denominator conversion cannot rescue an ordinary symmetric or admissibly
asymmetric mutation-only background: ordinary backgrounds require matched-site
GC composition near fixation (`≥0.985`), whereas the site-set empirical union
lies in `0.386–0.458` and the conservative informative overlap/core bound is
`0.826`.  A common-parameter witness is absent; the residual requirement is
background diversity suppression by a factor of at least about 50.57
(median 129.62) under the retained-elasticity scaled-neutral model, or a
structurally different background mechanism.  This is a conditional,
model-relative conclusion under matched-site weights and the Stage 2
conditional-slice coupling envelope; it does not identify a biological
mechanism.  The aggregate aligned-core composition is not treated as a
focal-copying-site measurement; focal-site GC remains nonidentifiable without
independent annotation.  Exact-branch versus SweepGA comparisons are recovered
only on the shared coordinate/strand/CIGAR subset; non-shared records and the
full cross-branch coordinate/mask crosswalk remain missing, and current-mask
core estimates are unavailable for eight exact directions (two species)
because their current core masks yield zero callable core bases.  Exact-pair
source masking (`mask_x_run=20`) and denominator conventions are reconciled for
all 185 directions; they are not an unresolved discrepancy.  Missing switching
roots remain separate, and empirical census coverage is distinguished from
theoretical extrapolation to `Nc=10^13`.

`stage3_validation.json` records 225 passed independent checks, including
synthetic ambiguity/gap/repeated-coordinate tests of the C assay, an explicit
reverse-strand descending-interval regression, a full-alignment repeat-mask
regression, exact/shared-branch provenance and frozen-pair aggregation checks,
complete source-masking reconciliation, synthetic overlap-bound tests, exact
recomputation of species aggregations, Canis/Aegotheles/Tursiops regressions,
common-envelope formula checks, direct feasibility replay and model/suppression
assertions; `checks.py` asserts all headline numbers.  The Lean module
`lean/src/LewontinParadox/BiologicalPlateauStage3.lean` formalizes only the
exact finite-subset cardinal overlap bounds; empirical coordinate parsing and
numerical feasibility envelopes are not formalized.  The local cached Lean
build succeeds (2,130 jobs); the fresh non-cached attempt reached Mathlib
dependency compilation (~287/1,398 jobs) before the 60 s timeout, rather than
cloning, and is reported accurately in `lean_build_evidence.json`.

Discovery note: `.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-3.md` (committed with this stage).
