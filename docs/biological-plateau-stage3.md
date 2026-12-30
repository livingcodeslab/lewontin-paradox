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
mutation-only background.  On the reconstructed matched-site callable
coordinates the empirical aggregate GC envelope is `0.38571–0.45761`
(species-level all-callable/min-max; all-direction envelope
`0.385710–0.456950`; whole-genome FASTA envelope `0.38631–0.457133`).
Even the most permissive conservative informative whole-genome overlap bound
has upper endpoint `0.775852`.  In contrast, the minimum matched-site GC
required by an ordinary mutation-only background is `0.985246–0.999084`
(best admissibly asymmetric, attained at `p_bg=0` in every feasible case;
median `0.992096`) and `0.991903–0.999109` for the symmetric `p_bg=0.5`
control (median `0.996235`).  Only the 343 Stage 2 supported cases admit
ordinary-background solutions over the full census interval; all 265
non-supported cases remain infeasible.  No common-parameter witness exists in
any of the 608 cases, even after allowing the conservative overlap upper bound;
the minimum gap is `0.209394` above `0.775852` and `0.527632` above the direct
matched-site maximum `0.457615`.  Residual scaled-neutral suppression remains:
506/608 cases admit some `s>0`, 155 reach `s=0.01`, none reaches `s=1`, with
suppression factor `1/s` spanning `50.65–31471` (median `129.82`); 102 cases
admit no positive `s`.

## Matched-site assay and provenance crosswalk

`matched_site_stats.c` parses the one-to-one census PAF CIGAR strings against
the bgzip/faidx-indexed query and target assemblies for all 187 legacy window
directions.  A matched coordinate is callable only when both bases are A/C/G/T;
CIGAR insertions/deletions, non-ACGT bases, and query/target coordinates covered
by more than one PAF alignment span in that direction are excluded and counted
separately.  Base-weighted species aggregation combines both directions; all
direction-level counts are in `stage3_matched_directions.tsv` and species-level
counts in `stage3_matched_species.tsv`.  Core-window counts use the same
two-compartment legacy core mask reconstructed from `rows_win1`.

Across the 187 directions and 89 species:

- raw `=/X` matched bases `350,727,852,239`; repeated-coordinate exclusions
  `16,769,638,537` (4.78%); unique matched/callable bases `333,958,213,702`;
  query/target gap bases `512,239,561` / `501,658,422`; non-ACGT matched bases
  `0` (the PAF `=/X` blocks avoid ambiguous assembly bases, which occur in
  unaligned/gap regions).
- core-masked callable bases `283,550,553,964`, core mismatches
  `664,336,994`, versus legacy core aligned bases `290,918,036,364` and legacy
  core mismatches `784,842,767` (matched mismatches 15.35% lower; callable
  subset 97.47% of legacy).
- matched-site all-callable GC `0.385722–0.456945`; matched core GC
  `0.387501–0.457615`; matched primary-assembly GC `0.385733–0.456950`
  (median `0.420164`); genome-wide minus matched GC median difference
  `-0.00303` (range `-0.02797` to `+0.00475`).
- `stage3_crosswalk_species.tsv` accounts for all 89 species, 82 figure-data
  species, 82 primary-463 species and 51 screened-192 species.
  `stage3_crosswalk_directions.tsv` accounts for all 187 legacy window files
  with assembly, FASTA, PAF, legacy/current mask and core-window metadata.
  `stage3_crosswalk_frozen_pair_directions.tsv` accounts for all 178 frozen GC
  pair directions: 177 have PAF/FASTA matched source; the reverse *Pan
  paniscus* direction `GCF_029289425.2_vs_GCA_028858825.2` is explicitly
  recorded as `paf_missing` and never silently substituted.

### Canis and Aegotheles regression tests

Explicit assembly-identity matching retains the Stage 2 *Canis lupus baileyi*
row (`GCA_048164845.1__GCF_048164855.1`, core bases `2,057,082,135` and
`2,063,916,362`) rather than the collided *Canis lupus* wolf assembly pair.
Its matched all-callable GC is `0.413611`, matched core/pi `0.00116310`,
legacy benchmark `0.00135616` and exact-pair directional mean pi_snv
`0.00239003`.  *Aegotheles albertisi* retains core denominators
`991,624,786` and `991,990,865`; its matched core pi is `0.00576650`, legacy
benchmark `0.00619549`, exact-pair mean `0.00729744`, and matched GC
`0.421459`.

## Benchmark versus exact-pair discrepancy and overlap bounds

On the legacy SweepGA branch, removing repeated coordinates, gaps and
non-ACGT bases lowers core diversity: matched core pi is below the legacy
benchmark in 85/89 species, with median matched/benchmark ratio `0.8845`
(range `0.0485–1.5117`).  The exact one-to-one branch has higher diversity
than the legacy benchmark in 87/89 species (median ratio benchmark/exact
`0.3992`; matched core/exact `0.3390`); all 89 species and all 82
figure-data species have matched core pi outside the exact-pair directional
pi_snv range.  This cross-branch discrepancy cannot be placed on identical
coordinates because the legacy SweepGA windows and exact 1:1 branch masks use
different alignments and masks; it is explicitly classified as
`irreconcilable_coordinate_sets_without_shared_mask` for all 89 species in
`stage3_unavailable_comparisons.tsv`, with the missing shared coordinate/mask
crosswalk specified.

For whole-genome-to-matched-subset comparisons, the exact overlap identity
`max(0,G-(N-M))/M ≤ GC_subset/M ≤ min(G,M)/M` was independently tested on
synthetic sets for sizes/counts `(N,M,G) = (100,40,42)`, `(100,95,42)`,
`(100,50,0)`, `(100,50,100)`, `(1000,900,420)` and `(1000,100,420)` with 200
random subsets each; all bounds equal the exact integer count bounds and all
random subsets lie inside (`stage3_overlap_bound_tests.tsv`).  All 89 direct
matched query GC values and all 89 direct core values lie inside their
whole-assembly overlap bounds.  The overlap bound width is informative in
88/89 species (range `0.00684–0.70441` informative; one species,
*Megaderma spasma*, has the complete `[0,1]` nonidentifiable interval because
its callable fraction and genome count allow any subset GC); its direct matched
GC is nevertheless observed as `0.403906`.  The informative conservative upper
endpoint is `0.775852`.  Focal-copying-site GC is explicitly nonidentifiable in
all 89 species without independent per-site focal annotation; the missing data
are specified in `stage3_unavailable_comparisons.tsv`.

## Ordinary mutation-only background requirements

For fixed copying fraction `f` and fixed background composition `p_bg`, the
mixture constraints are linear in `f` under the Stage 2 conservative T/beta
envelopes.  We solved the exact feasible `f` interval for all 608 defined
cases, both pointwise (allowing different `f` at each census point) and jointly
with one common `f` and `p_bg` over `Nc=10^8–10^13`.  The symmetric control
uses `p_bg=0.5`; the admissibly asymmetric search over `p_bg∈[0,1]` selected
`p_bg=0.0` in every feasible case.

| requirement | symmetric `p_bg=0.5` | best asymmetric (`p_bg=0`) |
|---|---:|---:|
| feasible cases / 608 | 343 | 343 |
| pointwise-feasible cases | 343 | 343 |
| minimum required GC, full interval | `0.991903–0.999109` (median `0.996235`) | `0.985246–0.999084` (median `0.992096`) |
| minimum required GC, empirical census coverage (`Nc≤1.6187e9`) | `0.991449–0.999109` | `0.983997–0.999084` |
| feasible cases, empirical census coverage | 433 | 433 |
| empirical-overlap cases (pointwise or joint) | 0 | 0 |
| common-parameter witness | none | none |

Pointwise feasibility alone does not add any admissible cases or empirical
overlaps: the largest difference between pointwise and joint minimum-GC
requirements is `1.27e-4`, and `0` cases are pointwise-only possible.  The
265 cases without an ordinary-background solution are precisely all Stage 2
non-supported cases (168 excluded and 97 unresolved; 7+10+63 permanent and
10+12+80+89 switching failures in the grid).  At coupling scale 0 versus 1,
the maximum change in the minimum required GC is `7.97e-6` (symmetric) and
`2.39e-5` (asymmetric), so the conditional coupling-envelope transfer does not
alter the conclusion.  Restricting to the empirical census coverage changes
the minimum-GC range by at most `9.57e-4` (symmetric) and `2.84e-3`
(asymmetric), while increasing feasible counts to 433 because high-census
`Nc>1.6e9` is theoretical extrapolation beyond the 89-species empirical span.

## Residual scaled-neutral suppression

Adapting Stage 2's continuous LP to the direct matched-site empirical GC
envelope (`0.385710–0.457615`) gives **506/608** cases with positive neutral
scale `s`; **155** reach `s=0.01`, none reaches `s=1`, and **102** cases have
no positive feasible `s`.  Among positive cases `s_max` ranges
`3.18e-5–0.019743` (median `0.007703`), implying suppression factors
`50.65–31471` (median `129.82`).  Homogeneous coupling scale 0 retains 506
positive cases with maximum `|Δs_max|=2.03e-5`.  The whole-genome GC sensitivity
envelope gives 506 positive, 154 at `s=0.01`, with `s_max=3.17e-5–0.019705`;
comparison with Stage 2's whole-genome analysis changes positive status in
zero cases and changes `s_max` by at most `4.90e-5`.

## Interpretation and limitations

Denominator conversion cannot rescue an ordinary symmetric or admissibly
asymmetric mutation-only background: ordinary backgrounds require matched-site
GC composition near fixation (`≥0.985`), whereas the reconstructed matched-site
GC lies in `0.386–0.458` and the conservative informative overlap upper bound
is `0.776`.  A common-parameter witness is absent; the residual requirement is
background diversity suppression by a factor of at least about 50.7
(median 129.8) under the retained-elasticity scaled-neutral model, or a
structurally different background mechanism.  This is a conditional,
model-relative conclusion under matched-site weights and the Stage 2
conditional-slice coupling envelope; it does not identify a biological
mechanism.  The aggregate aligned-core composition is not treated as a
focal-copying-site measurement; focal-site GC remains nonidentifiable without
independent annotation.  The exact-pair comparison remains irreconcilable on
shared coordinates because the two branches use different alignment/mask sets.
Missing switching roots remain separate, and empirical census coverage is
distinguished from theoretical extrapolation to `Nc=10^13`.

`stage3_validation.json` records 80 passed independent checks, including
synthetic ambiguous/gap/repeated-coordinate tests of the C assay, synthetic
overlap-bound tests, exact recomputation of species aggregations, regression
identities, direct feasibility replay and model/suppression assertions;
`checks.py` asserts all headline numbers.  The Lean module
`lean/src/LewontinParadox/BiologicalPlateauStage3.lean` formalizes only the
exact finite-subset cardinal overlap bounds; empirical coordinate parsing and
numerical feasibility envelopes are not formalized.

Discovery note: `.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-3.md` (committed with this stage).
