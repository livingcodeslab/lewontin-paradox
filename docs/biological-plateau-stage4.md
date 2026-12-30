# Lewontin's plateau dialectic, Stage 4: stress tests and dispositions

**Run:** `d-20261229T121003-2056f532`, Stage 4 goal `mya8lzti-qm27yu`.
**Scope:** stress tests and explicit disposition of the tensions and open
questions carried from Stage 3. No manuscript, supplement, archive, release,
or historical classification was changed.

## Purpose and evidence

Stage 3 left six items to resolve or scope: coordinate-matching and dual-mask
validation; dependence of the legacy diversity benchmark on its definition;
influence of sparse coordinate-only site sets on the GC envelope and
scaled-neutral suppression; discretisation of the empirical census endpoint;
composition and per-site identity of the residual exact-core fraction; and
non-identifiability of focal-site composition. Stage 4 addresses each with
deterministic code, tables, tests and an explicit disposition.

Evidence record: `analysis/biological_plateau_stage4/stage4_evidence.json`.
Discoveries note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-4.md`
(with `## Findings`, `## Surprises`, `## Open questions`).
Reproduction:
`bash analysis/biological_plateau_stage4/reproduce_all.sh` runs
`stage4_stress.py`, `validation.py` (65 independent checks),
`checks.py` (43 headline assertions) and `make_evidence.py`. All checks pass.

## 1. Benchmark estimand sensitivity (T2)

Using `stage3_matched_species.tsv`, `stage3_matched_directions.tsv` and
`stage2_empirical_core_denominators.tsv`, four legacy benchmark definitions
were calculated independently:

| definition | matched below benchmark | benchmark below exact | figure matched / figure exact (both /82) | median matched/benchmark | median benchmark/exact |
|---|---:|---:|---:|---:|---:|
| original directional mean | 85/89 | 87/89 | 79/80 | 0.884297 | 0.399204 |
| all-187 base-weighted | 87/89 | 87/89 | 80/80 | 0.879172 | 0.412453 |
| frozen-pair base-weighted | 89/89 | 87/89 | 82/80 | 0.872230 | 0.412453 |
| directional median | 85/89 | 87/89 | 79/80 | 0.887233 | 0.399204 |

All definitions place the exact-pair mean above matched core in 89/89
species and the legacy benchmark below the exact-pair mean in 87/89. The
matched-below-benchmark flag varies across definitions for four species
(*Anniella stebbinsi*, *Melopsittacus undulatus*, *Notamacropus eugenii*,
*Saimiri boliviensis*); no species varies for benchmark-below-exact. The
across-definition ratio spread has median 1.000012 and maximum 138.741.
*Tursiops truncatus* illustrates magnitude sensitivity: original ratio
231.30x, frozen-weighted ratio 2.12x, all-187 weighted 0.000629762; *Saimiri
boliviensis* has original 0.000492659, all-187 weighted 0.000699753 and
matched core 0.000681618.

**Disposition:** resolved as an estimand-sensitivity result. No single legacy
benchmark is privileged; the original definition remains reported alongside
all replacements. Classification depends on weighting for four species, but
the direction of the exact-pair discrepancy does not.

Artifacts: `stage4_benchmark_sensitivity.tsv`, `.json`.

## 2. Sparse site-set influence (T3)

The representative 36-site-set envelope is 0.385711--0.458027; the
all-recovered envelope including coordinate-only subsets is
0.304000--0.843373. The highest value is 0.843373 from an 83-base *Pelecanus
crispus* target observation (direction
`GCA_030449815.1_vs_GCA_030463565.1`, coordinate-only all-mask support 83).
Coordinate-only groups total 23,876 callable bases and 3,450 core bases
across 56 directions.

Raising the minimum-support threshold from 0 to 100, 250, 500, 1,000, 2,000
and 5,000 progressively removes extreme small subsets; at >=5,000 the union
equals the representative envelope. At *every* threshold the union maximum
remains below the required asymmetric GC threshold 0.985355, with gap at
least 0.141982 (representative gap 0.527329). Stage 3 scaled-neutral
suppression, which fixes `p_bg=0`, remains positive for 513 cases under the
all-recovered envelope (median suppression 30.45x, range 14.49--4911.64x)
versus 506 cases under the representative envelope (median 129.61x, range
50.57--31418.77x). Those suppression statements apply only at the tested
`p_bg=0` and do not exclude positive `p_bg` mixtures.

**Disposition:** scoped sensitivity resolved. Sparse coordinate-only subsets
change the quantitative upper endpoint and suppression factor but cannot
reach the required GC threshold.

Artifacts: `stage4_site_set_observations.tsv`,
`stage4_site_set_thresholds.tsv`, `stage4_site_set_extremes.tsv`,
`stage4_site_set_summary.json`.

## 3. Residual exact-core composition (T5)

From the Stage 3 residual accounting:

| scope | exact-core | recovered both | residual | matched-outside-joint | unmatched residual | unmatched combined GC bound |
|---|---:|---:|---:|---:|---:|---:|
| all 187 directions | 211,262,292,748 | 191,731,029,611 | 19,531,263,137 | 11,924,063,374 | 7,607,199,763 | 0.130176--0.818749 |
| frozen pair directions | 203,797,586,026 | 185,290,115,752 | 18,507,470,274 | 10,973,037,813 | 7,534,432,461 | 0.131433--0.816999 |

The all-187 residual has direct GC 0.444633 and pi 0.011695; its
matched-outside-joint component has GC 0.438371 and pi 0.002670, and the
unmatched residual has direct GC 0.454449 and pi 0.025841. The unmatched
combined GC bound's upper endpoint 0.818749 is below the required 0.985355 by
0.166606; 79 directions covering 4,026,979,042 bases have informative
per-direction overlap bounds. The identity residual = matched-outside-joint +
unmatched holds exactly (19,531,263,137 and 18,507,470,274).

**Disposition:** composition adequacy is resolved (even the upper overlap
bound cannot satisfy the model requirement), while per-site identities for
the 7,607,199,763 unmatched bases remain unresolved. Missing data: a
complete cross-branch coordinate/mask crosswalk with per-base target/query
coordinates for the unmatched residual.

Artifacts: `stage4_residual_bounds.tsv`, `.json`.

## 4. Focal-site composition (T6)

Let `P` be the nonfocal whole-genome GC fraction and `E` the matched-core
aggregate GC fraction. For focal fraction `f`, `p_f` lies in `[ (E_lo -
(1-f) P_hi)/f, (E_hi - (1-f) P_lo)/f ]` intersected with `[0,1]`. With `P`
unconstrained in `[0,1]`, focal-site GC is only partially identified by
`[ max(0,(E_lo-(1-f))/f), min(1,E_hi/f) ]` for `0<f<1`; this interval is
`[0,1]` at small `f` and narrows to the aggregate envelope only at `f=1`.
Thus aggregate matched-core GC does not point-identify focal composition.
Using the frozen whole-genome nonfocal envelope 0.38631--0.457133, the upper
bound excludes the required 0.985355 first at `f=0.119718` for the
representative envelope and `f=0.762987` for the all-recovered envelope. At
`f=0.12` the representative upper bound is 0.983949 and the unconstrained
nonfocal interval is `[0,1]`; at `f=1` the all-recovered interval is
0.304000--0.843373.

**Disposition:** explicitly non-identifiable from aggregate matched-core
composition alone; only a partially identified interval is available without
new data. Required new data: independent per-site focal copying/dispatching
annotation, or independently measured focal fraction plus nonfocal
composition. Without `f`, no point focal estimate can be reported.

Artifacts: `stage4_focal_bounds.tsv`, `.json`.

## 5. Empirical census endpoint verification (T4)

For combo60 (`permanent_g0.014`), the empirical-census threshold was
re-evaluated on three grids with `p_bg` optimisation:

| grid | points | masked endpoint points | last masked log10 Nc | threshold | feasible p_bg points |
|---|---:|---:|---:|---:|---:|
| truncated 4001 | 4,001 | 968 | 9.208750 | 0.988624759330 | 41 |
| exact endpoint 4002 | 4,002 | 969 | 9.209178354657 | 0.988627583271 | 41 |
| refined 8002 | 8,002 | 1,936 | 9.209178354657 | 0.988627583271 | 41 |

The empirical endpoint is `Nc = 1,618,744,682`. Explicit inclusion shifts
the threshold by 2.823941e-6 (1.99e-5 of the empirical gap 0.141982), and
the refined grid reproduces the exact endpoint value.

**Disposition:** resolved. Stage 3's empirical-census results used the exact
endpoint; the truncated-grid sensitivity is negligible for the conclusion.

Artifacts: `stage4_census_endpoint.tsv`, `.json`.

## 6. Coordinate matching and dual-mask validation (T1)

Stage 3's coordinate-only recovery (56 directions, 23,876 callable bases,
3,450 both-mask core bases) was rechecked in the carried-forward tables:
forward *Aegotheles* contributes 314 unique shared columns (112 both-mask
core), and the exact-current/legacy-SweepGA core-mask intersection removes
all 37 previously reported shared-core-exceeds-exact-core directions
(zero exceedances after correction). **Disposition:** resolved and verified;
no new code change was required.

Evidence: `analysis/biological_plateau_stage3/stage3_coordinate_overlap_summary.json`,
`stage3_exact_summary.json`, and Stage 3 validation/checks.

## Explicit dispositions and limitations

All six dispositions are recorded in `stage4_dispositions.tsv` and `.json`.
The remaining limitations are: no uniquely privileged legacy benchmark
estimand; sparse coordinate-only subsets alter quantitative endpoints though
not the required-GC conclusion; unmatched residual per-site coordinates are
missing; focal composition requires independent annotation or focal fraction
measurement; and all model-requirement statements remain conditional on the
Stage 2/3 finite-population and coupling assumptions. No biological
parameter calibration is claimed here.

## Reproducibility

The Stage 4 script is deterministic (fixed arrays and sort orders, no random
state). Outputs are hashed in `stage4_evidence.json`. Validation performs 65
independent checks and checks.py performs 43 headline assertions. A local
read-only adversarial review round 1 (`adversarial_review_round1.md`) found
three localized defects (a mislabeled ratio column, a tautological endpoint
grid flag, and an overstated focal `f=1` identification phrase); all were
fixed and round 2 (`adversarial_review_round2.md`) returned APPROVE. No files
under `.pi/dialectic/` were edited except the required discoveries note
`stage-4.md`.
