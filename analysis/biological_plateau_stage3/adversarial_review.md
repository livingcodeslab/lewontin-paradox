# Stage 3 adversarial review

Reviewer: `lunaroute/glm-5.3` (thinking low, ephemeral, read-only tools).

## Round 1

Reviewed 2026-12-30T09:38:39Z–09:40:39Z. **Verdict: APPROVE** with no
blocking defects. Independently verified the C matched-site assay
(ambiguous/gap/repeated-coordinate handling and synthetic tests), exact
legacy-aligned identity across all 187 directions, 89/82/187/178 provenance
crosswalk with missing Pan paniscus reverse direction explicit, Canis and
Aegotheles regressions, benchmark-vs-exact-pair discrepancy and synthetic
overlap bounds (Megaderma spasma nonidentifiable, focal/cross-branch
comparisons explicitly classified), 608-case ordinary-background feasibility
(343 feasible symmetric/asymmetric; minimum matched GC 0.9919–0.9991 /
0.9852–0.9991; zero empirical overlaps and witnesses; 433 feasible within
empirical census coverage; coupling sensitivity tiny), scaled-neutral
suppression (506 positive, 155 at s=.01, none at s=1), 80 validation checks,
checks.py, Lean finite-set cardinal bounds, and report/README consistency.
Non-blocking notes: discovery-note location not inspectable by read-only
reviewer; minor dead code; out-of-range C offset fallback bounded to zero by
legacy identity; 41-point p_bg grid with local refinement; natural-subtraction
lower-bound note. Raw response: `adversarial_review_round1_raw.md`.

## Round 2 (post completion-audit corrections)

Reviewed 2026-12-30T10:32:05Z–10:33:20Z. **Verdict: APPROVE**, no blocking
defects. Independently verified each corrected audit defect:

1. `raw_direction` manifest lookup recovers 185/187 current masks and exact
   PAFs; exact/shared branch runs on 185 directions with 2,665,888 shared
   records (including Aegotheles forward 11,680/18,843), no blanket
   irreconcilable classification, 191 explicit unavailable rows, and two
   exact-core unavailable species.
2. Reverse-strand intervals are sorted/merged before intersection; the
   synthetic reverse-strand descending-interval regression matches the
   independent Python reference and checks assert observed values.
3. Species primary aggregation uses frozen-pair directions only (177), with
   all-187 sensitivity retained; Tursiops frozen core pi 4.4746e-7 vs pooled
   5.4843e-4 and shared core 4.4734e-7 asserted.
4. Six-decimal GC rounding uses ±0.0000005 × assembly length with separate
   rounded lower/upper counts; Aegotheles direct count 447,140,136 lies inside;
   informative core bounds upper 0.825987 included in conservative upper.
5. Joint feasibility uses the common upper envelope over the interval with
   continuous bounded Brent p_bg search, explicit certified vs not-certified
   status split, reconciled 265 scenario failure counts, and corrected figure
   headings (both PNGs inspected visually).

Additional verification: non-vacuous checks (162), direct feasible-case replay,
common-envelope formula, report/README/design/summary consistency, and core
model-relative conclusion. Non-blocking notes: preliminary 90-row bounds
unavailable file is overwritten by discrepancy pipeline; minor dead code;
witness search is grid-based but continuous optimum bound makes no-witness
sound; boxplot category order cosmetic. Raw response:
`adversarial_review_round2_raw.md`.

## Round 3 (post second completion-audit corrections)

Reviewed 2026-12-30T11:22:45Z–11:23:53Z. **Verdict: APPROVE**, no blocking
defects. Independently verified all five material defects and both environment
points were corrected:

1. Shared-coordinate assay evaluates uniqueness against complete SweepGA PAF
   (optional full-repeat PAF arguments); forward Aegotheles excludes 9,169,504
   repeated bases of 741,701,197 shared raw bases, leaving 732,531,693 callable
   and 4,333,330 mismatches; totals 6,783,527,273 excluded / 248,112,146,503
   callable / 767,417,056 mismatches; synthetic full-PAF repeat-mask regression
   and exact-value validations pass.
2. Discrepancy analysis uses matching all-187 denominators (callable fraction
   0.9747040915510914, mismatch reduction 0.15354129268544303) and frozen-pair
   denominators (0.9737142525342922 / 0.15289841840707885), with frozen-pair
   legacy species benchmarks and all-187 sensitivity; independent
   recomputations pass.
3. Exact-pair source `mask_x_run=20` and target_cols rules are reconciled for
   all 185 directions: 28,909 masked columns, 1,028 runs, 147 directions,
   forward Aegotheles 776/28, all classified
   `recovered_source_mask_x20_and_target_cols_rule` with zero pi reconstruction
   error; per-row identities and C token counters verified.
4. Site-set union includes ten legacy/exact/shared envelopes; exact primary
   maximum 0.458008461589 sets the union upper bound, propagated into model and
   scaled-neutral calculations; conservative upper 0.8259873393877184 retained.
5. Pointwise relaxation removes constant-GC coupling; 14,063 background-grid
   rows have 0 joint-but-not-pointwise, independent common-envelope formula
   error <1e-12, direct replay passes.
6. Current masks tracked at relative paths under
   `analysis/biological_plateau_stage3/current_masks/` (185 files); Lean fresh
   timeout wording corrected to dependency compilation (~287/1,398 jobs), not
   cloning.

Cross-artifact consistency verified across report, README, design, discovery
note and summaries; 225 validation checks and checks.py pass. Non-blocking
notes: two scripts write `stage3_unavailable_comparisons.tsv` with pipeline
order leaving the correct 191-row file; exact repeat uniqueness rests on the
verified dataset property of zero exact repeat exclusions; Tursiops summary
stores reduced-precision float (harmless); figures were not visually inspected
by the read-only reviewer. Raw response:
`adversarial_review_round3_raw.md`.

## Round 4 (post third completion-audit corrections)

Reviewed 2026-12-30T12:38:56Z–12:39:49Z. **Verdict: APPROVE**, no blocking
defects. Independently verified all four third-audit issues corrected:

1. Original Stage 2/figure-data benchmark retained and compared with all-187 and
   frozen-pair base-weighted replacements; Tursiops original/exact ratio 231.30
   vs frozen 2.12; Saimiri 0.000492659 vs 0.000699753; counts/medians and
   benchmark-reconciliation table verified.
2. Both-mask shared-core intersection eliminates shared-core>exact-core
   exceedances (0 vs previous 37); coordinate_overlap.py recovers forward
   Aegotheles 314 callable/112 core columns, 56 directions/23,876 callable/3,450
   core overall, and residual unmatched exact-core accounting is explicit.
3. All 187 assembly_pair_ids canonicalised to full.tsv unordered pair identities
   (0 disagreements); 36 site-set envelopes include exact direction target
   0.4580266473 (Opisthocomus); representative envelope 0.385711–0.458027 and
   all-recovered envelope 0.304–0.843373 propagated to model/scaled.
4. Exact empirical census endpoint 1,618,744,682 included (4,002-point grid,
   combo60 threshold 0.988627583271); pointwise relaxation and 14,063-row
   joint=>pointwise implication verified.

Validation 258 checks and checks.py pass; report/README/design/discovery/summary
consistency verified; figures not visually inspected by read-only reviewer.
Raw response: `adversarial_review_round4_raw.md`.

## Round 5 (post fourth completion-audit corrections)

Reviewed 2026-12-30T13:32:48Z–13:33:49Z. **Verdict: APPROVE**, no blocking
defects. Independently verified:

1. Comparison ledger in `stage3_unavailable_comparisons.tsv` fixed; sums equal
   185,290,112,302 shared both-mask core, 3,450 coordinate-only core and
   18,507,470,274 residual exact-core bases (87 species nonzero shared core).
2. Residual exact-core analysis complete: all-187 residual 19,531,263,137 bases
   with GC 0.444633/pi 0.011695 (frozen 18,507,470,274; 0.445004/0.012231);
   11,924,063,374 matched-outside-joint bases across 177 directions (exceeds
   lower-bound 4,929,204,967/66; GC 0.438371/pi 0.002670); unmatched 7,607,199,763
   with direct GC 0.454449 inside combined overlap bounds 0.130176–0.818749
   (79 informative directions covering 4,026,979,042 bases).
3. Required Canis assembly-collision and Canis/Aegotheles original core-denominator
   regressions explicitly asserted in validation.py and checks.py.
4. Background-grid exports distinguish gc_min_over_census from
   gc_required_upper_envelope; all 343 p_bg=0 asymmetric and 343 p_bg=0.5 symmetric
   rows match case tables exactly (minimum common envelope 0.985355 vs census
   minimum 0.985246).
5. Representative site-set scaled-neutral sensitivity reported: 506 positive,
   158 at s=0.01, 102 infeasible, median suppression 129.61x, alongside
   all-recovered 513/492/30.45x.

Validation 297 checks and checks.py pass; report/README/design/discovery/summaries
consistent. Non-blocking notes: cosmetic dead loop in validation removed after
review; residual_overlap warns rather than exits on negative components (none
observed; subset identity validated). Raw response:
`adversarial_review_round5_raw.md`.

## Round 6 (post fifth completion-audit corrections)

Reviewed 2026-12-30T14:07:41Z–14:08:39Z. **Verdict: APPROVE**, no blocking
defects. Independently verified:

1. Scaled-neutral results are explicitly restricted to fixed `p_bg=0` in
   `stage3_scaled_neutral.tsv` (`p_bg_fixed`, per-row background_scope) and
   summary (`background_p_bg_fixed=0`, `background_scope_note`), with matching
   qualifications in report/README/design/discovery and validation/checks.
2. Comparison classifications reconciled: 35 species
   `recoverable_shared_and_coordinate_overlap`, 54
   `partially_recoverable_shared_coordinates`; ledger sums shared core
   185,290,112,302, coordinate-only callable 23,876, coordinate-only core 3,450,
   residual exact-core 18,507,470,274, matched-outside-joint 10,973,037,813,
   unmatched residual 7,534,432,461; coordinate_overlap note and docs partition
   all-187 residual 19,531,263,137 into 11,924,063,374 + 7,607,199,763.
3. Singleton bounds `[0,0]` and `[1,1]` are classified informative/fully
   identified; only full `[0,1]` is nonidentifiable, and synthetic
   expected_informative is asserted in validation/checks.

Validation 318 checks and checks.py pass; report/README/design/discovery/
summaries consistent. Raw response: `adversarial_review_round6_raw.md`.
