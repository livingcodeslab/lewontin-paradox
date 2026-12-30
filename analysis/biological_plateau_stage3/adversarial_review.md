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
