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
