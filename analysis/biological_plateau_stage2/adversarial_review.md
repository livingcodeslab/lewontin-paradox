# Stage 2 adversarial review

Reviewer: `lunaroute/glm-5.3` (thinking low, ephemeral, read-only tools).

## Round 1

Reviewed Stage 2 on 2026-12-29T16:01:43Z–16:04:31Z. **Verdict: APPROVE**
with no blocking defects. Independently verified 608 defined grid cases,
11 missing roots, eight Stage 1 reference classifications, finite-population
error budgets, two-sided/old-one-sided/correction-sign diagnostics,
coupling-envelope scaling, fixed-site mixture dominance and algebra,
high-census separation, denominator audit, reproducible pipeline and Lean
evidence. Raw response: `adversarial_review_round1_raw.md`.

## Round 2

Reviewed final state on 2026-12-29T16:08:08Z–16:09:01Z after adding
`stage2_missing_scenarios.tsv`, high-Nc switching interpolation audit,
denominator assumptions table, value-based baseline lookup, extra report
assertions and 50 validation checks. **Verdict: APPROVE** with no blocking
defects. Two non-blocking prose/assertion notes (stale mpmath error prose
and endpoint-range wording) were corrected after the review; scale 0/0.5/2
and critical-scale median assertions were added. Raw response:
`adversarial_review_round2_raw.md`.

## Round 3

Reviewed the reworked Stage 2 after the independent completion-audit rejection
on 2026-12-29T17:28:27Z–17:32:01Z. **Verdict: APPROVE** with no blocking
defects. Independently verified resolution of all five prior issues:
empirical denominator audit of the actual 89-species GC sample (frozen table,
provenance hashes, aligned-core vs whole-FASTA differences, 7.209-order census
span discrepancy, PGLS reproduction); full permitted-fraction-interval
background feasibility including both auditor counterexamples, interior vs
endpoint maxima and scaled-neutral elasticity-retaining backgrounds;
coherent denominator-aware coupling propagation (baseline g=0.05 at 1000x is
unresolved with beta_hi=0.14235); finite p_mean composition with pstar used
only asymptotically and 169 full-root residuals within root uncertainty; and
independent explicit asymmetric-mutation derivation and Dirichlet total
validation. Non-blocking notes concern the small conservative shift in the
combo49 beta bound, clean-evidence coverage to be refreshed after commit, and
sampling/grid discretization disclosure. Raw response:
`adversarial_review_round3_raw.md`.

Post-review implementation note: a denominator-table metadata bug (`baseline_pstar`
used the last grid model instead of the baseline combination) was corrected, a
78th validation check was added for it, and the clean-checkout evidence was
regenerated after committing these changes to cover all new empirical and
mixture files.  The reviewer's substantive findings and approval are unaffected.

## Round 4

Reviewed the Stage 2 rework addressing the independent completion-audit
rejection on 2026-12-29T19:17:56Z–19:19:08Z. **Verdict: APPROVE** with no
blocking defects. Independently verified: core-masked denominator
reconstruction from 187 window files matching two_compartment_1mb.tsv
(max relative pi_core 4.77e-12), exact Aegotheles denominators and 82/82
benchmark pi_core outside exact-pair directional pi_snv range; Nseg=16384
high-census solver with 1e-6 error floor lowering combo24 residual to 1.18e-7
and passing 88 validation checks; uniform nondegenerate mixture example
feasible for all 608 cases and corrected zero-copying wording. Non-blocking
notes: conservative beta margin, clean evidence to be regenerated after
commit, interpolation-beta margin, and error floor being a conservative
envelope rather than a per-row certificate. Raw response:
`adversarial_review_round4_raw.md`.
