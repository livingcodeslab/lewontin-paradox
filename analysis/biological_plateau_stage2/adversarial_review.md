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


## Round 5

Reviewed commit `1da66e8` on 2026-12-30T06:27:13Z–06:28:28Z.
**Verdict: APPROVE** with no blocking defects. Independently verified:
constant-background diversity forces `beta_bg=0` with the linearized LP and the
combo77 zero-slope minima (`0.0146652186841` paired, `0.0146706300088`
conservative), the 95 corrected rows including 92 previously zero, 601/608
joint feasibility and the 608/608 uniform example; the continuous scaled-neutral
LP with conservative envelope consistency, combo55 maximum
`s=0.018003957334` at `f=0.405093207338`, dense feasibility `<8.3e-10`, and
the 380/122/0 counts with explanation of the prior 506/154 grid result; and
the corrected raw-`target_cols` provenance labels and two-shift
correction-sign wording. Non-blocking notes were the provenance legacy 80 vs
summary 82 outside-count discrepancy (disambiguated in the provenance), the
read-only reviewer's inability to run git scope checks, and a harmless no-op
loop. Raw response: `adversarial_review_round5_raw.md`.


## Round 6

Reviewed the rework after the second independent completion-audit rejection
on 2026-12-30T07:12:44Z–07:16:51Z. **Verdict: REJECT** for one blocking
documentation defect: the report's constant-background `M_eff` formula still
wrote `T_hi` in the negative-numerator term while the corrected code uses
`T_lo` in both terms. The reviewer verified the scaled-neutral endpoint
clamp/tolerance fix recovering 506 positive / 154 at `s=0.01`, combo7 and
combo55 maxima, the all-608-row independent audit, the lower-slope code fix,
baseline correction-sign prose, 106 validation checks and regenerated
figures. Raw response: `adversarial_review_round6_raw.md`.

## Round 7

Re-reviewed the single-defect fix on 2026-12-30T07:18:15Z–07:19:28Z.
**Verdict: APPROVE** with no blocking defects. Verified the report and all
three code sites now use `T_lo` in both `M_eff` terms, validation's combo55
LP lower row and all-608 audit loop use `T_lo`, 106 validation checks and
`checks.py` pass, scaled-neutral numbers (506/154/102; combo55
`0.018003957334/0.405093207338`; combo7 `0.0196944978407/0.458430047964`),
the 608-row audit (zero status disagreements, max absolute difference
`1.17e-8`), and the baseline correction-sign prose are consistent. Raw
response: `adversarial_review_round7_raw.md`.


## Round 8

Reviewed the explicit assembly-identity/root-quadrature rework on
2026-12-30T08:09:33Z–08:11:03Z. **Verdict: APPROVE** with no blocking
defects. Verified explicit assembly-pair species matching and the corrected
*Canis lupus baileyi* core denominators `2,057,082,135` and `2,063,916,362`,
median core/genome ratios `0.7971/0.8169`, updated PGLS results, the switching
root quadrature allowance `8*|T(1024)-T(512)| + 1e-10` covering the converged
recurrence residual with max full-root residual/root-error ratio `0.511`,
historical sign counts `181/179` versus Stage 1 `183/177`, `f_min` maxima
wording, all 111 validation checks and `checks.py`. Raw response:
`adversarial_review_round8_raw.md`.


## Round 9

Reviewed the reporting reconciliation on 2026-12-30T08:34:05Z–08:36:43Z.
**Verdict: APPROVE** with no blocking defects. Verified the 100x coupling
split `338/161/109` and critical scales `4.717–1565.191` (median `784.134`),
the corrected Nseg=16384/1e-6 methods budget, case-specific constant-background
bounds with combo77 as the maximum and 50/601 feasible cases below it, the
historical sign counts `181/179` versus `183/177`, and 111 validation checks
with `checks.py` passing. Raw response: `adversarial_review_round9_raw.md`.
