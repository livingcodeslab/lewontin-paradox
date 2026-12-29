## Adversarial review — Stage 2 final

**Verdict: APPROVE** — no blocking defects found. All objective requirements are met and the report is consistent with the machine-readable artifacts; a few non-blocking reporting notes follow.

### Verified against objective requirements

**Grid, missing roots, case counts.** 180 roots (90 combos × 2 g), 169 exist, 11 missing — `stage2_missing_scenarios.tsv` has exactly 22 rows: 10 combos missing at g=0.05 and 1 at g=0.178 (combos 9,12,13,14,27,28,29,42,57,72 and 12), matching "10 at g=.05, 1 at g=.178". 270 permanent + 338 switching = 608 cases × 45 Nc = 27,360 stationary rows; all asserted in `checks.py` and reproduced in `stage2_validation.tsv`.

**Classifications.** 343/168/97 asserted numerically in `checks.py`; scenario table sums check (27+80+89+70+0+77+0=343; 63+10+1+9+31+12+42=168; 1+49+47=97). Old one-sided 0/440/168 and correction-sign 11,512/0/15,848 (sums to 27,360) and 410-case count all asserted. High-census screen partition (21+147=168 excluded; 49+48=97 unresolved) is internally consistent. Linear-vs-spline agreement 608/608, scale-1 sensitivity equals primary status.

**New additions this round.**
- Direct high-Nc switching interpolation audit: doc/JSON/TSV all give T 4.60e-10, beta 3.15e-6 ✓ (independent direct FV recomputation at x=10.125, an appropriate adversarial point in the extrapolation regime).
- Denominator assumptions table: present, 4 rows as described, and exercised by validation (`denominator_assumptions` True/False check) ✓.
- Baseline lookup by value: validation.py locates the baseline combo by (δ, μ, U) mask, not index ✓.
- Report-level assertions: `checks.py` hardcodes ~30 headline numbers (gap −0.513046, f_comp 0.457202–0.460183, f_div_req 0.970248–1.524291 with 243 >1, ceiling −0.013897–0.028919 with 16 nonpositive, suppression ≥17.288/31849 finite/16 infinite, slope bounds −38.61/−0.1046 and 0.0249/34.13, 587 violations, high-census T_agg 0.27212–0.29383, critical scales 8.0919–2193.2712) — every one matches the doc/discovery note ✓.
- 50 validation checks: `n_checks: 50`, TSV has 50 rows, all `ok` ✓.

**Mixture mathematics.** Aggregate-slope weighted-average identity independently checked by finite differences on synthetic curves (7.1e-12); composition bound f ≤ GC_hi/p_c checked to 6.1e-13; T_agg identity checked on the profile. Mixture dominance is airtight in both regimes: finite-interval gap negative in all 608 cases (max −0.513), and high-census T_agg at f_comp_max = 0.272–0.294 > cap in all 608 — the analytical high-census impossibility is properly separated from the finite-interval classification rather than conflated. Claim boundaries are correctly hedged ("conditional necessity result, not empirical identification"), the coupling-envelope transfer is flagged as an uncalibrated assumption with 0–1000× sensitivity scaling, and the beta-error convention is disclosed as conservative accounting, not a proved worst case.

**Reproducibility.** Deterministic pipeline, `reproduce_all.sh`, clean-checkout evidence, cached Lean build evidence; the 60 s fresh-build clone timeout is honestly disclosed rather than hidden. Non-cached build failure is a documentation-level caveat, not a blocking defect given the cached build evidence and that no Lean `sorry`s are claimed.

### Non-blocking notes

1. **Stale mpmath validation numbers in prose.** Doc and discovery note report p-marginal mpmath errors "5.46e-11 (H) and 5.42e-11 (QW)", but `stage2_validation.json`/`stage2_validation.tsv` contain a single combined check at **5.46e-17**, with no H/QW split. The discrepancy is conservative (doc overstates error; both pass the 1e-8 threshold) and likely reflects an earlier validation variant before the `p = 1 − exp(−t)` substitution was added to validation.py, but the prose does not match the shipped artifact. Recommend updating the two prose figures (or splitting the check into H/QW entries) in a later pass.
2. **Wording nit:** "composition permits f in [GC_lo/p_c, GC_hi/p_c] = 0.45720–0.46018" conflates the admissible interval with the cross-case range of its *upper* endpoint; GC_lo/p_c is ~0.386–0.389. `checks.py` confirms the numbers are f_comp_max values, so this is presentation, not substance.
3. **Unasserted sensitivity scales:** the "343 supported at scales 0, 0.5, 1 and 2" claim is not machine-asserted (only 10, 100, 1000, and scale-1≡primary are), nor is the median 1137.71. Plausible by monotonicity, but a one-line assertion would close it.
4. The doc's mixture infeasibility claims are checked against `checks.py` assertions but the underlying `stage2_mixture_summary.tsv` columns were not independently recomputed in this review beyond the algebra identities in validation.py; the double-coverage (validation identities + hardcoded value assertions) is adequate for stage sign-off.

None of these affect conclusions, classifications, or claim boundaries. **Approve.**
