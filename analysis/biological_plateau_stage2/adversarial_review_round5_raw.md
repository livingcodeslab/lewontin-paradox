## Review of commit 1da66e8 — `analysis/biological_plateau_stage2`

### Item 1 — Constant background, β_bg = 0 ✅

- **Math checked in `mixture.py`.** With `t=1/(1-f)`, the T-cap row `t*(Thi−TARGET)+c ≤ Thi` is algebraically identical to `f*Thi+(1−f)c ≤ TARGET`; the zero-slope row `[M_eff/B, −1]·(t,c) ≤ M_eff/B` is exactly `c ≥ (t−1)·M_eff/B = f·M_eff/(B(1−f))`, matching `_const_background_profile`'s `c_zero_min`. Both the independent-corner (`M_eff_ind`) and paired-corner (`M_eff_pair`) versions are derived correctly from the four (T_c, β_c) corner products; conservative ≥ paired is asserted in checks. `const_background_beta_forced_zero=True` on all rows; the legacy free-slope formula is retained only as an explicitly labelled diagnostic column (`..._not_valid`).
- **Numbers:** combo77 (`sw_g0.178_full`) zero-slope minima 0.0146652186841 (paired) / 0.0146706300088 (conservative) at f_max = 0.457202275506 are asserted in `checks.py` and confirmed in `stage2_checks.json` (`const_zero_slope_min_at_fmax_max` = both values, max over all cases — combo77 is the max). 95 legacy-understated / 92 legacy-zero cases and 601/608 joint feasibility (7 failures, all permanent g=0.014) all present in `stage2_checks.json` and in the TSV rows I spot-read. Uniform example (f=0.10, p_bg=0.35, c=0.005) is jointly feasible 608/608 with the asserted composition/diversity/β ranges; the f=0 degenerate-labeling concern is handled by `const_max_at_zero_copying` being a where-the-max-is-attained flag, not a feasibility claim.

### Item 2 — Scaled-neutral continuous LP ✅

- **`_scaled_neutral_max_lp` is correct.** Substituting `t=1/(1-f)`, `Z=s` makes all conservative independent-corner constraints linear in `(t, Z)`; I verified each row against the ratio bound by hand (upper: `t*(prod_hi−B·Tlo) + s·bg0·(bbg+berr−B) ≤ prod_hi−B·Tlo`; lower and T-cap analogous). The active-set scheme (1/8 subsample → add worst violators → optional full 4001-row solve) plus the `_eval_scaled_neutral_example` shrink-verification loop closes the LP-vs-evaluation-envelope consistency gap that produced the old 506/154 numbers; dense max violation is 8.2e-10 < 1e-8.
- **combo55:** `s_max = 0.018003957334` at `f = 0.405093207338`, strictly above the auditor's feasible point (0.01799 @ 0.405089); `validation.py` independently re-derives the envelopes from `stage2_stationary.tsv` splines, replays direct feasibility at the reported point, and solves a fresh full dense LP matching to <1e-5 (`all_validations_passed: true`, 98 checks). 380 positive / 122 at s=0.01 / 0 at s=1, and the 506/154 explanation (61-point grid + narrower same-corner profile inconsistent with the evaluation envelope) are in `stage2_checks.json` and documented in both `docs/biological-plateau-stage2.md` and README.

### Item 3 — Empirical GC provenance / correction-sign prose ✅

- `stage2_empirical_gc_provenance.json` now keys raw `target_cols` ratios as `raw_target_cols_over_genome_*` (0.4812/0.7157/0.9999) with no `aligned_core_*` label on raw ratios; the valid core denominators (Aegotheles 991,624,786 / 991,990,865) remain separately in the core audit. README, docs and the `audited_empirical_gc_vs_diversity` row in `stage2_denominator_assumptions.tsv` consistently describe the raw target_cols as mislabeled-not-core.
- Baseline correction-sign prose: `validation.py` allows exactly the two sw_g0.05 shifts (1 point each in half/full) via `allowed_shift`, matching the documented corrected-solver explanation; all other reference scenarios must match Stage 1 counts exactly.

### Docs, README, validation, scope

- `docs/biological-plateau-stage2.md` and README are internally consistent with `stage2_checks.json`/`stage2_validation.json` (98 checks, all passing; classification counts 343/168/97, coupling table, 111 @ 1000×, β_hi = 0.14235). The docs correctly frame the mixture conclusions as conditional/matched-denominator and note the 7.209-orders census-span audit finding without altering the manuscript.

---

## VERDICT: **APPROVE**

**Non-blocking notes:**

1. **Internal count discrepancy in the empirical audit (80 vs 82).** `stage2_empirical_gc_provenance.json` → `core_denominator_audit.benchmark_pi_core_outside_directional_pi_snv_range` = **80**, while `stage2_empirical_denominator_summary.json` → `counts.benchmark_pi_core_outside_exact_pair_directional_pisnv_range` = **82** (the value used by checks.py, README, and docs, both directly under `figure_data_matched: 82`). If these are intentionally different metrics (e.g. different denominator-availability subsets), a one-line disambiguation would prevent a future auditor from reading it as a contradiction.
2. **Git-scope verification limit.** With read-only file access I could not run `git show --stat 1da66e8` to independently confirm that no `manuscript/`, main, or release files changed; the "no manuscript/supplement/release changes" claim is consistent with the docs' own statement but was not machine-verified here. A `git diff --stat` against the pre-commit SHA would close this.
3. **Dead code in `case_mixture`** (`mixture.py`): the `for ff in (fl, fh): ... pass` endpoint loop in the `pbg_samples` block is a no-op leftover; harmless.
