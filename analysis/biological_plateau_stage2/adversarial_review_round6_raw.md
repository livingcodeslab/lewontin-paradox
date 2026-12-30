**REJECT** — one blocking defect; all other corrections verified.

## Blocking defect

**`docs/biological-plateau-stage2.md` — constant-background M_eff formula still uses T_hi (the uncorrected form).** In the "Full-interval background constraints" section the report states:

> `M_eff=max(0, max_x[prod_hi - 0.1*T_lo], max_x[-prod_lo - 0.1*T_hi])`

The code (`mixture.py`: `case_mixture` M_eff, `_const_background_profile` M_eff_ind, `_lp_const_background`, and the `_scaled_neutral_max_lp` row `l_lo_a = -(prod_lo + B * a["Tlo"])`) uses **T_lo** in *both* terms — which is correct: the binding corner of `N + B*T >= 0` is `N=prod_lo, T=Tlo`, so `-prod_lo - 0.1*T_hi` understates the minimum background diversity (non-conservative). The report thus (a) misstates the audited inequality in the exact form the auditor flagged, and (b) contradicts its own scaled-neutral paragraph ("the negative-numerator lower bound must not use T_hi"). The reported number `0.01467063` is from the corrected code, so the fix is to change `T_hi` to `T_lo` in that formula.

## Verified (non-blocking)

1. **Scaled-neutral feasibility (item 1) — verified.**
   - `_scaled_neutral_max_lp` clamps `f_opt` into `[f_lo0, f_hi0]`; `_eval_scaled_neutral_example` uses `1e-12` composition/T/slope tolerances; the shrink loop now re-evaluates a valid clamped point. The prior "126 false negatives" failure mode is structurally eliminated.
   - `stage2_checks.json` / `stage2_validation.json`: 506 positive / 154 at s≥0.01, 102 with none, `all_checks_passed=true`, 106 validation checks, dense max violation 3.5e-18.
   - combo 7: audit TSV row `7 permanent_g0.014` = s 0.0196944978407 at f 0.458430047964; checks assert the auditor's point (f=.45842, s=.01968) directly feasible.
   - combo 55: checks assert s 0.018003957334 at f 0.405093207338 (> auditor's 0.01799) and direct feasibility of the reported point.
   - `stage2_scaled_neutral_audit.tsv`: 608 rows, all sampled rows status_match=True, `reported_point_direct_feasible=True`; validation.py reconstructs every row across the 4001-point dense grid with independent full LPs — 0 status disagreements.

2. **Lower-slope T_lo fix (item 2) — verified in mixture.py** (all four analytic M_eff terms and LP rows use `a["Tlo"]`; evaluator checks all four corners). Note: the one-off combo55 LP cross-check in `validation.py` uses `Thi55` in the lower row, but as the weaker constraint it provides a valid upper bound on the conservative max, and the reported point passes the independent four-corner direct evaluation — non-blocking.

3. **Correction-sign prose (item 3) — verified.** The report explicitly acknowledges one shifted point in each of `sw_g0.05_half` and `sw_g0.05_full` (aggregate 11,398 vs 11,400 below-controlled), matching `validation.py`'s `allowed_shift` logic and checks.py's 11,398/15,962 totals.

4. **Report/README/figures consistency — verified.** Both documents state 506/154 (and the "126/380, 32/122" regression), 343/168/97, 601/608 constant-background, and the endpoint-roundoff correction; the regenerated `fig_stage2_mixture.png` panel C subtitle reads "506/608 feasible (s>0); 102 omitted", confirming regeneration from corrected data. (I could not locate `research/plateau-dialectic-2026-12/` at the expected path — presumably archived elsewhere; flagging for completeness.)
