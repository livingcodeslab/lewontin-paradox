**APPROVE**

All requested verification points confirmed against the actual files and artifacts:

1. **Constant-background M_eff formula** — docs (`biological-plateau-stage2.md`) state `M_eff=max(0, max_x[prod_hi - 0.1*T_lo], max_x[-prod_lo - 0.1*T_lo])`, using `T_lo` in **both** terms. This exactly matches `mixture.py` in all three sites (`_const_background_profile`, `_lp_const_background`, `case_mixture`): `prod_hi - BETA_CAP*a["Tlo"]` and `-prod_lo - BETA_CAP*a["Tlo"]`. The math is correct: requiring `N_c ≥ -B·T_c` at every corner binds at the smallest `T_c`, i.e. `T_lo`; using `T_hi` would understate the minimum.

2. **validation.py combo55 one-off LP** — lower row is `np.column_stack([-(pl55 + BETA_CAP*Tlo55), ...])` with rhs `-(pl55 + BETA_CAP*Tlo55)`; both use `Tlo55`. The all-608 audit loop likewise uses `-(pl0 + BETA_CAP*a0["Tlo"])`. `stage2_validation.json` shows `all_validations_passed: true, n_checks: 106`; `stage2_checks.json` shows `all_checks_passed: true` with checks.py's 106-check assertion satisfied.

3. **Consistency of scaled-neutral numbers** —
   - 506 positive / 154 at s≥0.01 / 102 infeasible (608−506) consistent across docs, checks.py assertions, and checks.json.
   - combo55: docs `s=0.01800396, f=0.4050932` vs checks.py/asserted `0.018003957334 / 0.405093207338` ✓ (rounds correctly); combo7: `0.01969450 / 0.4584300` vs `0.0196944978407 / 0.458430047964` ✓. Both exceed the auditor's points (0.01799, 0.01968) as claimed.
   - `stage2_scaled_neutral_audit.tsv` has exactly 608 data rows, `status_match` and `reported_point_direct_feasible` true in every row; max `|s_max_difference|` is 1.17235e-08 (row combo 13), matching the docs' "1.17e-8" and within the 1e-6 check bound.
   - Lower-slope `T_lo` correction present in `mixture.py` (`l_lo_a = -(prod_lo + B*a["Tlo"])`), in the docs prose ("must not use `T_hi`"), and in the corner-enumeration evaluators (`_eval_scaled_neutral_example`, `eval_row` divide by both `T_lo` and `T_hi`, so all four corners are checked).
   - Suppression factor range 50.7756–31390.47, median 130.145 ("130.15" in docs) consistent.

4. **Baseline correction-sign prose** — docs' 11,398 below-controlled / 15,962 unresolved (vs Stage 1's 11,400/15,960, one point each in `sw_g0.05_half`/`sw_g0.05_full`) is exactly what validation.py encodes (`allowed_shift = {sw_g0.05_half: 1, sw_g0.05_full: 1}`) and checks.py asserts (11398/0/15962, 410 cases with ≥1 below point). The later "114 high-census points" sentence is a gross one-directional count relative to the old extrapolation and does not contradict the net −2 aggregate.

Non-blocking notes (no action required):
- The docs' "maximum absolute `s_max` difference `1.17e-8`" sits comfortably inside the asserted `<1e-6` / relative `<1e-5` validation bounds; three rows (13, 22, 89) show differences in the 1e-9–1.2e-8 range, all LP-solver noise, no status flips.
- In `mixture.py` `main()`, the `stage2_denominator_audit.tsv` `fl` is computed twice (first with `pc_hi`, then overwritten with the correct `pc_lo`-based value); dead first assignment is harmless but could be deleted for clarity.
