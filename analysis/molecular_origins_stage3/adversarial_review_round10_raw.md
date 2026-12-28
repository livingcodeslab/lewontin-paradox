I have now verified everything needed. Compiling the final review:

**Cross-checks performed (doc §1, §3, §4, §5, §7 vs `stage3_metrics.json`, `stage3_predictions.tsv`, `stage3_suppression_budget.tsv`, discoveries file):**

- **Headline suppression**: 0.482% direct (0.0048159, Nc=1e4), 2.67% saturating (0.026746, Nc=1e8), bootstrap upper max 9.44% (sat 1e8 hi = 0.094435) — all match. Neutral-relative ranges 0.35–62.2% / −1.21–62.5% match metrics min/max.
- **Budget**: level 14 pts `1e4–1.778e7`, elasticity 13 pts `1e10–1e13`, zero simultaneous, upper-95 level 14, interval-criterion 13 direct/12 saturating, level requirement max 96.72%, required profile 0 / 0.874 (1e5) / 0.983 (1e6) / 0.9992 (1e8) / peak 0.99984183 near 5.62e9 / 0.99971 (1e13), slope-at-S0 at 1e6 = 0.781/0.796, gap max 0.99985/1.02718, β-relation residual 5.1e-6/5.3e-3 — all match exactly.
- **§4 table**: Nc=1e9 rows (neutral 0.533110/0.289; unlinked/linked direct 0.277268/0.277219, 0.018%; saturating 0.277442/0.275693, 0.630%) and Nc=1e13 rows (0.501054/0.501053, 0.501174/0.501172, β 8.1e-5/1.1e-4/2.7e-5, suppressions 0.0001%/0.0004%) — all match TSV to quoted precision. Nc=1e6/1e8/1e10 prose values match the budget TSV.
- **§3 simulation/validation**: M_sim 1000–1.87e8, μ′≤4.94e-5, s′≤0.030, r′≤0.0042; validation +3.12%/+1.74%/10.7%/z 5.8 (111 rows); spline residuals 24.3/28.8/29.8/37.0; convergence |z| 3.06, 7/10 within 2SE; deterministic limits 0.501094234/0.501214407 vs finite-grid 0.501053/0.501172 — all match.
- **Round-9 note derivability claim**: verified directly — unlinked_direct 1e8 sim 0.0591210 vs exact 0.0567925 = **+4.10%** ✓; unlinked_saturating 0.0619966 vs 0.0570197 = **+8.73%** ✓; at Nc=1e13, unlinked discrepancies 2.9e-5 and 2.2e-5 relative (both < 0.001%) ✓.
- **Five round-9 notes** (honest finite-range precision statement, TSV-derivation pointer, deterministic-limit vs finite-grid distinctness, bootstrap conditional-on-residual-bias caveat, 13/12 interval-criterion distinction) are all present in the text, mutually consistent, and introduce no contradiction with the qualified conclusion or the data.

One residual nit, flagged non-blocking: §4 quotes the direct suppression-vs-unlinked point-estimate range as "−0.003% to +0.482%", but the actual minimum is −2.26e-5 = −0.00226%, which rounds to −0.002%. The slip is 0.0007 pp on a near-zero endpoint, the surrounding text already states bootstrap bands include zero at many points, and no conclusion, budget number, or qualifying-range logic depends on it.

## Verdict: APPROVE

All load-bearing numbers match `stage3_metrics.json`, `stage3_predictions.tsv`, and `stage3_suppression_budget.tsv` to the precision quoted; the five non-blocking round-9 notes are addressed without introducing contradictions; the zero-simultaneous-points conclusion and the 71–97% vs ≤9.44% suppression gap are unchanged; no new blocker exists. The single −0.003% vs −0.002% rounding nit in §4 is cosmetic and may be fixed at the authors' convenience (e.g., "−0.002% to +0.482%").
