## Adversarial Review — Stage 1 audit-driven repairs

I examined all eleven artifacts (`context.py`, `checks.py`, `validation.py`, `README.md`, `stage1_design.json`, the four TSVs, `docs/biological-plateau-stage1.md`, and the discovery note) and cross-checked every number and directional statement against the computed tables.

### Repair 1 — P2 two separate nulls + structural-only monotonicity: VERIFIED

- **Null A** (symmetric mutation, eta=0): consistently stated as p=0.5, T=0.75, fails p\*=0.998905 and observed GC — in `context.py` (P2 estimand: "TWO SEPARATE mutation-only nulls... (A)"), predictions TSV, plan TSV P2 note, README, docs, design JSON, discovery note. The T=0.75 value is analytically correct (T=1/2+p(1−p) at p=0.5).
- **Null B** (matched-p, eta=2p\*−1=0.997809): consistently stated as matching p\* only via near-unidirectional W→S mutation while still giving T=0.501094>cap. I checked arithmetically: p\*(1−p\*)=0.998905×0.001095≈0.0010938, so T=0.5010938 ✓. Nowhere is a single null required to satisfy both constraints; the predictions TSV explicitly says "Do not demand one null preserve symmetric mutation spectrum and match p\* simultaneously."
- **Static monotonicity is structural only**: `stage1_p2_static_monotonicity.tsv` has `check_scope=structural_monotonicity_only_not_joint_inference_validation` on all 4 rows; `checks.py` and `validation.py` both assert this set exactly; every prose surface says "structural only, NOT validation of joint inference"; and synthetic joint-likelihood recovery/coverage calibration is required before empirical use (predictions TSV uncertainty_procedure and decision_threshold, docs, README, design JSON). Max rel error 2.15e-14 matches the TSV (2.15105711021e-14). No elasticity-ratio conversion remains; `checks.py` even asserts `"P2_diversity_opportunity_conversion" not in plan_q.index`.

### Repair 2 — P1 minimum feasible precision vs adequate power: VERIFIED

`stage1_p1_power.tsv`:
- n=3778: bound 0.0135093030907 ≤ g_cap 0.0135100131929, power at true b=0 = 0.0129801689806 (1.30%) ✓ — the 1.30% is P(exact balance) under b=0, consistent.
- power50/80/90: n=7430/11738/14858, acceptance halfwidths 29/69/100, achieved power 0.5063/0.8005/0.9009 ✓.
- Pilot n=30 bound 0.16110733839 and n=300 bound 0.0489912452912 match all prose (0.1611/0.0490).

Every document explicitly separates the two: docs ("only the minimum feasible count conditional on an exact 1,889/1,889 split... not an adequately powered design... only 1.30%"), README, predictions TSV ("not an adequately powered design"), plan TSV note, design JSON, discovery note. `checks.py`/`validation.py` assert `p1map[3778] <= g_cap`, power 0.012980169±1e-6, and the 11738/14858 thresholds. **No document calls n=3778 adequately powered** — the claim is uniformly "minimum feasible precision, not power."

### Repair 3 — P4 directional rule harmonized: VERIFIED

I grepped all six surfaces (context.py P4 decision_threshold, plan TSV P4 note, README, docs, design JSON, discovery note). All state:
- lower 95% bound **>** lambda_max ⇒ establishes excessive switching and thereby **excludes compatibility with the proposed low-plateau mechanism** (explicitly "not an exclusion of excessive switching");
- upper 95% bound < lambda_max ⇒ **supports** switching compatibility, not exclusion;
- CI covering threshold or insufficient exposure ⇒ unresolved.

The g rule is likewise harmonized: upper |g| bound < g_cap rejects baseline mechanism; lower ≥ g_cap supports; coverage unresolved (predictions TSV, plan TSV, docs all agree). `checks.py` mechanically enforces this: asserts the "excludes compatibility" phrase present and the literal string `"excludes excessive switching"` absent from both the P4 prediction and the plan note — and the parenthetical "(not an exclusion of excessive switching)" does not trigger the forbidden substring. Exposure numbers (1.1475e8 / 6.7347e8 / 1.5447e10; 1e4-exposure zero-switch bound 3.0e-4) are consistent across all surfaces and asserted in code.

### Cross-artifact contradiction hunt

No blocking contradictions found. Numbers agree everywhere I checked: g_cap=0.0135100131929, T(0.0131)=0.016869>cap, eta grid −551.06 to −35.17 (all inadmissible), 192/192 and 33/33 aggregates, p\* range 0.993084–0.999558, null-B eta=0.997809, P5 threshold 0.0005 vs max deficit 0.003448, critical scales 157.15×–1397.29× with 5 status changes at 1000× and none at 0–100×.

## Verdict: **APPROVE**

### Non-blocking notes

1. **Discovery note section ordering**: "Fourth post-audit correction" appears before "Third post-audit correction" in `.pi/.../discoveries/stage-1.md`. Chronology is scrambled; content is correct.
2. **P1 power search restricted to even n**: `p1_find_n` iterates `range(100, 30000, 2)`, so "50% power requires n=7430" is exact only within the class of balanced even-n designs; odd-n designs (imbalance ≥1, different acceptance halfwidth) were not searched. This is fine given the estimand is framed conditional on exact balance, but the "requires" could be softened to "requires, among balanced designs."
3. **Plan TSV P4 threshold column semantics**: the `threshold` field holds the largest grid lambda rate (2.6106e-8) while the note discusses the largest *required exposure* (1.5447e10, for the smallest lambda). Consistent but slightly confusing column semantics.
4. `p1_design` returns `max_abs_imbalance_accepted = -1` for pilot rows where the at-balance bound already exceeds g_cap; a sentinel value in a released TSV (cosmetic only, and `checks.py`'s relevant assertions target only the powered rows).
