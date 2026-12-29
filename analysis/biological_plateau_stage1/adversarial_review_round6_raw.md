## Verdict: **APPROVE**

All three audit-driven repairs are correctly implemented and internally consistent across code, generated tables, prose, and the discovery note. I found no blocking defects. Details of verification, then non-blocking notes.

### Repair 1 — P2 mutation-only vs copying-plus-mutation (VERIFIED)

- **Null A** (symmetric eta=0, p=0.5, T=0.75, fails composition/p*): present in `context.py` P2 estimand, `stage1_testable_predictions.tsv` P2, docs, README, design.json, discovery note. ✓
- **Null B** (eta=2p*−1=0.997809 at p*=0.998905, T=0.501094>cap): `stage1_matched_alternatives.tsv` row `mutation_only_matching_baseline_p` has eta=0.99780913219, T=0.50109423393 — exact match. Reproduced everywhere. ✓
- **Observed-GC mutation-only**: eta=2p−1 = −0.228/−0.086 at 0.386/0.457 (arithmetic verified), T=0.5+p(1−p) = 0.737004/0.748151 (matches "0.737–0.748"), midpoint eta=−0.157, T=0.74383775 (docs "0.743838" — correct rounding). Rows `mutation_only_observed_gc_low/mid/high` are admissible=True, T_le_cap=False. ✓
- **eta grid −551.06..−35.17** (actual −551.05828112..−35.1696) is everywhere labeled as requiring retained calibrated copying: docs ("distinct... must not be assigned to mutation-only nulls"), README ("P3 only, not mutation-only"), design.json ("requires retaining copying (P3) and is NOT mutation-only"), discovery note, P2 estimand, plan_quantitative_checks note. The `copying_plus_opposing_mutation_observed_gc` row (eta=−222.51, admissible=False) is structurally separate from the mutation-only rows. `checks.py`/`validation.py` assert the TSV values (eta=2p−1, T=0.5+p(1−p), admissible flags) and the "NOT mutation-only" strings. No leak of the grid range into any mutation-only context found. ✓

### Repair 2 — P1 falsification rules (VERIFIED)

- No pooled |b_site|<0.005 rejection anywhere: `checks.py` asserts `"0.005" not in p1.decision_threshold` and `"|b_site|<0.005" not in docs`; the generated P1 decision_threshold contains no such rule (only the explicit negation "no arbitrary pooled-average rejection threshold"). ✓
- Persistent site/orientation heterogeneity vs event-wise cancellation are cleanly distinguished in the P1 decision_threshold, plan, docs, README, discovery: opposite signs across strata with lower 95% bound ≥0.013510 per stratum = persistent heterogeneity, site-stratified model, **does not reject** the mechanism; b_event=(b_+ + b_-)/2=0 at the same event/site with adequately powered upper bound |b_event|<g_cap predicts high-census T~0.501094. Matches your specification exactly. ✓
- Uniform-bias rejection requires adequately powered upper bound |b_site|<0.013510 **in both orientations/site strata**. ✓
- Numbers consistent everywhere: g_cap=0.0135100131929, T(0.0131)=0.016869>cap, pilot n=30 bound 0.1611, n=300 0.0490, n=3778 min-precision power 1.30% (0.0129802), power designs 7430/29, 11738/69, 14858/100 — identical in `stage1_p1_power.tsv`, `stage1_metrics.json`, predictions TSV, docs, README, design.json, discovery note. ✓

### Repair 3 — P4 conditional exposure logic (VERIFIED)

- Zero-switch minimum N≥−ln(.05)/lambda_max is stated **only** for zero-switch upper-bound/compatibility claims; P4 sampling rule ("For lambda compatibility from ZERO observed switches"), decision_threshold ("applies ONLY to zero-switch upper-bound/compatibility claims, never to lower-bound exclusion when switches are observed"), plan note, docs, README, design.json, discovery all agree. ✓
- Poisson lower bound verified independently: chi2.ppf(0.05,2)=0.10258659 → 0.5·that/1e4 = 5.1293294e-6, matching your 5.129e-6; ratio to largest cap 2.6106195915e-8 = 196.479 ("~196×"). Present in `stage1_persistence_power.tsv` (all `single_switch_N1e4_exceeds_cap`=True), metrics, and all prose. ✓
- Exposure numbers: 1.1475e8 (grid_g0.178_max: 114751773.2), 6.7347e8 (baseline_g0.05_root: 673467283.3), 1.5447e10 (grid_g0.05_min: 15447011024.2); 1e4 zero-switch upper bound 0.000299573≈3.0e-4. All consistent. ✓
- Decision direction harmonized: lower>lambda_max establishes excessive switching and excludes compatibility with the proposed low-plateau mechanism (never "excludes excessive switching" — the negations use "exclusion of", so the `checks.py` substring guards genuinely pass); upper<lambda_max supports compatibility; CI coverage or insufficient zero-switch N → unresolved. ✓

### Cross-artifact hunt — no remaining contradictions found

`checks.py`/`validation.py` additionally assert cross-artifact string consistency (docs/README/design/discovery against generated tables), and I confirmed the generated TSVs and JSONs match the asserted values. The mutation-only analytic identity T=1/2+p(1−p)≥1/2 is asserted both in `validation.py` and formalized in Lean, consistent with Null B failing.

### Non-blocking notes

1. `checks.py` asserts `p1_m_80 == 69` and `p1_m_90 == 100` but never asserts the 50%-power imbalance `p1_m_50 == 29`, even though it appears in tables/prose. Minor guard gap.
2. `validation.py` contains an awkward conditional-expression assert (`assert abs(...) < 1e-12 if "max_possible_mean_deficit" in cm else ...`) — functional (the key exists) but fragile style.
3. README uses log-shorthand "Nc≤10.0 / Nc≤10.5" for the correction-sign spans while docs write "10^10 / 10^10.5" — same meaning, inconsistent typography only.
4. Predictions TSV rounds exposure minimums as "~1.15e8/1.54e10" while docs say "1.1475e8/1.5447e10" — consistent, just different precision.
5. `stage1_p1_power.tsv` `can_exclude_at_balance` for pilot_30/300 uses the -1 sentinel in `max_abs_imbalance_accepted`; cosmetic.

No file modifications were made.
