The figure shows all seven bars with complete, readable labels and no NA entries: "Copying baseline", "Mutation-only (match p*)", "Mutation-only (obs GC low)", "Mutation-only (obs GC mid)", "Mutation-only (obs GC high)", "Event-wise orientation", and "Neutral". The endpoint values are also confirmed: the observed-GC low bar sits at 0.737004 and the high bar at 0.748151. The dashed red cap line is at 0.01643.

## Adversarial review verdict: **APPROVE**

All three audit-driven repairs are correctly implemented, mutually consistent, and consistent with the prose, design JSON, README, discovery note, and executable assertions.

### Repair 1 — P1 subthreshold vs exact cancellation: **verified**
* **Numbers**: `g_cap=0.0135100131929`, `T_static(g=0.01)=0.021331061087363292 > cap`, `T_static(g=0)=0.5010942339296804`. These are reproduced in `stage1_context_metrics.json`, `stage1_plan_quantitative_checks.tsv` (row `P1_subthreshold_vs_cancellation`), the P1 `decision_threshold`, and all prose.
* **Wording**: The distinction is explicit everywhere: an upper bound `|b_event| < g_cap` "excludes the baseline threshold magnitude" but "does NOT establish exact cancellation or T~0.501094"; exact zero is required for the W/S-only limit. The absent-claim guards in `checks.py`/`validation.py` (`"predicts high-census T~0.501094" not in ...`) are present and correct.
* **Cross-artifact consistency**: identical wording/numbers across context.py, checks.py, validation.py, README.md, docs, stage1_design.json, and the discovery note.

### Repair 2 — matched-alternatives panel labels: **verified**
* `plot_stage1.R` recodes all eight alternatives; `is.finite()` filters the inadmissible `copying_plus_opposing_mutation_observed_gc` row (NaN `high_census_T`), leaving the required seven, including `mutation_only_observed_gc_low/mid/high`.
* Guards all present and correct: `stopifnot(nrow(altx) == 7`, `!anyNA(altx$alt_short)`, `all(table(altx$alt_short) > 0)`, endpoint checks `0.737004` / `0.748151` within 1e-5. TSV values match exactly (0.5 + p(1-p) at p=0.386 and 0.457).
* **Rendered PNG**: I visually confirmed the rendered figure contains all seven labeled bars (including the three observed-GC mutation-only endpoints) with no NA or empty labels, and endpoint bar positions match the expected values.

### Repair 3 — P2 parameter roles: **verified**
* `stage1_p2_parameter_roles.tsv` correctly separates: null A (`free_parameters="none"`, `fixed_parameters="eta=0; g=0 (no copying)"`, "no profiling of eta or g"), null B (`fixed_parameters="g=0 (no copying)"`, free "eta only" via `eta=2p-1`), copying alternative (g free with profile CI; eta fixed at mutation-spectrum estimate when available, joint profiling only if identifiable).
* P2 `uncertainty_procedure` prose matches exactly; no "joint profile over eta and g for each null" language exists anywhere (explicitly asserted in checks/validation).
* README, docs, design JSON ("parameter_roles"), discovery note all carry the same three-way specification.

### Remaining-contradiction hunt: **no blocking defects found**
* **P1 power table**: 3778 exact-balance bound 0.0135093 ≤ g_cap (0.0135100) but power only 1.30%; power designs 7430/11738/14858 with max-imbalance 29/69/100 — all consistent across TSV, metrics JSON, README, docs, design JSON, discovery note, and assertions.
* **P2 null values**: null B at p*=0.998905 gives eta=0.997809, T=0.501094; observed-GC eta=-0.228..-0.086 giving T=0.737004–0.748151 (midpoint 0.743838) — consistent everywhere; the copying-required eta grid (-551.06..-35.17) is consistently fenced off as P3-only.
* **P4 switching**: single-switch lower bound 5.129e-6, ratio 196.5x vs largest cap 2.61e-8; exposure minimum 1.1475e8 (largest) to 1.5447e10 (smallest) — all consistent, and the directional decision rule (upper<lambda_max supports compatibility; lower>lambda_max establishes excessive switching) is harmonized across all six artifacts including the plan row.
* **P5**: threshold 0.0005 < max possible mean deficit 0.003448 — consistent, and the infeasible 0.01 threshold is explicitly noted as removed.
* **Aggregate context**: 192/192 and 33/33 below cap with median pi_total 0.003202 (screened) / 0.006114 (target range) — consistent with the TSV and all prose.

### Non-blocking notes
1. `validation.py` contains a redundant ternary expression (`assert abs(maxdef - cm["max_possible_mean_deficit"]) < 1e-12 if ... else ...`) that evaluates identically in both branches; harmless but could be simplified.
2. `README.md` line "requires an inadmissible mutation-asymmetry parameters" has a minor grammatical slip ("an ... parameters").
3. In `plot_stage1.R`, `p2A` label uses the unicode en dash in "Observed GC 0.386–0.457", while other panels and prose use hyphens — cosmetic only.
4. The `min_precision_3778` row's `max_abs_imbalance_accepted` is 0 and `power_at_true_b_zero` 0.012980 — correct by design, but the `pilot_30` and `pilot_300` rows display power 0 and max_imbalance -1 as sentinel values; these are implementation details not surfaced in prose.

**Conclusion: APPROVE.** All three repairs are numerically correct, wording is unambiguous, assertions enforce the repairs, the rendered figure shows all seven labeled alternatives with correct endpoint values, and I found no remaining cross-artifact contradictions.
