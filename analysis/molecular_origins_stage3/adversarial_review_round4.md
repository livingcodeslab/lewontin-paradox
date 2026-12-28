# Stage 3 adversarial review round4: REVISE

Reviewer: lunaroute/glm-5.3 (thinking low, read-only; ephemeral session).

Raw output: `adversarial_review_round4_raw.md`.

**REVISE** — one concrete contradiction remains, introduced by the value update.

## Blocking item

**`docs/molecular-origins-stage3.md`, §1** still carries the superseded values:

> "the minimum total diversity attainable under the elasticity constraint is `0.4519` (saturating; `0.4517` direct)"

This contradicts:
- `stage3_metrics.json`: `min_total_under_elasticity` = `0.4510658` (saturating) / `0.4509604` (direct);
- the same document's §4, which correctly reads `0.4511` saturating (`0.4510` direct);
- the discovery note (`.pi/.../discoveries/stage-3.md`), which also reads `0.4511` / `0.4510`.

The §1 sentence is the single stale instance of the old 0.4519/0.4517 numbers. Fix: update §1 to `0.4511` (saturating; `0.4510` direct). No other text, table, check, or artifact references the old values.

## Everything else confirmed clean

- **Change 1 (`model.py` `required_B_for_level` fallback):** correct. At `lo=-40` (B≈4e-18), `T→0` so `f(lo)<0` for any positive target; the `> 0.0` fallback guards underflow only. The brentq bracket `[lo, 0]` with `f(lo)<0, f(0)=T(1)-target>0` is well-posed, and `checks.py` independently re-roots all 8 representative rows via its own `indep_s_eff_base`/`indep_focus` path (assert tolerance `2e-7` relative) — consistent.
- **Change 2 (`checks.py`):** the dead `independent_closure` call is gone; the level-root verification now evaluates the closure independently at `M_eff=B·M` directly. No assertion was lost — `independent_closure` is still exercised on all 90 linked rows in the pointwise-evaluator block, so coverage is unchanged.
- **Change 3 (`run.py` elasticity intervals):** the brentq-crossing construction is sound — crossings of `β_total−0.1` are found continuously, intervals are classified by midpoint feasibility, and `min_T_elastic` is evaluated at the lower endpoint plus interior guard points (with `T` increasing in `B`, the lower endpoint is the correct minimizer). The overlap test (`a0 ≤ logBlev`) is the right continuous criterion. `checks.py` asserts `min_total_under_elasticity > 0.4`, `min_beta_under_level > 0.5`, and `continuous_B_overlap_any is False` — all pass with the new values.
- **Sanitized JSON:** no NaN/Infinity literals in `stage3_metrics.json`; `B_max_if_any: null` with empty `Nc_range_if_any` is valid JSON and consistent with `n_simultaneous: 0`; `checks.py` consumes only the count fields, so no parsing hazard.
- **Cross-document consistency otherwise:** §1 min-elasticity (0.5769/0.5772), §4 table, sensitivity numbers, suppression percentages (0.0907%/0.0836%), B values (0.998947/0.999038), validation JSON errors (5.13e-13, 3.48e-12, 2.79e-15, 1.86e-4), and the discovery note all agree with the regenerated artifacts and with each other.

After the one-sentence fix in §1, this would be APPROVE.
