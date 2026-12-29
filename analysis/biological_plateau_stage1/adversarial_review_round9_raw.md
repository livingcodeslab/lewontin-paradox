## Verdict: **APPROVE**

All three scientific-reporting repairs and the README span fix are correctly implemented and mutually consistent across code, data artifacts, design JSON, docs, README, and the discovery note. No blocking defects found.

### Repair 1 — Coupling thresholds (exact vs sampled): VERIFIED
- `baseline.py` computes exact excluded→unresolved flip scales analytically (root-finding on the dense constraint ratios for excluded rows: `T_lower_above_cap`, `beta_lower_above_cap`, `beta_upper_below_neg_cap`) and separately scans the sampled grid `[0, 0.25, …, 1000, 1e4]` for `sampled_first_status_change_scale`. Supported rows get `kind="analytic_support_loss_scale"`; full-root rows get `"calculated_status_flip_scale"`; `ws_only` gets `"not_flipped_in_checked_range"`.
- `stage1_baseline_metrics.json`: `critical_scale` = 714.2400555135089 (sw_g0.05_full), 1494.2278428651439 (sw_g0.178_full); `sampled_first_status_change_scale` = 1000/10000 respectively; `critical_scale_note` and `coupling_assumption` explicitly say sampled values are "an upper bound, not a threshold".
- `stage1_coupling_critical_scale.tsv` carries both columns plus `kind` and `critical_constraint`, matching the JSON exactly.
- `validation.py` independently verifies the flip is excluded at scale×0.999 and unresolved at scale×1.001, and that sampled values are 1000/10000. `checks.py` re-asserts all of this including the "not a threshold" note. Internal consistency holds (e.g. permanent_g0.178 critical 755.79 < sampled 1000; sw_g0.05_half critical 927.13 < sampled 1000).
- Docs, README, design JSON, and discovery all state 714.240×/1494.228× as exact calculated flip scales with 1000×/10000× as sampled upper bounds only.

### Repair 2 — P1 acceptance rule (half-deviation): VERIFIED
- `context.py` `p1_design` computes `max_abs_half_deviation_accepted` (d_max) and writes `max_abs_count_difference_accepted = 2*m`; the `acceptance_statistic` string states the equivalence explicitly.
- `stage1_p1_power.tsv`: power80 row n=11738, d_max=69, count difference=138, power 0.8005; power90 n=14858, d_max=100/200, power 0.9009; power50 n=7430, d_max=29/58; min_precision_3778 has d_max=0 (exact balance only, power 1.298%) — internally coherent.
- The 47.58% misread figure is computed in code (`p1_power80_if_countdiff_69 = binom.cdf(c80+34,…)-binom.cdf(c80-35,…) = 0.47578991422799355`), asserted in both `checks.py` and `validation.py` (independently recomputed in validation.py), and stated in docs, README, design JSON, and discovery.
- `checks.py` asserts `|n_G-n_C|<=138`, d_max=69, power ≥0.8 at 11738, etc.

### Repair 3 — P4 switching range scope: VERIFIED
- `stage1_persistence_power.tsv` includes the `baseline_g0.014_root` row: λ=5.86461373863e-11, required exposures 5.1081493292.9e10 (≈5.11e10), matching `−ln(0.05)/λ`.
- The grid rows (g=.05 min/max 1.94e-10/6.33e-9; g=.178 min/max 1.37e-9/2.61e-8) confirm ~1.9e-10..2.6e-8 covers only g=.05/.178.
- `context.py` predictions/plan_q, `checks.py`, `validation.py` (asserts λ_g0.014 = 5.864613738632164e-11 to <1e-20 and exposures 51081493292.9), docs, README, design JSON, and discovery all carry the "applies only to the two switching-grid magnitudes g=.05 and g=.178; baseline g=.014 root 5.8646e-11 outside range, ~5.11e10 exposures (consistent with Stage 6)" qualification. The Stage 6 consistency is genuine (validation.py checks `m.lambda_max(0.014)` against `s6.lambda_max` with <1e-10 relative diff).

### Repair 4 — README correction-sign spans: VERIFIED
README reads "Nc≤10^8.05 (permanent g=.014), Nc≤10^10 (half-root switching), Nc≤10^10.5 (full-root switching)" — no "10.0/10.5" forms; docs ("Nc ≤ 10^10 for the two half-root switching scenarios, Nc ≤ 10^10.5 for the two full-root") and discovery agree; `validation.py` asserts `"Nc≤10^10" in readme_txt`.

### Non-blocking notes
1. **README P4 phrasing**: "requires >=1.1475e8 exposures for largest lambda_max and 1.5447e10 for smallest (grid range only…)" could be misread as the global maximum exposure; the true global max (5.11e10, baseline g=.014 root) is given in the immediately following clause. Docs phrase it more carefully ("Largest zero-switch exposure requirement … is for baseline g=.014 root"). Cosmetic only.
2. **min_precision_3778 row** encodes d_max=0 (only exact 1889/1889 balance accepted), which is the intended meaning of "conditional on exact balance" but a bare "0" in the TSV could surprise a reader without the acceptance_statistic column; the column is present, so acceptable.
3. `checks.py`/`validation.py` contain a slightly awkward `assert X if cond else Y` ternary in the maxdef check (works correctly since the ternary yields the boolean), and validation.py duplicates many checks.py assertions — redundancy is a feature here (independent verification), not a defect.
4. The heavy reliance on string-matching assertions over prose (docs/README/design/discovery) is brittle to future rewording, but it is exactly what enforces the cross-artifact consistency this audit demanded; it is currently green and appropriate for the stage.

No contradictions found among `baseline.py`, `context.py`, `robustness.py` (as exercised via assertions), `checks.py`, `validation.py`, `README.md`, `stage1_design.json`, the TSVs/JSONs, docs, and the discovery note on any of the four audited points.
