# Stage 3 writing-worker review

- Assigned writing-worker model: `lunaroute/glm-5.3` (fallback; `pi --list-models glm` lists lunaroute/glm-5.3, no zai/glm-5.4)
- Invocation: `pi --provider lunaroute --model glm-5.3 --thinking off --print --no-session --tools read --approve ...`
- Timestamp UTC: 2026-12-27T10:24:10.770802Z
- Scope: final read-only consistency review of `docs/plateau-joint-calibration-stage3.md`, `stage3_protocol_amendment.json`, outputs, `stage3_validation.json`, and `checks.py` after correcting shared both-mask empty counts, observed-level calibration notes, `is_min_p` tie flags, and qualifying the beta=1 tie beyond reference scatter.
- Result: NO ISSUES. Worker verified shared both-mask counts 15/150 (not 35/370), frozen calibrated zero empty, observed-level/conditional note distinction, all 20 tied beta=1 reference rows marked `is_min_p=True`, 83/9/4 free-scatter beta=1 tie distribution (13/96 three-or-four), and consistency of all report frequencies and validation gates.

## Worker response

**NO ISSUES**

Verification list:

1. **Both-mask conjunction counts (stage3_cohort_discrepancy.tsv):**
   - Conditional/observed beta=0 half-reference conjunction: `n_full_empty=15` (per-mask rows are 18 and 17, sum 35 — conjunction is the shared count, not the sum) ✓
   - Exploratory beta=0.1/sigma=0.1 conjunction: `n_full_empty=150` (per-mask 184+186=370; shared count used) ✓
   - All `stage3_calibrated_refined_grid` frozen rows: `n_full_empty=0`, notes state full cohort never empty / nested scan moot ✓
   - Observed-level rows note "observed-level nested calibration audit replay"; conditional rows note "conditional nested calibration" — correctly distinguished in all 60 stage2-grid rows ✓
   - checks.py independently replays the shared conjunction: `n_empty = sum((~any_f["legacy_primary"]) & (~any_f["current_paf_matched"]))`, and explicitly asserts `n_full_empty == 15` (beta=0, 0.5×) and `== 150` (beta=0.1, sigma=0.1); note distinctions asserted per rule ("observed-level" present/"conditional" absent and vice versa) ✓

2. **is_min_p tie handling (stage3_stat_contributions.tsv):** all five beta=1 reference rows are `is_min_p=True` in each of the 4 groups (20 True total, `n_stats_tied_at_min_p=5`, all five names in `tied_min_p_stats`); beta=0 has exactly 4 True (unique `upper_edge_T` per group, 1 tied). checks.py asserts `is_min_p == (p_two == group min)` for every row, so every tied statistic is flagged, not just the first ✓

3. **Tie qualification (report §Statistic contributions and conclusion #1):** reference-scatter five-way tie stated with all five flagged; across 96 free-scatter beta=1 cells the report gives 83 five / 9 four / 4 three (13/96 three-or-four), rejection "strong and joint", no unique slope attribution at reference. checks.py verifies exactly this distribution (`vc.get(5)==83 and vc.get(4)==9 and vc.get(3)==4` over the 96 beta=1 grid cells) ✓

4. **No stale claims; numbers match sources:**
   - Frozen-model frequencies: 0.026 (13/500) conditional and 0.024 (12/500) observed-level conjunction; legacy/current conditional 0.034/0.030; beta=0/ref 0.004 both rules; 0.10/ref 0.002; 0.25/ref 0; 0/0.75σ_ref 0 — all match TSV ✓
   - Mean compatible pairs: conditional 4.8–9.5 full / 10.3–23.7 nested; observed-level 4.8–9.5 full / 5.8–23.1 nested; calibrated 72.9–121.9 with n_full_empty=0 — match TSV ✓
   - Exploratory frequencies 0.164 (82/500), 0.296 (148/500), 0.040, 0.108, 0.104, 0.182; observed-level counterparts 0.160 and 0.292 — match TSV conjunction rows ✓
   - Beta=0 component p: 0.0155 / 0.0490 / 0.0035 / 0.0165 for upper_edge_T — match TSV ✓
   - stage3_validation.json: 1824 grid rows, 81 pattern rows, all 15 pass flags true ✓
   - Amendment JSON item 8 documents the summed-count bug (35→15, 370→150), mislabelled notes, is_min_p marking, and the 83/9/4 tie distribution, and matches the report and TSVs; items 1–7 match report sections ✓

The report, TSVs, JSON and checks.py are mutually consistent; the beta=1 tie claim is correctly qualified and no unsupported or stale claims remain.
