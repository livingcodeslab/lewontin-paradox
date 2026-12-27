# Stage 3 writing-worker review

- Assigned writing-worker model: `lunaroute/glm-5.3` (fallback; `pi --list-models glm` lists lunaroute/glm-5.3, no zai/glm-5.4)
- Invocation: `pi --provider lunaroute --model glm-5.3 --thinking off --print --no-session --tools read --approve ...`
- Timestamp UTC: 2026-12-27T10:07:39.539758Z
- Scope: final read-only consistency and claim-boundary review of `docs/plateau-joint-calibration-stage3.md` against `stage3_protocol_amendment.json`, outputs, `stage3_validation.json`, and `checks.py` after restoring the frozen calibrated-rule comparison, correcting matched-innovation census sensitivity, fixing conjunction means, and qualifying supported-model interpretation.
- Result: NO ISSUES. Worker verified 81 pattern rows (33 conditional + 33 observed-level + 15 calibrated); calibrated frozen rows full cohort never empty and `n_full_empty=0`; faithful Stage 2 and exploratory frequencies; matched census seed 20270110 endpoint values and no endpoint compatibility reversals; conjunction two-mask averages; beta=1 tie at 0.0000; LOO fixed-candidate limitation; contrast tail-delta MCSE; absence of stale claims.

## Worker response

NO ISSUES. All material claims in `docs/plateau-joint-calibration-stage3.md` are consistent with the TSVs/JSON and `checks.py`, and claim boundaries are sound. What I verified:

**1. Calibrated-rule discrepancy (restored, frozen models)**
- `stage3_cohort_discrepancy.tsv` has exactly 81 pattern rows (33 conditional + 33 observed-level + 15 calibrated), matching `stage3_validation.json` (`n_pattern_rows: 81`).
- All 15 `stage3_calibrated_refined_grid` rows (5 frozen models × legacy/current/conjunction, 500 draws each) show `freq_pattern=0`, `n_full_empty=0`, blank/NaN nested means, and mean full-compatible pairs 72.902--121.882, matching the report's "never empty... 72.9--121.9". `checks.py` replays this rule and asserts `n_empty==0`, NaN nested means and `n_full_empty==0`.

**2. Faithful Stage 2 and exploratory frequencies**
- Frozen conditional conjunction 0.026 (13/500) and observed-level 0.024 (12/500) at β=0/0.5σ; legacy/current conditional 0.034/0.030; 0.004 both at β=0/σ_ref; 0.002 at β=0.10; 0 at β=0.25 and β=0/0.75σ_ref — all match TSV.
- Conditional mean pairs 4.8--9.5 full / 10.3--23.7 nested; observed-level 4.8--9.5 / 5.8--23.1 — match TSV.
- Exploratory supported-model frequencies 0.164 (82/500, β=0.075/σ=0.125), 0.296 (148/500, β=0.10/σ=0.10), 0.040, 0.108, 0.104, 0.182; observed-level counterparts 0.160/0.292 — all match TSV; `checks.py` asserts the 0.164/0.296 rows exactly.
- Report explicitly states the frozen five are **not** all unsupported/high-scatter, that discrepancy is heterogeneous across supported models ("common for some... rare for others"), and qualifies the 19/36 statement as "independent replay" (not derived from the TSV).

**3. Census sensitivity**
- All endpoint rows use seed 20270110 (checks assert `nunique()==1`); noise generated at each candidate's stated sigma; paired log-uniform seed 20279110 with digest `a908a90f...` verified by SHA-256 in checks.
- All 32 endpoint p_omni values in the report match the TSV to reported rounding (e.g., current-nested reference 0.0540/0.0525/0.0570/0.0540 all compatible; current-full reference 0.0190... all rejected; legacy-nested 0.1084/0.1114/0.1119; legacy-full 0.0345/0.0335/0.0350). No endpoint compatibility decision changes across scenarios; report says so and does not claim seven reversals. Old numbers .0595/.0170 absent. Paired slope ranges 0.0987--0.1042 (current full) and 0.0993--0.1047 (legacy full) match TSV quantiles.

**4. Conjunction, ties, LOO, contrast**
- Conjunction rows are two-mask averages (e.g., 4.812=(4.804+4.82)/2), not legacy copies; checks assert this.
- β=1 component p-values: TSV shows all five stats tied at 0.0000 (5 tied per group); report disclaims unique slope attribution.
- LOO: 13/56 flips (7/18 legacy full, 1/18 current full, 5/10 current nested, 0/10 legacy nested), all at β=0; influential species list matches; fixed-candidate limitation stated. Checks replay all 56 rows with component deltas.
- Contrast: 0.0462/0.0594 observed, p_two range 0.360--0.818, σ_ref 0.722/0.647; MCSE via tail delta method `min(1, 2*sqrt(tail(1-tail)/(B+1)))` matches checks and the amendment.

**5. No stale statements**
- No "calibrated scan removed", no "rare only for frozen five unsupported/high-scatter", no old census numbers, no seven-decision-change claim; the unfaithful scan is correctly described as superseded, and the 19/36 and exploratory-frequency claims are properly qualified as exploratory/independent replay.

Only trivially: `stage3_stat_contributions.tsv` β=0 component p-values (0.0155/0.0490/0.0035/0.0165 for `upper_edge_T`) and `stage3_validation.json` all-pass status also match the report. Sensitivity-grid aggregate claims (1,344 cells, 0.0005--0.8256 range, 0/224 β=1) are consistent with `n_sensitivity_rows: 1344` and checks' full replay, though the underlying sensitivity TSV was not part of this review scope.
