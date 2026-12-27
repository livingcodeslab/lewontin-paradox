# Stage 2 writing-worker review

- Assigned writing-worker model: `lunaroute/glm-5.3` (fallback per goal objective; `pi --list-models glm` lists `lunaroute/glm-5.3` and no `zai/glm-5.4`)
- Invocation: `pi --provider lunaroute --model glm-5.3 --thinking minimal --print --no-session --tools read --approve ...`
- Timestamp UTC: 2026-12-27T00:23:22.788814Z
- Scope: read-only factual/claim-boundary review of `docs/plateau-level-matched-stage2.md` against frozen `stage2_design.json` and Stage 2 outputs.
- Result: writing worker identified three stale numeric ranges; all were corrected in the report and discovery note; the final reviewed numbers now match outputs.

## Worker response

Verified report numbers against the provided outputs and protocol. Remaining factual inconsistencies, all in `docs/plateau-level-matched-stage2.md`:

- **Stale power range at true beta=0.75 (joint rule).** Report says "0.5065--0.9805". `stage2_simulation_validation.tsv` gives joint rejection rates at true beta=0.75 of 0.504--0.9785 (min 0.504, legacy/stage1_proxy/`Nc>=1e10`; max 0.9785, current/zero/`Nc>=1e9`). Both endpoints are wrong.
- **"1.000 at true beta=0.25" overstates.** At true beta=0.25 the joint reject-beta1 rates are 0.999 and 0.9995 for `Nc>=1e10` zero-mode (legacy/current), not 1.000. Should read 0.999--1.000 (or "≈1.000").
- **Stale marginal false-rejection range at true beta=1.** Report says "3.8--5.8%"; across the eight true-beta=1 calibration cells the per-statistic rates span 0.0405--0.0575, i.e. 4.05--5.75%. The 3.8% lower bound does not match any validation row in the current file.

All other checked numbers reconcile: 7,056 scenario count; 155 compatible pairs all at beta=0; baseline counts 6/6/4/4 (`Nc>=1e10`) and zero (`Nc>=1e9`); contraction 2.475 / 298.84; residual rejection 0.686--0.713 (`Nc>=1e10`) and 1.000 (`Nc>=1e9`) at true beta=0.5; joint false-rejection 13.95--17.45% at true beta=1; max validation MCSE 0.01118; 56 validation rows; observed-statistics tables, PIC values, and mask differences match `stage2_phylogeny_sensitivity.tsv` and the region summary.
