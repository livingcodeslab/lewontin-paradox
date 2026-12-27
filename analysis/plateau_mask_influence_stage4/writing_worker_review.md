# Stage 4 writing-worker review

- Assigned writing-worker model: `lunaroute/glm-5.3` (fallback; `pi --list-models glm` lists lunaroute/glm-5.3, no zai/glm-5.4)
- Invocation: `pi --provider lunaroute --model glm-5.3 --thinking off --print --no-session --tools read --approve ...`
- Timestamp UTC: 2026-12-27T11:51:48.955294Z
- Scope: final read-only consistency and claim-boundary review of `docs/plateau-mask-influence-stage4.md` after supplemental full-grid boundary confirmation and separate fixed-reference/free-scatter attribution.
- Result: NO ISSUES after verifying 2,749 confirmation rows/395 conflicts, all 40 conflicted datasets, 28/28 simulation-limited deletion comparisons, 0 robust/0 no-key, 13/27/16 region-aware reconciliation, nested legacy/current fixed H_localized versus free-scatter simulation-limited attribution, 63 substitution conflicts, 32 attribution paths, 0/144 obsvar flips, inclusive 359/360 validation with one genuine failure, all tier-2 priority ordering, tie diagnostics and strict repository/clean hash-path checks.

## Worker response

NO ISSUES.

All numeric and methodological claims in `docs/plateau-mask-influence-stage4.md` verified against the Stage 4 output files; no material inconsistencies or unsupported claims found. Summary of what was checked:

1. **Supplemental confirmation** — 2,749 rows / 395 conflicts / 2,245 boundary-window cells / 1,804 key-beta rows confirmed in `stage4_boundary_confirmation_summary.json` and `stage4_validation.json`; all 40 datasets listed in `conflict_datasets`; 840 = 40×7×3 reference key-beta cells arithmetically consistent; every deletion design's free-scatter conflict counts in `stage4_deletion_stability.tsv` span 5–29; the current-full σ=0.275 sole beta 0.075 at p=0.050475 with a fixed-compatible conflict flag appears in `stage4_mask_common_absolute.tsv` (0.022494 confirmation value is replayed and asserted by `checks.py`).
2. **Stability** — 0 robust / 28 simulation-limited / 0 no_key_change; 20 key changes (9 legacy full, 6 current full, 5 current nested) and 8 without; fixed beta0 18/28 vs 5/28, small-positive 23/28 vs 19/28, beta1 0/28 both, free indicators 28/28 with beta1 0/28 — all recounted from the stability table and consistent with `stage4_deletion_regions.tsv`.
3. **Attribution/substitution** — nested legacy-only/current-only fixed rows H_localized with `fixed_confirmation_conflict=False`; nested pooled and all full-cohort fixed rows simulation-limited; all free-scatter rows simulation-limited; raw counts full fixed 0/0/0/0, free 48/32/48/30; nested fixed 9/0/9/0, free 136/80/140/85 (matches `stage4_mask_substitution_summary.tsv`); 32 paths (validation.json); obsvar 0/144 flips (all `compatibility_flip_vs_zero=False` across the full 144-row file).
4. **Reconciliation** — 13 persisted_candidate_flip_with_region_change, 27 no_candidate_flip_fixed_key_changed, 16 no_candidate_flip_projection_changed, 0 no-region rows (recounted from all 56 rows); Protomyctophum current full fixed 0.075|0.1, free 41→54 confirmed.
5. **Validation** — 359/360 pass; sole failure `substitution|LL|Nc>=1e10`, beta 0, pooled σ, rate 0.0730, MCSE 0.00582 (validation.json + TSV row `size_tolerance_pass=False`); the current-full Scomber japonicus deletion row at rate exactly 0.0300 is marked True under the inclusive tolerance; tolerance and seeds unchanged per amendment.
6. **Priority** — all 28 tier 2; ranks 1, 2, 3–9 and 26–28 match the report exactly; tie fields and per-species tallies present; `checks.py` recomputes the full sort order and asserts it, and its clean-checkout evidence path check resolves files relative to repo root and asserts both repo and clean hashes.
7. **No stale claims** — the withdrawn numbers (old 991-only set, 25/3 stability, 6/8 attribution, 12/144 obsvar, the seed-confounded 5→0, candidate-only no_flip) appear only explicitly as superseded/withdrawn; the current 991 figure is used only in the correct new trigger-row context.

One trivial note (not an inconsistency): the 41/291/63 conflict split and the 991 reference-scatter-trigger count are not surfaced in the summary JSON; they are verifiable only from the 2,749-row confirmation TSV, which `checks.py` fully replays and count-asserts (`n_confirmation_conflicts == sum(confirmation_conflict)`), and the prior auditor reran `checks.py` successfully.
