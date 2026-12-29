## Verdict: APPROVE

All three remaining defect groups have been resolved and verified in the current workspace:

**1. Non-vacuous qualification and empirically validated derivative uncertainty**
*   `stage6_convergence.tsv` contains exactly 30 paired rows (five scenarios × six `log10Nc=8..13`); max absolute `2|diff|+2SE` = `5.852e-4` and max relative = `.0353704` at `sw_g005_lam1, Nc=1e11`, giving `A_rel = max(1.05×9.9999e-4, 1.2×.0353704) = .0424445`.
*   `stage6_derivative_convergence.tsv` confirms the quadratic finite-M bias fit; max `|bias|+2.5SE = .0181760` at `sw_g005_lam1, x=8` and max `|smooth bias| = .0062133`, giving `B_beta = 1.25×.0181760 = .0227200`. These match `stage6_range_validation.tsv` (`finiteM_relative_allowance=.042444505634`, `finiteM_beta_allowance=.022720013506`) and `stage6_metrics.json`.
*   `run.py` `build_predictions` applies `±A_rel·T` in every primary T band (dense and 37-grid: `Tlo_d`/`Thi_d` and `Tlo_g`/`Thi_g`) and `±B_beta` in every primary β band (`blo_d`/`bhi_d`, `blo_g`/`bhi_g`); `B_sens=.0609631` is confined to `sensitivity_*` columns/statuses (`beta_sim_lo/hi_sensitivity`, `sensitivity_five_decade_status`, `sensitivity_*_longest_span*`) and never enters primary masks. `checks.py` asserts these separations.
*   The noiseless below-cap exact-β=.05 power law qualifies inner at 446/446 (central 446, outer 446, 0 false negatives) in `stage6_range_validation.tsv`; checks.py asserts these exact values. Primary inner spans of 0 for simulated scenarios are correctly attributed to MC/level-width, not vacuity. Permanent g178 Jensen containment (`pi_total_sim_lo <= 0.00328450007 <= pi_total_sim_hi`) is explicitly asserted and passes.

**2. Small-population switching detection, transient bins, reporting**
*   `stage6_exact_chain_validation.tsv`: three strong-switching cases (`g=.5/.5/.4, λ=2/.2/1`, R2000, M=4, 70 states) with exact switching-vs-static totals `.00571/.00432/.00408` and `z_switch_vs_static = 10.95/8.49/7.10`; exact-vs-C++ max `|z|=1.663` (switch_g04 z_Q); sign mean ~1e-16; `symbolic_LQ_residual: "0"`.
*   `stage6_transient_g014_bins.tsv`: 3700 entries, normalized time-average `mean_Q` (max `.2446 ≤ .5` asserted in checks.py), integrated bins match `mean_intQ` per Nc row.
*   Biological evidence: ratios `.225/1.036/78.6` and "not all exceed 1/μ" wording appear consistently in `stage6_evidence_assessment.tsv`, docs, README-level discovery, and checks.py assertions.
*   Stream audit: `stage6_stream_audit.json` matches exactly: 274,521 reserved; 144,128 job keys (661 jobs) + 12,000 validation = 156,128 unique, zero overlap/duplicates, digest `2ca6e0bf…`. checks.py re-derives the audit from `stage6_stream_manifest.tsv` and asserts all values.
*   `endpoint_qual_prob` vs `endpoint_qual_prob_worst_case` are separate columns (permanent g=.014: `.640625` benchmark vs `0` worst-case; e.g. `permanent_g050` `.8515625` unchanged), and checks.py asserts `endpoint_qual_prob_worst_case <= endpoint_qual_prob`.
*   Large-census `lambda_factor=1` rows all use n=128 with `limit_ok=True` and display `.01643`; only factors 0.5/2 use n=256, as stated in the docs and asserted in checks.py (`lc[(lc.g==g)&(lc.lambda_factor==1.0)] ... limit_ok`).

**3. Checks, docs/figures**
*   `stage6_validation.json` reports `all_checks_passed=true`, exact-chain max `|z|=1.663`, static recovery max `|z|=1.61` (doc says 1.61), fast-limit and mpmath independent values matching to <2e-7 at 10λ_max, 161-point monotone scan, all boundary continuity assertions.
*   All doc/discovery/README numbers I cross-checked match regenerated tables exactly (A_rel, B_beta, B_sens, spans 5.70375/5.715/1.1925/1.215, sensitivity outer 5.74875, endpoint probabilities, stream audit, persistence boundaries and U/λ values, coverage 1.0/1.0, min β margin `1.35e-5` with 35/36 intervals <.05, central span bias/RMSE −4.705/4.709 with 8.27 ranges).
*   All three figure PNGs are rendered, legible, consistently styled, and directly consistent with the reported ranges.

**Non-blocking notes**
*   The doc's "central 0–1.19 dex; outer possible spans 0.02–6.51 dex" for central/outer spans and "still covering the earlier smooth correction 5.69175" is consistent with the tables (`sw_g005_lam1` central max 1.06875 rounds to ~1.07; `permanent_g178` outer 6.5025; the checks assert `outer_longest_span_upper_bound ≥ 5.69175`).
*   Fresh non-cached Lean build timeout at 1899/2134 targets is documented as an environment limit; the local build (2126 jobs) stands as evidence.

No inconsistencies, stale numbers, or vacuity remain in the audited groups.
