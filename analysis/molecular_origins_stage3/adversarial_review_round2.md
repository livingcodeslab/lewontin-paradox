# Independent adversarial confirmation — Stage 3 (round 2)

- Reviewer model: `lunaroute/glm-5.3`, thinking `low`, ephemeral no-session.
- Reviewed committed state: `b1f94a8`.
- Verdict: **APPROVE**, no remaining issues found; report table blocker and minor caveats verified resolved.
- Provenance: `adversarial_review_evidence.json`; verbatim output: `adversarial_review_round2_raw.md`.

## Report (verbatim output)

## Verdict: **APPROVE**

### Blocker re-check: "required s at r=0" column (§4 table)
All six rows now match `stage3_suppression_budget.tsv` exactly:
- saturating: 5.65e-10/4465 (1e8; TSV 5.6526e-10, 4464.96), 3.96e-10/6366 (1e9), 3.05e-10/8267 (1e10), 1.81e-10/13925 (1e13)
- direct: 3.91e-10/7165 (1e9; TSV 3.9104e-10, 7164.85), 1.80e-10/15557 (1e13; TSV 1.8010e-10, 15556.56)

Every other column (pi_total, beta_total, B actual, B required, actual/required) also matches the TSV to stated rounding, e.g. saturating 1e8: 0.057020/0.056969, 0.852620/0.852685, 0.004359, 229.2. **Blocker resolved.**

### Minor issues re-check
1. **Max-suppression location (§3):** "near Nc=1e8 (grid point 5.623e7)" — TSV argmax confirmed: saturating 0.000916212 (0.0916%), direct 0.000842381 (0.0842%), both at Nc=5.623e7, not at 1e8. ✓
2. **Continuous vs grid B provenance (§4, last para):** 0.0441 continuous inversion vs 0.0447 grid sweep (metrics: 0.044097 vs 0.044668), difference attributed to grid quantization. ✓
3. **r_eff focal-only conversion caveat (§4):** present, with correct direction analysis (understated r_eff → overstated B → conservative for the negative conclusion). ✓
4. **C_link consistency caveat (§6):** balance reproduces stored C_link "by construction… confirms internal algebra rather than independently validating the BGS closure" — correct and honest. ✓
5. **Figure labels (§9):** tick-label verification by text extraction is recorded. ✓

### Cross-file consistency
- §3 summary table, §4 key ranges (22/13 grid points, disjoint gap, required-B ranges, 22.7–2.30e7×/19.3–2.56e7×, 2565–13925×/2565–15557×), constant-B sweep (≤0.0447/≤0.0501, argmax at Nc=5.623e6), §5 sensitivity values (B at d=0/1/20/2000; 0.094%/0.104% cross-separation maxima), and all §6 tolerance numbers (1.62e-15, 3.48e-12, 5.54e-7, 3.07e-7, 23.95%, 1.8%, 6.21%, 28.9%) match `stage3_metrics.json`, `stage3_validation.json`, and `stage3_small_two_locus.tsv` exactly.
- Discovery file `stage-3.md` is numerically consistent with the report.
- Lean module contains exactly the three claimed theorems; each is mathematically trivial and correctly proved (`log_scale_cancels` by log-mul + ring, scale invariance by unfolding, `level_ceiling_infeasible` by linarith). Build claims (2,123 jobs passed; fresh-build timeout at 1516/2131 recorded honestly) are consistently stated in report and discovery.

### No remaining issues found
No numeric errors, contradictions, or overclaims detected in the allowed files. The conclusion "linkage is an orders-of-magnitude quantitative shortfall, not a rescue" is fully supported by the TSV (B≈0.999 vs required B down to 4.34e-8; zero simultaneous qualifying points in both linked and unlinked cases). Clean-evidence regeneration after packaging is noted as expected.
