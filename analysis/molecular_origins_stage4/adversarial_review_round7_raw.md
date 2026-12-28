## Verdict: APPROVE

All three sixth-round audit corrections are substantively fixed, verified directly in code, outputs, and prose.

### Correction 1 — Benchmark formula: FIXED
- `run.py` computes `req_level = np.maximum(0.0, 1.0 - m.TARGET_LEVEL / Uex)`; no unclipped `1-0.01643/U_ex` remains anywhere I inspected (report §1/§6, design `level_suppression_formula`, README, discovery, metrics, checks).
- `checks.py` independently recomputes `req_raw = max(0, 1-TARGET/U_ex)` from `budget.pi_total_unlinked` and asserts `allclose` (max residual 5.16e-13 recorded in `stage4_validation.json`), asserts Nc=1e6 unclipped values all `< -8` (observed −8.5227 ×4 scenarios) with required values exactly 0, and `amplification` asserts `required_level_suppression == 0.0` at Nc=1e6.
- Internal consistency check passes: report §6 "reaches 96.72%" at Nc=1e13 equals `1-0.01643/0.5011`, i.e. the clipped formula, and 0 at Nc=1e6 — both match the TSV semantics.

### Correction 2 — Validation measurements: FIXED
- `checks.py:exact_chain` now computes `min_transition_prob` as the minimum positive entry of each full row of the aggregate Wright–Fisher matrix `P[i,:]` (built from `coefs * exp(states @ logp)`), with `min_offspring_prob` retained separately as the minimum of the one-generation event-map output. Both asserted positive and ≤1 for all five chains.
- Multi-site M=3: `min_transition_prob = 6.3506579281613704e-15`, asserted to match `6.35065792816137e-15` within 1e-24 (matches the independent auditor's 6.35066e-15); `min_offspring_prob = 1.8518518518518505e-05` asserted within 1e-15.
- `stage4_exact_chain_validation.tsv` carries both columns (`min_transition_prob`, `min_offspring_probability`); report §4, design `exact_chain_validation` (including per-chain M=2/M=4 values), and discovery all give the correct distinct definitions and updated minimum.
- Deterministic residual: `stage4_validation.json` records max 2.1995702029399997e-21; checks assert `<=2.21e-21` and match to `2.19957e-21` within 1e-24; report ("residuals `<=2.20e-21`, exact maximum `2.1996e-21`"), design, and discovery all state the tightened bound consistently.

### Correction 3 — Elasticity validation: FIXED
- `stage4_elasticity_validation.tsv` has `beta_raw_mc_fd`, `se_beta_raw_mc_fd`, `z_raw_mc`, `raw_mc_is_endpoint`; the single-neighbour Nc=1e13 row reads stored 9.19915151269e-05, raw 2.83423467548e-04 ± 6.30992490949e-05, z = −3.03382298787 — exactly the audited discrepancy.
- `checks.py` explicitly asserts the observed raw comparison: single max|z| = 3.0338229878645655 (within 1e-6), endpoint-last z = −3.0338…, interior max 2.903251510844375, and linked maxima bounds multi < 2.5 (observed 2.455), phase < 1.8 (1.740), linkage < 2.3 (2.194); endpoint flags are exactly rows 0 and 36.
- Report §4 states raw-MC FD elasticity "is noisier and is reported separately, **not claimed as consistency**" with the full 3.03 assessment; design `elasticity_validation.raw_mc_fd` says "raw consistency NOT claimed"; discovery and README match. The calibrated-curve FD agreement (interior 0.01008, unit error 1.4e-14) is kept clearly separate.
- Interval overlap vs containment: `stage4_suppression_budget.tsv` has both `elasticity_ok_interval` and `elasticity_contained_interval` columns; checks assert overlap = 13 for all four scenarios and containment = 13/12/12/12, with the extra overlap-only rows required to sit exactly at Nc=1e13. Report §1/§6, design (`elasticity_interval_note`, per-scenario `elasticity_contained_points`), README, and discovery all distinguish overlap from containment ("overlap is not containment").

### General integrity
- `stage4_validation.json`: `all_checks_passed: true`; exact-chain |z| all ≤1.99; 33,152 unique seed streams; convergence max|z| 2.08; quadrature 2.49e-7; hp linkage-off equilibria and Nc=1e4 compressed baseline (8.43861388919e-09, independent rel. diff 1.0e-13) intact.
- Threshold separation intact: level 14 points / elasticity 13 points / zero simultaneous in all four scenarios; amplification numerators still separated (54.69× level vs 76.89× anchor at Nc=1e8 multi).
- Superseded fourth (per-mask collective decomposition, 60-digit uncompressed linkage-off success=True) and fifth (d_F=0 A11/T00 sign reversal, amplification/anchor scoping, coverage-mismatch separation) fixes all remain in place in checks, design, report, and discovery.
- Figures referenced as vector PDFs via `plot_stage4.R`, consistent with project typography/figure policy.

### Non-blocking notes
1. Clean-checkout reproduction after commit is still pending regeneration, as the task statement anticipates; the in-repo `clean_checkout_evidence.json` predates the sixth-round changes and should be refreshed post-commit.
2. The M=2 exact chains record `min_offspring_probability` as 1.851851851851845e-05 vs the M=3 value …505e-05 — float round-trip noise at the 1e-20 level, immaterial.
3. Report §4's "`|z|<=1.99`" is the observed maximum (checks bound is ≤2.0); phrasing is accurate but a reader could take 1.99 as the assertion threshold — cosmetic only.

No blocking material defects. The three corrections are implemented in code, asserted by independent checks, recorded in outputs, and stated consistently across report, design JSON, README, and discovery.
