## Verdict: APPROVE

All five prior blockers are genuinely fixed, and I found no new blocking contradictions.

### Blocker 1 (s_scale=10 under-convergence) — fixed
- `params_for`/`params` (simulate.py, simulate_extras.py) both use `Tgen=max(3e5,5000/alpha,30/mu_sim)`; the s_scale=10 rows in `stage3_linkage_sensitivity.tsv` confirm Tgen≈6.08e6 (was 3e5).
- `simulate_sensitivity_convergence.py` runs the three required settings (s_scale=10 at Nc=1.778e9 and 1e9; s_scale=0.01 at 1e9) with independent short vs 2×-duration runs. `stage3_sensitivity_duration_validation.tsv` matches the report exactly: at Nc=1.778e9 suppression -0.41% short vs -0.59% long (z=-0.09); Nc=1e9 s_scale=10 -2.87% vs +0.56% (z=1.26); s_scale=0.01 +0.02% vs +0.24% (z=0.48). checks.py asserts `z_diff<=2`, 2× durations, and <3% total changes. The Nc=1e9 s_scale=10 short-vs-long suppression swing (from -2.87% to +0.56%) is large but statistically unresolved and now explicitly covered by the duration table; no residual under-run claim remains.

### Blocker 2 (linkage-off overclaim) — fixed
- The report, metrics JSON, discovery, and TSV all agree: max abs relative 3.38% (`0.033763029387`) at Nc=5.62e8 saturating, max abs diff `0.007172023132` there, z=-2.42; max above 1e8 is the same point; mean +0.023% / median -0.003% consistent with my independent recomputation from the 74-row table (~+0.0235% mean). The "conservative/rigorous upper bound" claim is removed from the report and metrics note; the required-suppression context (92.0% at the worst point; 71–97% at Nc=1e8–1e10) is carried. r=1 columns labelled `r1_*` ✓. Exact M=4/5 chains in `stage3_linkage_off_control.tsv` match the report's numbers (5.59e-5/7.59e-5, 3.55e-5/5.49e-5, 9.39e-5, 5.35e-5; 0.14–0.16% relative at r=.5 ✓).

### Blocker 3 (FD stencil) — fixed
- `run.py log_fd_derivative` now uses local relative nodes (one-sided at endpoints, central interior); checks.py asserts unit elasticity to 1e-11 (report's 1.4e-14 is within this) and the corrected endpoint values (FD 8.7257e-5 vs stored 9.2136e-5; report 8.73e-5 vs 9.21e-5 ✓). Interior max abs diff 0.01010 / rel 1.72% matches metrics and report ✓.

### Blocker 4 (control attribution and merge) — fixed
- `run.py` computes `suppression_total_neutral = 1 - u/neutral` for unlinked scenarios (no hardcoded 0); checks assert 47.99% direct / 47.96% saturating at Nc=1e9 and the linked ~47.96% values; summary TSV confirms.
- Sensitivity merge key includes `Nc`; elasticity populated only at Nc=1e9 (24 rows), neighbors NaN — asserted in checks.py, confirmed in the TSV.

### Blocker 5 (seed dependence) — fixed
- `wf_mc.cpp` uses `splitmix64(seed ^ (A*(rep+1)))` per replicate; `simulate.py` base seeds via splitmix64; checks.py reconstructs all 23,680 primary streams from the actual formulas and asserts uniqueness. Distinct GSL seeds mean distinct mt19937 streams, justifying the independent-stream delta method for ratio SEs. Sensitivity/convergence scripts use separate seed formulas (9000001+7919*job_id, 50000+…, 7000001*…), not overlapping the primary stream space asserted.

### Other verifications
- Summary/prediction spot checks at Nc=1e6/1e8/1e9/1e10/1e13 all match §4 text; suppression ranges, bootstrap upper bounds (3.80%/4.43%), budget counts (14/13/0 simultaneous), required-level max 96.72%, profile values (0.874/0.983/0.9992/0.99984), beta-relation residuals (4.05e-6/7.5e-7), half-rate convergence (max |z|=2.72, 9/10 within 2 SE, max abs diff 0.066), Kummer/Bessel 5.19e-13, simulator-vs-exact max |z|=1.47 / 6.71e-4, weak-chain 7.3768e-7 with O(s²) ratio 3.999985, neutral r-invariance 6.9e-18, deterministic limits — all consistent across report/metrics/validation/checks.
- Sensitivity elasticity subranges in §6 (separation direct 0.438–0.474 / saturating 0.408–0.481, SE 0.020–0.023; r_bp direct 0.438–0.451 / saturating 0.465–0.488; s_scale 0.261–0.488, SE 0.0043–0.027) verified directly from `stage3_simulation_sensitivity_elasticity.tsv`.
- Figures: five distinct labelled colors, bottom legends, pi_ch/pi_co/pi_total/beta panels, all controls present in pi_co panel with linked MC ribbons; budget figure single colour + linetype legends at bottom; no clipping.
- Conclusions remain explicitly model-relative and uncertainty-bounded; Lean module scope-limited to diagnostic theorems with build evidence recorded.

### Non-blocking notes
1. `stage3_design.json` validation string still says "max |z|=1.15" for the five simulator-vs-exact chains (metrics/report/checks say 1.47) — stale value in a metadata file, not in the report or checks.
2. `stage3_design.json` `independent_checks` list retains "conservative r=0.5 grid linkage-off control" wording, while the report/metrics correctly say "not a rigorous bound" — stale wording only.
3. In `stage3_sensitivity_duration_validation.tsv`, the `r_sim` column reflects the unlinked companion run (0); the linked jobs used `p["r_sim"]`. A labeling subtlety, not a claim inconsistency.
4. `checks.py` asserts unit-elasticity at atol 1e-11 while the report states 1.4e-14 (observed actual) — consistent, just noting the tighter empirical value.
5. The duration convergence at Nc=1e9, s_scale=10 shows a short-vs-long suppression shift (-2.87% → +0.56%) that is within statistical error but worth remembering as the largest unresolved sensitivity point; the report presents it transparently with z values.
