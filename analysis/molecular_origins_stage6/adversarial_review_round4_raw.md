## Verdict: APPROVE

### Defect group 1 — switching-range calibration on the actual prediction grid: FIXED
Verified in `analysis/molecular_origins_stage6/run.py` and `stage6_range_validation.tsv` / `stage6_validation.json` / `stage6_metrics.json`:
- `XD_DENSE = unique(concat(linspace(4,13,801), [8,13]))` = exactly **802 points** including exact 10⁸/10¹³; the switching references (`_smooth_switching_reference`: 12-bin weighted means → PAVA isotonic → monotone PCHIP) are evaluated on `XD_DENSE` and written to `stage6_switching_reference_curves.tsv` (2×802 rows + header confirmed on disk).
- Margins combine static + both switching references with 15% safety: max T rel **0.0052961**, max β **0.0692251**, min β margin **1.3508e-5**, **35/36** intervals < 0.05 — inner containment genuinely not mathematically foreclosed.
- Coverage: static 300 injections joint dense T+β **1.000/1.000** (all/five-decade); switching 150 each joint **0.960/0.973** all, **0.980/0.980** five-decade; inner false positives **0** everywhere; outer contains truth **1.000/0.9867/1.000**; central-span statistic is the actual contiguous-range RMSE **4.7086** (bias −4.705), replacing the vacuous first-to-last statistic. No vacuous forcing: `inner_endpoint_supported_fraction=0` is reported as-is, `Z_SIM` note correctly states empirical validation rather than a false Bonferroni derivation.

### Defect group 2 — fast-switching quadrature: FIXED
Verified in `model.py` and `stage6_validation.json`:
- Branch structure matches the claim: endpoint-factored Gauss–Legendre with `n` propagated for `eps=λ/ap≤1` (`_large_census_small`), direct scaled-density adaptive `scipy.quad` for `eps>1` (`_large_census_direct`); `large_census_limit(g,lam,n)` propagates `n`.
- Independent 50-digit mpmath agreement at all four high-rate points: 0.22085105 / 0.33394672 / 0.49376865 / 0.49833878 (agreement to ~1e-15, last-digit differences confirming genuinely distinct implementations, not a copy); fast limit 0.50109423; slow limits match Stage 5 values; n128/n256 roots differ (3.9e-9, 2.9e-8, 5.7e-7 relative); monotone 161-point scan `min dT>0` for all three g.
- Flip probability `(1−e^{−2λ})/2` implemented in `flip_prob` with explicit refutation of `1−e^{−λ}`; `flip_probability_formula_verified: true`.

### Defect group 3 — component/perturb uncertainty: FIXED
Verified in `run.py`, `stage6_perturbation_validation.tsv`, `stage6_validation.json`:
- Paired bootstrap: single `idxs` draw shared across T/H (Qb = Tb−Hb), preserving covariance; component identity max error **9.1867e-12**; independent-H width 0.051964 / paired 0.019483 ratio 2.67 is arithmetically consistent (2.667).
- Perturbation validation now includes prediction uncertainty: at Nc=5.6234132519e7 the row shows abs_diff 9.086e-4, direct-only z **7.3189** → combined z **1.7247** (se_combined 5.27e-4); maximum combined z **2.8400** at Nc=1e9 — both confirmed row-by-row in the TSV.
- `sys_level=0` everywhere; rescaling (8.333e-5) and linearization (2.83e-7/1.13e-6/4.51e-6) appear only as `*_sensitivity_diagnostic` columns; all `perturb_g014_*` rows carry `five_decade_status=unresolved_first_order_systematic` with band-only status retained separately. Five-decade/endpoint status lists in `stage6_validation.json` match the manuscript exactly (excluded: neutral, ws_only, sw_g0014_lam10, sw_g005_lam2, sw_g0178_lam2; possible_overlap: 3 permanent + 4 switching lam05/lam1; rest unresolved).

### Checks, claims, manifest
- `all_checks_passed=true`; exact 70-state chain z≤2.216; static recovery z≤1.61; stream audit: 94,688 unique Stage 6 keys, zero overlaps, digest `e03c4be2…4eeb` consistent across `stage6_stream_audit.json`, metrics and manuscript.
- Claim boundaries preserved: exploratory status for g magnitudes and λ, unsupported residence times (4.9e7–1.7e10 gen), benchmark-only scope, and the explicit statement that long contiguous positive-elasticity spans are not established.

### Non-blocking notes
1. I could not independently locate the figure PNGs, the discovery stage-6 record, the Lean fresh-build log, or a standalone paired-bootstrap-width artifact at the paths I could guess — my tool access here is read-only without directory listing, so this is a verification limitation, not evidence of absence. Before final commit, ensure these are actually staged (`git status`), since the review charter requires figures regenerated/readable and the discovery record preserved.
2. `inner_endpoint_supported_fraction=0` for static means the "unresolved" endpoint classification for permanent rows rests entirely on outer-band possibility; the manuscript states this correctly, but keep the wording "not mathematically excluded" (not "supported") — current text complies.
3. Epsilon-boundary smoothness ("no discontinuity at ε=.05/ε=1, positive smooth derivative") is asserted via `all_checks_passed` but I did not see a dedicated numeric table; if cheap, add the boundary-crossing derivative values to the validation JSON in a follow-up.
4. Switching-reference joint all-grid coverage 0.960 sits close to the 0.95 floor with E=150; fine for now, but note the Monte Carlo error (±~0.02) in any future tightening.

The three auditor defect groups are demonstrably remediated with internally consistent primary evidence; remaining items are evidence-hygiene for the final commit.
