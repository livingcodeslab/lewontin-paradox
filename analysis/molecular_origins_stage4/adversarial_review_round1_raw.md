Adversarial review of Stage 4 complete. I verified the model construction, the bound derivation, threshold arithmetic, simulation methodology and validation, figures, and Lean formalization. Findings and verdict:

## Verdict: APPROVE

No blocking contradictions, numerical errors, or missing controls found. The clean-checkout reproduction evidence is pending, but per instructions, its absence does not block this review.

**Verified items:**

1. **Model validity (Q1):** The minimal tract model is a valid explicit tract-level collective phase-dependent model with a 4-base focal site plus 2 flanking W/S polymorphisms (16 haplotype states), sign(D) copying rule, fixed budget u=7.87e-6 / delta=0.178, corrected tract mixture r_eff (3.92e-7 at d=1), Ne=0.1Nc, M=0.2Nc, and clear distinction between evidence-motivated (sign rule, calibrated u and delta) and exploratory (interval-break recombination, phase-independent projection) components.

2. **Generator/bound derivation (Q2):** The stationary moment balance (1/M+8μ/3)Q = 2μ/3 + C_Q and the drift bound |C_Q| ≤ 4uδ_max Q combine correctly to give the universal bound Q_co ≥ (2μ/3)/(1/M+8μ/3+4uδ_max). The threshold arithmetic is correct: uδ ≥ 2.5038e-5 at Nc1e6; u ≥ 5.0075e-5 (6.36×U) at δ_max=1/2; maximum 6.51×U at Nc5.62e5; δ required 3.18/3.256 at calibrated u (impossible for a probability distortion). The bound is genuinely new (not Stage 3 additive) and explicitly scoped: necessary-only, additive/class-copying generator, excludes within-class identity discrimination. No circularity found. I independently recomputed G_2(H) = 1−H+H²/2 and verified it in model.py.

3. **Calibration/validation (Q3):** The control-variate component spline approach (linked/unlinked log-ratios applied to exact Stage 2 baseline, s=n, 256 bootstrap draws widened to include the point) is sound. Raw MC biases are honestly reported (max 3.58% total, 5.62% Q, z up to 6.34 at tiny SE) and handled via the control variate. The independent logit-coordinate quadrature check of 74 exact neutral/unlinked controls (max rel 2.49e-7) is a genuinely distinct method. Exact small-M chains (multi-site M=2 (136 states), M=3 (816 states); single-neighbor M=4 (330 states)) all |z|≤1.75; exact C_Q bound holds on stationary chains and 200 random frequency vectors. Convergence (half-rate, 23/25 within 2 SE), duration, recombination sensitivity (d=1,20,2000 bp, no resolved trend), seed uniqueness (23,680 streams) are all consistent with tables/report. Finite-M sampling associations are honestly reported (phase correlation <2.6e-14 for the phase control, and multi-site residual correlations with their magnitudes).

4. **Budget/profile/limits (Q4):** Suppression budgets, contiguous qualifying ranges (14 level points at Nc1e4–1.778e7; 13 elasticity points at Nc1e10–1e13; zero simultaneous for all three linked scenarios) are correct and verified against metrics JSON and stage4_thresholds.tsv. The exact derivative relation β_L = β_U − dS/dlogNc/(1−S) has residuals ≤1.0e-5. Amplification factors are correctly distinguished as local (42.1/30.7/40.7 at Nc1e6) vs global (22.95/20.20/24.19) upper-95 ratios. Necessary site-density/transmission thresholds are clearly distinguished from sufficient conditions; the level-only target at Nc1e6 requires zero additional budget (required delta max 0.00555 grid-wide, below calibrated 0.178), correctly identifying the population-dependent profile as the obstruction rather than the level benchmark. Ordinary mutation saturation (biased deterministic ~0.5011 vs neutral 0.75) is correctly distinguished from low plateau formation and from artificially increased event rates.

5. **Figures (Q5):** All three figures are readable, colored, labelled, with explicit π_ch/π_co panels, and no clipping or blank legends.

6. **Lean (Q6):** Stage4CollectiveBound.lean accurately reflects the algebra (one-sided lower bound suffices), theorems non-vacuous (parameters constrained positive, assumptions concrete), no sorry/admit, local build 2,124 jobs; fresh non-cached build timed out at 240s (1759/2132) honestly recorded.

7. **Conclusion (Q7):** Properly model-relative and uncertainty-bounded; explicitly restricted to the bounded class-copying generator, not overgeneralized to all mechanisms.

**Non-blocking notes:**
- The report's reference to `clean_checkout_evidence.json` is currently unresolvable (file absent) — pending generation after review, per user instructions; recommend ensuring that file materializes and matches the report claim before completion audit.
- In `checks.py`, there is dead code (`def ciboot(key, comp="H"): pass` and a no-op iteration loop) and a returned `None` for `max_residual` in `deterministic_map`; harmless but could be cleaned.
- The exact-chain bound check asserts `CQ >= -4*u*delta*Q` with calibrated delta rather than δ_max in one assertion; the global δ_max check is also present, so the check is sound.
- Consider adding a small-M phase-independent exact-chain check (currently only multi-site and single-neighbor) to strengthen the phase control validation.
