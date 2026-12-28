# Stage 3 adversarial review round3: APPROVE

Reviewer: lunaroute/glm-5.3 (thinking low, read-only; ephemeral session).

Raw output: `adversarial_review_round3_raw.md`.

## Verdict: APPROVE

I reviewed all listed artifacts. Each of the four prior auditor objections is concretely addressed, and I could not find any contradiction between the report, TSVs, JSON metrics, checks, and Lean statements. Summary against the five review criteria:

**1. Joint model explicitness — satisfied.** `model.py`/`stage3_design.json`/report §2 specify 8 haplotypes `(b,y)`, additive genic class copying `s_eff·p_h[(I_c(b)−p_f)+(I_y(y)−p_y)]` with no A/T or G/C distinction, symmetric JC mutation (`a=2μ/3`, `ν=μ/3`), and reassortment via the tract kernel `r_eff(d)` with length bias retained exactly once. Double-counting is guarded programmatically (`checks.py` asserts linked `s_eff`/`F_saturation` equal the Stage 2 baseline and that `B_link = exp[−a/(s_eff+r_eff)·g(Ms)]` with no second factor). The finite-N closure `g(Ms)=(Ms)²/(8+(Ms)²)` is derived with weak-selection and BGS limits stated, connected to Stage 2 (exact recovery at `B_N=1` asserted in checks, `s_scale=0` neutral recovery asserted), and scope limits are stated in §2.3, §6, and the design JSON.

**2. Covariance bound — valid and checked.** `C_link` is obtained by inverting the stated balance; `checks.py` independently reconstructs it (max error 2.79e-15), asserts `|C| ≤ Q_id/2` for all 90 linked rows, and the observed max ratio is 1.86e-4 (validation JSON matches metrics JSON). Sign consistency (C<0 ⇔ positive suppression) holds across all budget TSV rows.

**3. Finite-M validation — meaningful and consistent.** `stage3_small_eight_haplotype_validation.tsv` compares suppression *magnitudes* (not near-unity ratios): max abs error 0.00145 (Q_co) / 0.00267 (H_f), mean new-Q error 0.000885 vs old BGS 0.0332 (37.5×), exactly as claimed in report §2.3 and the validation JSON. Neutral invariance to `r` is asserted at 1e-12. The remaining absolute offset between exact chains and the diffusion law (e.g., exact Q_co 0.0341 vs closure 0.0445) is explicitly documented as finite-allele discrepancy, not conflated with closure error.

**4. Continuous thresholds — satisfied.** Level roots use `brentq` (`required_B_for_level`), verified independently in `checks.py` at representative points; elasticity-feasible intervals use a dense log-B grid with brentq-refined crossings; the zero-simultaneous conclusion is additionally robust to residual grid quantization because the continuous margins are ~27× (min total under the elasticity band 0.4517–0.4519 vs target 0.01643; min elasticity under level 0.5769–0.5772 vs band ≤0.1). The previously invalid `B=4e-8–0.044` / selection-threshold claims are explicitly superseded and absent.

**5. Lean/figures/numbers — consistent.** All six theorem names in the report/design JSON exist in `Stage3LinkageElasticity.lean` with correct statements (`elasticity=1−2Q` is exact for `Q=Bβ/(2Bβ+1)`; `level_le_threshold_iff` algebra checks out). Local build (2,123 jobs, exit 0) and the honestly-disclosed fresh-build timeout are recorded with hashes in `lean_build_evidence.json` — no overclaim. Spot-checks of report numbers against TSV/metrics all match (B_N 0.998947/0.999038; max suppression 0.0907%/0.0836%; B_level 0.2350/0.02350/2.350e-6 and 0.2391/0.02391/2.391e-6; sensitivity B at d=0/1/20/2000; 2,403 sweep checks). Conclusions are scoped, negative, and uncertainty-bounded.

### Minor nonblocking issues (no action required for approval)

- `model.py` `required_B_for_level`: the fallback guard `if f(lo) > target` compares `T−target` against `target` rather than 0. It is unreachable in practice (T→0 as B→0) and roots are independently verified, but the condition is logically wrong as written.
- `checks.py` level-root verification: `ic = independent_closure(mode, Nc)` inside `gt` is computed but unused (dead code).
- `min_total_under_elasticity` in `run.py` is minimized over dense-grid points only, not at brentq-refined interval endpoints — residual quantization that is immaterial given the ~27× margin.
- The probability-bound derivation `|C_link| ≤ Q_id/2` from `|D| ≤ b(1−b)` is heuristic in the report text; the empirical ratio (1.86e-4) makes this moot.
- The fresh non-cached Lean build did not complete (240 s Mathlib-from-source timeout). Disclosed with logs and hashes; the cached local build and the recorded evidence are adequate.
