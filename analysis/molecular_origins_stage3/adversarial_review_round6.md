# Stage 3 adversarial review round6: APPROVE

Reviewer: lunaroute/glm-5.3 (thinking low, read-only; ephemeral session).

Raw output: `adversarial_review_round6_raw.md`.

## Adversarial review — Stage 3 revision

I read all listed files and independently re-derived/spot-checked the mathematics. Findings per the four verification points:

### 1. Focal generator decomposition — CORRECT

I verified the identity by hand, symbolically, before looking at `checks.py`'s result. For a focal-only observable `f(x)`:

- **Selection**: the class part `s_eff Σ_b x_b(I_c(b)−p)∂f/∂x_b` reproduces `L_Stage2`'s genic term; the neighbor part `s_eff Σ_h p_h(I_y−y_S)∂f/∂x_b = s_eff Σ_b d_b ∂f/∂x_b` is exactly the claimed linkage covariance term — with `d_b = p_{b,S} − x_b y_S` computed from **joint** haplotypes.
- **Mutation**: focal JC part reduces exactly to the four-allele `L_Stage2` mutation term; the neighbor class-flip part cancels (`a Σ_b (x_b − x_b) = 0`).
- **Recombination**: cancels exactly for focal-only `f` (`Σ_b (x_b − x_b(y_W+y_S)) = 0`).
- **Drift**: joint diffusion collapses to the four-allele diffusion with coefficient `1/(2M)`.
- **Class drift**: `L_full p = s_eff[p(1−p)+D_f,y] + a(1−2p)` — verified.

`symbolic_generator_identity` (checks.py) asserts residuals exactly 0 for `H`, `Q_co`, `T`, and class drift, with no class-conditioning and no scalar balance. `exact_chain_generator_moments` evaluates `d_b` directly from the exact 8-haplotype stationary ensemble (joint frequencies per state), giving link terms −2.987e-10 (Q_co) / −5.968e-10 (H) at the weak case and −2.342e-5 / −3.327e-5 at the intermediate case, sign-opposed to the positive Stage 2 terms. Nothing is reconstructed from an assumed closure; the discrete-WF `O(mu,s,r)` residual is reported honestly rather than asserted to vanish.

### 2. M_eff closure removed; envelope bounded and validated — CORRECT

- No `M_eff = B_N·M` or efficacy interpolation anywhere in model.py/run.py/checks.py/design.json; the 100×/cap-0.25 envelope is explicitly labeled "bounded decision uncertainty model, not an exact solution".
- Exact finite-M chains: 10 cases, weak-to-strong selection, including the auditor's case `M=4, mu=.001, s=.01, r=0` — suppression reported as magnitudes (7.3768e-7 relative Q_co, 7.3670e-7 total) against envelope 0.25, no near-unity ratio. O(s²) verified: ratio 3.99998 for s vs s/2 (and 99.95≈10² across a decade). Max exact/S_base = 0.02417, all cases covered.
- High-pop control is independent: the deterministic product fixed point solves the 1D class equilibrium `s p(1−p)+a(1−2p)=0` (I verified the quadratic, `pS = 1−a/s ≈ 0.998905`, and that the product point zeroes both recombination and `D_f,y` in the full 8-dim ODE), giving totals 0.501094/0.501214 explicitly distinguished from finite-grid endpoints 0.501054/0.501174.

### 3. Matched-denominator sensitivity — CORRECT

`s_scale` rows carry `matched_pi_total_unlinked` from `unlinked_prediction(kind, 1e9, s_scale)` with the same scaled `s_eff` in denominator, nominal, and envelope. At s_scale=0.01 saturating: matched unlinked 0.504066, S_nominal 0.015256 → +1.526% (not −47.7%), nominal linked 0.496376 = 0.504066×0.984744 ✓, envelope lower 0.378049 = 0.75×0.504066 ✓. All rows positive and bounded; checks.py programmatically asserts the match.

### 4. Cross-artifact consistency — CORRECT

I verified: all headline numbers (S_req max 0.967217/0.967209, S_env max 0.210538/0.192237, shortfall 1.049/1.103 min and 4.594/5.031 max, min-β 0.5997/0.5876, min-total 0.3661/0.3744, roots 2.35–3.11e7 and 7.28e9, grid ranges 22/13 points, zero simultaneous points) agree between report, metrics.json, validation.json, and TSVs. The Lean `neutral_level_forces_steep_elasticity` formula `T(x)=6x/(3+8x)` **is exactly** the Stage 2 neutral total: `H=4x/(3+8x)`, `1−H=(3+4x)/(3+8x)`, `qid=2x/(4x+3)`, sum = `6x/(3+8x)` — and its elasticity `3/(3+8x)` and level bound are internally correct. Lean scope is properly disclaimed (constant-suppression diagnostics only); the fresh-build timeout is honestly recorded. Scan range (1e2–1e13, 45 pts), continuous brentq roots, and infinite-population limits are consistently distinguished. I found no staged old invalid claims.

Spot-checks that passed: `K(1)=0.9515`, `r_eff(1)=3.9174e-7`, `S_base` arithmetic at both calibration and test parameters, `S_req=1−0.01643/T` rows, envelope-threshold statement (6.32e-7 ≈ 5.0× below calibrated 3.19e-6), budget flag logic at the range boundaries.

## Verdict: **APPROVE**

### Minor nonblocking issues

1. **docs §2.3 / model.py**: "S_env→0 as r_eff→1" — the model caps `r_eff` at 1/2, so this is a formal limit of the formula, not a reachable regime; the physically minimal envelope is ~1.2e-6 at `r_bp=0.5` (correctly stated in §3(iii)). The `r_eff >= 1.0` branch in `suppression_scales` (tested in checks.py as `s_at_1`) is dead code under the cap.
2. **docs §2.3**: "S_env is deliberately constant in M" is exact only for the direct mode; saturating S_env varies weakly with M via the saturation fixed point (0.1922→0.2105). Wording only.
3. **run.py**: dead loop `for suffix, scenario in [("", ...)]: pass` — cosmetic.
4. **stage3_validation.json**: `matched_sensitivity_s_scale_001` echoes only the saturating row; the direct row is asserted in checks.py but not recorded in the JSON artifact.
5. Envelope containment is exactly verified only at M≤5 and at the deterministic M→∞ limit; the intermediate-M regime relies on the 100× guard. This is explicitly disclosed as a limitation (§6) and the risk direction favors the negative conclusion, so it is acceptable as stated.

No unsupported claim or arithmetic contradiction affecting the scientific conclusion was found.
