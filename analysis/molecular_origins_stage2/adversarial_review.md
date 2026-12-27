# Independent adversarial review — Stage 2

- Reviewer model: `lunaroute/glm-5.3`, thinking `low`, ephemeral no-session.
- Reviewed committed state: `6c7d849`.
- Provenance: `analysis/molecular_origins_stage2/adversarial_review_evidence.json`.
- Verdict: **APPROVE** (no blocking errors; minor non-blocking recommendations adopted in the packaging commit).
- The verbatim reviewer output is `adversarial_review_raw.md`.

## Reviewer report (verbatim output)

## Verdict: APPROVE (no blocking errors found; minor revisions recommended)

I read all eight files and independently re-derived the key algebra.

### 1. Moment balance and closure — correct

- **Neutral check of the balance:** for pair (i,j), i≠j, the mutation drift is `μ/6 − (8μ/3)E[x_i x_j]` and the coalescence term `−E[x_i x_j]/M`, giving `E[x_i x_j] = Mμ/(2(3+8Mμ))` and `Q = 4E[x_i x_j] = 2Mμ/(3+8Mμ)` — exactly the report's neutral solution. The `8μ/3` coefficient is verified.
- **Selection term:** genic S-bias gives `dE[x_G x_C]/dt = 2s_eff·E[(1−p)q_S]`, `dE[x_A x_T]/dt = −2s_eff·E[p q_W]`, so `dQ/dt = 4s_eff Δ`. The `4s_eff Δ` term is exact. ✓
- **Closure algebra:** with `y=x_A/(1−p) ~ Beta(β,β)`, `E[y(1−y)] = β/(2(2β+1)) = k`, so `Δ = kE[Ap(p−A)] = −(k/2)E[H(1−2p)]`, and `H(1−2p) = 2p−6p²+4p³`. All verified. ✓
- **Sign of Δ:** the report says `E[H(1−2p)] ≤ 0` "numerically across all 135 rows", but this is **provable**: `g(p)=H(1−2p)` is antisymmetric about p=1/2 and the density tilt `e^{γp}` (γ>0) puts more mass on p>1/2 where g<0; writing `E[g]=C∫₀^{1/2} g(p)h(p)(e^{γp}−e^{γ(1−p)})dp < 0`. Minor: state it as a theorem, strengthening §3.3.
- **Bounds:** `q_W ≤ A²/4`, `q_S ≤ p²/4` by AM–GM; `Δ_min = −E[pA²]/4`, `Δ_max = E[Ap²]/4` ✓, and model.py:126–131 converts them correctly.
- **High-M limit:** I re-derived `H_det = x(√(1+x²)−x)`, x = 2a/s₀ = 2μ/(3uδ) = 2.1933×10⁻³, H_det = 2.1885×10⁻³ = 0.218847% ✓. Crossovers recomputed: Nc(Ms₀=1) = 1/(0.2·s₀) = 1.7846×10⁶ ✓; Nc(Mμ=1) = 1/(0.2μ) = 1.0849×10⁹ ✓. Neutral Nc=10⁹: 6Mμ/(3+8Mμ) = 5.528/10.371 = 0.5331 ✓, β = 3/10.371 = 0.289 ✓.

**Caveat correctly handled:** the no-suppression claim is closure-dependent (the exact bounds alone do *not* exclude Q below neutral); §3.3 lists conditional independence as a preventing assumption, so this is honest, not overclaimed.

### 2. Elasticities, ranges, departures, conclusion — correct and well qualified

- Component identity `β_total = f_ch β_ch + (1−f_ch) β_co` is an exact log-derivative identity ✓; the admissible interval is its exact affine inversion, matching the Lean theorem.
- Contiguous ranges: grid is 45 log-spaced points (step 0.25); 9.75→13 gives 14 neutral points, 10→13 gives 13 ✓, matching metrics JSON. First in-range totals 0.6994/0.4636/0.4637 ✓ (asserted in checks.py).
- The mutation-saturation distinction (§4) is explicit and correct: the models' plateau is the ~50–75% finite-allele ceiling, not a 1–5% observed plateau. Neutral Nc=10¹³ total 0.74997 ✓ (=3/4 ceiling).
- No confusion between the two saturation concepts found; the report preempts it.

### 3. Independent checks — genuinely distinct, honest, mostly adequate

checks.py uses truly different methods (exact analytic recovery, scipy `hyp1f1`, mpmath quadrature, direct Poisson-binomial + Bessel saturation, Richardson 3-pt derivative, exact M=4/8/12 Markov chains, analytic high-M limits). The 53.3% small-M class-H diffusion error is documented, not hidden ✓. Report-level assertions cover nearly all headline numbers.

**Minor gaps (no blocker):**
1. docs §5 numbers "max departure 2.70 at Nc=10²", "≈2.20 at 1e6", and §4's "β_co ≥ 0.89 for Nc≤10⁸" are not programmatically asserted. Fix: add three asserts in checks.py.
2. The Markov check validates closure-vs-chain but never directly tests the core *sign* claim (exact-chain π_co at s=1 vs s=0 at matched M). One added column would close this.
3. The production regime γ up to ~10⁷ is not Markov-testable; only deterministic limits cover it — acceptable, but §8 could say so explicitly.

### 4. Lean — correct, build status honest

The four theorems are trivial but correctly stated; I verified `interval_membership_iff` matches the Python interval algebra exactly (model.py `interval_diagnostics`). Scope is honestly limited to elasticity/interval algebra — it does **not** formalize the moment balance (report says so). Build evidence is candid: local build non-independent, fresh build timed out at 240 s (1257/2130 Mathlib jobs). That is weak verification, but it is accurately reported rather than claimed as passed.

### 5. Cross-file consistency — no mismatches found

Report table vs metrics JSON vs checks assertions: π_ch ceilings (0.218847%/0.242881%), π_total at 10⁹ (0.277268/0.277442), β 0.445, F_min 0.900827, F<0.95 at 10⁶, F<0.999 at 1.78×10⁴, 18.455% long-component share, 135 rows, π_co/neutral max 1.9955 ("about 2.0×") — all agree.

### Residual limitations
One-site diffusion with genic class selection; no linked-tract/hitchhiking dynamics (identified as the escape route, bounded but uncalibrated); calibration is proxy-based; closure verified to 1.8% only in scaled small-M regimes; Lean fresh-build unverified end-to-end.

**Major items: none. Minor items: 1–3 above.** APPROVE.
