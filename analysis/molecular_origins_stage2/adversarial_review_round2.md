# Independent adversarial review — Stage 2 post-auditor repairs (round 2)

- Reviewer model: `lunaroute/glm-5.3`, thinking `low`, ephemeral no-session.
- Reviewed committed state: `0e569a4`.
- Provenance: `analysis/molecular_origins_stage2/adversarial_review_evidence.json`.
- Verdict: **REVISE** solely for a corrupted LaTeX control-character block in the high-M display formula (and unverified figure ticks in the read-only environment); all five prior scientific/verification objections were independently verified repaired. The corrupted block and minor wording values were corrected in the packaging commit, and figure tick labels were verified via PDF text extraction.

## Reviewer report (verbatim output)

## Verdict: **REVISE** (one blocker; everything else verified and sound)

I independently re-derived the core algebra and recomputed headline numbers. The five claimed repairs are substantively in place; one file-corruption blocker remains, plus the figure-tick fix I could not physically verify.

### Fix-by-fix verification

1. **exp(−λ) in tract formula — FIXED.** `model.py:saturation_factor` uses `ive` (which embeds e^{−λ}); `stage2_design.json` and report §2.3 now state `E|D_λ|=λe^{−λ}[I_0+I_1]=λ[ive_0+ive_1]`. Recomputed long-component share: 3.804675/20.61595 = 0.184550 ✓ (asserted to 1e−12).

2. **π_co limit — FIXED and correct.** I re-derived the stationary law from the generator: 1/M-copies diffusion with drift s·p(1−p)−a(2p−1), σ²=p(1−p)/M gives f ∝ p^{2Ma−1}(1−p)^{2Ma−1}e^{2Msp}, α=4Mμ/3, γ=2Ms_eff, exactly as claimed; conditional Beta(β,β), β=2Mμ/3; k=β/[2(2β+1)] ✓; Q=2k(1−E[H]) ✓ (I verified E[q_W]+E[q_S]=k(E[p²]+E[(1−p)²])=1−E[H]); Δ=−(k/2)E[H(1−2p)] ✓; recursion reduces to 2Mμ/(3+8Mμ) at s_eff=0, matching exact Dirichlet(2Mμ/3×4) neutral moments (π_ch=4Mμ/(3+8Mμ), π_co=2Mμ/(3+8Mμ), total 6Mμ/(3+8Mμ)) — all three confirmed independently. High-M: k→1/4 so Q→(1/2)(1−π_ch^lim) ✓. Recomputed x=(4μ/3)/S0=2.19327e−3; H_det=x−x²+x³/2=2.18847e−3 → π_co^lim=0.4989058 ✓; saturating fixed point 0.4987856 ✓. Sign argument (antisymmetry of H(1−2p) under e^{γp} tilt) is airtight; metrics show pi_co_over_neutral_min=1.0, max 1.9955 ✓.

3. **Independent elasticity check — ACCEPTABLE.** Genuinely distinct: 7-point h=2e-3 stencil vs 5-point h=1e-3 (different points), mpmath-Bessel saturation solver, Q=2k(1−H) route vs moment recursion; agreement 3.48e−12. Residual: H itself uses the same closed-form Kummer ratio (only library differs), and Q=2k(1−H) is algebraically equivalent to the recursion via class stationarity — so true independence rests on the quadrature and exact-chain checks. Not a blocker; note it.

4. **Thresholds/28.2×/53.3% — FIXED.** Continuous roots 3.6616/7.2836/7.2793×10^9 and 8e9 values 0.091876/0.091827 present in design.json, metrics, report §5, and hard-asserted in checks.py. Markov TSV: max rel_H=−0.5329 at M=4,s=1 (51.1% at M=12) ✓, max |rel_Q|=1.80% ✓, sign column positive ✓. Recomputed 0.463554/0.01643=28.213 and 0.463683/0.01643=28.221 ✓ ("not >30×" correct). Departures 0.56756/0.34784/0.34775 (1e9), 0.7865 (1e8), 2.6926/2.1972/2.2572 (1e6), max 2.700 at 1e2 all match the TSVs.

5. **Figure ticks — UNVERIFIABLE here.** Both PDFs' content streams are FlateDecode-compressed; raw read yields no tick text, and `plot_stage2.R` is outside my allowed file set. Cannot confirm; must be spot-checked by decompression or rendering before sign-off.

### Blockers

1. **`docs/molecular-origins-stage2.md:193–197` — corrupted control characters in the key display formula.** The file literally contains `\pi_{` + newline + `m co}` + tab + `o` + tab + `frac12(1-\pi_{` + newline + `m ch}^{\lim}) …` + tab + `ext{…}` — i.e. `\n`, `\t`, `\r` escapes were interpreted into literal newline/tab/CR (original: `\pi_{\rm co}\to\tfrac{1}{2}(1-\pi_{\rm ch}^{\lim})`, `\text{…}`). This is the *central repaired claim of fix #2* and renders broken. Rewrite the block with escape-safe LaTeX (avoid `\rm`, `\to`, `\tfrac`, `\text` backslash sequences, or author them as literal characters, e.g. `{\rm co}` → `\mathrm{co}` typed without processing). Also grep the manuscript for other `\n/\t/\r`-adjacent commands — I found no other corrupted block in this file.

### Major

2. **Figure tick-label fix unverified** (see #5 above) — confirm before packaging.

### Minor

3. Report §4 claims component-identity residual "1.67×10⁻¹² across all 135 rows"; `stage2_metrics.json` stores per-scenario max 1.73×10⁻¹² (neutral). The 1.67e−12 is checks.py's recomputation, not the TSV column max. Quote 1.73×10⁻¹² or say "≤1.8×10⁻¹²".
4. Report §5 "~42.6×": recomputed 0.699400/0.01643 = 42.54×. Say "~42.5×".

### Cross-file consistency (verified)

Report table, summary/predictions TSVs, metrics, design.json and checks.py assertions agree on every number I spot-checked (Nc=1e9 totals 0.2773/0.2774, β_total 0.44509/0.44471, F=0.900827, H_det, crossovers 1.7846×10⁶/1.0849×10⁹, first-F thresholds 1.78×10⁴/10⁶, π_co elasticity ≥0.8906 for Nc≤10⁸, neutral min 0.8027 at 10⁸). Lean module is a correct formalization of the share identity and affine interval inversion; build evidence honestly records the fresh-build timeout.

### Residual limitations

Discovery note tracking is not verifiable from the allowed file set (not referenced in report/README; check it is committed). Clean evidence pending regeneration, as stated. Independent elasticity shares the Kummer-ratio form for H; small-M chains use scaled parameters (μ=0.01, s=1) not production calibration; high-γ regime covered only by quadrature/deterministic limits; Lean fresh build incomplete. None of these undermine the negative conclusion, which I confirm: within this model π_co ≥ its neutral value at matched M, so W/S bias alone cannot produce a low total plateau.
