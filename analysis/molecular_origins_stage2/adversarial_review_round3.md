# Independent adversarial review — Stage 2 scope/note/small-M repairs (round 3)

- Reviewer model: `lunaroute/glm-5.3`, thinking `low`, ephemeral no-session.
- Reviewed committed state: `aa09388`.
- Provenance: `analysis/molecular_origins_stage2/adversarial_review_evidence.json`.
- Verdict: **APPROVE**, no blockers; minor cosmetic issues only.

## Reviewer report (verbatim output)

## Verdict: **APPROVE**

All three auditor issues are repaired at `aa09388`, verified against the specified files. No blockers. Details below.

### Issue 1 — Overgeneralized Δ criterion/bounds: **REPAIRED**
- `docs/molecular-origins-stage2.md` §1 ("Within the specified four-state diffusion generator…"), §3.3 ("The exact balance and bounds below apply only to the specified four-state genic diffusion (constant size, symmetric mutation, identity-blind class-only copying)") and §8 scope the balance, Δ criterion and `Δ_min/Δ_max` bounds exactly as demanded. External mechanisms (asymmetric mutation, within-class preference, identity/context-dependent repair, linked hitchhiking/background selection) are explicitly labeled as changing the generator, not bounded by these expressions, and as hypotheses requiring separate derivation — not established results.
- Mirrored in `stage2_design.json` (`association_bounds_scope`), `README.md` ("Scope of the moment balance and bounds"), and the discovery note ("not bounded by the Stage 2 Δ criterion or association bounds").
- The sign argument is internally consistent: g(p)=H(1−2p) antisymmetric, positive tilt ⇒ E_γ[g]<0 ⇒ Δ=−(k/2)E[H(1−2p)]>0; `checks.py` asserts `delta_closure ≥ −1e-15` across all 135 rows.

### Issue 2 — Discovery-note errors: **ALL THREE CORRECTED**
- x vs H_det: note now reads "x=2a/s0=2μ/(3uδ)=0.002193273 (0.219327%), giving H_det=0.002188468 (0.218847%)" — no longer conflated. I recomputed x=9.2174×10⁻⁹/4.20258×10⁻⁶=2.19327×10⁻³ and H_det≈x−x²+x³/2=2.18846×10⁻³. ✓
- Class fixation: note and docs §4 state π_co→(1/2)(1−π_ch)=0.498906/0.498786, totals 0.501094/0.501214, "not 1/2 exactly, and not S fixation" — retained-fixation explanation removed; asserted in `checks.py` to 1e-12 against `high_population_theoretical`. ✓
- F≥0.90: note and docs §4 state F(ρ=0.0029757307)=0.889137 (<0.90) and restrict the ≥0.90 claim to calibrated model predictions/grid (model F_min=0.900827, asserted in `checks.py`). ✓

### Issue 3 — Small-chain discrepancy: **REPAIRED AND ASSERTED**
- Docs §6 and the validation note explain normalized fitness `1+s` vs genic drift `s·p(1−p)`; deterministic difference 49.66% at s=1, μ=0.01 (H_WF=0.026137 vs H_diffusion=0.013157); max class-H discrepancy 53.3% at M=4, s=1 (~51% at M=12, s=1) — "predominantly a selection-model difference, not merely tiny-population error."
- Programmatic: `checks.py` asserts max-|rel_H| row is exactly (M=4, s=1) with value 0.5329139071559075 (tol 2e-10), and the deterministic mismatch −0.4966222302 (tol 2e-6). TSV confirms: rel_H(M=4,s=1)=−0.532914; det diff −0.496622; rel_H(M=12,s=1)=−0.5110.
- F observed median: asserted `abs(F_obs_med − 0.8891367324108086) ≤ 2e-10` and cross-checked against `stage2_metrics.json`. ✓
- Sign claim at matched M: `exact_Q_selected_minus_neutral>0` column asserted per M; TSV values 0.000341/0.002611/0.006157 all positive. ✓

### Independent recomputations (spot-checks)
- S₀=2·7.87e-6·0.178=2.80172×10⁻⁶ ✓; Nc(Ms₀=1)=1/(0.2·S₀)=1.7846×10⁶ ✓; Nc(Mμ=1)=1.0849×10⁹ ✓
- Neutral total at Nc=10⁹ (M=2×10⁸, Mμ=0.92174): 6Mμ/(3+8Mμ)=0.53309 ✓ (0.533110 reported)
- Long-component share: 3.804675/20.61595=0.184550 ✓
- First in-range excess: 0.463554/0.01643=28.213× ✓ ("~28.2×, not >30-fold")
- π_co/neutral max 1.9955 (metrics) matches "up to about 2.0×" ✓
- Cross-file consistency: design JSON ↔ docs ↔ checks ↔ validation JSON ↔ TSV ↔ discovery note agree on all headline numbers (49.66%, 53.3%/0.532914, 0.889137, continuous roots 3.6616/7.2836/7.2793×10⁹, grid starts 5.623×10⁹/10¹⁰, 14/13/13 counts).

### Major issues
None.

### Minor issues
1. `run.py` (~line 108): dead expression `contiguous_ranges(...) if False else []` immediately overwritten by the correct both-condition computation — cosmetic.
2. `checks.py` (deterministic-diff assertions): the signed and absolute assertions of `det_large_pop_rel_diff` are redundant duplicates; harmless.
3. Docs §6 rounds 53.29% → "53.3%" while asserting 0.532914; consistent, but the exact value appears only in code/TSV.

### Residual limitations (documented, acceptable)
- One-site diffusion; no calibrated linked-tract hitchhiking/background-selection or mutation-asymmetry model (correctly flagged as open questions, not bounded claims).
- High-γ regime (γ up to ~10⁷) not reachable by exact Markov chains; covered by independent quadrature and deterministic limits.
- Fresh non-cached Lean build timed out (1257/2130 Mathlib targets, exit 124); local build cached — recorded honestly in `lean_build_evidence.json`.
- Proxy (bird/fish μ, human u, δ) calibration is scenario input, not fitted species parameters.
- Figures/clean-checkout evidence pending post-review update (per review plan, not a blocker).

The Δ sign proof, bounds scoping, tracked-note corrections, and small-M chain explanation are all now precise, cross-consistent, and programmatically asserted. **APPROVE.**
