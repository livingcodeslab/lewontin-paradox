## Verdict: APPROVE

All blockers from the fourth completion-audit disapproval are substantively resolved. Detailed verification:

**Blocker 1 — Mechanistic per-mask derivation: RESOLVED.**
- `model.py:collective_decomposition` computes `B_b^C = u[(M_C(f))_b − x_b]` per mask via `copy_event_mask(f, kmax, cm)` — the mask event map is evaluated on the raw distribution and weights are applied only at the end (`wloc @ B_C`, `wloc @ CQ_C`, `wloc @ Bp_C`). No pre-averaging or double-averaging remains anywhere in the pipeline.
- `C_Q^C = 2Σ_b B_b^C·partner_b`, `B_p^C = Σ_{b∈S} B_b^C`, collective increments relative to mask 0 (`B_collective = B_total − B0`, etc.) all match the report §3 formulas exactly, including `ΔH_copy^C = 2(1−2p)B_p^C`.
- The 70%A11/30%G00 example is correctly coded (`fex[3]=0.7, fex[8]=0.3`); `expected_G = 2·U·δ·0.3·0.7 = 5.883612e-7` is asserted to machine precision against mask drifts `(+G, 0, 0, −G)`. Weighted total = (0.002855−0.905843)·G ≈ −5.3125e-7, matching the report's −5.313e-7 vs focal-only +5.884e-7. `stage4_collective_decomposition.tsv` records exactly these values with reinforce/cancel/oppose classifications.
- Identities and the C_Q generator are validated in `checks.py` on 200 random distributions (B vs `phase_decomposition` B, `ww @ B_C`, `cq_direct = 2·B·partner`), with residuals ~1e-23/1e-22 in `stage4_validation.json`. Reinforce/cancel/oppose/saturate regimes and fair-phase `G_k(H)` are consistently stated across report §3, design JSON, README, and discovery.

**Blocker 2 — Uncompressed linkage-off equilibrium: RESOLVED.**
- `stage4_deterministic_uncompressed_phase.tsv`: `success=True`, residual `1.349705e-22`, `pi_total=0.50109663096`, `phase_corr=4.21933118545e-9` (matches the auditor's value), `phase_cov=3.35399144e-12`, `neighbor_corr=9.70519253e-10`, plus single (1.0135936e-3) and multi (1.4312582e-3) hp rows. No `success=False` remains.
- `checks.py` requires `uncomp["success"].all()`, `residual < 1e-18`, asserts the auditor phase-corr value to 1e-13, and runs `independent_uncompressed_hp` — a separately coded full-state 50-digit mpmath ordered-pair map solve — agreeing to relative `1.017e-12` (validation JSON), consistent with the report's "~1e-12" claim.

**Blocker 3 — Exposure/evidence claims: RESOLVED.**
- Report §5 now says the second neighbour "roughly doubles the **neighbour contribution**", with total covered mismatch ratio 1.464–1.514x ("not 2x because the focal term is shared"); the erroneous 2x-total claim is gone.
- All-site absD/D2 vs covered-event absD_covered/D2_covered are computed and checked separately: exact chains include `absD_covered`/`D2_covered` with all |z| ≤ 2.0 (enforced `<= 2.0` in checks.py; max observed 1.365), and the design JSON records the auditor's values (Nc1e9 multi .006796/.006573 & .006824/.006600; d2000 .289201/.005806 & .314236/.005832) matching the report.
- `r_bp=1e-8` is listed under `exploratory_model_choices` in `stage4_design.json` ("already exploratory in Stage3; no new supporting evidence introduced") and flagged exploratory in the README; the report never claims evidence support for it.

**Cross-cutting verification:** `stage4_validation.json` `all_checks_passed: true`; independent Stage 2 quadrature 2.49e-7; min transition probability 1.85e-5 > 0 (no clipping); threshold separation (14 level, 13 elasticity, zero simultaneous for all four scenarios, asserted); deterministic roots (0.501094234/0.501095429/0.501096624/0.501096631, neutral 0.75, residuals <1e-18, independent BDF match <1e-10); convergence max |z| 2.08, duration 1.087, recombination sensitivity with both mismatch statistics; sampling-LD separation numbers all match report/TSV/JSON; suppression ranges and anchor thresholds match across report, design, and TSVs. The Lean module (`stationary_expectation_q_lower_bound` and supporting lemmas) contains no `sorry`/`admit` and matches the report's stated scope (pointwise generator identity as hypothesis, necessary-only, benchmark-only non-binding). Report/README/design/discovery are mutually consistent on the corrected model.

### Non-blocking notes
1. The report §2 explicit "exploratory model choices" list names the sign rule, K(2d), projection, interval-break, and compressed control, but not `r_bp=1e-8` by name (it is named in design JSON and README, and no evidence claim is made for it anywhere). Consider adding it to the §2 list for completeness.
2. The 1.464–1.514x covered-mismatch ratio appears in the report and discovery but not in README/design JSON and is not asserted in `checks.py` (it is derivable from `stage4_predictions.tsv`/`stage4_mismatch_phase.tsv` data).
3. `checks.py` enforces the independent mpmath agreement at the loose threshold `rel_lo < 1e-6` while the observed agreement is ~1e-12; the tight observed value is correctly recorded in `stage4_validation.json`, but a tighter assertion would pin the claim.
4. Exact-chain aggregate assertion thresholds are 4.5 while the report claims observed |z| ≤ 1.99; the observed data satisfies the tighter claim, which is verified only via the recorded TSV values (carried over from the prior round's note).
5. Clean-checkout full reproduction and the fresh non-cached Lean compile are still pending regeneration as stated; these must be confirmed with passing evidence at the completion audit before archiving.
