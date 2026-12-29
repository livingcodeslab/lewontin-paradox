**VERDICT: APPROVE**

## Verification of the three prior audit issues

**Issue 1 (empirical diversity denominator) — RESOLVED.**
- `stage2_empirical_core_directions.tsv` rows 2–3: Aegotheles albertisi core aligned denominators are now **991,990,865 / 991,624,786**, exactly the values the auditor required (the old 758,306,759/760,902,506 target_cols figures are gone).
- `empirical_audit.py:159–166` reconstructs the two_compartment.R core mask and asserts exact reproduction of `two_compartment_1mb.tsv`: max relative pi_core diff **4.77e-12**, aligned diff 1.77e-12, f_core diff 4.96e-13 (recorded in `stage2_empirical_denominator_summary.json` → `benchmark_core_denominator`).
- `empirical_audit.py:170–172`: asserts `len(fig)==82` and `outside.sum()==82` — **all 82 exact-pair species have benchmark pi_core outside the directional pi_snv range**, with Aegotheles pi_core 0.0061955 outside [0.0071659, 0.0074289].
- Core/genome fractions recomputed per species (`core_over_genome_min/max`, range **0.17275–0.96343**, 88/89 below 0.95) in `stage2_empirical_denominator_summary.json` and `stage2_empirical_denominator_per_species.tsv`.
- Provenance: SHA-256 for the reference script asserted at runtime (`empirical_audit.py:37`), plus full hash chains (window files, census, tree, variant_classes) in the provenance JSON.

**Issue 2 (numerical uncertainty) — RESOLVED.**
- `model.py:511–524`: `fixed_p_Q_high` now uses **Nseg=16384 with error_floor 1e-6**, with an in-code comment that the previous 512–8192 power-law fit was biased; `run.py:173` and `validation.py:299` both route through it.
- The combo24 counterexample: `stage2_stationary.tsv:7280` (combo 24, sw_g0.05_full, log10Nc=10.25) now stores **T = 0.0164299797308** with trunc_err 9.916e-7. Against the independent Jacobi value 0.016429862247 the residual is **1.18e-7**, comfortably inside the 1e-6 floor (the old stored 0.016430343305 was 4.81e-7 off; the re-solve removed the bias rather than merely widening the envelope).
- `stage2_validation.json`: `max_T_vs_stage7 = 2.815e-7 < 1e-6`; all **88/88 checks pass** (`all_validations_passed: true`), including interpolation checks (switching T error 1.52e-9, beta 1.38e-5).
- Correction-sign totals: `validation.py:139–157` compares against Stage 1 sign diagnostics and explicitly allows the two documented 1-point shifts (sw_g0.05_half, sw_g0.05_full); `stage2_metrics.json` records reference classifications matching both primary (343/168/97) and old one-sided (440/168) criteria.
- Classification counts propagated consistently: `stage2_metrics.json` and `stage2_checks.json` agree (608 defined, 11 missing roots, 22 missing scenarios).

**Issue 3 (feasibility vs. maximizing confusion) — RESOLVED.**
- `README.md:91–95` and `docs/biological-plateau-stage2.md:238–242` now state the zero-copying flag "records only where the constant-background maximum is attained, not where feasibility is possible."
- Uniform example: `mixture.py:330,392–396` evaluates every case at fixed f=0.10, p_bg=0.35, constant background 0.005; `checks.py:168–171` asserts **608/608 feasible**, composition min/max **0.4142923622295 / 0.4149557579835**, max diversity **0.0097005284** (< 0.00971), and `stage2_validation.tsv:63` shows max |β| **0.05227** (< 0.0632). All match the auditor's quoted envelope.
- The `const_max_at_zero_copying` flag retains the 243 count (`checks.py:161`) with corrected semantics; no "feasible only at zero copying" wording remains anywhere in the stage2 directory, docs, or the discoveries note (grep clean).

## Programmatic checks & reproducibility
- `checks.py` assertions cover all headline report numbers (status counts, 243/601/506/154/16/9, uniform example values, PGLS slopes/p-values, empirical core fractions); `stage2_checks.json` `all_checks_passed: true`.
- Clean-checkout evidence documented (38 hash matches, exit 0); no manuscript/release changes claimed, and checks read only committed stage2 files.

## Blocking defects
None found.

## Non-blocking notes
1. `adversarial_review_round3_raw.md:18` — combo49's β_hi is 0.081552 vs the auditor's quoted 0.0814 due to an added conservative finite-difference background-beta error term; conclusion unaffected (well under the 0.1 cap). Worth keeping the note visible.
2. Clean-checkout hash list (38 files) omits several `stage2_empirical_*` outputs and the empirical scripts (round3 note 2); these were regenerated and verified via `checks.py` exit 0, so reproducibility is evidenced, but README's "TSVs/JSONs are hash-tracked" (line 125–126) slightly overstates the list coverage.
3. `stage2_validation.json` `interpolation_beta_error` is 7.79e-6 against the general <5e-5 threshold but 1.38e-5 for switching against <2e-5 — margins are thin (≈30%); fine at current tolerances but worth monitoring if the beta cap tightens.
4. The 1e-6 error floor is a conservative envelope, not a per-row convergence certificate; the two directly verified anchor points (combo24 residual 1.18e-7, max_T_vs_stage7 2.8e-7) support it, but a future run could record per-row Nseg-doubling deltas for defense-in-depth.
