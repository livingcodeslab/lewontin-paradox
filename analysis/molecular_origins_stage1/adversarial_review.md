# Independent adversarial review — Stage 1 repairs

- Reviewer model: `lunaroute/glm-5.3`, thinking `medium`, ephemeral no-session process.
- Command and provenance: `analysis/molecular_origins_stage1/adversarial_review_evidence.json`.
- Reviewed committed state: `297e897` (repaired artifacts in `128ac79`; clean-checkout
  evidence in `297e897`). The packaging commit adds this review, its raw output and
  evidence JSON, and fixes one typo/minor wording flagged by the reviewer.
- Final verdict: **APPROVE**, conditional on the packaging commit. The earlier
  adversarial pass (`adversarial_review_initial.md`) returned REVISE for
  uncommitted repairs, stale report numbers, stale clean-checkout evidence and a
  missing review artifact; those blockers were addressed before the final pass.

## Reviewer's final report (verbatim output)

# Adversarial Review — Stage 1 Molecular Origins (final)

**Verdict: APPROVE** — conditional on the imminent packaging commit (see conditions below). The scientific core verifies independently end-to-end; the four previous blockers are resolved.

## 1. Stale numbers (previous blocker 2): FIXED

All previously flagged values now match the TSVs, and I recomputed each from `genealogy_null_by_species.tsv` / `_summary.tsv` / `finite_population_predictions.tsv`:

- all-core median fraction explained any **0.248126** (report 0.2481 ✓), both 0.230906 → 0.2309 ✓
- IQRs **0.166057–0.402886** (any), **0.163815–0.316494** (both) → report 0.1661–0.4029 / 0.1638–0.3165 ✓
- **514/514** Gamma>Poisson, both any and both (min any excess 0.000208 ✓); obs>Gamma 511/512 ✓; bin bounds 497/513 ✓
- long_shift any **0.285666** → 0.2857 ✓; screened both 0.267509 ✓; chimp gamma_any **0.203433397691** ✓ (my mpmath quadrature: err 1.05e-13)
- β_total(M) floors **1.095e-4 / 1.090e-4** ✓ (recomputed 1.09517e-4 / 1.08975e-4)
- demographic elasticity now labelled "0.960 vs M; 0.112 vs Nc" ✓; circularity caveat now explicit ("by construction… not independent evidence") ✓; κ now explained (K₂₀ = coverage kernel at 20 bp = 0.420295; κ = (2uδK₂₀)²/4 = 3.4666e-13, scenario sensitivity, negligible) ✓.

All 9 rows of the §3.2 table and the other three §2.4 rows match the TSVs exactly. One digit is wrong: **§2.4 line 122, long_shift both fraction "0.3678" vs TSV 0.368001 → 0.3680** (the adjacent text at line 127 correctly says 36.8%). Stale/typo digit, immaterial to conclusions.

## 2. Clean-checkout evidence (blocker 3): FIXED

`clean_checkout_evidence.json` records commit **128ac79** exactly; I recomputed SHA-256 for all 14 listed files — **all 14 match the current tracked files**; `files_compared: 14` matches the list length; exit codes (0/0/0), commands, and the note that only the evidence file is added in the subsequent commit are accurate (297e897 touches only that file). I also reran `checks.py` myself: **exit 0**, quadrature max errors 1.28886e-12 / 8.59368e-13 and MC 0.29973/0.11452 — exactly the numbers claimed in §2.2.

## 3. Gamma and finite-population mathematics: NO ERRORS FOUND

- I re-derived both closed forms for Z~Γ(2,1): E[Z/(Z+a)]=1−a+a²eᵃE₁(a), E[(Z/(Z+a))²]=1−2a−a²+a²(3+a)eᵃE₁(a) — **correct**; mpmath quadrature agreement to ~1e-40. Production uses 50-digit mpmath, no asymptotic truncation.
- Historical claim verified: diffing the 679c8dd vs current TSV gives **exactly 392 rows differing >1e-9, exactly 103 primary-model species** — the §2.2 sentence is accurate.
- Kummer expression α/(2α+1)·M(α+1,2α+2,γ)/M(α,2α,γ) re-derived algebraically — exact consequence of the stationary density. π₀=6Mμ/(3+8Mμ) re-derived via the JC coalescent backward chain — exact. Neutral decomposition max relative error recomputed: 1.5379e-9 (report: 1.54e-9 ✓).
- New mid-gamma mpmath-Kummer (7.6e-10) and root-switch (root−exact 2.3e-15; switch-point continuity 7.6e-10) checks exist in `checks.py` and pass; 303 rows = 4×45+3×41 (M≥2 filter) ✓; saturation, elasticity, summary-projection and demographic-slope checks all pass on my rerun.

## 4. Inventory and Lean evidence: HOLD

- The three prior corrections hold in text: §A.7 disclaims E[T]=Θ(M); §C separates paper proofs from §G with the "do not cite" list; §B lists unformalized items including the Stage 1 Gamma formulas.
- I independently verified the §D medians: legacy π_core median **0.00312993** (511 rows) and π_agent median **0.00668** ✓.
- Lean: my own grep found **0 sorry/admit, 0 axiom declarations** in `lean/src`; `lean_build.log` SHA-256 matches `operational_evidence.json`; exit 0, 2,121 jobs, 35 warnings, 0 errors.

## Numbered issues

1. **(Major, packaging condition)** `docs/molecular-origins-stage1.md:259` references `adversarial_review_evidence.json` — **this file does not exist** in the repo. The packaging commit must add it (first review's command/timestamp/output hash) or amend the sentence. Also, `adversarial_review_raw.md` currently holds the *first* (REVISE) review; per §4 it must be replaced by this final review's output, together with `adversarial_review.md`.
2. **(Minor)** `docs/molecular-origins-stage1.md:122`: 0.3678 → 0.3680. Fix in the packaging commit.
3. **(Minor, pre-existing)** §1 "full lake build": the log shows "Replayed" cached jobs; provenance is self-reported. Acceptable but weak — unchanged from first review.
4. **(Minor wording)** §3.1 "reproduces the exact… expectation to numerical precision": the 1.54e-9 residual is an O(ν) analytic approximation effect (a₀=ν(1−ν), M−1), not floating-point noise. The number is disclosed, so this is only loose phrasing.

## Residual limitations to carry to Stage 2

- Gamma(2,1) baseline is a constant-size, single-local-tree approximation: no recombination within tracts, local-tree variation, demography, mutation heterogeneity, or mask effects; ~75% of the median excess remains unexplained; it is a neutral baseline, not a copying-bias test.
- Tract-mixture calibration is a first-order uncertainty (both-side explained spans 7.9–36.8% across mixtures); bin-midpoint sensitivity was checked for both-side only, not any-side.
- Finite-population model is a mean-field scenario prototype with illustrative parameters; its result is component-specific (not total) plateau; the demographic competitor is circular by construction and needs out-of-sample fitting; species non-independence and the `?` species row are unresolved.
- Doc numbers are not programmatically asserted against TSVs (issue 2 slipped through); Stage 2 should generate report numbers from outputs and have checks assert them.
- Lean provenance should be strengthened (fresh non-cached build in evidence).

**Independently recomputed:** chimp gamma_any 0.203433397691 (1.05e-13); all §2.3/§2.4/§3.2 table values; 511/512/514/514/497/513/191 counts; 392 rows/103 species (historical diff); 4-allele decomposition 1.5379e-9; Kummer/root/mid-gamma/saturation/elasticity errors; κ=3.4666e-13; β ranges 1.00328→1.09517e-4 and 1.00328→1.08975e-4; demographic 0.10432–0.115999; legacy/agent medians 0.00312993/0.00668; 14/14 evidence hashes.

**APPROVE**, provided the packaging commit: (a) adds `adversarial_review.md` + final `adversarial_review_raw.md`, (b) adds `adversarial_review_evidence.json` or fixes line 259, and (c) ideally corrects line 122.
