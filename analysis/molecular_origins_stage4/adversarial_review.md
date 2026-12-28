# Stage 4 adversarial reviews

Independent read-only reviews (lunaroute/glm-5.3) of the Stage 4 package. File numbering follows the chronological review rounds; the blocker rounds are separately identified here.

- **Round 1** (`adversarial_review_round1_raw.md`, 2026-12-28T15:20:51Z–15:22:55Z): initial package; APPROVE. First completion audit raised six blockers (phase decomposition, finite-pop accumulator/phase normalisation, retained-neighbour linkage-off/sampling, thresholds, uncertainty/asymptotic calculation, Lean mechanistic bridge).
- **Round 2** (`adversarial_review_round2_raw.md`, 16:24:45Z–16:26:31Z): revision after first audit; APPROVE. Second completion audit raised four blockers (coverage-dependent joint copying, sampling-association separation/conservative claim, phase-product equilibrium/decomposition delta, stationary expectation bridge/scope).
- **Round 3** (`adversarial_review_round3_raw.md`, 17:23:10Z–17:26:50Z): revision after second audit (coverage masks/sampling RMS/phase product/pairFocalDrift); APPROVE. Third completion audit raised four blockers (exact microscopic law with unbiased half flux/no clipping/no double-count recombination, exact-chain CLI `print_raw` bug, LQ-aware expectation theorem, evidence/exploratory and covered-mismatch separation).
- **Round 4** (`adversarial_review_round4_raw.md`, 18:21:12Z–18:24:43Z): revision after third audit; APPROVE. Verified exact ordered-pair event map with unbiased half flux and nonnegativity/no clipping, corrected exact-chain CLI coverage validation, physical r_phys only, Lean LQ-aware stationary expectation theorem, and evidence-versus-exploratory/all-site-versus-covered-mismatch separation. Non-blocking: exact-chain assertion tightened to 2.0; clean reproduction pending (regenerated after commit).

Raw transcripts: `adversarial_review_round1_raw.md`, `adversarial_review_round2_raw.md`, `adversarial_review_round3_raw.md`, `adversarial_review_round4_raw.md`.


- **Round 5** (`adversarial_review_round5_raw.md`, 19:17:24Z–19:19:09Z): revision after fourth audit; APPROVE. Verified per-mask collective decomposition and A11/G00 example, high-precision uncompressed linkage-off equilibrium (success True, phase_corr4.219331e-9, independent full-state relative1e-12), covered mismatch/absD/D2 exposure separation and r_bp exploratory status. Non-blocking notes addressed: r_bp in exploratory list, ratio1.464–1.514 asserted, hp relative tolerance tightened.
