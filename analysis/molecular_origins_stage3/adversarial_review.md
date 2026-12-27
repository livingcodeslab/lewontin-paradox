# Independent adversarial review — Stage 3

- Reviewer model: `lunaroute/glm-5.3`, thinking `low`, ephemeral no-session.
- Reviewed state: uncommitted Stage 3 working tree on baseline `b4889f3` (content subsequently committed in the Stage 3 packaging commit).
- Verdict of initial pass: **REVISE** for one report-table transcription error; all code/TSVs/metrics/checks/Lean verified correct. The table and minor caveats were corrected before packaging; a confirmation pass is recorded separately.
- Provenance: `adversarial_review_evidence.json`; raw output: `adversarial_review_round1_raw.md`.

## Initial reviewer report (verbatim output)

# Stage 3 Adversarial Review — Linkage rescue of the molecular plateau

## Verdict: REVISE (one major report-table error; all code, TSVs, metrics, checks, and Lean artifacts are correct)

## 1. Mathematical correctness — verified

I independently recomputed the core objects and found no algebra errors:

- **Tract kernel**: w=(0.8154, 0.1846), q=(0.06099, 0.001381); K(1)=0.95149 ✓, K(20)=0.42040 ✓ (matches TSV to shown precision).
- **r_eff(1)** = r_bp + u(1−K) ≈ 1e-8 + 7.87e-6·0.048506 = 3.9174e-7 ✓.
- **s_eff**=2uδ=2.80172e-6 (direct) ✓; **B_sat(1e9)**=exp(−3.0725e-9/(2.52386e-6+3.917e-7))=exp(−1.0537e-3)=0.998947 ✓ (the denominator correctly includes r_eff).
- **Focal identity balance**: with diploid variance x(1−x)/2M and f=2q(1−q), the drift term is −Q/M and mutation +2ν(1−2Q); at C=0, Q(1/M+4ν)=2ν ⇒ Q=2Mν/(1+4Mν)=β/(2β+1) with β=2Mμ/3 ✓. The BGS closure M→BM gives exactly Q^L=Bβ/(2Bβ+1), reducing exactly to Stage 2 at B=1 ✓. Suppression fraction 1−Q^L/Q^U=(1−B)/(2Bβ+1) ✓ (at Nc=1e2: 1−B=9.6165e-4 = suppression_pi_co ✓; suppression_total=0.00032=(1−B)·Q_u/T ✓). C_link<0 ⇔ suppression, and the implied C is negative everywhere (checks assert C<0 on all linked rows).
- **No double counting**: s_eff carries Stage 2's F once; K(d) enters only r_eff; programmatically guarded (checks.py B-formula assertion).
- **Budget algebra**: required_B_for_level inverts Q=(1−H)Bβ/(2Bβ+1)≤target−H correctly (the r≥0.5 nan branch is unreachable at this target); the analytic constant-B elasticity bco=1/(1+2Bβ)−(H/(1−H))bch is the correct chain-rule decomposition, and beta_total=(H/T)bch+(Q/T)bco passes the share-weighted residual check (≤1e-10) across all 225 rows.
- **Small two-locus chains**: the matched genic map (Y=1: ×1+s(1−p); Y=0: ×1−sp) preserves total frequency exactly and gives p′=p+sp(1−p) — verified analytically; the r=0/r=0.5 exact suppression ratio agrees with B within 6.2% at M=4–12 (BGS overpredicts suppression, i.e., errors are in the conservative direction for a negative conclusion). s_eff/a≈900 across the grid, so the s≫a regime holds everywhere.

## 2. Numerical checks

Recomputed/verified: 22 level points (grid indices 0–21, crossover between 1.78e7 and 3.16e7), 13 elasticity points (1e10–1e13), zero simultaneous points for linked **and** unlinked; required-B range 4.342e-8–0.044097 (sat) / 3.899e-8–0.051823 (dir) matches metrics; actual/required 22.65–2.30e7 / 19.28–2.56e7 ✓; sweep B_max 0.04467/0.05012 at Nc=5.623e6 ✓; s_scale=0.01 ⇒ B=0.9927 ✓; r_bp sweep endpoints ✓; high-M limit Q_id→1/2, total→H+(1−H)/2=0.501174/0.501054 ✓; report §3 table matches summary/budget TSVs throughout.

## 3. Blockers

1. **MAJOR — docs/molecular-origins-stage3.md §4, "required s at r=0" column.** The six example cells (1.38e-11, 1.10e-12, 1.11e-13, 2.77e-15, 1.14e-12, 2.79e-15) contradict the TSV (`required_s_at_r0` = 5.65e-10, 3.96e-10, 3.05e-10, 1.81e-10; 3.91e-10, 1.80e-10), metrics (range 1.81e-10–9.84e-10), and §1 of the report itself. They are also internally inconsistent with the adjacent column: s_eff/4465 = 5.65e-10 ≠ 1.38e-11. The correct inversion is s_req = a/(−ln B_sim); e.g., −ln(0.004359)=5.438, 3.0725e-9/5.438=5.65e-10. Fix: replace the column with the TSV values. All downstream claims (2565–15557× factors, §1 text) are correct and unaffected.

## 4. Minor issues

2. §3 says max suppression occurs "at Nc=1e8"; the grid argmax is 5.623e7. Fix wording ("near 1e8, grid point 5.62e7").
3. §1 quotes 0.0441 (continuous inversion) while §4 quotes 0.0447 (grid sweep quantization) for the same quantity; add a one-line provenance note to avoid apparent inconsistency.
4. r_eff counts only neighbor-only conversion tracts as uncoupling [u(1−K)]; focal-only biased tracts also break LD and should arguably contribute, making r_eff up to ~2× larger. Effect on B is ~1e-4 relative and in the direction of *less* suppression — conservative, but the asymmetry should be stated in §2.2.
5. "The implied C_link is negative and satisfies the balance to 1.6e-15" is a consistency check by construction (C is defined by inverting the balance); the only independent validation of the BGS closure is the small-M chains at contrived parameters (μ=0.02, s=0.2). §2.4's honesty about the closure is good; add a caveat to §6 so this is not read as independent corroboration.
6. Figures: PDFs are not inspectable with the available read tooling (text/image only); readability unverified by this reviewer.
7. Lean: the three theorems are elementary but correct, match their claims, and are wired into the root import (`lean/src/LewontinParadox.lean`, last import). Fresh-build timeout (240 s, 1516/2131) is recorded honestly as an environment limitation — acceptable, but clean-build verification remains outstanding.
8. Tracked discovery note not yet present and clean-build evidence pending — noted separately, not blockers for this review.

## 5. Substantive assessment

The calibrated-mechanism failure is real and quantified accurately in code/metrics: B≈0.999 suppresses ≤0.092%, while simultaneous benchmarks require B down to 4e-8 at high census, with actual/required excess of 19–2.6e7×; level and elasticity ranges are disjoint with no crossover even in principle under constant B. Scope caveats (§8) are appropriate and the negative conclusion is properly uncertainty-bounded to the minimal one-neighbor BGS closure.

**Required for approval**: fix Blocker 1 (and preferably minors 2–5), rerun checks.py, and re-verify the §4 table against `stage3_suppression_budget.tsv`.
