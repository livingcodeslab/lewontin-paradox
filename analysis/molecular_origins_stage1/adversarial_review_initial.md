All verification complete. Here is my review.

---

# Adversarial Review — Stage 1 Molecular Origins (repairs)

**Verdict: REVISE** — the scientific core (gamma formulas, finite-population model, checks) is now correct and independently verified by me, but the repairs are **uncommitted**, the report contains **stale pre-repair numbers**, the clean-checkout evidence **certifies the old faulty generation**, and the independent adversarial-review artifact is an **empty placeholder**.

## Answers to review questions

**A. Gamma repair — code and outputs: PASS.** `genealogy_null.py:63–76` now evaluates the exact closed form `K1=1−a+a²eᵃE₁(a)`, `K2=1−2a−a²+a²(3+a)eᵃE₁(a)` in 50-digit mpmath; no asymptotic truncation remains. I re-derived both closed forms independently for Z~Γ(2,1) (density z·e⁻ᶻ): correct. Stored outputs contain chimpanzee `gamma_any`=0.203433397691 (my quadrature agrees to 1e-13) and screened both-fraction 0.267508520241 (~0.267509 ✓). I re-verified 40 random rows across all 4 models plus the extreme min-ρ species (Cyclura pinguis, ρ=7.1e-7, precisely the formerly broken large-a regime): max error 8.5e-13. `checks.py` now reads the stored production TSV and quadrature-verifies **every** row (no bypass), plus raw-histogram replay, legacy-table agreement, MC, and all aggregates. No remaining formula/binning problem found (bin-24 `upper()→∞` is conservative in the safe direction for the 497/514 lower-bound claim).

**B. Finite-population — mathematically coherent: PASS, one stale doc number.** I verified: (i) stationary density ∝ p^{α−1}(1−p)^{α−1}e^{γp} with α=2Ma, γ=2Ms_eff is the correct diffusion normalization for M=2N gene copies; (ii) I re-derived π₀=6Mμ/(3+8Mμ) via the JC coalescent — correct — and proved the identity H_id=2Mν/(1+4Mν) that makes the class+identity decomposition exact; my recomputed max relative error is 1.538e-9, matching the doc's 1.54e-9; (iii) the Kummer ratio in `checks.py` is correct; (iv) production Gauss-Jacobi matches my independent mpmath-Kummer evaluation at M=2e6, 2e7, 2e8 (γ up to 1121, a regime checks.py does **not** cover) to ≤7e-12; (v) the deterministic-root switch at M≥1e9 has error 7.6e-10 at the first affected grid point (M=1.122e9) — the "<1e-9" comment is accurate; (vi) E|D|=λ(I₀+I₁) matches direct Poisson-binomial sums to ≤5e-16; (vii) the §3.2 table matches `finite_population_summary.tsv` in all 9 rows; 303 rows, 45-point grid, summary = exact projections all confirmed. Limitations are stated honestly (scenario prototype, not fitted; component-specific not total plateau; demographic competitor produces the shallow slope). The conclusion that random-phase saturation does not flatten total diversity at calibrated parameters follows from the verified numbers — no overclaim found.

**C. Inventory — all three inaccuracies fixed: PASS.** (1) §A.7 explicitly disclaims E[T]=Θ(M) without uniform control assumptions; (2) §D gives both medians (0.003130 legacy core; 0.006680 agent-assembled) with the qualification requirement; (3) §C now separates paper proofs from §G conjectures with an explicit "Not yet established (do not cite as existing proofs)" list, and §B lists unformalized items including the Stage 1 Gamma formulas. No misclassification found.

**D. Operational evidence — partially supported; key artifact missing.** `operational_evidence.json` records fetch (head 679c8dd) and Lean build exit 0 with guard results and log sha256 (which matches the actual `lean_build.log`). Both timestamps are identical and the log shows "Replayed" jobs — a cached build; self-reported provenance, acceptable but weak. **The independent adversarial-review artifact does not exist**: `adversarial_review_raw.md` is 0 bytes and stage1 doc §4 is a placeholder ("summarised below after it returns"). Requirements for that artifact: reviewer identity/model provenance; exact commit and file hashes inspected; **independent recomputation** (quadrature/Kummer/MC) of headline numbers, not re-reading; explicit findings with file:line; PASS/FAIL per claim; and it must be regenerated against the final committed state.

## Numbered blockers

1. **Repairs are uncommitted.** `git status`: all repaired files are working-tree modifications (`M`) or untracked (`??`); HEAD is still 679c8dd (12:59), which contains the faulty-expansion code. Nothing in-repo certifies the current state. **Fix:** commit the repaired code, outputs, docs and regenerated evidence; push.
2. **Stale numbers in `docs/molecular-origins-stage1.md`** (pre-repair values contradicting the verified outputs that `checks.py` itself hard-asserts):
   - §2.3/§2.4: all-core median fraction explained any **0.2475** → actual 0.248126;
   - §2.3 IQR "**0.1379–0.4023** (any)" → actual 0.166057–0.402886; "0.1632–0.3165 (both)" q25 → 0.163815;
   - §2.3 "Gamma exceeds Poisson in **508/514** for any" → actual **514/514** (min excess 2.1e-4);
   - §2.4 long_shift fraction any **0.2753** → actual 0.285666;
   - §3.3 β_total(M) floors "**5.45e-5**/**5.40e-5**" → actual 1.095e-4/1.090e-4.
   **Fix:** regenerate these paragraphs from the TSVs (or have checks.py assert every doc number).
3. **`clean_checkout_evidence.json` certifies the pre-repair generation.** It records commit 3ff7470 with hashes (e.g. checks.py `41ef4885…`) that match **none** of the current files (checks.py is now `7ad1dbaf…`). Doc §6's claim that the *current* scripts pass a clean checkout is unsupported. **Fix:** re-run the git-archive reproduction at the new HEAD and regenerate the evidence.
4. **Missing independent adversarial-review artifact** (empty `adversarial_review_raw.md`, placeholder §4) — Stage 1's independent-verification requirement is unmet until it lands with the requirements listed under D.

## Major/minor issues

- §3.2 table header "β_total vs M": the demographic row reports β vs Nc (0.112; β vs M is 0.960) — mislabel.
- Demographic competitor's exponent (0.116768) is the observed survey slope, so slope-matching is true by construction; "illustrative" caveat present but the circularity should be stated explicitly.
- κ=3.47e-13 is numerically inert (M_eff=M/(1+3.5e-13)); K(20 bp) is an unexplained magic constant — derive or drop.
- Checks-coverage gap (harmless, verified by me): class heterozygosity is Kummer-checked only for 2Ms_eff<50 and root-checked only for M≥1e9; mid-γ rows rely on production quadrature alone — add a mid-γ Kummer check.
- Inventory §A.10 (Stage 1 Gamma occupancy) under "Established" while §B/§C say it is not Lean-checked or a paper theorem — placement tension, mitigated by inline caveats.

## Independently recomputed numbers

Chimpanzee gamma_any 0.203433397691 (err 1e-13); min-ρ species gamma (err ≤1e-16); 40-row gamma audit ≤8.5e-13; four-allele decomposition max rel err 1.538e-9; Kummer π_ch at M=2e6/2e7/2e8 (agree ≤7e-12); root−exact at M=1.122e9 = 7.6e-10; F Bessel vs Poisson-binomial ≤5e-16; all §2.3/§2.4/§3.2 table values, medians, counts (511/512/514/514/497/513), 191 screened, 303 rows.

## Adversarial checks for subsequent stages

1. Generate every doc number from verified outputs programmatically; make checks assert printed claims.
2. Tie clean-checkout/regeneration evidence to the commit it certifies (re-run after every code change).
3. Add mid-γ independent evaluation and a root-switch discontinuity check to the finite-population checks.
4. Fit the demographic exponent out-of-sample and state circularity; add a linked-selection (BGS) competitor.
5. Species-specific demography and bin-midpoint sensitivity for any-side (not only both-side) occupancy.
6. Require the adversarial-review artifact to contain independent recomputation with commit+hash provenance before Stage 1 closes.
