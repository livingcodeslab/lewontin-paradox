# Independent adversarial review — Stage 1 elasticity/prior-findings repair (round 4)

- Reviewer model: `lunaroute/glm-5.3`, thinking `medium`, ephemeral no-session.
- Reviewed committed state: `e4d172f` (scientific repair `2370d5d`, tracked discovery note `e4d172f`).
- Provenance: `analysis/molecular_origins_stage1/adversarial_review_evidence.json`.
- Verdict: **REVISE** solely for stale clean-checkout evidence after `2370d5d`; all four prior scientific objections (elasticities, inventory prior findings, deterministic balance, tracked discovery note) were independently verified as repaired. The author subsequently regenerated clean-checkout evidence against the packaging commit as recommended.

## Reviewer's report (verbatim output)

## Verdict: REVISE

One packaging-integrity blocker remains; all four prior scientific objections are substantively repaired and independently verified.

### Blockers

**1. Stale clean-checkout evidence contradicts the report's final-evidence claim (docs/molecular-origins-stage1.md:§4, §6; analysis/molecular_origins_stage1/clean_checkout_evidence.json).**
The evidence file was last regenerated at `94efb0e`, recording archive commit `aba1604`—i.e. **before** the elasticity repair `2370d5d`. I recomputed SHA-256 for all 20 hashed files at HEAD: **8 of 20 mismatch** (`checks.py`, `finite_population.py`, `finite_population_predictions/summary.tsv`, `finite_population_metrics.json`, `README.md`, `docs/molecular-origins-inventory.md`, `docs/molecular-origins-stage1.md`—exactly the files `2370d5d` touched). The report states the final evidence "is regenerated after packaging and hashes every compared tracked Stage 1 code/data/document/review file" and that scripts "pass in a clean git archive checkout; see clean_checkout_evidence.json"—both claims are false at HEAD. The prior review cycle treated stale clean-checkout evidence as REVISE-worthy; consistency requires the same here. (The note "Clean archive contained only Git-tracked files (no .pi directory)" also predates `e4d172f`, which force-added the discovery note.) **Fix:** re-run the clean-archive regeneration at `e4d172f` and commit the updated evidence; the live tree passes (below), so this is mechanical, not scientific.

### Independent recomputation (all passed)

**Objection 1 — elasticities. REPAIRED.** I reimplemented the model from the documented equations (mpmath Kummer ratio, exact two-state identity heterozygosity, neutral 4-allele limit) and differentiated w.r.t. log N_c by step-halving central differences:
- M=632455.532 (direct high, N_c=10^6.5): β_total → **0.5875540488** (h=10⁻⁴) vs stored 0.587554047818; the auditor's 0.587554 confirmed; coarse 0.618067 is gone from all committed outputs.
- M=2×10⁶: β_ch → **0.0006317077** vs stored 0.000631707698077 (auditor: 0.000632); 0.003571 gone.
- Component identity across all 303 rows: max |w·β_ch+(1−w)·β_co−β_total| = **9.7×10⁻¹²** (recomputed independently).
- M=2 row: β_total = **0.99999998 ≈ 1**, π_ch = 1.22898735×10⁻⁸. ✓
- I ran `checks.py` at HEAD: **both modules PASS** (Kummer rel. err 5.4×10⁻¹²; elasticity vs Richardson 3-point 7.8×10⁻¹²; identity 9.7×10⁻¹²; neutral limit 1.54×10⁻⁹; saturation 5.3×10⁻¹³; fixed point 3.9×10⁻¹²; demographic 1.0×10⁻¹¹), and its printed statistics match report §3.3 exactly. `checks.py` genuinely differentiates the continuous model with a *different* scheme (3-point + Richardson, h=2×10⁻³/10⁻³ vs production 5-point h=10⁻³), asserts the auditor reference values and the "five-point"/"h_logNc=1e-3" metrics string, and would catch coarse-grid or wrong-formula errors (per-row 60-digit Kummer, neutral-limit, Poisson-binomial and fixed-point re-derivations all have hard asserts).

**Objection 2 — inventory. REPAIRED.**
- Omnibus now correctly described: "tested **total diversity only**; 36 all-four-compatible pairs, β=0–0.1, σ 0.10–0.225, 4 at β=0, insufficient power" — matches plateau-joint-calibration-stage3.md (lines 45–50, 78–79). GC-conserving undercoverage now attributed to old-run conditional tail analyses + Stage 2 coverage (0.6514/0.7890), not the omnibus. ✓
- "29 improved / 1 tie (never worsened), π_co worsened 29/30" matches plateau-stage3.md ("π_ch loss never worsens, median −0.42%; π_co worsens in 29/30") and the prior auditor's profile reading. Minor: I found no *committed* per-fit profile TSV to recompute the 29/1 split directly (likely in gitignored run output); the inventory should cite the profile file path.
- Span attribution: I recomputed from `species_survey_protocol.tsv` (511 rows): π_g median **0.0056635**, span **2.202** orders (0.000443–0.0705065); π_c **0.0046555/2.218**; π_survey **0.0048835/2.202**; π_agent **0.0066798/3.875**; π_core (two_compartment_1mb.tsv) **0.00312993/3.368**. Every inventory number matches exactly; the old 0.0067+2.2-order conflation is explicitly retracted. Stage-4 numbers (28/28 simulation_limited, 395 conflicts/40 datasets, 13 flips persist, only *Hirundo* emptiness change, 3 confirmed contrasts) match plateau-mask-influence-stage4.md. ✓

**Objection 3 — deterministic balance. REPAIRED.** Report (line 239–240) now gives H_det = x(√(1+x²)−x), x=2a/s₀=2μ/(3uδ). I re-derived this analytically from a√(1−2H)=sH/2 and confirmed numerically: exact value **0.00218846785936**; diffusion Kummer at M=2×10¹² = 0.00218846785893 (4×10⁻¹³ finite-M gap, consistent); the old expression 2a/(s₀+2a) = 0.002188473 differs (rel. 2.4×10⁻⁶) and is no longer presented as exact. Reported W/S ceiling 0.218847% consistent. ✓

**Objection 4 — discovery note. REPAIRED.** `git ls-files` lists `.pi/dialectic/runs/d-20261227T124609-d028f4ff/discoveries/stage-1.md`; `git show --stat e4d172f` shows it committed (single-file, +20 lines) with the corrected findings (0.587554, 0.000632, 36 pairs, 29/1 tie, exact H_det, corrected survey columns, F=0.900827, ceiling 0.242881%). `git check-ignore` exits 1 (not ignored), so fresh clones/archives include it. ✓

### Major/minor issues

- **Minor:** `checks.py`'s independent-elasticity check reuses `fp_mod.predict_scenario` (shared model function; only the differencing differs). I closed this gap with a from-scratch reimplementation—values match—but the check itself would be stronger re-implementing the scenario function (it already re-implements Kummer/identity/saturation for the value checks).
- **Minor:** the 29-improve/1-tie split and the *Hirundo*/13-flip details are quoted from source reports/profiles without a committed per-fit table for independent recomputation; cite the artifact paths.
- **Minor:** report §3.2 "β_total ranges 1.000 to 8.10×10⁻⁵" is identical for direct and saturated high; metrics JSON confirms both minima (checked direct; saturated asserted via checks.py projection asserts).

### Residual limitations (acknowledged in report, not blockers)

Mean-field/diffusion prototype with illustrative scenario parameters (μ, u, δ not fitted); circular demographic competitor (slope match by construction—explicitly flagged); constant-size single-tree Gamma(2,1) baseline; cached local Lean build (not fresh-checkout); tract-mixture/binning sensitivity; component plateau ≠ total plateau.

### Recommended action

Regenerate `clean_checkout_evidence.json` against HEAD `e4d172f` (re-run the clean-archive commands; commit), adjust §4/§6 wording if needed, and cite per-fit profile paths for the 29/1 claim. With that single mechanical repair, this Stage 1 package would merit APPROVE: all four auditor objections are substantively and verifiably repaired.
