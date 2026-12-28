# Stage 3 adversarial review round7: REVISE

Reviewer: lunaroute/glm-5.3. Raw: `adversarial_review_round7_raw.md`.

## Verdict: REVISE

The scientific core of the revision is sound and honestly scoped. I independently re-derived the focal generator decomposition and it is correct: for focal-only observables the neighbor-flip mutation term and reassortment drift vanish exactly (Σ_y a(p_{b,1−y}−p_{b,y})∂_b f = 0; recombination term −r(x_b−x_b)∂_b f = 0), the additive genic selection term splits exactly into the Stage 2 class term plus s_eff Σ_b d_b ∂_b f with d_b = p_{b,S} − x_b y_S, and the WF second-order term collapses to the Stage 2 drift (Σ_{y,y'} p_{b,y}(δ−p_{b',y'}) = x_b(δ_{bb'}−x_{b'})). The symbolic check residuals ("0" for H, Q, T, class drift) confirm this. The lower bound (2μ/3)/(1/M+8μ/3+4s_eff) is respected in every TSV row (neutral sanity check: Q ≈ β(1−10β/3) > β(1−4β) = bound ✓); all §3/§4 numbers (weak-case 7.376809e-7/7.366998e-7, ratio 3.999985, max suppressions 0.003312/0.001749, deterministic limits 0.501094234/0.501214407 vs grid 0.501054/0.501174, roots 2.391e7/2.350e7 and 7.284e9/7.279e9, budget max 0.967209/0.967217, elasticities 0.88/0.73, covariance forcings −2.987e-10/−2.342e-5) match the TSVs and JSONs exactly. The neutral Lean theorem checks out (T = 6x/(3+8x), β = 3/(3+8x), T ≤ 0.01643 ⇒ β ≥ 0.9 is provable and numerically β ≥ 0.978). The conclusion is properly uncertainty-bounded. Two concrete blocking items remain:

### Blocking errors

1. **The withdrawn envelope is re-asserted in the shipped Lean module.** `lean/src/LewontinParadox/Stage3LinkageElasticity.lean` header: "that model is treated with exact finite-M chains and an explicit conservative uncertainty envelope in analysis/molecular_origins_stage3." This directly contradicts the revision's central withdrawal (`no_envelope: true` in `stage3_design.json`/`stage3_metrics.json`, report §1/§4, `model.py` docstring). The report explicitly cites this Lean module (§5); a reader following the citation encounters a false statement that the envelope exists. Delete the envelope clause from the module header.

2. **The `O(s/M)` linkage-off coupling claim is unsupported and contradicted by its own two data points.** Report §3 states "selection-before-reassortment leaves sampling-LD coupling of `O(s/M)`" and immediately gives discrepancies 5.49e-5 at M=4 and **6.84e-5 at M=5** — the discrepancy *increases* with M, while `checks.py` (comment above the `diffs` loop) asserts "the discrepancy against the matched four-base chain **decreases with M**." Two points in the wrong direction cannot support O(s/M); the correct statement is that the discrepancy is small (≤6.9e-5) and its M-scaling is undetermined. Remove the O(s/M) order claim and the "decreases with M" comment, or actually establish the scaling.

### Minor issues

- `checks.py`: `met = json.loads((OUT/'stage3_validation.json').read_text()) if False else json.loads((OUT/'stage3_metrics.json').read_text())` — dead conditional; simplify to the metrics load.
- `checks.py` writes both `stage3_small_eight_haplotype.tsv` and `..._validation.tsv` as byte-identical duplicates; drop one.
- `README.md` claims `run.py` writes `stage3_summary.tsv`; it does not (and no such file exists in the artifact list).
- Report §1's counterexample figures (diversity 0.001581, elasticity 0.0701 at Nc=1e6) have no reproducible artifact in the current tree (provenance appears to be in superseded round1–6 artifacts); either regenerate it as a small script or mark it explicitly as illustrative of the withdrawn construction.
- Report §5 says the figures include a "required-vs-elasticity diagnostic," but panel D of `fig_stage3_diversity_suppression` plots required suppression vs Nc (with a 10% reference line), not vs elasticity; align the description.
- Panel B of fig 1 (`pi_co`) drops the neutral curve while the legend/README imply component panels; consider whether the neutral `pi_co` component should also be shown for the "relative to neutral" comparison, or state that panel-level neutral comparison is total-only.

Both blocking items are one-to-few-line fixes; after they are applied I would approve.
