# Molecular origins of Lewontin's plateau — Stage 3 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 3, on
`research/plateau-dialectic-2026-12` from the audited Stage 2 baseline
`b4889f3`. Code and outputs are under `analysis/molecular_origins_stage3/`.

## 1. Question and supported conclusion

Can linkage to an explicit neighboring W/S polymorphism and shared tract
transmission rescue a low-diversity molecular plateau without direct
within-class preference or a population-size-dependent imposed reduction of
effective size?

**Supported conclusion: no under the calibrated joint linked model investigated.**
A single adjacent neighbor (`d=1 bp`, exploratory vertebrate recombination
`r_bp=1e-8` per bp) gives a finite-N linkage factor `B_N=0.998947` in the
tract-saturating model (`0.999038` direct). Total diversity is suppressed by at
most `0.0907%` (saturating) / `0.0836%` (direct) across the 45-point census grid.
The level benchmark `pi_total<=0.01643` holds only for `Nc<=1.778e7` (22 points)
and the elasticity benchmark `beta_total in [0,0.1]` holds only for
`Nc>=1e10` (13 points); these ranges are disjoint and there are **zero
simultaneous qualifying points**. More strongly, in the calibrated nonlinear
effective-size closure **no constant linkage factor `B in [0,1]` satisfies both
benchmarks at any of the 45 census points**: imposing enough suppression to meet
the level target drives the conditional-identity (and total) elasticity upward
towards 1 because reducing `M_eff=B M` also reduces the efficacy of focal class
selection. The minimum total elasticity attainable under the level constraint
is `0.5769` (saturating; `0.5772` direct), while the minimum total diversity
attainable under the elasticity constraint is `0.4511` (saturating; `0.4510`
direct). Linkage is therefore not merely a quantitatively insufficient
parameter choice: within this generator and closure, constant effective-size
suppression is structurally incompatible with simultaneous low level and low
slope.

## 2. Explicit joint four-nucleotide/neighbor model

### 2.1 Haplotypes, copying, mutation, recombination and tract coverage

The minimal explicit model has joint haplotypes `(b,y)`, with focal base
`b in {A,T,G,C}` (`A,T` in W; `G,C` in S) and neighbor class `y in {W,S}`.
Thus the state is eight haplotypes. Let `p_b` be the focal-base marginal,
`p_y` the neighbor-class marginal, `p_f` the focal W/S class frequency, and
`p_h` haplotype frequencies. The joint diffusion generator has three specified
parts:

1. **Copying/selection (no direct within-class preference).** The class-only
   genic drift is the additive marginal form calibrated in Stage 2, acting on
   both W/S indicators with the same single marginal coefficient
   `s_eff=2 u delta F(pi_ch)` (direct-bias controls use `F=1`):
   \[
   \dot p_h\big|_{\rm sel}
   = s_{\rm eff}p_h\left[(I_c(b)-p_f)+(I_y(y)-p_y)\right].
   \]
   The first-order discrete map used in exact finite-`M` checks is
   \[
   p_h^\ast = \frac{p_h[1+s_{\rm eff}((I_c(b)-p_f)+(I_y(y)-p_y))]}{Z},
   \]
   whose focal and neighbor class changes are `s_eff p_f(1-p_f)` and
   `s_eff p_y(1-p_y)` to first order. There is no term distinguishing `A`
   from `T` or `G` from `C`.
2. **Mutation.** Symmetric four-base Jukes–Cantor mutation at the focal site
   sends each base to each of the other three at rate `mu/3`, giving focal
   class-flip rate `a=2mu/3` and within-class mutation `nu=mu/3`; the neighbor
   class flips symmetrically at rate `a=2mu/3`. Thus focal mutation is
   class-symmetric and has no direct within-class preference.
3. **Recombination/shared-tract uncoupling.** Using the corrected
   event-weighted tract mixture `f=(0.99475,0.00525)`, means
   `m=(16.9,724.7) bp`, and covered-base weights
   `w_i=f_i m_i / sum_j f_j m_j` (length bias retained once in the spatial
   kernel), the co-coverage kernel is
   \[
   K(d)=\sum_i w_i e^{-q_i d},\qquad q_i=-\log(1-1/m_i).
   \]
   Physical recombination at separation `d` is
   `r_phys(d)=min(1/2,1-(1-r_bp)^d)`, and neighbor-only conversion events
   uncouple the pair with probability `u(1-K(d))`:
   \[
   r_{\rm eff}(d)=\min\!\left(1/2,\ 1-(1-r_{\rm phys}(d))(1-u[1-K(d)])\right).
   \]
   Reassortment acts on haplotypes as `p_h -> (1-r_eff)p_h + r_eff p_b p_y`;
   the continuous generator has LD flux `-r_eff D`. At `d=1 bp`,
   `K=0.951494` and `r_eff=3.9174e-7`; at `d=20 bp`, `K=0.420295` and
   `r_eff=4.762e-6`.

The default `d=1 bp` is the adjacent-neighbor case; separation is swept from
0 to 2000 bp. `r_bp=1e-8` per bp per generation is an exploratory typical
vertebrate recombination rate (swept from 0 to `1e-5`). The tract mixture,
`u=7.87e-6`, `delta=0.178`, `mu=4.608702686559481e-9`, and `s0=2.80172e-6`
are Stage 1–2 documented inputs.

### 2.2 Focal identity recursion, linkage contribution and covariance bound

Let `q` be a focal identity/class indicator frequency and `D=E[q b]-E[q]E[b]`
the linkage disequilibrium between focal identity and the neighbor W/S class
(`b=I_y`). The exact two-locus identity/class balance derived from the
generator above is
\[
 Q_{\rm id}\left(\frac{1}{M}+4\nu\right)=2\nu+2s_{\rm eff}C_{\rm link},
 \qquad C_{\rm link}=E[(1-2q)D],
\]
where `Q_id=2E[q(1-q)]` is the focal conditional same-class heterozygosity.
Linkage changes focal identity only through `C_link`; `C_link<0` is the
suppression condition. Since `|D|<=b(1-b)`, any admissible covariance satisfies
\[
 |C_{\rm link}| \le Q_{\rm id}/2.
\]
All 90 linked rows satisfy this bound directly (independent reconstruction
error `2.8e-15`); the maximum observed ratio `|C|/(Q_id/2)` is `1.86e-4`, and
`C_link` is negative throughout. It is therefore not reconstructed from an
unverified closure outside the probability bounds.

### 2.3 Finite-N linkage closure and connection to Stage 2

For a neutral focal identity factor linked to one selected W/S class with
mutation `a=2mu/3` and uncoupling `r_eff`, the asymptotic BGS factor
`exp[-a/(s_eff+r_eff)]` overstates suppression at small populations. We use
the finite-N selection-efficacy closure
\[
 g(Ms_{\rm eff})=\frac{(Ms_{\rm eff})^2}{8+(Ms_{\rm eff})^2},\qquad
 B_N=\exp\!\left[-\frac{a}{s_{\rm eff}+r_{\rm eff}}g(Ms_{\rm eff})\right]
 \quad(s_{\rm eff}>0;\ B_N=1\text{ if }s_{\rm eff}=0),
\]
and evaluate the focal four-allele conditional-Dirichlet law at
\[
 M_{\rm eff}=B_N M.
\]
The rationale is: (i) for `Ms_eff << 1`, expansion in selection variance gives
the second-order weak-selection limit `g ~ (Ms_eff)^2/8`, so linkage
suppression vanishes as selection becomes ineffective under drift; (ii) for
`Ms_eff >> 1`, `g -> 1`, recovering the standard BGS diffusional limit; and
(iii) the resulting nonlinear conditional law is
\[
 H=\pi_{\rm ch}(M_{\rm eff},s_{\rm eff}),\qquad
 Q_{\rm id}=\frac{\beta_{\rm eff}}{2\beta_{\rm eff}+1},\quad
 \beta_{\rm eff}=\frac{2M_{\rm eff}\mu}{3},\qquad
 \pi_{\rm co}=(1-H)Q_{\rm id}.
\]
`M_eff` is applied to the focal four-allele law, so linkage suppresses both the
focal class heterozygosity (through reduced selection efficacy when
`Ms_eff` is moderate) and the conditional identity component consistently.
When `B_N=1` and `s_eff>0`, this is **exactly** the matched Stage 2 unlinked
conditional-Dirichlet model. No Stage 2 association bound is reused: the linked
covariance `C_link` is obtained from the derived balance and checked against
both the balance and its probability bound. When `s_eff=0`, `B_N=1` and neutral
recovery is exact. As `r_eff` increases toward its maximal physical value
`1/2`, `B_N` approaches 1 (within `3.1e-7` at `r_bp=0.01`, and within `1e-7`
for `r_bp>=0.1` in the recovery checks).

**No double-counting.** `F(pi_ch)` is evaluated once in Stage 2 and enters only
`s_eff`; `K(d)` enters only `r_eff` in `B_N`. No extra `F` or coverage factor is
multiplied into the focal law. Checks assert that every linked row has the
same `s_eff` and `F_saturation` as its matched Stage 2 baseline and that
`B_N=exp[-a/(s_eff+r_eff)g(Ms_eff)]` with no second saturation factor.

**Scope and validation.** This is a controlled joint closure, not an exact
8-haplotype diffusion solution. It assumes one selected neighbor, additive
marginal class copying, symmetric mutation, and the tract/recombination map
above; mechanisms that change the generator (asymmetric mutation, direct
within-class preference, context/identity-dependent repair, multi-site linked
selection or imposed population-size-dependent `Ne`) are outside its scope.
Independent exact finite-`M` 8-haplotype Wright–Fisher chains with the matched
genic selection convention (`checks.py`; `stage3_small_eight_haplotype*.tsv`)
compare suppression magnitudes directly:
- Across 4 linked test cases (`M=4,5`, `mu=0.005–0.02`, `s=0.2`, `r=0–0.5`),
  the maximum absolute suppression-fraction error is `0.00145` for `Q_co`
  (`0.145` percentage points) and `0.00267` for focal class heterozygosity
  (`0.267` pp), versus mean error `0.0332` (3.32 pp) for the rejected
  asymptotic BGS closure (new mean error `0.000885`, 37.5-fold smaller).
- Neutral exact chains recover `Q_co` and `H_f` exactly independent of `r`
  (asserted `<=1e-12`); small-`M` finite-allele differences from the diffusion
  limit remain documented.
- The independent pointwise evaluator agrees with all 225 predictions to
  `5.1e-13`; independent 6-point elasticity agrees to `3.5e-12`.

## 3. Matched predictions across `Nc=1e2–1e13`

Selected rows from `stage3_summary.tsv` (full 225 rows in
`stage3_predictions.tsv`; 5 scenarios × 45 census points, `Ne=0.1Nc`,
`M=0.2Nc`; elasticities are converged five-point log-`Nc` derivatives).
`direct` uses `F=1`; `saturating` uses the Stage 2 event-frequency fixed-point
`F`.

| scenario | Nc | pi_ch | pi_co | pi_total | beta_total | B |
|---|---:|---:|---:|---:|---:|---:|
| neutral | 1e2 | 1.229e-7 | 6.145e-8 | 1.843e-7 | 1.000 | 1 |
| neutral | 1e9 | 0.355407 | 0.177703 | 0.533110 | 0.289 | 1 |
| neutral | 1e13 | 0.499980 | 0.249990 | 0.749969 | 4.07e-5 | 1 |
| unlinked direct | 1e8 | 0.002188 | 0.054604 | 0.056793 | 0.8562 | 1 |
| unlinked saturating | 1e8 | 0.002429 | 0.054591 | 0.057020 | 0.8526 | 1 |
| linked direct | 1e8 | 0.002188 | 0.054557 | 0.056746 | 0.8563 | 0.999041 |
| linked saturating | 1e8 | 0.002429 | 0.054540 | 0.056969 | 0.8527 | 0.998950 |
| unlinked direct | 1e9 | 0.002188 | 0.275080 | 0.277268 | 0.4451 | 1 |
| unlinked saturating | 1e9 | 0.002429 | 0.275013 | 0.277442 | 0.4447 | 1 |
| linked direct | 1e9 | 0.002188 | 0.274961 | 0.277149 | 0.4453 | 0.999038 |
| linked saturating | 1e9 | 0.002429 | 0.274883 | 0.277312 | 0.4450 | 0.998947 |
| unlinked saturating | 1e13 | 0.002429 | 0.498745 | 0.501174 | 8.10e-5 | 1 |
| linked saturating | 1e13 | 0.002429 | 0.498745 | 0.501174 | 8.11e-5 | 0.998947 |

At `Nc=1e9`, linked total is `0.277312` (saturating) versus unlinked
`0.277442` (relative difference `4.7e-4`); maximum suppression over the default
grid is `0.0907%` saturating and `0.0836%` direct. At high census, linked and
unlinked coincide to `<1e-6` relative because ordinary four-allele mutation
saturation (`pi_total -> 0.501174` saturating, `0.501054` direct; neutral
`0.75`) dominates and becomes insensitive to a small effective-size reduction.
Figures: `analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf`
and `fig_stage3_budget_linkage.pdf`.

**Limiting regimes.** At `s_eff=0`, `B_N=1` and neutral recovery is exact; at
`M->infinity` with `B_N>0`, `Q_id->1/2` and total tends to the ordinary
four-allele saturation value (not a low plateau); as `r_eff` increases toward
`1/2`, `B_N->1` within the stated tolerance. Conversely, in the hypothetical
constant-`B` family, letting `B->0` sends `M_eff->0`: both class and identity
diversity fall linearly with `M_eff`, and the total elasticity tends to `1`
rather than to a shallow plateau. This tradeoff is the source of the structural
incompatibility in §4.

## 4. Suppression budget for simultaneous level and elasticity benchmarks

The benchmarks `pi_total<=0.01643` and `beta_total in [0,0.1]` are diagnostic,
not empirical confidence bounds. For each of the 45 census points and both
direct/saturating calibrations we solved continuously (brentq, not grid
rounding) for the level-only maximum `B` (`required_B_level`) and evaluated the
full nonlinear `B` trajectory over a dense log-`B` grid (`B in [1e-18,1]`) with
continuous bracket refinement. Full table: `stage3_suppression_budget.tsv`.

| bias | Nc | pi_total unlinked / linked | beta_total unlinked / linked | B actual | B_level (level only) |
|---|---:|---:|---:|---:|---:|
| saturating | 1e8 | 0.057020 / 0.056969 | 0.85262 / 0.85268 | 0.998950 | 0.2350 |
| saturating | 1e9 | 0.277442 / 0.277312 | 0.44471 / 0.44496 | 0.998947 | 0.02350 |
| saturating | 1e10 | 0.463683 / 0.463647 | 0.07485 / 0.07492 | 0.998947 | 0.002350 |
| saturating | 1e13 | 0.501174 / 0.501174 | 8.10e-5 / 8.11e-5 | 0.998947 | 2.350e-6 |
| direct | 1e8 | 0.056793 / 0.056746 | 0.85624 / 0.85629 | 0.999041 | 0.2391 |
| direct | 1e9 | 0.277268 / 0.277149 | 0.44509 / 0.44533 | 0.999038 | 0.02391 |
| direct | 1e10 | 0.463554 / 0.463521 | 0.07489 / 0.07496 | 0.999038 | 0.002391 |
| direct | 1e13 | 0.501054 / 0.501054 | 8.10e-5 / 8.11e-5 | 0.999038 | 2.391e-6 |

Key findings:
- **Level-only qualifying range:** `Nc=100–1.778e7` (22 grid points).
- **Elasticity-only qualifying range:** `Nc=1e10–1e13` (13 grid points).
- **Disjoint gap:** `1.778e7 < Nc < 1e10`; **simultaneous linked points = 0**
  and **simultaneous unlinked points = 0**; there is no contiguous qualifying
  range.
- **No constant `B` works anywhere.** Continuous overlap tests at all 90
  mode × census rows find zero overlap between the level-feasible region
  (`B<=B_level`) and the elasticity-feasible region. The constant-`B` sweep
  (`stage3_constant_B_simultaneous.tsv`; 2,403 level-eligible checks over
  `B in [1e-12,1]` and 45 census points) finds **zero** simultaneous points for
  both calibrations. The minimum elasticity attainable while satisfying the
  level target is `0.5769` saturating (`0.5772` direct), far above `0.1`; the
  minimum total diversity attainable while satisfying the elasticity band is
  `0.4511` saturating (`0.4510` direct), far above `0.01643`. (At low census
  where `pi_total<=0.01643` already holds at `B=1`, the elasticity is near 1
  and no `B` can move it into `[0,0.1]` while keeping level low.)
- **Structural tradeoff, not a parameter-tuning shortfall.** The nonlinear
  conditional law gives the exact single-component relation
  `elasticity_id = 1 - 2 Q_id` (Lean theorem
  `elasticity_level_relation`). Reducing `B` suppresses `Q_id` but pushes its
  elasticity toward 1; monotonicity (`level_mono`, `elasticity_antitone`)
  formalizes the opposing directions. Thus lowering `B` enough to reach the
  low level benchmark cannot also lower the total elasticity to the shallow
  `[0,0.1]` band. The earlier quantitative 'required `B=4e-8–0.044`' and
  'required selection ~1e-10' statements came from a rejected identity-only
  BGS closure that violated covariance bounds and did not scale focal class
  selection; they are superseded and not used.
- **Actual calibrated suppression** is far weaker than the level-only
  requirement (`B_actual/B_level` from ~4.2 at `Nc=1e8` to ~4.3e5 at
  `Nc=1e13` saturating), and even if the level-only requirement were imposed,
  the resulting elasticity would remain >0.57. This reinforces that no
  self-consistent selection/mutation parameter choice inside this model
  rescues both benchmarks. Forcing a lower `B_level` by making selection
  weaker/background mutation larger would leave the elasticity failure intact
  and move outside the closure's regime.

## 5. Linkage sensitivity

From `stage3_linkage_sensitivity.tsv` (default `Nc=1e9` unless stated):

- **Separation** (`d=0,1,2,5,10,20,37,50,100,300,725,2000 bp`): saturating
  `B_N=0.998783` at `d=0`, `0.998947` at `d=1`, `0.999578` at `d=20`,
  `0.999899` at `d=2000`; suppression falls from `0.054%` at `d=0` to
  `0.0188%` at `d=20` and `0.0045%` at `d=2000`. Direct behaves similarly
  (`B_N=0.998904` at `d=0` to `0.999900` at `d=2000`). Thus taking strictly
  adjacent and fully co-covered loci (`d=0`) still gives only `~0.1%`
  suppression at the grid maximum (`0.1034%` saturating sensitivity maximum).
- **Recombination rate** (`r_bp=0` to `1e-5` per bp at `d=1 bp`, `Nc=1e9`):
  saturating `B_N` moves only from `0.998943` (`r_bp=0`) to `0.998947`
  (`r_bp=1e-8`) and `0.999762` (`r_bp=1e-5`); total suppression changes from
  `0.0470%` to `0.0469%` to `0.0106%`. The shared-tract conversion kernel
  dominates `r_eff` at adjacent sites; even at `r_bp=0` the residual
  tract-uncoupling term leaves `r_eff~3.8e-7`.
- **Selection scale** (`s_eff` scaled by `0.01–10` at `Nc=1e9`): even the
  strongest tested suppression (`s_scale=0.01`) gives `B_N=0.9944` saturating
  (`0.9942` direct) and only `0.249%` total suppression; scaling selection up
  to `10x` gives `B_N=0.99988` and `0.0053%`. All of these remain far from the
  level-only requirement and cannot satisfy the elasticity band.

## 6. Interpretation and claim boundaries

Within the explicit joint model, linkage to a single W/S neighbor and shared
tract transmission **cannot** rescue the molecular plateau without direct
within-class preference or an imposed population-size-dependent reduction of
effective size. At calibrated parameters the effect is `<0.11%` in total
diversity, and in the nonlinear effective-size closure any constant linkage
suppression strong enough to hit the level benchmark makes the total elasticity
steep (`>=0.577`), failing the shallow-slope benchmark. These results are
model-relative and diagnostic: the benchmarks are not empirical confidence
bounds; `r_bp`, one-neighbor truncation, additive marginal copying, and the
exact closure form are specified assumptions; finite-`M` exact chains show
bounded closure error rather than exact identity. Multi-site linked selection,
asymmetric mutation, identity-dependent repair or direct within-class
preference change the generator and are not covered by these bounds. No
mechanism-level claim beyond this minimal model is made.

## 7. Reproducibility and validation

Artifacts in `analysis/molecular_origins_stage3/`:
- Code/data: `model.py`, `run.py`, `checks.py`, `plot_stage3.R`, `README.md`,
  `stage3_design.json`; outputs `stage3_predictions.tsv` (225 rows),
  `stage3_summary.tsv`, `stage3_suppression_budget.tsv`,
  `stage3_linkage_sensitivity.tsv`, `stage3_constant_B_simultaneous.tsv`,
  `stage3_metrics.json`, `stage3_small_eight_haplotype.tsv`,
  `stage3_small_eight_haplotype_validation.tsv`, `stage3_validation.json`,
  figures `fig_stage3_diversity_suppression.{pdf,png}` and
  `fig_stage3_budget_linkage.{pdf,png}`.
- Checks (`checks.py`, all assertions pass): independent pointwise evaluator
  (separate mpmath/scipy/Bessel path) max error `5.13e-13`; independent
  6-point elasticity max error `3.48e-12`; covariance reconstruction max error
  `2.79e-15` and max `|C|/(Q/2)=1.86e-4`; neutral/unlinked/linkage-off
  recovery; no-double-counting `s_eff`/`F` identity; continuous level-root
  verification; zero-simultaneous structural assertions; exact finite-`M`
  8-haplotype chains and matched selection conventions. Lean module
  `lean/src/LewontinParadox/Stage3LinkageElasticity.lean` proves
  `elasticity_level_relation`, `level_mono`, `elasticity_antitone`,
  `level_le_threshold_iff`, `low_level_forces_high_elasticity`, and
  `level_ceiling_infeasible`; local `lake build` succeeded (2,123 jobs) and a
  fresh non-cached build attempt is recorded in `lean_build_evidence.json`.
- Independent adversarial review artifacts are recorded under
  `analysis/molecular_origins_stage3/adversarial_review*.md`: rounds 1–2 are
  historical reviews of the superseded first model attempt; round 3 approved
  the revised joint model, round 4 flagged one stale sentence value, and round
  5 approved the corrected final files. Packaging clean-checkout evidence is
  regenerated after the final revision commit.
