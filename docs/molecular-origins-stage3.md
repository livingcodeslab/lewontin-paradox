# Molecular origins of Lewontin's plateau — Stage 3 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 3, on
`research/plateau-dialectic-2026-12` from the audited Stage 2 baseline
`b4889f3`. Code and outputs are under `analysis/molecular_origins_stage3/`.

## 1. Question and uncertainty-bounded conclusion

Can linkage to a neighboring W/S polymorphism and shared tract transmission
rescue a low-diversity molecular plateau without direct within-class preference
or an imposed population-size-dependent reduction of effective size?

**Conclusion: unresolved across the intermediate finite-population range
`Nc~1e5–1e13`; the earlier negative claim and the multiplicative envelope are
withdrawn.** However, the explicit eight-haplotype generator is solved and its
focal identity decomposition is exact (§2); exact finite-`M` chains and exact
deterministic limits establish the accessible regimes (§3, §6); and diagnostic
benchmarks show that a linkage mechanism would have to suppress total diversity
by up to `96.72%` where the elasticity band is met (§4). We do not have
controlled linked predictions or bounds on linked elasticity across the eleven
decades of finite populations. Pointwise diversity envelopes cannot bound
elasticity (a counterexample profile within the withdrawn construction (auditor-supplied
illustration; no current-tree artifact) gives diversity
0.001581 and elasticity 0.0701 at `Nc=1e6`), and no controlled estimate is
claimed. The mechanism is neither demonstrated to rescue nor excluded across
intermediate populations.

## 2. Explicit eight-haplotype joint model and exact focal generator

State is eight haplotypes `(b,y)`, focal base `b in {A,T,G,C}` with
`F=I_c(b)` (S for G,C), neighbor W/S class `y in {W,S}`, `Y=I_y(y)`. Let `p_h`
be haplotype frequencies, `x_b=sum_y p_{b,y}`, focal class `p=x_G+x_C`,
neighbor class `y_S=sum_b p_{b,S}`, and `d_b=p_{b,S}-x_b y_S`.

Joint generator:
1. **Copying/transmission:** class-only additive genic drift
   `b_h = s_eff p_h[(F_h-p)+(Y_h-y_S)]`, `s_eff=2u delta F(pi_ch)` evaluated
   once via the Stage 2 saturation fixed point; no direct within-class
   preference. Exact finite-`M` chains use the matched linear genic map.
2. **Mutation:** focal symmetric Jukes-Cantor (`mu/3` to each other base; class
   flip `a=2mu/3`, within-class `nu=mu/3`) and neighbor symmetric class flip
   `a=2mu/3`.
3. **Shared-tract recombination/uncoupling:** corrected event-weighted mixture
   `f=(0.99475,0.00525)`, means `m=(16.9,724.7) bp`, covered-base weights
   `w_i=f_i m_i/sum f m`, `q_i=-log(1-1/m_i)`,
   `K(d)=sum_i w_i exp(-q_i d)`, `r_phys(d)=min(1/2,1-(1-r_bp)^d)`,
   `r_eff(d)=min(1/2,1-(1-r_phys)(1-u(1-K(d))))`; reassortment drift
   `-r_eff(p_h-x_b y_y)` with target product `x_b y_y`. Default `d=1 bp`,
   exploratory `r_bp=1e-8` per bp (swept 0–1e-5); at `d=1`, `K=0.951494`,
   `r_eff=3.9174e-7`.

**Exact focal identity recursion.** For any focal-only observable `f(x)`:
\[
 L_{\rm full} f(x) = L_{\rm Stage2}^{(s_{\rm eff},\mu)} f(x)
 + s_{\rm eff}\sum_b d_b\,\partial_b f(x).
\]
`L_Stage2` is the Stage 2 four-allele operator (focal symmetric mutation,
drift `1/(2M)`, focal class selection `s_eff x_b(F_b-p)`). This identity is
verified symbolically with residual exactly zero for unconditional
`H=2p(1-p)`, `Q_co=2(x_Ax_T+x_Gx_C)`, `T=H+Q_co`, and class drift
`L_full p = s_eff[p(1-p)+D_fy]+a(1-2p)` (`checks.py: symbolic_generator_identity`).
Thus we do not condition identity on class or assert a scalar exact balance.
The linkage covariance terms are evaluated directly from joint stationary
haplotype ensembles of exact eight-haplotype chains: at `M=4, mu=.001, s=.01,
r=0` the forcing is `-2.987e-10` for `Q_co` and `-5.968e-10` for `H`; at
`M=4, mu=.02, s=.2, r=0` it is `-2.342e-5` and `-3.327e-5`, opposite to the
positive Stage 2 mutation/drift terms. Discrete-WF residuals against the
continuous generator are `O(mu,s,r)` and reported; the exact identity is at
generator level. `F` is evaluated once and `K(d)` enters only `r_eff`; there
is no double counting. Dropping the linkage term recovers Stage 2 exactly; no
Stage 2 association bounds are reused.

**Rigorous generator lower bound.** Coordinatewise focal selection drift is at
least `-2s_eff x_b`; stationarity then implies (auditor's bound)
\[
\pi_{\rm co}\ge \frac{2\mu/3}{1/M+8\mu/3+4s_{\rm eff}}
\]
(all predicted rows satisfy it; at `Nc=100` direct lower bound
`6.14356e-8`). This bound is too weak by itself to exclude a plateau.

## 3. Exact finite-`M` linked results and limiting regimes

Exact eight-haplotype Wright-Fisher stationary chains (matched additive genic
selection, symmetric mutation, reassortment) are solved for `M=4,5` in ten
cases (`stage3_small_eight_haplotype_validation.tsv`):
- Auditor weak case `M=4, mu=.001, s=.01, r=0`: relative `Q_co` suppression
  `7.376809e-7`, total suppression `7.366998e-7` (magnitudes, not near-unity
  ratios). Weak-selection scaling is second order: ratio `3.999985` for `s`
  vs `s/2`. Neutral invariance to `r` is `6.9e-18`.
- Across all exact cases, maximum relative `Q_co` suppression is
  `0.003312` (0.331%) and maximum total suppression `0.001749` (0.175%).
- **Linkage-off limitation:** production `r_eff` is capped at `1/2`, and no
  exact linkage-off state exists at that cap. Even at the discrete-chain
  reassortment maximum `r=1`, selection-before-reassortment leaves a small sampling-LD coupling: the
  eight-haplotype chain differs from a matched four-base chain by `5.49e-5` at
  `M=4` and `6.84e-5` at `M=5` (`mu=.02, s=.2`); the discrepancy is at most
  `6.9e-5` and its M-scaling is undetermined. We therefore do not claim exact
  linkage-off recovery; this is an open limitation, not a demonstrated recovery.
- **Exact infinite-population limit (`M->infinity`):** the unique product
  deterministic fixed point `p_{b,y}=x_b^* y_y^*`, `D_fy=0`, satisfies the full
  8-haplotype ODE for linked and unlinked models: direct
  `pi_ch=0.002188468`, `pi_co=0.498905766`, `pi_total=0.501094234`; saturating
  `0.002428813`, `0.498785593`, `0.501214407`
  (`stage3_deterministic_limits.tsv`). These are distinct from finite-grid
  `Nc=1e13` totals `0.501054`/`0.501174`; no finite endpoint is reported as the
  infinite limit. Linked suppression vanishes at this deterministic limit.
- Exact chain sensitivity (`stage3_exact_chain_sensitivity.tsv`, `M=4,
  mu=.02, s=.2`, `r=0..1`) shows positive suppression decreasing with `r`;
  selection sweep `s=.001..0.2` at `r=0` shows increasing suppression, maximum
  total suppression 0.175%.

## 4. Matched Stage 2 predictions and diagnostic suppression required

The Stage 2 unlinked curves (neutral, direct, saturating) are exact across 45
points `Nc=1e2–1e13` (`Ne=0.1Nc`, `M=0.2Nc`; `stage3_predictions.tsv`,
). Selected values: at `Nc=1e9` direct total `0.277268`
(`pi_ch=0.002188`, `pi_co=0.275080`), saturating total `0.277442`
(`0.002429`, `0.275013`); at `Nc=1e13` direct `0.501054`, saturating
`0.501174`, neutral `0.749969`. These are matched unlinked controls, not linked
predictions.

Diagnostic suppression budget (`stage3_suppression_budget.tsv`; purely asks
what suppression of total diversity would be needed, not whether linkage
provides it):
- Unlinked level range `Nc=100–1.778e7` (22 points; continuous root
  `2.390971e7` direct / `2.350055e7` saturating) and elasticity band
  `Nc=1e10–1e13` (13 points; continuous `beta=0.1` root `7.283615e9` direct /
  `7.279289e9` saturating) are disjoint; `simultaneous_unlinked_points=0`.
- Required total suppression `S_req=max(0,1-0.01643/pi_total_unlinked)` reaches
  `0.967209` direct and `0.967217` saturating; at the elasticity crossover it is
  already `>96.3%`. A constant positive total suppression leaves log-log
  elasticity unchanged (Lean theorem), so it cannot move the elasticity range.
- At `Nc=1e6–1e7`, where unlinked level already holds, unlinked total elasticity
  is `0.88`/`0.73` direct (Stage 2). Exact linked chains are only `M=4,5`; no
  controlled statement is made about linked elasticity here.
- Erroneous old statements (required `B=4e-8–0.044`, selection thresholds
  `~1e-10`, envelope-based `21%` cap, nominal linked predictions violating the
  generator lower bound, and `−47.7%` sensitivity) are withdrawn. Exact
  lower-bound violation at `Nc=100` direct nominal (`6.13312e-8 < 6.14356e-8`)
  was real and is why nominal predictions are removed.

## 5. Presentation, reproducibility, Lean and open gaps

Figures `fig_stage3_diversity_suppression.{pdf,png}` and
`fig_stage3_budget_linkage.{pdf,png}` show neutral, unlinked direct/saturating
component and total diversity (explicit color legends and component panels
`pi_ch`/`pi_co`/`pi_total` (neutral included for total and `pi_co` comparison)), total elasticity with the `[0,0.1]` band,
diagnostic required suppression vs Nc, and exact finite-`M` chain sensitivity.
Suppression relative to neutral is explicitly reported: exact small-M total
suppression relative to unlinked (`0.175%` max) and exact neutral invariance;
no grid linked-vs-neutral suppression is claimed.

Checks (`checks.py`, all pass): symbolic exact generator identity; joint
haplotype covariance terms; exact 8-hap chains including weak case and `O(s^2)`
scaling; four-base vs 8-hap finite-M comparison reported as a limitation;
independent Kummer/Bessel pointwise error `4.95e-13` and 6-point elasticity
error `1.27e-12`; rigorous `q_lower_bound` respected; continuous Stage 2 roots;
deterministic limits; exact chain sensitivity. Lean module
`Stage3LinkageElasticity.lean` proves constant total-suppression elasticity
invariance, weighted component-elasticity bounds, neutral level-forces-steep-
elasticity (`T=6x/(3+8x)<=0.01643 => beta>=0.9`), and level ceiling
infeasibility; scope is diagnostic, not the actual linked diffusion. Local
`lake build` passed 2,123 jobs; fresh non-cached attempt timed out at 240s
compiling Mathlib from source (target 1107/2131), recorded with log hashes.
Independent round-7 review and clean-archive evidence are recorded with the
final commit.

**What remains open:** controlled linked predictions or rigorous bounds across
`Nc~1e5–1e13`, especially linked elasticity; a genuine linkage-off reference at
physical `r_eff<=1/2`; and any exact/generator-consistent closure for the joint
8-haplotype diffusion. Until those exist, no positive or negative claim about
rescue is supported.
