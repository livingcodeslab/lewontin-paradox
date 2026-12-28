# Molecular origins of Lewontin's plateau — Stage 4 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 4, on
`research/plateau-dialectic-2026-12` from the audited Stage 3 baseline
`2497408`. Code and outputs are under `analysis/molecular_origins_stage4/`.
This report was corrected after independent audit: the phase decomposition,
finite-population averaging and phase-correlation normalisation were corrected,
a finite-population linkage-off control with neighbours retained and explicit
sampling-association assessment was added, the causal uncertainty calculation
was replaced by a joint replicate bootstrap, deterministic limits are solved
from the exact first-order generator with nonzero default recombination, and
the thresholds are separated into benchmark-only necessary conditions and a
conditional auxiliary control-anchored target.

## 1. Question and qualified conclusion

Can collective, phase-dependent transmission across multiple neighbouring W/S
polymorphisms rescue the molecular plateau hypothesis without direct
within-class preference or an imposed population-size-dependent reduction in
effective size?  This is a model-relative question about one minimal
tract-level mechanism, not a claim that all biological mechanisms are captured
or excluded.  Real populations also experience demography, structure, linked
selection and mutation/repair context.

**Supported uncertainty-bounded negative conclusion: within the minimal
collective tract model, with the calibrated tract-event budget held fixed,
multi-site phase-dependent copying does not rescue the low-diversity,
shallow-slope benchmark.**  Across `Nc=1e4–1e13` (`Ne=0.1Nc`, `M=0.2Nc`),
calibrated multi-site linked total differs from the matched exact unlinked
biased control by `-0.162% to +0.0015%` point estimates (joint-bootstrap
upper 95% at most `4.59%`); single-neighbour ranges from `-0.054% to +0.992%`
(upper 95% `4.08%`), the phase-independent projection control from `-0.364%
to +0.325%` (upper 95% `3.36%`), and the finite-population linkage-off
retained-neighbour control from `-0.839% to +0.961%` (upper 95% `4.25%`).
Level (`pi_total<=0.01643`) and elasticity (`beta_total in [0,0.1]`)
qualifying ranges are disjoint for all four linked/linkage-off scenarios:
14 points at `Nc=1e4–1.778e7` satisfy the level and 13 points at
`Nc=1e10–1e13` satisfy the elasticity band, with **zero simultaneous
points** (upper-95% level counts 14 and elasticity-interval counts 13).

A newly derived collective-transmission bound applies to any bounded
class-copying rule in this generator class with fixed event fraction `u` and
`|h(a,b)|<=delta_max<=1/2`: the stationary GC-conserving component obeys
\[
Q_{\rm co}\ge\frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}},
\]
independently of the number of neighbours, phase coherence and recombination.
**Benchmark-only scope.**  The diagnostic level benchmark alone implies only
`Q_co<=T<=0.01643`, hence `q_bound<=0.01643`.  Across the entire grid the
maximal-bias bound reaches at most `1.9505e-4`, well below `0.01643`; the
largest benchmark-implied necessary `u*delta_max` is `4.3678e-8` at
`Nc=1e13` (`u>=8.7357e-8`, `0.0111x` calibrated `U=7.87e-6`, at
`delta_max=1/2`; at calibrated `U` it requires only
`delta_max>=0.00555`, below calibrated `delta=0.178`).  Thus this bound by
itself does **not** rule out the level benchmark.

**Conditional auxiliary anchor profile.**  If one additionally imposes an
auxiliary control-anchored target curve that starts at matched exact unlinked
diversity at `Nc=1e4`, never exceeds the matched unlinked curve, and grows at
log-log slope at most `0.1` up to the `0.01643` level cap, then the conditional
target at `Nc=1e6` is `2.9216e-5` and requires `u*delta_max>=2.5038e-5` from
`Q_co` alone.  At `delta_max=1/2` this requires `u>=5.0075e-5`, `6.36x`
calibrated `U` (grid maximum `5.1245e-5`, `6.51x U`, at `Nc=5.62e5`); at
calibrated `U` it requires `delta_max>=3.18` at `Nc=1e6` and `3.256` at the
grid maximum (`17.9–18.3x` calibrated `delta=0.178`), exceeding the
probability cap `1/2`.  These anchor-profile thresholds are explicitly
conditional on the auxiliary anchor restrictions, are not consequences of the
two diagnostic benchmarks alone, are necessary rather than sufficient, and do
not bound mechanisms outside the bounded class-copying generator.

At high census the exact-generator biased deterministic limits (nonzero
default recombination) are `0.501094234` (focal-only unlinked),
`0.501095429` (single neighbour), `0.501096624` (multi-site) and
`0.501096631` (phase projection), versus neutral `0.75`: the
high-population flattening is ordinary mutation saturation of within-class
identity, not formation of a low plateau.

## 2. Minimal tract-level model

The focal site has four nucleotides `b in {A,T,G,C}` with S-class indicator
`F=I(b in {G,C})`.  The minimal multi-site tract has two flanking W/S
polymorphisms at positions `-d,+d` (default `d=1 bp`) with bits `y1,y2 in
{W,S}`.  Thus `kmax=2` uses `4*2^2=16` haplotypes `h=(b,y1,y2)`; the
single-neighbour limit uses 8 states and the focal-only unlinked limit 4.
Define the tract W/S score
\[
S_h = F_b + y_1 + y_2 .
\]
For two homologues `h,h'`, the net mismatch orientation is `D=S_h-S_{h'}`;
the number of mismatches is the number of class differences across the three
sites, and focal-neighbour haplotype phase is the association between `F` and
the neighbour configuration `(y1,y2)` for fixed marginals.  The
**evidence-motivated but deliberately minimal whole-tract copying rule** is
the collective sign rule
\[
P(\text{copy }h\mid h,h') = \frac12 + \delta\,\mathrm{sgn}(D)
\]
with tract-event fraction `u` and per-event bias `delta=0.178` (calibrated
human conversion-bias proxy from Stages 1–3).  At event fraction `u` the
expected per-generation frequency drift is exactly
\[
g_h = 2u\delta\, p_h\,\phi_{S_h},\qquad
\phi_s = \sum_{t<s} C_t - \sum_{t>s} C_t = P(S<s)-P(S>s),
\]
where `C_t=sum_{h:S_h=t}p_h`.  This is a nonlinear collective rule, not an
additive per-site preference: sign cancellation at `D=0` and saturation of
`E|D|` are intrinsic.  No within-class focal identity preference is
introduced.

**Mutation.**  Focal symmetric Jukes–Cantor mutation to each other base at
`mu/3`; each neighbour flips W/S symmetrically at `a=2mu/3`.
**Recombination/uncoupling.**  The corrected event-weighted tract mixture of
Stage 3 gives
`f=(0.99475,0.00525)`, `m=(16.9,724.7) bp`, `w_i=f_i m_i/sum f_j m_j`,
`q_i=-log(1-1/m_i)`, `K(d)=sum_i w_i exp(-q_i d)`,
`r_phys(d)=min(1/2,1-(1-r_bp)^d)` and
`r_eff(d)=min(1/2,1-(1-r_phys)(1-U(1-K(d))))`.  At default `d=1`,
`K=0.951494`, `r_eff=3.9174e-7`; at physical cap `r_eff<=1/2`.
For two neighbours the left/right interval break probability is `r_eff(d)`;
breaks are modelled as independent mixture components
`(1-r)^2` no break, `r(1-r)` one interval break (product across that
interval) and `r^2` both breaks (product across all three site marginals).
For one neighbour the mixture is `(1-r)` unchanged plus `r` product of focal
and neighbour marginals.  This interval-break convention is exploratory and
is tested at `d=1,20,2000 bp`; the universal suppression bound does not depend
on it.  **The corrected tract mixture affects population recombination only:**
even at `d=2000 bp` (`K=0.01166`, `r_eff=2.778e-5`) every copying decision
still scores both neighbours; the distance scan is therefore not a
linkage-off limit.

**Tract-event budget and mismatch availability.**  The event fraction
`u=7.87e-6` and bias `delta=0.178` are held fixed for every `kmax=0,1,2`
scenario, phase control and density comparison; site number changes only the
mismatch exposure inside a fixed-budget tract event.  Mismatch availability is
endogenous in the finite-population dynamics, and its average pairwise value is
`E[m]=H_focal + H_neighbor1 + H_neighbor2` with `H_focal=2p(1-p)` and
`H_j=2q_j(1-q_j)`.  Under independent fair phase with equal neighbour mismatch
probability `H`, the focal marginal bias attenuation factor for `k` neighbours
is
\[
G_k(H)=E[\mathrm{sgn}(1+\sum_{j=1}^k X_j)],\quad
X_j\in\{-1,0,+1\},\ P(X_j=0)=1-H,\ P(X_j=\pm1)=H/2;
\]
for `k=2`, `G_2(H)=1-H+H^2/2` (decreasing from 1 to 1/2), and for `k=20`,
`G_20(1)=0.1762`.  Site-density extension `stage4_site_density_bounds.tsv`
records `G_k(H)` for `k=0–20` and `H=0.1,0.25,0.5,1.0`; increased site
density dilutes fair-phase marginal bias and cannot beat the universal bound.
The comparison of `delta` and `u` calibrations is evidence-supported from the
human proxy; the `G_k` phase-independent ensemble and interval-break
recombination are explicitly exploratory controls.

**Limits and controls.**
- **Focal-only unlinked-biased (`kmax=0`)** sets `phi_{S}=1-p` or `-p`, giving
  `B_b=2u delta x_b(F_b-p)`: this is exactly the Stage 2 direct model with
  `S0=2U delta=2.80172e-6`.  It removes both neighbours and therefore removes
  mismatch exposure as well as linkage; it is **not** a linkage-off limit
  with neighbouring sites retained.
- **Single-neighbour (`kmax=1`)** is the 8-state collective limit.
- **Neutral** `delta=0` (and `u=0`) gives neutral four-allele dynamics with
  two linked neighbours retained.
- **Phase-independent projection** projects the realised 16-state distribution
  to `p(b,y1,y2)=x_b product_j Bernoulli(q_j)` after each generation.  It
  preserves focal and neighbour marginals (hence mismatch exposure) but sets
  both focal–neighbour and neighbour–neighbour associations to zero **after
  sampling**, so it also eliminates finite-population sampling associations by
  construction.  It is an exploratory computational control, not a
  finite-population linkage-off limit.
- **Linkage-off with neighbours retained (`linkage_off`)** uses the same
  16-state model and copying score with both neighbours in mutation and
  copying exposure, but runs the conservative compressed-`M_sim` chain
  (`M_sim<=M_actual`) at the maximum physical per-generation recombination
  probability `r_sim=0.5`, with no post-sampling projection.  Finite-population
  sampling associations are retained; because `M_sim<=M_actual`, drift and
  sampling-LD are at least as large as in the actual-`M_actual` `r=1/2` chain,
  making this a conservative empirical linkage-off control.  A matched
  `neutral_linkage_off` (`delta=0`, `r_sim=0.5`) provides the pure
  sampling-association baseline.  Exact small-`M` chains validate both.

## 3. Focal generator, phase decomposition and suppression bound

For any focal-only observable `f(x)` the copying contribution is
\[
L_{\rm copy} f = \sum_b B_b\,\partial_b f,\qquad
B_b = 2u\delta\sum_{y} p_{b,y}\,\phi_{F_b+S_y},
\]
where `p_{b,y}` is the focal-base/neighbour-configuration distribution,
`S_y=y1+y2`, and `phi_s` is evaluated from the actual tract score
distribution `C_s`; **`phi` itself depends on phase**.  To separate exposure
from association correctly, define the focal marginal `x_b=sum_y p_{b,y}`,
the joint neighbour marginal `q_y=sum_b p_{b,y}`, the neighbour-count
distribution `Q_k=sum_{y:S_y=k} q_y`, and the focal–neighbour independent
baseline `p^0_{b,y}=x_b q_y`.  Let `phi^0_s` be evaluated from the baseline
score distribution `C^0_t=sum_{b,y:F_b+S_y=t} x_b q_y`.  Then the exact
decomposition is
\[
B_b = B_b^{\rm ind}+B_b^{\rm assoc},\qquad
B_b^{\rm ind}=2u\delta x_b\sum_y q_y\phi^0_{F_b+S_y}
=2u\delta x_b\sum_k Q_k\phi^0_{F_b+k},
\]
with `B_b^{\rm assoc}=B_b-B_b^{\rm ind}`.  The product baseline uses the
**neighbour-count distribution `Q_k`**, not the total score distribution
`C_k`, and uses `phi^0`, not `phi`.  The association term `B_b^{\rm assoc}` is
not sign-definite in general: positive focal–neighbour association need not
reinforce focal bias because `phi^0` depends on the full score distribution;
no universal sign claim is made.  The identity and the correct `Q_k` baseline
are verified numerically against an independent implementation on 200 random
distributions, on all exact small-chain stationary states, and on deterministic
fixed points (`stage4_phase_decomposition_validation.tsv`,
`stage4_phase_decomposition_deterministic.tsv`).

For `Q_co=2(x_Ax_T+x_Gx_C)` the exact stationary moment balance of the
generator is
\[
(1/M+8\mu/3)Q_{\rm co}=2\mu/3+C_Q,
\]
where `C_Q=2 sum_b B_b partner_b` (`partner_b` is the other base in the same
W/S class).  From the microscopic directed copying kernel `q(a,b)` with
`|q(a,b)-1/2|<=delta_max` over an arbitrary finite neighbour space, the
focal-base drift satisfies `|B_b|<=2u delta_max x_b` (proved in Lean from the
replacement-flux definition, and checked independently by random pairwise
sums), and hence
`|C_Q|<=4u delta_max Q_co`.  Combining the two inequalities yields the
universal lower bound
\[
Q_{\rm co}\ge \frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}}.
\]
It is independent of the number and nature of neighbours (`k`), phase
coherence and `r` because the drift bound is pointwise over all bounded
class-copying rules; it does **not** use Stage 3's additive-generator
threshold.  For any explicitly specified total-diversity target `T`
(`T>=Q_co`), the target-specific necessary threshold is
\[
u\delta_{\max}\ge
\left(\frac{2\mu/3}{T}-\frac1M-\frac{8\mu}{3}\right)/4.
\]
The corresponding Lean module
`lean/src/LewontinParadox/Stage4CollectiveBound.lean` now derives
`|B_b|<=2u delta_max x_b` and `|C_Q|<=4u delta_max Q_co` from an arbitrary
finite haplotype distribution and bounded microscopic copying kernel, removes
the unused site-count argument by quantifying over an arbitrary finite
neighbour space, and formalizes the lower bound, target-specific threshold,
probability-cap event-rate corollary and two-neighbour fair-phase factor
bounds.  Scope is explicitly the stationary class-copying moment balance and
bounded copying drift; it remains necessary only and does not formalize the
full multi-locus diffusion or simulations.

## 4. Numerical solution and independent validation

The 16/8/4-state diffusion is solved by a rescaled discrete Wright–Fisher
simulation preserving the diffusion products `M*mu`, `M*u`, `M*r` for
tract-mixture scenarios (`M_sim` adaptive with cap `2*u_sim*delta<=0.03`;
`M_sim=1000–1.87e8`; `mu_sim<=4.93e-5`; `u_sim<=0.0843`;
`r_sim<=0.0042` for default tract scenarios, with explicit `r_sim=0.5` for
the conservative linkage-off controls; `Tgen=max(3e5,5000/(M_actual*mu),30/mu_sim)`;
20% burn-in; GSL binomial sampling; distinct `splitmix64` seed streams; exact
conditional multinomial monomorphic shortcut when event probability `<0.01`).
Primary runs use `R=128` independent replicates on the 37-point grid for seven
scenarios: neutral (`kmax=2`, `delta=0`), neutral linkage-off (`delta=0`,
`r_sim=0.5`), focal-only unlinked-biased (`kmax=0`), single-neighbour
(`kmax=1`), multi-site (`kmax=2`), phase-independent projection (`kmax=2`),
and linkage-off (`kmax=2`, `r_sim=0.5`).  Monomorphic waiting intervals are
now accumulated with their full time weight in the denominator and numerator;
neutral symmetry checks give `mean_pS` within `0.021` of `0.5` and neighbour
`mean_qn` within `0.017` of `0.5` across the grid (previously the skipped
intervals biased `mean_pS` to `0.00018` at `Nc=1e4`).  The phase correlation
is the Cauchy–Schwarz-bounded `corr(F,K)` with `K=y1+y2`, whose denominator
`Var(K)` includes neighbour–neighbour covariance; `|rho|<=1` is asserted, and
phase-projection residuals are below `2.6e-14`.

The matched neutral and focal-only unlinked-biased predictions are exact Stage
2 curves.  Linked/linkage-off component log-ratios relative to the matched
unlinked simulation are smoothed by weighted cubic spline (`s=n`) and applied
to the exact Stage 2 unlinked baseline.  Uncertainty uses a **joint replicate
bootstrap**: the same resampled replicate indices are used for H and Q within
each `Nc` and scenario (preserving their within-`Nc` covariance), both splines
are refitted, and total diversity and component/total elasticities are
recomputed from the same resampled curve across 256 draws; intervals are
percentile bands widened only to include the point estimate.  Spline weighted
residual sums are `35.1/31.3` single-neighbour, `24.8/30.4` multi-site,
`24.4/25.3` phase-independent and `28.2/37.0` linkage-off for H/Q.

**Validation.**  Raw neutral simulation versus exact Stage 2 has max absolute
relative error `1.73%` total, `2.63%` H, `2.43%` Q (max `|z|` 2.99); neutral
linkage-off has `1.56%/2.23%/3.20%` (max `|z|` 2.22); focal-only
unlinked-biased has `2.02%/2.76%/2.74%` (max totals/Q `|z|` 1.54; H max
`|z|=7.05` occurs where the relative difference is small at tiny MC SE, while
the maximum H relative error is `2.76%`).  These raw component/total biases
are reported and controlled by the component-wise control variate with joint
bootstrap uncertainty.  Independent Stage 2 validation by logit-coordinate
quadrature for all 74 neutral/unlinked exact controls gives max relative error
`2.49e-7`.  Exact small-population Markov chains validate simulator
conventions at 16 states for multi-site (`M=2`, 136 states; `M=3`, 816 states),
single-neighbour (`M=4`, 330 states), linkage-off (`M=2`, `r=0.5`) and neutral
linkage-off (`M=2`, `r=0.5`) with `mu=0.05,u=0.10,delta=0.178`;
all total/H/Q/mismatch/pS/phase-correlation `|z|<=2.82` (see
`stage4_exact_chain_validation.tsv` for exact values).  Exact copying-drift bound `C_Q>=-4u delta_max Q` holds on
all exact stationary chains and 200 random states; 100 random microscopic
pairwise kernels satisfy `|B_b|<=2u delta_max x_b` and
`|C_Q|<=4u delta_max Q`.  Half-rate convergence (M_sim doubled, rates halved,
Tgen doubled) on 35 comparisons has max `|z_total|=2.61` (32/35 within 2 SE),
max `|z_suppression|=2.69`, and max absolute suppression change `0.096` at
low/mid `Nc` where suppression and statistical error are both tiny/large
respectively.  Duration checks at `Nc=1e9` (base versus 2x Tgen; five linked
scenarios) have max `|z|=0.715` and max relative change `1.20%`.  Recombination
sensitivity at `Nc=1e9` over `d=1,20,2000 bp`
(`r_eff=3.92e-7,4.76e-6,2.78e-5`) gives multi-site suppression vs exact
unlinked `+1.48%, -0.44%, +1.44%` and phase-projection `-0.28%, -0.23%,
-0.16%` with `SE` `1.25–1.48%` (no resolved trend); phase correlations decline
with distance but every copying decision still scores both neighbours.  The
exact first-order generator fixed point (nonzero default `r_eff`, residual
below `1.7e-23`, minimum probability positive) gives neutral `0.750000`,
focal-only `0.501094234`, single `0.501095429`, multi-site `0.501096624` and
phase projection `0.501096631`; an independently coded generator integrated by
BDF from the uniform state reproduces the multi-site total within `1e-10` and
operator residual below `1e-18`.  All programmatic checks pass.

## 5. Predictions, mismatch exposure, phase and sampling associations

Selected calibrated totals (`stage4_predictions.tsv`; neutral/unlinked exact
and calibrated MC linked/linkage-off):

| Nc | neutral | unlinked-biased | single-neighbour | multi-site | phase-independent | linkage-off |
|---:|---:|---:|---:|---:|---:|---:|
| 1e6 | 0.001839 | 0.001725 | 0.001719 | 0.001727 | 0.001725 | 0.001730 |
| 1e8 | 0.147976 | 0.056793 | 0.056823 | 0.056849 | 0.056955 | 0.056889 |
| 1e9 | 0.533110 | 0.277268 | 0.277398 | 0.277373 | 0.277676 | 0.277343 |
| 1e10 | 0.720680 | 0.463554 | 0.463697 | 0.463591 | 0.463832 | 0.463760 |
| 1e13 | 0.749969 | 0.501054 | 0.501054 | 0.501056 | 0.501055 | 0.501055 |

At `Nc=1e9`, unlinked `pi_ch/pi_co/pi_total = 0.002188/0.275080/0.277268`;
single `0.002189/0.275209/0.277398`; multi `0.002192/0.275181/0.277373`;
phase `0.002192/0.275484/0.277676`; linkage-off
`0.002191/0.275151/0.277343`; neutral `0.355407/0.177703/0.533110`.  All
linked models are far below neutral in total due the focal class bias
inherited from the single-site mechanism, but differ from matched unlinked by
at most small percentages (multi `-0.038%` at `Nc=1e9`; linkage-off
`-0.027%`).  Relative to neutral at `Nc=1e9`, multi-site total is `47.97%`
lower; relative to unlinked it is `-0.038%` and its marginal 95% interval
spans zero.

**Mismatch density, phase and finite-population sampling associations.**  At
`Nc=1e9`, expected W/S mismatches per random homologue pair are `0.002188`
(unlinked), `0.004380` (single), `0.006579` (multi), `0.006578`
(phase-independent), `0.006575` (linkage-off) and `1.0662` (neutral);
multi/single ratio is `1.469–1.524` across the grid.  Thus the second
neighbour roughly increases mismatch exposure, and both multi and
phase-independent/linkage-off lie near 0.00658 at high census because class
fixation plus mutation keeps available mismatches small.  The focal–neighbour
phase correlation (bounded `corr(F,K)`) reaches `0.001308` for multi-site
(neighbour correlation `0.000824`), `0.000927` for single-neighbour,
`4.39e-5` for linkage-off and `4.58e-6` for neutral linkage-off; neutral with
physical tract linkage reaches `0.000345`, whereas the phase-independent
projection has residual `<2.6e-14` and neighbour correlation `<1.3e-14`.
Phase-independent mismatch density differs from multi-site by at most
`7.65e-5`.  Comparing multi-site with the phase-independent control therefore
contrasts matched mismatch exposure with all phase associations (including
sampling associations) artificially removed; the calibrated total difference
ranges `-3.18e-4 to +1.56e-6` (suppression difference `-0.00375 to +0.00215`,
largest where totals are tiny and uncertain).  The linkage-off control retains
neighbours in the copying score and finite-population sampling associations
(and is conservative because `M_sim<=M_actual`); its total differs from
multi-site by `-3.88e-5 to +1.69e-4` and its point suppression range is
`-0.84% to +0.96%`.  Uncertainty bands overlap throughout; there is no
resolved phase-dependent or linkage-off rescue.

## 6. Suppression budget, uncertainty and target-specific thresholds

The benchmark budget (`stage4_suppression_budget.tsv`) compares each
linked/linkage-off scenario with the exact unlinked-biased baseline:
- **Qualified ranges:** for all four scenarios, the level criterion
  `pi_total<=0.01643` holds for `Nc=1e4–1.778e7` (14 points), and
  `beta_total in [0,0.1]` holds for `Nc=1e10–1e13` (13 points); **zero
  simultaneous points**.  Upper-95% level counts are 14 and elasticity
  interval counts are 13.  The required level-only suppression relative to
  the matched unlinked baseline reaches `96.72%`; the conditional auxiliary
  anchor profile starts at `0` at `1e4`, is `98.31%` at `1e6` (target
  `2.9216e-5`), `99.92%` at `1e8`, peaks at `99.984%` near `5.62e9`, and is
  `99.971%` at `1e13`.  Realised suppression point ranges are single
  `-0.054% to +0.992%`, multi `-0.162% to +0.0015%`, phase `-0.364% to
  +0.325%`, linkage-off `-0.839% to +0.961%`, with upper-95% maxima `4.08%`,
  `4.59%`, `3.36%`, `4.25%`.  Maximum absolute anchor-requirement-minus-realised
  gaps are `1.00026` single, `1.00028` multi, `1.00205` phase, `1.00393`
  linkage-off.  The exact derivative relation
  `beta_L=beta_U-dS/dlogNc/(1-S)` has max residual `1.98e-5`, `1.33e-5`,
  `4.20e-5`, `1.05e-4`.
- **Amplification relative to controls:** using the **local** upper-95%
  suppression at `Nc=1e6`, anchor-required/realised ratios are
  `46.9/134.3/46.0/100.7` for single/multi/phase/linkage-off; at `Nc=1e8`
  the single-neighbour upper-95 trickled to `-9.9e-5` (no positive local
  ratio), while multi/phase/linkage-off local ratios are `37.9/92.5/102.3`.
  Using each scenario's **global** maximum upper-95% suppression (`4.08%`,
  `4.59%`, `3.36%`, `4.25%`), the ratios at `Nc=1e6` are
  `24.11/21.40/29.30/23.14` and at `Nc=1e8` are
  `24.51/21.75/29.78/23.52`.
- **Benchmark-only necessary thresholds:** from `Q_co<=T<=0.01643`,
  `q_bound_max_bias` reaches at most `1.9505e-4`, far below `0.01643`; the
  maximum required `u*delta_max` is `4.3678e-8` at `Nc=1e13`, equivalent at
  `delta_max=1/2` to `u>=8.7357e-8` (`0.0111x U`) or at calibrated `U` to
  `delta_max>=0.00555`.  All 37 grid points are bound-compatible; **the Q
  lower bound alone does not explain or prohibit the level benchmark**.
- **Conditional auxiliary anchor-profile thresholds:** at `Nc=1e6` the anchor
  target requires `u*delta_max>=2.5038e-5`, `delta_max>=3.1814` at calibrated
  `U` (`17.9x delta`) or `u>=5.0075e-5` at `delta_max=1/2` (`6.36x U`); the
  grid maxima at `Nc=5.623e5` are `2.5623e-5`, `delta_max>=3.2557`
  (`18.3x delta`) and `u>=5.1245e-5` (`6.51x U`).  At `Nc=1e6` the calibrated
  `Q_co` floor is `2.894e-4` (`1.481e-4` even at `delta_max=1/2`) versus the
  anchor target `2.922e-5`; the maximal-bias bound leaves at most `91.4%`
  suppression of unlinked versus `98.3%` required.  At `Nc=1e13` the ceiling
  reaches `99.961%`; the maximal-bias bound exceeds the anchor target at 34 of
  37 grid points (`Nc>=5.62e4`).  These anchor-profile values are conditional
  on the auxiliary restrictions above and are not universal rescue
  requirements.
- **Site-density and phase-coherence thresholds:** none finite, because the
  universal bound depends only on `|q(a,b)-1/2|<=delta_max` and fixed event
  budget `u`, not on neighbour count or phase coherence.  Fair-phase `G_k(H)`
  declines with `k` (e.g. `G_20(1)=0.176`), so extra sites dilute rather than
  amplify marginal focal bias; perfect phase coherence can at most saturate at
  the probability cap already covered by the bound.  Compatibility with
  documented constraints: calibrated human proxy `U=7.87e-6`,
  `delta=0.178` lies far below the conditional anchor thresholds, while the
  benchmark-only bound imposes no demanding event-rate change.  Artificially
  increasing tract-event rates would change the calibrated budget and is not
  claimed as a plateau mechanism.

## 7. Limitations, ordinary saturation and provenance

The conclusion is restricted to the minimal maximal-score sign-rule tract
model, its phase-independent, focal-only and linkage-off controls, fixed
calibrated tract event budget and probability-bounded directional distortion.
It does not claim universality over all sequence-dependent copying rules or all
demographic/linked-selection mechanisms.  The linkage-off control is a
conservative compressed-`M_sim` `r_sim=0.5` empirical finite-population
control, not an exact actual-`M_actual` high-recombination chain at every
`Nc`; its `M_sim<=M_actual` property gives at least as much drift/sampling LD,
and exact small-`M` chains validate the implementation.  The phase-independent
projection is an exploratory control that removes sampling associations by
construction, not a linkage-off limit.  Raw neutral/neutral-linkage-off/
unlinked controls show total relative differences up to `2.02%` and component
H/Q up to `2.76%/3.20%` (one H `|z|=7.05` at tiny SE), handled by
component-wise control variates with joint replicate bootstrap uncertainty and
reported explicitly.  Convergence (`max |z|=2.61`), duration (`max |z|=0.715`),
recombination sensitivity, exact small-chain checks and independent generator
integration are reported rather than hidden.  High-population fixed points
(`0.501094–0.501097` biased, `0.75` neutral) show ordinary mutation saturation
of GC-conserving identity; they are not a low-diversity plateau.  The Lean
module derives the copying-drift bound from the microscopic kernel and
formalizes the conditional algebra; local build passed 2,124 jobs, and the
fresh non-cached build attempt timed out after 240 s compiling Mathlib from
source at target `1812/2132` (recorded honestly in `lean_build_evidence.json`,
not a theorem failure).
Full clean-checkout reproduction compiles and reruns all simulations, analysis,
checks and figures from a fresh git archive; see `clean_checkout_evidence.json`.

Checks (`checks.py`, all assertions pass): neutral/neutral-linkage-off/unlinked
exact recovery; independent quadrature Stage 2 validation for 74 controls (max
rel `2.49e-7`); exact small-population 16/8-state chains including linkage-off
and neutral linkage-off; exact copying-drift and microscopic pairwise kernel
bounds; correct phase decomposition against independent `Q_k` implementation on
200 random distributions and all exact stationary states; joint-bootstrap
prediction bounds; bounded phase and neighbour correlations with zero
projection residuals; threshold and suppression-budget assertions including
range counts and zero simultaneous points; convergence/duration/recombination
checks; primary seed uniqueness for 33,152 streams and raw replicate count;
exact-generator deterministic limits with residual, positive probabilities and
independent BDF integration; unit-elasticity finite-difference and raw-MC
elasticity consistency.  Figures: `fig_stage4_predictions.pdf` (π_ch, π_co,
π_total, β_total; seven labelled scenarios), `fig_stage4_mismatch_budget.pdf`
(mismatch availability, bounded phase association, realised suppression,
anchor/level/universal-bound comparison), and
`fig_stage4_density_recombination.pdf` (site-density fair-phase factor and
recombination sensitivity), all with legends and readable panels.
