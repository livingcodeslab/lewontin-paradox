# Molecular origins of Lewontin's plateau — Stage 4 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 4, on
`research/plateau-dialectic-2026-12` from the audited Stage 3 baseline
`2497408`. Code and outputs are under `analysis/molecular_origins_stage4/`.

## 1. Question and qualified conclusion

Can collective, phase-dependent transmission across multiple neighboring W/S
polymorphisms rescue the molecular plateau hypothesis without direct
within-class preference or an imposed population-size-dependent reduction in
effective size?  This is a model-relative question about one minimal
tract-level mechanism, not a claim that all biological mechanisms are captured
or excluded.  Real populations also experience demography, structure,
linked selection and mutation/repair context.

**Supported uncertainty-bounded negative conclusion: within the minimal
collective tract model, with the calibrated tract-event budget held fixed,
multi-site phase-dependent copying does not rescue the low-diversity,
shallow-slope benchmark.**  Across `Nc=1e4–1e13` (`Ne=0.1Nc`, `M=0.2Nc`),
calibrated multi-site linked total differs from the matched exact unlinked
biased control by `-0.081% to +0.153%` point estimates (bootstrap upper 95%
at most `4.87%`); single-neighbor ranges from `-0.664% to +0.013%` (upper 95%
`4.28%`) and the phase-independent control from `-0.468% to +0.030%` (upper
95% `4.06%`).  Level (`pi_total<=0.01643`) and elasticity
(`beta_total in [0,0.1]`) qualifying ranges are disjoint for every linked
scenario: 14 points at `Nc=1e4–1.778e7` satisfy the level and 13 points at
`Nc=1e10–1e13` satisfy the elasticity band, with **zero simultaneous points**.
A newly derived collective-transmission bound makes the failure structural:
for any class-based copying rule in this generator class with event fraction
`u` and probability-bounded directional bias `|h(D)|<=delta_max<=1/2`, the
stationary GC-conserving component obeys
\[
Q_{\rm co}\ge\frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}}
\]
independently of the number of neighbors or phase coherence.  Meeting the
full-grid suppression profile at `Nc=1e6` requires
`u*delta_max >= 2.5038e-5` from this bound alone: at maximal possible bias
`delta_max=1/2` this requires `u>=5.0075e-5`, `6.36x` the calibrated
`U=7.87e-6` (maximum over the grid `6.51x` at `Nc=5.62e5`); at calibrated
`U` it requires `delta_max>=3.18`, exceeding the probability cap `1/2`
(`17.9x` calibrated `delta=0.178`).  This necessary condition is not
sufficient, does not bound mechanisms outside the additive/class-copying
generator, and does not forbid a different molecular mechanism.  At high
census the biased deterministic limits remain near `0.501` (neutral `0.75`):
the high-population flattening is ordinary mutation saturation of
within-class identity, not formation of a low plateau.

## 2. Minimal tract-level model

The focal site has four nucleotides `b in {A,T,G,C}` with S-class indicator
`F=I(b in {G,C})`.  The minimal multi-site tract has two flanking W/S
polymorphisms at positions `-d,+d` (default `d=1 bp`) with bits `y1,y2 in
{W,S}`.  Thus `kmax=2` uses `4*2^2=16` haplotypes `h=(b,y1,y2)`; the
single-neighbor limit uses 8 states and the unlinked focal-only limit 4.
Define the tract W/S score
\[
S_h = F_b + y_1 + y_2 .
\]
For two homologues `h,h'`, the net mismatch orientation is
`D=S_h-S_{h'}`; the number of mismatches is the number of class differences
across the three sites, and focal-neighbor haplotype phase is the association
between `F` and `(y1,y2)` for fixed marginals.  The **evidence-motivated but
deliberately minimal whole-tract copying rule** is the collective sign rule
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
additive per-site preference: sign cancellation at `D=0`, reinforcement at
aligned phases and saturation of `E|D|` are intrinsic.  No within-class focal
identity preference is introduced.

**Mutation.**  Focal symmetric Jukes–Cantor mutation to each other base at
`mu/3`; each neighbor flips W/S symmetrically at `a=2mu/3`.
**Recombination/uncoupling.**  The corrected event-weighted tract mixture of
Stage 3 gives
`f=(0.99475,0.00525)`, `m=(16.9,724.7) bp`, `w_i=f_i m_i/sum f_j m_j`,
`q_i=-log(1-1/m_i)`, `K(d)=sum_i w_i exp(-q_i d)`,
`r_phys(d)=min(1/2,1-(1-r_bp)^d)` and
`r_eff(d)=min(1/2,1-(1-r_phys)(1-U(1-K(d))))`.  At default `d=1`,
`K=0.951494`, `r_eff=3.9174e-7`; at physical cap `r_eff<=1/2`.
For two neighbors the left/right interval break probability is `r_eff(d)`;
breaks are modelled as independent mixture components
`(1-r)^2` no break, `r(1-r)` one interval break (product across that
interval) and `r^2` both breaks (product across all three site marginals).
For one neighbor the mixture is `(1-r)` unchanged plus `r` product of focal
and neighbor marginals.  This explicit interval-break convention is exploratory
and is tested at `d=1,20,2000 bp`; the universal suppression bound does not
depend on it.
**Tract-event budget and mismatch availability.**  The event fraction
`u=7.87e-6` and bias `delta=0.178` are held fixed for every `kmax=0,1,2`
scenario, phase control and density comparison; site number changes only the
mismatch exposure inside a fixed-budget tract event.  Mismatch availability is
endogenous in the finite-population dynamics, and its average pairwise value is
`E[m]=H_focal + H_neighbor1 + H_neighbor2` with `H_focal=2p(1-p)` and
`H_j=2q_j(1-q_j)`.  Under independent fair phase with equal neighbor mismatch
probability `H`, the focal marginal bias attenuation factor for `k` neighbors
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

**Limits.**  At `kmax=0` (unlinked-biased) `phi_{S}=1-p` or `-p`, giving
`B_b=2u delta x_b(F_b-p)`: this is exactly the Stage 2 direct model with
`S0=2U delta=2.80172e-6` (linkage-off limit).  `delta=0` or `u=0` gives neutral
four-allele dynamics.  `kmax=1` is the single-neighbor collective limit.  The
phase-independent limit is implemented by projecting the 16-state distribution
to `p(b,y1,y2)=x_b product_j Bernoulli(q_j)` after each generation, preserving
focal and neighbor marginals (hence mismatch exposure) while setting all
focal-neighbor and neighbor-neighbor phase associations to zero.

## 3. Focal generator decomposition and collective suppression bound

For any focal-only observable `f(x)` the copying contribution is
\[
L_{\rm copy} f = \sum_b B_b\,\partial_b f,\qquad
B_b = 2u\delta\sum_{k} p_{b,k}\,\phi_{F_b+k},
\]
where `k=y1+y2`, `p_{b,k}` is the focal-base/neighbor-count distribution and
`phi_s` is evaluated from the tract score distribution `C_s`.  Writing
`p_{b,k}=x_b C_k + \delta p_{b,k}` isolates the phase-independent mismatch
exposure term `B_b^{ind}=2u delta x_b sum_k C_k phi_{F_b+k}` from the
phase-association term `2u delta sum_k delta p_{b,k} phi_{F_b+k}`:
positive focal–neighbor association reinforces, negative association cancels.
For `Q_co=2(x_Ax_T+x_Gx_C)` the exact stationary moment balance of the
generator is
\[
(1/M+8\mu/3)Q_{\rm co}=2\mu/3+C_Q,
\]
where `C_Q=2 sum_b B_b partner_b` (`partner_b` is the other base in the same
W/S class).  Bounded directional distortion `|h(D)|<=delta_max` gives
`|B_b|<=2u delta_max x_b`, and hence
`|C_Q|<=4u delta_max Q_co`.  Combining the two inequalities yields the
universal lower bound
\[
Q_{\rm co}\ge \frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}}.
\]
It is independent of `k`, phase coherence and `r` because the drift bound is
pointwise over all bounded class-copying rules; it does **not** use Stage 3's
additive-generator threshold.  For a total-diversity target `T` (`T>=Q_co`),
the necessary threshold is
\[
u\delta_{\max}\ge
\left(\frac{2\mu/3}{T}-\frac1M-\frac{8\mu}{3}\right)/4.
\]
The corresponding Lean module `lean/src/LewontinParadox/Stage4CollectiveBound.lean`
formalizes the lower-bound inequality, the necessary threshold, the
probability-cap consequence (`delta_max<=1/2` implies a lower bound on `u`),
uniformity in site count, and the two-neighbor fair-phase factor bounds.
Scope is explicitly the stationary class-copying moment balance and bounded
copying drift; the full multi-locus diffusion and simulations are not
formalized in Lean.

## 4. Numerical solution and independent validation

The 16/8/4-state diffusion is solved by a rescaled discrete Wright–Fisher
simulation preserving the diffusion products `M*mu`, `M*u`, `M*r` (`M_sim`
adaptive with cap `2*u_sim*delta<=0.03`; `M_sim=1000–1.87e8`;
`mu_sim<=4.93e-5`; `u_sim<=0.0843`; `r_sim<=0.0042`;
`Tgen=max(3e5,5000/(M_actual*mu),30/mu_sim)`; 20% burn-in; GSL binomial
sampling; distinct `splitmix64` seed streams; exact conditional multinomial
monomorphic shortcut when event probability `<0.01`).  Primary runs use
`R=128` independent replicates on the 37-point grid for five scenarios:
neutral (`kmax=2`, `delta=0`), unlinked-biased (`kmax=0`), single-neighbor
(`kmax=1`), multi-site (`kmax=2`) and phase-independent (`kmax=2` projected).
The matched neutral and unlinked-biased focal predictions are exact Stage 2
curves; linked component log-ratios relative to the matched unlinked simulation
are smoothed by weighted cubic spline (`s=n`) and applied to the exact Stage 2
unlinked baseline, with 256-draw parametric bootstrap bands widened to include
the point.  Spline residual weighted sums are `30.6/32.6` single-neighbor,
`31.4/28.4` multi-site and `36.6/28.8` phase-independent for H/Q.

**Validation.**  Raw neutral simulation versus exact Stage 2 has max absolute
relative error `1.73%` total, `2.63%` H, `2.43%` Q (max `|z|` 2.99); raw
unlinked-biased controls have max relative error `3.58%` total, `1.40%` H,
`5.62%` Q (max `|z|` 3.14 totals; H max `|z|=6.34` occurs at `Nc=1e13`
where the relative difference is only `5.9e-5` but MC SE is tiny; the
maximum H relative error `1.40%` is a separate low-SE point).  These raw component/total biases
are reported and controlled by the component-wise control variate.
Independent Stage 2 validation by logit-coordinate quadrature of the stationary
class density for all 74 neutral/unlinked controls gives max relative error
`2.49e-7`.  Exact small-population Markov chains validate simulator conventions
at 16 states (`multi_site`, M=2, n=136; M=3, n=816) and 8 states
(`single_neighbor`, M=4, n=330) with `mu=0.05,u=0.10,delta=0.178,r=0.10`:
all total/H/Q `|z|<=1.75`; exact copying-drift bound `C_Q>=-4u delta_max Q`
holds on the stationary chains (margins positive) and on 200 random frequency
vectors.  Half-rate convergence (M_sim doubled, rates halved, Tgen doubled)
on 25 comparisons has max `|z_total|=2.35` (23/25 within 2 SE), max
`|z_suppression|=2.15`, max absolute suppression change `0.030` at low/mid
`Nc` where statistical error is large.  Duration checks at `Nc=1e9` (base vs
2x Tgen) have max `|z|=2.39` and max relative change `3.9%`, largest for the
phase-independent control.  Recombination sensitivity at `Nc=1e9` over
`d=1,20,2000 bp` (`r_eff=3.92e-7,4.76e-6,2.78e-5`) gives suppression vs
exact unlinked `-1.64% to +2.26%` with `SE` `1.3–1.5%` (no resolved trend).
Deterministic high-population fixed points are neutral `0.7500`, unlinked
`0.501094`, single `0.501095`, multi `0.501097`, phase `0.501097`; for biased
models `pi_ch~0.00219`, `pi_co~0.4989` (ordinary mutation saturation, not low
plateau).  All programmatic checks pass.

## 5. Predictions, mismatch exposure and phase association

Selected calibrated totals (`stage4_predictions.tsv`; exact neutral/unlinked
and calibrated MC linked):

| Nc | neutral | unlinked-biased | single-neighbor | multi-site | phase-independent |
|---:|---:|---:|---:|---:|---:|
| 1e6 | 0.001839 | 0.001725 | 0.001731 | 0.001726 | 0.001730 |
| 1e8 | 0.147976 | 0.056793 | 0.056837 | 0.056810 | 0.056787 |
| 1e9 | 0.533110 | 0.277268 | 0.277301 | 0.277306 | 0.277186 |
| 1e10 | 0.720680 | 0.463554 | 0.463500 | 0.463582 | 0.463439 |
| 1e13 | 0.749969 | 0.501054 | 0.501052 | 0.501056 | 0.501055 |

At `Nc=1e9`, unlinked `pi_ch/pi_co/pi_total = 0.002188/0.275080/0.277268`;
single `0.002192/0.275109/0.277301`; multi `0.002193/0.275113/0.277306`;
phase `0.002194/0.274992/0.277186`; neutral `0.355407/0.177703/0.533110`.
All linked models are far below neutral in total due the focal class bias
inherited from the single-site mechanism, but differ from matched unlinked by
at most small percentages.  Relative to neutral at `Nc=1e9`, multi-site total
is `47.99%` lower; relative to unlinked it is `-0.014%` (slightly above
unlinked) and its 95% interval spans zero.

**Mismatch density and phase.**  At `Nc=1e9`, expected W/S mismatches per
random homologue pair are `0.002188` (unlinked), `0.004382` (single),
`0.006579` (multi), `0.006585` (phase-independent) and `1.0662` (neutral);
multi/single ratio is `1.47–1.54` across the grid.  Thus the second neighbor
roughly increases mismatch exposure, but both multi and phase independent lie
near 0.00658 at high census because class fixation plus mutation keeps the
available mismatches small.  Multi-site focal-neighbor phase correlation rises
from negligible at low `Nc` to `0.00131` at `Nc=1e13` (neighbor correlation
`0.00082`); the phase-independent projection has residual correlation
`<2.6e-14` and neighbor correlation `<1.3e-14`, while its mismatch density is
within `6.3e-5` of multi-site.  Comparing multi-site with the phase-independent
control therefore isolates phase association from mismatch exposure; the
calibrated total difference ranges `-5.1e-6 to +1.5e-4` across the grid
(suppression difference `-0.00045 to +0.00621`, the largest at `Nc=1e4` where
totals are ~2e-5 and uncertain).  Uncertainty bands overlap throughout; there
is no resolved phase-dependent rescue.

## 6. Suppression budget, uncertainty and necessary thresholds

The benchmark budget (`stage4_suppression_budget.tsv`) compares each linked
scenario with the exact unlinked-biased baseline:
- **Qualified ranges:** for all three linked scenarios, the level criterion
  `pi_total<=0.01643` holds for `Nc=1e4–1.778e7` (14 points), and
  `beta_total in [0,0.1]` holds for `Nc=1e10–1e13` (13 points); **zero
  simultaneous points**.  Upper-95% level counts are 14 points and elasticity
  interval counts are 13 points.  The required level suppression reaches
  `96.72%`; the minimal population-dependent required profile
  `S_profile` (level≤0.01643 and local log-growth≤0.1) is `0` at `1e4`, `0.874`
  at `1e5`, `0.983` at `1e6`, `0.9992` at `1e8`, peaks at `0.99984` near
  `5.62e9`, and is `0.99971` at `1e13`.  Realised suppression point ranges
  are single `-0.66% to +0.013%`, multi `-0.081% to +0.153%`, phase
  `-0.468% to +0.030%`, with upper-95% maxima `4.28%`, `4.87%`, `4.06%`.
  Maximum absolute required-minus-realised gaps are `1.00003` single,
  `0.99993` multi, `0.99976` phase.  The exact derivative relation
  `beta_L=beta_U-dS/dlogNc/(1-S)` has max residual `3.3e-6`, `4.1e-6`,
  `1.0e-5` over the grid.
- **Amplification relative to controls:** using the **local** upper-95%
  suppression at a census point, required-profile/realised ratios are
  `42.1/30.7/40.7` at `Nc=1e6` and `51.2/49.5/41.7` at `Nc=1e8` for
  single/multi/phase; using the **global** maximum upper-95% suppression of
  each scenario (`4.28%`, `4.87%`, `4.06%`), the corresponding ratios at those
  points are `22.95/20.20/24.19` and `23.33/20.53/24.59`.
- **Necessary transmission thresholds from the collective bound:**
  `u*delta_max >= 2.5038e-5` at `Nc=1e6` and maximum `2.5623e-5` at
  `Nc=5.623e5`.  At the probability maximum `delta_max=1/2`, this requires
  `u>=5.0075e-5` at `Nc=1e6` (`6.36x` calibrated `U`) and `u>=5.1245e-5`
  grid maximum (`6.51x U`); at calibrated `U=7.87e-6`, required
  `delta_max=3.18` at `Nc=1e6` (grid max `3.256`, `17.9–18.3x` calibrated
  `delta`) — impossible for a probability distortion (`delta_max<=1/2`).
  The universal `Q_co` floor at `Nc=1e6` is `2.894e-4` with calibrated
  `delta=0.178` and `1.481e-4` even at `delta_max=1/2`, versus required target
  total `2.922e-5`: even at maximal bias the bound leaves a `5.1x` target
  shortfall (`max total suppression bound 91.4%` versus `98.3%` required).
  By contrast, the **pointwise level target alone** at `Nc=1e6` implies zero
  additional event-budget threshold (its maximum required `delta` over the
  grid is only `0.00555`, below calibrated `delta`), so the obstruction is
  specifically the population-dependent full-grid level-plus-elasticity
  profile, not merely the level target.
- **Site-density and phase-coherence thresholds:** none finite, because the
  universal bound depends only on `|h(D)|<=delta_max` and the fixed event
  budget `u`, not on the number of neighboring sites or their phase coherence.
  Fair-phase `G_k(H)` declines with `k` (e.g., `G_20(1)=0.176`), so extra sites
  dilute rather than amplify marginal focal bias; perfect phase coherence can
  at most saturate at the probability cap, already covered by the bound.
  Compatibility with documented constraints: calibrated human proxy
  `U=7.87e-6`, `delta=0.178` is far below both transmission thresholds; a
  rescue would require at least `6.5x` more tract events at maximal bias
  `1/2`, or impossible bias `>3` at calibrated event rate, or a different
  mechanism outside this bounded class-copying generator (e.g. direct
  within-class discrimination, which the model excludes).  Artificially
  increasing tract-event rates would change the calibrated budget and is not
  claimed as a plateau mechanism.

## 7. Limitations, ordinary saturation and provenance

The conclusion is restricted to the minimal maximal-score sign-rule tract
model, its phase-independent and unlinked controls, fixed calibrated tract
event budget and probability-bounded directional distortion.  It does not
claim universality over all sequence-dependent copying rules or all
demographic/linked-selection mechanisms.  Raw neutral/unlinked finite-rate
controls show total relative differences up to `3.58%` and component H/Q
`2.63%/5.62%` (component H z up to6.3 from tiny SE), handled by component-wise
control variates with bootstrap uncertainty and reported explicitly.
Convergence (max `|z|=2.35`), duration (`|z|=2.39`), recombination sensitivity
(`-1.64% to +2.26%`), and exact small-chain checks are reported rather than
hidden.  High-population fixed points (`0.5011` biased, `0.75` neutral) show
ordinary mutation saturation of GC-conserving identity; they are not a
low-diversity plateau.  The Lean result formalizes only the stationary
class-copying moment-balance bound and probability/threshold algebra; local
build passed 2,124 jobs, and the fresh non-cached build timed out after 240 s
while compiling Mathlib from source at target `1759/2132` (recorded in
`lean_build_evidence.json`).  Full clean-checkout reproduction compiles and
reruns all simulations, analysis, checks and figures from a fresh git archive;
see `clean_checkout_evidence.json`.

Checks (`checks.py`, all assertions pass): neutral/unlinked exact recovery;
independent quadrature Stage 2 validation for 74 controls (`max rel 2.49e-7`);
exact small-population 16/8-state chains (simulator agreement and exact
copying-drift bound); 200 random-state algebraic bound checks; universal
bound on every prediction; phase-independent zero-association assertions;
threshold and suppression-budget assertions including contiguous ranges and
zero simultaneous points; convergence/duration/recombination checks; seed
uniqueness for 23,680 primary streams; deterministic limits; unit-elasticity
finite-difference check and raw-MC elasticity consistency.  Figures:
`fig_stage4_predictions.pdf` (π_ch, π_co, π_total, β_total; five distinct
labelled colors), `fig_stage4_mismatch_budget.pdf` (mismatch availability,
phase association, realised suppression, required vs realised/universal
bound), and `fig_stage4_density_recombination.pdf` (site-density fair-phase
factor and recombination sensitivity), all with legends and readable panels.
