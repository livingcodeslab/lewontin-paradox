# Molecular origins of Lewontin's plateau — Stage 3 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 3, on
`research/plateau-dialectic-2026-12` from the audited Stage 2 baseline
`b4889f3`. Code and outputs are under `analysis/molecular_origins_stage3/`.

## 1. Question and qualified conclusion

Can linkage to a neighboring W/S polymorphism and shared tract transmission
explain a substantial part of Lewontin's plateau without direct within-class
preference or an imposed population-size-dependent reduction of effective size?
The enterprise is model-relative: real populations also have demography,
population structure, mutation/selection context and other transmission
mechanisms. We ask what this minimal linked mechanism can contribute, not for an
exclusive biological explanation.

**Supported uncertainty-bounded conclusion: within the minimal calibrated model
and its controlled simulation error, linkage-driven suppression is far too
small to move total diversity to the low-diversity, shallow-slope benchmark.**
Across the primary calibrated grid `Nc=1e4–1e13` (`Ne=0.1Nc`, `M=0.2Nc`), the
calibrated MC linked total differs from the exact Stage 2 matched unlinked
reference by `-2.92% to +2.15%` (direct) and `-1.82% to +0.80%` saturating in
point estimates, with bootstrap 95% upper bounds at most `9.22%` and `9.03%`.
The level (`pi_total<=0.01643`) and elasticity (`beta_total in [0,0.1]`)
qualifying ranges are disjoint on the calibrated linked curves: only
`Nc=1e4–1.778e7` (14 points) passes the level, and only `Nc=1e10–1e13` (13
points) lies in the elasticity band; there are **zero simultaneous points**.
The required suppression across the level-active range (`Nc>=3.16e7`) is
`21.2–96.7%` direct (`22.1–96.7%` saturating), and at least `71%` for
`Nc>=1e8`; even the largest bootstrap upper bound is far below this. Where the
level passes, linked elasticity lower confidence bounds exceed `0.4` (far above
`0.1`); where elasticity is in band, linked total lower bounds exceed `0.2` (far
above `0.01643`). A conservative physical-maximum-recombination (`r_sim=0.5`)
eight-haplotype grid control differs from the four-base reference by at most
`13.2%` relative (`0.00958` absolute at `Nc=1.78e7`, where the population-dependent required
suppression profile is `~99.7%` while the level-only requirement is still 0;
`-0.24% to +0.77%` relative at `Nc=1e8–1e10`), and does
not change this conclusion.
This is a contribution estimate for one minimal mechanism, not a claim that all
biological linkage is absent or that other mechanisms are negligible.

## 2. Explicit eight-haplotype model and exact focal generator

State is eight haplotypes `(b,y)`, focal base `b in {A,T,G,C}` with
`F=I_c(b)` (S for G,C), neighbor W/S class `y in {W,S}`, `Y=I_y(y)`.
Joint haplotype frequencies `p_h` have `x_b=sum_y p_{b,y}`, focal class
`p=x_G+x_C`, neighbor class `y_S=sum_b p_{b,S}`, and
`d_b=p_{b,S}-x_b y_S`.

Generator:
1. **Copying/transmission:** class-only additive genic drift
   `s_eff p_h[(F_h-p)+(Y_h-y_S)]`, `s_eff=2u delta F(pi_ch)` evaluated once
   through the Stage 2 saturation fixed point; no direct within-class
   preference. Exact chains use the matched linear genic map.
2. **Mutation:** focal symmetric Jukes-Cantor mutation to each other base at
   `mu/3` (class flip `a=2mu/3`, within-class `nu=mu/3`) and neighbor symmetric
   class flip `a=2mu/3`.
3. **Tract recombination/uncoupling:** corrected event-weighted mixture
   `f=(0.99475,0.00525)`, means `m=(16.9,724.7) bp`, covered-base weights
   `w_i=f_i m_i/sum f_j m_j`, `q_i=-log(1-1/m_i)`,
   `K(d)=sum_i w_i exp(-q_i d)`,
   `r_phys(d)=min(1/2,1-(1-r_bp)^d)`,
   `r_eff(d)=min(1/2,1-(1-r_phys)(1-u(1-K(d))))`. Reassortment drift is
   `-r_eff(p_h-x_b y_y)` with product target `x_b y_y`. Default `d=1 bp`,
   exploratory `r_bp=1e-8` per bp (sensitivity 0–1e-5); at `d=1`,
   `K=0.951494`, `r_eff=3.9174e-7`.

**Exact focal generator.** For any focal-only observable `f(x)`:
\[
L_{\rm full} f(x)=L_{\rm Stage2}^{(s_{\rm eff},\mu)} f(x)
+s_{\rm eff}\sum_b d_b\,\partial_b f(x).
\]
`L_Stage2` is the Stage 2 four-allele operator (focal mutation, drift `1/(2M)`,
focal class selection `s_eff x_b(F_b-p)`). The symbolic identity is verified
with residual exactly `0` for unconditional `H=2p(1-p)`,
`Q_co=2(x_Ax_T+x_Gx_C)`, `T=H+Q_co`, and focal class drift
`L_full p=s_eff[p(1-p)+D_fy]+a(1-2p)`; checks also evaluate the joint-haplotype
linkage forcing directly from exact 8-haplotype stationary distributions (all
negative; e.g. `-2.987e-10` at `M=4,mu=.001,s=.01,r=0`, `-2.342e-5` at
`M=4,mu=.02,s=.2,r=0`). No class-conditioned identity or scalar exact balance is
assumed. `F` is evaluated once and `K(d)` only in `r_eff` (no double counting);
dropping the linkage term recovers Stage 2 exactly.

A rigorous coordinatewise-drift lower bound
`pi_co >= (2mu/3)/(1/M+8mu/3+4s_eff)` is respected by the exact Stage 2 matched
rows (not used as the linked prediction). The earlier nominal predictions that
violated it, and the unsupported multiplicative uncertainty envelope, are
withdrawn.

## 3. Controlled rescaled-Wright–Fisher simulation across the primary grid

The 8-haplotype diffusion depends on `alpha=M*mu`, `gamma=M*s`, `rho=M*r`. We
simulate matched discrete WF with an adaptive population size `M_sim` and
per-generation rates scaled by `M_actual/M_sim` so the products are preserved,
using fixed seeds, `R=128` independent replicates on 37 log-spaced
`Nc=1e4–1e13` points for five scenarios (neutral, unlinked direct/saturating,
linked direct/saturating); matched four-base simulations provide unlinked
references. `M_sim=1000–1.87e8`, maximum per-generation rates
`s'<=0.030`, `mu'<=4.94e-5`, `r'<=0.0042`; simulation length
`Tgen=max(3e5,5000/(M_actual*mu))` with 20% burn-in. A monomorphic event-driven
skip is used only when the generation event probability is `<0.01`; its
single-mutant conditional event approximation has O(alpha^2) multi-mutation
error at those points.

**Sampling engine.** An initial simulator build using libstdc++
`std::binomial_distribution` was rejected by the exact neutral benchmark (for
example `0.2419` versus exact `0.2281` at `Nc=1.78e8`). The committed code uses
`gsl_ran_binomial` with a deterministic GSL RNG seed per replicate; exact
neutral and finite-M stationary-chain comparisons pass below. Scripts
`simulate.py`, `simulate_extras.py`, `simulate_sensitivity_elasticity.py`,
`simulate_linkage_off.py` and source `wf_mc.cpp` record commands, parameters
and deterministic seeds. GSL is the only external numerical dependency of the
simulator (`g++ -O3 -fopenmp ... -lgsl -lgslcblas`).

**Control-variate calibration.** Raw absolute MC unlinked/neutral controls now
differ from exact Stage 2 diffusion by mean `-0.38%`, median `-0.005%`, maximum
absolute relative difference `9.50%` (`111` rows; `z` up to `3.15`; largest
relative offences are low-population statistical fluctuations). To remove
shared simulation bias while retaining the measured linkage response, we smooth
the simulated linked/unlinked component log-ratios
`log(pi_linked_sim/pi_unlinked_sim)` over `log Nc` by weighted cubic spline
(`s=n`, weights inverse delta-method SE; spline weighted residual sums
`37.0/27.5` direct H/Q and `37.0/32.9` saturating H/Q on 37 points), then apply
them to the exact Stage 2 unlinked component baselines. Confidence bounds are
256-draw parametric bootstrap fits of the same spline. This makes zero linkage
suppression exactly reproduce the audited Stage 2 unlinked predictions while
isolating the directly simulated linkage response. The bootstrap propagates MC
noise in the component log-ratios only; it does not propagate any residual
finite-rate bias in the log-ratios themselves, so bands are conditional on that
residual being small (as indicated by convergence checks).

**Independent validation and convergence.**
- **Direct simulator-vs-exact stationary chain validation**
  (`stage3_simulator_exact_validation.tsv`): five finite-`M` cases compare
  simulated time-averages to exact stationary solutions with matched
  selection/mutation/recombination conventions: four-base neutral
  (`M=4,mu=.02,s=0`) and selected (`M=4,mu=.02,s=.2`), and eight-haplotype
  `M=4,mu=.02,s=.2,r=.5`, `M=5,mu=.01,s=.2,r=.5`, `M=4,mu=.02,s=.2,r=1`.
  Maximum absolute relative difference `7.49e-4`, maximum `|z|=1.15`. Thus
  `r=1` chain values are explicitly labelled `r1_*`, not "unlinked".
- Exact finite-`M` eight-haplotype chains (10 cases, `M=4,5`, matched
  conventions) validate the weak-selection asymptotics: weak case
  `M=4,mu=.001,s=.01,r=0` has relative `Q_co` suppression `7.376809e-7`
  (total `7.367e-7`), O(s^2) scaling `3.999985`, neutral `r`-invariance
  `6.9e-18`, maximum exact total suppression `0.175%`.
- Half-rate convergence runs (`M_sim` doubled, per-generation `s,mu,r` halved,
  and `Tgen` doubled to preserve the scaled diffusion time; same production
  `M_sim` formula for both direct and saturating) at
  `Nc=1e4,1e6,1e8,1e10,1e13` compare linked versus matched unlinked suppression
  (with neutral for reference). Differences from production have maximum
  `|z|=1.63` (all 10 rows within 2 SE; maximum absolute difference `0.086` at
  low/mid `Nc` where statistical SE is `~4–6%`), while at `Nc=1e13` the two
  methods agree to `~1e-5` absolute suppression (`<=1.3e-5`, `|z|<=1.63`). Halved-rate raw
  unlinked totals agree with exact Stage 2 within `-2.68% to +4.11%` across
  the five checked census points; at `Nc=1e13` relative error is `<0.001%`.
  The convergence-table production suppression standard error uses the
  correct `L/U` ratio factor (not `1-L/U`).
- Exact deterministic `M->infinity` product fixed point (`D_fy=0`) gives
  direct `pi_total=0.501094234` and saturating `0.501214407`; these are exact
  limits separate from finite-grid `Nc=1e13` values
  (`0.501055` direct linked, `0.501176` saturating linked; unlinked
  `0.501054`/`0.501174`). Linkage suppression vanishes at the deterministic
  limit.

## 4. Matched predictions and suppression relative to controls

Primary 185-row table `stage3_predictions.tsv` (37 census points × 5
scenarios; `pi_ch`, `pi_co`, `pi_total`, elasticities, 95% intervals).
Selected values (`stage3_summary.tsv`):

| scenario | Nc | pi_ch | pi_co | pi_total | beta_total | suppression vs unlinked |
|---|---:|---:|---:|---:|---:|---:|
| neutral | 1e9 | 0.355407 | 0.177703 | 0.533110 | 0.289 | — |
| unlinked direct | 1e9 | 0.002188 | 0.275080 | 0.277268 | 0.445 | — |
| linked direct | 1e9 | 0.002189 | 0.275748 | 0.277937 | 0.444 | -0.24% |
| unlinked saturating | 1e9 | 0.002429 | 0.275013 | 0.277442 | 0.445 | — |
| linked saturating | 1e9 | 0.002429 | 0.275505 | 0.277935 | 0.444 | -0.18% |
| unlinked direct | 1e13 | 0.002188 | 0.498865 | 0.501054 | 8.1e-5 | — |
| linked direct | 1e13 | 0.002188 | 0.498866 | 0.501055 | 8.9e-5 | -0.0002% |
| linked saturating | 1e13 | 0.002429 | 0.498747 | 0.501176 | 1.1e-4 | -0.0005% |

At `Nc=1e6`, calibrated linked total is `0.001747` direct (`beta=0.888`) and
`0.001756` saturating (`beta=0.892`), versus exact unlinked
`0.001725`/`0.001737` (suppression `-1.24%`/`-1.05%`, i.e. linked slightly
higher); at `Nc=1e8` linked total `0.057029`/`0.057192` versus unlinked
`0.056793`/`0.057020` (suppression `-0.42%`/`-0.30%`; bootstrap upper 95%
`0.44%` direct, `3.49%` saturating). At `Nc=1e10`, linked total
`0.464062`/`0.464080` versus unlinked `0.463554`/`0.463683`.

Suppression relative neutral is also reported explicitly: because neutral lacks
the focal W/S bias, linked total is lower than neutral by `-2.92–62.0%` direct
(`-2.92%` at low census where linked is slightly above neutral) and
`-1.75–61.8%` saturating across the grid; these large values are mostly the
direct-focal class bias inherited from Stage 2, not an extra linkage effect.
Suppression relative unlinked isolates linkage (`-2.92% to +2.15%` direct,
`-1.82% to +0.80%` saturating point estimates; bootstrap bands include zero at
many points). All component curves and both controls are shown in
`fig_stage3_diversity_suppression.pdf` with five distinct labelled colors,
bottom legends, explicit `pi_ch`, `pi_co`, `pi_total` panels and controls
included in `pi_co`.

## 5. Population-dependent suppression budget

For each of the 74 mode × census rows (`stage3_suppression_budget.tsv`) we
compute the exact unlinked Stage 2 total `T_U` and elasticity `beta_U`, the
calibrated linked total/elasticity and bootstrap intervals, and both diagnostics:
1. **Level-only requirement** `S_level=max(0,1-0.01643/T_U)`.
2. **Population-dependent requirement** using the exact relation
   `beta_L = beta_U - dS/dlogNc/(1-S)`: a constant level-only suppression is
   not enough at low/intermediate census where `beta_U>0.1`. The local
   suppression slope must satisfy
   `dS/dlogNc in [(1-S)(beta_U-0.1), (1-S)beta_U]`; at `Nc=1e6`, this requires
   positive slope at least `0.781` direct (`0.796` saturating) at `S=0`, not
   zero. We also construct the maximal target curve subject to level≤0.01643
   and local log-growth≤0.1 across the entire primary grid; its required
   suppression profile `S_profile` starts at `0` at `Nc=1e4`, reaches `0.874`
   at `Nc=1e5`, `0.983` at `Nc=1e6`, `0.9992` at `Nc=1e8`, peaks at `0.99984`
   near `Nc=5.62e9`, and is `0.99971` at `Nc=1e13` (the permitted target rises
   once the unlinked elasticity is below `0.1`).
- **Qualified ranges:** level `Nc=1e4–1.778e7` (14 points) for both direct and
  saturating; elasticity `Nc=1e10–1e13` (13 points) for both; **zero
  simultaneous points**. Level upper-95% criterion also gives 14 points;
  elasticity 95%-interval criterion gives 12 points direct and 12 saturating.
- **Realised vs required:** realised suppression point estimates lie between
  `-2.92%` and `+2.15%` direct and `-1.82%` and `+0.80%` saturating, with
  upper 95% at most `9.22%` direct and `9.03%` saturating; the exact level
  requirement reaches `96.72%`, and the minimal population-dependent profile
  reaches `99.98%` suppression. The maximum absolute gap between required
  profile and realised suppression is `1.00625` direct / `1.00221` saturating
  (negative realised values included).
- **Crossover/limiting and thresholds:** the first level-active grid point
  (`Nc=3.16e7`) requires `21.2%` direct / `22.1%` saturating suppression; at
  `Nc=1e8` it requires `71.1%`/`71.2%`; the level range ends near `1.78e7`
  and the elasticity band begins at `1e10`. High-population totals approach
  exact unlinked saturation (`0.501055`/`0.501176` at finite `Nc=1e13`;
  exact `M->infinity` limits `0.501094`/`0.501214`). The `beta_L` relation
  computed from realised suppression has maximum residual `7.07e-4` direct and
  `2.13e-5` saturating (finite-stencil noise), confirming the derivative
  identity at the reported precision.

## 6. Linkage sensitivity, elasticity robustness and linkage-off controls

**Calibrated sensitivity responses** (`stage3_linkage_sensitivity.tsv`,
`stage3_simulation_sensitivity_elasticity.tsv`) use matched simulations at
`Nc=1e9` and neighbours `10^{8.75},10^{9.25}` for 24 settings (direct and
saturating). Point estimates and 1-SE uncertainties at `Nc=1e9`:
- separation `d=0,1,20,2000 bp`: point suppression lies in `-4.40% to +3.88%`
  across all rows; at `Nc=1e9` direct `+0.34% to +2.93%`, saturating
  `-1.66% to +3.88%`, all within about 1.5 SE of zero; no resolved trend.
  Linked elasticity at `Nc=1e9` lies `0.410–0.475` direct and `0.404–0.456`
  saturating (SE `0.028–0.032`), consistent with exact unlinked `0.445`.
- `r_bp=0,1e-8,1e-5` at `d=1 bp`: point suppression range `-4.69% to +4.53%`
  across all rows; at `Nc=1e9` direct `-0.94% to +0.44%`, saturating
  `-3.54% to +0.91%`; linked elasticity `0.453–0.477` direct and
  `0.385–0.409` saturating (SE `0.027–0.031`).
- `s_scale=0.01,0.1,0.3,3,10`: exact unlinked elasticity changes from `0.264`
  to `0.448`; linked estimates track within statistical error
  (`0.255–0.508`, SE `0.0046–0.082`), with point suppression `-5.41% to
  +6.44%` and no monotone resolved linkage response.

**Independent elasticity checks** (`stage3_elasticity_validation.tsv`,
`stage3_elasticity_validation_sensitivity.tsv`): a 5-point central log-log
finite-difference derivative of final calibrated linked totals agrees with the
stored spline derivative to max absolute difference `0.01034` and max relative
difference `1.77%` on the interior grid (coarse-grid one-sided endpoints are
reported separately, up to `0.072` absolute for steep `pi_ch` at `Nc=1e4–1e6`).
Direct three-census raw linked-total finite-difference derivatives at
`Nc=1e9` (from the independent sensitivity runs, without spline calibration)
give `0.476 ± 0.026` direct (`z=1.22` vs stored `0.444`) and
`0.438 ± 0.023` saturating (`z=-0.28` vs `0.444`).

**Linkage-off controls.** The matched four-base simulation is the Stage 2
unlinked reference used in every production comparison. Because the diffusion
`r_eff` is capped at the physical maximum `1/2` and a discrete 8-haplotype
chain at `r=1` is not the four-base chain, we quantified finite-`M` sampling-LD
differences in two ways:
1. Exact `M=4,5` chains (`stage3_linkage_off_control.tsv`):
   at `M=4,mu=.02,s=.2`, eight-haplotype vs matched four-base absolute
   `Q`/`H` differences are `5.59e-5/7.59e-5` at physical `r=0.5` and
   `3.55e-5/5.49e-5` at `r=1`; at `M=5`, `9.39e-5` at `r=.5` and `5.35e-5`
   at `r=1` (`r=1` columns are labelled `r1_*`, not unlinked), with relative
   suppression `0.14–0.16%` at `r=.5`.
2. Grid-level conservative physical-maximum-recombination control
   (`stage3_simulation_linkage_off_grid.tsv`, `R=512`): at each of the 37
   census points and both bias kinds we ran an eight-haplotype chain with the
   production scaled `M_sim,mu_sim,s_sim,Tgen` but `r_sim=0.5` (maximum
   physical per-generation recombination) and compared with the matched
   four-base simulation. Because `M_sim<=M_actual`, this has at least as much
   drift as the actual-`M` `r=0.5` eight-haplotype chain and is therefore a
   conservative empirical upper comparison for finite-`M` sampling LD. Across
   all 74 rows the mean relative difference is `+0.26%`, median `+0.0014%`,
   maximum absolute relative difference `13.19%` (`0.00958` absolute at
   `Nc=1.78e7` direct, `z=2.96`, 95% upper relative bound `21.9%`), while at
   `Nc=1e8` it is `-0.24%` direct/`-0.19%` saturating, at `Nc=1e9`
   `+0.77%`/`+0.20%`, and at `Nc=1e10` `+0.28%`/`+0.15%` (none exceeds `0.8%`
   magnitude above `Nc=1e8`). This measured discrepancy is carried explicitly
   in the interpretation; it is not dismissed as exact unlinked. At the
   worst low-census point the required profile is `~99.7%` (level-only 0), far above
   the `13.2%` control difference; at `Nc=1e8–1e10` the control discrepancy is
   far below the `71–97%` requirements.

## 7. Scope, limitations and reproducibility

The conclusion is model-relative and uncertainty-bounded: it applies to one
explicit additive eight-haplotype diffusion, calibrated tract/recombination
parameters and the stated simulation/control-variate procedure. The committed
simulator uses GSL binomial sampling after the exact neutral benchmark exposed
a discrete-sampling defect in an initial `std::binomial_distribution` path;
current raw controls match exact Stage 2 with mean `-0.38%`, median `-0.005%`,
maximum absolute relative `9.50%` and max `|z|=3.15`; the small linkage signal
is extracted by component log-ratio control-variate smoothing with bootstrap
bands (conditional on residual log-ratio bias being small), and half-rate
convergence checks confirm consistency within statistical error (max
`|z|=1.63`, all 10 within 2 SE) but cannot resolve low/mid-census suppression
more tightly than a few percent. The four-base reference differs from the
conservative eight-haplotype `r=.5` grid control by up to `13.2%` relative at
a low-census point (`<=0.77%` above `Nc=1e8`), explicitly quantified. This
cannot exclude other mechanisms or a different physical model; it does show
that linkage to one neighbor at the documented calibration is far too weak to
supply the `21–97%` suppression needed across the level-active range (and
`>=71%` at `Nc>=1e8`). It also does not impose a population-size-dependent
`Ne` reduction: `Ne=0.1Nc` and `M=0.2Nc` are fixed dimensional mappings in
every simulation.

Checks (`checks.py`, all assertions pass): symbolic exact focal-generator
identity; exact joint-haplotype covariance signs; 10-case exact 8-haplotype
chains plus direct simulator-vs-exact stationary comparisons for five M=4,5
cases; exact four-base/finite-M linkage-off chains and the 74-row grid control;
exact Stage 2 independent Kummer/Bessel comparison for all 111 controls
(`max independent error 5.19e-13`); calibrated spline residuals; bootstrap
ordering; component-share elasticity identity; 5-point finite-difference
elasticity validation and raw-MC three-point derivative check;
budget/derivative/profile assertions; sensitivity elasticity identity; and
deterministic limits. Figures:
`fig_stage3_diversity_suppression.pdf` (π_ch, π_co, π_total, β_total; five
distinct labelled colors; all five controls/linked curves included in π_co)
and `fig_stage3_budget_linkage.pdf` (realised/required suppression, separation
and selection-scale responses; single color legend and single linetype legend
at bottom, no clipping). Lean `Stage3LinkageElasticity.lean` proves
constant-total-suppression elasticity invariance, weighted component-elasticity
bounds, neutral level-forces-steep-elasticity and level ceiling infeasibility;
local build passed 2,123 jobs and fresh non-cached 240 s timeout is recorded.
Clean-checkout evidence reruns the simulation scripts and analysis in a fresh
archive; see `clean_checkout_evidence.json`.
