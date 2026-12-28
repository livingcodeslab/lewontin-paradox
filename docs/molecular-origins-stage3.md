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
calibrated MC linked total differs from the exact Stage 2 unlinked control by at
most `0.482%` (direct) or `2.67%` saturating in point estimates, with bootstrap
95% envelopes that still lie well below the `71–97%` suppression required where
the level benchmark is active. The level (`pi_total<=0.01643`) and elasticity
(`beta_total in [0,0.1]`) qualifying ranges are disjoint: only `Nc=1e4–1.778e7`
(14 points) passes the level on the calibrated linked curves, and only
`Nc=1e10–1e13` (13 points) lies in the elasticity band; there are **zero
simultaneous points**. Where the level passes, linked elasticity lower
confidence bounds exceed `0.4` (far above `0.1`); where elasticity is in band,
linked total lower bounds exceed `0.2` (far above `0.01643`).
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
controls. `M_sim=1000–1.87e8`, maximum per-generation rates
`s'<=0.030`, `mu'<=4.94e-5`, `r'<=0.0042`; simulation length
`Tgen=max(3e5,5000/(M_actual*mu))` with 20% burn-in. A monomorphic event-driven
skip is used only when the generation event probability is `<0.01`; its
single-mutant conditional event approximation has O(alpha^2) multi-mutation
error at those points. Scripts `simulate.py`, `simulate_extras.py`,
`simulate_sensitivity_elasticity.py` and source `wf_mc.cpp` record commands,
parameters and deterministic seeds.

**Control-variate calibration.** Raw absolute MC unlinked/neutral controls
differ from exact Stage 2 diffusion by mean `+3.12%`, median `+1.74%`, maximum
absolute relative difference `10.7%` (`111` rows; `z` up to `5.8`, reflecting
finite-rate/allowable discretization and Monte Carlo noise at the 128-replicate
level). To remove shared simulation bias while retaining the measured linkage
response, we smooth the simulated linked/unlinked component log-ratios
`log(pi_linked_sim/pi_unlinked_sim)` over `log Nc` by weighted cubic spline
(`s=n`, weights inverse delta-method SE; spline weighted residual sums
`24.3/28.8` for direct H/Q and `29.8/37.0` for saturating H/Q on 37 points),
then apply them to the exact Stage 2 unlinked component baselines. Confidence
bounds are 256-draw parametric bootstrap fits of the same spline. This makes
zero linkage suppression exactly reproduce the audited Stage 2 unlinked
predictions while isolating the directly simulated linkage response.

**Independent validation and convergence.**
- Exact finite-`M` 8-haplotype chains (10 cases, `M=4,5`, matched selection and
  mutation conventions) validate the simulator conventions: weak auditor case
  `M=4,mu=.001,s=.01,r=0` has relative `Q_co` suppression `7.376809e-7`
  (total `7.367e-7`), O(s^2) scaling `3.999985`, neutral `r`-invariance
  `6.9e-18`, maximum exact total suppression `0.175%` across the accessible
  chain grid. Exact chains are not claimed to replace finite-population
  diffusion estimates.
- Half-rate convergence runs (`M_sim` doubled, per-generation `s,mu,r` halved,
  and `Tgen` doubled to preserve the scaled diffusion time) at
  `Nc=1e4,1e6,1e8,1e10,1e13` compare linked versus matched unlinked suppression
  (with neutral for reference) and give differences from production with
  maximum `|z|=3.06` (7 of 10 rows within 2 SE); low/mid-population
  statistical uncertainty is large (`~4–6%` SE on suppression), while at
  `Nc=1e13` the two methods agree to `<1e-5` absolute suppression (`|z|<1`).
  At `Nc=1e8`, halving rates reduces the raw unlinked excess over exact Stage 2
  (derivable from `stage3_predictions.tsv` columns `sim_pi_total` and
  `stage2_unlinked_pi_total`) from `4.1%` to `1.5%` (direct) and from `8.7%`
  to `7.8%` (saturating); at `Nc=1e13` unlinked discrepancy is `<0.001%`. We therefore report finite-range statistical precision honestly
  rather than claiming exact pointwise control at low/intermediate `Nc`.
- Exact deterministic `M->infinity` product fixed point (`D_fy=0`) gives
  direct `pi_total=0.501094234` and saturating `0.501214407`; these are exact
  limits separate from finite-grid `Nc=1e13` values
  (`0.50105322` direct, `0.50117186` saturating calibrated linked; unlinked
  `0.50105364`/`0.50117382`). Linkage suppression vanishes at the deterministic
  limit.

## 4. Matched predictions and suppression relative to controls

Primary 185-row table `stage3_predictions.tsv` (37 census points × 5
scenarios; `pi_ch`, `pi_co`, `pi_total`, elasticities, 95% intervals).
Selected values (`stage3_summary.tsv`):

| scenario | Nc | pi_ch | pi_co | pi_total | beta_total | suppression vs unlinked |
|---|---:|---:|---:|---:|---:|---:|
| neutral | 1e9 | 0.355407 | 0.177703 | 0.533110 | 0.289 | — |
| unlinked direct | 1e9 | 0.002188 | 0.275080 | 0.277268 | 0.445 | — |
| linked direct | 1e9 | 0.002189 | 0.275030 | 0.277219 | 0.445 | 0.018% |
| unlinked saturating | 1e9 | 0.002429 | 0.275013 | 0.277442 | 0.445 | — |
| linked saturating | 1e9 | 0.002428 | 0.273265 | 0.275693 | 0.446 | 0.630% |
| unlinked direct | 1e13 | 0.002188 | 0.498865 | 0.501054 | 8.1e-5 | — |
| linked direct | 1e13 | 0.002189 | 0.498865 | 0.501053 | 1.1e-4 | 0.0001% |
| linked saturating | 1e13 | 0.002429 | 0.498743 | 0.501172 | 2.7e-5 | 0.0004% |

At `Nc=1e6`, calibrated linked total is `0.001723` direct (`beta=0.881`) and
`0.001766` saturating (`beta=0.862`), versus exact unlinked
`0.001725`/`0.001737`; at `Nc=1e8` linked total `0.056760`/`0.055495` versus
unlinked `0.056793`/`0.057020` (suppression `0.058%` direct, `2.675%`
saturating; bootstrap upper 95% `9.44%` saturating, still only one-eighth of
the 71.2% level requirement). At `Nc=1e10`, linked total
`0.463552`/`0.462495` versus unlinked `0.463554`/`0.463683`.

Suppression relative neutral is also reported explicitly: because neutral lacks
the focal W/S bias, linked total is lower than neutral by `0.35–62.2%` direct
and `-1.21–62.5%` saturating across the grid; these large values are mostly the
direct-focal class bias inherited from Stage 2, not an extra linkage effect.
Suppression relative unlinked isolates linkage (`-0.002% to +0.482%` direct,
`-3.01% to +2.67%` saturating point estimates; bootstrap bands include zero at
many points). All component curves and both controls are shown in
`fig_stage3_diversity_suppression.pdf` (explicit `pi_ch`, `pi_co`, `pi_total`
panels and distinct colors/legends).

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
   positive slope at least `0.781` direct (`0.796` saturating), not zero. We also
   construct the maximal target curve subject to level≤0.01643 and local
   log-growth≤0.1 across the entire primary grid; its required suppression
   profile `S_profile` starts at `0` at `Nc=1e4`, reaches `0.874` at `Nc=1e5`,
   `0.983` at `Nc=1e6`, `0.9992` at `Nc=1e8`, peaks at `0.99984` near
   `Nc=5.62e9`, and is `0.99971` at `Nc=1e13` (the permitted target rises once
   the unlinked elasticity is below `0.1`).
- **Qualified ranges:** level `Nc=1e4–1.778e7` (14 points) for both direct and
  saturating; elasticity `Nc=1e10–1e13` (13 points) for both; **zero
  simultaneous points**. Level upper-95% criterion also gives 14 points;
  elasticity 95%-interval criterion gives 13 points direct/12 saturating.
- **Realised vs required:** realised suppression point estimates at most
  `0.482%` direct and `2.67%` saturating, with upper 95% at most ~`9.44%`
  (saturating, `Nc=1e8`); the exact level requirement reaches `96.72%` and the
  minimal population-dependent profile reaches `99.98%` suppression. The
  maximum absolute gap between required profile and realised suppression is
  `0.99985` direct / `1.02718` saturating (negative realised values included).
- **Crossover/limiting:** the level range ends near `1.78e7` and the elasticity
  band begins at `1e10`; high-population totals approach exact unlinked
  saturation (`0.501054`/`0.501174` at the finite `Nc=1e13` grid endpoint;
  exact `M->infinity` limits `0.501094`/`0.501214`). The `beta_L` relation
  computed from realised suppression has maximum residual `5.1e-6` direct and
  `5.3e-3` saturating (finite-stencil noise), confirming the derivative
  identity at the reported precision.

## 6. Linkage sensitivity and linkage-off controls

**Calibrated sensitivity responses** (`stage3_linkage_sensitivity.tsv`,
`stage3_simulation_sensitivity_elasticity.tsv`) use matched simulations at
`Nc=1e9` and neighbors `10^{8.75},10^{9.25}` for 24 settings (direct and
saturating). Point estimates and 1-SE uncertainties at `Nc=1e9`:
- separation `d=0,1,20,2000 bp`: point suppression lies in `-3.39% to +3.88%`
  across all census/bias rows (at `Nc=1e9`: direct `-2.10% to -1.11%`,
  saturating `-3.39% to +0.16%`), no resolved trend and within about 1.5 SE of
  zero; `B`/kernel shifts are below MC resolution. Linked elasticity estimates
  at `Nc=1e9` lie `0.437–0.447` (direct) and `0.445–0.460` (saturating),
  consistent with exact unlinked `beta=0.445` within ~1 SE.
- `r_bp=0,1e-8,1e-5` at `d=1 bp`: suppression within ±`4.3%`; elasticity
  estimates `0.428–0.466` direct, `0.430–0.482` saturating (SE `0.026–0.030`).
- `s_scale=0.01,0.1,0.3,3,10`: exact unlinked elasticity changes from `0.264`
  to `0.448`; linked estimates track within statistical error
  (`0.264–0.573`, SE `0.0045–0.081`), with no significant resolved suppression
  (point suppression `-11.8% to +11.7%` with SE `0.3–6.4%`).

**Linkage-off controls.** The matched four-base simulation is the unlinked
control used in every production comparison. Because the diffusion `r_eff` is
capped at the physical maximum `1/2` and a discrete 8-haplotype chain at
`r=1` is not exactly the four-base chain, we quantified the finite-`M`
sampling-LD difference with exact chains
(`stage3_linkage_off_control.tsv`): at `M=4,mu=.02,s=.2`, eight-haplotype vs
matched four-base `abs_diff_Q=5.59e-5` at physical `r=0.5` and `3.55e-5` at
`r=1`; at `M=5`, `9.39e-5` (`r=.5`) and `5.35e-5` (`r=1`), with relative
suppression `0.14–0.16%` (`r=.5`) and `0.09–0.10%` (`r=1`). Thus four-base is
an ideal unlinked control with an explicitly bounded (not assumed exact)
finite-M sampling-LD difference of order `1e-4` in absolute diversity,
supporting but not overstating the linkage-off reference.

## 7. Scope, limitations and reproducibility

The conclusion is model-relative and uncertainty-bounded: it applies to one
explicit additive eight-haplotype diffusion, calibrated tract/recombination
parameters and the stated simulation/control-variate procedure. Raw simulation
absolute controls have finite-rate/systematic differences from exact Stage 2
(mean `+3.1%`, max relative `10.7%`); the small linkage signal is extracted by
component log-ratio control variate smoothing with bootstrap bands, and
half-rate convergence checks confirm consistency within statistical error but
cannot resolve low/mid-census suppression more tightly than roughly several
percent. The parametric bootstrap propagates MC noise in the component
log-ratios only; it does not propagate any residual finite-rate bias in the
log-ratio itself, so the bands are conditional on that residual bias being
small, as indicated by the half-rate comparisons. This cannot exclude other mechanisms or a different physical model;
it does show that linkage to one neighbor at the documented calibration is far
too weak to supply the 71–97% suppression needed for the benchmark. It also
does not impose a population-size-dependent `Ne` reduction: `Ne=0.1Nc` and
`M=0.2Nc` are fixed dimensional mappings in every simulation.

Checks (`checks.py`, all assertions pass): symbolic exact focal-generator
identity; exact joint-haplotype covariance signs; 10-case exact 8-haplotype and
four-base linkage-off controls; exact Stage 2 independent Kummer/Bessel
comparison for all 111 controls (`max independent error 5.19e-13`); verifies
spline residuals, bootstrap ordering, component-share elasticity identity,
budget derivative relation, no-simultaneous flags, required-profile growth
bound, sensitivity elasticity identity, and deterministic limits. Figures:
`fig_stage3_diversity_suppression.pdf` (π_ch, π_co, π_total, β_total) and
`fig_stage3_budget_linkage.pdf` (realised/required suppression, separation and
selection-scale responses). Lean `Stage3LinkageElasticity.lean` proves
constant-total-suppression elasticity invariance, weighted component-elasticity
bounds, neutral level-forces-steep-elasticity and level ceiling infeasibility;
local build passed 2,123 jobs and fresh non-cached 240 s timeout is recorded.
Final clean-checkout evidence and independent adversarial review are recorded
in the repository at the tagged branch head.
