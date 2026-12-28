# Molecular origins of Lewontin's plateau — Stage 4 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 4, on
`research/plateau-dialectic-2026-12` from the audited Stage 3 baseline
`2497408`. Code and outputs are under `analysis/molecular_origins_stage4/`.
This is the second audit revision. It adds a coverage-dependent joint copying
model over the stated tract mixture, separates sampling association from
deterministic copy/recombination association using unsigned RMS statistics and
no-sampling deterministic baselines, solves the phase-projection equilibrium on
the product marginal manifold, states and formalizes the stationary-expectation
averaging step, and delimits the universal bound's non-binding benchmark-only
implications.

## 1. Question and qualified conclusion

Can collective, phase-dependent transmission across multiple neighbouring W/S
polymorphisms rescue the molecular plateau hypothesis without direct
within-class preference or an imposed population-size-dependent reduction in
effective size?  This is a model-relative question about one minimal
tract-level mechanism, not a claim that all biological mechanisms are captured
or excluded.  Real populations also experience demography, structure, linked
selection and mutation/repair context.

**Supported uncertainty-bounded negative conclusion: within the minimal
coverage-dependent collective tract model, with the calibrated tract-event
budget held fixed, multi-site phase-dependent copying does not rescue the
low-diversity, shallow-slope benchmark.**  Across `Nc=1e4–1e13` (`Ne=0.1Nc`,
`M=0.2Nc`), calibrated multi-site linked total differs from the matched exact
unlinked biased control by `-0.106% to +1.079%` point estimates (joint-
bootstrap upper 95% at most `4.60%`); single-neighbour ranges from `-0.0053% to
+0.907%` (upper 95% `3.69%`), the phase-independent projection control from
`-0.182% to +0.140%` (upper 95% `3.32%`), and the compressed linkage-off
control from `-0.164% to +0.752%` (upper 95% `4.22%`).  Level
(`pi_total<=0.01643`) and elasticity (`beta_total in [0,0.1]`) qualifying
ranges are disjoint for all four scenarios: 14 points at
`Nc=1e4–1.778e7` satisfy the level and 13 points at `Nc=1e10–1e13` satisfy the
elasticity band, with **zero simultaneous points** (upper-95% level counts 14
and elasticity-interval counts 13).

**Collective bound and its precise scope.**  For any bounded class-copying
pair kernel `hdir(a,r)` over an arbitrary finite haplotype/neighbour space,
including any convex mixture of coverage masks, the stationary expectation of
the GC-conserving component obeys
\[
\mathbb{E}[Q_{\rm co}]\ge
\frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}},
\]
where the pointwise diffusion generator moment identity
`Q_co(x)(1/M+8mu/3)=2mu/3+C_Q(x)` is stated as the generator balance and then
averaged over the finite stationary distribution (`sum pi=1`); Lean formalizes
this expectation step as `stationary_expectation_q_lower_bound`, together with
the coverage-compatible microscopic pair-kernel bound `abs_pairFocalDrift_le`.
The bound is independent of the number and nature of neighbouring sites,
coverage masks, phase coherence and recombination.  It is necessary only, not
sufficient, does not cover direct within-class transmission discrimination,
and the full multi-locus diffusion generator identity is not formalized in
Lean.

**Benchmark-only scope.**  The diagnostic level benchmark alone implies only
`Q_co<=T<=0.01643`, hence `q_bound<=0.01643`.  Across the entire grid the
maximal-bias bound reaches at most `1.9505e-4`, far below `0.01643`; the
largest benchmark-implied necessary `u*delta_max` is `4.3678e-8` at
`Nc=1e13` (`u>=8.7357e-8`, `0.0111x` calibrated `U=7.87e-6`, at
`delta_max=1/2`; at calibrated `U` it requires only `delta_max>=0.00555`, below
calibrated `delta=0.178`).  Thus this bound by itself does **not** rule out the
level benchmark and does not imply that no finite site density or phase
coherence can help.

**Conditional auxiliary anchor profile.**  If one additionally imposes an
auxiliary control-anchored target curve starting at matched exact unlinked
diversity at `Nc=1e4`, never exceeding the matched unlinked curve, and growing
at log-log slope at most `0.1` up to the `0.01643` cap, then the conditional
target at `Nc=1e6` is `2.9216e-5` and requires `u*delta_max>=2.5038e-5` from
`Q_co` alone.  At `delta_max=1/2` this requires `u>=5.0075e-5`, `6.36x`
calibrated `U` (grid maximum `5.1245e-5`, `6.51x U`, at `Nc=5.62e5`); at
calibrated `U` it requires `delta_max>=3.18` at `Nc=1e6` and `3.256` at the
grid maximum (`17.9–18.3x` calibrated `delta=0.178`), exceeding the
probability cap `1/2`.  The maximal-bias bound exceeds the anchor target at
34 of 37 grid points (`Nc>=5.62e4`).  These anchor-profile thresholds are
conditional on the auxiliary restrictions, are not consequences of the two
diagnostic benchmarks alone, are necessary rather than sufficient, and do not
bound mechanisms outside the bounded class-copying generator.

At high census the exact-generator biased deterministic limits (coverage d=1,
nonzero default recombination) are `0.501094234` (focal-only unlinked),
`0.501095429` (single neighbour), `0.501096624` (multi-site) and
`0.501096631` (phase projection), versus neutral `0.75`: the high-population
flattening is ordinary mutation saturation of within-class identity, not
formation of a low plateau.

## 2. Coverage-dependent minimal tract-level model

The focal site has four nucleotides `b in {A,T,G,C}` with S-class indicator
`F=I(b in {G,C})`.  The minimal multi-site tract has two flanking W/S
polymorphisms at positions `-d,+d` (default `d=1 bp`) with bits `y1,y2 in
{W,S}`.  Thus `kmax=2` uses `4*2^2=16` haplotypes `h=(b,y1,y2)`; the
single-neighbour limit uses 8 states and the focal-only limit 4.

**Tract coverage mixture.**  The corrected event-weighted Stage 3 tract
mixture gives
`f=(0.99475,0.00525)`, `m=(16.9,724.7) bp`, `w_i=f_i m_i/sum f_j m_j`,
`q_i=-log(1-1/m_i)` and `K(d)=sum_i w_i exp(-q_i d)`.  Conditional on a tract
event covering the focal site, coverage of both flanks `-d,+d` requires span
`2d` and has probability `K(2d)`; each individual flank has marginal coverage
`K(d)`.  The coverage-class probabilities are therefore
\[
w_0=1-2K(d)+K(2d)\quad(\text{focal only}),\qquad
w_L=w_R=K(d)-K(2d)\quad(\text{one flank}),\qquad
w_B=K(2d)\quad(\text{both flanks}),
\]
for `kmax=2`, and `(w_0,w_1)=(1-K(d),K(d))` for `kmax=1`; `kmax=0` is
focal-only (`w_0=1`).  At `d=1 bp`, `K(d)=0.951494`, `K(2d)=0.905843`
(`w0=0.002855`, `wL=wR=0.045651`, `wB=0.905843`); at `20 bp`,
`K(2d)=0.245724` (`w0=0.405134`, `wL=wR=0.174571`, `wB=0.245724`); at
`2000 bp`, `K(2d)=0.0007368` (`w0=0.977415`, `wL=wR=0.010924`,
`wB=0.0007368`).  These values are tabulated in
`stage4_coverage_weights.tsv`.

**Coverage-dependent joint copying.**  For a covered-neighbour mask `C`
(`none`, `left`, `right`, `both`), score only covered sites:
`S_C(h)=F_b+sum_{j in C} y_j`.  For ordered donor/recipient pair `(a,r)`,
recipient `r` receives donor `a`'s covered alleles (focal always covered) with
probability `1/2+delta*sgn(S_C(a)-S_C(r))`; uncovered recipient alleles are
retained.  Let `c_C(a,r)` denote the resulting recipient haplotype.  The exact
coverage-mixture drift numerator is
\[
D_C(h)=\sum_{a,r}p_a p_r\,\mathrm{sgn}(S_C(a)-S_C(r))
\bigl(\mathbf 1_{c_C(a,r)=h}-\mathbf 1_{r=h}\bigr),\qquad
g_h=u\delta\sum_C w_C D_C(h).
\]
This is a coverage-dependent joint transmission model: at short distance both
flanks are usually included (`90.58%` both at 1 bp); at 20 bp only
`24.57%` of events include both; at 2000 bp `97.74%` cover focal only and
only `0.0737%` cover both.  Holding the tract-event fraction `u=7.87e-6` and
per-event bias `delta=0.178` fixed, site density/covered masks change mismatch
exposure but not the event budget.  At full coverage `D_C(h)=2p_h phi(S_h)` as
in the previous model; for focal-only coverage only focal base frequencies are
biased while neighbour configurations are retained.  No within-class focal
identity preference is introduced.

**Mutation and recombination.**  Focal symmetric Jukes–Cantor mutation to each
other base at `mu/3`; each neighbour flips W/S symmetrically at `a=2mu/3`.
Recombination uses
`r_phys(d)=min(1/2,1-(1-r_bp)^d)` and
`r_eff(d)=min(1/2,1-(1-r_phys)(1-U(1-K(d))))`; at default `d=1`,
`r_eff=3.9174e-7`.  For two neighbours the interval-break mixture is
`(1-r)^2` no break, `r(1-r)` one interval break (product across that interval)
and `r^2` both breaks (product across all three site marginals); one neighbour
uses `(1-r)` unchanged plus `r` product.  The mixture is exploratory and is
tested at `d=1,20,2000 bp`, where **both coverage weights and `r_eff` change
together**; the universal suppression bound does not depend on either.

**Tract-event budget and mismatch availability.**  Mismatch availability is
endogenous; the average pairwise value is
`E[m]=H_focal+H_neighbor1+H_neighbor2` with `H_focal=2p(1-p)` and
`H_j=2q_j(1-q_j)`.  Under independent fair phase with equal neighbour mismatch
probability `H`, the focal marginal bias factor for `k` covered neighbours is
`G_k(H)=E[sgn(1+sum_{j=1}^k X_j)]`, `X_j in {-1,0,+1}` with
`P(X_j=0)=1-H`, `P(X_j=+-1)=H/2`; `G_2(H)=1-H+H^2/2` and
`G_20(1)=0.1762`.  Increased site density therefore dilutes fair-phase marginal
bias, while actual coverage of distant flanks further lowers joint exposure.
`stage4_site_density_bounds.tsv` records `G_k(H)` for `k=0–20`; the coverage
weights table records the exact `K(d),K(2d)` probabilities.

**Limits and controls.**
- **Focal-only unlinked-biased (`kmax=0`)** reduces exactly to the Stage 2
  direct model with `S0=2U delta=2.80172e-6`.  It removes both neighbours and
  mismatch exposure; it is not a linkage-off limit with neighbours retained.
- **Single-neighbour (`kmax=1`)** uses coverage weights `(1-K(d),K(d))`.
- **Neutral** `delta=0` (or `u=0`) gives neutral four-allele dynamics with
  linked neighbours retained.
- **Phase-independent projection** projects the realised 16-state distribution
  to `p(b,y1,y2)=x_b product_j Bernoulli(q_j)` after sampling.  It preserves
  focal/neighbour marginals and mismatch exposure but removes focal–neighbour
  and neighbour–neighbour associations including finite-population sampling
  associations by construction; it is an exploratory control, not a
  linkage-off limit.  Its deterministic phase equilibrium is solved on the
  product marginal manifold rather than by projecting a drift vector.
- **Compressed linkage-off control (`linkage_off`)** retains both neighbours
  in mutation and coverage-dependent copying, uses maximal per-generation
  `r_sim=0.5` in the compressed `M_sim` chain (`M_sim<=M_actual`) and no
  post-sampling projection.  Compression changes the dimensionless copying to
  recombination ratio; therefore phase correlations in this control are **not**
  claimed as a conservative actual-`M` sampling-LD estimate.  Sampling LD is
  separated explicitly below using RMS statistics, deterministic no-sampling
  baselines and the matched neutral linkage-off control.

## 3. Shared local phase decomposition and collective suppression bound

For a fixed mask `C` and focal base `b`, the drift contribution is
\[
B_b^C = u\delta\sum_{h:\,\mathrm{base}(h)=b} D_C(h).
\]
For `kmax=2`, full coverage (`C=both`) gives
`B_b^C=2u delta sum_y p_{b,y} phi_{F_b+S_y}` as before, while partial coverage
gives the corresponding joint drift for focal plus covered alleles.  The
coverage-total focal drift is `B_b=sum_C w_C B_b^C`.  Define focal marginal
`x_b=sum_y p_{b,y}`, joint neighbour marginal `q_y=sum_b p_{b,y}`, and the
focal–neighbour independent baseline `p0_{b,y}=x_b q_y`.  Define
`B_b^{ind}=sum_C w_C B_b^C(p0)` and `B_b^{assoc}=B_b-B_b^{ind}`.  For the
fully covered mask, `B_b^{ind}=2u delta x_b sum_k Q_k phi0_{F_b+k}`, where
`Q_k=sum_{y:|y|=k}q_y` is the neighbour-count distribution and `phi0` is
evaluated from the baseline score distribution `C0_t=sum_{F_b+S_y=t}x_b q_y`.
Thus `phi` is phase-dependent; the baseline uses the neighbour-count `Q_k` and
`phi0`, not the total-score `C_k` with actual `phi`.  The association term
`B_b^{assoc}` has **no universal sign**: positive focal–neighbour association
need not reinforce focal bias.  The exact identity
`B_b=B_b^{ind}+B_b^{assoc}` and the coverage-mixture drift are verified against
an independent ordered-pair implementation on 200 random distributions, all
1,554 exact stationary states, and deterministic fixed points
(`stage4_phase_decomposition_validation.tsv`,
`stage4_phase_decomposition_deterministic.tsv`; neutral `delta=0` entries are
identically zero).

For `Q_co=2(x_Ax_T+x_Gx_C)` the diffusion generator moment balance is
`Q_co(x)(1/M+8mu/3)=2mu/3+C_Q(x)`.  Averaging over a finite stationary
distribution `pi` (`sum pi=1`) gives the expected balance
`E[Q_co](1/M+8mu/3)=2mu/3+E[C_Q]`.  From any bounded coverage-mixture pair
kernel `|hdir(a,r)|<=delta_max`, the focal base drift obeys
`|B_b|<=2u delta_max x_b` because each pair event changes the focal base
indicator by at most `|1_{base(a)=b}-1_{base(r)=b}|`; summing with probability
weights yields `sum p_a p_r |I_a-I_r|<=2x_b`.  Hence
`|C_Q|<=4u delta_max Q_co` pointwise, and after stationary averaging
\[
\mathbb{E}[Q_{\rm co}]\ge
\frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}}.
\]
This coverage-compatible proof and the finite-state expectation averaging step
are formalized in `lean/src/LewontinParadox/Stage4CollectiveBound.lean`
(`abs_pairFocalDrift_le`, `microscopic_copying_cq_bound`,
`stationary_expectation_q_lower_bound`, `collective_bound_uniform_in_neighbor_space`,
`microscopic_necessary_u_delta_threshold`,
`necessary_event_rate_at_max_bias`).  The module assumes the pointwise
generator moment balance as a hypothesis and does not formalize the full
multi-locus diffusion or simulations.  The bound is independent of neighbour
space, coverage mask mixture, phase coherence and recombination; it is
necessary only and does **not** use Stage 3 additive thresholds.

For any explicitly specified target total diversity `T>=Q_co`, the
target-specific necessary threshold is
\(u\delta_{\max}\ge((2\mu/3)/T-1/M-8\mu/3)/4\).  As detailed in §1 and §6,
applying this to the benchmark level `0.01643` gives only weak non-binding
thresholds; the stronger 6.36–6.51× event-rate figures apply only to the
auxiliary control-anchored target profile and are conditional, not universal.

## 4. Numerical solution and independent validation

The 16/8/4-state diffusion is simulated by a rescaled discrete Wright–Fisher
model preserving `M*mu`, `M*u`, `M*r` for tract-mixture scenarios (`M_sim`
adaptive with cap `2*u_sim*delta<=0.03`; `M_sim=1000–1.87e8`;
`mu_sim<=4.93e-5`; `u_sim<=0.0843`; `r_sim<=0.0042` default, and explicit
`r_sim=0.5` for compressed linkage-off; `Tgen=max(3e5,5000/(M_actual*mu),30/mu_sim)`;
20% burn-in; GSL binomial sampling; distinct `splitmix64` streams; exact
conditional multinomial monomorphic shortcut when event probability `<0.01`).
Coverage-class weights are passed explicitly to every generation.  Primary runs
use `R=128` independent replicates on the 37-point grid for seven scenarios:
neutral, neutral linkage-off, focal-only unlinked-biased, single-neighbour,
multi-site, phase-independent projection, and compressed linkage-off.
Monomorphic waiting intervals are accumulated with full time weight in
numerator and denominator; neutral `mean_pS` is within `0.022` of `0.5` and
`mean_qn` within `0.018`.  Phase correlation is the Cauchy–Schwarz-bounded
`corr(F,K=y1+y2)` with `Var(K)` including neighbour covariance; signed mean
phase covariance/correlation and unsigned mean-square/RMS versions are
recorded (`mean_phase_cov2`, `mean_phase_corr2`, `rms_phase_cov`,
`rms_phase_corr`).

Matched neutral and focal-only unlinked predictions are exact Stage 2 curves.
Linked/linkage-off component log-ratios relative to matched unlinked simulation
are smoothed by weighted cubic spline (`s=n`) and applied to the exact Stage 2
unlinked baseline.  Uncertainty uses a joint replicate bootstrap: the same
resampled replicate indices are used for H and Q within each `Nc` and scenario,
both splines are refitted, and total diversity/elasticity are recomputed from each resampled curve over 256 draws, with
percentile bands widened only to include the point.  Spline weighted residual
sums are `36.9/21.0` single-neighbour, `37.0/14.6` multi-site, `27.7/24.0`
phase-independent and `37.0/34.2` linkage-off for H/Q.

**Raw validation.**  Neutral simulation versus exact Stage 2 has max absolute
relative error `1.73%` total, `2.63%` H, `2.43%` Q (max `|z|` 2.99); neutral
linkage-off `1.56%/2.23%/3.20%` (max `|z|` 2.22); focal-only unlinked-biased
`2.02%/2.76%/2.85%` (max totals/Q `|z|` 1.56; H max `|z|=7.05` at tiny MC SE,
while maximum H relative error is 2.76%).  These raw biases are reported and
controlled by component-wise control variates with joint bootstrap uncertainty.

**Independent checks.**  Logit-coordinate quadrature for all 74 neutral/unlinked
Stage 2 controls gives max relative error `2.49e-7`.  Exact small-population
Markov chains validate simulator conventions for multi-site M=2 (136 states)
and M=3 (816 states), single-neighbour M=4 (330 states), compressed
linkage-off M=2 (`r=.5`), and neutral linkage-off M=2 (`r=.5`) with
`mu=.05,u=.10,delta=.178`; all total/H/Q/mismatch/pS/phase-correlation
`|z|<=2.82`.  Exact `C_Q` bound holds on stationary chains and random states;
100 random microscopic pairwise kernels satisfy `|B_b|<=2u delta_max x_b`
and `|C_Q|<=4u delta_max Q_co`; coverage-mixture drift matches the independent
ordered-pair implementation on random states and respects the same bound.
Half-rate convergence across 35 comparisons has max `|z_total|=2.17`
(33/35 within 2 SE), max `|z_suppression|=2.17`, and max absolute suppression
change `0.068`.  Duration checks at `Nc=1e9` (five linked scenarios, base vs
2x Tgen) have max `|z|=0.897` and max relative change `1.71%`.  Recombination/
distance sensitivity at `Nc=1e9` over `d=1,20,2000 bp`
(`r_eff=3.92e-7,4.76e-6,2.78e-5`) gives multi-site suppression vs exact
unlinked `-0.44%, +0.037%, +2.02%` and phase projection `+0.30%, +3.00%,
-0.58%` with `SE` `1.30–1.42%` (no resolved monotone trend; coverage weights
and r_eff both change with distance).

**Exact deterministic limits.**  Solving the exact first-order generator
`L(f)=0` with coverage d=1 and nonzero default `r_eff=3.9174e-7` (residuals
below `2.7e-23`, positive minimum probabilities) gives neutral `0.750000`,
focal-only `0.501094234`, single `0.501095429`, multi-site `0.501096624`, and
phase projection `0.501096631`.  The phase-projection fixed point is solved on
the product marginal manifold `f_prod(x,q)`; its product-independence residual
is `1.08e-19`, neighbour-marginal drift `1.25e-22`, and full-generator
off-manifold residual `5.03e-12` (not claimed as a full `L(f)=0` residual).  An
independently coded generator integrated by BDF from the uniform state
reproduces multi-site `0.501096624` within `1e-10` with residual `3.1e-25`.
Uncompressed deterministic no-sampling phase associations at biological rates
(coverage d=1) are `phase_corr=9.519e-4` single, `1.344e-3` multi and
`4.351e-9` for linkage-off at `r=.5` (`stage4_deterministic_uncompressed_phase.tsv`).

**Sampling-association separation.**  `stage4_sampling_ld.tsv` compares
stochastic mean covariance/correlation and unsigned RMS with deterministic
no-sampling fixed points at identical scaled rates and coverage weights.
`sampling_rms_cov = sqrt(mean[(C_t - C_det)^2]) =
sqrt(mean_phase_cov2 - 2*C_det*mean_phase_cov + C_det^2)`, so it equals RMS
covariance when the deterministic baseline is zero (neutral controls).  At
`Nc=1e13`, compressed linkage-off has mean phase covariance `3.384e-8`
(deterministic compressed baseline `3.384e-8`; deterministic compressed
correlation `4.2570e-5`, stochastic mean `4.2564e-5`), RMS covariance
`7.543e-8`, sampling RMS covariance `6.741e-8`, and RMS correlation `9.49e-5`;
the uncompressed deterministic correlation is only `4.351e-9`.  Thus the
reported signed correlation of the compressed linkage-off control is dominated
by deterministic scaled copy/recombination strength, not by sampling, and is
not used as a conservative estimate of actual-M sampling LD.  Pure sampling
association is quantified by the neutral linkage-off control, whose
deterministic phase baseline is zero: at `Nc=1e13` mean covariance is
`3.21e-10` while RMS covariance is `1.494e-5` (RMS correlation `8.45e-5`), and
across the grid its maxima are RMS covariance `1.159e-3` and RMS correlation
`0.0191`.  The comparison of signed mean and unsigned RMS demonstrates that
signed means cancel positive and negative sampling fluctuations; all sampling
statistics are reported separately from deterministic association.

## 5. Predictions, mismatch exposure, phase and sampling

Selected calibrated totals (`stage4_predictions.tsv`; neutral/unlinked exact
and calibrated MC linked/linkage-off):

| Nc | neutral | unlinked-biased | single-neighbour | multi-site | phase-independent | linkage-off |
|---:|---:|---:|---:|---:|---:|---:|
| 1e6 | 0.001839 | 0.001725 | 0.001720 | 0.001719 | 0.001726 | 0.001717 |
| 1e8 | 0.147976 | 0.056793 | 0.056795 | 0.056847 | 0.056865 | 0.056872 |
| 1e9 | 0.533110 | 0.277268 | 0.277275 | 0.277427 | 0.277428 | 0.277467 |
| 1e10 | 0.720680 | 0.463554 | 0.463556 | 0.463693 | 0.463647 | 0.463692 |
| 1e13 | 0.749969 | 0.501054 | 0.501054 | 0.501054 | 0.501055 | 0.501057 |

At `Nc=1e9`, unlinked `pi_ch/pi_co/pi_total = 0.002188/0.275080/0.277268`;
single `0.002189/0.275086/0.277275`; multi
`0.002192/0.275235/0.277427`; phase `0.002192/0.275236/0.277428`;
linkage-off `0.002194/0.275272/0.277467`; neutral
`0.355407/0.177703/0.533110`.  All linked models are far below neutral due the
focal class bias inherited from the single-site mechanism, but differ from
matched unlinked by small percentages: at `Nc=1e9`, multi is `-0.057%` and
linkage-off `-0.072%` relative to unlinked (point suppression negative), and
`47.96%` below neutral.

**Coverage, mismatch and phase.**  At `Nc=1e9`, expected W/S mismatches per
random homologue pair are `0.002188` (unlinked), `0.004488` (single),
`0.006802` (multi), `0.006797` (phase-independent), `0.006807` (linkage-off)
and `1.06622` (neutral); multi/single ratio is `1.480–1.523` across the grid,
and multi minus phase-independent mismatch density is at most `1.57e-4`.
Coverage-dependent copying reduces both-flank exposure dramatically at large
separation: at `d=2000 bp` `wB=7.37e-4`, yet mismatch density includes
focal-plus-neighbour contributions from mutations and the single-flank/focal
events; copying itself still scores whatever flanks are covered.  Phase
correlations at `Nc=1e9`: single `0.000605`, multi `0.000927`, compression
linkage-off `3.63e-5`, neutral `-0.000272`, neutral linkage-off `2.03e-6`,
phase-independent residual `2.5e-14`; unsigned RMS correlations are much
larger (`0.0228`, `0.0251`, `0.00817`, `0.0764`, `0.00845`, `<3e-13`),
illustrating cancellation in signed means.  The calibrated total difference
between multi-site and phase-independent projection ranges `-2.04e-5 to
+4.95e-5` (suppression difference `-0.00010 to +0.00939`, largest at low
census where totals are tiny and uncertain), and compressed linkage-off minus
multi-site total ranges `-1.68e-5 to +4.18e-5`.  Sampling LD is separated in
§4; signed correlation alone does not establish sampling magnitude.

## 6. Suppression budget, uncertainty and target-specific thresholds

The benchmark budget (`stage4_suppression_budget.tsv`) compares each linked
scenario with exact unlinked-biased:
- **Qualified ranges:** for all four scenarios, `pi_total<=0.01643` holds for
  `Nc=1e4–1.778e7` (14 points) and `beta_total in [0,0.1]` holds for
  `Nc=1e10–1e13` (13 points); **zero simultaneous points**.  Upper-95% level
  counts are 14 and elasticity-interval counts 13.  Required level-only
  suppression relative to unlinked reaches `96.72%`; the conditional auxiliary
  anchor profile is `0` at `1e4`, `98.31%` at `1e6` (target `2.9216e-5`),
  `99.92%` at `1e8`, peaks at `99.984%` at `Nc=5.62e9`, and is `99.971%` at
  `1e13`.  Realised suppression point ranges are single `-0.0053% to +0.907%`,
  multi `-0.106% to +1.079%`, phase `-0.182% to +0.140%`, linkage-off
  `-0.164% to +0.752%`, with upper-95% maxima `3.69%`, `4.60%`, `3.32%`,
  `4.22%`.  Maximum absolute anchor-minus-realised gaps are `0.99985` single,
  `1.00040` multi, `1.00054` phase, `1.00068` linkage-off.  The derivative
  relation `beta_L=beta_U-dS/dlogNc/(1-S)` has max residual `1.88e-5`,
  `2.67e-5`, `1.93e-5`, `5.06e-5`.
- **Amplification relative to controls:** local upper-95 ratios at `Nc=1e6`
  are `56.1/60.0/61.8/50.4` for single/multi/phase/linkage-off; at `Nc=1e8`
  they are `113.0/65.7/43.7/23.7`.  Using each scenario's global maximum
  upper-95% suppression (`3.69%`, `4.60%`, `3.32%`, `4.22%`), global ratios at
  `Nc=1e6` are `26.63/21.38/29.57/23.31` and at `Nc=1e8`
  `27.07/21.73/30.05/23.69`.
- **Benchmark-only thresholds:** `q_bound<=T<=0.01643` is compatible at all
  37 points; `q_bound_max_bias` max `1.9505e-4`; max required
  `u*delta_max=4.3678e-8` at `Nc=1e13`, equivalent to `u>=8.7357e-8` at
  `delta_max=1/2` (`0.0111x U`) or `delta>=0.00555` at calibrated `U`.
  **The universal bound alone does not rule out the level benchmark or exclude
  finite site density/phase coherence as a rescue; the negative result comes
  from the calibrated simulations and, conditionally, the anchor-profile
  requirement.**
- **Conditional auxiliary anchor-profile thresholds:** at `Nc=1e6`,
  `u*delta_max>=2.5038e-5`, `delta>=3.1814` at calibrated `U` (`17.9x`) or
  `u>=5.0075e-5` at `delta_max=1/2` (`6.36x U`); grid maxima at
  `Nc=5.623e5` are `2.5623e-5`, `delta>=3.2557` (`18.3x`) and
  `u>=5.1245e-5` (`6.51x U`).  At `Nc=1e6`, calibrated `Q_co` floor
  `2.894e-4` (`1.481e-4` at maximal bias) versus anchor target `2.922e-5`;
  maximal-bias bound leaves at most `91.4%` suppression of unlinked versus
  `98.3%` required; at `Nc=1e13` ceiling reaches `99.961%` and bound exceeds
  anchor target at 34/37 points (`Nc>=5.62e4`).  Conditional, necessary not
  sufficient, not benchmark-only.
- **Site-density and phase thresholds:** the bound is independent of finite
  neighbour space, coverage masks and phase coherence; fair-phase `G_k(H)`
  declines with `k` (e.g. `G_20(1)=0.176`) and actual coverage of distant
  flanks further lowers both-flank exposure.  Compatibility with calibrated
  human `U=7.87e-6`, `delta=0.178`: far below conditional anchor thresholds,
  while benchmark-only bound imposes no demanding event-rate change.
  Artificially increasing tract-event rates changes the calibrated budget and
  is not claimed as a plateau mechanism.

## 7. Limitations, ordinary saturation and provenance

The conclusion is restricted to the coverage-dependent minimal maximal-score
tract model, its focal-only, single-neighbour, phase-independent and compressed
linkage-off controls, fixed calibrated event budget and probability-bounded
directional distortion.  It does not claim universality over all sequence-
dependent copying rules or demographic/linked-selection mechanisms.  The
compressed linkage-off chain does not preserve actual-M copy/recombination
ratios (withdrawn conservative claim); its signed phase correlation at high
census is deterministic compressed association, and sampling LD is separately
quantified via RMS covariance/correlation, deterministic no-sampling baselines
and neutral linkage-off.  The phase-independent projection removes sampling
associations by construction and is not a linkage-off limit.  Exact small-M
chains validate simulator conventions including coverage-dependent copying.

Raw neutral/neutral-linkage-off/focal-only controls show total relative
differences up to `2.02%` and component H/Q up to `2.76%/3.20%` (one H
`|z|=7.05` at tiny SE), handled by component-wise control variates with joint
replicate bootstrap uncertainty and reported explicitly.  Convergence
(`max |z|=2.17`), duration (`max |z|=0.897`), recombination/distance sensitivity
(wide SE, no monotone trend), exact small-chain checks, independent generator
BDF integration and coverage-mixture bounds are reported.  High-population
fixed points (`0.501094–0.501097` biased, `0.75` neutral) show ordinary
mutation saturation of GC-conserving identity; they are not a low-diversity
plateau.  Lean now includes the coverage-compatible pair-drift bound
`abs_pairFocalDrift_le` and finite-state stationary expectation averaging
`stationary_expectation_q_lower_bound`; local build passed 2,124 jobs, and the
fresh non-cached build attempt is documented honestly in
`lean_build_evidence.json` (Mathlib compilation timeout, not a theorem
failure).  Full clean-checkout reproduction compiles and reruns all
simulations, analysis, checks and figures from a fresh git archive; see
`clean_checkout_evidence.json`.

Checks (`checks.py`, all assertions pass): neutral/neutral-linkage-off/unlinked
exact recovery; independent quadrature Stage 2 validation for 74 controls (max
rel `2.49e-7`); exact small-population chains including coverage-dependent
copying, linkage-off and neutral linkage-off; exact copying-drift and
microscopic pairwise kernel bounds; coverage-mixture drift identity and
conservation against independent ordered-pair implementation; correct
coverage-mixture phase decomposition and zero neutral copying decomposition;
phase-product manifold residual checks; joint-bootstrap prediction bounds;
bounded phase/neighbour correlations with zero projection residuals; sampling
LD separation assertions (RMS vs deterministic baselines and uncompressed
deterministic values); threshold and suppression-budget range assertions;
convergence/duration/recombination checks; primary seed uniqueness for 33,152
streams and raw replicate count; exact-generator deterministic limits with
positive probabilities and independent BDF integration; unit-elasticity
finite-difference and raw-MC elasticity consistency.  Figures:
`fig_stage4_predictions.pdf` (π_ch, π_co, π_total, β_total; seven labelled
scenarios), `fig_stage4_mismatch_budget.pdf` (mismatch availability, bounded
phase association, realised suppression, conditional anchor/level/universal
bound comparison), and `fig_stage4_density_recombination.pdf` (site-density
fair-phase factor, distance/recombination sensitivity, and explicit
coverage-class weights), all with legends and readable panels.
