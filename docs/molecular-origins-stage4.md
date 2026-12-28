# Molecular origins of Lewontin's plateau — Stage 4 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 4, on
`research/plateau-dialectic-2026-12` from the audited Stage 3 baseline
`2497408`. Code and outputs are under `analysis/molecular_origins_stage4/`.

This is the third audit revision. Relative to the previous revision it: (i)
corrects the microscopic copying law to include the unbiased half-probability
replacement flux for partial coverage and removes all frequency clipping;
(ii) uses physical recombination only, with explicit coverage masks encoding
tract uncoupling, avoiding double counting; (iii) fixes the exact-chain
validation command so coverage weights are actually passed; (iv) states the
pointwise generator application and stationary expectation averaging correctly
in Lean; and (v) separates empirical calibration inputs from exploratory
collective-rule choices and separates all-site mismatch from event-weighted
covered mismatch.

## 1. Question and qualified conclusion

Can collective, phase-dependent transmission across multiple neighbouring W/S
polymorphisms rescue the molecular plateau hypothesis without direct
within-class preference or an imposed population-size-dependent reduction in
effective size?  This is a model-relative question about one minimal
coverage-dependent tract mechanism, not a claim that all biological mechanisms
are captured or excluded.  Real populations also experience demography,
structure, linked selection and mutation/repair context.

**Supported uncertainty-bounded negative conclusion: within the minimal exact
coverage-dependent collective tract model, with the calibrated tract-event
budget held fixed, multi-site phase-dependent copying does not rescue the
low-diversity, shallow-slope benchmark.**  Across `Nc=1e4–1e13` (`Ne=0.1Nc`,
`M=0.2Nc`), calibrated multi-site linked total differs from matched exact
unlinked biased by `-0.175% to +0.577%` point estimates (joint-bootstrap upper
95% at most `3.93%`); single-neighbour ranges `-0.093% to +0.680%` (upper 95%
`3.75%`), phase projection `-0.267% to -0.00008%` (upper 95% `3.20%`), and
compressed linkage-off `-0.137% to +0.573%` (upper 95% `3.99%`).  Level
(`pi_total<=0.01643`) and elasticity (`beta_total in [0,0.1]`) qualifying
ranges are disjoint for all four scenarios: 14 points at
`Nc=1e4–1.778e7` satisfy the level and 13 points at `Nc=1e10–1e13` satisfy the
elasticity band, with **zero simultaneous points** (upper-95% level counts 14;
elasticity intervals overlap `[0,0.1]` at 13 points, but strict containment
holds at 13/12/12/12 points for single/multi/phase/linkage-off—three scenarios
have only 12 contained intervals because the `Nc=1e13` lower bound dips below
zero; overlap is not containment).

**Collective bound and expectation scope.**  For any bounded class-copying
pair kernel over an arbitrary finite haplotype/neighbour space, including any
convex mixture of coverage masks, the stationary expectation of the
GC-conserving component obeys
\[
\mathbb{E}[Q_{\rm co}]\ge
\frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}}.
\]
The pointwise diffusion generator application is
`LQ(Q,C)=2mu/3-(1/M+8mu/3)Q+C`, NOT a pointwise zero balance: at a monomorphic
state `Q=C=0` but `LQ=2mu/3>0`.  Stationarity gives
`sum_omega pi_omega LQ_omega=0`; averaging with `sum pi=1` yields
`E[Q](1/M+8mu/3)=2mu/3+E[C]`, and the pointwise copying drift bound
`-4u delta_max Q<=C` then yields the expectation bound.  Lean formalizes
coverage-compatible `abs_pairFocalDrift_le`, microscopic C_Q bounds, and this
LQ/stationary-expectation theorem (`stationary_expectation_q_lower_bound`); the
pointwise diffusion generator identity itself remains a stated hypothesis and
the module does not formalize the full multi-locus diffusion or simulations.
The bound is independent of neighbour space, coverage masks, phase coherence
and recombination; it is necessary only and does not cover direct within-class
transmission discrimination.

**Benchmark-only scope.**  The diagnostic level benchmark alone implies only
`Q_co<=T<=0.01643`, hence `q_bound<=0.01643`.  Across the grid the
maximal-bias bound reaches at most `1.9505e-4`, far below `0.01643`; the
largest benchmark-implied necessary `u*delta_max` is `4.3678e-8` at `Nc=1e13`
(`u>=8.7357e-8`, `0.0111x` calibrated `U=7.87e-6`, at `delta_max=1/2`; at
calibrated `U` it requires only `delta_max>=0.00555`).  Thus this bound by
itself does **not** rule out the level benchmark and does not exclude finite
site density or phase coherence as a rescue.

**Conditional auxiliary anchor profile.**  If one additionally imposes an
auxiliary control-anchored target starting at exact unlinked diversity at
`Nc=1e4`, never exceeding matched unlinked and growing at log-log slope at most
`0.1` up to the `0.01643` cap, the conditional target at `Nc=1e6` is
`2.9216e-5` and requires `u*delta_max>=2.5038e-5` from `Q_co` alone.  At
`delta_max=1/2`, `u>=5.0075e-5`, `6.36x U` (grid maximum `5.1245e-5`, `6.51x U`,
at `Nc=5.62e5`); at calibrated `U`, `delta_max>=3.18` at `Nc=1e6` and `3.256`
at the grid maximum (`17.9–18.3x delta`), exceeding the probability cap `1/2`.
The maximal-bias bound exceeds anchor target at 34/37 points
(`Nc>=5.62e4`).  These are conditional on the auxiliary anchor restrictions,
not consequences of the two benchmarks alone, necessary not sufficient, and do
not bound mechanisms outside the bounded class-copying generator.

At high census the exact-generator biased deterministic limits are
`0.501094234` (unlinked), `0.501095429` (single), `0.501096624` (multi-site)
and `0.501096631` (phase projection), versus neutral `0.75`: ordinary mutation
saturation of within-class identity, not formation of a low plateau.

## 2. Coverage-dependent joint tract model

The focal site has four nucleotides `b in {A,T,G,C}` with S-class indicator
`F=I(b in {G,C})`.  The minimal multi-site tract has two flanking W/S
polymorphisms at positions `-d,+d` (default `d=1 bp`) with bits `y1,y2 in
{W,S}`; `kmax=2` uses `4*2^2=16` haplotypes, single-neighbour 8, focal-only 4.

**Coverage-class mixture.**  The corrected event-weighted Stage 3 tract
mixture has `f=(0.99475,0.00525)`, `m=(16.9,724.7) bp`,
`w_i=f_i m_i/sum f_j m_j`, `q_i=-log(1-1/m_i)` and
`K(d)=sum_i w_i exp(-q_i d)`.  Conditional on a tract event covering the focal
site:
\[
w_0=1-2K(d)+K(2d),\quad
w_L=w_R=K(d)-K(2d),\quad
w_B=K(2d)\quad(kmax=2),
\]
and `(w_0,w_1)=(1-K(d),K(d))` for `kmax=1`; `kmax=0` is focal-only.  At
`d=1 bp`, `K(d)=0.951494`, `K(2d)=0.905843` (`w0=0.002855`, `wL=wR=0.045651`,
`wB=0.905843`); at `20 bp`, `K(2d)=0.245724` (`w0=0.405134`,
`wL=wR=0.174571`, `wB=0.245724`); at `2000 bp`, `K(2d)=0.0007368`
(`w0=0.977415`, `wL=wR=0.010924`, `wB=0.0007368`).

**Exact microscopic copying law.**  For covered-neighbour mask `C`
(`none`, `left`, `right`, `both`), score only covered sites:
`S_C(h)=F_b+sum_{j in C} y_j`.  For an ordered donor/recipient pair `(a,r)`,
recipient covered alleles are replaced by donor covered alleles with
probability `q_C(a,r)=1/2+delta*sgn(S_C(a)-S_C(r))`; with probability
`1-q_C(a,r)` the recipient is unchanged.  The expected haplotype distribution
after one coverage-mixture copy event is
\[
M_C(h)=\sum_{a,r}p_a p_r\left[q_C(a,r)\mathbf 1_{c_C(a,r)=h}
 +(1-q_C(a,r))\mathbf 1_{r=h}\right],
\]
and the one-generation map is
\[
g=(1-u)p+u\sum_C w_C M_C(p).
\]
Both the **unbiased 1/2 replacement flux** and directional term are retained;
the unbiased term does not cancel for partial coverage.  In grouped form
`M_C(h)=X_C(h_C)[0.5 X_{\bar C}(h_{\bar C})+delta Q_C(h)] +
p_h[0.5+delta phi_C(S_C(h))]`, nonnegative for `0<=delta<=1/2` with sum one;
no frequency clipping is used.  At full coverage `M= p(1+2 delta phi)`, giving
the previous full-tract rule; for partial coverage unbiased copying creates
mosaic haplotypes (for example `A00/G11` with `A11` absent initially acquires
nonnegative positive event frequency `2.30e-4`, not negative drift).  The
first-order generator copy term is `u(sum_C w_C M_C(p)-p)`.  The calibrated
tract-event budget `u=7.87e-6`, `delta=0.178` is fixed across coverage masks,
distances, site densities and controls.  No within-class identity preference
is introduced.

**Mutation and recombination.**  Focal symmetric Jukes–Cantor mutation at
`mu/3`; each neighbour flips W/S symmetrically at `a=2mu/3`.  Recombination uses
the **physical crossover probability only**,
`r_phys(d)=min(1/2,1-(1-r_bp)^d)` with `r_bp=1e-8` (default `d=1`,
`r_phys=1.000000005e-8`), because explicit coverage masks already encode tract
uncoupling; using the Stage 3 tract-mixture `r_eff` here would double count the
same uncoupling.  For two neighbours the exploratory interval-break mixture is
`(1-r)^2` no break, `r(1-r)` one interval break and `r^2` both breaks; one
neighbour uses `(1-r)` plus `r` product.  At `d=1,20,2000 bp` both coverage
weights and `r_phys` change together; the universal bound does not depend on
either.

**Mismatch exposure: two distinct statistics.**  All-site neighbour mismatch
density `E_all[m]=H_focal+H_neighbor1+H_neighbor2` scores neighbours whether
or not they are covered and is useful only as a population-diversity summary.
The copying exposure is the event-weighted **covered mismatch density**
\[
E_{\rm cov}[m]=H_{\rm focal}+c_1 H_{\rm neighbor1}+c_2 H_{\rm neighbor2},
\qquad c_j=\sum_{C\ni j}w_C,
\]
with `c_j=K(d)` for either flank and `H_j=2q_j(1-q_j)`.  Both are computed and
reported in `stage4_predictions.tsv`, `stage4_mismatch_phase.tsv` and
`stage4_recombination_sensitivity.tsv` (`mismatch_density_all_sites` and
`mismatch_density_covered`, `mean_mismatch_all_sites` and
`mean_mismatch_covered`).  At `Nc=1e9`, multi-site all-site mismatch is
`0.006811` and covered mismatch `0.006587` at `d=1`; at `d=2000 bp`, all-site
is `0.314235` while covered mismatch is `0.005832`, demonstrating why the
distinction is essential.  Under independent fair phase the marginal focal
bias factor for `k` covered neighbours is `G_k(H)`, with `G_2(H)=1-H+H^2/2`
and `G_20(1)=0.1762`; actual coverage of distant flanks further lowers joint
exposure (`stage4_site_density_bounds.tsv`, `stage4_coverage_weights.tsv`).

**Evidence status of inputs versus exploratory choices.**
- *Evidence-supported inputs:* mutation `MU=4.608702686559481e-9` from the
  Stage 1 neutral calibration; human conversion tract frequency/length mixture
  `f,m`; event budget/bias proxies `U=7.87e-6`, `delta=0.178` from human
  conversion calibration in Stages 1–3.
- *Exploratory model choices:* the whole-tract collective sign rule
  `q=1/2+delta*sgn(S_C(a)-S_C(r))` with no within-class preference and a
  shared `delta` per event independent of mismatch count; conditional
  dual-flank coverage probability `K(2d)` derived from the mixture rather than
  directly observed; the phase-independent projection control; interval-break
  recombination; physical crossover scale `r_bp=1e-8` (explicitly
  exploratory in Stage 3, with no new supporting evidence); and the compressed
  maximal-recombination linkage-off control.
  All quantitative collective-transmission predictions are exploratory model
  consequences, not empirical confirmation of the collective rule; data
  support calibration of site-level proxy parameters only.

**Limits and controls.**  `kmax=0` is exact Stage 2 direct focal-only
(`S0=2U delta=2.80172e-6`), removing neighbours and mismatch exposure (not a
retained-neighbour linkage-off limit).  `kmax=1` uses coverage `(1-K(d),K(d))`.
`delta=0` or `u=0` gives neutral focal dynamics (with unbiased partial-copy
mixing of haplotypes).  Phase-independent projection projects the realised
16-state distribution to `x_b product_j Bern(q_j)` after sampling, removing
focal–neighbour and neighbour–neighbour associations including finite-M
sampling associations by construction; it is an exploratory computational
control, not linkage-off.  Compressed linkage-off retains both neighbours in
mutation and coverage copying with maximal `r_sim=0.5` in the compressed
`M_sim` chain (`M_sim<=M_actual`) and no post-sampling projection; compression
changes the copying/recombination ratio, so its phase correlations are **not**
claimed as conservative actual-M sampling LD.

## 3. Phase decomposition and collective suppression bound

For each covered mask `C` separately (not an already-averaged mixture), define
the mask-specific event map `M_C(f)` and focal base drift
\[
B_b^C=u\left[(M_C(f))_{\mathrm{base}\ b}-x_b\right]
 =u\delta\sum_{a,r}p_a p_r\,\mathrm{sgn}(D_C)
 \bigl(\mathbf{1}_{\mathrm{base}(a)=b}-\mathbf{1}_{\mathrm{base}(r)=b}\bigr),
\]
where `D_C=S_C(a)-S_C(r)=d_F+d_{N,C}` with `d_F=F_a-F_r in {-1,0,1}` and
covered-neighbour contrast `d_{N,C}=sum_{j in C}(y_{a,j}-y_{r,j})`.  The
coverage-weighted focal drift is `B_b=sum_C w_C B_b^C`; it splits exactly as
`B_b=B_b^{ind}+B_b^{assoc}` using the focal–neighbour independent baseline
`p0_{b,y}=x_b q_y` and the same mask event maps.  For the fully covered mask,
`B_b^{C}=2u delta sum_y p_{b,y} phi_{F_b+S_y}` and under `p0` it becomes
`2u delta x_b sum_k Q_k phi0_{F_b+k}`, where `Q_k=sum_{|y|=k}q_y` is the
neighbour-count distribution and `phi0` is evaluated from the baseline score
distribution (since `phi` itself depends on phase).  `B_assoc` has no universal
sign; positive association need not reinforce focal bias.  Exact identity and
coverage-event drift are verified against an independent ordered-pair
implementation on 200 random distributions, all 1,554 exact stationary states,
and deterministic fixed points; neutral `delta=0` decomposition entries are
identically zero (`stage4_phase_decomposition_validation.tsv`,
`stage4_phase_decomposition_deterministic.tsv`).

**Collective contributions to the diversity generator.**  At the diversity
level, per-mask copying contributes
\[
C_Q^C=2\sum_b B_b^C\,\mathrm{partner}_b,\qquad
B_p^C=\sum_{b\in S}B_b^C,\qquad
\Delta H_{\mathrm{copy}}^C=2(1-2p)B_p^C,
\]
so `C_Q=sum_C w_C C_Q^C` and `B_p=sum_C w_C B_p^C`; these are exactly the
copying contributions to `LQ_co` and `LH` (with mutation/sampling terms
separate).  The **collective cross-site increments** relative to the
focal-only mask `0` are
\[
B_b^{\mathrm{coll}}=B_b-B_b^0=\sum_{C\ne 0}w_C(B_b^C-B_b^0),\qquad
C_Q^{\mathrm{coll}}=C_Q-C_Q^0,\qquad
B_p^{\mathrm{coll}}=B_p-B_p^0.
\]
For pairs with `d_F!=0`, the sign kernel determines three regimes pair by pair:
if `sign(D_C)=sign(d_F)`, covered neighbours **reinforce** focal directional
drift; if `D_C=0` with `d_F!=0` the pair contribution is exactly cancelled
(e.g. one neighbour mismatch opposite to focal); if `sign(D_C)=-sign(d_F)`,
one or more covered neighbours **oppose/reverse** focal direction (with two
neighbours able to overwhelm the focal unit mismatch).  Because
`|sgn(D_C)|<=1`, pair contributions **saturate** once the sign is fixed:
extra aligned/opposed mismatches cannot increase per-pair bias beyond one, and
under fair independent phase with a focal mismatch the expected attenuation is
`G_k(H)` (decreasing with `k`; ties/oppositions cancel parts of the bias, e.g.
`G_2(1)=1/2`, `G_20(1)=0.1762`).  Phase association changes the probability of
ties and oppositions.  For the explicit distribution `70% A11, 30% G00`, the G
drift by mask (focal-only, one left, one right, both) is
`+5.883612e-7, 0, 0, -5.883612e-7`, so coverage changes reinforcement to exact
cancellation to reversal; the weighted G drift is `-5.313e-7`, while the
focal-only baseline is `+5.884e-7`.  Because only A and G are present, the
partner frequency of each is zero (no T or C), so `C_Q^C=0` throughout in this
cross-class example; it isolates directional class drift and its cancellation,
not diversity change.

**GC-conserving central case `d_F=0`.**  When donor and recipient focal bases
belong to the same W/S class (A versus T, or G versus C), every pair has
`d_F=0`, so `B_p^C=0` for every mask: there is **no copying contribution to
focal class drift**.  Nevertheless `B_b^C` need not vanish: the pair sign is
`sign(d_{N,C})`, so covered neighbour mismatches still induce directional
copying *within* the class, linked to haplotype phase.  Summing over the two
identities `b,b'` of a class gives `B_{b'}^C=-B_b^C` and
`C_Q^C=2B_b^C(x_{b'}-x_b)`.  The sign of this within-class diversity change is
set by phase despite zero focal class drift: if the identity associated with
the higher covered-neighbour score is currently **common** (`x_b>x_{b'}` and
`B_b^C>0`), copying moves the class toward that identity and decreases Q_co
(`C_Q^C<0`, diversity loss); if the phase-favoured identity is currently
**rare** (`x_b<x_{b'}`), copying moves frequencies toward equality and
increases Q_co (`C_Q^C>0`, diversity gain).  It vanishes at `x_b=x_{b'}`, when
covered scores tie (`d_{N,C}=0`), or when phase association is absent/equalized.
Concretely, for `70% A11 / 30% T00` (both W): `B_p^C=0` for all four masks;
the focal-only mask ties with `B_A^C=B_T^C=C_Q^C=0`; each nonempty mask favours
A11 through its covered neighbour ones, giving
`B_A^C=+5.883612e-7`, `B_T^C=-5.883612e-7`,
`C_Q^C=2(5.883612e-7)(0.3-0.7)=-4.7068896e-7`, and coverage-weighted
`C_Q=-4.693449e-7` (loss).  Exchanging frequencies to `30% A11 / 70% T00`
leaves the phase-driven `B_A^C>0` unchanged but flips the imbalance sign to
`C_Q=+4.693449e-7` (gain).  The per-mask identities, both examples, the
swapped-frequency sign reversal, and collective increments are validated
programmatically in `stage4_collective_decomposition.tsv` and `checks.py`.
The focal base drift for any coverage mask mixture is bounded by
`|B_b|<=2u delta_max x_b` (pair-indicator flux with bounded directed kernel),
hence `|C_Q|<=4u delta_max Q_co`.  The diffusion generator identity is
`LQ=2mu/3-(1/M+8mu/3)Q+C_Q`; averaging over a finite stationary distribution
(`sum pi=1`, `sum pi LQ=0`) gives the expected balance and
\[
\mathbb{E}[Q_{\rm co}]\ge
\frac{2\mu/3}{1/M+8\mu/3+4u\delta_{\max}}.
\]
Lean (`Stage4CollectiveBound.lean`) formalizes
`abs_pairFocalDrift_le`, `microscopic_copying_cq_bound`,
`stationary_expectation_q_lower_bound` (with explicit `LQ`, pointwise
generator identity and stationary expectation vanishing),
`collective_bound_uniform_in_neighbor_space`,
`microscopic_necessary_u_delta_threshold`, and
`necessary_event_rate_at_max_bias`.  The pointwise diffusion generator identity
is assumed; full multi-locus diffusion and simulations are not formalized; the
result is necessary only and benchmark-only bound is non-binding.  The
target-specific threshold
`u*delta_max>=((2mu/3)/T-1/M-8mu/3)/4` is applied conditionally as in §1/§6.

## 4. Numerical solution and independent validation

The 16/8/4-state diffusion is simulated by rescaled discrete Wright–Fisher
with exact coverage-event copying.  Rates preserve `M*mu`, `M*u`, `M*r_phys`
for tract-mixture scenarios (`M_sim=1000–1.87e8`, cap `2*u_sim*delta<=0.03`;
`mu_sim<=4.93e-5`; `u_sim<=0.0843`; `r_sim<=0.0042` default and explicit
`r_sim=0.5` compressed linkage-off; `Tgen=max(3e5,5000/(M_actual*mu),30/mu_sim)`;
20% burn-in; GSL binomial; distinct `splitmix64` streams; exact conditional
multinomial monomorphic shortcut; fully time-weighted waiting intervals).
Primary runs use `R=128` on the 37-point grid for seven scenarios: neutral,
neutral linkage-off, focal-only unlinked, single-neighbour, multi-site,
phase-independent projection, and compressed linkage-off.  Monomorphic
intervals are included in both numerator and denominator; neutral `mean_pS`
is within `0.022` of `0.5` and `mean_qn` within `0.018`.  Phase correlation is
the bounded `corr(F,K=y1+y2)` with `Var(K)` including neighbour covariance;
signed mean and unsigned mean-square/RMS covariance/correlation are recorded.

Matched neutral and focal-only exact Stage 2 baselines anchor a component
control-variate spline calibration with joint replicate bootstrap (256 draws
resampling H and Q together and recomputing total/elasticities per resampled
curve).  Spline weighted residual sums are `32.2/23.4` single,
`30.6/36.0` multi, `22.4/22.6` phase, `36.0/29.5` linkage-off for H/Q.

**Raw validation.**  Neutral simulation versus exact Stage 2 has max absolute
relative error `2.30%` total, `2.98%` H, `2.92%` Q (max `|z|` 2.88); neutral
linkage-off `1.42%/2.09%/3.99%` (max `|z|` 2.40); focal-only unlinked-biased
`2.00%/2.76%/2.85%` (max total/Q `|z|` 1.56; H max `|z|=7.05` at tiny MC SE,
while max H relative error is 2.76%).  Raw component/total biases are reported
and controlled by component-wise control variates with joint bootstrap
uncertainty.

**Exact chains and coverage checks.**  Exact small-population Markov chains
use the correct full CLI (including `print_raw` and coverage weights) and
validate simulator conventions for multi-site M=2 (`136` states) and M=3
(`816`), single-neighbour M=4 (`330`), compressed linkage-off M=2 (`r=.5`) and
neutral linkage-off M=2 (`r=.5`) at `mu=.05,u=.10,delta=.178`: all
total/H/Q/all-site mismatch/covered mismatch/pS/phase-correlation
observed maximum `|z|=1.99` (assertion bound `<=2.0`), with minimum positive full Markov-chain transition probability
`6.35e-15` (multi-site `M=3`, minimum entry of the aggregate transition matrix
`P[i,j]`); the minimum single-offspring haplotype probability in the event map
is separately `1.85e-5`, and all are positive (no clipping).
Coverage-event map matches an independent ordered-pair implementation on
random states; conservation, full-mask limit `M=p(1+2delta phi)`, nonnegative
`A00/G11` mosaic `A11` frequency (`2.30e-4`), coverage-mixture bound, and
logit-quadrature Stage 2 validation (74 controls, max relative error `2.49e-7`)
all pass.  Half-rate convergence over 35 comparisons has max `|z_total|=2.08`
(34/35 within 2 SE), max `|z_suppression|=2.01`, max absolute suppression
change `0.051`.  Duration checks at `Nc=1e9` (five linked scenarios) have max
`|z|=1.087` and max relative change `1.80%`.  Distance/recombination
sensitivity at `Nc=1e9` (`r_phys=1e-8,2e-7,2e-5` at `d=1,20,2000 bp`;
coverage weights vary simultaneously) gives multi-site suppression
`+2.73%, +2.77%, -1.41%` and phase projection `-0.53%, -1.04%, +1.42%`
(`SE` `1.40–1.51%`); all-site mismatch at `d=2000` is `0.314235` versus
covered mismatch `0.005832`.

**Elasticity validation.**  Stored calibrated total elasticity agrees with
five-point finite differences of the stored calibrated curves (interior max
absolute difference `0.01008`, max relative `1.71%`; unit-elasticity error
`1.4e-14`; endpoint errors `<=4.31e-5`).  Raw-MC finite-difference elasticity
is noisier and is reported separately, not claimed as consistency: across the
four linked scenarios the maximum raw `|z|` is `3.03` at the single-neighbour
`Nc=1e13` endpoint (stored `9.20e-5`, raw FD `2.83e-4 +/- 6.31e-5`,
`z=-3.03`); single-neighbour interior max is `2.90`, and other linked maxima
are multi `2.46`, phase `1.74`, linkage-off `2.19`.  `checks.py` explicitly
asserts the observed raw comparison (including the 3.03 endpoint discrepancy)
and records it in `stage4_validation.json`; the calibrated-curve FD assertion
is separate.

**Exact deterministic limits.**  Solving exact first-order generator `L(f)=0`
with coverage d=1 and physical `r_phys=1.000000005e-8` (residuals
`<=2.20e-21`, exact maximum `2.1996e-21`; positive minimum probabilities) gives neutral `0.750000`,
unlinked `0.501094234`, single `0.501095429`, multi-site `0.501096624`, phase
projection `0.501096631`.  Phase-projection is solved on the product marginal
manifold: product-independence residual `5.55e-17`, neighbour drift
`8.32e-23`, full-L off-manifold residual `5.03e-12` (not claimed as full
`L=0`).  Independent BDF integration of a separately coded generator matches
multi-site within `1e-10` (`residual 1.16e-22`).  Uncompressed deterministic
phase correlations at biological rates from the 60-digit map solution are
`1.0135936e-3` single, `1.4312582e-3` multi and `4.219331e-9` linkage-off
(`r=.5`; `success=True`, residual `1.35e-22`; independent full-state mpmath
solution agrees relatively to `1.0e-12`).  The per-mask collective decomposition
examples and identities are tabulated in `stage4_collective_decomposition.tsv`:
for `70% A11/30% G00`, G-mask drifts are `+5.883612e-7,0,0,-5.883612e-7`
(weighted total `-5.313e-7` versus focal-only `+5.884e-7`, with `C_Q=0`
throughout because the partner bases are absent); for `70% A11/30% T00`
(`d_F=0`, zero class drift all masks), `B_A^C=+5.883612e-7`,
`C_Q^C=-4.7068896e-7` on nonempty masks, weighted `C_Q=-4.693449e-7`, and the
frequency-swapped `30% A11/70% T00` gives `C_Q=+4.693449e-7`.

**Sampling-LD separation.**  `stage4_sampling_ld.tsv` separates signed mean
from unsigned RMS covariance/correlation and compares with deterministic
no-sampling fixed points at identical scaled rates/coverage weights.  All 111
non-analytic grid baselines are recomputed with the 60-digit symmetric map
solver; `stage4_sampling_ld.tsv` retains `det_success`, `det_residual` and
`det_method` for every row.  Every baseline converged (`det_success=True`;
maximum residual `1.45e-18`), and the compressed linkage-off baseline at
`Nc=1e4` is `det_phase_corr=8.438614e-9`, validated against an independent
full-state mpmath solve (`independent_uncompressed_hp`, relative difference
`1.0e-13`, assertion `<1e-12`, independent residual `<1e-18`).  This replaces the previous
low-accuracy float-solver baseline (`8.70413e-9`, 3.15% off; solver
`success=False`), which was discarded rather than propagated.  At
`Nc=1e13`, compressed linkage-off has mean phase covariance `3.3768e-8`,
compressed deterministic covariance `3.3774e-8` (deterministic correlation
`4.2485e-5`, stochastic mean `4.2477e-5`), RMS covariance `7.536e-8`,
sampling RMS covariance `6.737e-8`, RMS correlation `9.48e-5`; uncompressed
deterministic correlation is only `4.219e-9`.  Thus compressed linkage-off
phase correlation is dominated by deterministic compressed copy/recombination
strength, not sampling, and is not used as a conservative actual-M sampling-LD
estimate.  Pure sampling is quantified by neutral linkage-off (deterministic
baseline zero): at `Nc=1e13` mean covariance `-8.53e-10` while RMS covariance
is `1.493e-5` (RMS correlation `8.44e-5`); grid maxima are RMS covariance
`1.152e-3` and RMS correlation `0.0190`.  Signed means cancel fluctuations;
all sampling statistics are reported separately from deterministic association.

## 5. Predictions, mismatch exposure, phase and sampling

Selected calibrated totals (`stage4_predictions.tsv`; neutral/unlinked exact
and calibrated MC linked/linkage-off):

| Nc | neutral | unlinked-biased | single-neighbour | multi-site | phase-independent | linkage-off |
|---:|---:|---:|---:|---:|---:|---:|
| 1e6 | 0.001839 | 0.001725 | 0.001722 | 0.001723 | 0.001727 | 0.001724 |
| 1e8 | 0.147976 | 0.056793 | 0.056843 | 0.056882 | 0.056908 | 0.056858 |
| 1e9 | 0.533110 | 0.277268 | 0.277430 | 0.277543 | 0.277563 | 0.277444 |
| 1e10 | 0.720680 | 0.463554 | 0.463700 | 0.463800 | 0.463765 | 0.463689 |
| 1e13 | 0.749969 | 0.501054 | 0.501055 | 0.501056 | 0.501054 | 0.501054 |

At `Nc=1e9`, unlinked `pi_ch/pi_co/pi_total =
0.002188/0.275080/0.277268`; single `0.002190/0.275240/0.277430`; multi
`0.002192/0.275351/0.277543`; phase `0.002192/0.275371/0.277563`;
linkage-off `0.002192/0.275252/0.277444`; neutral
`0.355407/0.177703/0.533110`.  All linked models are far below neutral due the
focal class bias inherited from the single-site mechanism, but differ from
matched unlinked by at most `0.11%`; at `Nc=1e9` multi-site is `47.94%` below
neutral and `+0.099%` relative to unlinked (point suppression `-0.099%`).

**Mismatch and phase.**  At `Nc=1e9` covered mismatch density is `0.002188`
(unlinked), `0.004383` (single), `0.006587` (multi), `0.006575` (phase),
`0.006579` (linkage-off) and `1.031741` (neutral); all-site mismatch densities
are `0.002188`, `0.004495`, `0.006811`, `0.006799`, `0.006802`, `1.066220`.
Adding the second neighbour roughly doubles the neighbour contribution to
covered mismatch exposure; total covered mismatch increases `1.464–1.514x`
across the grid (not 2x because the focal term is shared).  Multi minus
phase-independence covered mismatch is at most about `1.86e-4` on the grid.
At `Nc=1e9`, signed phase correlations are `0.000637` single, `0.001018`
multi, `3.69e-5` linkage-off, `-0.000302` neutral, `-2.19e-7` neutral
linkage-off and `2.5e-14` phase projection; unsigned RMS correlations are
much larger (`0.0236`, `0.0263`, `0.00817`, `0.1029`, `0.00844`, `<3e-13`).
Comparing multi-site with the phase-independent projection gives calibrated
total difference and suppression difference small/noisy; compressed
linkage-off minus multi-site total is likewise small.  Sampling-LD is separated
in §4; signed correlation alone is not evidence of sampling magnitude.

## 6. Suppression budget, uncertainty and target-specific thresholds

The benchmark budget (`stage4_suppression_budget.tsv`) compares each linked
scenario with exact unlinked-biased:
- **Qualified ranges:** all four scenarios have `pi_total<=0.01643` at 14
  points `Nc=1e4–1.778e7` and `beta_total in [0,0.1]` at 13 points
  `Nc=1e10–1e13`, with **zero simultaneous points**.  Upper-95% level counts
  are 14 and elasticity-interval overlap counts 13 (strictly contained
  intervals 13/12/12/12 single/multi/phase/linkage-off; the `Nc=1e13`
  intervals of three scenarios overlap `[0,0.1]` but are not contained).
  Required level-only suppression relative to unlinked reaches `96.72%`; conditional anchor profile is `0` at
  `1e4`, `98.31%` at `1e6` (target `2.9216e-5`), `99.92%` at `1e8`, peaks
  `99.984%` at `Nc=5.62e9`, and is `99.971%` at `1e13`.  Realised suppression
  ranges single `-0.093% to +0.680%`, multi `-0.175% to +0.577%`, phase
  `-0.267% to -0.00008%`, linkage-off `-0.137% to +0.573%`, with upper-95%
  maxima `3.75%`, `3.93%`, `3.20%`, `3.99%`.  Maximum absolute anchor-minus-
  realised gaps are `1.0004` single, `1.0009` multi, `1.0012` phase, `1.0005`
  linkage-off.  Derivative relation `beta_L=beta_U-dS/dlogNc/(1-S)` max
  residual `1.94e-5`, `2.34e-5`, `2.45e-5`, `2.01e-5`.
- **Amplification relative to controls (numerator identified separately):**
  `stage4_amplification.tsv` reports two distinct numerators over the same
  upper-95% suppression denominators.  The **diagnostic level-benchmark**
  numerator is `S_level(Nc)=max(0,1-0.01643/U_ex(Nc))`; at `Nc=1e6` the
  unclipped expression would be `-8.52`, so the nonnegative requirement is `0` for all
  scenarios because exact unlinked already lies below the level target, while
  at `Nc=1e8` it is `71.07%`.  Against each scenario's local upper-95%
  suppression at `Nc=1e8`, the level-benchmark ratios are
  `23.94/54.69/31.16/24.63` (single/multi/phase/linkage-off); against each
  scenario's global maximum upper-95% suppression (`3.75%`, `3.93%`, `3.20%`,
  `3.99%`) they are `18.94/18.09/22.19/17.81`.  The **conditional auxiliary
  anchor-profile** numerator is `S_anchor(Nc)` (`98.31%` at `Nc=1e6`, `99.918%`
  at `Nc=1e8`); its local upper-95% ratios at `Nc=1e6` are
  `56.50/69.12/60.73/51.03` and at `Nc=1e8` `33.66/76.89/43.81/34.62`; its
  global ratios are `26.20/25.02/30.70/24.64` at `Nc=1e6` and
  `26.63/25.43/31.20/25.04` at `Nc=1e8`.  Thus the multi-site `Nc=1e8` local
  ratio is `54.69x` for the diagnostic level benchmark versus `76.89x` for the
  auxiliary anchor; the stronger anchor requirement is **not** implied by the
  level/elasticity benchmarks and is not a necessary condition for any
  diagnostic-benchmark rescue.  The negative result rests on calibrated
  simulations and, separately, conditionally on the stronger anchor.
- **Benchmark-only thresholds:** all 37 points compatible with
  `q_bound<=T<=0.01643`; `q_bound_max_bias` max `1.9505e-4`; max required
  `u*delta_max=4.3678e-8` at `Nc=1e13`, equivalent to `u>=8.7357e-8` at
  `delta_max=1/2` (`0.0111x U`) or `delta>=0.00555` at `U`.  **The universal
  bound alone does not rule out the level benchmark or exclude finite site
  density/phase coherence as rescue; the negative result comes from calibrated
  simulations and conditionally from the anchor profile.**
- **Conditional auxiliary anchor-profile thresholds:** at `Nc=1e6`,
  `u*delta_max>=2.5038e-5`, `delta>=3.1814` (`17.9x`) at `U` or
  `u>=5.0075e-5` (`6.36x U`) at `delta_max=1/2`; grid maxima at
  `Nc=5.623e5` are `2.5623e-5`, `delta>=3.2557` (`18.3x`), `u>=5.1245e-5`
  (`6.51x U`).  At `Nc=1e6` calibrated `Q_co` floor `2.894e-4` (`1.481e-4`
  at maximal bias) versus anchor target `2.922e-5`; maximal-bias bound leaves
  at most `91.4%` suppression of unlinked versus `98.3%` required; at `1e13`
  ceiling `99.961%`, with bound exceeding anchor target at 34/37 points.
  Conditional, necessary not sufficient, not benchmark-only; these anchor
  thresholds are a stronger auxiliary diagnostic, not a prerequisite implied
  by the level/elasticity benchmarks.
- **Site-density and phase thresholds:** bound independent of finite neighbour
  space, coverage masks and phase coherence; fair-phase `G_k(H)` declines with
  `k` (`G_20(1)=0.176`) and actual distant coverage lowers exposure.  Within
  the investigated model the calibrated simulations fail the diagnostic
  level/elasticity benchmarks; the benchmark-only bound itself is non-binding
  and does not exclude a rescue.  Only the conditional auxiliary anchor would
  require thresholds far beyond calibrated `U=7.87e-6`, `delta=0.178`; a
  different mechanism outside bounded class-copying remains open.
  Artificially increasing the tract-event rate changes the calibrated budget
  and is not claimed as a plateau mechanism.

## 7. Limitations, ordinary saturation and provenance

The conclusion is restricted to the exact coverage-dependent minimal
maximal-score tract model, focal-only/single-neighbour/phase-independent/
compressed linkage-off controls, fixed calibrated event budget and
probability-bounded directional distortion.  It does not claim universality
over all sequence-dependent copying rules or demographic/linked-selection
mechanisms.  Coverage masks encode tract uncoupling and physical recombination
uses `r_phys` only, avoiding double counting; the exploratory interval-break
mixture is not a full physical crossover model.  Compressed linkage-off does
not preserve actual-M copy/recombination ratios (conservative claim withdrawn);
sampling LD is separately quantified via RMS covariance/correlation,
deterministic no-sampling baselines and neutral linkage-off.  Phase-independent
projection removes sampling associations by construction and is not a
linkage-off limit.  Exact small-M chains, full CLI coverage validation and
nonnegative event-map checks validate simulator conventions without clipping.

Raw neutral/neutral-linkage-off/focal-only controls show total relative
differences up to `2.30%` and component H/Q up to `2.98%/3.99%` (one H
`|z|=7.05` at tiny SE), handled by component-wise control variates with joint
bootstrap uncertainty.  Convergence (`max |z|=2.08`), duration (`max |z|=1.087`),
distance/recombination sensitivity (no resolved monotone trend), exact chains,
independent generator BDF integration and coverage bounds are reported.
High-population fixed points (`0.501094–0.501097` biased, `0.75` neutral)
show ordinary mutation saturation of GC-conserving identity; they are not a
low-diversity plateau.  The Lean module includes coverage-compatible pairwise
drift bounds and the LQ-aware finite-state stationary-expectation theorem;
local build passed 2,124 jobs, and the fresh non-cached Mathlib compile timeout (240 s, target `1831/2132`)
is documented honestly in `lean_build_evidence.json`.  Full clean-checkout
reproduction compiles and reruns all simulations, analysis, checks and figures
from a fresh git archive; see `clean_checkout_evidence.json`.

Checks (`checks.py`, all assertions pass): neutral/neutral-linkage-off/unlinked
exact recovery; independent quadrature Stage 2 validation for 74 controls (max
rel `2.49e-7`); exact small-population chains with exact coverage-event law and
correct CLI (multi M2/M3, single M4, linkage-off M2, neutral linkage-off M2;
minimum full Markov-chain transition probability positive and separately
minimum single-offspring haplotype probability positive; deterministic
residuals `<=2.20e-21`; all-site and covered mismatch/absD/D2 validated);
coverage-event identity/conservation/nonnegativity/full-mask limit
and `A00/G11` positive mosaic check; per-mask collective decomposition
identities, G00 and d_F=0 A11/T00 examples (zero class drift, phase-set
negative/positive C_Q sign reversal) and C_Q generator validation; coverage-mixture
phase decomposition and zero neutral decomposition; phase-product manifold and
exact-generator residuals; high-precision uncompressed linkage-off equilibrium
with success/residual and independent full-state mpmath relative-accuracy
validation; joint-bootstrap prediction bounds; sampling-LD separation assertions including all-grid deterministic baseline
convergence (`det_success`, max residual `<1e-16`) and independent
full-state mpmath validation at compressed linkage-off `Nc=1e4`; separate
level-versus-anchor amplification assertions (`54.69x` versus `76.89x` at
`Nc=1e8` multi-site); threshold/budget range assertions; convergence/duration/
recombination checks; 33,152 primary seed streams and raw replicate count;
exact-generator limits and independent BDF integration; unit-elasticity
finite-difference checks of calibrated predictions; explicit raw-MC elasticity
comparison asserting the observed single-neighbour `Nc=1e13` endpoint
`|z|=3.03` (no raw-consistency claim); budget formula
`max(0,1-0.01643/U_ex)` asserted with `-8.52` unclipped at `Nc=1e6` mapped to
zero; elasticity-interval overlap versus strict containment counts asserted
(13/13/12/12/12).  Figures:
`fig_stage4_predictions.pdf`, `fig_stage4_mismatch_budget.pdf` (covered
mismatch availability, bounded phase association, realised suppression,
conditional anchor/level/universal-bound comparison), and
`fig_stage4_density_recombination.pdf` (site-density fair-phase factor,
distance/recombination sensitivity, coverage-class weights).
