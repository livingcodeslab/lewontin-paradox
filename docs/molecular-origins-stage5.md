# Stage 5 — Direct within-class nucleotide discrimination in a four-nucleotide focal copying model

## Summary and claim boundaries

Stage 5 asks whether direct discrimination between nucleotide identities **within**
the W class (A versus T, bias `b_AT = alpha`) and within the S class (G versus C,
bias `b_GC = gamma`) can generate a low-diversity, shallow-slope plateau while
holding the calibrated copying-event budget `U = 7.87e-6` and mapping
`Ne = 0.1 Nc`, `M = 0.2 Nc` fixed.  The four-nucleotide focal model retains the
calibrated S-over-W preference `delta = 0.178` and the Stage 2–4 JC mutation
process (`mu/3` to each other base; `mu = 4.608702686559481e-9`).

Two conclusions must be kept separate:

* **Mathematical sufficiency of a low-diversity ceiling within the
  stipulated model.** Persistent within-class copying bias in the S class
  removes the ordinary high-census neutral within-class mutation saturation:
  with `b_GC = 0.178` the high-census total falls from the W/S-only saturation
  value `0.501094` to the low mutation–selection ceiling `0.003284`.  This is
  a genuine low-diversity ceiling of mutation–selection balance, not ordinary
  neutral mutation saturation.  The reduced exact `p=1` model gives provisional
  analytical thresholds `|b_GC| >= 0.013090` (first simultaneous point) and
  `|b_GC| >= 0.013510` (endpoint), but the full four-state MC bootstrap does
  **not** validate a contiguous positive-elasticity range of 6.25 decades:
  raw coarse-grid bootstrap spans are noise-fragmented (noise injection into
  the known reduced 6.25-dex curve gives median `0.5` dex) and are not
  interpreted as durations; calibrated local 0.1-dex fine-grid crossing bounds
  and direct endpoint probabilities are reported instead.  Defensible span
  bounds are lower `0` and conditional upper `6.459` single-S, `6.483` dual,
  `5.376` gamma .014, `5.508` gamma .02, `5.965` gamma .05, and `3.247`
  intermediate-only gamma .0135 (whose endpoint total `0.016442` exceeds the
  `0.01643` cap; simultaneous-band upper bound).  Corrected direct endpoint qualification probabilities are
  `0.129` single-S, `0.004` dual, `0.551` at gamma .014, `0.590` at gamma .02,
  `0.836` at gamma .05, and `0` at gamma .0135.  The formal nonnegative-
  elasticity benchmark over a long high-census span remains uncertainty-bounded
  and not established by full-model MC.
* **Biological plausibility.** Independent experiments establish that mismatch
  repair can depend on base identity and context, including inefficient repair
  of C/C relative to G/G mismatches in yeast meiosis and differing correction
  efficiencies in simian cell assays.  They do **not** establish a persistent
  directional within-W or within-S transmission preference of the required
  magnitude (`|b_GC| ~ 0.013` or larger, corresponding to ~1.3% or more
  transmission excess), and directional G/T versus A/C repair evidence concerns
  W/S (cross-class) mismatches rather than within-class pairs.  Thus the
  within-class preference rules `b_AT`, `b_GC` are **exploratory**; the
  calibrated evidence-supported parameter remains the S-over-W preference
  `delta = 0.178`.  No claim is made that within-class discrimination explains
  natural diversity compression.

## 1. Four-nucleotide focal copying model

Alleles are indexed `A=0, T=1, G=2, C=3`, with W `{A,T}` and S `{G,C}`.  For an
ordered donor/recipient pair `(a,r)`, the recipient copies the donor with
probability

\[
q(a,r)=\frac{1}{2}+b_{ar},\qquad b_{ra}=-b_{ar},\qquad |b_{ar}|\le\frac{1}{2}.
\]

The calibrated cross-class entries are `b[S,W]=+delta=+0.178` and
`b[W,S]=-delta`.  The independently variable within-class entries are
`b[A,T]=alpha` and `b[G,C]=gamma` (with antisymmetric partners `-alpha`,
`-gamma`).  The physically admissible preference region is therefore
`max(|alpha|,|gamma|) <= 1/2`, an exact consequence of `q in [0,1]`.

For focal allele frequencies `x = (x_A,x_T,x_G,x_C)`, one copy event has exact
expected post-event distribution

\[
M_i(x)=x_i\left(1+2\sum_j b_{ij}x_j\right),
\]

which is nonnegative for `|b_ij|<=1/2` and sums to one.  One generation is
`g=(1-U)x+U M(x)`, followed by symmetric JC mutation and multinomial
Wright–Fisher sampling with `M` gene copies.  The first-order drift is
`2U x_i (B x)_i + (mu/3)(1-4x_i)`.

## 2. Exact separation, symmetry and stationary diversity recursion

Let `p=x_G+x_C` and `Q=2(x_A x_T+x_G x_C)`.  The S-class copying drift is

\[
\begin{aligned}
c_G+c_C&=2U x_G(\gamma x_C+\delta(x_A+x_T))
        +2U x_C(-\gamma x_G+\delta(x_A+x_T))\\
       &=2U\delta p(1-p).
\end{aligned}
\]

The `gamma` terms cancel identically; the `alpha` terms do not enter the S
class.  Mutation and WF sampling are also closed for `p`, so **class frequency
dynamics and `pi_ch=2E[p(1-p)]` are autonomous and independent of `alpha` and
`gamma`**.  `pi_ch` is identical to the matched Stage 4 focal W/S-only control
at every `Nc`, `alpha`, `gamma`.  Similarly the W-class drift is the negative
of the S-class drift and total copying drift sums to zero.

Applying the four-allele diffusion generator to `Q` gives the exact identity
(also checked symbolically in `checks.py`):

\[
\begin{aligned}
LQ ={}& \frac{2\mu}{3}
 -\left(\frac{1}{M}+\frac{8\mu}{3}\right)Q\\
 &+4U\Big[
   \alpha\,(x_Ax_T)(x_T-x_A)
   +\gamma\,(x_Gx_C)(x_C-x_G)\\
 &\hspace{24mm}
   +2\delta\big((1-p)x_Gx_C-p\,x_Ax_T\big)
 \Big].
\end{aligned}
\]

At stationarity the expectation of `LQ` vanishes, yielding the exact diversity
recursion

\[
\begin{aligned}
\left(\frac{1}{M}+\frac{8\mu}{3}\right)E[Q]
={}&\frac{2\mu}{3}
 +4U\Big[
 \alpha E[(x_Ax_T)(x_T-x_A)]
 +\gamma E[(x_Gx_C)(x_C-x_G)]\\
 &\hspace{22mm}
 +2\delta E[(1-p)x_Gx_C-p\,x_Ax_T]\Big].
\end{aligned}
\]

The `alpha` and `gamma` terms are the direct within-class contributions; the
cross-class W/S contribution is the final term.  The sign of a within-class
term is set by whether the phase/identity-favoured allele is already common or
rare, so within-class bias can either decrease or transiently increase `Q`.
The recursion is an exact generator identity; evaluating the expectation requires
the stationary joint four-allele law (computed here by rescaled WF simulation and
validated by small-`M` exact chains).

**Exact symmetries and orientation averaging.**  Under `A<->T`, `alpha` changes
sign and `Q` is invariant; under `G<->C`, `gamma` changes sign and `Q` is
invariant.  Thus `Q(alpha,gamma)=Q(-alpha,gamma)=Q(alpha,-gamma)=(-alpha,-gamma)`
and `pi_ch` is unchanged.  Reverse-complement maps `(A,T,G,C)` to
`(T,A,C,G)`, preserving W/S `delta` but flipping the sign of both within-class
entries.  Event-wise orientation averaging of a bias table with its
reverse-complement image therefore cancels `alpha` and `gamma` exactly and
leaves the calibrated W/S-only matrix.  Persistent site-specific preferences
of opposite signs are different: an equal mixture of `(+alpha,+gamma)` and
`(-alpha,-gamma)` sites has average within-site diversity equal to the
single-site `Q(|alpha|,|gamma|)` by the sign symmetries, whereas pooling allele
frequencies across the heterogeneous mixture can overestimate total diversity.
The orientation table demonstrates this directly.

**Large-population behavior.**  As `M -> infinity`, `p` approaches the
deterministic class root `p*` of

\[
0=\frac{2\mu}{3}(1-2p)+2U\delta\,p(1-p),
\]

and the within-class fractions `v=x_G/p` and `u=x_A/(1-p)` solve the deterministic
mutation–selection balances

\[
0=2U\gamma p\,v(1-v)+\frac{\mu}{3p}(1-2v),\qquad
0=2U\alpha(1-p)u(1-u)+\frac{\mu}{3(1-p)}(1-2u).
\]

The high-census limits (`stage5_large_M_limits.tsv`) are:

| scenario | p* | H | Q | total | classification |
|---|---:|---:|---:|---:|---|
| neutral | 0.5 | 0.5 | 0.25 | 0.75 | ordinary neutral saturation |
| W/S-only (delta=0.178) | 0.998905 | 0.002188 | 0.498906 | 0.501094 | ordinary W/S-only mutation saturation |
| single W class (alpha=0.178, gamma=0) | 0.998905 | 0.002188 | 0.498906 | 0.501094 | no high-census S-class suppression |
| single S class (alpha=0, gamma=0.178) | 0.998905 | 0.002188 | 0.001096 | 0.003284 | low mutation–selection ceiling |
| dual (alpha=gamma=0.178) | 0.998905 | 0.002188 | 0.001096 | 0.003284 | low mutation–selection ceiling |

For `gamma=0`, the S class is neutral at high census and its identity diversity
saturates at 0.5 even if `alpha` is large, because the W class is almost absent.
Only discrimination in the favoured S class (`gamma`) suppresses the
high-census ceiling.  The low `gamma=0.178` ceiling (~0.003284) is a
mutation–selection balance with S-class identity mutation, not ordinary neutral
saturation; the neutral (`0.75`) and W/S-only (`0.501`) endpoints are ordinary
mutation saturation.

## 3. Numerical and analytic methods

* **Reduced exact S-class model.**  At high class dominance (`p -> 1`), the S-class
  within-identity frequency `v` has stationary density proportional to
  `[v(1-v)]^(beta-1) exp(k v)` with `beta=2M mu/3`, `k=4M U |gamma|`.  The exact
  expectation `Q_S = 2E[v(1-v)]` is `beta/(2 beta+1) * 1F1(beta+1;2beta+2;k) /
  1F1(beta;2beta;k)`, evaluated by mpmath for `k<5000` and an asymptotic Laplace
  series for larger `k` (`model.q_s_exact_1d`).  Adding exact autonomous
  `H=pi_ch` gives the reduced `T_reduced_1d` and its elasticity used to locate
  benchmark thresholds and ranges.  This reduction is a high-class-dominance
  approximation, not used as a replacement for full finite-`Nc` MC below the
  plateau; its high-`Nc` error against full four-state MC is at most ~1.3%
  (mean <0.15%) for selected `gamma` used in threshold checks, and at most
  ~4.2% across the full R=64 preference scan at `Nc>=1e8` (mean <0.5%), and boundary corrections are quantified below.
* **Full four-state rescaled WF simulations.**  `wf_mc5.cpp` integrates the exact
  four-state copy map and JC mutation with `M_sim` chosen to keep
  `2 U_sim max(|alpha|,|gamma|,delta) <= 0.03`, preserving `M mu`, `M U`,
  `M U b`; `Tgen=max(3e5, 5000/(M mu),30/mu_sim)` with 20% burn-in, GSL
  binomial sampling, distinct splitmix streams, and a conditional exact
  monomorphic-event shortcut.  Primary controls use six scenarios x 37 `Nc`
  points (`1e4`–`1e13`) x `R=256` replicates (`stage5_primary_predictions.tsv`,
  `stage5_primary_replicates.tsv`): neutral, W/S-only, single-W, single-S, dual
  and dual-opposite-sign.  A 43-scenario x 37 `Nc` x `R=64` preference scan
  covers gamma and alpha grids (`stage5_threshold_predictions.tsv`).
  Boundary spot checks use 9 scenarios x 3 `Nc` x `R=512`; convergence and
  duration checks use `R=512` at `Nc=1e9`.
* **Validation.**  `checks.py` verifies: the symbolic `LQ` separation identity
  (sympy residual 0); class-drift cancellation and nonnegative event map on 300
  random states; exact `M=4` full Markov chains versus C++ simulations for five
  bias scenarios (all `|z|<=2.32`); class-marginal independence of `alpha,gamma`
  in exact chains; exact sign symmetries; reduced 1D values against independent
  mpmath `1F1`; threshold roots and ranges; full-model recovery against Stage
  2/4 exact neutral/W-S-only baselines; orientation identities; convergence,
  duration and boundary checks; and primary/bootstrap consistency.
  All assertions pass (`stage5_validation.json`, `all_checks_passed=true`).

## 4. Primary controls and matched recovery

Neutral and W/S-only simulations recover the exact Stage 2/4 diffusion
baselines to within `2.13%` (neutral total max relative error `2.13%`, max
`|z|=3.63`; W/S-only total `2.17%`, max `|z|=2.48`).  Component raw validation
is noisier at the smallest component SE (W/S-only `pi_H` max relative error
`1.16%`, max `|z|=9.77` at tiny SE; `pi_Q` max `2.95%` neutral, `3.15%`
W/S-only).  These are reported as raw MC validation, not hidden as exact
agreement; the two exact baselines are `stage5_control_recovery.tsv`.

Selected primary predictions (`stage5_predictions.tsv`, point means; full
bootstrap bands are in the table):

| Nc | neutral | W/S-only | single-W | single-S | dual |
|---:|---:|---:|---:|---:|---:|
| 1e4 | 1.855e-5 | 1.842e-5 | 1.859e-5 | 1.833e-5 | 1.836e-5 |
| 1e6 | 0.001826 | 0.001723 | 0.001715 | 0.001718 | 0.001693 |
| 1e8 | 0.146999 | 0.056500 | 0.056618 | 0.003294 | 0.003282 |
| 1e9 | 0.531641 | 0.278536 | 0.277263 | 0.003284 | 0.003288 |
| 1e10 | 0.720408 | 0.462672 | 0.463868 | 0.003285 | 0.003283 |
| 1e13 | 0.749970 | 0.501054 | 0.501053 | 0.003285 | 0.003285 |

Single-W within-class bias (`alpha=0.178`, `gamma=0`) is almost indistinguishable
from W/S-only at high census (high-census total `0.501053`), because the W class
is nearly absent once S is favoured (`p~0.9989`); single-S (`gamma=0.178`)
matches the dual scenario (`0.003285`), because `gamma` dominates the S-class
identity component.  At finite `Nc`, dual and single-S reduce total diversity by
orders of magnitude relative to W/S-only (e.g., at `Nc=1e8`, `0.003282` versus
`0.056500`), while `pi_ch` is identical across W/S-only, single-W, single-S and
dual within MC precision.

## 5. Preference region, thresholds and qualifying ranges

The exact reduced model gives two distinct benchmark thresholds
(`stage5_metrics.json`, `thresholds`; all values asserted in `checks.py`):

| threshold | value | meaning |
|---|---:|---|
| `gamma_any_min` | 0.013090296 | reduced `p=1` minimum `|gamma|` for any simultaneous level (`pi_total<=0.01643`) and elasticity (`0<=beta<=0.1`) point; crossing at `Nc=5.3111e7`, `beta=0.1` |
| full-model gamma_any bootstrap | 0.01325697 [0.01287692,0.01334431] | median and 95% bootstrap interval including both level and elasticity-crossing MC uncertainty (R=64 threshold scan); 100% of draws gave a root |
| `gamma_endpoint_min` | 0.013509870 | reduced `p=1` minimum `|gamma|` for a qualifying range to reach `Nc=1e13` |
| full-model gamma_endpoint bootstrap | 0.01351189 [0.01351093,0.01351297] | median and 95% interval from bootstrap high-census threshold scan |
| `gamma_infinite_limit_min` | 0.013510013 | deterministic `M->infty` limit threshold |
| MC endpoint analytic root | 0.013511675 +/- **5.6537e-7** | corrected weighted linear-fit derivative `[−1/b, −(TARGET−a)/b²]`; previous 8.88e-5 used the wrong sign |
| MC boundary correction | full − reduced = 2.34e-5 +/- 1.46e-4 | boundary spot `R=512`; gives approximate `gamma_any` shift `2.49e-5 +/- 1.55e-4`, smaller than and contained in the full bootstrap interval |

Thus the estimated minimum persistent bias `max(|b_AT|,|b_GC|)` for a
benchmark-only simultaneous point is ~`0.0131` (reduced analytic `0.013090`;
full-MC bootstrap median `0.013257`, 95% interval `0.012877–0.013344`), and
the reduced analytic endpoint threshold is `0.013510` (full-MC bootstrap
median `0.013512`, 95% interval `0.013511–0.013513`).  These are benchmark-only
thresholds conditional on the model; they do not imply that a long contiguous
positive-elasticity range or high-census endpoint is statistically supported
(Section 5 full-model range analysis above).  `alpha` does not change the
threshold materially in the relevant high-`Nc` regime: class `H` is independent
of `alpha,gamma`, and the W class carries frequency `1-p~0.0011`, so its
contribution is bounded by `(1-p)^2`; `stage5_boundary` and the `alpha=0.5`
probes agree within MC uncertainty, and `alpha`-only (`gamma=0`) never produces
a simultaneous point at high census (`stage5_region_scan_summary.tsv`).

`stage5_qualifying_ranges.tsv` gives the **provisional reduced-model (p=1)
ranges**.  They are analytic predictions, not full-model-validated spans:

| gamma | qualifying points | ranges | longest log10 span | reaches Nc=1e13 |
|---:|---:|---:|---:|---|
| 0.005–0.013 | 0 | 0 | 0 | no |
| 0.0132 | 1 | 1 | 0.00 (single point) | no |
| 0.0134 | 1 | 1 | 0.00 (single point) | no |
| 0.0135 | 3 | 1 | 0.50 | no |
| 0.0136 | 22 | 1 | 5.25 | yes |
| 0.014 | 22 | 1 | 5.25 | yes |
| 0.020 | 22 | 1 | 5.25 | yes |
| 0.050 | 24 | 1 | 5.75 | yes |
| 0.100 | 25 | 1 | 6.00 | yes |
| 0.178 | 26 | 1 | 6.25 | yes |
| 0.300–0.500 | 26 | 1 | 6.25 | yes |

**Full-model range and calibrated crossing uncertainty.**  `stage5_range_uncertainty.tsv`
(256 bootstrap resamples of R256 full four-state MC curves) records raw
five-point-stencil crossings and endpoint qualification.  Raw `beta=0.1`
crossings (single-S 6.6108, dual 6.6225, gamma .0135 7.7875, gamma .014
7.7261, gamma .020 7.6147, gamma .05 7.1431) use the coarse 37-point stencil
and are superseded by the calibrated local 0.1-dex fine-grid results
(`stage5_crossing_calibration.tsv`) below.  Corrected direct endpoint
qualification probabilities (endpoint itself satisfies T<=0.01643 and
0<=beta<=0.1) are `0.129` single-S, `0.004` dual, `0.551` gamma .014, `0.590`
gamma .020, `0.836` gamma .05, and `0` gamma .0135 (endpoint total 0.016442,
so level fails there; `nonempty_prob=0.98`).  The previous selected-longest-range endpoint fractions were incorrect and
are replaced by these direct endpoint evaluations.

Raw longest contiguous spans are **not** durations: their median 0.5-dex
fragmentation (95% up to ~1.0-1.2, max 1.25 for strong biases, global max 1.75
at gamma .02) is reproduced by injecting observed MC noise into the known
reduced 6.25-dex curve.  The calibrated alternative (`stage5_crossing_
calibration.tsv`: local 0.1-dex grid, R1024, same five-point estimator,
analytic reduced continuous crossing, local discretization error, and
actual-MC-relative-noise injection) gives:

| scenario | local point | bootstrap 95% | reduced continuous | calibrated bound | conditional span upper |
|---|---:|---:|---:|---:|---:|
| single-S .178 | 6.5630 | [6.541,6.585] | 6.6046 | [6.541,6.645] | 6.459 |
| dual .178 | 6.5575 | [6.517,6.587] | 6.6046 | [6.517,6.642] | 6.483 |
| gamma .0135 | 7.7578 | [7.722,7.804] | 7.7111 | [7.668,7.804] | 3.247 (level fail) |
| gamma .014 | 7.6781 | [7.624,7.732] | 7.6944 | [7.624,7.754] | 5.376 |
| gamma .020 | 7.5272 | [7.495,7.554] | 7.5298 | [7.492,7.592] | 5.508 |
| gamma .050 | 7.0777 | [7.035,7.114] | 7.0936 | [7.035,7.149] | 5.965 |

**Calibrated level-crossing/duration validation.**  For `gamma=0.0135` the
percentile level-crossing interval is replaced by a simultaneous Bonferroni
normal band (`z=3.2048` over 37 `Nc` points): crossing upper band `U=T+z*SE`
gives lower crossing bound `7.7032`, crossing lower band `L=T-z*SE` upper bound
`10.9152`.  The true reduced interval is `7.7111-8.4172` (span `0.70617`);
the calibrated interval covers it in `500/500` committed-deviation noise
injections, and the conditional duration upper bound (`10.9152-7.6681=3.2471`,
lower 0) covers the true span in `500/500` injections (`stage5_uncertainty_
calibration.tsv`).  This resolves the previous percentile-coverage shortfall
(level target coverage `0.786`, duration exclusion `16.8%`) with empirically
validated `1.000` coverage for both.

**R1024 fine-grid pointwise evidence.**  Applying the pointwise 95% criterion
to the R1024 local 0.1-dex fine grids (`stage5_supported95_finegrid.tsv`,
2048 bootstraps, pointwise not simultaneous) yields qualifying points for
`gamma=.05` at log10 `Nc=7.1436` and `7.2436`, with elasticity intervals
`[0.01893,0.09117]` and `[0.00343,0.06817]` and joint qualification
probability `0.9756` (independent auditor replay `247/256=0.9648`), plus
single points for single-S (`6.6099`, beta `[0.01361,0.07837]`), dual
(`6.6224`, `[0.02120,0.08563]`) and `gamma=.014` (`7.9274`,
`[0.00040,0.07795]`); no endpoint is supported.  Together with the 10
coarse-scan scenarios, this contradicts any blanket zero-support claim; the
criterion remains pointwise/not simultaneous, fails calibration on the known
reduced+noise curve, and is descriptive only.

Local discretization error is 0.0015-0.0054 dex, and noise injection covers the
true reduced crossing in all six cases (single-S injected CI [6.578,6.645],
median 6.607).  Defensible span bounds are `[0, conditional upper]`: lower 0
because the high-census beta sign is unresolved; upper conditional on beta
remaining in `[0,0.1]` from the calibrated crossing to endpoint (or level
crossing for gamma .0135).  Reduced 5.25-6.25-dex spans remain provisional
analytic predictions only.

**Pointwise 95%-band map (descriptive, not simultaneous).**  In the six
coarse range scenarios the pointwise band criterion gives
`supported95_span=0` (isolated coarse points only) and no endpoint support;
the R1024 fine-grid evidence above reveals additional adjacent points at
`gamma=.05`, so this is not a blanket zero claim.  Across all 43
preference-scan scenarios (`stage5_supported95_all.tsv`, pointwise 95% bands,
128 resamples, not simultaneous across searched grid), 10 scenarios have at
least one point: `a0_g0.0160` has two adjacent points at log10 `Nc=11` and 11.25
(span 0.25 dex), `ag_g0.5000` has three points with one adjacent span 0.25
dex, and no scenario supports endpoint.  The criterion itself fails
calibration on the known reduced+noise curve (one isolated point, zero span
despite known 6.25-dex grid span), so these pointwise counts are descriptive
diagnostics, not proof of plateau.

**Derivative-discretization and range-estimator validation.**  On the known
reduced `gamma=0.178` curve, the coarse 37-point five-point stencil returns
`beta=-0.003811` at `Nc=1e7` versus the continuous analytic derivative
`+0.000577` (crossing `beta=0.1` at `Nc=4.5085e6` vs continuous
`4.0235e6`), so the coarse stencil is invalid for resolving the flat plateau
slope.  Injecting the actual relative MC deviations from the single-S primary
replicates into that same known reduced curve turns its true 6.25-dex
qualifying span into a bootstrap median of `0.5` dex (2.5–97.5%
`0.25–1.156`, endpoint probability `0.488`) — reproducing the fragmentation
seen in the full-model spans.  Therefore the raw bootstrap span estimates are
a noise-fragmentation diagnostic, not estimates of an underlying duration.
Applying the pointwise 95% band (`T_hi<=cap`, `beta_lo>=0`, `beta_hi<=0.1`)
gives zero contiguous span in the six range scenarios (isolated points only),
but across all 43 preference-scan scenarios ten scenarios have at least one
point (a0_g0.0160 has two adjacent points at log10 `Nc=11` and 11.25, span
0.25 dex; no scenario supports endpoint).  Bands are pointwise, not
simultaneous, and the criterion fails calibration on the known reduced+noise
curve; it is descriptive only.  Reduced p=1 5.25–6.25-dex ranges remain
provisional analytic predictions only.

**Endpoint level-only threshold versus simultaneous qualification, interpolation bias and calibrated coverage.**  The deterministic rescaled endpoint map (unweighted linear interpolation over gamma .0132/.0134/.0135/.0136) gives level-only root `0.013511686` versus the exact rescaled deterministic root `0.013511041`, an interpolation bias `+6.4548e-7`; the previous weighted-fit SE `5.6537e-7` therefore omits consequential interpolation bias.  The actual MC unweighted root is `0.013511882`; subtracting the bias gives `0.013511237`.  In 1000 noise-injection experiments using committed replicate deviations and 256 inner bootstrap draws, the raw percentile interval covered the true root only `0.801`, bias-corrected percentile `0.947`, while the calibrated normal interval `corrected point +/- 2.2*bootstrap_sd` (`sd=5.9009e-7`, interval `[0.0135099384,0.0135125348]`) achieved empirical coverage `0.973` and contains the true rescaled root (`stage5_uncertainty_calibration.tsv`, `stage5_threshold_uncertainty.json` endpoint_calibration).  The deterministic-map rescaling systematic `+1.0274e-6` (continuous root `0.013510013` vs rescaled `0.013511041`) is separate and exceeds the old weighted fit SE.  Endpoint level-only uncertainty is reported with the calibrated interval; simultaneous endpoint qualification also requires `0<=beta<=0.1`, whose endpoint beta sign is unresolved by R256 MC, so no supported simultaneous endpoint threshold is claimed.

**Benchmark-only versus conditional anchor.**  The benchmark-only result uses
only `pi_total<=0.01643` and `0<=beta<=0.1`; no universal biological threshold
is claimed.  For comparison, the Stage 4-style auxiliary control-anchored
profile (start at matched W/S-only at `Nc=1e4`, log-slope `<=0.1`, never above
the W/S-only baseline or cap) is a much stronger conditional target.  Because
within-class bias cannot change class `H`, it is infeasible whenever the anchor
target is below `H_exact`: at `Nc=1e6` the anchor target is `2.9216e-5` while
`H_exact=0.0011123`; 36 of 37 grid points are infeasible for any admissible
within-class bias (`stage5_anchor_separation.tsv`), and only the first point
(`Nc=1e4`, target=`1.8423e-5`) satisfies `H<=target`.  Conditional anchor
thresholds are therefore not benchmark requirements and are not used to
classify within-class rescue; the negative evidence statement is restricted
to the benchmark-only test and to full-model simulations.

## 6. Orientation sensitivity and heterogeneous preferences

`stage5_orientation.tsv` compares three notions for the equal persistent mixture
of `(+0.178,+0.178)` and `(-0.178,-0.178)` sites at `Nc=1e13`:

| quantity | total diversity |
|---|---:|
| persistent opposite-sign sites: average within-site diversity | 0.0032846 |
| event-wise orientation average (within-class cancels to W/S-only) | 0.5010536 |
| pooled allele frequencies across the heterogeneous site mixture | 0.5010943 |

The average within-site diversity preserves the strong suppression
(`within_site - pooled = -0.497810`); pooling frequencies instead erases the
site-specific preference signal and overestimates diversity.  Event-wise
orientation averaging is the W/S-only limit, because `A<->T` and `G<->C`
symmetry flips both within-class bias signs.  The dual versus dual-negative
simulations agree within `max |z|=2.74` and mean difference `1.31e-6`
(relative difference `<3%` at all points), validating the exact sign symmetry
numerically.  The interaction caveat is explicit: event-wise cancellation is
appropriate only when reverse-complement orientations are sampled equally and
the molecular rule itself flips with orientation; persistent site-specific
preferences of opposite signs are not cancelled by averaging within-site
diversity, and pooled allele frequencies are the wrong estimand for
heterogeneous sites.

## 7. Independent evidence for within-class asymmetry

The evidence matrix (`stage5_evidence_matrix.tsv`) and comparison table
(`stage5_evidence_comparison.tsv`) separate mutation asymmetry, W/S
discrimination, mismatch-recognition/repair efficiency and directional
transmission:

* **Yeast meiosis and conversion disparity:** Detloff, Sieber & Petes (1991,
  *Mol Cell Biol* 11:737–745, doi:10.1128/mcb.11.2.737-745.1991) found C/C
  mismatches repaired inefficiently relative to G/G and several other
  mismatches at HIS4; Lichten et al. (1990, *PNAS* 87:7653–7657,
  doi:10.1073/pnas.87.19.7653) physically detected C.C heteroduplexes in
  MMR-competent spores while C.C and G.G were nearly equal in MMR-deficient
  spores.  Stahl et al. (2016, *Genetics* 204:129–137,
  doi:10.1534/genetics.116.191635) Table 1 reports his4-ATC conversion
  disparity counts 159 (6:2) vs 51 (2:6) full conversions and 78 vs 78 half
  conversions; their Table 4 (Y55 zero-growth background) reports 19 vs 43
  half conversions (5:3 vs 3:5) and 422 vs 585 full conversions (6:2 vs 2:6),
  with the FC direction reversed relative to Table 1.  The paper attributes
  the HC disparity to DSB disparity and the FC disparity to opposing DSB/MMR
  components: a quantitative demonstration that conversion disparity is not a
  single persistent copying preference.  These studies establish
  identity-dependent repair efficiency and opposing recombination components,
  not directional copying bias or long-term population preference.
* **Mammalian/simian mismatch correction:** Brown & Jiricny (1988, *Cell*
  54:705–711, doi:10.1016/S0092-8674(88)80015-1) showed different base/base
  mispairs are corrected with different efficiencies and specificities in
  simian cells; Brown et al. (1989, PMID 2751192) found G/T repaired with ~99%
  efficiency almost always toward guanine while A/C had a 31% uncorrected
  sector.  These mismatches are W/S cross-class (G vs T; A vs C), not within-W
  or within-S identity pairs, and do not establish persistent within-class
  transmission distortion.
* **Strand/orientation effects:** Nag & Petes (1990, *Genetics* 125:753–761,
  doi:10.1093/genetics/125.4.753) reported preferential strand transfer during
  yeast meiotic recombination; more generally, strand-asymmetric mutation
  spectra and context-dependent mutation are well documented.  These motivate
  the orientation-averaging discussion, but conflate mutation or strand
  donation with base-identity copying preference if naively mapped to
  `b_AT`/`b_GC`.
* **W/S calibration and provenance:** the Stage 5 value `delta=0.178` is the
  midpoint of the **human marker-level** GC-bias range `0.176–0.18`
  (`G/C` transmitted in 67.6–68% of converted SNP markers; Williams et al.
  2015, *eLife* 4:e04637; Halldorsson et al. 2016, *Nat Genet* 48:1377–1384;
  the 58–78% CI gives sensitivity `delta≈0.08–0.28`).  The companion coverage
  midpoint `u=7.875e-6` (rounded to `7.87e-6`) is between Halldorsson et al.'s
  `7.0` conversions per Mb per generation (`7.0e-6` per base per generation) and Narasimhan et al.'s (2017,
  *Nat Commun* 8:303) `8.75e-6` from autozygous exome segments.  These are
  marker-level calibration proxies, not tract-event bias.  Smeds et al.
  (2016, *PLoS Genet* 12:e1006044, doi:10.1371/journal.pgen.1006044) report
  59% transmission in an avian pedigree, i.e. excess `0.09` under the
  `q=1/2+b` convention—not 0.18—and provide independent cross-class S-over-W
  qualitative support only.  Duret & Arndt (2008, *PLoS Genet* 4:e1000071,
  doi:10.1371/journal.pgen.1000071) and wider gBGC literature support
  cross-class W/S bias.  None supplies within-class `b_AT,b_GC`.
* **DNA thermodynamics:** Allawi & SantaLucia (1998, *Biochemistry* 37:2170,
  doi:10.1021/bi9724873) and Peyret, Seneviratne, Allawi & SantaLucia (1999,
  *Biochemistry* 38:3468, doi:10.1021/bi9825091) showed
  mismatch-identity and context-dependent duplex stability (average G·G >
  T·T ≈ A·A > C·C, with substantial context variation).  Naked-duplex
  thermodynamics supports physical plausibility of identity-dependent
  recognition, but is not evidence for directional repair or persistent
  transmission preference.

**Evidence assessment.**  There is moderate evidence that mismatch repair
machinery can distinguish base identity/context and repair some within-class
mismatches differently; the quantitative Stahl Table 1/Table 4 tetrad counts
also show opposite FC directions across backgrounds and DSB/MMR opposition, so
even observed conversion disparity is not a single persistent copying bias.
There is no direct independent evidence for the specific persistent
within-class transmission bias `|b_AT|` or `|b_GC| ~ 0.013` required here; G/T
and A/C directional data concern cross-class W/S pairs, avian 59% transmission
implies a cross-class excess of 0.09 rather than 0.178, and thermodynamic
stability is not a transmission bias.  The human marker-level W/S proxy
`delta=0.178` (Williams/Halldorsson; coverage Halldorsson/Narasimhan) is
restored separately from MMR mismatch-repair assays.  The
model's `b_AT`/`b_GC` rules are therefore exploratory, and the biological
plausibility conclusion is unresolved/unsupported at the required magnitude.
Even the minimum threshold `0.0131` is only a ~1.3% persistent transmission
excess, but no direct germline measurement establishes it; larger values
needed for an earlier or wider plateau are less plausible.  The calibrated W/S
`delta` is the only evidence-supported copying parameter.

## 8. Limitations, reproducibility and formalization

* The four-nucleotide focal model excludes neighbouring sites, tract
  saturation, recombination and demographic history; it isolates direct
  within-class preference only.  Conclusions do not cover collective tract
  effects (Stage 4), linked selection, demography, mutation-rate variation or
  context-dependent mutation.
* `H=pi_ch` independence from `alpha,gamma` is exact within the copying model;
  if W/S discrimination itself depended on background identity, that assumption
  would fail and would be a different model.
* The reduced exact 1D model is used for threshold/range classification where
  S-class dominance holds; full four-state MC covers the full `Nc` range and
  validates the boundary correction.  Raw MC has finite sampling error
  (reported per point and bootstrap bands); neutral/W-S-only recovery max
  relative total errors are `2.13%/2.17%`, with component z outliers at tiny
  SE documented in `stage5_control_recovery.tsv`.
* The reported reduced qualifying ranges use fixed parameters within each
  range and are provisional analytic predictions; full-model MC bootstrap
  (`stage5_range_uncertainty.tsv`) shows that the elasticity=0.1 crossing is
  well localized but the beta=0 crossing and long contiguous spans are
  unstable, so the reduced 5.25–6.25 dex spans are not claimed as supported.
  Full-model corrected endpoint qualification probabilities, crossing
  intervals, derivative-discretization/noise-injection calibration, level-only
  rescaling systematic, and joint-95%-supported spans are reported explicitly;
  the audit-flagged negative pointwise single-S plateau-start and dual endpoint
  intervals are explained as finite-sample noise plus unresolved tiny slope,
  not as evidence that the low static ceiling disappears.
* `stage5_preference_region.tsv` maps the admissible `|b|<=0.5` region using the
  gamma threshold and exact alpha-independence of `H`; alpha effect on Q at
  high census is negligible and checked with `alpha=0.5` probes.  This does
  not assert that all bias combinations are biologically realizable.
* Figures include `fig_stage5_predictions.pdf`, `fig_stage5_threshold_region.pdf`
  (with gamma legend, unique preference grid and visible intermediate ranges),
  `fig_stage5_orientation_limits.pdf`, and the new
  `fig_stage5_evidence_comparison.pdf` showing the evidence-status matrix,
  magnitude/scope comparison and Stahl conversion-disparity ratios.
* Lean (`lean/src/LewontinParadox/Stage5WithinClassBias.lean`) formalizes the
  class-drift cancellation, total drift conservation, exact `LQ` decomposition
  under simplex normalization, `A<->T`/`G<->C` and reverse-complement `Q`
  invariance, and event-wise orientation cancellation.  It does not formalize
  population simulation, the full PDE stationary law or empirical evidence.
  `lean_build_evidence.json` records the successful local `lake build` (2125
  jobs) and the fresh non-cached Mathlib build attempt (timeout documented).
* All tables, figures, checks, manifest and clean-checkout evidence are
  regenerated by `analysis/molecular_origins_stage5/reproduce_all.sh`; see
  `clean_checkout_evidence.json`.

**Conclusion.**  Mathematically, direct within-class discrimination in the
dominant S class is sufficient within this four-nucleotide model to remove
ordinary neutral within-class mutation saturation and create a low static
diversity ceiling (`0.501094` -> `0.003284` at `gamma=0.178`).  The reduced
`p=1` model gives provisional threshold estimates (`|b_GC|~0.01309` for a
simultaneous point and `~0.01351` for the endpoint), but full-model MC
bootstrap shows that long positive-elasticity contiguous spans are not
statistically resolved: raw coarse-grid span estimates are noise-fragmented
(noise injection into the known reduced curve gives median 0.5 dex) and not
interpreted as durations; calibrated local fine-grid crossing bounds, simultaneous-band level/duration
bounds with empirical coverage validation, fine-grid pointwise evidence
(including adjacent gamma=.05 points) and direct endpoint probabilities are
reported; span bounds are `[0, conditional upper]`, and the reduced 6.25-decade
span is withdrawn as a supported claim.  Event-wise reverse-complement orientation averaging cancels
within-class preferences, whereas opposite-sign persistent heterogeneity must
be averaged within sites rather than pooled.  Biologically, independent
evidence supports identity-dependent mismatch processing/context effects but
does not establish the persistent within-class transmission asymmetry
magnitude required; the within-class `b_AT,b_GC` rules remain exploratory and
cannot be claimed as an empirical explanation of Lewontin's plateau.
