# Stage 6 — Temporal switching of within-S discrimination and persistence bounds

## Scope and model

Stage 6 extends the audited Stage 5 four-nucleotide focal copying model on
`research/plateau-dialectic-2026-12` (base Stage 5 commit `7d29bab`) without
changing the calibrated copying-event budget `U=7.87e-6`, mutation
`μ=4.608702686559481e-9`, `Ne=0.1Nc` or `M=0.2Nc`.  Ordered donor/recipient
copying has antisymmetric `q(a,r)=1/2+b_ar`, `b[S,W]=0.178`,
`b_AT=0`, and `b_GC=g σ(t)`.  All copies at a site share a symmetric
two-state Markov sign `σ(t)∈{+1,−1}` flipping at rate `λ` per generation
without relabelling alleles; `g` and `λ` are independent of `Nc`.

The sign is not a new nucleotide state: the population state remains
`x=(x_A,x_T,x_G,x_C)` and the joint process is `(x,σ)`.  The exact joint
diffusion generator is

\[
L_\sigma f=\sum_i\left[u(M_i(x,\sigma)-x_i)+\frac{\mu}{3}(1-4x_i)\right]
\partial_i f
+\frac{1}{2M}\sum_{ij}x_i(\delta_{ij}-x_j)\partial_{ij}f
+\lambda[f(x,-\sigma)-f(x,\sigma)],
\]

with `M_i=x_i(1+2(B_σx)_i)`.  The S-class frequency `p=x_G+x_C` has autonomous
drift `2Uδp(1-p)` independent of `g` and `σ`; hence `π_ch` is identical to
the matched Stage 4/5 W/S-only class component for every `g,λ`.  For
`Q=2(x_Ax_T+x_Gx_C)`, the exact generator separates as

\[
LQ=\frac{2\mu}{3}-\left(\frac1M+\frac{8\mu}{3}\right)Q
+4U\left[g\sigma\,q_S(x_C-x_G)
+2\delta((1-p)q_S-pq_W)\right].
\]

Because `Q` is sign-independent, the switching term cancels identically in
`LQ`; the sign enters only through the stationary correlation
`E[σ q_S(x_C−x_G)]`.  Stationarity therefore gives the exact expectation
recursion

\[
\left(\frac1M+\frac{8\mu}{3}\right)E[Q]
=\frac{2\mu}{3}+4U\left[gE[\sigma q_S(x_C-x_G)]
+2\delta E[(1-p)q_S-pq_W]\right],
\]

without assuming that averaging `b_GC` commutes with population dynamics.
Formal algebraic identities and a symmetric-marginal correlation witness are
in `lean/src/LewontinParadox/Stage6Switching.lean`.

## Limits and large-census persistence boundary

**Slow switching (`λ→0`).** The invariant measure approaches the equal mixture
of the static `+g` and `−g` single-S laws.  By `G↔C` symmetry both have the
same `Q`, so the limit recovers the Stage 5 permanent `single_S` diversity
(static limits `0.01593855`, `0.00607785`, `0.00328450` for `g=0.014,0.05,0.178`).

**Fast switching (`λ→∞`).** Rapid sign averaging eliminates the leading
`gσ` term and yields the W/S-only limit (`0.50109423` at large `M`) with
`O(1/λ)` homogenization corrections.  Quadrature uses exact endpoint-factored
Gauss-Legendre for `ε=λ/(a(r_2−r_1))≤1` and 50-digit mpmath t-transform
flux-balance quadrature for `ε>1`; the methods agree continuously at
`ε=1` and at `ε=0.05`, and the implemented derivative is positive across
those boundaries.  At `g=0.178, 1000 λ_max` the model gives
`0.220851022079`, matching independent 50-digit flux-balance quadrature;
at `10^6 λ_max` it gives `0.501047712712` approaching the fast limit, with
no NaN.  At `10 λ_max`, model values `0.07396909` (`g=.05`) and `0.07625552`
(`g=.178`) match independent mpmath quadrature (`0.07396911`, `0.07625565`).  Event-wise reverse-complement averaging
is different again: it sets the within-class copying map exactly to zero and
equals W/S-only at every `Nc`; it is a cancellation control, not an
approximation to finite-`λ` stationary dynamics.

**Large-census limit (`M→∞` at fixed `g,λ`).**  Here `p→p*=0.9989045661`
and the within-S frequency `v=x_G/p*` follows the telegraph-driven ODE
`dv/dt=2Ugσ p* v(1−v)+(μ/(3p*))(1−2v)`.  The exact stationary density
between its two stable fixed points is obtained by two-state flux-balance
quadrature (`model.py:large_census_limit`).  The limiting boundary where
`π_total^lim=0.01643` is:

| g | λ_max (gen⁻¹) | residence 1/λ_max (generations) | U/λ_max (copying units) | slow limit | fast limit |
|---:|---:|---:|---:|---:|---:|
| 0.014 | 5.864614e-11 | 1.70514e10 | 1.34195e5 | 0.0159385 | 0.5010942 |
| 0.050 | 4.448222e-9 | 2.24809e8 | 1.76925e3 | 0.00607785 | 0.5010942 |
| 0.178 | 2.044464e-8 | 4.89126e7 | 384.942 | 0.00328450 | 0.5010942 |

The limiting diversity is monotone increasing in `λ` over a 161-point
logarithmic scan `[10⁻⁴,10⁴]×λ_max` (`min dT/dlogλ >0` for all three `g`),
so the limiting benchmark-compatible region is the single interval
`[0,λ_max]` and no non-monotone pocket was found.  Quadrature refinement
`n=128` to `n=256` changes `λ_max` by at most `5.7e-7` relative.  Required
residence times are enormous in generations, especially for `g=0.014`
because the static high-census limit is already just below the cap and even
rare sign excursions contribute a positive transient excess.

## Finite-population predictions and controls

Permanent controls across the 37-point `Nc=10^4–10^13` grid reuse the audited
Stage 5 R256 replicate tables (`γ=0.014,0.05,0.178`, W/S-only and neutral);
Stage 6 R512 spot runs at five `Nc` recover them (`max |z|=1.61`).  New Stage 6
full four-state WF runs (`wf_mc6.cpp`, GSL binomial sampling, disjoint
streams) cover:

* direct switching at `λ=0.5,1,2×λ_max` for `g=0.05` and `g=0.178` (R128);
* direct switching for `g=0.014` at `λ=10×λ_max` (R128, with trajectory
  length extended to sample ≥20 sign flips);
* first-order slow-switch transient perturbation for `g=0.014` at
  `λ=0.5,1,2×λ_max` across all 37 `Nc` (R128 transient from stationary `−g`
  after flip to `+g`, combined with Stage 5 static R256 bootstrap).

At `λ=10×λ_max` for `g=0.014`, the first-order prediction agrees with direct
full WF switching to `max |relative difference|=4.98%` at `Nc=5.6e7`
(direct MC SE is small there; higher-order finite-M discrepancy) and within
`0.6%` at `Nc=1e13`.  Exact reduced quadratic nonlinearity at
`λ≤2×λ_max` is `≤2.67e-4` relative for `g=0.014`; direct full WF brackets for
`g=0.014` at `λ=0.5–2×λ_max` are not run because 20 sign flips require
`~10–50×` longer rescaled trajectories than the direct `10×λ_max` runs, so
those bracket rows are explicitly labelled first-order with the stated
systematic qualification.  Direct full WF brackets for `g=0.05,0.178` show
the expected moderate increases of high-census diversity with `λ` and
approach the exact large-census limits.

Cancellation controls are kept distinct: event-wise reverse-complement
averaging maps within-class bias to zero exactly and equals the W/S-only
control; permanent opposite-sign site mixtures preserve within-site static
`Q(g)` and therefore equal the permanent single-S rows; finite-`λ` temporal
switching lies above the permanent mixture at high census and below the
eventwise-cancelled W/S-only diversity.  Independent per-generation redraw
is not used as a continuous fast-limit control (its rescaled discrete-time
second-order noise is not invariant under time compression).

## Qualifying ranges and five-decade test

`stage6_predictions.tsv` and `stage6_qualifying_ranges.tsv` report point
curves, bootstrap bands, component elasticities `β_H`, `β_Q` and bands, and
contiguous dense-mask classifications on **802** `log10 Nc` points including
the exact `10^8` and `10^13` boundaries.  Elasticities use the correct
log-log units `β=(1/T)dT/dlnNc = (1/T)dT/dlog10Nc / ln(10)` (a power-law
`T=Nc^0.05` test returns `0.0500000` within `2.2e-7`); the previous
differentiation omitted `1/ln(10)`.  CubicSpline interpolation of raw T/H/Q
preserves `β_T=(π_H/π_T)β_H+(π_Q/π_T)β_Q` to `1.23e-11`.

Simultaneous bands use `z=4.2491` (1.25× the 37-point/two-parameter
Bonferroni value) calibrated for joint dense coverage.  Level bounds include
the universal rescaled-WF systematic margin **`8.333e-5`** total-diversity
units = `1.05 × 7.936e-5`, the analytically computed maximum neutral
discrete-WF versus diffusion rescaling bias over `Nc=1e4–1e13` (fixing the
previous margin `9.949e-7`, which was below the neutral bias).  Perturbed rows
additionally add exact reduced first-order linearization absolute margins
(`2.827e-7`, `1.131e-6`, `4.514e-6` at `0.5,1,2 λ_max`).  Intervalwise
interpolation margins are the maximum over the static reduced curve **and two
dense 145-point switching curves** (`sw_g005_lam1`, `sw_g0178_lam1`), with 10%
safety: combined maxima `6.83%` in T and `0.743` in β (dominated by dense
switching-curve finite-sample noise near low census; per-interval values are
in `stage6_interpolation_margins.tsv`).  Three dense contiguous-range notions
are reported: central (point estimate), inner (conservative simultaneous band
satisfies all criteria throughout), and outer (criteria remain possible; no
exclusion).  Grid central flags are computed directly at the 37 tabulated
points, with zero contradictions against tabulated values.

No scenario satisfies the simultaneous level (`π_total≤0.01643`) and
elasticity (`0≤β≤0.1`) criteria at the central point estimate or throughout a
simultaneous inner span over `Nc=10^8–10^13` (`five_decade_central=False`,
`five_decade_inner=False` for all 15 scenarios).  With corrected elasticity
units and conservative margins, outer-overlap remains possible for all three
permanent rows, `perturb_g014_lam05/lam1`, and all four `sw_g005/0178`
rows at `0.5/1×λ_max`; neutral, W/S-only, `sw_g0014_lam10`,
`sw_g005_lam2`, `sw_g0178_lam2`, and `perturb_g014_lam2` are excluded over
the five-decade range.  Endpoint statuses: neutral, W/S-only,
`sw_g0014_lam10`, `sw_g005_lam2`, `sw_g0178_lam2` are excluded; all permanent
rows, `perturb_g014_lam05/lam1/lam2`, `sw_g005_lam05/lam1`, and
`sw_g0178_lam05/lam1` are unresolved; none is supported.  `perturb_g014_lam1`
is correctly unresolved (endpoint lower bound below cap by `8.263e-4`;
rescaling `8.333e-5` + linearization `1.131e-6` are included).  Central
longest contiguous spans are `0–1.19` dex interior to bands; inner
simultaneous spans are `0`; outer possible spans are `0.10–6.56` dex.
These are model-relative benchmark statements, not empirical claims; the
stronger conditional anchor remains separate.

**Joint range calibration (prediction grid, corrected units).**  The exact
reduced `γ=.014` curve evaluated on all 802 prediction-grid points is the
static reference; 300 noise injections (R128 from committed Stage 5
deviations, B64 bootstrap) give **joint T-and-β dense coverage 1.000**
(marginal 1.000/1.000), inner false positives `0` (`1.000`), outer contains
truth `1.000` (473/473 dense points), and outer endpoint containment `1.000`
(inner endpoint support `0.000`).  Noiseless 37-point CubicSpline has
`min β=1.45e-8` with zero false sign reversals; true contiguous span is
`5.29875` dex (473 dense points, one range).  Actual longest **contiguous**
central span gives bias `−4.705` and RMSE `4.709` dex (mean 8.27 fragmented
ranges); the old first-to-last RMSE `0.350` was a wrong statistic and is
replaced.  The combined interpolation margin (`6.83%` T, `0.743` β) covers
dense curvature between grid points.  Switching-curve calibration uses dense
145-point references: for `sw_g005_lam1` and `sw_g0178_lam1`, interpolation
errors are `6.21%/0.675` and `3.92%/0.220` in T/β; 150 noise injections each
give joint dense coverage **1.000**, inner false positives `0`, and outer
containment `1.000`, demonstrating coverage for switching as well as static
curves.

**Stream disjointness.**  GSL `mt19937` uses low 32 bits of the supplied
seed; the audit therefore checks effective low-32-bit keys, not 64-bit base
seeds.  Stage 5 reserved keys now include convergence seeds 7003 and 8003
(`274,521` keys total).  Stage 6 has `82,688` job keys (601 jobs including
the dense switching references) + `12,000` exact-validation keys = `94,688`
unique keys, zero overlaps with Stage 5 and zero internal duplicates; digest
`e03c4be2bb696cb8c55b0026a1b9e29cfcec1bf0f1cc8c13f27c3dc31d014eeb` in
`stage6_stream_audit.json`.

## Validation, evidence and limitations

* Exact small-population joint-state chains for `M=4` (70 states including
  sign) match the C++ switching simulator for three `(g,λ)` cases with
  `max |z|=2.216` (new disjoint validation seeds); stationary sign mean is zero
  by symmetry within numerical tolerance.  The per-generation flip probability
  is the continuous-time two-state value `(1−e^{−2λ})/2` in both the exact
  chain and C++ (fixing the previous incorrect `1−e^{−λ}`).
* Fast-switching validation is re-enabled and independently checked: at
  `g=0.178, λ=1000 λ_max` the large-census flux-balance quadrature gives
  `0.220851022079` matching independent 50-digit mpmath flux-balance
  quadrature; at `λ=10^6 λ_max` it gives `0.50104771` (approaching fast
  limit `0.50109423`) with no NaN; `10 λ_max` values at `g=.05,.178` match
  independent mpmath to `<2e-6`.  The small-ε split and mpmath t-transform
  branches meet continuously at `ε=1` (and `ε=0.05` bound has positive smooth
  derivative), eliminating the previous discontinuity.
* Event-map positivity, normalization, sign-swap symmetry, exact symbolic
  `LQ` separation residual `0`, slow/fast limits, high-rate flux-balance
  agreement, component-elasticity identity, direct rescaled `lam_sim` rates,
  JSON precision (tiny positive `λ_max` no longer rounded to zero) and
  161-point monotonicity over `10^-4–10^4 λ_max`, full-precision JSON
  serialization (including positive `perturb_g014_lam05` λ), component
  elasticity identity, direct per-`Nc` `lam_sim`, and grid central-flag
  consistency are programmatically asserted; `stage6_validation.json` records
  `all_checks_passed=true`.
* Lean `Stage6Switching` builds locally (2126 jobs): class drift independence
  of sign, G/C-sign symmetry, switching annihilation of sign-independent
  observables, zero sign-average of switching operator, event-wise map
  averaging identity, exact `LQ` sign-average separation, and a symmetric
  marginal correlation witness.  A fresh non-cached Mathlib attempt timed out
  at 240 s at target `1899/2134` (documented; not a theorem failure).
* **Evidence assessment.**  Preference magnitudes (`g=0.014,0.05,0.178`) are
  exploratory: Stage 5 found moderate mismatch-identity/context repair
  differences and opposite DSB/MMR directions in Stahl et al. 2016, but no
  directional within-class transmission estimate of the required persistent
  magnitude; only the W/S `δ=0.178` marker-level calibration is
  evidence-supported.  No empirical estimate exists for an autonomous
  site-wide sign-flip rate `λ`; the required residence times
  `4.9e7–1.7e10` generations (`U/λ≈385–1.34e5` copy events) are far longer
  than typical recombination/generation scales and require coordinated
  temporal persistence of site-specific orientation.  Temporal switching is
  therefore a mathematical sufficiency/exploratory mechanism, and biological
  plausibility is unsupported.  The static low-diversity ceiling and
  monotone limiting boundary are model results; long contiguous
  positive-elasticity spans are not established and the high-census endpoint
  remains unresolved under conservative bands.
