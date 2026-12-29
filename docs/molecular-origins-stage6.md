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
`O(1/λ)` homogenization corrections.  High-λ quadrature is computed by direct
flux-balance integration (not the small-ε endpoint split), verified against
an independent mpmath quadrature at `1000 λ_max` and numerically approaching
the W/S-only limit at `10^6 λ_max`.  Event-wise reverse-complement averaging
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
curves, bootstrap bands, component elasticities `β_H`, `β_Q` and their bands,
simultaneous normal bands (`z=3.7392`, a 10% safety-inflated 37-point/two-
parameter Bonferroni value calibrated for dense interpolation coverage), and
**contiguous** dense-mask classifications evaluated on 801 `log10 Nc` points
using CubicSpline interpolation of raw total/H/Q diversity.  The elasticity
identity `β_T=(π_H/π_T)β_H+(π_Q/π_T)β_Q` is preserved to `1.7e-11` because
CubicSpline is linear in the interpolated component values.  Level bounds
add the Stage 5 deterministic rescaling systematic (`9.949e-7` total-diversity
units, derived from the `1.02738e-6` gamma-root shift times
`|dT_slow/dγ|`); perturbed rows additionally add the exact reduced
linearization absolute margin (`2.827e-7`, `1.131e-6`, `4.514e-6` at
`0.5,1,2 λ_max`).  Per-interval interpolation error margins calibrated on
the known reduced curve (max `0.44%` in total and up to `1.44` in elasticity
near the steep transition; smaller at high census) are included in all
simultaneous bands.  Three dense contiguous-range notions are distinguished:
central (point estimate), inner (conservative simultaneous band satisfies all
criteria throughout), and outer (simultaneous bands leave the criteria
possible; no exclusion).  Endpoint classification is `supported`, `excluded`,
or `unresolved`.

No permanent or finite-switching scenario satisfies the simultaneous level
(`π_total≤0.01643`) and elasticity (`0≤β≤0.1`) criteria at the central point
estimate throughout `Nc=10^8–10^13` (nor throughout any simultaneous inner
span): `five_decade_central=False` and `five_decade_inner=False` for all 15
scenarios.  Outer-overlap remains possible for `permanent_g014/g050/g178`,
`perturb_g014_lam05/lam1`, `sw_g005_lam05`, and `sw_g0178_lam05`; the
five-decade range is excluded in the conservative bands for neutral,
W/S-only, `sw_g0014_lam10`, `sw_g005_lam1/lam2`, `sw_g0178_lam1/lam2`, and
`perturb_g014_lam2`.  Thus the five-decade failure is pointwise for the
excluded rows and an unresolved band-width limitation for the overlap rows.
Central longest qualifying contiguous spans are `0–1.24` dex interior to
the conservative bands; inner simultaneous spans are `0` (no conservative
inner span reaches any positive length because of the steep transition and
interpolation margin); outer possible longest spans are `0.02–6.74` dex.
High-census endpoint statuses: permanent and `perturb_g014_lam05/lam1`,
`sw_g005_lam05/lam1`, `sw_g0178_lam05/lam1` are unresolved; neutral,
W/S-only, `sw_g0014_lam10`, `sw_g005_lam2`, `sw_g0178_lam2` and
`perturb_g014_lam2` are excluded; no endpoint is supported by simultaneous
bands.  Crucially, `perturb_g014_lam1` was previously excluded by only
`5.5e-7`; with combined bootstrap SE, the `1.131e-6` linearization margin and
`9.949e-7` rescaling margin its lower endpoint bound is now below the cap
(margin below cap `1.735e-6`) and it is correctly `unresolved`.  These are
model-relative benchmark statements, not empirical claims; the stronger
conditional anchor remains separate.

**Range-procedure calibration (corrected actual contiguous statistic).**
The same dense CubicSpline contiguous-range procedure was validated against
the known Stage 5 reduced `p=1` `γ=0.014` curve with 400 noise injections
(R128 synthetic replicates from committed Stage 5 relative deviations, B64
bootstrap, dense truth at 145 `log10 Nc` points).  The true qualifying set is
one contiguous range of 5.25 dex (85 dense points).  The noiseless 37-point
reconstruction has `min β=3.34e-8` and zero false-negative derivative signs
(the old 5-point derivative max error `0.0107` and false reversal near the
steep transition are retained only as a legacy diagnostic); interpolation
errors are `0.44%` relative in total diversity and `1.44` absolute in `β`
near the steep transition.  Dense empirical simultaneous-band coverage is
`0.9575` for total diversity and `0.970` for elasticity; conservative inner
ranges have exactly zero false-positive dense points (`1.000`), and outer
possible ranges contain the true set in `0.9875` of injections (mean 84.98
of 85 dense true points; outer endpoint containment `1.000`; inner endpoint
support `0.000`, reflecting conservative widths).  Using the actual longest
**contiguous** central span gives `bias −4.730 dex, RMSE 4.733 dex` (mean
8.44 fragmented central ranges), replacing the previously erroneous
first-to-last span RMSE `0.350`; raw pointwise central ranges are therefore
explicitly classified as noise-fragmented diagnostics and conclusions rely
on the calibrated inner/outer simultaneous contiguous ranges, not isolated
pointwise sign calls or interpolation of pointwise confidence bands alone.
Random-stream disjointness is checked at the effective **low-32-bit GSL
seed** level: 273,497 Stage 5 reserved keys, 45,568 Stage 6 job keys and
12,000 exact-validation keys are pairwise disjoint (57,568 unique Stage 6
keys, zero overlaps/duplicates; digest in `stage6_stream_audit.json`), and
validation seeds are allocated to avoid collisions (fixing the previously
unchecked 32-bit collision between `static_like` replicate 2941 and Stage 5
`gamma_0500` replicate 142).

## Validation, evidence and limitations

* Exact small-population joint-state chains for `M=4` (70 states including
  sign) match the C++ switching simulator for three `(g,λ)` cases with
  `max |z|=2.22` (new disjoint validation seeds); stationary sign mean is zero
  by symmetry within numerical tolerance.  The per-generation flip probability
  is the continuous-time two-state value `(1−e^{−2λ})/2` in both the exact
  chain and C++ (fixing the previous incorrect `1−e^{−λ}`).
* Fast-switching validation is re-enabled and independently checked: at
  `g=0.178, λ=1000 λ_max` the large-census flux-balance quadrature gives
  `0.220851049590` matching independent 50-digit mpmath flux-balance
  quadrature to `1.2e-16`; at `λ=10^6 λ_max` it gives `0.49376865`
  (approaching fast limit `0.50109423`) with no NaN.  Direct integration is
  used whenever `ε=λ/(a(r_2−r_1))>0.05`, fixing the endpoint-splitting
  quadrature failure at high switching rates.
* Event-map positivity, normalization, sign-swap symmetry, exact symbolic
  `LQ` separation residual `0`, slow/fast limits, high-rate flux-balance
  agreement, component-elasticity identity, direct rescaled `lam_sim` rates,
  JSON precision (tiny positive `λ_max` no longer rounded to zero) and
  161-point monotonicity over `10^-4–10^4 λ_max` are programmatically asserted;
  `stage6_validation.json` records `all_checks_passed=true`.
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
