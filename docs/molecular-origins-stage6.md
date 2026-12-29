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
`O(1/λ)` homogenization corrections.  Event-wise reverse-complement averaging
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

The limiting diversity is monotone increasing in `λ` over a 241-point
logarithmic scan `[10⁻⁴,10²]×λ_max` (`min dT/dlogλ >0` for all three `g`),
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
curves, bootstrap bands, simultaneous normal bands (`z=3.3993` for 37 `Nc`
and two parameters), and dense linear-interpolation classifications on
`log10 Nc`.  Three range notions are distinguished: central (point estimate),
inner (simultaneous upper/lower bands satisfy all criteria throughout the
span; conservative), and outer (simultaneous bands leave the criteria
possible; no exclusion).  Endpoint classification is `supported`, `excluded`,
or `unresolved`.

No permanent or finite-switching scenario satisfies the simultaneous
level (`π_total≤0.01643`) and elasticity (`0≤β≤0.1`) criteria at the central
point estimate throughout `Nc=10^8–10^13` (nor throughout any simultaneous
inner span): `five_decade_central=False` and `five_decade_inner=False` for
all 15 scenarios.  For several scenarios (`permanent_g014`, `permanent_g050`,
`permanent_g178`, `sw_g005_lam05`, `sw_g005_lam1`, `sw_g0178_lam05`,
`perturb_g014_lam05`) the overlap-possible outer band remains non-excluded
somewhere in that range, so the five-decade failure is an unresolved
band-width limitation for those rows rather than a pointwise exclusion;
neutral, W/S-only, `sw_g005_lam2`, `sw_g0178_lam2`, `sw_g0014_lam10`, and
`perturb_g014_lam1/lam2` are excluded over the five-decade range.  Central
longest qualifying spans are short (`≤1.25` dex) and inner simultaneous spans
are `0` or `<0.5` dex; high-census endpoint qualification probabilities range
from `0` (excluded) to `0.867` (permanent `g=0.05`), with no endpoint marked
supported by simultaneous bands.  These are model-relative benchmark
statements, not empirical claims; the stronger conditional anchor remains
separate (Stage 5 showed it is infeasible for within-class bias at 36/37
points).

**Range-procedure calibration.**  The same derivative/simultaneous-band
procedure was validated against the known Stage 5 reduced `p=1` `γ=0.014`
curve with 400 noise injections (R128 synthetic replicates drawn from
committed Stage 5 relative deviations, B64 inner bootstrap).  Known true
qualifying span is 5.25 dex (22 grid points); 5-point log-log derivative on
the 37-point grid differs from continuous analytic derivative by at most
0.0107 (`RMSE 0.00302`).  Empirical simultaneous-band coverage is `0.9525`
for total diversity and `0.93` for elasticity; conservative inner ranges
contain zero false-positive grid points (`1.000`), and outer possible ranges
contain the true set in `0.98` of injections.  Central raw spans are noisy
(`bias −0.224 dex, RMSE 0.350 dex`), justifying reliance on inner/outer
simultaneous bounds rather than isolated pointwise sign calls.  Disjoint
random streams are recorded in `stage6_stream_manifest.tsv` (311 jobs, 311
unique seeds; Stage 6 direct/transient/spot scans do not reuse each other's
streams).

## Validation, evidence and limitations

* Exact small-population joint-state chains for `M=4` (70 states including
  sign) match the C++ switching simulator for three `(g,λ)` cases with
  `max |z|=1.69`; stationary sign mean is zero by symmetry within numerical
  tolerance.
* Event-map positivity, normalization, sign-swap symmetry, exact symbolic
  `LQ` separation residual `0`, slow/fast limits and 241-point monotonicity
  are programmatically asserted; `stage6_validation.json` records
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
