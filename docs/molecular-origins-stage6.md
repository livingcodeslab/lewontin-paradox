# Stage 6 — Temporal switching of within-S discrimination and persistence bounds

## Scope and model

Stage 6 extends the audited Stage 5 four-nucleotide focal copying model on
`research/plateau-dialectic-2026-12` without changing the calibrated
copying-event budget `U=7.87e-6`, mutation `μ=4.608702686559481e-9`,
`Ne=0.1Nc` or `M=0.2Nc`.  Ordered donor/recipient copying has antisymmetric
`q(a,r)=1/2+b_ar`, `b[S,W]=0.178`, `b_AT=0`, and `b_GC=gσ(t)`.  All copies
at a site share a symmetric two-state Markov sign `σ(t)∈{+1,−1}` flipping at
rate `λ` per generation without relabelling alleles; `g` and `λ` are
independent of `Nc`.

The exact joint diffusion generator on `(x,σ)` is

\[
L_\sigma f=\sum_i\left[u(M_i(x,\sigma)-x_i)+\frac{\mu}{3}(1-4x_i)\right]\partial_i f
+\frac{1}{2M}\sum_{ij}x_i(\delta_{ij}-x_j)\partial_{ij}f
+\lambda[f(x,-\sigma)-f(x,\sigma)],
\]

with `M_i=x_i(1+2(B_σx)_i)`.  The S-class `p=x_G+x_C` has autonomous drift
`2Uδp(1−p)` independent of `g,λ`; hence `π_ch` is identical to Stage 4/5
W/S-only for every `g,λ`.  For `Q=2(x_Ax_T+x_Gx_C)` the exact separation is

\[
LQ=\frac{2\mu}{3}-\left(\frac1M+\frac{8\mu}{3}\right)Q
+4U\left[g\sigma q_S(x_C-x_G)+2\delta((1-p)q_S-pq_W)\right].
\]

Switching cancels identically on sign-independent `Q`; the sign enters only
through `E[σq_S(x_C−x_G)]`.  Thus stationarity gives

\[
\left(\frac1M+\frac{8\mu}{3}\right)E[Q]
=\frac{2\mu}{3}+4U\left[gE[\sigma q_S(x_C-x_G)]
+2\delta E[(1-p)q_S-pq_W]\right],
\]

without assuming averaging preference commutes with population dynamics.
Formal identities and a symmetric-marginal correlation witness are in
`lean/src/LewontinParadox/Stage6Switching.lean`.

## Limits and persistence boundary

**Slow and fast limits.** `λ→0` recovers the Stage 5 permanent `single_S`
diversity (`0.01593855`, `0.00607785`, `0.00328450` for `g=.014,.05,.178`);
`λ→∞` approaches the W/S-only limit `0.50109423` with `O(1/λ)` corrections.
Event-wise reverse-complement averaging sets within-class bias to zero and
equals W/S-only exactly; permanent opposite-sign site mixtures preserve
within-site static `Q(g)`.  Neither is identical to finite-`λ` switching.

**Large-census limit (`M→∞`).**  Here `p→p*=0.9989045661` and the within-S
frequency `v` obeys the telegraph-driven ODE
`dv/dt=2Ugσ p*v(1−v)+(μ/(3p*))(1−2v)`.  The exact two-state zero-flux density
is integrated with endpoint-factored Gauss-Legendre quadrature for
`ε=λ/(a(r2−r1))≤1` and with direct scaled-density adaptive quadrature for
`ε>1`; `n` is propagated rather than hardcoded.  The limiting boundary
`π_total^lim=0.01643` is:

| g | λ_max (gen⁻¹) | residence 1/λ_max (generations) | U/λ_max (copying units) | slow limit | fast limit |
|---:|---:|---:|---:|---:|---:|
| 0.014 | 5.864614e-11 | 1.70514e10 | 1.34195e5 | 0.0159385 | 0.5010942 |
| 0.050 | 4.448222e-9 | 2.24809e8 | 1.76925e3 | 0.00607785 | 0.5010942 |
| 0.178 | 2.044464e-8 | 4.89126e7 | 384.942 | 0.00328450 | 0.5010942 |

Limiting diversity is monotone increasing across a 161-point scan
`[10⁻⁴,10⁴]×λ_max` (`min dT/dlogλ > 0` for all `g`); no non-monotone pocket
was found.  Advertised quadrature refinement is active: `n=128` vs `n=256`
changes the roots by `3.9e-9`, `2.9e-8`, `5.7e-7` relative.  High-rate
validation matches independent 50-digit mpmath direct-density quadrature:
`g=0.178` at `1000,10⁴,10⁶ λ_max` gives `0.22085105`, `0.33394672`,
`0.49376865`; `g=0.05` at `10⁶ λ_max` gives `0.49833878`; at `10 λ_max`
values `0.07396909` (`g=.05`) and `0.07625555` (`g=.178`) agree with
independent integration to `<2e-7`.  No discontinuity remains at the
`ε=.05`/`ε=1` method boundaries (positive smooth derivative).  The continuous-time
two-state flip probability is `(1−e^{−2λ})/2`, not `1−e^{−λ}`.

## Finite-population predictions and controls

Static/permanent controls reuse the audited Stage 5 R256 replicate tables;
Stage 6 R512 spot runs recover them (`max|z|=1.61`).  Stage 6 full
four-state WF runs cover direct switching at `0.5,1,2×λ_max` for
`g=.05,.178` and `10×λ_max` for `g=.014` (R128, ≥20 flips), plus first-order
transient perturbation for `g=.014` at `0.5,1,2×λ_max` (R128 transient +
paired static bootstrap).  Dense 145-point switching references for
`sw_g005_lam1` and `sw_g0178_lam1` are additionally used only to calibrate
interpolation/range uncertainty.

At `10×λ_max` for `g=.014`, first-order vs direct discrepancy is
`max|rel diff|=4.98%` at `Nc=5.62e7` (`0.6%` at `1e13`).  Direct brackets for
`g=.014` at `0.5–2×λ_max` are not run (would need 10–50× longer trajectories),
so those rows are explicitly first-order and marked unresolved for finite-M
linearization systematic.  Bootstrap resampling is paired: total, H and Q use
the same replicate indices, preserving covariance.  For permanent `g=.178`
at `Nc≈1.78e8`, the published Q-elasticity interval width is `0.01948`,
matching a direct paired-bootstrap recomputation and 2.67× narrower than an
independent-H bootstrap width `0.05196`.  Component elasticities obey
`β_T=(π_H/π_T)β_H+(π_Q/π_T)β_Q` to `9.2e-12`.

Perturbation validation now uses combined uncertainty: at the maximum
absolute discrepancy (`Nc=5.62e7`, `abs diff=9.09e-4`), the direct-only
z-statistic `7.32` becomes `1.72` with perturb-prediction + direct MC
uncertainty (`se_combined=5.27e-4`); the maximum combined uncertainty z over
the grid is `2.84` (at `Nc=1e9`).  Infinite-census linearization error and
neutral discrete-WF rescaling bias are reported only as diagnostic
sensitivities (`linearization` 2.83e-7/1.13e-6/4.51e-6; neutral rescaling
sensitivity `8.333e-5` =1.05×7.936e-5) and are **not** used as finite-M
bounds in simultaneous bands or primary exclusions.  Perturb rows are
therefore primary-`unresolved`; raw band-only status is retained separately.

Cancellation controls remain distinct: event-wise averaging = W/S-only;
permanent opposite-sign mixture = static `Q(g)`; temporal switching differs
from both.

## Qualifying ranges and five-decade test

`stage6_predictions.tsv` and `stage6_qualifying_ranges.tsv` report curves,
paired-bootstrap bands, component `β_H/β_Q` bands, and contiguous dense-mask
classifications on **802** `log10 Nc` points including exact `10^8` and
`10^13`.  Elasticities use correct log-log units
`β=(1/T)dT/dlog10Nc / ln10` (power-law `T=Nc^0.05` test returns `0.050000`
within `2.2e-7`).  Simultaneous bands use `z=4.5890` (1.35× 37-point
two-parameter Bonferroni) with only MC and interpolation margins; grid flags
are computed directly at tabulated points (zero contradictions).

No scenario satisfies simultaneous level (`π_total≤0.01643`) and elasticity
(`0≤β≤0.1`) throughout `Nc=10^8–10^13` at central point estimates or
simultaneous-inner spans (`five_decade_central=False`,
`five_decade_inner=False` for all 15).  `five_decade_status` distinguishes:
* `excluded_band_only`: neutral, W/S-only, `sw_g0014_lam10`,
  `sw_g005_lam2`, `sw_g0178_lam2`;
* `possible_overlap`: all three permanent rows, `sw_g005_lam05/lam1`,
  `sw_g0178_lam05/lam1`;
* `unresolved_first_order_systematic`: all `perturb_g014_*` rows (raw
  band-only status cannot establish finite-M exclusion).

Endpoint statuses: excluded for neutral, W/S-only, `sw_g0014_lam10`,
`sw_g005_lam2`, `sw_g0178_lam2`; unresolved for all permanent and remaining
switching/perturb rows; none supported.  Central longest contiguous spans are
`0–1.19` dex; inner simultaneous spans are `0` (sampling uncertainty; not
forced by the interpolation margins); outer possible spans are `0.02–6.49`
dex.

**Range calibration on the actual 802-point prediction grid.**  Static
reduced truth has 473 qualifying dense points and one contiguous span of
`5.29875` dex.  Noiseless 37-point CubicSpline has `min β=1.45e-8` and zero
false negative derivative signs.  Switching references are smooth weighted
binned monotone PCHIP fits to dense 145-point simulations, evaluated on all
802 points and published in `stage6_switching_reference_curves.tsv`.
Intervalwise margins (15% safety) over static + two switching references have
combined maxima T `0.53%` and β `0.0692`; the smallest β margin is
`1.35e-5` and 35/36 intervals have margin `<0.05`, so inner containment is
not mathematically excluded.  With 300 static noise injections (R128, B64),
joint T+β dense coverage is `1.000` all and five-decade; 150 injections each
on the switching references give joint dense coverage `0.960`/`0.973` all
and `0.980`/`0.980` over five decades; inner false positives are `0`; outer
contains truth `1.000` static and `0.987`/`1.000` switching.  Actual longest
contiguous central-span bias is `−4.705` dex and RMSE `4.709` dex (mean 8.27
fragmented ranges), replacing the erroneous first-to-last `0.350` statistic.
Switching interpolation errors are T `0.43%/0.41%`, β `0.0568/0.0551` for
`sw_g005_lam1`/`sw_g0178_lam1`.

**Stream audit.**  Effective low-32-bit GSL keys: 274,521 Stage 5 reserved
keys (now including convergence seeds 7003 and 8003), 82,688 Stage 6 job keys
(601 jobs including dense scanning) + 12,000 exact-validation keys = 94,688
unique Stage 6 keys, zero overlaps/duplicates; digest
`e03c4be2bb696cb8c55b0026a1b9e29cfcec1bf0f1cc8c13f27c3dc31d014eeb` in
`stage6_stream_audit.json`.

## Validation, evidence and limitations

* Exact M=4 70-state joint chains match C++ for three `(g,λ)` cases
  (`max|z|=2.216`, disjoint validation seeds); stationary sign mean zero;
  symbolic `LQ` residual 0; model continuity/high-rate independent checks pass.
* Main predictions satisfy `π=H+Q`, band/monotonicity checks, full-precision
  JSON (positive tiny `λ` preserved), direct per-`Nc` `lam_sim` identity, and
  component identity.  `stage6_validation.json` records
  `all_checks_passed=true`.
* Lean `Stage6Switching` builds locally (2126 jobs); fresh non-cached attempt
  timed out at 240 s target `1899/2134` documented (environment limit, not a
  theorem failure).
* **Evidence assessment.**  Preference magnitudes `g=.014,.05,.178` are
  exploratory: Stage 5 found moderate mismatch-identity/context repair
  differences and opposing DSB/MMR directions (Stahl et al. 2016), but no
  directional within-class transmission estimate of the required persistence;
  only W/S `δ=.178` marker-level calibration is evidence-supported.  No
  empirical estimate exists for an autonomous site-wide sign-flip rate `λ`;
  required residence `4.9e7–1.7e10` generations (`U/λ≈385–1.34e5` copying
  units) is biologically unsupported.  Temporal switching is exploratory;
  static low-ceiling and monotone limiting boundary are model results; long
  contiguous positive-elasticity spans are not established, and benchmark-only
  requirements remain separate from the conditional anchor.
