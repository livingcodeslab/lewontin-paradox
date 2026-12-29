# Stage 6 — Temporal switching of within-S discrimination and persistence bounds

## Model and exact generator

Stage 6 extends the audited Stage 5 focal four-nucleotide model on
`research/plateau-dialectic-2026-12` without changing `U=7.87e-6`,
`μ=4.608702686559481e-9`, `Ne=0.1Nc` or `M=0.2Nc`.  Ordered donor/recipient
copying has antisymmetric `q(a,r)=1/2+b_ar`, `b[S,W]=0.178`, `b_AT=0`, and
`b_GC=gσ(t)`, where all copies at a site share a symmetric two-state Markov
sign flipping at rate `λ` per generation without relabelling alleles; `g,λ`
are independent of `Nc`.

The exact joint diffusion generator on frequencies `x=(x_A,x_T,x_G,x_C)` and
sign `σ∈{+1,−1}` is

\[
L_\sigma f=\sum_i\left[u(M_i(x,\sigma)-x_i)+\frac{\mu}{3}(1-4x_i)\right]\partial_i f
+\frac{1}{2M}\sum_{ij}x_i(\delta_{ij}-x_j)\partial_{ij}f
+\lambda[f(x,-\sigma)-f(x,\sigma)],
\quad M_i=x_i(1+2(B_σx)_i).
\]

The S-class `p=x_G+x_C` is autonomous: its drift is
`2Uδp(1−p)+(2μ/3)(1−2p)` (copying plus mutation) with variance `p(1−p)/M`;
hence `π_ch` is identical to Stage 4/5 W/S-only for every `g,λ`.  For
`Q=2(x_Ax_T+x_Gx_C)` the exact generator separates as

\[
LQ=\frac{2\mu}{3}-\left(\frac1M+\frac{8\mu}{3}\right)Q
+4U\left[g\sigma q_S(x_C-x_G)+2\delta((1-p)q_S-pq_W)\right].
\]

The switching term cancels on sign-independent `Q`; the sign enters only
through `E[σq_S(x_C−x_G)]`.  Stationarity therefore gives

\[
\left(\frac1M+\frac{8\mu}{3}\right)E[Q]
=\frac{2\mu}{3}+4U\left[gE[\sigma q_S(x_C-x_G)]
+2\delta E((1-p)q_S-pq_W)\right],
\]

without assuming that averaging preference commutes with population dynamics.
Formal identities and a symmetric-marginal correlation witness are in
`lean/src/LewontinParadox/Stage6Switching.lean`.

## Slow/fast limits and stationary flux solution

Let the sign-dependent within-class drift term be written as `L_λ=L_WS+σB+λT`,
where `T f(σ)=f(−σ)−f(σ)` has odd eigenvalue `−2λ`.  **Slow limit `λ→0`:**
the joint process has two invariant branches; symmetry `G↔C` maps the `σ=+1`
stationary law to `σ=−1`, and `Q` is `G↔C` invariant, so equal-weight slow
stationarity recovers Stage 5 static `single_S` (`0.01593855`, `0.00607785`,
`0.00328450` for `g=.014,.05,.178`).  **Fast limit `λ→∞`:** writing a smooth
sign-independent test function as `u=g_0(x)+σh(x)` and choosing
`h=B g_0/(2λ)+O(λ^{-2})` yields the homogenized generator
`L_eff=L_WS+(2λ)^{-1}B^2+O(λ^{-2})`; hence the leading fast limit is the
W/S-only generator `L_WS` (total limit `0.50109423`), with explicit `O(1/λ)`
non-averaging corrections.  Event-wise reverse-complement averaging sets the
within-class copying map to zero exactly; permanent opposite-sign site
mixtures preserve within-site static `Q(g)`.  Neither equals finite-`λ`
switching.

**Large-census limit (`M→∞`).**  Here `p→p*=0.9989045661`, `v=x_G/p` obeys
`dv/dt=F_σ(v)=2Ugσp*v(1−v)+(μ/(3p*))(1−2v)` (`a=2Ugp*`, `c=μ/(3p*)`).
Write `F_+(v)=av(1−v)+c(1−2v)`, `F_−(v)=−av(1−v)+c(1−2v)`; `F_+` has roots
`r_1<0<r_2<1`, the support is `[1−r_2,r_2]`.  The two-state forward equations
give zero total flux at the endpoints, so with `y=F_+ρ_+=−F_−ρ_−`,

\[
y'=-\lambda\left(\frac1{F_+}+\frac1{F_-}\right)y,\qquad
y=C\exp\!\left[-\lambda\int\!\left(\frac1{F_+}+\frac1{F_-}\right)dv\right],
\quad \rho=\rho_++\rho_-=y\left(\frac1{F_+}-\frac1{F_-}\right).
\]

For `ε=λ/(a(r_2−r_1))≤1` the endpoint-factored density is integrated with
Gauss-Legendre quadrature (`n` propagated, default 512); for `ε>1` the scaled
density is integrated directly with adaptive quadrature.  The limiting
`π_total^lim=0.01643` boundary is:

| g | λ_max (gen⁻¹) | residence 1/λ_max (gen) | U/λ_max | slow limit | fast limit |
|---:|---:|---:|---:|---:|---:|
| 0.014 | 5.864614e-11 | 1.70514e10 | 1.34195e5 | 0.0159385 | 0.5010942 |
| 0.050 | 4.448222e-9 | 2.24809e8 | 1.76925e3 | 0.00607785 | 0.5010942 |
| 0.178 | 2.044464e-8 | 4.89126e7 | 384.942 | 0.00328450 | 0.5010942 |

At the estimated boundary, `stage6_large_census_curve.tsv` evaluates
`λ_max` with the same quadrature `n=128` used for the root and marks
`limit_ok` against `π_total≤0.0164300000001` (numerical root tolerance
`1e-12`); all three `λ_factor=1` rows display `π_total_lim=0.01643` and
qualify; only the `λ_factor=0.5` and `2` rows use `n=256` for the linearization comparison, while all other off-boundary rows retain `n=128` (n128 vs n256 root differences remain ≤5.7e-7 relative).  Limiting diversity is
monotone over a 161-point scan `[1e-4,1e4]×λ_max`
(`min dT/dlogλ>0` all `g`), with no non-monotone pocket.  Refinement is active
(`n=128` vs `256` changes roots by `3.9e-9`, `2.9e-8`, `5.7e-7` relative).
Independent 50-digit mpmath direct density quadrature gives `g=0.178` at
`1000,10^4,10^6 λ_max` = `0.22085105, 0.33394672, 0.49376865`; `g=0.05` at
`10^6 λ_max` = `0.49833878`; at `10 λ_max` `0.07396909`/`0.07625555` agree
with independent integration to `<2e-7`; the fast limit is `0.50109423`.
Method boundaries at `ε=.05` and `ε=1` are smooth and positive.  Continuous-time
two-state flip probability is `(1−e^{−2λ})/2`.

## Finite-population predictions and uncertainty

Static/permanent controls reuse audited Stage 5 R256 tables; Stage 6 R512 spots
recover them (`max|z|=1.61`).  Direct four-state WF runs (R128) cover
`λ=0.5,1,2×λ_max` for `g=.05,.178` and `10×λ_max` for `g=.014` (≥20 flips);
`g=.014` brackets use first-order transient perturbation (R128) with paired
static bootstrap.  At `10×λ_max` for `g=.014`, first-order vs direct discrepancy
is `4.98%` at `Nc=5.62e7` (`0.6%` at `1e13`); those brackets are explicitly
first-order and primary-unresolved for finite-M linearization systematic.

**Paired covariance and combined perturb z.**  Total, H and Q use the same
paired bootstrap indices.  For permanent `g=.178` at `Nc≈1.78e8`, the published
Q-elasticity interval width is `0.019483` (matching paired recomputation and
2.67× narrower than an independent-H bootstrap `0.051964`); component identity
`β_T=(π_H/π_T)β_H+(π_Q/π_T)β_Q` holds to `9.2e-12`.  Perturbation validation
uses combined prediction + direct uncertainty: at the maximum absolute
discrepancy (`Nc=5.62e7`, `9.09e-4`), direct-only `z=7.319` becomes `1.725`
(`se_combined=5.27e-4`); maximum combined `z` is `2.840` at `Nc=1e9`.

**Derivative-aware finite-M approximation allowance.**  Paired `M_sim` vs
`2M_sim` convergence runs (halved rates, doubled trajectory length, R1024;
7 scenario/Nc points: permanent g178 at1e8/1e13, g050 at1e8, sw_g005_lam1 and
sw_g0178_lam1 at1e8/1e13) give `stage6_convergence.tsv`.  The largest absolute
`2|base−double|+2SE` is `4.316e-4`, or relative `0.0294876` at `sw_g005_lam1`,
`Nc=1e8`.  An independent neutral analytic discrete-WF rescaling diagnostic
has maximum relative bias `9.9999e-4` (absolute max `7.95e-5`) and maximum
relative derivative `2.2048e-3` per `log10 Nc`.  We therefore use relative
level allowance
`A_rel=max(1.05×9.9999e-4, 1.2×0.0294876)=0.0353851`, applied as `±A_rel·T`
in every simultaneous band, and derivative-aware elasticity allowance
`B_beta=1.5(A_rel/9.9999e-4)×(2.2048e-3/ln10)=0.0508236`, applied as
`±B_beta` in every `β` band.  The absolute level scale is `A_rel×target =
5.81e-4`; per-row `sys_level=A_rel·T(1e13)` is recorded (`4.10e-4` to
`2.65e-2` for the retained rows).  This covers the permanent g178 inspection:
at `Nc=1e13` base `.0032847159`, double `.0032846094`
(`diff −1.0646e-7±1.25e-8`), and the published interval includes the Jensen
upper target `.00328450007`.  In particular the derivative allowance expands
the `sw_g005_lam05` outer span to `5.72625` (upper bracket `5.7375`), so the
auditor's smooth finite-M counterexample (`5.69175`) now lies inside the
reported uncertainty interval.  Infinite-census linearization
(`2.83e-7/1.13e-6/4.51e-6`) and neutral-rescale sensitivity remain diagnostic
columns only; perturb rows are primary-unresolved because finite-M
linearization is unbounded.

Cancellation controls: event-wise averaging = W/S-only; permanent opposite-sign
mixture = static `Q(g)`; temporal finite-`λ` switching differs from both.

## Qualifying ranges, continuous-grid allowances and calibration

`stage6_predictions.tsv`/`stage6_qualifying_ranges.tsv` report paired-bootstrap
bands, `β_H/β_Q` component bands, and contiguous dense-mask ranges on **802**
`log10 Nc` points including exact `10^8` and `10^13`.  Elasticities use
log-log units `β=(1/T)dT/dlog10Nc / ln10` (power-law test returns `0.050000`
within `2.2e-7`).  Simultaneous bands use `z=4.5890` with MC + interpolation + relative finite-M
level allowance `A_rel·T` (and `±B_beta` in `β`); grid flags match tabulated
values (zero contradictions).  Each contiguous range carries continuous
crossing brackets: observed grid span `span_lower_bound`, and
`span_upper_bound = span + neighbor gaps ≤ span+0.0225` (`2×` max grid step
`0.01125`); these brackets control grid-resolution uncertainty on top of the
finite-M and interpolation allowances already included in the masks.  For
`sw_g005_lam05`, outer span `5.72625` has upper bracket `5.7375` and central
`1.1925` has upper bracket `1.215`, covering the 36,001-point re-evaluation
(`5.72625`/`1.209`) and the derivative-sensitivity counterexample (`5.69175`).

No scenario supports simultaneous level (`π_total≤0.01643`) and elasticity
(`0≤β≤0.1`) over `Nc=10^8–10^13` at central or inner spans.  `five_decade_status`
is `excluded_band_only` for neutral, W/S-only, `sw_g0014_lam10`,
`sw_g005_lam2`, `sw_g0178_lam2`; `possible_overlap` for all three permanent
rows and `sw_g005_lam05/1`, `sw_g0178_lam05/1`; and
`unresolved_first_order_systematic` for all `perturb_g014_*`.  Endpoints are
excluded only for the five `excluded_band_only` rows, unresolved for all other
rows, and none supported.  `endpoint_qual_prob` is evaluated against the
requested benchmark `π_total≤0.01643` with `0≤β≤0.1`; a separate worst-case
statistic `endpoint_qual_prob_worst_case` additionally requires
`(1+A_rel)T≤0.01643` (for example permanent g=.014 is `0.640625` benchmark
versus `0` worst-case; several low-diversity rows remain unchanged).  Inner
simultaneous spans are `0` throughout because sampling bands are wide, not
because interpolation margins forbid containment (min β margin `1.35e-5`;
35/36 intervals `<0.05`); central contiguous spans are `0–1.19` dex; outer
possible spans are `0.02–6.51` dex (upper brackets add up to `0.0225`).

**Calibration on the 802-point prediction grid.**  Static reduced truth has
473 qualifying dense points and one contiguous span `5.29875` dex; noiseless
g=.014 CubicSpline has `min β=1.45e-8` and zero false sign reversals.  The
known g=.05 noiseless benchmark exposes the grid-resolution limit: at
`Nc=1e8` the 37-grid spline derivative is `−8.20e-6` vs analytic `+9.85e-5`
(two false-negative grid points, min `−6.9e-4`), but the absolute error
`1.07e-4` is well within the intervalwise interpolation margin `0.010695`
(covered=True) and simultaneous bands.  Smooth weighted-binned monotone PCHIP
switching references (`sw_g005_lam1`, `sw_g0178_lam1`) are evaluated and
published at all 802 points (`stage6_switching_reference_curves.tsv`).
Combined margins (static + switching + exact W/S-only and reduced permanent
g=.178 reference curves, 15% safety) are max T `.005296`, β `.069225`.  The
known-curve checks resolve the auditor's cases: W/S-only `log10 Nc=8.545`
β error `.00070833` lies inside the final β margin `.00081458`, and at
`8.62375` relative T error `.00013235` lies inside the T margin `.00015220`;
all 802-point W/S-only errors (β max `.060188`) and permanent g=.178 reduced
errors (β max `.060155`) lie inside intervalwise margins.  Static 300 noise
injections give joint T+β dense coverage `1.000` all/five-decade; switching
150 each give joint coverage `1.000/1.000` all and five-decade; inner false
positives `0`; outer contains truth `1.000`; central longest-span bias `−4.705`,
RMSE `4.709` dex (mean 8.27 ranges), replacing the erroneous first-to-last
`0.350` statistic.

**Stream audit.**  Effective low-32-bit GSL keys: Stage 5 reserved `274,521`
(including convergence seeds 7003/8003); Stage 6 `97,024` job keys (615 jobs
including dense and convergence scans) + `12,000` exact-validation keys =
`109,024` unique keys, zero overlaps/duplicates; digest
`ba4e0b10459bdcba0ddabc45a052c3fa9b1cc85b0ea44360e259438957dc09f5` in
`stage6_stream_audit.json`.

## Validation, evidence and limitations

* Exact M=4 70-state chains vs C++: `max|z|=2.216`; stationary sign mean zero;
  exact symbolic `LQ` residual 0.  High-rate/slow limits and boundary
  continuity are asserted; checks pass with `all_checks_passed=true`.
* Lean `Stage6Switching` builds locally (2126 jobs); fresh non-cached 240 s
  attempt timed out at target `1899/2134` (documented environment limit).
* **Evidence assessment.**  Preference magnitudes `g=.014,.05,.178` are
  exploratory: Stage 5 evidence shows moderate mismatch-identity/context repair
  differences and opposing DSB/MMR effects (Stahl et al. 2016), but no
  directional within-class transmission estimate of the required persistence;
  only W/S `δ=.178` marker-level calibration is evidence-supported.  No empirical
  estimate of `λ` exists; required residence `4.9e7–1.7e10` generations
  (`U/λ≈385–1.34e5` copying units) is biologically unsupported.  Temporal
  switching is exploratory; static low-ceiling and monotone large-census
  boundary are model results; long contiguous positive-elasticity spans remain
  unestablished; benchmark-only requirements remain separate from conditional
  anchors.
