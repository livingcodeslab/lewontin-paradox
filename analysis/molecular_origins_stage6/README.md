# Stage 6 — temporal switching of within-S discrimination

Extends Stage 5 (`b_AT=0`, `b_GC=g σ(t)`, shared symmetric two-state sign flips
rate `λ` per generation; `b[S,W]=0.178`; calibrated `U=7.87e-6`,
`μ=4.608702686559481e-9`, `Ne=0.1Nc`, `M=0.2Nc`).

Key results:
- Exact generator: `LQ=2μ/3−(1/M+8μ/3)Q+4U[gσq_S(x_C−x_G)+2δ((1−p)q_S−pq_W)]`;
  class drift is `2Uδp(1−p)+(2μ/3)(1−2p)`.  Slow limit = static single-S; fast
  homogenization `L_eff=L_WS+(2λ)^{-1}B²+O(λ^{-2})` → W/S-only.  Stationary
  large-M zero-flux density derived analytically; quadrature uses
  endpoint-factored GL (`ε≤1`, n propagated) or direct adaptive density
  quadrature (`ε>1`).
- Persistence boundary: `λ_max=5.864614e-11, 4.448222e-9, 2.044464e-8` for
  g=.014,.05,.178; residences `1.705e10, 2.248e8, 4.891e7` gen; U/λ
  `1.342e5, 1.769e3, 384.9`.  Monotone 161-point scan.  High-rate model matches
  independent mpmath direct integration: g=.178 1000/1e4/1e6 λmax =
  `.22085105/.33394672/.49376865`; g=.05 1e6 `.49833878`; no NaN; flip prob
  `(1−e^{−2λ})/2`; exact M=4 switching and static chains vs C++ max|z|=1.663,
  with switching-vs-static total detection z=7.10–10.95 (three strong cases,
  R2000).  Transient bin mean_Q normalized (max.2446≤.5; integrated bins match
  mean_intQ).
- Empirical finite-M level/derivative uncertainty: paired M_sim vs2M_sim
  convergence ladder five scenarios×six Nc (1e8–1e13), R1024; max absolute
  2|diff|+2SE=5.852e-4, max relative .0353704; neutral relative bias max
  9.9999e-4, derivative2.2048e-3/dex.  Level allowance `A_rel=.0424445`
  applied as ±A_rel·T (`sys_level` per row=A_rel·T_endpoint; target scale
  .00069736).  Derivative allowance is **conditional on the quadratic finite-M
  bias model**: `B_beta=.0227200` (paired bootstrap B256, max component
  .0181760, safety1.25); quadratic fits are imperfect (weighted GOF 84.6/459.0
  on 3 df for the switching curves).  Cubic sensitivity gives
  `B_cubic=.0519739` (>0.05, inner test vacuous; sw_g0178_lam05 outer upper
  bound 5.68125 vs conditional primary 5.52375); neutral-scaled sensitivity
  `B_sens=.0609631` is separate.  All primary simultaneous claims are
  explicitly conditional on the quadratic model, and outer crossings below
  log10Nc=8 are outside derivative calibration.  Permanent g=.178 Nc1e13
  interval covers Jensen .00328450007; current diff −1.27315e-7±1.25188e-8;
  infinite-census linearization/neutral sensitivity remain diagnostics;
  perturb rows primary-unresolved.  Quadratic-conditional noiseless
  exact-beta=.05 power law qualifies inner 446/446 five-decade points;
  noiseless reduced g=.014 gives 446 central but 0 inner and is labelled
  central_pointwise_only, not supported.
- Paired bootstrap preserves H/Q covariance (permanent g178 Nc1.78e8 Q width
  .019483 vs independent .051964 ratio2.67); component identity residual9.2e-12.
  Perturb combined z: direct7.319→combined1.725 at max diff (Nc5.62e7); max
  combined2.840 at Nc1e9.
- Prediction-grid joint calibration (802 points incl exact10^8; smooth weighted
  binned monotone PCHIP switching refs at802; grid span brackets .0225):
  static joint dense coverage1.0 all/five; switching joint coverage1.0/1.0 all
  and five; inner false positives0; outer contains truth1.0; min beta margin
  1.15e-4 (35/36 intervals<.05); combined margins T .005296/β .069250 including
  exact W/S-only + reduced permanent g=.178 + exact reduced p=1 switching
  references (15% safety; p=1 refs reproduce auditor x6.88 errors
  .00062165/.00062462 < updated interval margin .00071831; all exact p=1 dense
  errors x≤9.5 covered; W/S and perm178 checks preserved); true span5.29875
  dex/473 pts; central contiguous RMSE4.709; g=.05 derivative benchmark error
  covered by margin .010695.
- No scenario supports simultaneous level+elasticity over Nc1e8–1e13 at
  central/inner spans.  Statuses: excluded_band_only neutral/ws_only/
  sw_g0014_lam10/sw_g005_lam2/sw_g0178_lam2; possible_overlap permanent3 +
  sw_g005_lam05/1 + sw_g0178_lam05/1; perturb rows
  unresolved_first_order_systematic.  Endpoints excluded only five above; all
  others unresolved; none supported.  `endpoint_qual_prob` is requested-benchmark
  (permanent g=.014 .640625); separate `endpoint_qual_prob_worst_case` uses
  (1+A_rel)T≤cap (0 there).  Span brackets for sw_g005_lam05: primary outer
  5.70375→5.715 (sensitivity outer 5.74875; includes earlier5.69175
  counterexample), central1.1925→1.215, covering 36,001-point re-eval.  Under
  separate neutral-scaled sensitivity the three perturb rows would be
  possible_overlap, versus primary unresolved_first_order_systematic.
  Large-census boundary rows use same n=128 as root with1e-12 tolerance; all
  factor1 rows .01643 and qualify.
- Low32 stream audit: Stage5 reserved274,521; Stage6 144,128 job +12,000
  validation =156,128 unique keys, 661 jobs, zero overlap/duplicates; digest
  2ca6e0bf...; figures regenerate from tables.
- Evidence: preference magnitudes exploratory; no empirical λ; residences
  4.891e7/2.248e8/1.705e10 gen are .225×/1.036×/78.6× 1/μ=2.17e8, so not all
  exceed mutation timescale, but biologically unsupported; temporal switching
  exploratory; benchmark-only vs conditional anchor kept separate.

`reproduce_all.sh` builds simulator, runs spots/direct/transient/dense/
convergence simulations, run.py, checks.py, plot_stage6.R.  Lean local build
2126 jobs; fresh timeout1899/2134 documented.
