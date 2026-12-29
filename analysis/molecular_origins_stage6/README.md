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
  `(1−e^{−2λ})/2`; exact M=4 chain max|z|=2.216.
- Derivative-aware finite-M allowance: paired M_sim vs 2M_sim convergence
  (7 points, R1024; max absolute 2|diff|+2SE=4.316e-4, max relative
  .0294876; neutral relative bias max9.9999e-4, derivative2.2048e-3/dex).
  Relative level allowance `A_rel=.0353851` applied as ±A_rel·T and elasticity
  allowance `B_beta=.0508236` applied as ±B_beta in all bands (`sys_level` per
  row=A_rel·T_endpoint; absolute scale .000581 at target).  Permanent g=.178
  Nc1e13 interval covers Jensen target .00328450007; convergence diff
  −1.0646e-7±1.25e-8.  Infinite-census linearization/neutral sensitivity are
  diagnostics only; perturb rows primary-unresolved.
- Paired bootstrap preserves H/Q covariance (permanent g178 Nc1.78e8 Q width
  .019483 vs independent .051964 ratio2.67); component identity residual9.2e-12.
  Perturb combined z: direct7.319→combined1.725 at max diff (Nc5.62e7); max
  combined2.840 at Nc1e9.
- Prediction-grid joint calibration (802 points incl exact10^8; smooth weighted
  binned monotone PCHIP switching refs at802; grid span brackets .0225):
  static joint dense coverage1.0 all/five; switching joint coverage1.0/1.0 all
  and five; inner false positives0; outer contains truth1.0; min beta margin
  1.35e-5 (35/36 intervals<.05); combined margins T .005296/β .069225
  (including exact W/S-only + reduced permanent g=.178 refs: all 802 errors
  covered; x=8.545 β err .0007083<margin .0008146; x=8.62375 relT err
  .0001324<margin .0001522); true span5.29875 dex/473 pts; central contiguous
  RMSE4.709.  g=.05 noiseless derivative false negative at Nc1e8 (−8.20e-6 vs
  +9.85e-5) covered by margin .010695.
- No scenario supports simultaneous level+elasticity over Nc1e8–1e13 at
  central/inner spans.  Statuses: excluded_band_only neutral/ws_only/
  sw_g0014_lam10/sw_g005_lam2/sw_g0178_lam2; possible_overlap permanent3 +
  sw_g005_lam05/1 + sw_g0178_lam05/1; perturb rows
  unresolved_first_order_systematic.  Endpoints excluded only five above; all
  others unresolved; none supported.  `endpoint_qual_prob` is requested-benchmark
  (permanent g=.014 .640625); separate `endpoint_qual_prob_worst_case` uses
  (1+A_rel)T≤cap (0 there).  Span brackets for sw_g005_lam05: outer
  5.72625→5.7375 (includes auditor's5.69175 finite-M counterexample), central
  1.1925→1.215, covering 36,001-point re-eval.  Large-census boundary rows use
  same n=128 as root with1e-12 tolerance; all factor1 rows .01643 and qualify.
- Low32 stream audit: Stage5 reserved274,521; Stage6 97,024 job +12,000
  validation =109,024 unique keys, 615 jobs, zero overlap/duplicates; digest
  ba4e0b10...; figures regenerate from tables.
- Evidence: preference magnitudes exploratory; no empirical λ; residence
  biologically unsupported; temporal switching exploratory; benchmark-only vs
  conditional anchor kept separate.

`reproduce_all.sh` builds simulator, runs spots/direct/transient/dense/
convergence simulations, run.py, checks.py, plot_stage6.R.  Lean local build
2126 jobs; fresh timeout1899/2134 documented.
