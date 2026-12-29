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
- Finite-M approximation allowance `5.180e-4` from paired M_sim vs 2M_sim
  convergence tests (7 points, R1024; max 2|diff|+2SE=4.316e-4, safety1.2;
  neutral analytic max7.936e-5), included in simultaneous level bands.  Permanent
  g=.178 Nc1e13 interval covers Jensen target .00328450007; convergence diff
  −1.0646e-7±1.25e-8.  Infinite-census linearization/neutral sensitivity are
  diagnostics only; perturb rows primary-unresolved.
- Paired bootstrap preserves H/Q covariance (permanent g178 Nc1.78e8 Q width
  .019483 vs independent .051964 ratio2.67); component identity residual9.2e-12.
  Perturb combined z: direct7.319→combined1.725 at max diff (Nc5.62e7); max
  combined2.840 at Nc1e9.
- Prediction-grid joint calibration (802 points incl exact10^8; smooth weighted
  binned monotone PCHIP switching refs at802; grid span brackets with allowance
  .0225): static joint dense coverage1.0 all/five; switching joint coverage
  .980/.9933 all and .9933/.9933 five; inner false positives0; outer contains
  truth1.0; min beta margin1.35e-5 (35/36 intervals<.05); combined margins T
  .005296/β .069225; true span5.29875 dex/473 pts; central contiguous RMSE
  4.709.  g=.05 noiseless derivative false negative at Nc1e8 (−8.20e-6 vs
  +9.85e-5) is covered by interpolation margin .010695.
- No scenario supports simultaneous level+elasticity over Nc1e8–1e13 at
  central/inner spans.  Statuses: excluded_band_only neutral/ws_only/
  sw_g0014_lam10/sw_g005_lam2/sw_g0178_lam2; possible_overlap permanent3 +
  sw_g005_lam05/1 + sw_g0178_lam05/1; perturb rows
  unresolved_first_order_systematic.  Endpoints excluded only five above; all
  others unresolved; none supported.  Span brackets for sw_g005_lam05:
  outer5.670→5.6813, central1.1925→1.215, covering 36,001-point re-eval.
- Low32 stream audit: Stage5 reserved274,521; Stage6 97,024 job +12,000
  validation =109,024 unique keys, 615 jobs, zero overlap/duplicates; digest
  ba4e0b10...; figures regenerate from tables.
- Evidence: preference magnitudes exploratory; no empirical λ; residence
  biologically unsupported; temporal switching exploratory; benchmark-only vs
  conditional anchor kept separate.

`reproduce_all.sh` builds simulator, runs spots/direct/transient/dense/
convergence simulations, run.py, checks.py, plot_stage6.R.  Lean local build
2126 jobs; fresh timeout1899/2134 documented.
