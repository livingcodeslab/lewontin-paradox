# Stage 6 — temporal switching of within-S discrimination

Extends Stage 5 (`b_AT=0`, `b_GC=g σ(t)`, shared symmetric two-state sign
flips at rate `λ` per generation; `b[S,W]=0.178`; calibrated `U=7.87e-6`,
`μ=4.608702686559481e-9`, `Ne=0.1Nc`, `M=0.2Nc`).

Key results:
- Exact joint generator `LQ = 2μ/3 − (1/M+8μ/3)Q + 4U[gσ q_S(x_C−x_G)+2δ((1−p)q_S−pq_W)]`;
  switching cancels on sign-independent `Q`, leaving `E[σR]`.  Slow/fast
  limits recover static single-S and W/S-only respectively.
- Large-census zero-flux quadrature (endpoint-factored Gauss-Legendre for
  `ε≤1`, direct scaled-density adaptive quadrature for `ε>1`; `n` propagated)
  gives `λ_max=5.864614e-11, 4.448222e-9, 2.044464e-8` for
  `g=.014,.05,.178`; residence `1.705e10, 2.248e8, 4.891e7` gen; U/λ
  `1.342e5, 1.769e3, 384.9`.  161-point monotonicity scan over
  `1e-4–1e4 λ_max` passes.  High-rate values match independent mpmath direct
  quadrature: g=.178 at 1000/1e4/1e6 λ_max = `.22085105/.33394672/.49376865`;
  g=.05 at 1e6 = `.49833878`; no NaN.  Continuous-time flip probability
  `(1−e^{−2λ})/2` used in model/C++/exact M=4 chain (`max|z|=2.216`).
- Static Stage 5 R256 controls reused; R512 spots recover (`max|z|=1.61`).
  Direct full-WF switching runs (R128) for g=.05,.178 at .5/1/2 λ_max and
  g=.014 at 10 λ_max (≥20 flips); g=.014 brackets use first-order transient
  perturbation (explicit systematic caveat; perturb primary-unresolved).
  Paired bootstrap preserves H/Q covariance (permanent g=.178 Nc≈1.78e8
  Q-elasticity width `.01948` vs independent `.05196`, ratio2.67); component
  elasticity identity residual `9.2e-12`.  Perturbation validation reports
  combined uncertainty: 7.32 direct-only→1.72 combined at max-diff point
  (Nc5.62e7); max combined z2.84 across grid.  Infinite-census
  linearization/neutral-rescaling diagnostics are sensitivity only, not
  finite-M bounds.
- Prediction-grid joint calibration (802 points incl exact10^8; smooth
  weighted-binned monotone PCHIP switching references at all802): noiseless
  β min1.45e-8, 0 false signs; margins combined T0.53%, β0.0692, min β margin
  1.35e-5 with 35/36 intervals <0.05 (inner containment not forced); static
  joint dense coverage1.000 all/five-decade; switching refs joint coverage
  .960/.973 all and .980/.980 five-decade; inner false positives0; outer
  contains truth1.000/0.987/1.000; actual contiguous central-span bias −4.705
  /RMSE4.709 dex (8.27 ranges), replacing wrong first-to-last0.350.
- No scenario supports simultaneous level+elasticity over Nc=1e8–1e13 at
  central/inner bands.  `five_decade_status`: excluded_band_only=neutral,
  W/S-only, sw_g0014_lam10, sw_g005_lam2, sw_g0178_lam2; possible_overlap=
  permanent rows, sw_g005_lam05/1, sw_g0178_lam05/1; perturb rows
  unresolved_first_order_systematic.  Endpoint excluded only for the five
  excluded_band_only rows; all others unresolved; none supported.
- Effective low-32 GSL audit: Stage5 reserved 274,521 keys incl convergence
  7003/8003; Stage6 82,688 job +12,000 validation =94,688 unique, zero
  overlap/duplicates; digest `e03c4be2...`.  Direct per-Nc lam_sim and full
  precision JSON checked.  Figures regenerate from these tables.
- Evidence: preference magnitudes exploratory; no empirical estimate of λ;
  required persistence biologically unsupported; temporal switching
  exploratory; benchmark-only vs conditional anchor separated.

Run order: `reproduce_all.sh` (compiles `wf_mc6.cpp`, runs spots/direct/
transient/dense simulations, `run.py`, `checks.py`, `plot_stage6.R`).
Lean: `lean/src/LewontinParadox/Stage6Switching.lean` (local build 2126 jobs;
fresh non-cached attempt timed out at 240 s target 1899/2134).
