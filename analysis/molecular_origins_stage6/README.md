# Stage 6 — temporal switching of within-S discrimination

Extends Stage 5 (`b_AT=0`, `b_GC=g σ(t)`, shared autonomous symmetric
two-state sign flips at rate `λ` per generation; `b[S,W]=0.178`; calibrated
`U=7.87e-6`, `μ=4.608702686559481e-9`, `Ne=0.1Nc`, `M=0.2Nc`).

Key results:
- Exact joint generator `LQ = 2μ/3 − (1/M+8μ/3)Q + 4U[gσ q_S(x_C−x_G)+2δ((1−p)q_S−pq_W)]`;
  switching cancels on sign-independent `Q`, leaving correlation `E[σR]`.
- Large-census exact telegraph quadrature gives `λ_max = 5.864614e-11,
  4.448222e-9, 2.044464e-8` for `g=.014,.05,.178`, with residence
  `1.705e10, 2.248e8, 4.891e7` generations and `U/λ = 1.342e5, 1.769e3,
  384.9`. Limiting diversity is monotone over 161 scan points
  (`1e-4–10^4 λ_max`); benchmark-compatible limiting region is `[0,λ_max]`.
- Stage 5 R256 static controls reused; Stage 6 R512 spot checks recover them
  (`max|z|=1.61`). Direct full WF switching runs for g=.05,.178 at
  `.5/1/2 λ_max` (R128) and g=.014 at `10 λ_max` (R128, ≥20 flips); g=.014
  at `.5/1/2 λ_max` uses first-order transient perturbation with explicit
  systematic caveat (direct `10 λ_max` validation max relative diff 4.98%,
  exact reduced nonlinearity ≤2.67e-4 at `2 λ_max`).
- Exact M=4 joint chain validation `max|z|=2.216` with corrected continuous-time flip probability `(1−e^{−2λ})/2`; symbolic `LQ` residual 0. Fast quadrature: small-ε split for ε≤1 and 50-digit mpmath t-transform for ε>1; `g=.178` at 1000 λ_max gives `0.220851022079` matching independent mpmath, at `10^6 λ_max` gives `0.50104771` approaching `0.50109423` with no NaN; `10 λ_max` g=.05/.178 match independent mpmath to `<2e-6`.
- Elasticities corrected to log-log units (`/ln 10`; power-law test returns 0.05); component `β_H`,`β_Q` bands and figure panel with identity residual `1.23e-11`.  Universal rescaling margin is `8.333e-5` (=1.05× analytic neutral discrete-WF max bias 7.936e-5); perturb linearization margins 2.827e-7/1.131e-6/4.514e-6 included.  `perturb_g014_lam1` endpoint unresolved with margin below cap 8.263e-4; `perturb_g014_lam2` also unresolved; endpoint excluded only for neutral, W/S-only, `sw_g0014_lam10`, `sw_g005_lam2`, `sw_g0178_lam2`.
- No scenario supports simultaneous level+elasticity throughout `Nc=1e8–1e13` at central or inner bands; outer overlap possible for permanent rows, `perturb_g014_lam05/lam1`, `sw_g005_lam05/1`, `sw_g0178_lam05/1`; excluded over five decades for neutral, W/S-only, `sw_g0014_lam10`, `sw_g005_lam2`, `sw_g0178_lam2`, `perturb_g014_lam2`.
- Prediction-grid joint range calibration (802 points including exact 10^8): static and both dense switching references joint dense coverage 1.000, inner false positives 0, outer containment 1.000; noiseless β min 1.45e-8 with 0 false-sign reversals; interpolation margins combined max T 6.83%, β 0.743; true span 5.29875 dex/473 points; actual contiguous central span bias −4.705/RMSE 4.709 dex (8.27 ranges), replacing wrong first-to-last 0.350.
- Effective low-32-bit GSL stream audit: Stage5 reserved 274,521 keys including convergence 7003/8003; Stage6 82,688 job + 12,000 validation = 94,688 unique keys; zero overlaps/duplicates; digest in `stage6_stream_audit.json`.  Direct `lam_sim` per Nc correct; metrics JSON full precision preserves positive `λ_max`; figures show shared legend, non-overlapping titles and contiguous range bounds.
- Cancellation controls: event-wise reverse-complement averaging = W/S-only
  exactly; permanent opposite-sign mixture = static `Q(g)`; temporal
  switching differs from both.
- Evidence: preference magnitudes `g` exploratory; no empirical estimate of
  `λ`; required persistence 4.9e7–1.7e10 generations is biologically
  unsupported; temporal switching exploratory, benchmark-only.

Run order: `reproduce_all.sh` (compiles `wf_mc6.cpp`, runs direct/transient/spot
simulations, `run.py`, `checks.py`, `plot_stage6.R`). Static permanent controls
are read from committed Stage 5 R256 replicate tables in the archive.
Lean: `lean/src/LewontinParadox/Stage6Switching.lean` (local build 2126 jobs;
fresh non-cached attempt timed out at 240 s target 1899/2134).
