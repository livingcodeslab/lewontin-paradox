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
- Exact M=4 joint chain validation `max|z|=2.22`; symbolic `LQ` residual 0;
  continuous-time flip probability `(1−e^{−2λ})/2`; independent mpmath
  flux-balance check gives `0.220851049590` at `g=.178, 1000 λ_max` and no
  NaN through `10^6 λ_max` (`0.49376865`, fast limit `.50109423`).
- No scenario supports simultaneous level+elasticity throughout
  `Nc=1e8–1e13` at central or simultaneous-inner bands; outer overlap remains
  possible for permanent rows, `perturb_g014_lam05/lam1`, `sw_g005_lam05`,
  `sw_g0178_lam05`; other rows excluded over the five-decade range.
  `perturb_g014_lam1` endpoint is unresolved after adding combined bootstrap
  SE + linearization `1.131e-6` + rescaling `9.949e-7` margins (margin below
  cap `1.735e-6`), fixing the prior uncontrolled exclusion.
- Range-procedure validation uses the actual dense contiguous-range statistic
  (400 injections): dense T coverage .9575, beta .97, inner false-positive 0,
  outer containment .9875, noiseless false-negative derivative signs 0,
  interpolation margins included; central longest contiguous span RMSE
  4.733 dex (raw pointwise fragmentation), not the old first-to-last 0.350.
- Component elasticities `β_H`,`β_Q` are included in `stage6_predictions.tsv`
  and figure 3; identity residual `1.7e-11`.  Direct `lam_sim` values are
  per-`Nc` correct, JSON preserves positive tiny `λ_max`, figures use
  non-overlapping titles and a shared legend, and range bars show contiguous
  inner/central/outer bounds.
- Effective low-32-bit GSL stream audit: 57,568 unique Stage 6 keys (45,568
  job + 12,000 validation), zero overlap with 273,497 reserved Stage 5 keys
  and zero duplicates (`stage6_stream_audit.json`).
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
