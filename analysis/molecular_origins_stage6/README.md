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
  384.9`. Limiting diversity is monotone over 241 scan points
  (`1e-4–100 λ_max`); benchmark-compatible limiting region is `[0,λ_max]`.
- Stage 5 R256 static controls reused; Stage 6 R512 spot checks recover them
  (`max|z|=1.61`). Direct full WF switching runs for g=.05,.178 at
  `.5/1/2 λ_max` (R128) and g=.014 at `10 λ_max` (R128, ≥20 flips); g=.014
  at `.5/1/2 λ_max` uses first-order transient perturbation with explicit
  systematic caveat (direct `10 λ_max` validation max relative diff 4.98%,
  exact reduced nonlinearity ≤2.67e-4 at `2 λ_max`).
- Exact M=4 joint chain validation `max|z|=1.69`; symbolic `LQ` residual 0.
- No scenario supports simultaneous level+elasticity throughout
  `Nc=1e8–1e13` at central or simultaneous-inner bands; some outer-overlap
  scenarios remain possible. Endpoint statuses: permanent rows unresolved;
  above-transition (`λ>λ_max`) and W/S-only/neutral rows excluded.
- Range-procedure validation on known reduced `γ=.014` curve (400 noise
  injections): T-band coverage .9525, beta-band .93, inner false-positive 0,
  outer containment .98; derivative grid-vs-continuous max error .0107.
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
