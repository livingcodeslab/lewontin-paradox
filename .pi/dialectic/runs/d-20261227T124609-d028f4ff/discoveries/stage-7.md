## Findings

- Reduced the four-nucleotide Stage 5/6 generator to autonomous W/S frequency `p` and within-S coordinate `v`: `Lp=2Uδp(1−p)+(2μ/3)(1−2p)`, `Lv=2Ugpσ v(1−v)+(μ/(3p))(1−2v)`, with exact p marginal density proportional to `p^(β−1)(1−p)^(β−1)e^(cp)`, `β=4Mμ/3`, `c=4MUδ`. The exact `LQ` identity from Stage 6 is retained and used as the stationary sensitivity identity.
- Implemented a p-marginal conditional-slice continuous-census calculation (`analysis/molecular_origins_stage7/model.py`): exact p-marginal quadrature (4 nodes; verified against 12 nodes to <1e-16 at low Nc and exact H to <1e-15), fixed-p telegraph FV stationary solves for high Nc, converged fixed-order N=160 Jacobi spectral solves at low Nc (removing Stage 6 order-switch kinks), and exact static/W-S controls. High-census grid extrapolation uses Nseg=512..8192.
- Recomputed limiting-cap roots at high quadrature order: `g=.05`: n=128 root `4.44822242714e-9`, n=512 root `4.44822226647e-9` (relative half-range `1.806e-8`); `g=.178`: n=128 `2.04446378150e-8`, n=512 `2.04446234183e-8` (relative half-range `3.521e-7`). Root uncertainty is propagated through `|dT/dlogλ|`.
- Full-joint (p,v) mpmath 2D validation at Nc=1e8 and 1e9 gives conditional-slice minus full-joint Q_S of `2.196e-6` and `1.722e-6`; a conservative constant `3.0e-6` coupling envelope and `1.0e-6/dex` coupling-slope budget are charged to all switching rows. Exact controls carry zero coupling charge.
- Independent validations: static high-census max error `2.19e-10`; reduced p=1 spectral vs FV difference `1.57e-7` at Nc=1e9; exact M=4 four-allele chains sign mean `<4e-16` and switching-minus-static minimum `0.00408`; fast-switching monotone toward W/S-only limit `0.5010942339`; full-joint discrepancy below 3e-6 envelope. Fixed-grid linear-response β at Nc=1e10 (`0.0008069`) agrees with stationary curve (`0.0007806`) to 3.3%.
- Controlled finite-M correction signs: `T−T_inf` is **below zero** (approach from below) everywhere the sign is controlled by the error budget; no controlled above-limit point. Controlled negative-sign spans: Nc≤10.0 for half-root switching, Nc≤10.5 for full-root switching, wider low-census spans for permanent controls. High-census nominal values cross slightly positive (~1e-8–1e-7) but are inside the 3e-6 coupling envelope and are reported unresolved, not above-limit.
- Five-decade classifications (Nc=1e8–1e13):
  - permanent g=.014/.05/.178: **supported** over full `[8.0,13.0]`, endpoints supported; `T_max_hi` = `.015939`, `.006078`, `.003285` ≤ `.01643`, `beta_min_lo` positive `1.37e-8`, `8.51e-10`, `1.30e-10`.
  - switching g=.05 half-root: **unresolved**, supported span `[8.0,10.88875]`, high endpoint unresolved (`T_max_hi=.011415`, `beta_min_lo=−3.88e-5`).
  - switching g=.05 full-root: **excluded**, supported span `[8.0925,10.57875]`, controlled violation `[8.0,8.09125]` where `beta_lo>0.1` at Nc=1e8; high endpoint unresolved.
  - switching g=.178 half-root: **unresolved**, supported span `[8.0,10.81875]`, high endpoint unresolved (`T_max_hi=.010171`, `beta_min_lo=−6.45e-5`).
  - switching g=.178 full-root: **excluded**, supported span `[8.1825,10.7]`, controlled violation `[8.0,8.18125]`; high endpoint unresolved.
  - W/S-only: **excluded** on `[8.0,13.0]` (`T` up to `.501054`, `beta` up to `.856`).
- Stage 6 labels were all `possible_overlap` for the switching/permanent rows (and `excluded_band_only` for W/S-only); Stage 7 changes are `possible_overlap→supported` (three permanent controls), `possible_overlap→unresolved` (two half-root switching), `possible_overlap→excluded` (two full-root switching), and `excluded_band_only→excluded` (W/S-only). Stage 6 quadratic/cubic simulation-bias allowances are not used.
- Exact M=4 chain validation is semantics-level at inflated rates mu=.05,u=.5 (not the calibrated regime). Low-Nc spectral rows report trunc=0 by construction; order convergence N=64..200 and the FV cross-check 1.57e-7 justify this and are subsumed by the 3e-6 coupling envelope.
- The 3e-6 coupling envelope and 1e-6/dex slope budget are validated at sw_g0.05_half Nc=1e8,1e9; transfer across g and lambda is an explicit assumption and enters the unresolved-precision ledger.
- Lean `Stage7StationarySensitivity.lean` locally builds (2127 jobs; cached Mathlib) with convex p-mixture, stationary linear response, positive central sensitivity, additive error envelope and simultaneous point-band lemmas; fresh non-cached attempt timed out at 120 s at target 985/2135 (documented, non-blocking).

## Surprises

- Stage 6's reduced p=1 Jacobi solver order changes at log10Nc thresholds 8.501/9.001/9.501 created visible kinks/spikes in low-census stationary sensitivities; using a fixed converged order N=160 removed them. At x=9.5 the Stage 6-inherited N=64 value was off by ~1e-6 in Q (and derivatives badly biased) while N=160 agrees with N=256/320 to ~1e-8.
- The finite-M correction is strongly curved near Nc=1e8: for permanent g=.014, exact stationary β falls from 0.00506 at Nc=1e8 to 0.00106 at Nc=3.16e8 to 0.00051 at Nc=5.62e8? (dense 0.05 dex grid resolves this); coarse 0.25 dex spline derivatives were badly biased at the low boundary. The 0.05 dex low-census grid plus exact stationary central differences was necessary.
- High-census correction is only ~1e-8–1e-7 near Nc=1e13, while full-joint validation discrepancy is ~2e-6 due to finite pN/vN discretization; the coupling envelope therefore dominates and prevents a controlled sign claim at high Nc.

## Open questions

- Resolving the high-census correction sign requires reducing the full-joint coupling envelope from 3e-6 to below ~1e-8–1e-7 (factor 30–300), ideally by converged full 2D (p,v) stationary solves on the entire Nc grid.
- Resolving high-census `beta` sign for half-root switching requires reducing the coupling-slope budget from 1e-6/dex to below ~1e-8/dex; currently lower bounds are −3.9e-5 to −6.5e-5.
- The conditional-slice vs full-joint 2D discrepancy (~2e-6) has not been separated into pN=8 and vN extrapolation errors; pN extrapolation suggests a constant ~1e-6 discretization component and the true coupling error likely smaller. This sets the main remaining numerical precision requirement.
- Permanent controls are mathematically supported over five decades but do not establish a biological persistence mechanism; biological plausibility remains separate.
