# Stage 7 — Finite-population stationary sensitivity of the switching molecular plateau

## Objective and model

Stage 7 asks whether finite-population fluctuations make the stationary total
diversity

\[
T(N_c)=\mathbb E\!\left[1-\sum_{i\in\{A,T,G,C\}} x_i^2\right]
\]

approach the Stage 6 large-census switching limit from above or below, and
whether the five-decade plateau question (Nc = 10^8–10^13) can be resolved
without the Stage 6 quadratic or cubic simulation-bias assumptions. The model
is the Stage 5/6 four-nucleotide copying process with antisymmetric ordered
copying bias `q(a,r)=1/2+b_ar`, `b[S,W]=0.178`, `b_AT=0`,
`b_GC=g*sigma(t)`, symmetric two-state switching at rate `lambda`, calibrated
`u=7.87e-6`, `mu=4.608702686559481e-9`, `Ne=0.1 Nc`, `M=0.2 Nc`.

The Stage 6 limiting-cap roots were recomputed with higher quadrature order and
their quadrature uncertainty propagated:

| g | Stage 6 n=128 root | n=256 root | n=512 root (central) | relative half-range |
|---:|---:|---:|---:|---:|
| 0.05 | 4.44822242714e-9 | 4.44822229801e-9 | 4.44822226647e-9 | 1.806e-8 |
| 0.178 | 2.04446378150e-8 | 2.04446262501e-8 | 2.04446234183e-8 | 3.521e-7 |

The root uncertainty half-range is the difference between n=128 and n=512
extremes divided by two; it is propagated through
`|dT/dlog lambda| * relative half-range` (at most 4.21e-9 in T for sw_g0.178_full).

## Reduced stationary generator and autonomous W/S coordinate

Let `p=x_G+x_C` and `v=x_G/p`. Symbolic reduction of the four-nucleotide
generator gives the autonomous W/S coordinate

\[
Lp=2U\delta\,p(1-p)+\frac{2\mu}{3}(1-2p),\qquad
M\,[L(p^2)-2pLp]=p(1-p),
\]

and, conditional on fixed p,

\[
L_\sigma v=2Ugp\sigma\,v(1-v)+\frac{\mu}{3p}(1-2v),\qquad
M\,[L(v^2)-2vLv]=\frac{v(1-v)}{p},\qquad
M[L(pv)-pLv-vLp]=0.
\]

The exact p-marginal stationary density is

\[
\rho(p)\propto p^{\beta-1}(1-p)^{\beta-1}e^{cp},\qquad
\beta=\frac{4M\mu}{3},\quad c=4MU\delta .
\]

Stage 7 does not silently replace p by a fixed frequency: the primary
stationary calculation integrates over this exact p-marginal distribution
using four-node quadrature (validated against twelve-node quadrature to
<1e-16 in the low-beta regime), with the exact class heterozygosity
`H=2E[p(1-p)]` checked against the Stage 2 closed form to <1e-15. The within-W
component uses the exact conditional neutral beta expectation
`Q_W=E[(1-p)^2]\,(\alpha/(2\alpha+1))` with `alpha=2M\mu/3`.

## Conditional-slice continuous-census calculation and full-joint validation

For each p-quadrature node, the fixed-p telegraph Fokker–Planck stationary
problem is solved for `Q_fixed(Nc; g p^2, lambda p)` (time rescaling by p makes
the p=1 effective operator exact). The conditional-slice total is

\[
T_{\rm slice}(N_c)=H+Q_W+\sum_i w_i p_i^2\,Q_{\rm fixed}(N_c;gp_i^2,\lambda p_i).
\]

This is explicitly a **continuous-census conditional-slice approximation**, not
the full joint stationary target. Low-census switching nodes use a converged
Jacobi spectral solve (fixed polynomial order N=160; Stage 6's order-switch
kinks were removed). High-census nodes use a first-order Chang–Cooper
finite-volume solve on root-clustered grids with Nseg=512, 1024, 2048, 4096,
8192 and extrapolation `c+a Nseg^-q`.

The full joint 2D stationary calculation (mpmath block tridiagonal solve in
(p,v), pN=8, vN=60/80/100 extrapolated) was evaluated at Nc=1e8 and 1e9 for
g=.05, one-half root. Conditional-slice Q_S exceeded the extrapolated full
joint value by 2.196e-6 and 1.722e-6 respectively. Stage 7 therefore charges a
**constant conservative coupling envelope of 3.0e-6** to every switching row
and a **1.0e-6 per decade** coupling-slope budget to every switching
sensitivity. Exact permanent and W/S-only controls have zero coupling charge.
This envelope is the reason high-census correction signs are reported as
unresolved rather than above-limit.

A regular large-census power expansion in 1/M is not justified here: the
deterministic telegraph density has integrable endpoint singularities with
exponent `gamma=lambda/A` (small for the limiting roots), while finite
diffusion creates M^{-1/2}-scale boundary layers; the observed sequence of
finite-M corrections decays slowly and its sign changes near the high-census
end, so the paper reports the controlled finite-M stationary calculation and
error budget instead of an uncontrolled regular-expansion coefficient.

## Stationary sensitivity

The exact identity

\[
LQ=\frac{2\mu}{3}-\left(\frac1M+\frac{8\mu}{3}\right)Q
 +4U\left[g\sigma q_S(x_C-x_G)+2\delta((1-p)q_S-p q_W)\right]
\]

shows how switching, selection and mutation enter the stationary sensitivity.
For β=d log T/d log Nc, the primary calculation uses central differences of the
stationary T values (step 1e-3 and 5e-4 in log Nc) where the fast exact/spectral
solver applies (all permanent and W/S-only controls and switching Nc≤10^9.5),
and cubic-spline/local-polynomial stationary derivatives with explicit
interpolation error above 10^9.5. The fixed-grid linear-response equation
`A q_dot = -A_dot q` was independently implemented for the finite-volume matrix
and validated against the stationary curve at Nc=1e10: the implicit derivative
gives β=0.0008069 versus the curve value 0.0007806 (3.3% difference), with
sign agreement at Nc=1e11 and 1e12 (truncation-limited relative differences
20% and 45% there). The validation table is
`analysis/molecular_origins_stage7/stage7_sensitivity_validation.tsv`.

## Error budget

All quantities are tabulated per row in `stage7_stationary.tsv` and summarized
in `stage7_design.json`:

* **Truncation**: maximum residual and fit spread of the five-grid
  extrapolation (floor 2e-8 in Q); reported per row as `trunc_err`. For
  Nc≤10^9.5 switching rows the converged N=160 Jacobi spectral solve reports
  zero truncation by construction; order convergence N=64/96/128/160/200 and
  the independent FV cross-check (difference 1.57e-7, subsumed by the 3e-6
  coupling envelope on switching rows) justify this, while exact permanent and
  W/S-only controls use exact/closed-form stationary distributions.
* **p-marginal quadrature**: n=4 versus n=12 agreement <1e-16 at low Nc and
  exact H; floor 1e-9.
* **Root uncertainty**: propagated n=128–512 half-range through the limiting
  dT/d log lambda slope; max ~1e-9.
* **Conditional-slice coupling approximation**: constant 3.0e-6 in T and
  1.0e-6/dex in sensitivity for switching scenarios only, validated by the
  2D full-joint calculation at sw_g0.05_half Nc=1e8,1e9. Transfer of this
  constant envelope across g and lambda is an explicit assumption, not an
  independent per-scenario 2D measurement; controlled sign/classification
  conclusions have margins ≫ envelope, but this transfer belongs in the
  unresolved-precision ledger.
* **Interpolation**: 3e-8 in T (1e-8 exact controls), with sensitivity
  interpolation and step-size differences charged separately per row.

No random simulations are used in Stage 7; all calculations are deterministic
stationary solves and exact chains, so stream-disjointness is vacuous here.

## Independent validations

`stage7_validation.tsv` and `stage7_validation_summary.json` record:

* static high-census limits: max |T(1e13) − T_inf| = 2.19e-10 (g=.014) and
  <6e-12 for g=.05/.178;
* reduced p=1 switching reference versus independent finite-volume solve at
  Nc=1e9: |difference|=1.57e-7 (truncation 7.5e-8);
* exact small-population four-allele chain at M=4 for three switching cases
  (semantics-level check using inflated rates mu=.05,u=.5, not the calibrated
  parameter regime): sign mean <4e-16, minimum switching-minus-static
  difference 0.00408;
* fast-switching monotone approach to the W/S-only limit 0.5010942339
  (lambda=1e-5 to 1e-2);
* full-joint 2D validation discrepancy ≤2.196e-6 (envelope 3e-6).

## Results and classifications (post-audit revision)

The completion auditor rejected the first Stage 7 package because (i) permanent
controls had been treated as exact rather than exposing them to the same
conditional-slice coupling uncertainty, (ii) interpolation error allowances
did not cover direct stationary checks, (iii) the switching coupling envelope
and its derivative budget were not independently controlled and the root
uncertainty interval excluded the n=128 root, (iv) derivative-sign recovery
and small-chain sensitivity validation were missing, and (v) the Lean theorem
was vacuous.  This revision withdraws all full-interval support claims,
charges the conservative 3.0e-6 coupling envelope and 1.0e-6/dex slope budget
to **all** non-W/S rows including permanent controls, widens and directly
audits interpolation allowances (T 2e-7, beta 2e-5; direct check at permanent
g=.014, x=8.025 gives T error 2.74e-8 and beta error 7.79e-6), centers the
root interval on the midpoint of the n=128/256/512 extremes so it covers all three
roots, adds synthetic derivative-sign recovery and small-Markov-chain
sensitivity tests, adds a converged Galerkin p-mode full-joint stationary
calculation at Nc=1e8/1e9 (K=1; conditional-slice minus Galerkin ≤3.18e-7),
and replaces the Lean vacuous response lemma with a model-specific theorem
deriving the stationary-formula identity from `E[LQ]=0`.

The previous three permanent "supported" labels are therefore **withdrawn**:
all permanent controls are now `unresolved` over the full five-decade interval
because the high-census conditional-slice coupling error is not independently
controlled.  The controlled conclusions that remain are: W/S-only excluded;
both full-root switching scenarios excluded by the controlled low-census
`beta>0.1` violation (confirmed by full-joint Galerkin beta 0.1213 and 0.1454
at Nc=1e8); no non-W/S scenario is supported over the full interval.

| scenario | status | T min (lower) | T max (upper) | beta min (lower) | beta max (upper) | endpoint low/high | Stage 6 → Stage 7 |
|---|---|---:|---:|---:|---:|---|---|
| permanent_g0.014 | unresolved | 0.015901 | 0.015942 | −4.72e-5 | 0.005110 | supported / unresolved | possible_overlap → unresolved |
| permanent_g0.05 | unresolved | 0.006074 | 0.006081 | −9.15e-5 | 0.000189 | supported / unresolved | possible_overlap → unresolved |
| permanent_g0.178 | unresolved | 0.003281 | 0.003288 | −1.52e-4 | 0.000166 | unresolved / unresolved | possible_overlap → unresolved |
| sw_g0.05_half | unresolved | 0.010751 | 0.011415 | −5.88e-5 | 0.062597 | supported / unresolved | possible_overlap → unresolved |
| sw_g0.05_full | excluded | 0.014581 | 0.016433 | −4.66e-5 | 0.121341 | excluded / unresolved | possible_overlap → excluded |
| sw_g0.178_half | unresolved | 0.009458 | 0.010172 | −8.45e-5 | 0.075040 | supported / unresolved | possible_overlap → unresolved |
| sw_g0.178_full | excluded | 0.014197 | 0.016433 | −6.21e-5 | 0.145812 | excluded / unresolved | possible_overlap → excluded |
| ws_only | excluded | 0.056793 | 0.501054 | 8.10e-5 | 0.856237 | excluded / excluded | excluded_band_only → excluded |

Contiguous nominally supported (upper-envelope containment) spans are:
permanent g=.014 `[8.0, 9.46875]` and g=.05 `[8.0, 8.0225]` and g=.178 none;
sw_g0.05_half `[8.0, 10.735]`, sw_g0.05_full `[8.0925, 10.55625]` with
controlled violation `[8.0, 8.09125]`; sw_g0.178_half `[8.0, 10.70375]`,
sw_g0.178_full `[8.1825, 10.67625]` with controlled violation
`[8.0, 8.18125]`; W/S-only excluded over `[8.0, 13.0]`.  All high-census
endpoints are unresolved.

**Correction sign.**  In the controlled sign-bearing region the finite-M
correction `T(Nc)−T_inf` is **negative (approach from below)** and no point has
a controlled positive (above-limit) sign.  Controlled negative spans are
Nc≤10.0 for half-root switching, Nc≤10.5 for full-root switching, and
Nc≤10^8.8 for permanent g=.014 (permanent g=.05/.178 have no sign-controlled
points under the conservative envelope).  Nominal high-census corrections turn
to ~1e-8–1e-7 positive for switching rows but remain far inside the 3e-6
coupling envelope and are reported unresolved.

## Validation and remaining precision requirements

Independent validations (all asserted in `checks.py`): static limit max error
2.19e-10; reduced p=1 spectral vs FV 1.57e-7 at Nc=1e9; exact M=4 chains
(inflated-rate semantics check) sign mean <4e-16 and switching-static minimum
0.00408; fast-switching monotone check true; full-joint mpmath envelope
2.196e-6<3e-6; Galerkin p-mode full-joint low-Nc max difference 3.17e-7;
synthetic curves approaching limits from both directions recover all expected
signs; small 3-state Markov-chain stationary linear response matches finite
difference to 5.0e-12; interpolation direct audit covers the auditor's x=8.025
check with T error 2.74e-8<2e-7 and beta error 7.79e-6<2e-5.

Remaining requirements: (1) controlled full-joint (p,v) stationary solutions
at Nc≥1e10 for all scenarios to replace the conservative coupling transfer
assumption and resolve high-census correction sign / beta sign; (2) for
switching half-root scenarios this requires reducing the high-census coupling
envelope from 3e-6 to below the ~1e-8–1e-7 nominal correction (factor 30–300)
and the slope budget from 1e-6/dex to <1e-8/dex; (3) biological plausibility
remains separate from mathematical stationary support.

## Lean formalization

`lean/src/LewontinParadox/Stage7StationarySensitivity.lean` now formalizes the
model-specific exact `LQ` stationary identity and derives the stationary
formula for `Q` from `E[LQ]=0` (with the denominator nonzero), nonnegativity,
the M-factor identity, finite p-mixture convexity, additive error envelopes,
positive central-difference elasticity and the simultaneous interval lemma.
Local cached build succeeds (2127 jobs); fresh non-cached attempt documented
in `lean_fresh_build_attempt.log` and `lean_build_evidence.json`.
