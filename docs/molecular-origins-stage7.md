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

## Results and classifications

The five-decade interval is Nc=10^8–10^13. A scenario is labeled
**supported** only if all 4001 dense spline points satisfy
`T_hi <= 0.01643`, `beta_lo >= 0`, and `beta_hi <= 0.1`; **excluded** if any
dense point has a controlled violation in the opposite direction; otherwise
**unresolved**. Bounds below are over the full interval; nominal values are
reported alongside the error-inclusive bounds.

| scenario | status | T min (lower) | T max (upper) | beta min (lower) | beta max (upper) | endpoint low/high | Stage 6 status → Stage 7 |
|---|---|---:|---:|---:|---:|---|---|
| permanent_g0.014 | supported | 0.015904 | 0.015939 | 1.37e-8 | 0.005062 | supported / supported | possible_overlap → supported |
| permanent_g0.05 | supported | 0.006077 | 0.006078 | 8.51e-10 | 0.000097 | supported / supported | possible_overlap → supported |
| permanent_g0.178 | supported | 0.003284 | 0.003285 | 1.30e-10 | 0.000014 | supported / supported | possible_overlap → supported |
| sw_g0.05_half | unresolved | 0.010751 | 0.011415 | −3.88e-5 | 0.062578 | supported / unresolved | possible_overlap → unresolved |
| sw_g0.05_full | excluded | 0.014581 | 0.016433 | −2.66e-5 | 0.121321 | excluded / unresolved | possible_overlap → excluded |
| sw_g0.178_half | unresolved | 0.009458 | 0.010171 | −6.45e-5 | 0.075020 | supported / unresolved | possible_overlap → unresolved |
| sw_g0.178_full | excluded | 0.014197 | 0.016433 | −4.21e-5 | 0.145792 | excluded / unresolved | possible_overlap → excluded |
| ws_only | excluded | 0.056793 | 0.501054 | 8.10e-5 | 0.856237 | excluded / excluded | excluded_band_only → excluded |

Contiguous spans:

* Permanent g=.014/.05/.178: nominal and supported span is the full
  `[8.0, 13.0]`; no exclusion spans.
* Switching half-root g=.05: nominal `[8.0, 13.0]`, supported containment
  `[8.0, 10.88875]`, no exclusion; high endpoint unresolved.
* Switching half-root g=.178: nominal `[8.0, 13.0]`, supported `[8.0, 10.81875]`;
  no exclusion; high endpoint unresolved.
* Switching full-root g=.05: nominal `[8.0925, 12.455]`, supported
  `[8.0925, 10.57875]`, controlled violation/excluded `[8.0, 8.09125]`
  (beta>0.1 at low census); high endpoint unresolved.
* Switching full-root g=.178: nominal `[8.1825, 12.47375]`, supported
  `[8.1825, 10.7]`, controlled violation `[8.0, 8.18125]`; high endpoint
  unresolved.
* W/S-only: excluded on `[8.0, 13.0]` because total diversity is ~0.06–0.50 and
  beta exceeds 0.1 at low census.

**Correction sign.** Where the error budget controls the sign, the finite-M
correction `T(Nc)−T_inf` is **negative (approach from below)** and no point
has a controlled positive (above-limit) sign. Controlled negative sign spans
Nc≤10.0 for both half-root switching scenarios, Nc≤10.5 for both full-root
switching scenarios, and larger low-census ranges for permanent controls. At
higher Nc the nominal stationary slices cross to very small positive values
(~1e-8–1e-7), but these are smaller than the 3e-6 coupling envelope and are
therefore **unresolved**, not claimed as above-limit. This resolves the
sign question only in the controlled finite-M regime; the high-census sign is
left explicitly unresolved.

## What remains unresolved and precision requirements

* To resolve the high-census finite-M correction sign for switching scenarios
  requires reducing the full-joint coupling envelope from 3e-6 to below the
  observed ~1e-8–1e-7 correction (about a factor 30–300 improvement), and
  replacing the g/lambda-transfer assumption by converged full 2D (p,v)
  stationary solves at all grid points rather than only two validation points.
* To resolve the high-census sensitivity `beta` sign (currently lower bounds
  −3.9e-5 to −6.5e-5) requires reducing the coupling-slope budget from
  1e-6/dex to below ~1e-8/dex.
* The half-root switching scenarios fail full-interval support in the current
  budget only through this unresolved high-census sensitivity band; their
  diversity remains strictly below the cap everywhere. The full-root scenarios
  are already excluded by the controlled low-census `beta>0.1` violation.
* Biological plausibility remains a separate question and is not implied by
  mathematical stationary support (for example the permanent selection
  controls are mathematically supported over five decades but are not thereby
  a demonstrated biological mechanism).

## Lean formalization

`lean/src/LewontinParadox/Stage7StationarySensitivity.lean` formalizes the
finite p-mixture convexity lemma, scalar stationary linear-response identity,
positive central-difference elasticity sign, additive error-envelope bounds,
and the pointwise simultaneous plateau interval lemma. Local cached-Mathlib
build succeeds (full `lake build`, 2127 jobs; the Stage7 target itself is 979
incremental jobs); a fresh non-cached build attempt is documented in
`lean_fresh_build_attempt.log`. Scope is algebraic/convexity/interval
arithmetic, not PDE convergence or empirical error estimation.

## Files

All Stage 7 artifacts are under
`analysis/molecular_origins_stage7/`: `model.py`, `run.py`, `validation.py`,
`checks.py`, `full2d_validation.py`, `plot_stage7.R`, `reproduce_all.sh`,
`README.md`, `stage7_stationary.tsv`, `stage7_scenarios.tsv`,
`stage7_design.json`, `stage7_metrics.json`, `stage7_validation.tsv`,
`stage7_validation_summary.json`, `stage7_sensitivity_validation.tsv`,
`stage7_full2d_validation.tsv`, figures, and review/evidence files.

## Adversarial review

Independent read-only adversarial review by `lunaroute/glm-5.3` returned
REVISE on round 1 for a script-level reproduction blocker in
`full2d_validation.py` (missing bare `os` import) and minor doc/validation
notes; after commit `6624b2d` fixed these, round 2 returned **APPROVE** with no
blocking defects. Raw prompts/responses and hashes are in
`adversarial_review_evidence.json`, `adversarial_review_round1_raw.md` and
`adversarial_review_round2_raw.md`.
