# Stage 2 — finite-population robustness map and focal-mixture feasibility

This report accompanies the Stage 2 code in
`analysis/biological_plateau_stage2/`.  It extends the Stage 1 90-combination
high-census screen to finite-population stationary calculations over
`Nc=10^8–10^13`, and tests whether a fixed-site mixture of copying-affected
and mutation-only background sites can jointly explain observed moderate GC
composition and the diversity plateau.  It makes no manuscript, supplement,
release or archival changes.

## Scope and reference reproduction

The model retains the four-base copying/plateau structure read from
`DIRECTION.md` and `docs/molecular-origins-dialectic-charter.md`: symmetric
mutation `mu`, copying-event budget `U`, antisymmetric copying preference with
`b[S,W]=delta`, within-S bias `g` with shared symmetric sign flips `lambda`,
`Ne=0.1 Nc` (`M=0.2 Nc`) and the biologically resolved plateau criterion
`T <= 0.01643`, `|beta| <= 0.1`, `beta=d log T/d log Nc`, over
`Nc=10^8–10^13` including numerical/approximation uncertainty.  The 90
combinations use the Stage 1 grid: `delta` in `{0.08, 0.09, 0.176, 0.178,
0.18, 0.28}`, `mu` in `{3.2532279809856056e-9, 4.608702686559481e-9,
5.91050439148e-9, 7.97e-9, 1.17e-8}`, and `U` in `{7.0e-6, 7.87e-6,
8.75e-6}`.

For each combination the defined cases are permanent `g=0.014, 0.05, 0.178`
and half-root/full-root switching at the two switching-grid magnitudes
`g=0.05, 0.178`.  Switching roots are row-specific large-census roots over
`n=128, 256, 512, 2048`; **11 roots are missing** (10 at g=.05 and 1 at
g=.178, all because the static high-census total is already at or above the
cap), so 22 switching scenario-combinations are explicitly listed in
`stage2_missing_scenarios.tsv` rather than silently dropped.  This leaves **608 defined cases** (270 permanent and 338
switching), each evaluated on the 45-point `Nc` grid (27,360 stationary rows).

The eight audited Stage 1 reference classifications are reproduced from the
same generalized finite-population code:
`permanent_g0.014/0.05/0.178` and `sw_g0.05_half`/`sw_g0.178_half` supported,
`sw_g0.05_full`/`sw_g0.178_full` and `ws_only` excluded; old one-sided
statuses match as well.  Baseline stationary `T` matches the Stage 7 table to
max absolute difference `2.49e-11`; baseline coupling statuses match the Stage
1 coupling table at all overlapping scales, and baseline correction-sign
counts match the Stage 1 diagnostics.

## Finite-population method and error budget

The autonomous W/S class frequency `p=x_G+x_C` has stationary density
`p^(beta-1)(1-p)^(beta-1) exp(c p)` with `beta=4M mu/3` and `c=4M U delta`.
Its moments are integrated with generalized Gauss-Laguerre (beta <= 100) or
Gauss-Hermite (beta > 100) quadrature; the support is masked before log-weight
normalization.  The permanent within-S diversity uses the exact confluent-
hypergeometric solution (`q_s_exact_1d`) integrated over the p nodes.  For
switching cases the conditional-slice fixed-p telegraph Fokker–Planck
equation is solved with the converged fixed-order `N=160` Jacobi spectral
method at `log10 Nc <= 9.5` and a vectorized finite-volume Chebyshev
extrapolation (`Nseg=512..8192`) above `9.5`.

The uncertainty budget charges all non-W/S copying cases with:

* truncation/FV extrapolation residual and fit spread (floor `2e-8`);
* p-marginal quadrature error `max(1e-9, 0.01*H_quad_err + QW_quad_err)`;
* propagated root half-range times `|dT/dlog lambda|`;
* the transferred conditional-slice coupling envelope `3e-6` in `T` charged
  to all copying cases (permanent included), plus the diversity-slope
  allowance `1e-6` per decade in `T`, converted to a beta allowance
  `1e-6/(T ln 10)` (the same conversion as Stage 1);
* interpolation floors `2e-7/2e-5` in `T`/`beta` for switching cases and
  `2e-5/5e-5` for exact controls; stationary central derivatives use central
  finite differences where the spectral/exact solvers apply, and spline plus
  local-polynomial diagnostics otherwise.

Two-sided classifications use dense 4001-point cubic-spline `T`/`beta`
envelopes over `[8,13]`; an independent linear-interpolation classification
agrees on all 608 cases.  The `beta` envelope follows the Stage 1/7
conservative accounting convention (slope of the `T`-error envelope plus the
slope allowance and interpolation floors), not a proved worst-case
derivation.  The old one-sided criterion `0 <= beta <= 0.1` and
the controlled finite-M correction sign (`T(Nc) - T_inf`) are retained as
separate diagnostics; the coupling-envelope transfer is an assumption, not
an empirically calibrated quantity.

## Finite-population robustness map

| scenario | supported | excluded | unresolved | total |
|---|---:|---:|---:|---:|
| permanent_g0.014 | 27 | 63 | 0 | 90 |
| permanent_g0.05 | 80 | 10 | 0 | 90 |
| permanent_g0.178 | 89 | 1 | 0 | 90 |
| sw_g0.05_half | 70 | 9 | 1 | 80 |
| sw_g0.05_full | 0 | 31 | 49 | 80 |
| sw_g0.178_half | 77 | 12 | 0 | 89 |
| sw_g0.178_full | 0 | 42 | 47 | 89 |
| **all defined cases** | **343** | **168** | **97** | **608** |

The old one-sided criterion gives 440 unresolved, 168 excluded and 0
supported grid cases (retained separately, not substituted for the revised
classification).  Controlled correction-sign rows total 11,512
below-controlled, 0 above-controlled and 15,848 unresolved out of 27,360
stationary rows; 410 cases contain at least one controlled below-limit point.
The high-census level screen is not the finite-interval answer: among the 343
finite-population supported cases all satisfy the high-census level bound,
but 21 excluded and 49 unresolved cases also have high-census `T_inf <= cap`,
while 147 excluded and 48 unresolved cases have high-census `T_inf > cap`.

Coupling-envelope scaling gives 343 supported at scales 0, 0.5, 1 and 2; 342
at 10; 339 at 100; and 199 at 1000 (with 303 unresolved at 1000).  Critical
support-loss scales among supported cases range `8.09–2193.27` (median
`1137.71`).  These quantify leverage of the conditional-slice transfer
assumption; no independence from it is claimed.

## Focal copying and fixed-site mixture feasibility

Let a copying-affected fraction `f` of sites have copying-model class
frequency `p_c` and finite-population total `T_c(Nc)`, and let the remaining
`1-f` background sites be mutation-only with class frequency `p_bg` and
finite-population total `T_bg(Nc,p_bg)`.  Using the same site weights for
composition, diversity and slope:

`p_agg = f p_c + (1-f) p_bg`,

`T_agg(Nc) = f T_c(Nc) + (1-f) T_bg(Nc,p_bg)`,

`beta_agg(Nc) = [f T_c beta_c + (1-f) T_bg beta_bg] / T_agg`.

Mutation-only backgrounds have `eta=2p_bg-1` admissible only in `[-1,1]`
(`p_bg` in `[0,1]`); symmetric mutation fixes `p_bg=0.5`, while admissibly
asymmetric backgrounds allow lower class frequencies.  Background class
moments are exact Beta moments with parameters `(2 beta_p p_bg,
2 beta_p(1-p_bg))`, `beta_p=4M mu/3`, and neutral within-class factor
`qid=(2M mu/3)/(4M mu/3+1)`.

For observed GC `GC in [0.386,0.457]` and `p_c>0.9`, the composition upper
bound is `f <= GC_high/p_c` when `p_bg >= 0`, attained at `p_bg=0` (the best
case for both composition and diversity/slope feasibility); the symmetric
`p_bg=0.5` background is infeasible for composition for every case.  In the
best case `p_bg=0`, composition permits `f` in `[GC_lo/p_c, GC_hi/p_c]`, whose upper endpoint
across cases is `0.45720–0.46018` (lower endpoint `0.38617–0.38869`); the
diversity requirement `f >= (T_bg-TARGET)/(T_bg-T_c)`
has maximum `0.97025–1.52429` across the interval, so every case has a
negative composition/diversity intersection (maximum gap `-0.51305`; all
608 fail).  Direct sample backgrounds over `p_bg in {0,0.1,0.2,0.3,0.386,
0.4215,0.457}` also fail all cases.

At the composition maximum `f=GC_high/p_c`, the maximum background diversity
allowed by the cap over the interval is `-0.01390` to `0.02892` (16 cases
allow no positive background diversity).  The actual minimum neutral
mutation-only background diversity over the interval is `0.03991–0.11890`,
increasing to `0.49994–0.49998` at `Nc=1e13`; the required suppression factor
at `Nc=1e13` is at least `17.29x` (median `25.82x`, maximum finite `31849x`,
plus 16 infinite cases).  The aggregate slope upper envelope at
`f_comp_max` is `0.560–0.891 > 0.1` in all cases; where a positive background
diversity ceiling exists (594 cases), the background slope required to keep
`|beta_agg|<=0.1` at that ceiling spans worst-case lower bounds `-38.61` to
`-0.1046` and upper bounds `0.0249` to `34.13`, while the neutral
mutation-only background slope reaches `0.920` (positive violation in 587
cases).  In the high-census limit, `T_agg(f_comp_max)` is `0.272–0.294 > cap`
for all cases (high-census background diversity ceiling `-0.01388` to
`0.02894`), separating analytical high-census impossibility from the
finite-interval classification.  A further mechanism that suppresses
background diversity by roughly one to two orders of magnitude and changes
its census slope is therefore required; this is a conditional necessity
result, not an empirical identification of such a mechanism.

**Denominator audit.**  The mixture equations require GC composition and
diversity to share the same site weights (the same copying fraction `f`).
The audit table `stage2_denominator_assumptions.tsv` records matched,
genome-wide-vs-focal and focal-only cases.  If empirical GC includes
nonfocal bases while diversity is focal-marker only (or vice versa), a single
`f` is not identified without the denominator conversion and the matched-
denominator impossibility test does not apply directly; the focal-only
estimand is the direct copying-site branch and cannot be represented as a
mixture.  All numerical mixture results above use the matched-denominator
estimand and fix the same `f` and parameters over the full census interval.

## Validation, Lean and reproducibility

`validation.py` passes 50 independent checks, including: generalized model
vs Stage 7 baseline `T` (`2.49e-11` max), p-marginal moments vs mpmath
integration (`5.46e-17` combined in the validation sample),
mutation-only background moments vs scipy Beta moments (`2.22e-16` max),
spectral `N=160` vs `N=200` (`2.23e-12` max), spectral vs FV at `Nc=1e9`
(`1.79e-6` max), direct interpolation audit (`T` error `2.74e-8`, `beta`
error `7.79e-6`; high-Nc switching off-grid audit `T` error `4.60e-10`,
`beta` error `3.15e-6`), p-marginal mpmath combined moment error `5.46e-17`,
linear-vs-spline classification agreement (608/608),
baseline correction-sign and coupling-status reproduction, and mixture
algebra/slope/feasibility assertions.  `checks.py` passes all principal
programmatic assertions on the 608-case results.

The Lean file `lean/src/LewontinParadox/BiologicalPlateauStage2.lean` formalizes
the fixed-site composition upper bound, diversity lower bound,
mixture-incompatibility theorem, `p_bg=0` composition interval, and the
`T`-weighted aggregate-slope inequalities; the cached Mathlib build succeeds
(2,129 jobs).  A fresh non-cached build attempt timed out at 60 s while
cloning dependencies and is honestly recorded in `lean_build_evidence.json`.

The full calculation is deterministic and reproducible with
`analysis/biological_plateau_stage2/reproduce_all.sh`; clean-checkout
reproduction evidence is in `clean_checkout_evidence.json`.  The principal
limitations are the conditional-slice approximation and transferred coupling
envelope (not empirically calibrated), the fixed-site mixture idealization,
the need for matched empirical denominators, and the exploratory status of
within-class copying parameters.
