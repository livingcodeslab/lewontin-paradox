# Stage 1 — Biologically resolved plateau baseline, minimal model and testable plan

## Direction and scope

This stage implements the operator direction recorded in `DIRECTION.md`
(origin commit `78a7d98`, acknowledged in commit `57b8ac0`) for the plateau
dialectic (`d-20261229T121003-2056f532`).  It preserves all Stage 5–7
archives, historical classifications and error-envelope tables without
modifying them.  The primary plateau criterion is

\[
T(N_c)\le 0.01643\quad\text{and}\quad |\beta(N_c)|\le 0.1,\qquad
\beta=\frac{d\log T}{d\log N_c},\qquad N_c\in[10^8,10^{13}],
\]

assessed with the reported error envelopes.  The original one-sided
`0 <= beta <= 0.1` criterion, finite-population correction sign, and their
uncertainties are retained as separate diagnostics.  The conditional-slice
coupling-envelope transfer from Stage 7 remains an explicit assumption, not an
empirically calibrated fact.

## Revised primary classification

Dense 4001-point spline envelopes from the audited Stage 7 grid give the
following primary status under the two-sided criterion (all 4001 points):

| scenario | revised status | T min (lower) | T max (upper) | beta min (lower) | beta max (upper) | endpoints low/high | historical one-sided status (preserved) |
|---|---|---:|---:|---:|---:|---|---|
| permanent_g0.014 | supported | 0.015881 | 0.015962 | −7.72e-5 | 0.005140 | supported / supported | unresolved |
| permanent_g0.05 | supported | 0.006054 | 0.006101 | −1.21e-4 | 0.000219 | supported / supported | unresolved |
| permanent_g0.178 | supported | 0.003261 | 0.003308 | −1.82e-4 | 0.000196 | supported / supported | unresolved |
| sw_g0.05_half | supported | 0.010751 | 0.011415 | −5.88e-5 | 0.062598 | supported / supported | unresolved |
| sw_g0.178_half | supported | 0.009458 | 0.010172 | −8.58e-5 | 0.075042 | supported / supported | unresolved |
| sw_g0.05_full | excluded | 0.014581 | 0.016433 | −4.66e-5 | 0.121341 | excluded / unresolved | excluded |
| sw_g0.178_full | excluded | 0.014197 | 0.016433 | −6.30e-5 | 0.145814 | excluded / unresolved | excluded |
| ws_only | excluded | 0.056773 | 0.501074 | 3.10e-5 | 0.856287 | excluded / excluded | excluded |

The five supported scenarios span the full dense interval `[8.0, 13.0]` with
both endpoints supported.  Both full-root switching scenarios remain excluded
by the controlled low-census `beta > 0.1` violation (excluded interval
`[8.0, 8.09125]` for g=.05 and `[8.0, 8.18125]` for g=.178); W/S-only is
excluded over the entire interval because its total diversity is 0.057–0.501
and beta reaches 0.856.  This is a **theoretical candidate resolution at the
observed biological criterion**, not evidence that the mechanism is
empirically calibrated.  The five primary statuses agree with an independent
linear-interpolation classification of the raw Stage 7 grid; the historical
one-sided classifications and exact Stage 7 spans are reproduced unchanged
and asserted in `checks.py`.

### Correction-sign diagnostics (unchanged)

The finite-M correction `T(Nc) - T_inf` is controlled below the large-census
limit only in limited spans: Nc ≤ 10^8.05 for permanent g=.014, Nc ≤ 10^10 for
the two half-root switching scenarios, Nc ≤ 10^10.5 for the two full-root
scenarios, and all Nc for W/S-only; permanent g=.05/.178 have no
sign-controlled points.  High-census nominal positive corrections remain
tiny (~1e-8–1e-7) and unresolved inside the conservative coupling envelope.
This sign diagnostic is retained separately and does not affect the primary
plateau classification.

### Dependence on the coupling-envelope transfer assumption

The Stage 7 coupling envelope (3e-6 in T, 1e-6 per decade in beta) was scaled
from 0 to 1000× and both the T and beta components were propagated linearly.
All primary statuses are unchanged across scale 0–100×; the same statuses
hold with the coupling transfer removed entirely (scale 0).  Analytic
support-loss critical scales are **157.15×** (permanent g=.014, T ceiling),
**755.79×** (permanent g=.178, beta ceiling), **1397.29×** (permanent g=.05,
beta ceiling), **927.13×** (sw_g0.05_half, beta ceiling), and **544.73×**
(sw_g0.178_half, beta ceiling).  Full-root exclusions are controlled by the
observed beta slope even at zero coupling; they only degrade to unresolved at
extreme envelope inflation (scale ~1000–10000×).  Thus the coupling transfer
assumption broadens reported uncertainty but does not drive any primary
classification under the biological criterion.

## Minimal four-base model and biologically defensible ranges

The reduced minimal model keeps the four bases `W={A,T}`, `S={G,C}`, ordered
copying bias `q(a,r)=1/2+b_ar` with antisymmetric `b`, `b[S,W]=delta`,
`b[G,C]=g*sigma(t)`, `b[A,T]=0`, symmetric JC mutation `mu/3` to each other
base, copying-event budget `U`, shared symmetric sign flips at rate `lambda`,
`Ne=0.1 Nc` (`M=0.2 Nc`).  The autonomous W/S class frequency satisfies

\[
L p = 2U\delta\,p(1-p) + \frac{2\mu}{3}(1-2p) + \frac{p(1-p)}{2M}\partial_p^2,
\]

and the static deterministic within-S equilibrium solves
`2U g p v(1-v) + (mu/(3p))(1-2v)=0`.  These equations are parameterized
explicitly in `analysis/biological_plateau_stage1/model.py`, which reproduces
the audited Stage 6 static and switching large-census limits and roots to
<8e-12 absolute.

Parameter ranges are evidence-grounded where possible and labeled exploratory
otherwise (`stage1_parameter_ranges.tsv`):

| parameter | baseline | range | biological status |
|---|---:|---|---|
| delta (S-over-W copying preference) | 0.178 | 0.08–0.28 | Human marker-level GC transmission 67.6–68% gives 0.176–0.18; 58–78% CI gives 0.08–0.28; avian 59% gives 0.09. Cross-class proxy only, not a within-class or universal genome-wide rate. |
| mu (symmetric mutation) | 4.6087026866e-9 | 3.253e-9–1.17e-8 | Stage 1 clade neutral calibration: fish 3.253e-9, birds 5.911e-9, bird/fish geometric mean baseline, mammals 7.97e-9, reptiles 1.17e-8. Clade calibration, not species fit. |
| U (copying/conversion coverage) | 7.87e-6 | 7.0e-6–8.75e-6 | Human marker-level endpoints: Halldorsson 7.0e-6 and Narasimhan 8.75e-6 per base per generation; midpoint 7.875e-6 rounded. Marker-level proxy, not tract-resolved universal rate. |
| g (persistent within-S bias) | 0.05 | 0–0.5 | Exploratory: no direct persistent germline/population estimate; required magnitude ~0.013–0.014 at baseline; 0.5 is physical bound. |
| lambda (shared sign flips) | 2.224e-9 at g=.05 half-root | 0–cap | Exploratory: no direct measurement; mapped through dimensionless `lambda/(U g p*)`. |

**Robustness screen across 90 `(delta, mu, U)` combinations.** The high-census
reduced model gives `p*` in **0.993084–0.999558**.  Static high-census
`T<=0.01643` holds for 27/90 combinations at g=.014 (30.0%), 80/90 at g=.05
(88.9%), and 89/90 at g=.178 (98.9%).  The static cap threshold ranges from
`g=0.00785` to `g=0.2081` (median 0.0196).  Finite switching roots exist for
80/90 combinations at g=.05 (`lambda_max` 1.94e-10–6.33e-9; dimensionless
`rho=lambda_max/(U g p*)` 5.56e-4–1.45e-2) and 89/90 at g=.178
(`lambda_max` 1.37e-9–2.61e-8; rho 1.11e-3–1.68e-2).  Hence the plateau
candidate is robust to the broad biological ranges at g=.178, moderately
robust at g=.05, and strongly parameter-sensitive at g=.014; the broadest
ranges do not support every baseline scenario.  Baseline high-census
elasticities (table `stage1_parameter_elasticities.tsv`) are modest for
delta (e.g. −0.14 to −0.67 static; −0.19 to −0.21 switching) and larger in
magnitude for mu (+0.32 to +1.00), U (−0.96 to −1.00), g (−0.33 to −0.85) and
lambda (+0.45 to +0.64), showing which parameters dominate uncertainty.

### Copying preference versus asymmetric mutation (matched alternatives)

* At baseline `p*=.998905`, a mutation-only model (no copying preference)
  matching this class frequency requires class mutation asymmetry
  `eta = 2p*-1 = 0.997809` (near-unidirectional mutation), yet its high-census
  diversity is **0.501094 > cap** because neutral within-class mutation
  saturates; mutation asymmetry shifts class frequency but cannot produce the
  low within-class ceiling.
* At observed GC mid 0.4215, mutation-only asymmetry gives `eta=-0.157` and
  high-census total **0.743838 > cap**.
* Holding p=0.4215 while retaining calibrated copying `delta=.178`,
  `U=7.87e-6`, `mu=4.609e-9` requires `eta=-222.51`, outside the physically
  admissible `eta in [-1,1]` (would need negative S→W mutation rate).
* Event-wise reverse-complement orientation averaging cancels persistent
  within-S preference and returns to W/S-only high-census diversity
  **0.501094 > cap**; persistent opposite-sign/site-specific preferences
  retain low diversity.
* Neutral no-bias high-census total is 0.75 > cap.

All matched alternatives and admissibility flags are in
`stage1_matched_alternatives.tsv`; the generalized model and analytic formulas
are independently validated in `validation.py` and `stage1_validation.json`.

## GC composition, orientation and aggregate empirical checks

* **GC composition constraint.** Across all 90 parameter combinations the
  predicted stationary G+C class frequency `p*` exceeds 0.993, whereas the
  observed vertebrate genome-wide GC range used in the manuscript is
  **0.386–0.457** (`docs/molecular-origins-dialectic-charter.md`).  Every
  combination is above the observed range; a positive S-over-W bias with
  symmetric mutation cannot yield `p<0.5`, and holding observed GC requires
  the inadmissible `eta=-222.5` above.  The bare genome-wide equilibrium model
  therefore fails this joint composition sanity check: the mechanism must be
  focal/spatially restricted, transient, or opposed by W-biased
  mutation/conversion (or the class coordinate must not be interpreted as
  whole-genome GC).  This is a decisive joint test, not a calibrated claim.
* **Coarse orientation check.** Using the audited Stage 5 orientation table
  (`stage1_orientation_check.tsv`), persistent within-site orientation gives
  total 0.003279 at Nc=1e8 and 0.003285 at Nc=1e13 (below cap), whereas
  event-wise orientation averaging gives 0.056793 and 0.501054, and pooled
  frequencies give 0.501105 and 0.501094 (both excluded).  The low plateau
  therefore requires persistent same-sign site/orientation preference; naive
  orientation averaging destroys it.
* **Aggregate VGP context (not a fit).** The primary VGP window table (463
  species) has `pi_total` median 0.011989 (range 4.1e-5–0.050116), with
  71.27% of windows ≤0.01643; the 514-row sensitivity dataset has median
  0.0122005 and 69.26% ≤cap.  These windows are heterogeneous in masks,
  demography and pair construction and are used only as context for the cap,
  not as validation of the model.  Source paths and SHA-256 hashes are in
  `stage1_aggregate_observations.tsv`.

## Testable predictions and analysis plan

Five decisive tests are recorded in `stage1_testable_predictions.tsv`:
P1 orientation persistence (event-wise cancellation destroys the plateau);
P2 copying versus mutation asymmetry (mutation-only cannot produce the low
ceiling and matching p* requires near-unidirectional mutation); P3 joint GC
composition constraint (bare genome-wide equilibrium predicts GC≈0.99 vs
observed 0.386–0.457); P4 within-class magnitude/persistence threshold
(`g` required ~0.0078–0.208 across the grid, switching below finite caps);
P5 GC-conserving component test (W/S heterozygosity alone is ~0.0022 and cannot
explain total plateau).  The planned next steps prioritize direct
persistent within-class transmission measurements, matched mutation-vs-copying
comparisons, strand/orientation-specific assays, and joint GC/diversity
predictions rather than further precision on the sign of vanishing
finite-population corrections.

## Validation, formalization and limitations

`validation.py` and `checks.py` assert: generalized vs Stage 6 baseline max
difference `7.63e-12`; equilibrium residual `<1.9e-18`; independent linear vs
cubic classification agreement; all five supported critical scales verified
just below/above threshold; zero-coupling status invariance; all 90 parameter
combinations and matched alternatives; orientation and aggregate hashes;
prediction completeness.  `stage1_metrics.json` records the principal
numeric summary.

The Lean file `lean/src/LewontinParadox/BiologicalPlateauStage1.lean` formalizes
the two-sided criterion implication from the old one-sided criterion,
positivity of the class-drift at and below 1/2 for positive copying bias
(so deterministic equilibrium cannot be ≤1/2), the mutation-only high-census
lower bound `T=1/2+p(1-p)≥1/2 > cap`, and monotonicity of the support
constraint under coupling-envelope scaling.  Build evidence and any fresh
non-cached blocker are recorded in `lean_build_evidence.json`.

Limitations: the robustness grid uses high-census reduced stationary limits as
a necessary-condition screen, not full finite-population simulations for every
parameter combination; the conditional-slice coupling envelope is transferred
from Stage 7 validation points; the bare model's GC composition conflicts with
observed vertebrate GC; direct persistent within-class bias remains
unmeasured; and no manuscript/supplement/release files are changed here.

## Reproducibility

`analysis/biological_plateau_stage1/reproduce_all.sh` runs baseline, robustness,
context, validation, checks and figures deterministically (no random
simulations).  All tables, JSON metrics, findings and hashes are committed;
clean-checkout reproduction evidence is in `clean_checkout_evidence.json`.
