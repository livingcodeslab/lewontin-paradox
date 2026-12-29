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
All primary statuses are unchanged over coupling scale 0–100×.  At scale
1000× **five** scenarios change status (`permanent_g0.014`,
`permanent_g0.178`, `sw_g0.05_full`, `sw_g0.05_half`, `sw_g0.178_half`), so
the claim of invariance does not extend to 1000×.  Zero coupling is a
diagnostic that assumes zero approximation error, not proof that
classification is independent of the transfer assumption.  Analytic
support-loss critical scales among supported rows are **157.15×** (permanent
g=.014, T ceiling), **755.79×** (permanent g=.178, beta ceiling), **1397.29×**
(permanent g=.05, beta ceiling), **927.13×** (sw_g0.05_half, beta ceiling),
and **544.73×** (sw_g0.178_half, beta ceiling).  These quantify the
assumption's leverage; they do not remove it.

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

**High-census level screen across 90 `(delta, mu, U)` combinations.** This
is a reduced large-census necessary-condition screen, not a finite-interval
plateau robustness calculation: it cannot establish `T<=0.01643` and
`|beta|<=0.1` across Nc=1e8–1e13 for each grid point without full
finite-population solves.  The screen gives `p*` in **0.993084–0.999558**.
Static high-census `T<=0.01643` holds for 27/90 combinations at g=.014
(30.0%), 80/90 at g=.05 (88.9%), and 89/90 at g=.178 (98.9%).  The static cap
threshold ranges from `g=0.00785` to `g=0.2081` (median 0.0196).  Finite
switching roots exist for 80/90 combinations at g=.05 (`lambda_max`
1.94e-10–6.33e-9; dimensionless `rho=lambda_max/(U g p*)`
5.56e-4–1.45e-2) and 89/90 at g=.178 (`lambda_max` 1.37e-9–2.61e-8; rho
1.11e-3–1.68e-2).  These fractions show strong parameter sensitivity in the
level screen alone; they do not certify finite-interval containment for any
grid point.  Baseline high-census elasticities (table
`stage1_parameter_elasticities.tsv`) are modest for delta (e.g. −0.14 to
−0.67 static; −0.19 to −0.21 switching) and larger in magnitude for mu
(+0.32 to +1.00), U (−0.96 to −1.00), g (−0.33 to −0.85) and lambda (+0.45
to +0.64), showing which parameters dominate uncertainty.

### Copying preference versus asymmetric mutation (matched alternatives)

* At baseline `p*=.998905`, a mutation-only model (no copying preference)
  matching this class frequency requires class mutation asymmetry
  `eta = 2p*-1 = 0.997809` (near-unidirectional mutation), yet its high-census
  diversity is **0.501094 > cap** because neutral within-class mutation
  saturates; mutation asymmetry shifts class frequency but cannot produce the
  low within-class ceiling.
* At observed GC mid 0.4215, mutation-only asymmetry gives `eta=-0.157` and
  high-census total **0.743838 > cap**.
* Holding p=0.4215 while retaining the baseline calibrated copying
  `delta=.178`, `U=7.87e-6`, `mu=4.609e-9` requires `eta=-222.51`, outside
  the physically admissible `eta in [-1,1]` (would require a negative W→S
  mutation rate).  Across the full 90-combination grid the required `eta`
  ranges from **−551.06 to −35.17**, and all 90 values are inadmissible; this
  is computed per grid model rather than using the baseline model.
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
  an inadmissible `eta<-1` (range −551.06 to −35.17 across the grid; baseline
  −222.51).  The bare genome-wide equilibrium model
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
* **Benchmark-compatible aggregate context (not a fit).** The core-masked
  species summaries in `results/vgp500/v1/swdef_audit/figure_data_species.tsv`
  give **192/192 screened census-bearing species below 0.01643** (median
  `pi_total=0.003202`, range 1.82e-5–0.0164267), including **33/33 in the
  target census range 1e8–1e13** (median 0.006114, range 0.000192–0.014966).
  These are species summaries, not windows, and are mask-compatible with the
  four-base benchmark.  Earlier indel-inclusive `analysis_dataset_*` summaries
  are not used for this comparison because they include indels and have a
  different unit.  Values, filter definitions and SHA-256 provenance are in
  `stage1_aggregate_observations.tsv`.

## Testable predictions and analysis plan

Five decisive tests are recorded in `stage1_testable_predictions.tsv`, each
with an operational estimand, sampling/matching rule, uncertainty procedure
and pre-specified decision threshold:
P1 orientation persistence requires site-level within-class transmission
excess in both reverse-complement orientations (>=10 sites, >=30 informative
events/site; hierarchical beta-binomial 95% CIs; reject if upper bound
|b|<0.0131 in both orientations or opposite signs with orientation-averaged
|b|<0.005; compatibility only if lower 95% bound exceeds 0.0131 and sign
persists).  P2 copying versus mutation asymmetry contrasts matched
mutation-spectrum and transmission estimates (species/clade block bootstrap
and phylogenetic GLS; reject mutation-only if no eta in [-1,1] jointly gives
T<=cap, |beta|<=0.1 and observed GC at 95% confidence; copying signal requires
a conditional copying-opportunity association with pi_co whose 95% CI excludes
0 and magnitude reaches g>=0.0131).  P3 joint GC composition requires
predictive intervals for genome-wide GC, total diversity and pi_co across
clade/recombination strata; reject the bare genome-wide equilibrium model when
the 95% predictive interval excludes observed GC (all 90 grid combinations do;
required eta -551.06 to -35.17).  P4 within-class threshold requires
longitudinal/resegregation estimates of persistent |g| and sign-flip lambda
(>=3 generations, >=20 informative events/site-generation; hierarchical
Markov/beta-binomial 95% intervals; reject below 0.00785-0.0131 or above
lambda_max 1.94e-10-2.61e-8 depending on g/parameters).  P5 GC-conserving
component test contrasts conditional pi_co and its census elasticity against
the genealogy-conditioned neutral null in the 192 screened species plus held-out
clades (species/clade bootstrap and PGLS; support only if 95% CI of the
conditional deficit excludes 0 and absolute reduction >=0.01; reject copying
attribution if the matched linked-selection/demographic null explains it).
These rules are proposed and not yet applied; they prioritize direct
persistent transmission assays, matched copying-vs-mutation contrasts and
joint GC/diversity predictions rather than further precision on the sign of
vanishing finite-population corrections.

## Validation, formalization and limitations

`validation.py` and `checks.py` assert: generalized vs Stage 6 baseline max
difference `7.63e-12`; equilibrium residual `<1.9e-18`; independent linear vs
cubic classification agreement; all five supported critical scales verified
just below/above threshold; coupling statuses unchanged 0–100× and five
changes at 1000×; all 90 parameter combinations and matched alternatives
(including per-grid eta formula and range); benchmark-compatible aggregate
counts 192/192 and 33/33 with source hash; orientation checks; and prediction
completeness/operational-plan columns.  `stage1_metrics.json` records the
principal numeric summary.

The Lean file `lean/src/LewontinParadox/BiologicalPlateauStage1.lean` formalizes
the two-sided criterion implication from the old one-sided criterion,
positivity of the class-drift at and below 1/2 for positive copying bias
(so deterministic equilibrium cannot be ≤1/2), the mutation-only high-census
lower bound `T=1/2+p(1-p)≥1/2 > cap`, and monotonicity of the support
constraint under coupling-envelope scaling.  Build evidence and any fresh
non-cached blocker are recorded in `lean_build_evidence.json`.

Limitations: the robustness grid uses high-census reduced stationary limits
as a necessary-condition level screen, and therefore cannot establish
finite-interval plateau robustness across the grid; the conditional-slice
coupling envelope is transferred from Stage 7 validation points and is an
explicit assumption (zero coupling only diagnoses the zero-approximation
case); the bare model's GC composition conflicts with observed vertebrate
GC; direct persistent within-class bias remains unmeasured; the empirical
decision rules are proposed, not executed; and no
manuscript/supplement/release files are changed here.

## Reproducibility

`analysis/biological_plateau_stage1/reproduce_all.sh` runs baseline, robustness,
context, validation, checks and figures deterministically (no random
simulations).  All tables, JSON metrics, findings and hashes are committed;
clean-checkout reproduction evidence is in `clean_checkout_evidence.json`.
