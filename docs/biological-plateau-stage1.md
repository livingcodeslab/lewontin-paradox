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

The Stage 7 coupling envelope (3e-6 diversity allowance in T and a 1e-6 per
decade diversity-slope allowance in T, which `baseline.py` converts to a beta
allowance `1e-6/(T ln 10)`; e.g. 1.32e-4 at T=0.00328446) was scaled from 0
to 1000× and both the T and beta components were propagated linearly.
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
assumption's leverage; they do not remove it.  The 1000×/10000× entries are
merely sampled sensitivity-grid upper bounds, not calculated thresholds: the
delivered classifier flips from excluded to unresolved at exact calculated
scales **714.240×** (`sw_g0.05_full`) and **1494.228×** (`sw_g0.178_full`);
`stage1_baseline_metrics.json` and `stage1_coupling_critical_scale.tsv` report
these under `critical_scale` and record sampled 1000×/10000× values separately
under `sampled_first_status_change_scale`.

## Minimal four-base model and biologically defensible ranges

The reduced minimal model keeps the four bases `W={A,T}`, `S={G,C}`, ordered
copying bias `q(a,r)=1/2+b_ar` with antisymmetric `b`, `b[S,W]=delta`,
`b[G,C]=g*sigma(t)`, `b[A,T]=0`, symmetric JC mutation `mu/3` to each other
base, copying-event budget `U`, shared symmetric sign flips at rate `lambda`,
`Ne=0.1 Nc` (`M=0.2 Nc`).  The autonomous W/S class frequency satisfies

\[
Lp = 2U\delta\,p(1-p) + \frac{2\mu}{3}(1-2p),\qquad
M\bigl[L(p^2)-2pLp\bigr] = p(1-p),
\]

and conditional on fixed `p` the within-S coordinate `v=x_G/p` has drift
`L_sigma v = 2U g p sigma v(1-v) + (mu/(3p))(1-2v)` with
`M[L_sigma(v^2)-2vL_sigma v]=v(1-v)/p`.  The static deterministic within-S
equilibrium solves `2U g p v(1-v) + (mu/(3p))(1-2v)=0`.  These equations are parameterized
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
| lambda (shared sign flips) | 2.224e-9 at g=.05 half-root | 0–cap | Exploratory: no direct measurement; `2Ugp` is a model-derived rate scale, not an empirical bound; mapped through dimensionless `lambda/(U g p*)`. |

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
* At observed GC 0.386–0.457, a mutation-only model (no copying) requires
  `eta=2p-1 = -0.228 to -0.086` (midpoint p=0.4215 gives `eta=-0.157`) and
  gives high-census total **0.737–0.748 > cap** (midpoint **0.743838**).
  These mutation-only `eta` values are admissible in [-1,1]; they still fail
  the diversity cap because neutral within-class mutation saturates.
* Holding p=0.4215 while retaining the baseline calibrated copying
  `delta=.178`, `U=7.87e-6`, `mu=4.609e-9` requires `eta=-222.51`, outside
  the physically admissible `eta in [-1,1]` (would require a negative W→S
  mutation rate).  Across the full 90-combination grid the `eta` required to
  hold observed mid-GC while retaining copying ranges from **−551.06 to
  −35.17**, and all 90 values are inadmissible; this is computed per grid
  model rather than using the baseline model.  This copying-required range is
  distinct from the mutation-only `eta` range above and must not be assigned
  to mutation-only nulls.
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
  symmetric mutation cannot yield `p<0.5`, and holding observed GC with
  copying retained requires an inadmissible `eta<-1` (range −551.06 to
  −35.17 across the grid; baseline −222.51); mutation-only observed-GC
  requires admissible eta=−0.228 to −0.086 but gives T=0.737–0.748>cap and
  therefore fails diversity instead.  The bare genome-wide equilibrium model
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
and pre-specified decision threshold.  Quantitative conversions and
feasibility calculations are in `stage1_plan_quantitative_checks.tsv` and
`stage1_persistence_power.tsv`:

* **P1 orientation persistence.**  The site-level transmission-excess estimand
  is `b_site = (n_G - n_C)/(2 n_total)` so that `P(G transmitted)=1/2+b_site`
  (no factor-of-two error), estimated separately in both reverse-complement
  orientations and across generations.  The reference threshold is the
  baseline static high-census cap `g_cap=0.013510013` (not the historical
  any-point 0.0131; evaluating g=0.0131 gives static `T=0.016869 > 0.01643`).
  The 30-event-per-site minimum is explicitly **pilot-only**: with 15 G and 15
  C transmissions its one-sided 95% exact upper bound is 0.1611 (n=300 gives
  0.0490), far above 0.013510.  **3,778 balanced independent transmissions**
  is only the minimum feasible count conditional on an exact 1,889/1,889
  split, giving a 95% upper bound 0.013509303 <=0.013510; it is not an
  adequately powered design because under true `b=0` the probability of
  satisfying that absolute-bias upper-bound rule at n=3,778 is only 1.30%.
  The acceptance statistic is the half-deviation `|n_G-n/2|<=d_max`,
  equivalently count difference `|n_G-n_C|<=2 d_max`.  With the same rule,
  50% power requires n=7,430 (`d_max=29`, equivalently `|n_G-n_C|<=58`), 80%
  power n=11,738 (`d_max=69`, `|n_G-n_C|<=138`) and 90% power n=14,858
  (`d_max=100`, `|n_G-n_C|<=200`); misreading 69 as a count-difference limit
  at n=11,738 gives only 47.58% power.  Stratified/two-orientation designs
  require hierarchical beta-binomial power simulation and allocation to each
  stratum.
  For a uniform persistent within-class bias, reject only when an adequately
  powered 95% upper bound on `|b_site|<0.013510` in both orientations/site
  strata; compatibility requires same-sign lower 95% bound above 0.013510 and
  persistence across generations.  Persistent site/orientation heterogeneity
  is distinct from event-wise cancellation: opposite signs across strata with
  supported magnitude (lower 95% bound >=0.013510 in each stratum) indicate
  persistent heterogeneity, not cancellation, do not reject the low-plateau
  mechanism, and require site-stratified modelling rather than a pooled
  average (there is no arbitrary pooled-average 0.005 rejection threshold).
  Event-wise cancellation is the separate null `b_event=(b_+ + b_-)/2=0` at
  the same event/site: exact zero bias gives W/S-only high-census T=0.501094.
  An adequately powered 95% upper bound on `|b_event|<0.013510` excludes the
  baseline threshold magnitude because subthreshold bias still yields
  T>0.01643 (e.g. g=0.01 gives T=0.021331), but **does not establish exact
  cancellation** or T~0.501094; supporting cancellation requires a bound
  demonstrating negligible effective bias/consistency with zero.
* **P2 copying versus mutation asymmetry.**  Mutation-only alternatives are
  evaluated against two **separate** nulls, because no single mutation-only
  null can both preserve the symmetric mutation spectrum and match the
  copying model's equilibrium class frequency.  Null A (symmetric mutation,
  eta=0) predicts p=0.5 and high-census T=0.75 and fails both baseline
  p*=0.998905 and observed GC.  Null B (matched class frequency, eta=2p*−1,
  0.997809 at baseline) matches p* only by near-unidirectional W->S mutation
  and still gives T=0.501094>cap; at observed GC 0.386–0.457 the mutation-only
  null requires admissible eta=−0.228 to −0.086 (midpoint −0.157) and gives
  T=0.737–0.748>cap.  The general mutation-only bound is
  `T=0.5+p(1-p)>=0.5` (always >cap; 0.501094 at matched p*); the stronger
  `>0.7` applies only in the observed-GC range.  The copying-required eta
  grid −551.06 to −35.17 (P3)
  belongs only to copying-plus-opposing-mutation, never to mutation-only
  nulls.  Joint likelihood/profile inference over
  (p, GC composition, T, GC-conserving pi_co) conditioned on census, core
  mask, recombination/conversion opportunity and mutation-spectrum covariates
  compares copying against null A and null B separately.  Parameter roles are
  model-specific (`stage1_p2_parameter_roles.tsv`): null A fixes eta=0 and
  g=0 (no free eta or g; no profiling); null B fixes g=0 and estimates/profiles
  eta only via eta=2p-1; the copying alternative frees g (profile likelihood
  and 95% CI) with eta fixed at the mutation-spectrum estimate when available,
  or profiles (g, eta) jointly only when both are identifiable with
  independent mutation-asymmetry information.  No elasticity-ratio
  conversion of a diversity slope to transmission bias is used;
  `beta_obs=d log(pi_co)/d log(O)` is descriptive only.  Copying-specific
  support requires the copying model to improve held-out joint predictive
  likelihood/BIC over both nulls separately and the profile 95% CI for `g`
  to exclude zero with lower bound >=0.013510, after passing pre-specified
  synthetic joint-likelihood recovery/coverage calibration.  The static-map
  monotonicity check (`rel error ~2e-14`) is structural only and is **not**
  validation of joint inference; if calibration fails or the CI covers the
  threshold, mark unresolved.
* **P3 joint GC composition.**  Predictive intervals for genome-wide GC,
  total diversity and `pi_co` are compared across clade/recombination strata.
  The bare genome-wide equilibrium model is rejected when the 95% predictive
  interval excludes observed GC: all 90 grid combinations exceed the observed
  0.386–0.457 range and require eta in **−551.06 to −35.17** (all <−1,
  inadmissible).  Rescue requires focal/spatial restriction, nonequilibrium
  dynamics or admissible opposing mutation/conversion with an estimated
  restriction fraction.
* **P4 within-class magnitude and switching.**  Longitudinal assays (>=10
  sites, >=30 informative events/site, replicated across two backgrounds) can
  test persistent `|g|`; the baseline cap threshold is `g_cap=0.013510`
  (grid range 0.00785–0.2081).  Short three-generation observations cannot
  resolve sign-flip rates 1e-10–1e-8 per generation: with zero observed
  switches the exact 95% upper bound is `lambda_upper_95=-ln(0.05)/N_exposures`.
  For zero-switch **compatibility** claims, required independent site-generation
  exposures are **1.1475e8** for the largest grid `lambda_max=2.61e-8`,
  **6.7347e8** for the baseline g=.05 root, and **1.5447e10** for the smallest
  grid `1.94e-10`; this grid range applies only for the two switching-grid
  magnitudes g=.05 and g=.178.  The baseline model at g=.014 has
  `lambda_max=5.8646e-11` (consistent with Stage 6), outside that grid range,
  and requires **5.1081e10** zero-switch exposures (`~5.11e10`).  A
  1e4-exposure study with zero switches has upper bound 3.0e-4 and is
  explicitly uninformative for `lambda~1e-8`.  Detection is
  different: for k>=1 observed switches the exact one-sided 95% Poisson lower
  bound is `lambda_lower_95=0.5*chi2.ppf(0.05,2k)/N_exposures`; one confirmed
  switch in N=1e4 gives **5.129e-6**, exceeding the largest modeled cap
  (2.61e-8) by ~196×.  Thus the zero-switch exposure minimum applies only to
  zero-switch upper-bound/compatibility claims, never to lower-bound
  exclusion when switches are observed.  Decision direction matters: an upper
  95% bound **below** `lambda_max(g)` supports switching compatibility, not
  exclusion; a 95% **lower** bound that **exceeds** `lambda_max(g)`
  establishes excessive switching and thereby excludes compatibility with the
  proposed low-plateau mechanism (it does not exclude excessive switching),
  regardless of N.  If the CI covers `lambda_max(g)`, or if k=0 and
  N<-ln(0.05)/lambda_max(g) so no upper bound below `lambda_max` can be
  established, the switching rate is unresolved.  For `|g|`, upper bound
  below `g_cap` rejects the baseline mechanism, lower bound above `g_cap`
  supports it, and CI coverage is unresolved.
* **P5 GC-conserving component.**  Compare conditional `pi_co` and its census
  elasticity to the genealogy-conditioned neutral null at matched total
  diversity over the 192 screened species and held-out clades (species/clade
  block bootstrap and PGLS).  Support requires the 95% CI of the conditional
  deficit to exclude zero and absolute reduction **>=0.0005** (feasible and
  below the sample's maximum possible mean conditional deficit
  `mean(pi_total-pi_co)=0.003448`; sample means `pi_total=0.004237`,
  `pi_co=0.000789`; the earlier 0.01 threshold was infeasible).  Reject
  copying attribution if the matched linked-selection/demographic null
  explains it.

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
counts 192/192 and 33/33 with source hash; orientation checks; quantitative
plan relationships (P1 b_site formula, g_cap/0.0131 check, exact power
n=30/300/3778/7430/11738/14858 including 1.30% power at n=3778, and
persistent-heterogeneity vs event-wise-cancellation rules; P2 separate
no-copying nulls including observed-GC eta=-0.228..-0.086 and T=0.737-0.748,
copy-required eta grid kept in P3, structural-only static monotonicity check
and no elasticity-ratio conversion; P4 zero-switch exposure formula and
minimum exposures, exact single-switch Poisson lower bound 5.129e-6 at N=1e4,
and directional decision rule; P5 feasible threshold against sample maximum
deficit); R script sample-size guard; and prediction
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
