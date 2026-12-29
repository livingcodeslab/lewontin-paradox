# Stage 1 — biologically resolved plateau baseline and minimal-model plan

This directory implements the first stage of the operator-directed dialectic
(`DIRECTION.md`, origin commit `78a7d98`; dialectic run
`d-20261229T121003-2056f532`).  It does not rewrite or replace the Stage 5–7
archives; it reads their audited tables and supplies the revised primary
classification, coupling-envelope dependence analysis, parameter-range
robustness screen, matched mutation/orientation alternatives, context checks
and testable predictions.

## Files

* `baseline.py` — reads `analysis/molecular_origins_stage7/stage7_stationary.tsv`
  and `stage7_scenarios.tsv`; computes the revised primary criterion
  (`T <= 0.01643` and `|beta| <= 0.1` with uncertainty) over the 4001-point
  dense spline grid, preserves the historical one-sided classifications as
  diagnostics, extracts correction-sign spans, and scales the coupling
  envelope to quantify reliance on its transfer assumption.
* `model.py` — generalized minimal four-base copying/mutation model with
  explicit `mu`, `U`, `delta`, `g`, `lambda`, `Ne/Nc=0.1`; reproduces the
  audited Stage 6 baseline to <1e-11 and provides high-census static/switching
  limits, lambda thresholds, mutation-asymmetry matching and composition checks.
* `robustness.py` — 90-combination grid over evidence-grounded `delta`, `mu`, `U`
  ranges, parameter elasticities, matched alternatives and GC check.
* `context.py` — orientation persistence check, benchmark-compatible aggregate
  summary, five concrete testable predictions, quantitative plan checks and
  persistence-exposure power table.
* `validation.py`, `checks.py` — independent numerical/analytic validation and
  executable assertions.
* `plot_stage1.R` — three vector PDF/PNG figures: classification and coupling
  dependence, parameter robustness/matched alternatives, and context checks.
* `reproduce_all.sh` — deterministic full reproduction from repository root.

## Key results

* Revised primary criterion (`T <= 0.01643`, `|beta| <= 0.1` with uncertainty)
  supports the five scenarios named in `DIRECTION.md`: permanent g=.014/.05/.178
  and half-root switching g=.05/.178, each over the full dense interval
  `[8, 13]` and both endpoints. Both full-root switching scenarios and
  W/S-only remain excluded. Old one-sided Stage 7 classifications
  (`unresolved`/`excluded`) are preserved unchanged as diagnostics.
* The support classification is unchanged over coupling-envelope scale 0–100×;
  at 1000× five scenarios change status (the transfer assumption is explicit;
  zero coupling is a diagnostic assuming zero approximation error, not proof
  of independence).  The Stage 7 coupling envelope is 3e-6 diversity allowance
  in T plus a 1e-6 per-decade diversity-slope allowance in T, converted to a
  beta allowance `1e-6/(T ln 10)` (1.32e-4 at T=0.00328446).  Minimum critical
  loss scale among supported scenarios is 157.15 (permanent g=.014, T
  ceiling); the other four exceed 544×.  Sampled 1000×/10000× changes are
  upper bounds only; exact excluded→unresolved flip scales are 714.240×
  (sw_g0.05_full) and 1494.228× (sw_g0.178_full), recorded as `critical_scale`
  with `sampled_first_status_change_scale` kept separate.
* Correction-sign diagnostics remain preserved: controlled below-limit
  approach spans Nc≤10^8.05 (permanent g=.014), Nc≤10^10 (half-root switching),
  Nc≤10^10.5 (full-root switching), and all Nc for W/S-only; high-census sign
  is unresolved inside the conservative envelope.
* Across 90 biologically defensible `(delta, mu, U)` combinations, equilibrium
  G+C frequency `p*` is 0.99308–0.99956—far above observed vertebrate GC
  0.386–0.457; holding observed mid GC under calibrated copying requires an
  inadmissible mutation-asymmetry parameters when copying is retained
  (baseline `eta=-222.5`; full 90-grid range −551.06 to −35.17, all
  inadmissible; negative W→S mutation).  Mutation-only (no copying) at
  observed GC 0.386–0.457 requires admissible `eta=2p-1=-0.228 to -0.086`
  and still gives high-census T=0.737–0.748>cap; at matched p* it requires
  `eta=0.997809` and T=0.5011>cap.  Event-wise orientation averaging returns
  to W/S-only T≈0.501; persistent within-site orientation retains
  T≈0.003285.  The 90-combination screen is a high-census level screen only,
  not finite-interval robustness.
* Five testable predictions with operational estimands, sampling/matching,
  uncertainty procedures and decision thresholds are in
  `stage1_testable_predictions.tsv`, with quantitative feasibility checks in
  `stage1_plan_quantitative_checks.tsv`, `stage1_p1_power.tsv` and
  `stage1_persistence_power.tsv`: P1 b_site=(n_G-n_C)/(2*n_total) uses
  g_cap=0.013510; pilot n=30 upper bound 0.1611 (pilot-only); n=300 0.0490;
  n=3778 is only minimum feasible precision conditional on exact balance
  (power 1.30% at true b=0, not adequately powered); acceptance statistic is
  half-deviation |n_G-n/2|<=d_max, equivalently count difference
  |n_G-n_C|<=2*d_max: 80% power needs n=11738 (d_max=69, |n_G-n_C|<=138),
  90% needs n=14858 (d_max=100, |n_G-n_C|<=200), 50% n=7430 (d_max=29,
  |n_G-n_C|<=58); misreading 69 as |n_G-n_C| gives only 47.58% power;
  P1 distinguishes persistent site/orientation heterogeneity (opposite signs
  across strata with supported magnitude; site-stratified model) from
  event-wise cancellation (within-event average b_event; exact zero gives
  T=0.501094; adequately powered upper bound |b_event|<g_cap excludes the
  baseline threshold magnitude but does not establish exact cancellation or
  T~0.501094, since g=0.01<g_cap gives T=0.021331), with no arbitrary pooled
  0.005 threshold.  P2 compares copying separately to two mutation-only nulls:
  symmetric mutation (eta=0, p=0.5, T=0.75) fails composition and p*, while
  matched-p mutation asymmetry (eta=0.997809 baseline, T=0.5011>cap; observed
  GC 0.386-0.457 eta=-0.228..-0.086, T=0.737-0.748>cap) fails diversity; the
  general mutation-only bound is T=0.5+p(1-p)>=0.5 (0.501094 at matched p*),
  with >0.7 applying only at observed GC; the copy-required eta grid
  -551.06..-35.17 is P3 only, not mutation-only.
  Parameter roles in `stage1_p2_parameter_roles.tsv`: null A fixes eta=0 and
  g=0 (no free eta or g); null B fixes g=0 and profiles eta only; copying
  alternative frees g (profile CI) with eta fixed when available or jointly
  profiled only if both identifiable.  Static-map monotonicity check (rel
  error 2.15e-14) is structural only, not joint-inference validation;
  synthetic joint-likelihood recovery/coverage calibration is required; no
  elasticity-ratio conversion is used.  P4 zero-switch
  exposure boundary -ln(.05)/lambda requires >=1.1475e8 exposures for largest
  lambda_max and 1.5447e10 for smallest (grid range only for switching-grid
  magnitudes g=.05 and g=.178); baseline g=.014 root 5.8646e-11 outside that
  range requires 5.11e10 zero-switch exposures; one confirmed switch in N=1e4 gives
  one-sided 95% Poisson lower bound 5.129e-6 > largest cap by 196x, so
  detected switches can establish excessive switching without the zero-switch
  exposure minimum; lower 95% bound above lambda_max establishes excessive
  switching and excludes compatibility with the proposed low-plateau
  mechanism (not exclusion of excessive switching), upper bound below
  lambda_max supports zero-switch compatibility, and only CI coverage or
  zero-switch insufficient exposure for the upper bound is unresolved;
  P5 threshold 0.0005 is feasible below sample max possible mean deficit
  0.003448.  Benchmark-compatible
  `swdef_audit/figure_data_species.tsv` context: 192/192 screened
  census-bearing species below cap (median `pi_total=0.003202`), including
  33/33 in the target census range (median 0.006114); not a model fit.

## Reproduce

```bash
cd /moosefs/erikg/lewontin-paradox
bash analysis/biological_plateau_stage1/reproduce_all.sh
```

No random simulations are used in Stage 1; all outputs are deterministic.
PDFs are Cairo-rendered and excluded from hash comparisons.
