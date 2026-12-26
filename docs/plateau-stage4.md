# Stage 4 — high-census tail calibration after conditioning on total diversity and a restricted share-slope intervention

Dialectic run `d-20261226T115637-574a0569`, stage 4. This is an internal
research artifact. `manuscript-content.typ`, `supplement-content.typ`, release
tags and public deposits remain unchanged. The audited holdouts were already
inspected in Stages 2 and 3; Stage 4 is therefore a diagnostic/descriptive
analysis, not a preregistered confirmatory test.

## 1. Question

Stage 3 found that high-census GC-conserving (`pi_co`) upper-tail
undercoverage was reduced only partly by holding the fitted total spread
constant beyond the training census range: in the legacy 109-taxon threshold
holdout, q90/q95 coverage moved from `0.6514/0.7890` to `0.7339/0.8257`,
still below nominal `0.90/0.95`. Stage 4 asks whether that undercoverage
persists after accounting for observed total diversity, decomposes the
exceedance probability into conditional-model and observation-level terms,
and tests one restricted predictive intervention motivated by the conditional
logit-`p` residuals.

The model retains `k=0`, `T=Y` and the exact composition
`pi_ch=pT`, `pi_co=(1-p)T`, `pi_total=T`. The comparison models are:

* `continuing_growth`: the Stage 2/3 fitted joint model with continuing
  `sigma_T(x)` and `sigma_p(x)`;
* `held_T`: the Stage 3 held-total-variability diagnostic, with `sigma_T(x)`
  held at `sigma_T(x_max)` beyond the outer training boundary and location
  trends, `sigma_p(x)` and `rho` continuing;
* `corrected`: the continuing model with a slope added to the conditional
  mean of `logit p` given `T` and `Nc` beyond the outer training boundary.

## 2. Derivation

Write `x=log10(Nc)-7`. Under a model variant `M`,

`T = 10^{mu_T(x)+sigma_T^M(x) Z_T}`, `logit p` has conditional distribution
given `T` and `Nc=x`,

`logit p | T,Nc ~ N(mu_P^M(x)+sigma_P(x) rho z_T^M(x), sigma_P(x)^2(1-rho^2))`,

where `z_T^M(x)=(log10 T-mu_T(x))/sigma_T^M(x)`. For `continuing_growth`,
`sigma_T^M=sigma_T` and `mu_P^M=mu_P`; for `held_T`, `sigma_T^M(x)=sigma_T(x)`
for `x<=x_max` and `sigma_T(x_max)` for `x>x_max`; for `corrected`,
`mu_P^M(x)=mu_P(x)+gamma max(0,x-x_max)`, with `sigma_T`, `sigma_p`, `rho`
and the marginal `T` distribution unchanged. The correction leaves
conditional variance `sigma_P(x)^2(1-rho^2)` intact and changes no in-support
prediction.

### Forecast and conditional exceedance

For each component and forecast level `tau` in `{0.90,0.95}`, let
`Q=Q_M(component,tau,x)` be the deterministic joint-model quantile computed
with the approved Stage 3 engine. Define

`g_M(T_obs;Q,x) = Pr_M(component > Q | T=T_obs, Nc=x)`.

Explicitly:

* `pi_total`: `g=I(T_obs>Q)`;
* `pi_ch`: `g=1-Phi((logit(Q/T_obs)-m_M(T_obs,x))/s_M(x))`, with `g=1` if
  `Q/T_obs<=0` and `g=0` if `Q/T_obs>=1`;
* `pi_co`: `g=Phi((logit(1-Q/T_obs)-m_M(T_obs,x))/s_M(x))`, with `g=1` if
  `1-Q/T_obs>=1`, `g=0` if `1-Q/T_obs<=0`, and otherwise the displayed
  expression, where
  `m_M(T,x)=mu_P^M(x)+sigma_P(x) rho z_T^M(x)` and
  `s_M(x)=sigma_P(x) sqrt(1-rho^2)`.

For every observation, component, quantile and model the exact decomposition is

`I(component>Q)-(1-tau) = [g_M(T_obs)-(1-tau)] + [I(component>Q)-g_M(T_obs)]`.

The first bracket (`term_conditional`) is the conditional-model calibration
term relative to the nominal exceedance; the second (`term_residual`) is the
observation-level residual. The decomposition is model-relative: neither term
is a causal effect, and the residual can combine model misspecification,
omitted variables and sampling variation.

Independence check: integrating `g_M(T)` over the fitted marginal distribution
of `T` must return the nominal exceedance `1-tau`,
`E_{T~f_T^M}[g_M(T;Q,x)] = 1-tau`. This was verified for every
outer-fold taxon, model, component and q90/q95 forecast.

### Restricted predictive intervention and training-only slope

For an outer training set with `x_max`, the corrected conditional mean adds
`gamma max(0,x-x_max)`. The slope is estimated exclusively inside that outer
training set from one frozen forward-census split: `x_cut` is the 75th
percentile of training `x`; `inner_train={x<=x_cut}` and
`inner_forward={x>x_cut}`. A Stage 2 joint model is refit on `inner_train`;
for each forward taxon the conditional logit-`p` residual is

`r = logit(p_obs) - [mu_P^inner(x)+sigma_P^inner(x) rho_inner z_T^inner(x)]`,

and with `d=max(0,x_forward-max(x_inner_train))`, the frozen slope estimator is
OLS through the origin `gamma = sum(d r)/sum(d^2)`. Minimum support is 40
inner-training and 15 inner-forward taxa; otherwise `gamma=0` fallback. The
slope is applied only beyond the outer training `x_max`; held-out totals are
predicted and integrated over rather than substituted from observations.

### Frozen protocol, uncertainty, margins and decision rules

`analysis/plateau_stage4/stage4_design.json` freezes the estimands, inner
split, estimator, fallback, numerical tolerances, uncertainty procedure,
comparison margins and decision rules. Paired uncertainty uses 500 paired
bootstrap replicates (seed `20261232`), with outer-fold cluster bootstrap for
equal-fold summaries and stratified within-fold observation bootstrap for
observation-pooled summaries; 95% percentile intervals are reported.

The numerical tolerances are: decomposition identity `1e-12`, integration
`1e-4`, and unchanged total/in-support predictions `1e-12`. The Stage 3
deterministic quantile engine is reused unchanged. The initial Gauss-Hermite
marginal integration check proved numerically insufficient for sharp `pi_ch`
transitions (`0.0148` error in a pre-full-run single-fold implementation
check); the final frozen fallback uses transition-centred composite
Gauss-Legendre panels (order 12, convergence checked against order 8) over
`Z_T`, independent of the Stage 3 conditional-on-`Z_p` forecast engine. All
frozen estimands, splits, margins, tolerances and decision rules were unchanged
by this numerical fallback. Freeze provenance is recorded in
`analysis/plateau_stage4/stage4_design_provenance.json`: the current design
SHA-256 is recorded, the pre-pilot design text is reconstructed in
`stage4_design_prepilot_reconstructed.json`, and the limitation that the
original pre-pilot file was not separately committed before the numerical
fallback is explicitly acknowledged.

The favourability rule is deliberately strict: in both masks and in both
primary regions (`extrapolating` and each mask's `Nc>=1e7` threshold
holdout), at least one of q90/q95 `pi_co` absolute coverage gaps must fall by
at least `0.02`, neither q90/q95 `pi_co` relative loss may worsen by more than
`0.02`, no `pi_ch`/`pi_total` component may worsen relative loss by more than
`0.05` or coverage gap by more than `0.05`, and six-quantile mean loss harm
must be at most `0.05`. The primary comparator is `continuing_growth`; results
against `held_T` are reported separately. Both equal-fold and
observation-pooled summaries must satisfy the rule before favouring the
correction. Failure yields a negative or inconclusive verdict.

## 3. Validation and inner-split estimates

`analysis/plateau_stage4_checks.py` passes. At the model/output level:

* decomposition identity maximum absolute error `1.11e-16`;
* marginal integration maximum absolute error `7.25e-8` (order-8 vs order-12
  panel step `7.73e-6`); direct SciPy-quadrature checks at representative
  threshold taxa give maximum error `5.36e-8`;
* corrected minus continuing `pi_total` maximum absolute difference `0.0`;
  corrected minus continuing in-support maximum absolute difference `0.0`;
  all predicted quantiles are nonnegative, nondecreasing, and components never
  exceed total (maximum excess `0.0`);
* minimum predicted quantile is `3.70335e-5` and minimum adjacent-quantile
  step is `2.99870e-5` (both strictly positive);
* baseline reconciliation to the Stage 3 fold-score table across 1,032 rows has
  maximum absolute error `1.11e-16`;
* paired-bootstrap regression checks recompute every equal-fold and
  observation-pooled point estimate from fold-level contrasts and match all
  360 equal-fold rows to `1e-12`; the remaining 186 zero-width equal-fold
  intervals are restricted to constant-difference rows (chiefly unchanged
  total predictions), not the previously broken split/group-degenerate lookup.

All 30 Stage 2 fit training sets (28 outer holdout-training sets plus the
two full-sample fits) yielded an admissible inner split (no fallback); only the
28 holdout-training sets enter held-out fold evaluation. Inner-training `n` ranges `56–192`, inner-forward `n` `19–64`. Estimated slopes
range `-0.2450` to `+0.0258` (median `-0.1709`; 28 negative, 2 positive; the
two positive values are the `census_holdout/nc_ge_1e7` folds at `0.0258`
legacy and `0.0247` current-PAF), with nominal OLS standard errors
`0.0186–0.3703` (median `0.0263`). Thus the training residuals generally
favour a negative share-mean correction with increasing forward census, but
the two threshold-holdout folds reverse that sign.

## 4. Results

### 4.1 Conditional decomposition: undercoverage persists after conditioning on observed total diversity

For equal-fold means of `pi_co` (`Q` forecast at each model's own quantile):

| mask / region / model | tau | mean exceedance | mean `g` | term A | term B | LHS |
|---|---:|---:|---:|---:|---:|---:|
| legacy threshold, continuing | 0.90 | 0.3486 | 0.2102 | +0.1102 | +0.1385 | +0.2486 |
| legacy threshold, continuing | 0.95 | 0.2110 | 0.0999 | +0.0499 | +0.1111 | +0.1610 |
| legacy threshold, held_T | 0.90 | 0.2661 | 0.1475 | +0.0475 | +0.1185 | +0.1661 |
| legacy threshold, held_T | 0.95 | 0.1743 | 0.0418 | -0.0082 | +0.1325 | +0.1243 |
| current threshold, continuing | 0.95 | 0.2110 | 0.1240 | +0.0740 | +0.0870 | +0.1610 |
| current threshold, held_T | 0.95 | 0.1560 | 0.0454 | -0.0046 | +0.1106 | +0.1060 |
| legacy extrapolating, continuing | 0.95 | 0.1551 | 0.0451 | -0.0049 | +0.1100 | +0.1051 |
| legacy extrapolating, held_T | 0.95 | 0.1300 | 0.0265 | -0.0235 | +0.1036 | +0.0800 |
| current extrapolating, continuing | 0.95 | 0.1658 | 0.0692 | +0.0192 | +0.0965 | +0.1158 |
| current extrapolating, held_T | 0.95 | 0.1323 | 0.0331 | -0.0169 | +0.0992 | +0.0823 |

Observation-pooled decomposition terms are in
`stage4_decomposition_summary.tsv`; they show the same qualitative result
(e.g. legacy threshold q95 continuing term A `+0.0499`, term B `+0.1111`;
held_T term A `-0.0082`, term B `+0.1325`). In the threshold holdout and
extrapolating regions, empirical exceedance remains far above nominal under
both models. `held_T` moves term A toward zero or negative, especially at
q95, but term B remains large (`+0.10` to `+0.13`) and the total LHS remains
positive. Therefore high-census `pi_co` tail undercoverage persists after
accounting for observed total diversity: it is not removed by replacing
`T_obs` with the model-conditional exceedance `g_M(T_obs)`.

### 4.2 Conditional logit-`p` residual diagnostics

Standardized conditional residuals `r_std` have location and dispersion far
from standard normal across all regions (full table in
`stage4_residual_summary.tsv`). For legacy `threshold_holdout`, continuing
`mean=-3.91`, `median=-1.93`, `sd=7.63`, `IQR=3.23`, Pearson correlation with
`z_T` `-0.099`, OLS slope on `z_T` `-0.547`; `held_T` gives
`mean=-3.91`, `median=-1.93`, `sd=7.63`, correlation `-0.032`, slope `-0.201`.
For legacy extrapolating, continuing `mean=-2.69`, `sd=5.08`, correlation
`-0.064`, slope `-0.257`; `held_T` `mean=-2.69`, `sd=5.08`, correlation
`-0.021`, slope `-0.097`. Current-PAF threshold residuals have `mean=-2.82`,
`sd=5.00` (continuing) and `mean=-2.83`, `sd=5.03` (`held_T`). Negative
location means observed `p` is lower than the conditional model predicts,
which pushes `pi_co=(1-p)T` high; dispersion remains very large, and the
association with standardized total diversity is modest. This is evidence of
conditional misspecification beyond a simple location shift in `T`; it is
model-relative residual diagnostics, not causal attribution.

### 4.3 Restricted slope intervention

Correction versus deterministic continuing growth is component-, region-,
aggregation- and mask-dependent. In the equal-fold `extrapolating` region,
the correction worsens `pi_co` q90/q95 loss by `+20.29%/+10.92%` (legacy) and
`+16.18%/+10.61%` (current-PAF). In the 109-taxon legacy threshold holdout it
worsens q90/q95 loss by `+4.56%/+6.48%` and worsens coverage slightly
(`0.6514/0.7890` to `0.6422/0.7798`); in the current threshold holdout it
worsens loss by `+4.68%/+6.32%` with unchanged coverage (`0.6606/0.7890`).

Observation-pooled results differ by aggregation. In extrapolating regions,
correction improves pooled `pi_co` q95 loss by `-17.38%` legacy and `-6.20%`
current-PAF and improves pooled coverage by `+4.41` and `+2.03` points
(paired bootstrap q95 loss differences `-2.7e-5` CI `[-4.9e-5,-0.8e-5]` and
`-1.1e-5` `[-2.0e-5,-0.2e-5]`; coverage differences `+0.0441` `[0.0186,0.0678]`
and `+0.0203` `[0.0068,0.0373]`). These gains do not reproduce in the
threshold holdout: there the correction worsens q90/q95 loss by
`+4.56%/+6.48%` (legacy) and `+4.68%/+6.32%` (current-PAF), and gives coverage
difference `-0.0092` legacy `[-0.0275,0.0000]` and `0.0000` current
(`paired_uncertainty.tsv`); the bootstrap intervals for pooled loss exclude
zero harm. Against `held_T`, correction worsens loss in every primary
region/mask/aggregation, e.g. legacy threshold q95 `+0.000087` (CI
`[0.000039,0.000144]` pooled) and coverage `-0.0459` `[-0.0826,-0.0092]`.
Six-quantile `pi_co` mean loss is also worse under the correction in
equal-fold extrapolating/threshold summaries (legacy extrapolating
`0.000235` vs `0.000222`; legacy threshold `0.000232` vs `0.000226`;
current extrapolating `0.000239` vs `0.000232`; current threshold `0.000231`
vs `0.000225`), while some observation-pooled extrapolating six-quantile
losses improve (`0.000181` vs `0.000198` legacy; `0.000202` vs `0.000208`
current). The intervention does not satisfy the prespecified requirement that
calibration and loss improvements reproduce across masks and both primary
regions.

### 4.4 Census interval and cutoff sensitivity

Using the three audited 89-interval endpoint fits and four audited cutoff
fits with the same inner 75% split/slope estimator gives: interval slopes
`-0.2106` (point), `-0.2191` (low), `-0.1872` (high); cutoff slopes
`-0.2106` (`Nc>=1e4`), `-0.1674` (`1e5`), `-0.1247` (`1e6`), `-0.0711`
(`1e7`); all 7 fits have no fallback, and corrected/held_T predictions are
identical to continuing in-sample (maximum absolute difference `0.0`) because
no dataset value exceeds its own maximum. In-sample `pi_co` q95 coverage is
`0.949–0.959` and integration error is at most `1.80e-8`
(`stage4_census_sensitivity_*.tsv`). These are sensitivity diagnostics only,
not independent holdout comparisons, and were not used in the decision rule.

## 5. Decision, verdict and reporting recommendation

The frozen decision rule returns **`negative`** overall (both equal-fold and
observation-pooled, and against both `continuing_growth` and `held_T`):
calibration/loss criteria fail in the threshold holdout for both masks
(`calibration_pass_all=false`). Against `continuing_growth`, the component
guard fails specifically in the legacy equal-fold extrapolating comparison;
current-PAF equal-fold and both observation-pooled extrapolating comparisons
pass the guard, and both threshold comparisons pass it. Against `held_T`, the
guard fails in both threshold holdouts (and in current-PAF observation-pooled
extrapolating). The observation-pooled extrapolating comparison alone shows
some `pi_co` losses improving, but this is aggregation-dependent and does not
reproduce in the threshold holdouts; it is not sufficient under the
prespecified rule.

**Rule qualification.** The frozen rule required at least one q90/q95 `pi_co`
calibration-gap reduction of `>=0.02` and bounded loss harm (`<=0.02`), but as
written allowed both tail losses to worsen up to 2% without requiring actual
loss improvement. The audit-qualified strict criterion additionally requires
at least one q90/q95 `pi_co` relative loss to be negative in every mask ×
region × aggregation. `stage4_decision.json` records both
`overall=negative` and `strict_overall=negative`; the strict criterion leaves
the negative verdict unchanged, and `stage4_decision_evaluation.tsv` includes
the strict-pass columns.

Scientific conclusions:

1. **High-census GC-conserving tail undercoverage persists after accounting
   for observed total diversity.** The decomposition's residual term is large
   and positive under both continuing growth and `held_T`; conditioning on
   observed `T` does not remove the exceedance problem, and `held_T` moves
   only the conditional-calibration term toward nominal.
2. **Conditional logit-`p` residuals show strong location and dispersion
   misspecification.** Mean residuals are negative and standard deviations are
   several times larger than a standard-normal conditional residual; this is
   model-relative attribution and does not identify a biological mechanism.
3. **The restricted share-slope intervention is not supported.** It fails
   threshold calibration/loss and has aggregation-dependent effects; even
   where pooled extrapolating loss improves, the equal-fold loss and threshold
   holdout degrade, and it is worse than `held_T`.
4. **Reporting recommendation.** High-census upper-tail uncertainty should be
   reported as extrapolation-sensitive and component-specific, with q90/q95
   coverage and loss reported under both continuing and held-total-variability
   sensitivity, equal-fold and observation-pooled aggregation, and explicit
   acknowledgement that residual misspecification remains. Do not present the
   Stage 4 correction or any tail sensitivity as biological identification.

## 6. Reproducibility, files and claim boundaries

Run from the repository root:

```sh
python3 analysis/plateau_stage4.py
python3 analysis/plateau_stage4_sensitivity.py
python3 analysis/plateau_stage4_checks.py
```

The frozen protocol is `analysis/plateau_stage4/stage4_design.json`. Principal
outputs under `analysis/plateau_stage4/` are `stage4_inner_splits.tsv`,
`stage4_predictions.tsv`, `stage4_decomposition_terms.tsv`,
`stage4_decomposition_summary.tsv`, `stage4_conditional_residuals.tsv`,
`stage4_residual_summary.tsv`, `stage4_fold_scores.tsv`,
`stage4_six_quantile_fold_scores.tsv`, `stage4_region_summary.tsv`,
`stage4_threshold_holdout.tsv`, `stage4_paired_uncertainty.tsv`,
`stage4_integration_checks.tsv`, `stage4_validation.json`,
`stage4_decision_evaluation.tsv`, `stage4_decision.json`,
`stage4_census_sensitivity_*`, `stage4_design_provenance.json`,
`stage4_design_freeze_evidence.json`, `stage4_design_prepilot_reconstructed.json`
and the extracted command evidence files; reproducibility notes are in
`analysis/plateau_stage4/README.md`, and the dialectic discovery note is
`.pi/dialectic/runs/d-20261226T115637-574a0569/discoveries/stage-4.md`.
`analysis/plateau_stage4_checks.py` passes all identity, integration,
unchanged-prediction, ordering, coherence, slope-recomputation and direct
SciPy-quadrature checks.

No manuscript, supplement, release tag or public deposit was modified. All
findings are model-relative diagnostics; existing claims and qualifications
are preserved, and no causal or biological mechanism is claimed.
