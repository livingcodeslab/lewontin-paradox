# Stage 2 — joint history–clock and mutation-spectrum model

Dialectic run `d-20261226T115637-574a0569`, stage 2. Repository snapshot
`9dc5cb0` (branch `research/plateau-dialectic-2026-12`). This is an internal
research report; it leaves `manuscript-content.typ`, `supplement-content.typ`,
release tags and public deposits unchanged.

## 1. Derivation and model

Let `T` be a positive shared diversity scale and `p` the GC-changing share.
The observed components are defined by exact identities

`pi_total = T`, `pi_ch = p T`, `pi_co = (1 - p) T`, with `0 < p < 1`.

### History, clock and mutation input

For a neutral low-divergence locus with shared genealogy, write
`T ≈ 2 M H`, where `M` is mutation input (total mutation rate or class sum)
and `H` is the shared genealogical/clock factor (effective pair-time scale).
A symmetric mutation spectrum gives `p ≈ M_ch / (M_ch + M_co)`; GC-biased
conversion, context dependence or within-class mutation can also enter `p`.
This decomposition is an interpretation, not an identification: the survey
measures `pi_total`, `pi_ch` and `pi_co`, hence `T` and `p`, but not `M`, `H`
or the conversion bias separately. The reduced-form model below is therefore
a generative description of `T` and `p`; physical interpretation of `M`, `H`
and mutation-spectrum variation requires independent measurements.

We use `x = log10(Nc) - 7` and the joint Gaussian location-scale model

`log10 T = a_T + b_T x + exp(c_T + d_T x) Z_T`  
`logit p = a_p + b_p x + exp(c_p + d_p x) Z_p`

with `(Z_T, Z_p)` bivariate standard normal with correlation `rho`. The
marginals are fitted on training taxa by pinball loss on the grid
`{0.10, 0.25, 0.50, 0.75, 0.90, 0.95}` (linear location, positive log-linear
spread); `rho` is the correlation of training standardized residuals. This
is a reduced form in which history, mutation input and their census-dependent
variation can enter `b_T, d_T, b_p, d_p`; it does not assign separate
identities to `H` and `M`.

### Ordered, coherent predictions

For each taxon we draw a fixed deterministic bivariate-normal sample
(`seed 20261226`, `2048` draws), obtain `T` and `p`, and form `pi_ch = pT`
and `pi_co = (1-p)T` in every draw. Quantile predictions are empirical
quantiles of those same draws. Thus the component identities hold draw by
draw, ordered quantiles hold by construction, and component predictions are
not sums of separately fitted marginal quantiles. The feature scale is not
saturated: with `b_T > 0`, `log10 T` has positive location slope, so
diversity remains unbounded as `Nc` grows. The upper-quantile slope is

`d Q_q(log10 T | x) / dx = b_T + d_T exp(c_T + d_T x) z_q`.

A negative `d_T` reduces high-quantile slopes relative to the median and can
produce a finite-range shallow upper edge while `b_T > 0` preserves eventual
growth. Component slopes additionally contain `(1-p) d logit(p)/dx` for
`pi_ch` and `-p d logit(p)/dx` for `pi_co`, so comparable flattening in
GC-conserving diversity can arise from shared `T` spread and/or a changing
share `p`.

The matched saturating alternative applies `T_cap = Y / (1 + Y/A)` to the
unbounded latent scale `Y = T`, leaves `p` unchanged, and learns `A` on
training taxa only; `A = infinity` is the non-saturating baseline.

### Identifiability and observable

`T` and `p` are observed up to measurement error, but `H`, `M` and mutation
class rates are not separately identified from one individual per taxon.
`rho` is weakly estimated (full legacy `rho = 0.067`; current-PAF
`rho = -0.074`); a cap scale `A` is not identified when the fitted value is
far above observed responses or at infinity. An independently measurable
diagnostic is the three-cut transition / GC-changing transversion /
GC-conserving transversion ordering and implied mutation shares from
`docs/plateau-alternatives.md` §2. Using committed columns
(`joint_observables.tsv`), the changing/conserving transversion ratio is
greater than one in `208/256` primary taxa (median `1.090`; range
`0.756-1.960`), in `144/181` screened taxa (`1.093`) and in `92/109` taxa with
`Nc >= 1e7` (`1.094`). The standalone `analysis/passenger/plateau_survey.py`
recheck reports the same direction (`40` below and `152` above one among its
192 screened census rows). This is a shared-clock consistency check, not an
independent mutation-rate measurement: independent per-species de novo
mutation spectra and generation-time or pedigree clock calibration are absent
from the committed evidence. A falsifiable test is to measure class-specific
de novo rates and generation intervals on matched taxa: a shared clock/history
model predicts ordered class rates and clock consistency at fixed spectrum,
whereas a mutation-spectrum shift predicts class-specific rate/ratio changes
tracking census. A pure narrowing-spread history predicts changing spread
without an ordered mutation-rate reversal.

## 2. Frozen design and comparison rules

`analysis/plateau_joint/stage2_design.json` was written before model fitting.
It references the audited Stage 1 design and reuses its primary legacy mask,
matched current-PAF sensitivity, 89 qualified census intervals, cutoffs and
holdouts. The joint model is trained on training taxa only. Comparisons are
q90/q95 original-scale pinball loss on the same Stage 1 splits and groups;
coverage and exceedance are reported both as unweighted cell means and
weighted by held-out `n_test`. Saturation is favoured only with reproducible
loss gains across clade and census-source splits, calibrated exceedances and
an identifiable finite `A`; inconclusive or negative results are reported as
such.

Validation (`joint_validation.json`): maximum absolute identity error
`6.94e-18` over draws; all quantile predictions are nondecreasing in
quantile level.

## 3. Full-sample fits and holdout results

Full legacy fit (`n=256`): `b_T = 0.1279`, `d_T = -0.1392`,
`b_p = -0.0118`, `d_p = 0.1410`, `rho = 0.0673`, `A = 0.1490` (`9.07` times
the maximum observed total diversity). Training joint pinball loss changes
only from `0.00044167` to `0.00044023` under the cap. Current-PAF matched fit
(`n=255`, `Sternotherus odoratus` absent): `b_T = 0.1183`,
`d_T = -0.1260`, `b_p = -0.0178`, `d_p = 0.1473`, `rho = -0.0738`,
`A = 0.2977` (`17.62` times the maximum).

Relative changes in held-out q90/q95 loss (`joint_holdout_summary.tsv`;
negative means lower loss than the comparator):

| comparison | split | q90 mean / better / worse / ties | q95 mean / better / worse / ties |
|---|---|---:|---:|
| joint growth vs Stage 1 growth | clade | -0.60% / 7 / 5 / 0 | +0.10% / 8 / 4 / 0 |
| joint growth vs Stage 1 growth | census source | -0.58% / 10 / 8 / 0 | -0.88% / 14 / 4 / 0 |
| joint growth vs Stage 1 growth | quality | -0.58% / 2 / 4 / 0 | -0.27% / 3 / 3 / 0 |
| joint growth vs Stage 1 growth | census threshold | +9.17% / 1 / 5 / 0 | +12.42% / 2 / 4 / 0 |
| joint growth vs Stage 1 growth | **overall** | **+0.80% / 20 / 22 / 0** | **+1.39% / 27 / 15 / 0** |
| joint cap vs Stage 1 cap | **overall** | **+1.54% / 21 / 21 / 0** | **+3.45% / 20 / 22 / 0** |
| joint cap vs joint growth | clade | -0.87% / 8 / 4 / 0 | -4.57% / 11 / 1 / 0 |
| joint cap vs joint growth | census source | +0.02% / 11 / 7 / 0 | -1.28% / 13 / 5 / 0 |
| joint cap vs joint growth | quality | -2.51% / 3 / 0 / 3 | -3.18% / 3 / 0 / 3 |
| joint cap vs joint growth | census threshold | +0.88% / 0 / 3 / 3 | +1.16% / 0 / 3 / 3 |
| joint cap vs joint growth | **overall** | **-0.47% / 22 / 14 / 6** | **-2.14% / 27 / 9 / 6** |

The joint non-saturating model is not a clear improvement over the audited
Stage 1 per-component growth baseline: its overall mean q90/q95 loss is
slightly higher, and it is substantially worse in the census-threshold
extrapolation. Within the joint model, the cap gives a modest in-support q95
gain (27/42 better; mean -2.14%), but fails every census-threshold comparison
(0/6 better at both quantiles). The GC-conserving component receives little
cap benefit: at q95 its mean relative change is `-0.27%` (7/14 better) under
the joint cap, while the joint non-saturating model is `+4.39%` worse than
the Stage 1 baseline on average. At q90, `pi_co` is `+0.03%` under the joint
cap and `+2.95%` relative to Stage 1.

### Calibration

Legacy-primary coverage (unweighted cell mean / observation-weighted):

| holdout | growth q90 | growth q95 | cap q90 | cap q95 |
|---|---:|---:|---:|---:|
| clade | 0.874 / 0.908 | 0.968 / 0.978 | 0.870 / 0.904 | 0.955 / 0.970 |
| census source | 0.871 / 0.900 | 0.937 / 0.967 | 0.862 / 0.893 | 0.929 / 0.957 |
| census threshold | 0.800 / 0.809 | 0.902 / 0.909 | 0.796 / 0.806 | 0.900 / 0.908 |
| quality | 0.851 / 0.792 | 0.907 / 0.868 | 0.849 / 0.790 | 0.907 / 0.868 |

Nominal coverage is 0.90 at q90 and 0.95 at q95. In-support clade and source
coverage is near nominal or above under weighting; census-threshold and
quality holdouts under-cover at both quantiles, and the cap does not repair
this. For GC-conserving diversity the weighted q90 coverage is `0.820` for
growth and `0.814` for cap (q95 `0.904`/`0.899`), weaker than total and
GC-changing coverage.

### Cap-scale stability and uncertainty

Across the 15 legacy fits (14 holdouts plus full sample), `A` is finite in
13 and `infinity` in 2; finite `A` ranges `0.131-0.491` (median `0.203`) and
`A/max` ranges `7.97-29.86` (median `12.36`). Across the 15 current-PAF fits,
12 are finite and 3 infinite; finite `A` ranges `0.167-4.278` (median
`0.303`) and `A/max` ranges `9.86-253.23` (median `18.10`). Across cutoffs
`Nc >= 1e4,1e5,1e6,1e7`, `A` is `0.149,0.250,0.131,0.273` (`A/max`
`9.07,15.22,8.73,18.27`); across the point/low/high interval endpoints, `A`
is `0.149/0.183/0.172` (`A/max` `9.07/11.16/10.49`). The cap scale is
therefore large relative to observed variation and unstable across folds,
masks, cutoffs and census intervals; it is not identifiable as a physical
ceiling.

### Mask, interval and cutoff sensitivity

Under the matched current-PAF mask, mean held-out losses are slightly higher
than legacy (`joint_growth` q90 `0.000502` vs `0.000477`; q95 `0.000325` vs
`0.000309`; cap q95 `0.000322` vs `0.000304`) but the direction of the
parameters and the cap conclusion are unchanged. Endpoint census refits
(89 intervals; `joint_interval_sensitivity.tsv`) give `b_T`
`0.1279/0.1297/0.1258`, `d_T` `-0.1392/-0.1555/-0.1371` and `rho`
`0.067/0.059/0.066` for point/low/high. Cutoff refits
(`joint_cutoff_sensitivity.tsv`) give `b_T` `0.128/0.119/0.130/0.118` and
`d_T` `-0.139/-0.112/-0.162/-0.217` at the four cutoffs. These sensitivities
do not restore a stable finite cap.

## 4. Verdict and next theoretical questions

The joint non-saturating model derives finite-range flattening from a shared
positive scale with positive location slope and decreasing spread, while
leaving unbounded growth possible. In held-out data it does not consistently
outperform the Stage 1 per-component baseline; the matched joint cap gives
only a modest in-support q95 improvement, fails census-threshold extrapolation,
has weak GC-conserving benefit, and its scale is far above the data and
unstable. This is **inconclusive/negative**, not proof against a ceiling:
the survey does not identify a cap scale or establish a directionally stable
predictive gain from saturation.

Further theory should prioritize: (i) a model with independently measurable
history or clock structure and explicit mutation-spectrum variation, rather
than a flexible spread alone; (ii) mechanisms that can alter genealogical
pair-time distributions (shared ancestor pulses, persistent linked
backgrounds, or interference) and derive testable finite-range predictions;
and (iii) matched class-specific de novo mutation and pedigree-clock
observations to separate `T = 2 M H` into `M` and `H`. A finite cap should
not be favoured until a jointly specified model gives calibrated, stable
out-of-support predictions with an identifiable scale.

## 5. Reproduction

Run `python3 -B analysis/plateau_joint.py`. Outputs are under
`analysis/plateau_joint/`: `stage2_design.json`, `joint_validation.json`,
`joint_model_fits.tsv`, `joint_holdout_scores.tsv`,
`joint_holdout_predictions.tsv`, `joint_vs_stage1_comparison.tsv`,
`joint_holdout_summary.tsv`, `joint_calibration_summary.tsv`,
`joint_mask_sensitivity.tsv`, `joint_cap_stability.tsv`,
`joint_cutoff_sensitivity.tsv`, `joint_interval_sensitivity.tsv`,
`joint_observables.tsv` and `plateau_survey_check.log`.

Limitations: marginal pinball fits plus residual-correlation copula rather
than full joint likelihood; fixed 2048-draw deterministic bivariate-normal
sample; Gaussian copula dependence; no phylogenetic covariance; no independent
per-species mutation/clock calibration; census-source and 89-interval
qualification rules inherited from Stage 1; many holdouts are extrapolating
and flagged; and `T = 2 M H` is a conceptual decomposition, not a measured
identity.
