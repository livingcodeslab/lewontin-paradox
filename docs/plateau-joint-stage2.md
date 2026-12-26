# Stage 2 — joint history–clock and mutation-spectrum model

Dialectic run `d-20261226T115637-574a0569`, stage 2. This report is an internal
research artifact; `manuscript-content.typ`, `supplement-content.typ`, release
tags and public deposits remain unchanged.

## 1. Closure-review recommendations and derivation

The closure review (`docs/plateau-closure-review-2026-12-26.md`) recommended
four stages: (i) reproduce and delimit the empirical target; (ii) test shared
history/clock predictions against independent mutation-spectrum observations;
(iii) bound the available linked/selection effect and audit its assumptions;
and (iv) test scaling and causation with out-of-sample and perturbation
designs. Its ranked explanations were (1) continued growth with heterogeneous
histories and sampling, (2) history or mutation rates varying with size, (3)
dense linked backgrounds and interference, (4) GC-richer tracts with a shared
founder, and (5) direct discrimination within GC classes. This stage carries
forward (i) with the audited Stage 1 design, implements a reduced-form
joint model for (1)/(2), evaluates a matched cap and the (ii) observable, and
leaves (3)-(5) for specific theoretical tests. The model is not a claim that
the history/spectrum family is the only possible explanation.

### History, clock and mutation input

Let `T > 0` be the shared total diversity scale and `p in (0,1)` the
GC-changing share. The data obey the exact identities

`pi_total = T`, `pi_ch = p T`, `pi_co = (1 - p) T`.

In a neutral low-divergence model with a shared genealogy, write
`T ≈ 2 M H`, where `M` is total mutation input and `H` is the shared
genealogical/clock factor (effective pair-time scale). Write
`log M = alpha_M + beta_M x + eps_M` and
`log H = alpha_H + beta_H x + eps_H`, with `x = log10(Nc) - 7`. Then

`log10 T = [log 2 + alpha_M + alpha_H + (beta_M + beta_H) x + eps_M + eps_H] / ln 10`.

Thus the location slope of `log10 T` is `b_T = (beta_M + beta_H)/ln 10`, and
its spread is the standard deviation of `(eps_M + eps_H)/ln 10`. A constant
variance gives `d_T = 0`; a negative fitted `d_T` means the spread of the
latent history/mutation contribution declines with census size, but the
reduced form cannot attribute that decline to `H` versus `M` or measurement
error. We fit the flexible local form `sigma_T(x) = exp(c_T + d_T x)`.

For mutation-class share, let `M_ch` and `M_co` be class mutation inputs and
`B` an odds multiplier for GC bias or within-class asymmetry. Then
`p = B M_ch / (B M_ch + M_co)` and
`logit p = log B + log M_ch - log M_co`. If the class log inputs are linear
in `x` plus errors and `log B` is constant, `b_p = beta_ch - beta_co` and the
spread of `logit p` is the standard deviation of `eps_ch - eps_co`; a
negative `d_p` would mean narrowing class-ratio spread while positive means
widening. This is again a reduced-form attribution: `T` and `p` are observed
(up to measurement error), while `M_ch`, `M_co`, `B`, `H` and their variances
are not separately identified from one individual per taxon.

### Joint model, coherent predictions and flattening conditions

The fitted generative model is

`log10 T = a_T + b_T x + exp(c_T + d_T x) Z_T`  
`logit p = a_p + b_p x + exp(c_p + d_p x) Z_p`

where `(Z_T, Z_p)` is bivariate standard normal with correlation `rho`.
Marginal parameters are fitted on training taxa by pinball loss on
`{0.10, 0.25, 0.50, 0.75, 0.90, 0.95}`; `rho` is the correlation of training
standardized residuals. For each taxon, a fixed deterministic bivariate-normal
sample (`seed 20261226`, `2048` draws; drift seed sensitivity below) yields `T`
and `p`; `pi_total = T`, `pi_ch = pT` and `pi_co = (1-p)T` are formed in every
draw, and empirical quantiles of those same draws give coherent, ordered
component predictions. Component identities hold to machine precision over
draws; the validation maximum absolute error is `6.94e-18`.

The non-saturating `T` marginal has the exact normal log-quantile

`Q_{T,tau}(x) = 10^{a_T + b_T x + sigma_T(x) z_tau}`,

`d log10 Q_{T,tau}/dx = b_T + d_T sigma_T(x) z_tau`,

where `sigma_T(x) = exp(c_T + d_T x)` and `z_tau = Phi^{-1}(tau)` (the
base-10 conversion is already in `b_T,d_T`). With `b_T > 0`, the scale grows
without a low asymptotic ceiling. When `d_T < 0`, high quantiles (`z_tau>0`)
have smaller slopes than the median; the slope can be small over the observed
census range and then approaches `b_T>0` at larger `x` as `sigma_T(x)` shrinks.
This is a finite-range shallow shoulder, not a low asymptote.

For components, the draw-level composition gives the exact derivative
relations

`d log10 pi_ch/dx = d log10 T/dx + (1/ln 10)(1-p) d logit(p)/dx`  
`d log10 pi_co/dx = d log10 T/dx - (1/ln 10) p d logit(p)/dx`

with `d log10 T/dx = b_T + d_T sigma_T z_T` and
`d logit(p)/dx = b_p + d_p sigma_p z_p`. These are draw-level derivatives,
not marginal component-quantile slopes. Because component quantiles are
nonlinear functions of the joint `(T,p)` distribution and the quantile
operator is not additive, component quantile slopes are obtained numerically
from the same joint draws rather than by adding marginal quantile slopes.
The equations show the mechanism: shared narrowing (`d_T<0`) lowers both
components; positive `b_p` additionally reduces the GC-conserving slope.

The matched cap alternative applies `T_cap = Y / (1 + Y/A)` to the unbounded
latent positive scale `Y = T`, leaves `p` unchanged, and learns `A` on
training taxa only; `A = infinity` is the non-saturating baseline.

### Identifiability and independently measurable observable

The data identify `T` and `p`, but not `H`, `M`, class mutation rates or `B`.
`rho` is weakly identified (full legacy `rho = 0.067`; current-PAF
`rho = -0.074`), and a reported cap `A` can trade off against the spread
parameters. An independently measurable candidate is the three-cut
transversion/transition ordering and implied mutation-share test from
`docs/plateau-alternatives.md` §2. Using committed summaries
(`joint_observables.tsv`, `plateau_survey_check.log`), the
changing/conserving transversion ratio exceeds one in `208/256` primary taxa
(median `1.090`; range `0.756-1.960`), `144/181` screened taxa (`1.093`), and
`92/109` taxa with `Nc >= 1e7` (`1.094`). The standalone
`analysis/passenger/plateau_survey.py` reports `40` below and `152` above one
among its 192 screened census rows. This is only a shared-clock consistency
check, not independent calibration: per-species de novo mutation spectra and
generation-time/pedigree clocks are missing. A falsifiable measurement is to
obtain class-specific de novo rates and generation intervals on matched taxa:
a shared clock/history model predicts class-rate ordering and clock
consistency under a fixed spectrum, whereas a mutation-spectrum shift predicts
class-specific rate/ratio changes tracking census; a pure narrowing-spread
history predicts changing spread without an ordered mutation-rate reversal.

## 2. Frozen design and validation

`analysis/plateau_joint/stage2_design.json` was written before fitting. It
references the audited Stage 1 design and reuses its primary legacy mask,
matched current-PAF mask, all 89 qualified census intervals, cutoffs and
holdout groups. Fitting uses training taxa only. Validation
(`joint_validation.json`): component identity max error `6.94e-18`; all
quantile predictions are nondecreasing. `model_routing_evidence.json` records
the actual executor environment (`PI_PROVIDER=lunaroute`,
`PI_MODEL=deepseek-4.1-flash`, `PI_REASONING_LEVEL=max`), the dialectic
settings and the fact that no worker subagents were spawned in this stage.

## 3. Results

### Full-sample fits

The full legacy primary fit (`n=256`) gives `b_T = 0.1279`,
`d_T = -0.1392`, `b_p = -0.0118`, `d_p = 0.1410`, `rho = 0.0673`,
`A = 0.1490` (`9.07` times observed maximum total diversity), with training
joint loss changing only from `0.00044167` to `0.00044023`. The current-PAF
matched fit (`n=255`; `Sternotherus odoratus` absent) gives
`b_T = 0.1183`, `d_T = -0.1260`, `b_p = -0.0178`, `d_p = 0.1473`,
`rho = -0.0738`, `A = 0.2977` (`17.62` times maximum).

### Held-out comparison with Stage 1 baselines

Relative loss changes are `(comparand - baseline)/baseline`; negative means
lower loss. `joint_holdout_summary.tsv` and `joint_vs_stage1_comparison.tsv`
give the full tables. The overall figures are **not** in-support figures;
extrapolation is separated in `joint_holdout_scores.tsv` and below.

| comparison | split | q90 mean / better / worse / ties | q95 mean / better / worse / ties |
|---|---|---:|---:|
| joint growth vs Stage 1 growth | clade | -0.60% / 7 / 5 / 0 | +0.10% / 8 / 4 / 0 |
| joint growth vs Stage 1 growth | census source | -0.58% / 10 / 8 / 0 | -0.88% / 14 / 4 / 0 |
| joint growth vs Stage 1 growth | quality | -0.58% / 2 / 4 / 0 | -0.27% / 3 / 3 / 0 |
| joint growth vs Stage 1 growth | census threshold | +9.17% / 1 / 5 / 0 | +12.42% / 2 / 4 / 0 |
| joint growth vs Stage 1 growth | **overall** | **+0.80% / 20 / 22 / 0** | **+1.39% / 27 / 15 / 0** |
| joint cap vs Stage 1 cap | **overall** | **+1.54% / 21 / 21 / 0** | **+3.45% / 20 / 22 / 0** |

The joint non-saturating model does not improve on the audited Stage 1
per-component baseline overall: q90 and q95 mean losses are higher, and it is
substantially worse in the census-threshold extrapolation. Among the 27
in-support comparisons (excluding flagged extrapolations), joint growth minus
Stage 1 growth is `-0.628%` at q90 (17 better, 10 worse, 0 ties) and `-0.489%`
at q95 (20 better, 7 worse, 0 ties); among the 15 extrapolating comparisons it
is `+3.381%` (3/12/0) and `+4.764%` (7/8/0). Joint cap minus Stage 1 cap is
`+0.211%`/`+1.587%` in support and `+3.920%`/`+6.791%` extrapolating.

Within the joint model, the matched cap versus non-saturating joint model is:

| split | q90 mean / better / worse / ties | q95 mean / better / worse / ties |
|---|---:|---:|
| clade | -0.87% / 8 / 4 / 0 | -4.57% / 11 / 1 / 0 |
| census source | +0.02% / 11 / 7 / 0 | -1.28% / 13 / 5 / 0 |
| quality | -2.51% / 3 / 0 / 3 | -3.18% / 3 / 0 / 3 |
| census threshold | +0.88% / 0 / 3 / 3 | +1.16% / 0 / 3 / 3 |
| **in-support (27)** | **-0.625% / 17 / 10 / 0** | **-2.662% / 22 / 5 / 0** |
| **extrapolating (15)** | **-0.201% / 5 / 4 / 6** | **-1.207% / 5 / 4 / 6** |
| **overall (42)** | **-0.474% / 22 / 14 / 6** | **-2.142% / 27 / 9 / 6** |

Thus the cap's aggregate q95 improvement (27/42, `-2.14%`) combines a modest
in-support improvement (22/27, `-2.66%`) with extrapolating ties/worse cases;
it is not an in-support-only result. Every census-threshold comparison is
worse or tied (0/6 better at both quantiles). For `Nc >= 1e7` and the
GC-conserving component (`pi_co`), the joint non-saturating model fails
particularly badly: q90/q95 coverage is `0.651/0.789`, and its pinball loss
is `36.5%`/`54.2%` higher than Stage 1 growth (`0.000260` vs `0.000190` and
`0.000186` vs `0.000120`). Cap coverage and loss at that group are essentially
unchanged (`0.651/0.789`; `0.000265`/`0.000191`). GC-conserving performance is
also weaker than total and GC-changing performance overall: cap vs joint
growth at q95 is `-0.27%` (7/14 better) for `pi_co`, while joint growth vs
Stage 1 growth q95 is `+4.39%` worse on average; cap vs Stage 1 cap q95 is
`+5.90%` for `pi_co`.

### Calibration

Legacy-primary coverage (unweighted cell mean / observation-weighted by
`n_test`; nominal q90=0.90, q95=0.95):

| holdout | growth q90 | growth q95 | cap q90 | cap q95 |
|---|---:|---:|---:|---:|
| clade | 0.874 / 0.908 | 0.968 / 0.978 | 0.870 / 0.904 | 0.955 / 0.970 |
| census source | 0.871 / 0.900 | 0.937 / 0.967 | 0.862 / 0.893 | 0.929 / 0.957 |
| census threshold | 0.800 / 0.809 | 0.902 / 0.909 | 0.796 / 0.806 | 0.900 / 0.908 |
| quality | 0.851 / 0.792 | 0.907 / 0.868 | 0.849 / 0.790 | 0.907 / 0.868 |

Census-threshold and quality holdouts under-cover at both quantiles under both
models; the cap does not repair calibration. For `pi_co` the weighted
coverage is lower (growth q90 `0.820`, q95 `0.904`; cap `0.814` / `0.899`),
and at `Nc >= 1e7` `pi_co` coverage drops to `0.651` (q90) and `0.789`
(q95), far below nominal.

### Cap-scale stability and numerical uncertainty

Across the 15 legacy fits (14 holdouts plus full sample), `A` is finite in 13
and `infinity` in 2; finite `A` spans `0.131-0.491` (median `0.203`) and
`A/max` `7.97-29.86` (median `12.36`). Current-PAF fits have 12 finite and 3
infinite; finite `A` spans `0.167-4.278` (`A/max` `9.86-253.23`). Cutoff
refits (`Nc >= 1e4,1e5,1e6,1e7`) give `A` `0.149,0.250,0.131,0.273`; interval
endpoint refits give `0.149/0.183/0.172`.

These fold ranges understate numerical instability. Holding the training set
and fitted marginal parameters fixed, changing only the draw seed across
`20261226, 20261227, 20261228, 20261229, 20261230`
(`joint_cap_seed_sensitivity.tsv`, `joint_cap_seed_summary.tsv`) moves the
legacy `Nc >= 1e7` fit's `A` from `0.139` to `19.372` (`A/max` `8.47-1179`;
median `0.245`), while the full legacy sample `A` spans `0.117-0.158`. In
other folds seed changes also cross the finite/infinite boundary: 2/5 seeds
are infinite for legacy `Nc >= 1e6` and 4/5 for legacy screened-flag0; 2/5
for current-PAF `Nc >= 1e6` and 3/5 for current-PAF screened-flag0. The cap
estimate is therefore not numerically stable or identifiable from these data.

### Mask, interval and cutoff sensitivity

Current-PAF matched losses are slightly higher than legacy (`joint_growth`
q90 `0.000502` vs `0.000477`; q95 `0.000325` vs `0.000309`; cap q95
`0.000322` vs `0.000304`), but parameter directions and the cap conclusion
are unchanged. Endpoint refits across all 89 Stage 1 intervals
(`joint_interval_sensitivity.tsv`) give `b_T` `0.1279/0.1297/0.1258`, `d_T`
`-0.1392/-0.1555/-0.1371` and `rho` `0.067/0.059/0.066` for point/low/high.
Cutoff refits give `b_T` `0.128/0.119/0.130/0.118` and `d_T`
`-0.139/-0.112/-0.162/-0.217`. Sensitivity does not restore a stable finite
cap.

## 4. Verdict and next theoretical work

The joint non-saturating model explains a finite-range shallow upper edge
through a shared positive scale with positive location slope and decreasing
spread; it permits unbounded growth and does not require a limit. In held-out
data it does not outperform the audited Stage 1 baseline overall, and it fails
especially for GC-conserving diversity in the high-census extrapolation. The
matched joint cap gives a modest in-support q95 gain, but fails every
census-threshold comparison, has weak/inconsistent GC-conserving benefit,
depends strongly on draw seed and has an unstable `A` far above observed
diversity. This is inconclusive/negative evidence, not proof against a
ceiling and not evidence for a finite cap.

Priority theoretical next steps are: (i) explicitly calibrated history/clock
and class-specific mutation-spectrum models that separate `M` and `H` using
independent data; (ii) candidate mechanisms that change genealogical pair-time
distributions across linked backgrounds (shared-founder pulses, persistent
linked selection/interference) and yield finite-range predictions; and (iii)
matched pedigree/de novo mutation and generation-time measurements to test the
shared-clock observable. A finite cap should not be favoured until a jointly
specified model provides calibrated, directionally stable out-of-support
predictions with an identifiable scale.

## 5. Reproduction and provenance

Run `python3 -B analysis/plateau_joint.py`. Outputs are under
`analysis/plateau_joint/`: `stage2_design.json`, `joint_validation.json`,
`joint_model_fits.tsv`, `joint_holdout_scores.tsv`,
`joint_holdout_predictions.tsv`, `joint_vs_stage1_comparison.tsv`,
`joint_holdout_summary.tsv`, `joint_calibration_summary.tsv`,
`joint_mask_sensitivity.tsv`, `joint_cap_stability.tsv`,
`joint_cap_seed_sensitivity.tsv`, `joint_cap_seed_summary.tsv`,
`joint_cutoff_sensitivity.tsv`, `joint_interval_sensitivity.tsv`,
`joint_observables.tsv`, `plateau_survey_check.log` and
`model_routing_evidence.json`. The script regenerates the survey log by running
`python3 -B analysis/passenger/plateau_survey.py` and writes
`model_routing_evidence.json` from the executor environment and dialectic run
settings.

Limitations: marginal pinball fits plus residual-correlation Gaussian copula
rather than full joint likelihood; fixed 2048 draws per seed; Gaussian
dependence; no phylogenetic covariance or independent per-species mutation
clock; census-source and 89-interval rules inherited from Stage 1; many
holdouts extrapolate; and `T ≈ 2 M H` is a conceptual decomposition, not a
measured identity.
