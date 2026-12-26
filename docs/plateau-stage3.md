# Stage 3 — deterministic cap quantiles, identifiability and extrapolation diagnostics

Dialectic run `d-20261226T115637-574a0569`, stage 3. This is an internal
research artifact. `manuscript-content.typ`, `supplement-content.typ`, release
tags and public deposits remain unchanged.

## 1. Question and relation to the audited stages

Stage 2 reported three linked difficulties: the fitted cap scale `A` varied
across simulation seeds and was often selected at the upper bound or as
infinity; the joint non-saturating model under-covered and lost badly on the
GC-conserving component `pi_co` for `Nc >= 1e7`; and the matched cap improved
held-out loss mainly in support, not in census-threshold extrapolations.
Stage 1 had already found that a predictive requirement for a cap was not
established and that calibration was poor in the high-census tail.

Stage 3 asks whether these failures are numerical, from the finite
2048-draw sample used in Stage 2, or structural, from assumptions used to
extrapolate beyond the training census range. It replaces the draw
approximation with deterministic quantiles of the same bivariate-normal
model, profiles the **audited Stage 2 six-quantile training objective** in
`k = 1/A`, quantifies sampling uncertainty by training-only bootstrap with
nuisance-parameter re-estimation, and applies a fixed two-by-two perturbation
of the two spread functions beyond each training set's upper census boundary.

## 2. Deterministic quantile derivation

Let `x = log10(Nc) - 7` and write the audited Stage 2 joint model as

`log10 Y = a_T + b_T x + sigma_T(x) Z_T`, `sigma_T(x) = exp(c_T + d_T x)`,
`logit p = a_p + b_p x + sigma_p(x) Z_p`, `sigma_p(x) = exp(c_p + d_p x)`,

with `(Z_T, Z_p)` bivariate standard normal and correlation `rho`. The three
observables are exact transformations of the same draw:

`T = Y/(1 + kY)` with `k = 1/A >= 0` (`k = 0` means `A = infinity`),
`pi_ch = p T`, `pi_co = (1 - p) T`, `pi_total = T`.

### Total quantiles

Because `Y/(1+kY)` is strictly increasing in `Y`,

`Q_T(tau) = Y_tau / (1 + k Y_tau)`, with
`Y_tau = 10^{a_T + b_T x + sigma_T(x) Phi^{-1}(tau)}`.

### Component CDFs by conditioning on `Z_p`

Condition on `Z_p = z`. Then `p(z) = sigmoid(a_p + b_p x + sigma_p(x) z)` is
deterministic, and `Z_T | Z_p=z ~ N(rho z, 1 - rho^2)`, so

`log10 Y | Z_p=z ~ N(a_T + b_T x + sigma_T(x) rho z, sigma_T(x)^2 (1 - rho^2))`.

Define `r(z) = p(z)` for `pi_ch` and `r(z) = 1 - p(z)` for `pi_co`. For
`c > 0`, `P(r(z) Q(Y) <= c | Z_p=z)` is one if `r(z) <= 0` (then the product
is zero and `0 <= c`) or if `k > 0` and `r(z) <= k c`; otherwise it equals

`Phi((log10 Y_t - a_T - b_T x - sigma_T(x) rho z) /
(sigma_T(x) sqrt(1-rho^2)))`,

where `Y_t = c / r(z)` if `k = 0` and `Y_t = c / (r(z) - k c)` if `k > 0`.
The component CDF is

`F_C(c) = integral_{-inf}^{inf} phi(z) P(C <= c | Z_p=z) dz`.

Component quantiles solve `F_C(c) = tau` by bisection with the analytic total
quantile as an upper bound.

### Deterministic numerical evaluation and validation

The component CDF uses a fixed hybrid rule, frozen in
`analysis/plateau_stage3/stage3_design.json` before the final profiles:

* Gauss-Hermite orders 48 (production) and 80 (convergence guard), with the
  order-80 value accepted when `|F_80 - F_48| <= 1e-7`;
* any element failing the guard is recomputed by a multi-panel Gauss-Legendre
  rule (order 8 production) that splits at the saturation boundary and at all
  detected 50% conditional-probability transitions, so non-monotone cases
  such as negative `rho` and high caps are handled without a single-transition
  assumption;
* for `k >= 1000` the robust rule is always used (the low-order Gauss-Hermite
  rules can agree accidentally while both being wrong at extreme caps);
* the reference audit uses GH orders 80/128, a `1e-10` guard and robust order
  16; bisection uses 26 iterations; the frozen relative tolerance is `5e-4`.

Multi-fit validation (`stage3_numerical_convergence.tsv`) covers full legacy,
full current-PAF, current-PAF Greenspoon holdout and legacy `Nc >= 1e7`
training sets at `k = 0, 50, 100, 1000, 10000` and all six loss quantiles.
The production maximum relative error is `1.78e-6`; the current-PAF
Greenspoon *Coregonus lavaretus* `k=100`, `pi_ch` q95 case that exposed the
earlier single-transition failure now has direct SciPy-quadrature CDF error
`1.09e-9`. Across the full-sample quantile table, direct quadrature checks
have maximum absolute CDF error `3.64e-7` at `k=0/1000` for Electrona,
Coregonus and Natator (`stage3_direct_quadrature_checks.tsv`). At `k=0` the
analytic total quantile equals the reported total exactly, component
quantiles are nonnegative and no component quantile exceeds the total
quantile at `k=0`; at `k=1e-10` the maximum relative change is `2.95e-12`.
The convergence audit is also run over all 30 fitted training sets at
`k = 50, 100, 1000, 10000` in
`stage3_numerical_convergence_all_fits.tsv` (360 rows; maximum relative
difference `2.50e-6`).

## 3. Frozen objectives and sensitivity rules

All profiles, bootstrap replicates, seed reconciliation and census
sensitivities use the **audited Stage 2 six-quantile grid**
`[0.10, 0.25, 0.50, 0.75, 0.90, 0.95]` and the same mean component pinball
loss as `joint_loss_for_draws`. (An earlier prototype using only q90/q95 was
rejected because it changed the near-optimal cap sets relative to the audited
Stage 2 objective.)

The fixed-parameter profile varies `k` over `{0, 1e-4, ..., 1e4}` for every
fitted holdout and full-sample model. The bootstrap resamples training taxa
with replacement (40 replicates, seed `20261231`) within the four primary
fits, refits both marginal location-scale models and `rho`, and repeats the
profile. Near-optimal sets use the frozen 1% relative loss tolerance.
Numerical resolution (convergence of the quantile CDF) and statistical
identifiability (stable finite `k` across resamples, splits and masks) are
reported separately.

For the uncapped growth model (`k=0`), each training fold defines
`x_max = max(log10(Nc_train)) - 7`. For held-out taxa with `x > x_max`, the
spread functions are independently continued or held at `sigma(x_max)`:
`continue_continue`, `hold_T` (hold `sigma_T`, continue `sigma_p`),
`hold_p`, and `hold_both`; location trends and `rho` remain fixed.
`unchanged` is the unperturbed growth model and the in-support negative
control. Perturbations are fixed a priori and are never selected by held-out
outcomes. Results are separated into `all`, `in_support`, `extrapolating` and
`Nc >= 1e7` regions, with component-specific q90/q95 pinball loss and both
unweighted and observation-weighted coverage, compared against Stage 1
per-component growth/cap and Stage 2 joint growth/cap. Deterministic held-out
scores for uncapped growth and fitted caps are also computed in
`stage3_deterministic_heldout_*.tsv`.

The 89-interval sensitivity substitutes the documented point/low/high census
values into the 89 interval taxa before evaluating the endpoint-fitted models
(`stage3_interval_sensitivity.tsv`), and the four audited cutoff fits are
evaluated on their corresponding `Nc >= cutoff` subsets
(`stage3_cutoff_sensitivity.tsv`).

## 4. Results

### 4.1 Deterministic profiles and seed reconciliation

On the six-quantile objective, the 1% near-optimal set includes `k=0` in
**30/30 fits** (15/15 legacy and 15/15 current-PAF). Best grid `k` is 0 for
one legacy fit (`screened_flag0`, `A=infinity`), 0.0001 (`A=10000`) for the
current-PAF `screened_flag0` fit, and otherwise 1, 2, 5 or 10; the median
best grid value is 5 in both masks. The best finite-cap gain over
`k=0` is small: median `-0.35%` for legacy (range `-0.79%` to `0%`) and
`-0.17%` for current-PAF (`-0.51%` to `-6.03e-7%`). At the total-loss-optimal
`k`, `pi_ch` loss never worsens (median `-0.42%`), whereas `pi_co` loss
worsens in 29/30 fits (median `+0.40%`); the full legacy loss moves from
`0.00044115` at `k=0` to `0.00043951` at `k=10` while `pi_co` loss rises
from `0.00012984` to `0.00013209`. The current-PAF full fit moves from
`0.00046064` to `0.00045976` (`k=5`); its `pi_co` loss also rises. Thus the
cap gain is modest and component-incoherent even under the corrected
six-quantile objective.

Seed reconciliation now covers all 150 audited Stage 2 seed results (30
fitted models × 5 seeds) with the same six-quantile objective. Of 135 seeds
where the simulation draw objective improves under its fitted cap, 125 remain
deterministic improvements and **10 reverse sign**, becoming small
deterministic losses (`stage3_seed_reconciliation.tsv`). The reversals include
all three finite current-PAF `Nc >= 1e7` seeds (`0.175`, `0.306`, `0.363`),
two current-PAF `Nc >= 1e6` seeds, two current-PAF screened seeds, one
current-PAF Other/misc seed, one legacy `Nc >= 1e6` seed and one legacy
screened seed. The largest reversal is a small simulation gain (`-0.304%`)
becoming `+0.010%` in legacy `Nc >= 1e6`; current-PAF reversals reach
`+0.21%`. With training data and nuisance estimates fixed, variation between
simulation seeds is numerical; deterministic integration removes that source
of seed-induced variation, and the reversals show that those simulation
seed-specific cap gains are draw artifacts. The remaining deterministic
medians are: full legacy `-0.411%` versus simulation `-0.377%`, full
current-PAF `-0.186%` versus `-0.164%`, legacy `Nc >= 1e7` `-0.0308%`
versus `-0.0266%`, and current-PAF `Nc >= 1e7` `+0.00047%` versus
`-0.0184%`. What persists after deterministic integration is weak
identification and variation across training samples and splits, not
unexplained seed variation.

### 4.2 Bootstrap uncertainty

The bootstrap now uses the **same full 16-point `k` grid as the fixed
profiles**, removing the earlier coarse-grid confound, but discrete grid
resolution remains consequential. In the 40 training-only replicates, both
full-sample fits select nonzero grid `k` in every replicate (legacy median
`10`, 5th--95th `2--10`, range `2--10`; current median `5`, 5th--95th
`2--10`, range `2--10`), and `k=0` is within the 1% near-optimal band on the
frozen grid in `92.5%` (legacy) and `97.5%` (current) of replicates. That
percentage is grid-dependent: in legacy replicate 11, `k=0` is `0.974%`
above the frozen-grid minimum (`k=10`) but `1.009%` above the loss at the
off-grid point `k=12.5`, which is a new minimum
(`stage3_bootstrap_grid_resolution.tsv`), flipping the near-optimal
classification. In the high-census `Nc >= 1e7` holdout fits, `k=0` is the
best grid point in `25%` (legacy) and `45%` (current) of replicates (legacy
median `3.5`, range `0--20`; current median `0.35`, range `0--10`), and is
within the near-optimal band in `100%` of replicates in both masks. The full
grid changes finite-mode values (`k=10` and `k=2` displace `k=5` in many
replicates); the split ambiguity remains, but the 92.5% figure should be
qualified as a frozen-grid result rather than evidence that resolution
effects are eliminated.

### 4.3 Census intervals and cutoffs

With the 89 census intervals actually substituted at each endpoint, all
three endpoint profiles include `k=0` in the 1% near-optimal band
(`0--10`); best grid `k` is 10 at the point endpoint and 5 at the low and
high endpoints (Stage 2 simulation `A_hat` `0.149`, `0.183`, `0.172`). The
four cutoff fits (`n=256, 226, 169, 109`) likewise include `k=0` in the
near-optimal band (`0--10`); best grid `k` is 10, 5, 10 and 5 respectively
(Stage 2 `A_hat` `0.149`, `0.250`, `0.131`, `0.273`). Cap scale is not
stable across census endpoints or cutoffs, and no cutoff or endpoint removes
`k=0` from the near-optimal set.

### 4.4 Two-by-two extrapolation diagnostic

The in-support negative control is exact: for every held-out fold,
perturbation and component, the maximum absolute in-support prediction change
relative to unperturbed growth is `0.0` (`stage3_negative_control.tsv`), and
all in-support loss/coverage contrasts are exactly zero.

In extrapolating legacy taxa, `pi_co` q95 equal-fold mean pinball loss
/weighted coverage is `0.000144`/`0.8339` under continued spreads,
`0.000130`/`0.8983` under `hold_T` (`-10.08%` equal-fold loss, `+6.44`
points), and `-0.607%` equal-fold loss (coverage unchanged; `-1.10%`
observation-pooled loss) under `hold_p`; the 2×2 interaction is `+5.1e-7`
loss and `+0.34` points. Current-PAF `pi_co` q95 moves from
`0.000154`/`0.8034` to `0.000130`/`0.8881` under `hold_T` (`-15.84%`
equal-fold loss, `+8.47` points), while `hold_p` changes loss by `-1.06%`
equal-fold (`-1.25%` pooled) and coverage by zero. At q90, legacy `pi_co`
weighted coverage rises from `0.7153` to `0.8034` under `hold_T`, and
current-PAF from `0.6915` to `0.7932`; equal-fold loss at q90 is
essentially unchanged for legacy (`+0.31%`, pooled `-23.05%`) and improves
for current-PAF (`-5.0%`, pooled `-26.94%`).

Unless labelled otherwise, `mean_pinball_loss` and its relative changes are
**unweighted equal-fold means** across the five extrapolating folds.
Observation-pooled loss (weighted by `n` in each fold; added as
`pooled_pinball_loss` and `relative_pooled_loss_vs_continue`) can differ in
sign because fold sizes differ. For q95 `hold_T`, legacy equal-fold versus
pooled changes are `+28.15%` versus `+20.47%` for `pi_total`, `+30.11%`
versus `+27.53%` for `pi_ch`, and `-10.08%` versus `-39.10%` for `pi_co`;
current-PAF are `+18.85%` versus `-7.89%` for `pi_total`, `+24.08%` versus
`+4.34%` for `pi_ch`, and `-15.84%` versus `-45.75%` for `pi_co`. Thus the
equal-fold statement that `hold_T` degrades total/GC-changing loss is not
universal under observation-pooled aggregation: current-PAF total q95
pooled loss decreases by `7.89%` while equal-fold loss rises `18.85%`.
`hold_both` is almost identical to `hold_T`; `hold_p` effects are small but
nonzero (legacy `pi_co` q95 `-0.607%` equal-fold / `-1.10%` pooled;
current-PAF `-1.06%` / `-1.25%`), and interactions remain small. The tail
trade-off is therefore structural and component-, region-, aggregation-, and
quantile-dependent: continuing the fitted decline in `sigma_T` sharpens the
total and GC-changing upper tails but causes GC-conserving undercoverage;
holding it constant repairs part of that coverage at a cost that depends on
aggregation and component. The threshold-only holdout behaves differently
and is reported separately below.

### 4.5 The 109-taxon high-census threshold holdout

Pooling across all holdouts had obscured the actual threshold holdout;
`stage3_threshold_holdout.tsv` isolates the audited legacy
`census_holdout/nc_ge_1e7` split (`n=109`). Under continued spreads,
`pi_co` q90/q95 coverage is `0.6514`/`0.7890` (loss
`0.000259`/`0.000188`). Holding `sigma_T` constant improves coverage only
partially, to `0.7339`/`0.8257` (loss `0.000198`/`0.000114`), still well
below nominal q90/q95 coverage. `hold_p` leaves coverage unchanged
(`0.6514`/`0.7890`), and `hold_both` equals `hold_T`. Stage 2 joint growth
gives `0.6514`/`0.7890` (`0.000260`/`0.000186`), joint cap
`0.6514`/`0.7890` (`0.000265`/`0.000191`), Stage 1 growth
`0.7523`/`0.8440` (`0.000190`/`0.000120`) and Stage 1 cap
`0.7523`/`0.8440` (`0.000191`/`0.000121`). The component-specific loss
effects in this 109-taxon holdout differ from the pooled extrapolating set
(`stage3_threshold_holdout_effects.tsv`): under `hold_T`, `pi_total` loss
**improves** by `11.62%` at q90 and `3.17%` at q95, `pi_ch` loss improves
by `4.68%` at q90 but worsens by `7.90%` at q95, and `pi_co` loss improves
by `23.63%`/`39.49%`. Coverage rises for `pi_total` (`0.7982/0.8991` to
`0.8440/0.9633`), `pi_ch` (`0.8349/0.9266` to `0.8899/0.9817`) and `pi_co`
(`0.6514/0.7890` to `0.7339/0.8257`). Thus `hold_T` is a partial
improvement, not a repair of calibration: `pi_co` remains well below nominal
coverage, and `pi_ch` q95 is over-covered and loses accuracy despite its
q90 gain. The pooled extrapolating degradation of `pi_total`/`pi_ch` cannot
be generalized to this threshold-only holdout.

### 4.6 Deterministic held-out fitted-cap comparison

Deterministic held-out scores (`stage3_deterministic_heldout_summary.tsv`,
`stage3_heldout_cap_comparison.tsv`, `stage3_deterministic_threshold_holdout.tsv`)
confirm the component conflict without simulation noise. For legacy `pi_co`
q95, the Stage 2 fitted cap (`deterministic_cap_stage2_A`) changes mean loss
relative to deterministic growth by `+1.90%` overall (`+2.25%` in support,
`+2.88%` at `Nc >= 1e7`), `-1.77%` in the extrapolating region, while
weighted coverage falls `0.77`, `0.80`, and `1.10` points respectively
(and `0.68` points in the extrapolating region). The deterministic
training-grid-best cap is worse still on `pi_co`. In the 109-taxon threshold
holdout, deterministic cap q95 coverage falls to `0.7706` (versus `0.7890`
for deterministic growth) and q95 loss rises to `0.000193` (versus
`0.000188`). Deterministic caps improve `pi_ch` (e.g. legacy all-region q95
`-2.70%`), but not `pi_co`; no held-out component-specific comparison
establishes a calibrated predictive gain for saturation.

## 5. Verdict

1. **Numerical error is resolved; seed variation at fixed training data is
   numerical, while weak identification persists across training samples.**
   The deterministic engine converges to `1.78e-6` across the four validation
   fits/masks and `2.50e-6` across all 30 training sets, and direct SciPy
   quadrature agrees within `3.64e-7` CDF for the checked quantiles
   (including the current-PAF Greenspoon *Coregonus* `k=100` blocker at
   `1.09e-9`). Seed reconciliation over all 150 audited seed results shows
   125/135 simulation improvements retained deterministically and 10 sign
   reversals, including all three finite current-PAF `Nc >= 1e7` seeds.
   Because training data and nuisance estimates are fixed in that comparison,
   between-seed variation is numerical; deterministic integration removes
   that seed-induced variation. What persists is weak cap identification and
   variation across training samples/splits, not unexplained seed variation.
2. **Cap identification does not survive the corrected six-quantile
   objective and full bootstrap grid.** `k=0` is in the 1% near-optimal set
   for 30/30 fixed profiles, every census endpoint and cutoff, and `100%` of
   high-census bootstrap replicates (`92.5%`/`97.5%` of full-sample
   replicates on the frozen grid). Full-sample bootstrap finite modes vary
   across `2--10`; grid resolution remains consequential (`k=0` in legacy
   replicate 11 is `0.974%` above the frozen-grid minimum but `1.009%` above
   off-grid `k=12.5`), so the 92.5% figure is grid-dependent. At the
   total-loss optimum, `pi_co` worsens in 29/30 fits and the training gain
   comes from `pi_ch`.
3. **High-census `pi_co` undercoverage is structural and only partially
   sensitive to the tail rule, with component-specific consequences.** In
   the 109-taxon legacy threshold holdout, `hold_T` raises `pi_co` coverage
   only from `0.6514/0.7890` to `0.7339/0.8257`, still below nominal
   `0.90/0.95`. In that threshold holdout it improves `pi_total` q90/q95
   loss by `11.62%`/`3.17%` and `pi_ch` q90 loss by `4.68%`, while worsening
   `pi_ch` q95 loss by `7.90%` and over-covering `pi_ch` q95 (`0.9817`). In
   the equal-fold extrapolating region it worsens `pi_total`/`pi_ch` q95
   loss substantially, but observation-pooled current-PAF `pi_total` q95
   loss improves (`-7.89%`) while equal-fold rises (`+18.85%`); the
   conclusion is aggregation-dependent. The appropriate revision is to flag
   high-census component tails as extrapolation-sensitive and report
   component-specific continued- and held-spread sensitivities side by side
   with the aggregation identified, not to claim calibrated high-census
   prediction or a biological mechanism.
4. **Do not favour saturation.** Neither deterministic fitted-cap held-out
   scores nor the split/component/mask comparisons establish stable
   calibrated predictive gains. The non-saturating growth model remains a
   provisional description with explicit tail sensitivity; the mechanistic
   explanation of the shallow empirical edge remains open.

## 6. Reproducibility, files and claim boundaries

Run from the repository root:

```sh
python3 analysis/plateau_stage3.py
python3 analysis/plateau_stage3_intervals.py
python3 analysis/plateau_stage3_heldout.py
python3 analysis/plateau_stage3_convergence_all.py
python3 analysis/plateau_stage3_checks.py
```

All outputs are in `analysis/plateau_stage3/`; see `README.md` there for the
file inventory. `model_routing_evidence.json` records the executor environment
and confirms no worker subagents were spawned. The independent checks pass:
convergence below `5e-4`, exact analytic total at `k=0`, component ordering
and non-negativity, `k=1e-10` nesting below `3e-12`, exact zero in-support
negative control, finite seed reconciliation, and direct SciPy-quadrature
agreement including the Greenspoon blocker. No manuscript, supplement,
release tag or deposit was modified. The report is a Stage 3 research
artifact and does not add claims or citations to the paper; the shallow
empirical upper edge, the single-site gBGC bound and the total-diversity
question remain separate claims.
