# Stage 3 — deterministic cap quantiles, identifiability and extrapolation diagnostics

Dialectic run `d-20261226T115637-574a0569`, stage 3. This is an internal
research artifact. `manuscript-content.typ`, `supplement-content.typ`, release
tags and public deposits remain unchanged.

## 1. Question and relation to the audited stages

Stage 2 reported three linked difficulties. First, the fitted cap scale `A`
varied strongly across simulation seeds and was often selected at the upper
bound, or as `infinity`, even when the training loss changed little. Second,
the joint non-saturating model under-covered and lost badly on the
GC-conserving component `pi_co` for `Nc >= 1e7` (q90/q95 coverage
`0.651/0.789`; pinball loss `36.5%`/`54.2%` above Stage 1 growth). Third, the
matched cap improved held-out loss mainly in support and did not improve
census-threshold extrapolations. Stage 1 had already found that a predictive
requirement for a cap was not established and that calibration was poor in
the high-census tail.

Stage 3 asks whether these failures are numerical, arising from the finite
deterministic draw sample used in Stage 2, or structural, arising from the
assumptions used to extrapolate beyond the training census range. To separate
them, it (i) replaces the Stage 2 draw approximation with deterministic
quantiles of the same bivariate-normal model, (ii) profiles training loss in
the cap strength `k = 1/A` with fitted and bootstrapped nuisance parameters,
and (iii) applies a fixed two-by-two perturbation of the two spread functions
beyond each training set's upper census boundary. The perturbation diagnostic
is a sensitivity analysis, not a biological identification test.

## 2. Deterministic quantile derivation

Let `x = log10(Nc) - 7` and write the audited Stage 2 joint model as

`log10 Y = a_T + b_T x + sigma_T(x) Z_T`, `sigma_T(x) = exp(c_T + d_T x)`,
`logit p = a_p + b_p x + sigma_p(x) Z_p`, `sigma_p(x) = exp(c_p + d_p x)`,

with `(Z_T, Z_p)` bivariate standard normal and correlation `rho`. The three
observables are exact transformations of the same draw:

`T = Y/(1 + kY)` with `k = 1/A >= 0` (`k = 0` means `A = infinity`),
`pi_ch = p T`, `pi_co = (1 - p) T`, `pi_total = T`.

### Total quantiles

Because `Y/(1+kY)` is strictly increasing in `Y`, the total quantile is

`Q_T(tau) = Y_tau / (1 + k Y_tau)`, with
`Y_tau = 10^{a_T + b_T x + sigma_T(x) Phi^{-1}(tau)}`.

### Component CDFs by conditioning on `Z_p`

Condition on `Z_p = z`. Then `p(z) = sigmoid(a_p + b_p x + sigma_p(x) z)` is
deterministic, and, because `(Z_T, Z_p)` is bivariate normal,

`Z_T | Z_p=z ~ N(rho z, 1 - rho^2)`,
`log10 Y | Z_p=z ~ N(a_T + b_T x + sigma_T(x) rho z, sigma_T(x)^2 (1 - rho^2))`.

Define `r(z) = p(z)` for `pi_ch` and `r(z) = 1 - p(z)` for `pi_co`. For
`c > 0`, `P(r(z) Q(Y) <= c | Z_p=z)` is the probability that `Q(Y) <= c/r(z)`.
Since `Q(Y) = Y/(1+kY)` increases from `0` to `1/k`, the conditional
probability is zero if `r(z) <= 0`; it is one if `k > 0` and
`r(z) <= k c`; otherwise it is

`Phi((log10 Y_t - a_T - b_T x - sigma_T(x) rho z) /
(sigma_T(x) sqrt(1-rho^2)))`,

where

`Y_t = c / r(z)` if `k = 0`, and `Y_t = c / (r(z) - k c)` if `k > 0`.

The component CDF is therefore

`F_C(c) = integral_{-inf}^{inf} phi(z) P(C <= c | Z_p=z) dz`.

Component quantiles solve `F_C(c) = tau` by bisection with the analytic total
quantile as an exact upper bound. This construction makes the total,
GC-changing and GC-conserving predictions coherent by definition; at `k = 0`
the component quantiles must nest inside the total quantile and at
`k = 1e-10` they must approach the uncapped result.

### Deterministic numerical evaluation

The Stage 2 simulation seed sensitivity could be a finite-draw artifact: 2048
draws make high-tail quantiles and near-tied caps noisy. The deterministic
integration uses two fixed rules, chosen and frozen before the final profiles:

* for `k < 100`, Gauss-Hermite quadrature in `Z_p` (production 40 nodes);
* for `k >= 100`, a transition-centred composite Gauss-Legendre rule in
  `Z_p` (four panels, 48 nodes per panel, analytic normal tails at `|z| > 10`),
  because the conditional probability can become a narrow step when `Y` is
  strongly capped.

The convergence audit compares orders `16, 24, 32, 40, 48, 64, 96` against an
order-96 reference at `k = 0, 1, 50, 100, 1000, 10000`; the frozen relative
tolerance is `5e-4`. Bisection uses 28 iterations and the total quantile is
the nested upper bound. The frozen protocol is in
`analysis/plateau_stage3/stage3_design.json`.

## 3. Frozen training-loss and extrapolation rules

The training-loss profile uses the exact Stage 2 fitted parameters and `rho`
and varies `k` over `{0, 1e-4, ..., 1e4}` for every fitted holdout and full
sample model. The bootstrap resamples training taxa with replacement (40
replicates, seed `20261231`) within the four primary full/high-census fits,
refits both marginal location-scale models and `rho`, and repeats the profile.
A cap is numerically resolved only if the production integration is converged
and the loss minimum is stable; it is statistically identified only if finite
`k` is selected consistently across resamples and held-out splits/masks with
calibrated predictive gains. Numerical resolution and statistical
identifiability are reported separately.

For the uncapped growth model (`k = 0`), each training fold defines
`x_max = max(log10(Nc_train)) - 7`. For held-out taxa with `x > x_max`, the
spread functions are independently either continued (`sigma(x)`) or held at
`sigma(x_max)`: `continue_continue`, `hold_T` (hold `sigma_T`, continue
`sigma_p`), `hold_p`, and `hold_both`. All location trends and `rho` are held
fixed. `unchanged` is the unperturbed growth model and serves as the
in-support negative control: by construction every perturbation must leave
predictions for `x <= x_max` exactly unchanged. Perturbations are fixed a
priori and are never selected using held-out outcomes. Results are separated
into `all`, `in_support`, `extrapolating`, and `Nc >= 1e7` regions, with
component-specific q90/q95 pinball loss and both unweighted and
observation-weighted coverage, and compared against the audited Stage 1
per-component growth/cap and Stage 2 joint growth/cap baselines.

## 4. Results

### 4.1 Numerical validation and deterministic quantiles

The frozen convergence audit compares orders 16--96 against order 96 on the
full legacy fit for both quadrature branches. Production relative errors are
at most `1.11e-4` (at `k=1000`, `pi_co`, adaptive branch), below the frozen
`5e-4` tolerance; the maximum error in the low-cap Gauss--Hermite branch is
`1.9e-6` (`k=50`, `pi_co`). At `k=0` the analytic total quantile equals the
reported total exactly; all component quantiles are nonnegative, no component
quantile exceeds the total quantile at `k=0`, and all quantiles are
nondecreasing. Changing `k` from 0 to `1e-10` changes every reported quantile
by at most `2.95e-12` relative. Representative full-legacy component
quantiles at `k=0` are `pi_ch` `0.004542/0.006949` and `pi_co`
`0.000891/0.001361` at q90/q95 (`pi_total` `0.005433/0.008307`).

### 4.2 Fixed-parameter profiles and seed reconciliation

With Stage 2 marginal estimates and `rho` held fixed, training loss over the
frozen `k` grid selects a finite cap for all 30 fitted models: best `k` is 2
(1 legacy, 2 current-PAF fits), 5 (3 legacy, 5 current), or 10 (11 legacy, 8
current). Best finite-cap improvement relative to `k=0` is modest: median
`-1.71%` for legacy fits (range `-2.73%` to `-0.03%`) and `-1.12%` for
current-PAF fits (`-2.64%` to `-0.04%`). The 1% near-optimal band includes
`k=0` in only 10/30 fits (3/15 legacy, 7/15 current-PAF); the median
near-optimal lower bound is `k=5` for legacy and `k=0.5` for current-PAF.
For the full legacy fit the best grid point is `k=10` (`A=0.1`), with loss
`0.000339` versus `0.000345` at `k=0`; for the full current-PAF fit the
corresponding values are `0.000349` versus `0.000353`. The improvement is
component-specific: for full legacy, `pi_ch` loss falls from `0.000415` to
`0.000402` and `pi_total` from `0.000512` to `0.000503`, while `pi_co` loss
rises slightly from `0.000108` to `0.000111`; the same direction occurs in
the current-PAF fit (`pi_co` `0.000114` to `0.000116`). Across all 30 fits,
at the total-loss-optimal `k`, `pi_ch` loss improves in every fit (median
`-1.99%`) while `pi_co` loss worsens in 27/30 fits (median `+1.28%`); viewed
alone, `pi_co` selects `k=0` in 17/30 fits. The cap's training gain is thus
not coherent across the two GC classes.

Seed reconciliation confirms that the deterministic profile removes the
finite-draw roughness of the Stage 2 seed scan without removing the cap
scale variation across seeds. At the five Stage 2 seed-specific `A_hat`
values, deterministic relative training-loss changes are smooth and small:
full legacy `-1.50%` to `-1.82%` (simulation draw-based changes `-0.29%` to
`-0.54%`), and legacy `Nc >= 1e7` `-0.005%` to `-0.265%` (simulation
`-0.0001%` to `-0.125%`). For the current-PAF `Nc >= 1e7` split, two of the
five simulation seeds report `A=infinity`; deterministic evaluation at those
same seeds gives zero change by construction, while finite seed
`A_hat=0.175` implies a deterministic `k=5.71` loss change of `+0.070%`.

The 89-interval census sensitivity (Stage 2 endpoint parameter fits)
preserves the finite-cap direction but shifts the optimum: all three
endpoint models select `k=10` (`A=0.1`) on the grid; the 1% near-optimal
`k` ranges are `2--10` at low/high endpoints and `5--10` at the point
endpoint, while the corresponding Stage 2 simulation `A_hat` values are
`0.149` (point), `0.183` (low), and `0.172` (high).

### 4.3 Training-only bootstrap uncertainty

Forty training-only bootstrap replicates per primary fit separate numerical
resolution from sampling identifiability. On the coarse bootstrap grid
`{0, 0.05, 0.5, 5, 50, 1000}`, both full-sample fits select finite `k` in
every replicate (`frac_best_k0 = 0`; median `k = 5`, 5th--95th percentiles
`5--5`), with `k=0` inside the 1% near-optimal band in only `20%` (legacy)
and `35%` (current-PAF) of replicates. In contrast, the high-census holdout
fits do not identify a cap: `k=0` is the loss-minimising grid point in `32.5%`
(legacy) and `37.5%` (current-PAF) of replicates, median best `k` is `5`
(legacy) and `0.5` (current-PAF), and `k=0` lies inside the near-optimal band
in `95.0%` and `97.5%` of replicates respectively. Thus the appearance of a
stable finite cap in the full sample is not reproduced by resampling within
the training folds used for high-census prediction. Numerical precision does
not resolve this split dependence.

### 4.4 Two-by-two extrapolation diagnostic

The in-support negative control is exact: for every held-out fold, every
perturbation and every component, the maximum absolute prediction change
relative to unperturbed growth for `x <= x_max` is `0.0`
(`stage3_negative_control.tsv`), and all perturbation loss/coverage effects
in the `in_support` region are exactly zero. This confirms that the
perturbations act only beyond each training set's upper census boundary.

In the extrapolating region, the effect is overwhelmingly from continuing the
fitted decline in `sigma_T` rather than `sigma_p`. For legacy `pi_co` q95,
continuing both spreads gives mean pinball loss `0.000144` and weighted
coverage `0.8339`; holding `sigma_T` constant beyond `x_max` changes loss to
`0.000130` (`-10.08%`) and weighted coverage to `0.8983` (`+6.44` percentage
points), while holding `sigma_p` alone gives `0.000144` and `0.8339`.
The 2×2 interaction is small (`+5.1e-7` loss; `+0.34` points weighted
coverage). For current-PAF `pi_co` q95, holding `sigma_T` lowers loss by
`15.84%` and raises weighted coverage from `0.8034` to `0.8881`; holding
`sigma_p` alone changes loss by `-1.06%` and coverage by `0.00` points; the
interaction is `+0.68` coverage points. Similar directions occur at q90 and
for `Nc >= 1e7`: legacy `pi_co` q95 weighted coverage rises from `0.8624` to
`0.8972` under `hold_T`, and the extrapolating q90 coverage rises from
`0.7153` to `0.8034` (legacy) and from `0.6915` to `0.7932` (current-PAF).

The cost of holding `sigma_T` is a large deterioration in the other
components' extrapolating tails: for legacy q95, `pi_total` loss rises
`28.15%` and `pi_ch` loss rises `30.11%` under `hold_T` (current-PAF
`+18.85%` and `+24.00%`), with q95 weighted coverage pushed to `0.9763`
(legacy) and `0.9695` (current-PAF). The two-component trade-off is therefore
structural: continuing the declining `sigma_T` gives sharper upper-tail
predictions and lower loss for `pi_total`/`pi_ch`, but produces
undercoverage and worse loss for `pi_co`; holding it constant repairs
`pi_co` coverage and loss at the cost of over-covering and degrading
`pi_total`/`pi_ch`. Holding both spreads is almost identical to holding
`sigma_T` alone; holding `sigma_p` alone has negligible effect.

Against the audited stages in the extrapolating region, legacy `pi_co` q95
loss/weighted coverage is `0.000130`/`0.8712` for Stage 1 growth,
`0.000127`/`0.8678` for Stage 1 cap, `0.000141`/`0.8339` for Stage 2 joint
growth and `0.000138`/`0.8339` for Stage 2 joint cap. Deterministic
continuation (`0.000144`/`0.8339`) confirms that the Stage 2 joint-growth
undercoverage persists without Monte Carlo error and is not a draw artifact;
`hold_T` moves `pi_co` toward the Stage 1-coverage range but moves the other
components away from it. In the `Nc >= 1e7` region the same contrast appears:
legacy `pi_co` q95 weighted coverage is `0.8624` under continued spreads and
`0.8972` under `hold_T`, versus `0.8716` (joint growth), `0.8642` (joint cap),
`0.8954` (Stage 1 growth), and `0.8899` (Stage 1 cap).

## 5. Verdict

1. **Numerical error is resolved and is not the source of the cap's
   split-dependent instability.** The deterministic engine is converged
   (`1.11e-4` maximum production relative error against a `5e-4` tolerance),
   coherent and exactly nested at `k=0`; direct SciPy quadrature agrees to
   `2.94e-5` or better in CDF for selected taxa across both quadrature
   branches. Deterministic seed reconciliation smooths the Stage 2 simulation
   roughness but leaves the finite-cap optimum modest and split dependent:
   full samples prefer finite `k` in every bootstrap replicate, whereas
   high-census holdout fits select `k=0` in roughly one third of replicates
   and include `k=0` in the near-optimal band in `95--97.5%`.
2. **Cap identification does not survive as a coherent component-level
   result.** At the total-loss-optimal `k`, the cap improves `pi_ch` in all
   30 fitted profiles (median `-1.99%`) but worsens `pi_co` in 27/30 (median
   `+1.28%`); `pi_co` alone selects `k=0` in 17/30 fits. The training gain is
   therefore driven by the GC-changing/total component and conflicts with the
   GC-conserving component, and held-out comparisons do not establish
   calibrated predictive gains for saturation across masks and splits.
3. **The high-census `pi_co` undercoverage is a structural extrapolation
   result, not a numerical artifact.** Continuing the fitted decline in
   `sigma_T` beyond the training census range produces undercoverage and
   worse `pi_co` tail loss; holding `sigma_T` constant repairs coverage and
   `pi_co` loss while leaving in-support predictions exactly unchanged.
   The perturbation is not a biological identification: it shows that the
   local log-linear spread trend is doing the damage and that tail
   assumptions for the two GC classes cannot be chosen universally. The
   appropriate revision is to flag high-census component tails as
   extrapolation-sensitive and report both continued- and held-spread
   sensitivities, not to adopt a new cap or a new biological claim.
4. **Do not favour saturation.** A saturation interpretation requires stable
   finite cap identification and reproducible calibrated predictive gains;
   neither is present across splits, masks, components or perturbations. The
   deterministic analysis supports retaining the non-saturating growth model
   as a provisional description with explicit tail sensitivity, while leaving
   the mechanistic explanation of the shallow empirical edge open.

## 6. Reproducibility, files and claim boundaries

`analysis/plateau_stage3.py` reproduces the protocol, deterministic
quantiles, profiles, seed reconciliation, bootstrap and extrapolation
diagnostic; `analysis/plateau_stage3_intervals.py` reproduces the 89-interval
endpoint sensitivity; and `analysis/plateau_stage3_checks.py` reproduces the
independent checks. The frozen design is
`analysis/plateau_stage3/stage3_design.json`; all machine-readable outputs
are in `analysis/plateau_stage3/` (see `README.md` there). The independent
checks pass, including exact in-support negative control, convergence below
tolerance, ordering/nesting, seed reconciliation and direct quadrature
agreement. `model_routing_evidence.json` records the executor environment and
confirms no worker subagents were spawned.

No manuscript, supplement, release tag or deposit was modified. The report
is a Stage 3 research artifact and does not add claims or citations to the
paper. The shallow empirical upper edge, the single-site gBGC bound and the
total-diversity question remain separate claims; the two-by-two perturbation
diagnostic is a tail-assumption sensitivity analysis, not evidence for a
particular biological mechanism.
