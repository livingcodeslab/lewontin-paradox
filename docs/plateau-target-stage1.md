# Stage 1 — reproduce and delimit the target

Dialectic run `d-20261226T115637-574a0569`, stage 1. Repository snapshot `fa9cb87`.
This is an internal research report; it does not alter the manuscript or supplement.

## Verdict

The archived component slopes reproduce exactly (largest absolute error
`9.714e-17`, 60 of 60 rows). Under a frozen design, a linear-location /
positive-log-spread growth model fits the broad survey without requiring a
finite cap. Adding the saturating transform `Y/(1 + Y/A)` and learning `A` on
training taxa does not improve held-out q90 or q95 quantile loss consistently
across clades, census sources or census intervals. The cap estimate is usually
far above the observed range and is unstable; it never improves the high-census
holdouts. The simple growth model is also not well calibrated in the
high-census tail: q90 exceeds its nominal exceedance in every split and is
worst in the census holdout. This is a target-delimitation result, not a
rejection of all possible saturation mechanisms: no predictive need for a
finite cap has been established, and the growth model needs a better joint
history/spectrum treatment before the upper edge can be called a fixed target.

## 1. Reproduction of the archived component slopes

`analysis/plateau_target.py` reads the committed summaries
`results/vgp500/v1/swdef_audit/figure_data_species.tsv` and
`current_core_mask_species_summary.tsv`, and reproduces the 60 rows of
`results/vgp500/v1/swdef_audit/edge_sensitivity/component_slopes.tsv` with
independent linear quantile regressions (SciPy `linprog`, equal weights, free
intercept and slope, base-10 logarithms; no phylogenetic covariance).
Largest absolute difference between archived and reproduced slopes:
**9.714e-17**.

What is fitted: for each sample *and* component, `log10(heterozygosity)` on
`log10(Nc)` at q50, q90, q95 and q99. Samples are primary (`Nc >= 1e4`,
`n=256`), screened (`flag == 0`, `n=181`), high census (`Nc >= 1e7`, `n=109`),
and the 255-taxon matched legacy/current-mask samples. Full reproduced table:
`results/vgp500/v1/plateau_target/reproduction_component_slopes.tsv`.

## 2. Frozen target and holdout design

Frozen before the model comparison in `analysis/plateau_target.py`; the exact
record is `results/vgp500/v1/plateau_target/frozen_design.json`.

- **Primary sample:** 256 taxa with `has_census`, `Nc >= 1e4` and all three
  components (`pi_total`, `pi_ch`, `pi_co`) positive. This includes 181
  screened and 109 with `Nc >= 1e7`.
- **Census-source groups** (recovered from `results/vgp500/v1/nc_master.tsv`
  and matched by genus/species and exact census value): Bird Callaghan2021
  (109), Greenspoon models (68), IUCN (24), Marine stock assessments (22),
  Other/misc (21), NatureServe/BirdLife (12).
- **Cutoffs recorded:** `Nc >= 1e4`, `1e5`, `1e6`, `1e7`.
- **Growth model:** `log10(Y)` has linear location
  `mu = a + b*(log10(Nc)-7)` and positive log-linear spread
  `sigma = exp(c + d*(log10(Nc)-7))`; quantiles are
  `Q_tau = mu + sigma*Phi^{-1}(tau)` with tau in
  `{0.10, 0.25, 0.50, 0.75, 0.90, 0.95}`, fitted by pinball loss on training
  taxa. The response `Y` is total heterozygosity or one of the two components.
- **Cap model:** `Q_tau^cap = Q_tau^growth / (1 + Q_tau^growth / A)` on the
  original scale. `A` is learned on training taxa only; `A = infinity` is the
  unbounded growth baseline. A cap is only reported if it improves the
  training fit.
- **Holdouts:** leave-one-clade-out for Birds, Mammals, Fish and Reptiles
  (Amphibians n=2 cannot train a separate model); leave-one-census-source-group-
  out for the six source groups; screened-versus-flagged quality split; and
  census-interval holdouts fitting below and testing above `1e6` and `1e7`.

## 3. Full-sample fit and cap behaviour

At the primary cutoff (`Nc >= 1e4`, `n=256`), the growth model gives positive
location slopes and negative spread slopes for all three responses:

| response | location slope | spread slope (log10 spread per decade) | cap `A` | max observed |
|---|---:|---:|---:|---:|
| `pi_total` | 0.1279 | -0.1392 | 0.129 | 0.0164 |
| `pi_ch` | 0.1284 | -0.1233 | 0.0656 | 0.0127 |
| `pi_co` | 0.1487 | -0.1478 | 0.190 | 0.00379 |

The fitted cap scale is 5–50 times the largest observed value of the
corresponding response, so it is not a cap near the data range. Even with this
cap, the in-sample q90/q95 losses are slightly worse than the unbounded growth
model: e.g. for `pi_total` q90 loss 0.001309 -> 0.001317 and q95 0.001256 ->
0.001278 (`cutoff_sensitivity.tsv`). Across cutoff sensitivity (`Nc >= 1e4` to
`1e7`), the cap never improves q90 or q95 for `pi_total` or `pi_ch`; the
`pi_co` differences are negligible. These are in-sample summaries, not
validation.

## 4. Held-out q90/q95 performance

`holdout_summary.tsv` reports the relative change in pinball loss,
`(cap - growth)/growth`, and the count of comparisons in which the cap is
better:

| holdout | quantile | mean relative change | range across groups | cap better |
|---|---:|---:|---:|---:|
| clade | q90 | -0.00096 | -0.0098 to +0.0066 | 7 / 12 |
| clade | q95 | +0.00909 | +0.0009 to +0.0221 | 0 / 12 |
| census source | q90 | +0.00247 | -0.0075 to +0.0162 | 5 / 18 |
| census source | q95 | +0.01221 | 0.0000 to +0.0316 | 0 / 18 |
| census interval | q90 | +0.00410 | 0.0000 to +0.0135 | 0 / 6 |
| census interval | q95 | +0.00547 | 0.0000 to +0.0170 | 0 / 6 |
| quality | q90 | -0.00769 | -0.0217 to 0.0000 | 3 / 6 |
| quality | q95 | -0.00078 | -0.0028 to +0.0004 | 2 / 6 |

Overall, q95 is worsened by the cap in 40 of 42 held-out comparisons (2
better, mean relative increase 0.85%); q90 is mixed (15 of 42 better). The
direction is therefore not stable across clades, sources or census intervals,
and the cap never helps when extrapolating to the high-census tail. The
training model selected `A = infinity` in 16 of 84 component-split cases; in
the rest `A` was large relative to observed maxima. In the high-census
holdouts (`Nc >= 1e7`), the cap is worse for total and `pi_ch` at both q90 and
q95; `pi_co` differences are zero to the shown precision.

## 5. Calibration and the remaining target

Exceedance is the fraction of held-out observations above the predicted
quantile (`calibration_summary.tsv`; nominal exceedance is 0.10 at q90 and 0.05
at q95):

| holdout | q90 coverage | q90 exceedance | q95 coverage | q95 exceedance |
|---|---:|---:|---:|---:|
| clade | 0.876 | 0.124 | 0.965 | 0.035 |
| census source | 0.872 | 0.128 | 0.943 | 0.057 |
| census interval | 0.833 | 0.167 | 0.918 | 0.082 |
| quality | 0.854 | 0.146 | 0.908 | 0.092 |

The growth model under-covers the upper tail in the high-census holdouts
(q90 exceedance 0.167; q95 0.082) and in the flagged/screened quality split.
The cap changes these numbers only slightly and, in the census holdout, makes
coverage worse (q90 0.824; q95 0.912). Thus this analysis does not provide a
calibrated upper-edge predictor; it shows that the simple growth model plus a
single cap parameter is not enough.

## 6. What this means for the next stage

- The survey provides a target for **continued growth with changing spread**
  as well as for a cap: the fitted growth model has positive location slopes
  and negative spread slopes. A narrowing-spread/history explanation remains
  viable, but its tail calibration is poor and needs a joint total-and-spectrum
  model with held-out uncertainty.
- No evidence here justifies inserting a finite saturation parameter into the
  theoretical account. The cap's learned scale lies far above the data; it
  does not improve held-out q90/q95; and it is inconsistent across groups.
- The high-census holdout is the hardest test: both q90 and q95 exceed nominal
  rates, especially for `pi_co` (q90 coverage 0.752 at `Nc >= 1e7`). This
  flags the upper tail as unresolved rather than as a measured plateau.
- Next stage should (i) fit total and spectrum shares jointly with ordered
  quantiles, (ii) test shared pair-time/clock constraints with independent
  mutation/history information, and (iii) distinguish a finite-range slope from
  a limiting ceiling before treating the survey as evidence for a cap.

## 7. Outputs and reproduction

Run:

```sh
python3 -B analysis/plateau_target.py
```

Artifacts under `results/vgp500/v1/plateau_target/`:

- `reproduction_component_slopes.tsv` — archived versus reproduced slopes and errors.
- `frozen_design.json` — frozen samples, model, cutoffs and holdouts.
- `holdout_model_scores.tsv` — per-group/component/quantile growth and cap scores, coverage and `A`.
- `holdout_direction.tsv` — cap-minus-growth loss and direction counts.
- `holdout_summary.tsv` — aggregate relative loss changes by split and quantile.
- `calibration_summary.tsv` — mean coverage and exceedance by split, quantile and model.
- `cutoff_sensitivity.tsv` — in-sample fits at `Nc >= 1e4`, `1e5`, `1e6`, `1e7`.

Limitations: separate component fits are not constrained to sum to total and
share quantile predictions; no phylogenetic covariance; no mutation-rate
calibration; census uncertainty intervals are not available for all taxa;
census source parsing reconstructs `nc_master.tsv` records as described in the
script; the learn-one-out samples are small for some groups; and this is a
shape comparison, not a causal or hazard test.
