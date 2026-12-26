# Stage 1 — reproduce and delimit the target

Dialectic run `d-20261226T115637-574a0569`, stage 1. Repository snapshot `fa9cb87`.
This is an internal research report; it does not alter the manuscript or supplement.

## Verdict

The archived component slopes reproduce exactly (largest absolute error
`9.714e-17`, 60 of 60 rows). Under a frozen design, a linear-location /
positive-log-spread growth model fits the broad survey. Adding the saturating
transform `Y/(1 + Y/A)` and learning `A` on training taxa improves held-out
q90/q95 quantile loss in the in-support clade, census-source and quality
holdouts, but **not** in the census-threshold extrapolation holdouts, where it
is worse at both quantiles. The learned cap scale is far above the observed
response range (finite estimates are 5.8–614 times the test maximum, median
13.4; 8 of 42 fitted models select `A = infinity`), so the fit does not identify
a plateau near the observed upper edge. Calibration remains poor in the
high-census and quality splits, and the two flagship taxa have census
intervals that change the extreme 99th-percentile slope. The corrected result
is therefore mixed: the cap shape has modest predictive value in supported
ranges, but it fails the out-of-range test and cannot be read as a measured
finite plateau. The target remains unresolved; the next stage must test a joint
history/spectrum model and out-of-range prediction before treating a cap as
required.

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
`analysis/plateau_target/reproduction_component_slopes.tsv`.

## 2. Frozen target and holdout design

Frozen before the model comparison in `analysis/plateau_target.py`; the exact
record is `analysis/plateau_target/frozen_design.json`.

- **Primary sample:** 256 taxa with `has_census`, `Nc >= 1e4` and all three
  components (`pi_total`, `pi_ch`, `pi_co`) positive. This includes 181
  screened and 109 with `Nc >= 1e7`.
- **Census-source groups** (recovered from the malformed
  `results/vgp500/v1/nc_master.tsv` and matched by genus/species and numeric
  census value: 203/256 exact, 256/256 within `rtol=1e-6, atol=1e-6`):
  Bird Callaghan2021 (109), Greenspoon models (68), IUCN (24), Marine stock
  assessments (22), Other/misc (21), NatureServe/BirdLife (12).
- **Census uncertainty intervals (frozen):** _Spea bombifrons_ uses 550,000
  (midpoint of NatureServe's 100,000–1,000,000 category; may exceed 1,000,000);
  _Electrona antarctica_ uses 8.83e12 (reported 95% CI 6.46–12.32e12)
  (`manuscript-content.typ:169–177`). Primary fits use these point values.
  Sensitivity refits the full primary sample over the 3×3 grid of low / point /
  high values for the two taxa (`census_uncertainty_sensitivity.tsv`); no
  other census uncertainty intervals are available in the committed tables.
  Threshold cutoffs are **not** treated as census uncertainty intervals.
- **Cutoffs recorded:** `Nc >= 1e4`, `1e5`, `1e6`, `1e7`.
- **Growth model:** `log10(Y)` has linear location
  `mu = a + b*(log10(Nc)-7)` and positive log-linear spread
  `sigma = exp(c + d*(log10(Nc)-7))`; quantiles are
  `Q_tau = mu + sigma*Phi^{-1}(tau)` with tau in
  `{0.10, 0.25, 0.50, 0.75, 0.90, 0.95}`, fitted by pinball loss on training
  taxa. The response `Y` is total heterozygosity or one of the two components.
  The spread coefficient `d` is the slope of `log(sigma)` against `log10(Nc)`.
- **Cap model:** `Q_tau^cap = Q_tau^growth / (1 + Q_tau^growth / A)` on the
  original scale. `A` is learned on training taxa only; `A = infinity` is the
  unbounded growth baseline. A cap is only reported if it improves the
  training fit.
- **Holdouts:** leave-one-clade-out for Birds, Mammals, Fish and Reptiles
  (Amphibians n=2 cannot train a separate model); leave-one-census-source-group-
  out for the six source groups; screened-versus-flagged quality split; and
  census-threshold holdouts fitting below and testing above `1e6` and `1e7`.
- **Extrapolation flags:** each holdout has `test_extrapolates = True` when
  any test census exceeds the training maximum. This occurs for all census-
  interval holdouts (169/169 and 109/109 test rows above the maximum), the Fish
  clade holdout (7/32), the screened quality holdout (7/181) and the Other/misc
  source holdout (3/21). See `analysis/plateau_target/holdout_extrapolation.tsv`;
  these comparisons are not in-support validation.

## 3. Full-sample fit, cap behaviour and census uncertainty

At the primary cutoff (`Nc >= 1e4`, `n=256`), the growth model gives positive
location slopes and negative natural-log spread slopes for all three
responses:

| response | location slope | spread coefficient `d = d ln(σ)/d log10(Nc)` | cap `A` | max observed |
|---|---:|---:|---:|---:|
| `pi_total` | 0.1279 | -0.1392 | 0.129 | 0.0164 |
| `pi_ch` | 0.1284 | -0.1233 | 0.0656 | 0.0127 |
| `pi_co` | 0.1487 | -0.1478 | 0.190 | 0.00379 |

The fitted cap scale is 5–50 times the largest observed value of the
corresponding response. At the primary cutoff the in-sample q90/q95 losses do
improve slightly (e.g. `pi_total` q90 0.000622 -> 0.000620 and q95 0.000402 ->
0.000387; `cutoff_sensitivity.tsv`). Across cutoff sensitivity (`Nc >= 1e4` to
`1e7`), `A` varies from 0.0177 to 0.338 across components and cutoffs; the cap
improves most q90/q95 in-sample losses slightly, but not `pi_ch` q90 at
`Nc >= 1e7`. These are in-sample summaries, not validation.

Census uncertainty sensitivity (`census_uncertainty_sensitivity.tsv`) over the
3×3 flagship grid leaves the location/spread family stable: location slopes
range 0.126–0.130 for `pi_total`, 0.125–0.130 for `pi_ch` and 0.149–0.151 for
`pi_co`; `d` ranges -0.143 to -0.136, -0.133 to -0.117 and -0.150 to -0.136,
respectively. The q99 slope is much more sensitive, ranging 0.00318–0.0429
total, 0.00273–0.0544 GC-changing and 0.01742–0.01810 GC-conserving. Thus the
extreme-slope diagnostic depends strongly on the uncertain censuses of these
two high-diversity taxa, while the central location/spread comparison is
stable.

## 4. Held-out q90/q95 performance

`holdout_summary.tsv` reports the relative change in pinball loss,
`(cap - growth)/growth`, and counts of better/worse/tied comparisons (ties are
kept separate):

| holdout | quantile | mean relative change | range across groups | better | worse | ties |
|---|---:|---:|---:|---:|---:|---:|
| clade | q90 | -1.90% | -8.82% to +2.69% | 8/12 | 4/12 | 0/12 |
| clade | q95 | -5.86% | -15.35% to +0.31% | 11/12 | 1/12 | 0/12 |
| census source | q90 | -0.80% | -4.96% to +4.23% | 10/18 | 6/18 | 2/18 |
| census source | q95 | -4.77% | -21.25% to +6.97% | 12/18 | 4/18 | 2/18 |
| census threshold | q90 | +1.36% | 0 to +5.43% | 0/6 | 3/6 | 3/6 |
| census threshold | q95 | +1.81% | 0 to +7.61% | 0/6 | 3/6 | 3/6 |
| quality | q90 | -3.02% | -9.77% to 0 | 3/6 | 0/6 | 3/6 |
| quality | q95 | -3.90% | -12.48% to 0 | 3/6 | 0/6 | 3/6 |
| **overall** | **q90** | **-1.12%** | -9.77% to +5.43% | **21/42** | **13/42** | **8/42** |
| **overall** | **q95** | **-4.02%** | -21.25% to +7.61% | **26/42** | **8/42** | **8/42** |

By component at q95, the mean relative loss change is -7.24% for `pi_ch`
(10/14 better), -3.17% for `pi_total` (10/14 better) and -1.64% for `pi_co`
(6/14 better). The correction is strongest in the supported clade and source
groups. Among the 27 in-support comparisons, q90 is better in 17, worse in 9
and tied in 1 (mean -1.43%); q95 is better in 21, worse in 5 and tied in 1
(mean -4.51%). Among the 15 extrapolating comparisons, q90 is better in 4,
worse in 4 and tied in 7 (mean -0.57%); q95 is better in 5, worse in 3 and
tied in 7 (mean -3.13%). All census-threshold holdouts are extrapolating by
construction and the cap never improves there.

## 5. Calibration and the remaining target

`calibration_summary.tsv` reports both an unweighted mean over held-out
group/component cells (`mean_coverage`) and coverage weighted by the number of
held-out observations (`weighted_coverage`). These weighting choices matter;
e.g. growth q90 clade coverage is 0.876 unweighted but 0.912 weighted. Growth
and cap values (unweighted / observation-weighted coverage):

| holdout | growth q90 | growth q95 | cap q90 | cap q95 |
|---|---:|---:|---:|---:|
| clade | 0.876 / 0.912 | 0.965 / 0.978 | 0.873 / 0.907 | 0.946 / 0.963 |
| census source | 0.872 / 0.904 | 0.943 / 0.970 | 0.864 / 0.896 | 0.929 / 0.956 |
| census threshold | 0.833 / 0.841 | 0.918 / 0.924 | 0.824 / 0.833 | 0.912 / 0.920 |
| quality | 0.854 / 0.796 | 0.908 / 0.870 | 0.850 / 0.793 | 0.908 / 0.870 |

Nominal coverage is 0.90 at q90 and 0.95 at q95. Under observation-weighted
pooling, clade and census-source growth coverage is near nominal at q90 and
above nominal at q95; quality and census-threshold holdouts under-cover at both
quantiles. Under unweighted group/component means, all four q90 clade/source/
census/quality means are below 0.90 (quality is the lowest under weighting,
0.796). The cap lowers weighted coverage slightly in the census and source
splits (it improves loss there despite lowering coverage; loss and coverage
need not move together). The highest-census subset (`Nc >= 1e7`) has q90
coverage 0.752 for `pi_co`. Calibration remains a first-order problem, so the
cap's modest loss improvement cannot establish a physical saturation scale.

## 6. What this means for the next stage

- The survey provides a target for **continued growth with changing spread**
  as well as for a cap: the fitted growth model has positive location slopes
  and negative spread slopes. A narrowing-spread/history explanation remains
  viable, but its calibration is poor in the high-census and quality holdouts
  and needs a joint total-and-spectrum model with ordered quantiles and
  explicit extrapolation reporting.
- The cap model has modest in-support predictive value for q95/q90 in clades
  and census sources; this is worth testing further rather than discarding.
  But it fails on the census-threshold extrapolation holdouts, its learned
  asymptote is far above observed responses (finite estimates 5.8–614 times the
  test maximum; median 13.4; `A = infinity` in 8/42 fitted models), and it does
  not fix calibration. It is not evidence for a finite plateau at the observed
  upper edge.
- The high-census holdout is the hardest test: both q90 and q95 exceed nominal
  rates, especially for `pi_co`. This flags the upper tail as unresolved.
- Census uncertainty in the two flagship taxa affects the extreme high-census
  slopes (q99 range 0.00318–0.0544 total) far more than the central
  location/spread comparison; the next stage should carry these intervals
  explicitly into any target definition.
- Next stage should (i) fit total and spectrum shares jointly with ordered
  quantiles, (ii) test shared pair-time/clock constraints with independent
  mutation/history information, and (iii) distinguish a finite-range slope from
  a limiting ceiling before treating the survey as evidence for a cap.

## 7. Outputs and reproduction

Run:

```sh
python3 -B analysis/plateau_target.py
```

Machine-readable artifacts are under `analysis/plateau_target/`:

- `reproduction_component_slopes.tsv` — archived versus reproduced slopes and errors.
- `frozen_design.json` — frozen samples, model, cutoffs, census thresholds and holdouts.
- `holdout_model_scores.tsv` — per-group/component/quantile growth and cap scores, coverage, `A`, and extrapolation fields.
- `holdout_direction.tsv` — cap-minus-growth loss and better/worse/tie flags.
- `holdout_summary.tsv` — aggregate relative loss changes and better/worse/tie counts by split and quantile.
- `holdout_extrapolation.tsv` — train/test census ranges and extrapolation flags.
- `cap_fit_summary.tsv` — one row per fitted model (42 fitted models), cap scale and response range.
- `calibration_summary.tsv` — unweighted and observation-weighted coverage/exceedance by split, quantile and model.
- `census_uncertainty_sensitivity.tsv` — 3×3 Spea/Electrona census-threshold refits.
- `cutoff_sensitivity.tsv` — in-sample fits at `Nc >= 1e4`, `1e5`, `1e6`, `1e7`.

Limitations: separate component fits are not constrained to sum to total and
share quantile predictions; no phylogenetic covariance; no mutation-rate
calibration; only the two flagship census thresholds are documented in the
manuscript, so the remaining taxa have no frozen interval representation;
census source parsing reconstructs `nc_master.tsv` records as described in the
script; learn-one-out samples are small for some groups; several holdouts
include census extrapolation and are flagged; and this is a shape comparison,
not a causal or hazard test.
