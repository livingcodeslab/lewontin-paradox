# Stage 1 — reproduce and delimit the target

Dialectic run `d-20261226T115637-574a0569`, stage 1. Repository snapshot `fa9cb87`.
This is an internal research report; it does not alter the manuscript or supplement.

## Verdict

The archived component slopes reproduce exactly (largest absolute error
`9.714e-17`, 60 of 60 rows). Under a frozen design, a linear-location /
positive-log-spread growth model fits the broad survey. Adding the saturating
transform `Y/(1 + Y/A)` and learning `A` on training taxa improves held-out
q90/q95 quantile loss in the in-support clade, census-source and quality
holdouts, but **not** in the census-interval extrapolation holdouts, where it
is worse at both quantiles. The learned cap scale is far above the observed
response range (finite estimates are 5.8–614 times the test maximum, median
13.4; 8 of 42 fitted models select `A = infinity`), so the fit does not identify
a plateau near the observed upper edge. The growth model also remains badly
calibrated in the high-census tail. The corrected result is therefore mixed:
the cap shape has modest predictive value in supported ranges, but it fails the
out-of-range test and cannot be read as a measured finite plateau. The target
remains unresolved; the next stage must test a joint history/spectrum model and
out-of-range prediction before treating a cap as required.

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
  `results/vgp500/v1/nc_master.tsv` and matched by genus/species and exact
  census value): Bird Callaghan2021 (109), Greenspoon models (68), IUCN (24),
  Marine stock assessments (22), Other/misc (21), NatureServe/BirdLife (12).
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
- **Extrapolation flags:** each holdout has `test_extrapolates = True` when
  any test census exceeds the training maximum. This occurs for all census-
  interval holdouts (`109/169` and `109/109` test rows above the maximum), the
  Fish clade holdout (`7/32`), the screened quality holdout (`7/181`) and the
  Other/misc source holdout (`3/21`). See
  `analysis/plateau_target/holdout_extrapolation.tsv`; these comparisons are not
  in-support validation.

## 3. Full-sample fit and cap behaviour

At the primary cutoff (`Nc >= 1e4`, `n=256`), the growth model gives positive
location slopes and negative spread slopes for all three responses:

| response | location slope | spread slope (log10 spread per decade) | cap `A` | max observed |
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
| census interval | q90 | +1.36% | 0 to +5.43% | 0/6 | 3/6 | 3/6 |
| census interval | q95 | +1.81% | 0 to +7.61% | 0/6 | 3/6 | 3/6 |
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
tied in 7 (mean -3.13%). All census-interval holdouts are extrapolating by
construction and the cap never improves there.

## 5. Calibration and the remaining target

Exceedance is the fraction of held-out observations above the predicted
quantile (`calibration_summary.tsv`; nominal exceedance is 0.10 at q90 and 0.05
at q95):

| holdout | q90 growth coverage / exceedance | q90 cap | q95 growth coverage / exceedance | q95 cap |
|---|---:|---:|---:|---:|
| clade | 0.876 / 0.124 | 0.873 / 0.127 | 0.965 / 0.035 | 0.946 / 0.054 |
| census source | 0.872 / 0.128 | 0.864 / 0.136 | 0.943 / 0.057 | 0.929 / 0.071 |
| census interval | 0.833 / 0.167 | 0.824 / 0.176 | 0.918 / 0.082 | 0.912 / 0.088 |
| quality | 0.854 / 0.146 | 0.850 / 0.150 | 0.908 / 0.092 | 0.908 / 0.092 |

The growth model under-covers the upper tail in every split at q90 and in the
high-census and quality splits at q95; the census-interval holdout is worst
(q90 coverage 0.833; q95 0.918). The cap does not repair this: it slightly
lowers coverage in the census and source splits (though it reduces the clade
q95 exceedance toward nominal). The highest-census subset (`Nc >= 1e7`) has
q90 coverage 0.752 for `pi_co`. Calibration remains a first-order problem, so
the cap's modest loss improvement cannot establish a physical saturation scale.

## 6. What this means for the next stage

- The survey provides a target for **continued growth with changing spread**
  as well as for a cap: the fitted growth model has positive location slopes
  and negative spread slopes. A narrowing-spread/history explanation remains
  viable, but its tail calibration is poor and needs a joint total-and-spectrum
  model with ordered quantiles and explicit extrapolation reporting.
- The cap model has modest in-support predictive value for q95/q90 in clades
  and census sources; this is worth testing further rather than discarding.
  But it fails on the census-interval extrapolation holdouts, its learned
  asymptote is far above observed responses (finite estimates 5.8–614 times the
  test maximum; `A = infinity` in 8/42 fitted models), and it does not fix
  calibration. It is not evidence for a finite plateau at the observed upper
  edge.
- The high-census holdout is the hardest test: both q90 and q95 exceed nominal
  rates, especially for `pi_co`. This flags the upper tail as unresolved.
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
- `frozen_design.json` — frozen samples, model, cutoffs and holdouts.
- `holdout_model_scores.tsv` — per-group/component/quantile growth and cap scores, coverage, `A`, and extrapolation fields.
- `holdout_direction.tsv` — cap-minus-growth loss and better/worse/tie flags.
- `holdout_summary.tsv` — aggregate relative loss changes and better/worse/tie counts by split and quantile.
- `holdout_extrapolation.tsv` — train/test census ranges and extrapolation flags.
- `cap_fit_summary.tsv` — one row per fitted model (42 fitted models), cap scale and response range.
- `calibration_summary.tsv` — mean coverage and exceedance by split, quantile and model.
- `cutoff_sensitivity.tsv` — in-sample fits at `Nc >= 1e4`, `1e5`, `1e6`, `1e7`.

Limitations: separate component fits are not constrained to sum to total and
share quantile predictions; no phylogenetic covariance; no mutation-rate
calibration; census uncertainty intervals are not available for all taxa;
census source parsing reconstructs `nc_master.tsv` records as described in the
script; learn-one-out samples are small for some groups; several holdouts
include census extrapolation and are flagged; and this is a shape comparison,
not a causal or hazard test.
