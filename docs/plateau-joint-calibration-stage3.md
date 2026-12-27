# Stage 3: omnibus calibration, compatibility regions and cohort discrepancies

Base: audited Stage 2 (`52d2cc3`; protocol `f46af5e`; report
`docs/plateau-level-matched-stage2.md`), extending approved Stage 1
(`45a7049`). Frozen Stage 3 protocol committed before outcome analysis:
`28c14b6` (`analysis/plateau_joint_calibration_stage3/stage3_design.json`).
Both masks (`legacy_primary`, `current_paf_matched`), both previously inspected
cohorts (`Nc>=1e9`, 9 taxa: 2 birds, 7 fish; nested `Nc>=1e10`, 5 fish), and
the 63-species lower Birds/Fish scatter reference are retained; both cohorts
are **exploratory** and not newly independent confirmation.

## Omnibus test and nuisance treatment

For each candidate `(beta, sigma)` and mask/threshold cohort, the five Stage 2
core statistics (`slope_ols`, `residual_sd_beta`, `log10_H_sd`, `absolute_H_sd`,
`upper_edge_T`) are simulated with paired masks/nested subsets and the shared
location adjustment refitted in every replicate. Calibration uses `B_cal=4000`
and independent test draws `B_test=4000` (seed 20270103). For each statistic,
the calibration empirical CDF gives a two-sided marginal tail
`p_s=2*min(F_s,1-F_s)`; `M=min_s p_s`; `p_omni=(1+#{M_test<=M_obs})/(B_test+1)`.
Two-sided tails capture both directions; component outputs report above/below
calibration-median direction and lower/upper p. Reject a candidate model when
`p_omni<=0.05`. Beta grid has 19 values refined near zero (`-0.5` to `2.0`,
including `0.01,0.025,0.05,0.075,0.1,0.15,0.2,0.25,0.35`); sigma grid has 24
values (fixed 0.05--0.60 plus `sigma_ref=0.285397` and `0.25--2x sigma_ref`).
Primary inference uses baseline mutation and zero observation uncertainty;
sensitivity uses all seven mutation scenarios and both observation modes at
six beta and four sigma values (1,344 cells; `B_cal=B_test=2000`, seed 20270104).

## Calibration size, power and original-rule comparison

Independent validation (`B_val=2000`, seed 20270105) across 21 representative
beta×scatter true models gives calibrated rejection rates **0.037--0.066**;
all size rows lie within the frozen tolerance `0.05 +/- 0.02` (pass). The
Stage 2 original rule (all five statistics inside central 95% calibration
intervals) rejects **0.096--0.182** on the same matched simulations, confirming
that the previous five-statistic rule was substantially oversized.

Power for rejecting beta=1 at reference scatter is 1.000 at true beta
0/0.05/0.1, 0.998--1.000 at 0.25, 0.888--1.000 at 0.5, 0.337--0.922 at 0.75,
and false rejection 0.042--0.060 at true beta=1. For distinguishing beta=0 from
small positive growth (candidate beta=0, sigma_ref), calibrated rejection is
0.049--0.063 at true beta 0.01--0.025, 0.062--0.078 at 0.05, 0.069--0.128 at
0.075, 0.086--0.219 at 0.1, 0.138--0.472 at 0.15, 0.220--0.743 at 0.2,
0.318--0.922 at 0.25 and 0.556--0.998 at 0.35; tiny positive growth is not
distinguishable from beta=0 at this sample size. For rejecting reference
scatter at beta=0, power is 0.826--0.998 for true sigma 0.25 sigma_ref,
0.172--0.486 for 0.5, 0.051--0.088 for 0.75, false rejection 0.046--0.054 at
1, and 0.164--0.180 / 0.310--0.438 / 0.584--0.784 at 1.25/1.5/2 sigma_ref.
Binomial MCSEs and matched original-rule rates are in
`stage3_calibration_validation.tsv` and `stage3_original_vs_calibrated.tsv`.

## Compatibility regions: fixed reference scatter versus freely varied scatter

At fixed `sigma=sigma_ref`, calibrated compatibility is:
- legacy `Nc>=1e9`: 3 betas (`0.025,0.05,0.075`; best beta=0.05, p=0.0585), beta=0 and beta=1 rejected;
- current `Nc>=1e9`: 0 compatible betas (best beta=0.05, p=0.0212);
- legacy `Nc>=1e10`: 8 betas (`-0.1` through `0.15`; best beta=0, p=0.0937), beta=0 compatible, beta=1 rejected;
- current `Nc>=1e10`: 0 compatible betas (best beta=0.10, p=0.0362).
The Stage 2 original rule had zero fixed-reference compatible pairs in all four
groups.

With freely varied scatter, all four mask/threshold groups have nonempty
regions and all include beta=0; beta=1 is incompatible in every group:
- legacy `Nc>=1e9`: 54 pairs, beta 0--0.15, sigma 0.10--0.2854, best beta=0.075/sigma=0.1427 (p=0.723);
- current `Nc>=1e9`: 36 pairs, beta 0--0.10, sigma 0.10--0.225, best beta=0.075/sigma=0.125 (p=0.482);
- legacy `Nc>=1e10`: 125 pairs, beta -0.1--0.20, sigma 0.05--0.3567, best beta=0.05/sigma=0.10 (p=0.992);
- current `Nc>=1e10`: 88 pairs, beta -0.1--0.15, sigma 0.05--0.25, best beta=0.05/sigma=0.0713 (p=0.990).

The four-member dependence-aware rule (both masks × both thresholds, no
p-value multiplication) gives **36 all-four-compatible pairs** at beta
`{0,0.01,0.025,0.05,0.075,0.1}` and sigma 0.10--0.225, **326 all-four-reject**
pairs and **94 mixed** pairs. At fixed sigma_ref there is no all-four-compatible
pair: beta -0.1 through 0.15 are mixed, while beta <=-0.25 and >=0.2
(including beta=1) are all-four-reject. Thus the original Stage 2 empty
regions are not reproduced under the calibrated rule with freely varied
scatter; they are substantially a consequence of the oversized original rule
and the fixed-reference scatter restriction, with mask-specific differences
remaining at fixed scatter.

## Composite model adequacy, cohort discrepancy and direct contrast

Parametric-bootstrap composite adequacy (`B_comp=1000`, seed 20270109) profiles
over the full beta×sigma grid from each group's best observed model. Observed
best models are beta=0.075/sigma=0.1427 (legacy full, p_omni=0.723), beta=0.05/
sigma=0.10 (legacy nested, 0.992), beta=0.075/sigma=0.125 (current full, 0.482),
and beta=0.05/sigma=0.0713 (current nested, 0.990). Composite p-values are
0.879 (legacy full), 0.180 (legacy nested), 0.945 (current full), and 0.124
(current nested); none rejects composite adequacy at 0.05. There is therefore
no evidence against the shared Gaussian model form once beta/scatter are
profiled, though nuisance non-identifiability remains.

Shared nine-species paired cohorts simulated from five common models
(`beta, sigma multiplier`: `(0,0.5),(0,0.75),(0,1),(0.1,1),(0.25,1)`; `B=500`,
seed 20270106) almost never produce the Stage 2 original full-empty/
nested-nonempty pattern: frequencies are 0.006 legacy / 0.004 current / 0.002
both-mask conjunction at `(0,0.5 sigma_ref)`, 0.002 legacy / 0 / 0 at
`(0,sigma_ref)`, and 0 for the other three models. The calibrated-rule pattern
is 0 in every case. Mean original compatible pairs per scan are large (full
44--88; nested 61--149), versus calibrated full 73--122 and nested 98--185.
This pattern is thus a rare outcome of a single common model, not a generic
sampling consequence; it is attributable to the original rule/observed region
rather than the calibrated omnibus.

The direct cohort contrast `slope(full Nc>=1e9) - slope(nested Nc>=1e10)` is
0.0462 legacy and 0.0594 current; paired shared-cohort null two-sided p is
0.360--0.818 across sigma multipliers 0.5--1.5 (sigma_ref p=0.722/0.647). No
evidence of a cohort-slope difference is detected; nested and full cohorts are
not independent.

## Influence, phylogenetic sensitivity and statistic contributions

Leave-one-high-species-out (`B_loo_cal=B_loo_test=2000`, seed 20270108) produces
13 compatibility flips out of 56 deletion×candidate cells, all at beta=0:
7/18 legacy full, 1/18 current full, 5/10 current nested and 0/10 legacy nested.
Influential full-cohort deletions include Gymnoscopelus braueri, Hirundo
rustica, Passer domesticus, Protomyctophum bolini, Sardina pilchardus, Scomber
japonicus and Sprattus sprattus; beta=1 never flips. The full/empty 9-species
result is therefore sensitive to single high-census species.

Named-tip phylogenetic independent contrasts (9 taxa, 8 contrasts) give PIC
slopes 0.1876 legacy (SE 0.1150, residual SD 0.9482, R2 0.275) and 0.1490
current (SE 0.0987, residual SD 0.8258, R2 0.246), versus OLS 0.1021/0.1015;
this is exploratory and does not replace the primary model.

At reference scatter, the driving statistic for beta=0 incompatibility is
`upper_edge_T` in all four groups (p_two 0.0155 legacy full, 0.0490 legacy
nested, 0.0035 current full, 0.0165 current nested); beta=1 is driven by
`slope_ols` (p_two rounded 0.0000; p_omni 0.0002--0.0015). Component p-values
show that beta=0 rejection is shared among absolute/log spread and the edge
statistic, not residual dispersion alone. Sensitivity over seven mutation
scenarios and both observation modes (1,344 cells) gives p_omni range
0.0005--0.8256; compatibility fractions are 0.259 zero and 0.263 stage1_proxy,
beta=1 is compatible in 0/224 cells and beta=0 in 100/224.

## What Stage 3 establishes, and what it does not

1. **Evidence against beta=1:** strong across both masks/thresholds and
   sensitivity scenarios: beta=1 is never compatible in the free-scatter grid
   (0/224 sensitivity cells), power is 1.0 at true beta<=0.1 and high through
   0.5, and slope_ols drives rejection.
2. **Beta=0 versus small positive growth:** beta=0 is compatible across all
   four groups only with freely varied low scatter (sigma 0.10--0.225), and
   fixed-reference compatibility is mask-dependent. Power to distinguish
   beta=0 from true beta<=0.05 is near size; evidence cannot resolve beta=0
   from tiny positive growth, especially in the nested five-species cohort.
3. **Scatter contraction:** free-scatter compatibility requires sigma well
   below `sigma_ref` (best 0.071--0.143; supported minima 0.05--0.10); fixed
   reference compatibility is partial/mask-dependent. Validation power for
   half-reference scatter is modest (0.17--0.49) while quarter-reference
   scatter is strongly detectable; scatter is constrained more strongly below
   than above the reference.
4. **Shared Gaussian model adequacy:** composite p-values do not reject the
   shared Gaussian model, and the original full-empty/nested-nonempty pattern
   is rare under common-model simulations; the apparent Stage 2 pattern is
   largely an artifact of the oversized original rule and fixed nuisance
   choice. Small n and nuisance non-identifiability remain.

All conclusions are model-relative and exploratory: no causal mechanism, no
universal molecular ceiling, and no asymptotic claim is identified. Missing
species-specific recombination maps, historical demography/Ne trajectories
and minimal census interval coverage remain explicit scenario assumptions.
All outputs are under `analysis/plateau_joint_calibration_stage3/`; checks
independently replay the primary grid, validation, contrast, leave-one-out,
phylogeny and sensitivity simulations.
