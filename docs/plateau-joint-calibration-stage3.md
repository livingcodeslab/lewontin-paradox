# Stage 3: omnibus calibration, compatibility regions and cohort discrepancies

Base: audited Stage 2 (`52d2cc3`; protocol `f46af5e`; report
`docs/plateau-level-matched-stage2.md`), extending approved Stage 1
(`45a7049`). Frozen Stage 3 protocol: `28c14b6`
(`analysis/plateau_joint_calibration_stage3/stage3_design.json`). Post-audit
corrections are recorded transparently in `stage3_protocol_amendment.json`;
the frozen file is retained unchanged. Both masks (`legacy_primary`,
`current_paf_matched`), both previously inspected cohorts (`Nc>=1e9`, 9 taxa:
2 birds, 7 fish; nested `Nc>=1e10`, 5 fish), and the 63-species lower Birds/Fish
scatter reference are retained. Both cohorts are **exploratory** samples, not
new independent confirmation.

## Omnibus test and nuisance treatment

For each candidate `(beta, sigma)` and mask/threshold cohort, the five Stage 2
core statistics (`slope_ols`, `residual_sd_beta`, `log10_H_sd`, `absolute_H_sd`,
`upper_edge_T`) are simulated with paired masks/nested subsets and the shared
location adjustment refitted in every replicate. Calibration uses `B_cal=4000`
and independent test draws `B_test=4000` (seed 20270103); every grid row now
records the correct cohort count (`n_high=9` for `Nc>=1e9`, 5 for `Nc>=1e10`;
912 rows each). For each statistic, the calibration empirical CDF gives a
two-sided marginal tail `p_s=2*min(F_s,1-F_s)`; `M=min_s p_s`;
`p_omni=(1+#{M_test<=M_obs})/(B_test+1)`; reject a candidate model when
`p_omni<=0.05`. Component outputs report lower/upper tail p, above/below
calibration-median direction and ties at minimum p. Beta grid has 19 values
refined near zero (`-0.5` to `2.0`, including `0.01,0.025,0.05,0.075,0.1,0.15,
0.2,0.25,0.35`); sigma grid has 24 values (fixed 0.05--0.60 plus
`sigma_ref=0.285397` and `0.25--2x sigma_ref`). Primary inference uses baseline
mutation and zero observation uncertainty; sensitivity uses all seven mutation
scenarios and both observation modes at six beta and four sigma values
(1,344 cells; `B_cal=B_test=2000`, seed 20270104).

## Calibration size, power and original-rule comparison

Independent validation (`B_val=2000`, seed 20270105) across 21 representative
beta×scatter true models gives calibrated rejection rates **0.037--0.066**; all
size rows lie within the frozen tolerance `0.05 +/- 0.02` (pass). The Stage 2
original rule (all five statistics inside central 95% calibration intervals)
rejects **0.096--0.182** on the same matched simulations, confirming that the
previous five-statistic rule was substantially oversized.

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

## Compatibility regions and exact attribution of Stage 2 changes

At fixed `sigma=sigma_ref`, calibrated compatibility is:
- legacy `Nc>=1e9`: 3 betas (`0.025,0.05,0.075`; best beta=0.05, p=0.0585), beta=0 and beta=1 rejected;
- current `Nc>=1e9`: 0 compatible betas (best beta=0.05, p=0.0212);
- legacy `Nc>=1e10`: 8 betas (`-0.1` through `0.15`; best beta=0, p=0.0937), beta=0 compatible, beta=1 rejected;
- current `Nc>=1e10`: 0 compatible betas (best beta=0.10, p=0.0362).
Because current-nested beta=0.1/sigma_ref is borderline, an independent
sensitivity-budget baseline repeat (`B_cal=B_test=2000`, seed 20270104) gives
`p_omni=0.0530` (compatible) versus primary `0.0362` (incompatible); this single
decision flip among 24 baseline repeats is recorded in
`stage3_baseline_repeat.tsv`. Compatibility at this boundary is not firm.

With freely varied scatter, all four mask/threshold groups have nonempty
regions and all include beta=0; beta=1 is incompatible in every group:
- legacy `Nc>=1e9`: 54 pairs, beta 0--0.15, sigma 0.10--0.2854, best beta=0.075/sigma=0.1427 (p=0.723);
- current `Nc>=1e9`: 36 pairs, beta 0--0.10, sigma 0.10--0.225, best beta=0.075/sigma=0.125 (p=0.482);
- legacy `Nc>=1e10`: 125 pairs, beta -0.1--0.20, sigma 0.05--0.3567, best beta=0.05/sigma=0.10 (p=0.992);
- current `Nc>=1e10`: 88 pairs, beta -0.1--0.15, sigma 0.05--0.25, best beta=0.05/sigma=0.0713 (p=0.990).

The four-member dependence-aware rule (both masks × both thresholds, no
p-value multiplication) gives **36 all-four-compatible pairs** spanning beta
`{0,0.01,0.025,0.05,0.075,0.1}` and sigma 0.10--0.225 (only 4 of the 36 are at
beta=0: 4 at beta=0, 4 at 0.01, 6 at 0.025, 7 at 0.05, 8 at 0.075, 7 at 0.1),
**326 all-four-reject** pairs and **94 mixed** pairs. At fixed sigma_ref there
is no all-four-compatible pair: beta -0.1 through 0.15 are mixed, while
beta <=-0.25 and >=0.2 (including beta=1) are all-four-reject.

Exact grid/rule decomposition (`stage3_grid_rule_decomposition.tsv`) shows the
earlier attribution was too broad:
- Stage 2 published 9×14 grid, original rule: 0 compatible full-cohort pairs
  (0 legacy, 0 current) and 6 legacy/4 current nested pairs.
- Same Stage 2 9×14 grid subset evaluated with Stage 3 calibration: original
  rule 0/0 full, 6/5 nested; calibrated rule 3/2 full, 8/6 nested.
- Refined 19×24 Stage 3 grid, original rule: **28 legacy/12 current full pairs**
  and 77/57 nested pairs. Grid refinement therefore accounts for the transition
  from the Stage 2 empty full region to a nonempty original-rule region
  (0->28/12); the calibrated rule further changes counts to 54/36 full and
  125/88 nested, while restricting to fixed sigma_ref leaves 3/0 full and 8/0
  nested calibrated pairs. Stage 2 already varied scatter; fixed-scatter
  restriction is not the explanation for the original empty full region.

## Composite model adequacy (corrected lower tail)

The frozen protocol contained a wrong upper-tail expression for composite
adequacy; amendment 1 corrects it to lower-tail
`p_composite=P(profile_max_sim<=observed_max)` (poor fit is a small maximum).
Parametric-bootstrap composite adequacy (`B_comp=1000`, seed family 20270109/20271109/20272109/20273109 by group) profiles
over the full beta×sigma grid from each group's best observed model. Observed
best models are beta=0.075/sigma=0.1427 (legacy full, p_omni=0.723), beta=0.05/
sigma=0.10 (legacy nested, 0.992), beta=0.075/sigma=0.125 (current full, 0.482),
and beta=0.05/sigma=0.0713 (current nested, 0.990). Corrected composite
p-values are **0.122** legacy full, **0.826** legacy nested, **0.056** current
full, and **0.881** current nested (MCSE 0.007--0.012). None is <=0.05, so the
composite adequacy null is not rejected; however current-full p=0.0559 is
borderline with MCSE 0.0073 and should not be read as strong evidence of
adequate model form. Borderline current-full is noted separately from the
strong beta=1 rejection.

## Faithful Stage 2 cohort-discrepancy simulation and supported-model sensitivity

Amendment 2 restores the Stage 2 original 9×14 grid and calibrates nested
quantiles conditionally on each simulated shared subset's mean Y_adj level
(level-grid interpolation from Stage 2-seeded B=5000 simulations). The
unfaithful Stage 3 calibrated refined-grid discrepancy scan (which reused
observed-level nested calibration) is removed from the reported discrepancy
table; only faithful Stage 2 original-rule scans are reported. On shared
nine-species paired-mask cohorts at beta=0 and half-reference scatter, the
frozen common-model full-empty/nested-nonempty pattern frequencies are
0.034 legacy / 0.030 current / 0.026 both-mask conjunction under conditional
nested calibration, and 0.030/0.026/0.024 under the observed-level nested
audit replay (grid restriction accounts for the rise from 1/500 to 12/500,
conditional level gives 13/500). At beta=0/reference scatter conditional
frequencies are 0.006 legacy/0.008 current/0.004 both; beta=0.10/reference
0.006/0.010/0.002; beta=0.25/reference 0.002/0.004/0; at beta=0/0.75 sigma_ref
0.004/0.002/0. Under conditional nested calibration, mean Stage 2
original-rule compatible pairs are 4.8--9.5 full and 10.3--23.7 nested across
the five frozen models; observed-level variant is 4.8--9.5 full and 5.8--23.1
nested.

Post-audit exploratory sensitivity covers supported models outside the frozen
five-model list, using the same 500 shared draws (seed 20270106) under exact
conditional Stage 2 calibration. Both-mask full-empty/nested-nonempty
frequencies are much higher for these supported common models: 0.164 at
beta=0.075/sigma=0.125 (82/500), 0.296 at beta=0.10/sigma=0.10 (148/500),
0.040 at beta=0.025/sigma=0.1427, 0.108 at beta=0.05/sigma=0.125, 0.104 at
beta=0.075/sigma=0.1427, and 0.182 at beta=0.10/sigma=0.125. The corresponding
observed-level nested-calibration values are 0.160 and 0.292 for the two
highlighted models. Thus the Stage 2 discrepancy pattern is **not** rare
across common models in general; it is rare only for the frozen five
unsupported/high-scatter models and is strongly sensitive to the parameter
region and grid/rule details. It is not robust evidence against the shared
Gaussian model.

## Direct cohort contrast, influence, phylogeny and census uncertainty

The direct cohort contrast `slope(full Nc>=1e9)-slope(nested Nc>=1e10)` is
0.0462 legacy and 0.0594 current; paired shared-cohort null two-sided p is
0.360--0.818 across sigma multipliers 0.5--1.5 (sigma_ref p=0.722/0.647); no
cohort-slope evidence is detected.

Leave-one-high-species-out (`B_loo_cal=B_loo_test=2000`, seed family 20270108–20283108 by deletion) gives
13 compatibility flips out of 56 deletion×candidate cells, all at beta=0:
7/18 legacy full, 1/18 current full, 5/10 current nested, 0/10 legacy nested;
beta=1 never flips. Output now includes per-statistic component p values and
deltas (`p_two_<stat>`, `baseline_p_two_<stat>`, `delta_p_two_<stat>`) for every
deletion. Influential full-cohort deletions under the two fixed tested
candidates include Gymnoscopelus braueri, Hirundo rustica, Passer domesticus,
Protomyctophum bolini, Sardina pilchardus, Scomber japonicus and Sprattus
sprattus. These LOO diagnostics test only beta=0 and beta=1 at sigma_ref and do
not rescan the compatibility region; they therefore do not establish stability
or instability of the empty full region as a whole.

Named-tip phylogenetic independent contrasts (9 taxa, 8 contrasts) give PIC
slopes 0.1876 legacy (SE 0.1150, residual SD 0.9482, R2 0.275) and 0.1490
current (SE 0.0987, residual SD 0.8258, R2 0.246), versus OLS 0.1021/0.1015;
exploratory only.

Census-interval sensitivity now uses the paired interval data
(`stage3_census_sensitivity.tsv`) with calibration noise generated at each
candidate's stated sigma. Only 2/9 high species have archived intervals;
paired census draws use a shared seed and SHA-256 digest (`a908a90f...`)
across masks/thresholds. Endpoint calibration sensitivity is:
- current nested best model (beta=0.05, sigma=0.0713): point p_omni 0.990,
  low 0.995, high 0.976, log-midpoint 0.978; reference beta=0,sigma_ref:
  point 0.054, low 0.039, high 0.0485, log-midpoint 0.043 (point compatible,
  endpoints/midpoint rejected);
- current full best model (beta=0.075, sigma=0.125): point 0.524, low 0.486,
  high 0.483, log-midpoint 0.510; reference beta=0,sigma_ref: point 0.019,
  low 0.0175, high 0.0145, log-midpoint 0.0165 (all rejected);
- legacy nested best model (beta=0.05, sigma=0.10): point 0.988, low 0.984,
  high 0.997, log-midpoint 0.985; reference: point 0.108, low 0.0725, high
  0.105, log-midpoint 0.115 (all compatible);
- legacy full best model (beta=0.075, sigma=0.1427): point 0.733, low 0.724,
  high 0.725, log-midpoint 0.758; reference: point 0.0345 rejected, low 0.052,
  high 0.056, log-midpoint 0.055 compatible.
Using candidate sigma rather than sigma_ref changes current-nested point p from
0.0595 to 0.990 and current-full from 0.0170 to 0.524; seven compatibility
decisions change relative to the erroneous wrong-scatter output. Paired
log-uniform census draws give current-full slope q025--q975 0.0987--0.1042
and legacy-full 0.0993--0.1047; coverage limits generalization.

## Statistic contributions and ties

At reference scatter, beta=0 incompatibility has smallest component p for
`upper_edge_T` in all four groups (p_two 0.0155 legacy full, 0.0490 legacy
nested, 0.0035 current full, 0.0165 current nested). At beta=1, **all five
component p-values tie at the simulation-resolution floor (0.0000; 5 tied
statistics per group)**; rejection is a gross joint mismatch and cannot be
uniquely attributed to `slope_ols` even though the slope mismatch is largest in
magnitude. `stage3_stat_contributions.tsv` records tie counts and tied
statistic names. Sensitivity over seven mutation scenarios and both
observation modes (1,344 cells) gives p_omni range 0.0005--0.8256; compatibility
fractions are 0.259 zero and 0.263 stage1_proxy, beta=1 compatible in 0/224
cells and beta=0 in 100/224.

## What Stage 3 establishes, and what it does not

1. **Evidence against beta=1:** strong across masks/thresholds and sensitivity
   scenarios: beta=1 is never compatible in the free-scatter grid (0/224
   sensitivity cells), power is 1.0 at true beta<=0.1 and high through 0.5, and
   rejection involves all five statistics tied at the simulation floor.
2. **Beta=0 versus small positive growth:** beta=0 compatibility is real only
   with freely varied low scatter (36 four-group pairs at beta 0--0.1, sigma
   0.10--0.225; only 4 at beta=0); fixed-reference compatibility is partial and
   mask-dependent. Power to distinguish beta=0 from true beta<=0.05 is at the
   size level; evidence cannot resolve beta=0 from very small positive growth.
3. **Scatter contraction:** best models (sigma 0.071--0.143) and the
   all-four-compatible region (max sigma 0.225) lie below sigma_ref, and
   current-mask free-scatter regions do not extend past sigma_ref; legacy
   regions reach sigma_ref (full) or 0.3567 (nested), so lower-than-reference
   scatter is strongly favored for current masks and all-four compatibility
   but is not required for every legacy free-scatter pair. Validation power is
   strong at 0.25x, modest at 0.5x and weak at 0.75x. Current-nested
   beta=0.1/sigma_ref p_omni=0.0362 primary vs 0.0530 independent baseline
   repeat makes that boundary non-firm.
4. **Shared Gaussian model adequacy:** corrected lower-tail composite p-values
   do not reject the composite model overall, but current-full p=0.0559 is
   borderline. The original full-empty/nested-nonempty pattern is rare for the
   frozen five common models but common for exploratory supported models
   (0.164 and 0.296 both-mask frequencies at beta=0.075/sigma=0.125 and
   beta=0.1/sigma=0.1) and strongly grid/rule-dependent (0->28/12 full pairs
   from grid refinement alone). The Stage 2 discrepancy is therefore not
   robust evidence of model inadequacy.

All conclusions are model-relative and exploratory: no causal mechanism, no
universal molecular ceiling, and no asymptotic claim is identified. Missing
species-specific recombination maps, historical demography/Ne trajectories
and sparse census intervals remain explicit scenario assumptions. Outputs are
under `analysis/plateau_joint_calibration_stage3/`; checks independently replay
the primary grid, validation, lower-tail composite adequacy, both faithful
Stage 2 discrepancy rules (frozen and exploratory supported-model rows),
paired census endpoints/digest, sensitivity grid, contrasts with corrected
MCSE, LOO component deltas and R/ape phylogeny contrasts.
