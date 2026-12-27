# Stage 2: level-matched generative analysis of high-census heterozygosity

Base: audited Stage 1 at `45a7049`; frozen Stage 2 protocol committed before new
fitting at `f46af5e` (`analysis/plateau_level_matched_stage2/stage2_design.json`).
Masks: `legacy_primary` and `current_paf_matched`. High-census subsets
`Nc>=1e9` (9 taxa per mask: 2 birds, 7 fish) and nested `Nc>=1e10` (5 fish) are
**exploratory previously inspected subsets**, not newly independent
confirmation. Lower-census reference: 63 paired Birds/Fish species with
`1e7<=Nc<1e9`, used only to estimate residual scatter, never high-census
scatter. `X0=10.470522` (median log10 Nc of high-primary species).

## Model and frozen statistics

Transform: `H=pi_total`, `theta=H/(1-4H/3)`, `Y=log10(theta/4)`,
`X=log10(Nc)`, `Y_adj=Y-log10(mu_clade)` using the Stage 1 bird/fish geometric
mean mutation calibration. Model:
`Y_adj = a + beta*(X-X0) + epsilon`, with shared location
`a_beta = mean_high(Y_adj - beta*(X-X0))` and no species-specific fitted Ne.
Primary beta grid: `[-0.5, 0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2]`; beta=1 is
proportional effective size, beta=0 complete compensation. Primary lower-census
scatter reference: pooled paired-mask OLS residual SD of lower Birds/Fish
`sigma_ref=0.285397` (`0.290107` legacy / `0.283708` current), pooled slope
0.189512; paired-mask lower-reference residual correlation
`rho_mask=0.983785`. Sigma grid: fixed `{0.10,0.15,0.20,0.25,0.30,0.35,0.40,0.50}`
plus `sigma_ref` and `{0.5,0.75,1.25,1.5,2}x sigma_ref` (14 unique values).
Simulation: `B=5000` (seed 20261227), paired-mask Gaussian innovations with
correlation `rho_mask`, observation-uncertainty mode `zero` or `stage1_proxy`
(Stage 1 per-species `log10_var_total` as scenario proxy), mutation scenarios
(baseline plus differential bird/fish SE and 1-SD shifts), seven mutation
scenarios, all beta/sigma combinations. The nested five-species (`Nc>=1e10`)
simulation is derived from the same nine-species paired draws (same seed and
species columns), not regenerated independently. Independent validation
`B=2000` (seed 20261228) evaluates residual dispersion at the tested candidate
beta; at true beta=0.5, reject-beta1 residual rejection is 0.686--0.713 for
`Nc>=1e10` and 1.000 for `Nc>=1e9`, rather than the erroneous ~4.7% from
evaluating residual dispersion at the generating beta. Quantile-endpoint MCSEs
are reported for every simulated core statistic (`q025_mcse`, `q975_mcse`) and
two-sided MCSE uses the delta-method formula on `2*min(tail)` capped at one;
maximum validation MCSE is 0.01118.

## Observed statistics

For `Nc>=1e9`:

| mask | OLS slope (SE) | residual SD beta=1 | residual SD beta=0 | log10 H SD | absolute H SD | T_edge | range ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| legacy | 0.102116 (0.036589) | 1.377882 | 0.214685 | 0.132917 | 0.002943 | 0.032041 | 0.843928 |
| current | 0.101517 (0.037075) | 1.379002 | 0.215382 | 0.125218 | 0.002842 | 0.128812 | 0.688838 |

For nested `Nc>=1e10`:

| mask | OLS slope (SE) | residual SD beta=1 | residual SD beta=0 | log10 H SD | absolute H SD | T_edge | range ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| legacy | 0.055962 (0.049654) | 0.926703 | 0.100308 | 0.098789 | 0.002592 | 0.163697 | 0.598528 |
| current | 0.042152 (0.041618) | 0.939029 | 0.081632 | 0.080359 | 0.002167 | 0.231713 | 0.448961 |

The high-census slope is near 0.10 for `Nc>=1e9` and near 0.04--0.06 for
`Nc>=1e10`, far below proportional beta=1; beta=1 residual scatter is
order-of-magnitude larger than beta=0 residual scatter.

## Joint compatibility, supported region and compensation

Across all 7,056 mask/threshold/beta/sigma/mutation/observation-uncertainty
scenarios, **no beta=1 scenario is jointly compatible** with the five core
statistics (`slope_ols`, `residual_sd_beta`, `log10_H_sd`, `absolute_H_sd`,
`upper_edge_T`, all inside 95% simulation intervals). All 155 jointly
compatible pairs across all scenarios have **beta=0**.

Under baseline mutation calibration:
- `Nc>=1e9`: **zero** jointly compatible beta/sigma pairs in either mask or
  observation mode; supported beta and scatter regions are undefined (NaN).
- `Nc>=1e10`: only beta=0 is jointly compatible at low scatter values (fixed
  sigma 0.10--0.25 and low sigma_ref multipliers); 6 pairs legacy zero and 6
  legacy proxy; 4 current zero and 4 current proxy. Highest supported beta = 0 in
  both masks. Minimum compensation relative to beta=1 is therefore
  fraction 1.0, log10 Ne contraction 2.475 across the high X span
  (`Nc>=1e10` span log10 2.475), multiplicative contraction factor 298.84.
- For `Nc>=1e9`, no baseline compensation factor is estimable because no
  baseline scenario is jointly compatible; mutation sensitivity scenarios
  produce only isolated beta=0 pairs (not beta=1) in some bird/fish shift
  scenarios.

Thus the level-matched simulation does **not** support proportional Ne
(beta=1) in any scenario, does not support a positive-growth beta region for
the full `Nc>=1e9` cohort under baseline scatter, and supports only complete
compensation (beta=0) in the nested `Nc>=1e10` cohort at low scatter. The
joint grid is non-identifiable for a unique beta or scatter; beta=1 rejection
is much stronger than discrimination among low-beta values.

## Sensitivity analyses

**Mutation calibration.** All high-census values use bird/fish clade calibration
only (no mammal/reptile rates). Across the seven mutation scenarios, beta=1
OLS slope ranges 0.0733--0.1309 (legacy `Nc>=1e9`) and 0.0727--0.1303 (current
`Nc>=1e9`); beta=1 residual SD ranges 1.3411--1.4185 legacy and 1.3429--1.4185
current. The all-fish `Nc>=1e10` subset is unchanged by common fish/bird shifts
(common shifts absorbed by the shared location); beta=1 residual remains
0.926703 legacy / 0.939029 current. No mutation scenario makes beta=1 jointly
compatible.

**Observed transformed levels and reference ratios.** The observed table reports mean/median Y_adj, mean log10 H, mean/min/max X and residual/log-spread/absolute-spread-to-sigma_ref ratios alongside slope and scatter diagnostics. **Observation uncertainty.** Mean Stage 1 `log10_var_total` proxy is 0.002533
legacy / 0.001825 current (`Nc>=1e9`) and 0.001719/0.000752 (`Nc>=1e10`).
Subtracting mean observation variance changes beta=0 residual SD from 0.214685
to 0.208702 legacy and 0.215382 to 0.211103 current (`Nc>=1e9`); beta=1 changes
from 1.377882 to 1.376962 legacy and 1.379002 to 1.378340 current. This proxy is
a scenario assumption, not an established measurement-variance bound.

**Census intervals.** Only 2 of 9 high species have archived intervals; paired masks share the same log-uniform census draws (same seed, interval-species order and SHA-256 draw digest).
Endpoint substitution changes `Nc>=1e9` OLS slope from 0.102116 to 0.105637
(low endpoint) / 0.098491 (high endpoint) legacy and from 0.101517 to 0.105131
/ 0.097800 current; beta=1 residual changes 1.377882 to 1.336268 / 1.423142
legacy and 1.379002 to 1.337214 / 1.424443 current. Log-uniform interval draws
give slope q025--q975 0.0993--0.1049 legacy / 0.0986--0.1042 current for
`Nc>=1e9`; coverage is insufficient to extrapolate to all high taxa.

**Phylogeny.** Named-tip phylogenetic independent contrasts on the minimum
subtree (9 taxa, 8 contrasts) give PIC slope 0.187605 (SE 0.115041, residual
SD 0.948241, R2 0.275318) legacy and 0.148984 (SE 0.098673, residual SD
0.825776, R2 0.245666) current, versus OLS slopes 0.102116/0.101517. These are
exploratory sensitivity results; phylogenetic covariance is not used to define
primary compatibility.

**Technical/mask sensitivity.** Output includes leave-one-out and mask differences for OLS slope, residual scatter, transformed-level log spread, absolute spread, edge statistic and range ratio. Mask differences in OLS slope are -0.0006
(`Nc>=1e9`) and -0.0138 (`Nc>=1e10`); residual SD differences are +0.0007/
+0.0011 and -0.0187/+0.0123 at beta=0/1. Leave-one-high-species-out slope
ranges are 0.0832--0.1272 legacy and 0.0796--0.1254 current (`Nc>=1e9`), and
0.0048--0.1247 legacy / 0.0077--0.0995 current (`Nc>=1e10`), showing
substantial small-sample sensitivity in the nested subset. `rho_mask=0.983785`.

## Upper-edge statistic and simulation calibration

Observed `T_edge` is supported under the frozen rule (`p_upper_tail<=0.05` and
`range_ratio<=0.95`) in all baseline primary scenarios across beta values and
both observation modes: for example at sigma_ref/beta=0, legacy `Nc>=1e9`
T=0.032041 with p_upper_tail=0.0078 and current T=0.128812 with p=0.0022;
`Nc>=1e10` legacy T=0.163697 p=0.0234 and current T=0.231713 p=0.0088. These
are model-relative upper-edge results against the level-matched simulation
reference; they do not establish an asymptotic universal ceiling independent of
the chosen lower reference and scatter assumptions.

Independent validation at true beta=1 shows marginal per-statistic false
rejection near nominal 5% (4.05--5.75% across stats/masks/thresholds/obs modes),
while the five-statistic joint rejection rate is 13.95--17.45% (expected to be
bounded by the five-statistic multiplicity). Power to reject beta=1 is
1.000 at true beta=0, 0.999--1.000 at true beta=0.25, 0.9455--1.000 at
true beta=0.5 and 0.504--0.9785 at true beta=0.75 depending on mask/threshold/observation
mode (joint rule); residual-dispersion rejection alone at true beta=0.5 is
0.686--0.713 for `Nc>=1e10` and 1.000 for `Nc>=1e9`. Monte Carlo
tail-probability and quantile-endpoint uncertainty is recorded per cell
(`mcse_*`, `q025_mcse`, `q975_mcse`); maximum validation MCSE is 0.01118.
Checks independently replay all 7,056 primary simulation cells (`B=5000`) and
all 56 validation cells (`B=2000`) from source inputs and compare stored
quantiles, tail probabilities, joint compatibility and validation rejection
rates; no `.pi` discovery-note dependency is required on a clean checkout.

## Interpretation and claim boundaries

The level-matched analysis separates three questions:
1. **Diversity level:** Stage 1 already rejects the census-proxy published-rate
   equilibrium model by orders of magnitude; this is not re-tested here.
2. **Census growth:** Within the specified shared-location model, beta=1
   (proportional Ne) is unsupported in every scenario; high-census diversity
   requires effective-size compensation or a different model. Only beta=0
   (complete compensation) is jointly compatible in the nested `Nc>=1e10`
   cohort at low scatter; full `Nc>=1e9` baseline scenarios have no jointly
   compatible beta/sigma pair.
3. **Residual concentration:** Residual dispersion is **not** unusually tight
   at beta=0 under the reference scatter for `Nc>=1e9`: observed residual SD
   lower-tail probabilities are 0.2008/0.2030 (two-sided 0.4015/0.4059), while
   log10 H SD lower-tail p is 0.0092/0.0060, absolute H SD p is 0.0106/0.0050
   and upper-edge upper-tail p is 0.0078/0.0022. Joint incompatibility at
   beta=0 is therefore driven mainly by absolute/log diversity spread and the
   edge statistic, not by residual dispersion alone. For nested `Nc>=1e10`,
   residual lower-tail p is 0.0288/0.0138 (two-sided 0.0576/0.0276), with the
   same caveat about small n. This is model-relative evidence for finite-range
   compression, not proof of a universal asymptotic ceiling.

Constraints are on `Ne*mu` scaling and residual dispersion, not causal
mechanism identification. Missing species-specific recombination maps,
historical demography/Ne trajectories, and census intervals for 7/9 high
species remain explicit scenario assumptions. The analysis does not establish
linked selection, mutation-rate feedback, reproductive skew or gBGC as the
cause. All outputs are under `analysis/plateau_level_matched_stage2/`; the
independent checks script recomputes cohorts, transform, reference scatter,
observed statistics, compatibility summaries, sensitivity tables and
validation arithmetic from source inputs, and has no `.pi` dependency on a
fresh checkout.

## Reproducibility and model-assignment evidence

`analysis/plateau_level_matched_stage2/clean_checkout_evidence.json` records a
clean Git-archive test of the tested commit recorded in that file: `run.py` and `checks.py` both
exited 0 in an archive containing only tracked files, with no untracked `.pi`
directory, and all 17 regenerated `stage2_*` files matched the repository
SHA-256 hashes (zero mismatches). `model_routing_evidence.json` records the
requested model assignments: dialectician/auditor
`openai-codex/gpt-6.3-astra:xhigh`, executor/analysis
`lunaroute/deepseek-4.1-flash:max`, and writing fallback
`lunaroute/glm-5.3` (`zai/glm-5.4` not configured in this environment), with
the active session metadata. `checks.py` validates these evidence records when
present and remains runnable from a clean checkout without `.pi` or untracked
files. Protected manuscript, supplement, release and deposit files are
unchanged.
