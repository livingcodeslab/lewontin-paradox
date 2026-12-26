# Stage 1 (revision 3) — Sampling observability, effective genomic replication and empirical compression

New dialectic run `d-20261226T173537-aa575a53`, stage 1, on the research branch
following approved Stage 3/4 (49d44ac / a19a318). This is a corrected
descriptive baseline and frozen sampling design; it does not favor a biological
mechanism. `manuscript-content.typ`, `supplement-content.typ`, release tags and
public deposits remain unchanged.

## 1. Seed critique and scope

The operator critique is that high-census compression cannot be dismissed as a
null result because few species occupy the high-census regime. Few species can
dominate enormous biomass, but one sampled diploid individual samples two
haplotypes at every locus across a recombined genome and thus a very large
number of local genealogical trajectories. Its within-species heterozygosity
precision can be very high while species-level replication is necessarily
small. The sharp fall in among-species variance at high census is therefore a
strong empirical signal that must be measured and explained.

Stage 1 reconstructs the concentration with an explicit genomic sampling model
targeting the exact Stage 3 primary estimator, estimates genomic spatial
covariance and effective replication, separates genomic measurement variance
from between-species dispersion, adds empirical growth-trend, clade and
covariate sensitivities, and distinguishes the empirical phenomenon from prior
model/cap/correction and audit rejections. Mechanisms and an independently
constrained neutral-growth null are not yet identified here; Stage 2 is required.

The frozen protocol is `analysis/plateau_effective_sampling/stage1_design.json`
(revision 3; revisions 1 and 2 are retained as superseded design files).
Revision 1 used a single-direction all-window precision estimator and a block
B_eff without spatial covariance; revision 2 began correcting these but included
non-estimable zero-core directions and an over-strict all-ten-lag support rule.
Revision 3 fixes core-direction reconstruction, defines spatial support with
empirical lag covariance, and reports full versus partial spatial support.

## 2. Primary estimator and genomic precision

The primary response is the Stage 3 audited `pi_total`, which for each species
is the mean over alignment directions of the per-direction **core-masked**
`pi_core` (from the exact two-compartment rule: `d0=median(mm/aligned)` over
aligned>10,000 windows; core is `density<=2 d0`). For every primary species we
reconstructed every mapped direction, excluded directions with no estimable
core windows, and verified `|mean_d(pi_core_d) - tabulated pi_total| <=
4.95e-12` across all 511 mask-species rows. This targets the same estimator as
the response, removing the single-direction/all-window mismatch of v1 (for
example current-PAF Passer domesticus has core-direction values `0.006687` and
`0.006832`, mean `0.006760`; legacy Scomber japonicus has `0.008659` and
`0.014719`, mean `0.011689`, matching the table).

Within each direction, core-window heterozygosities `h_i=mm_i/aligned_i` are
combined with `w_i=aligned_i/sum(aligned_i)` and `p=sum(w_i h_i)`. Spatial
covariance is estimated explicitly on the core-window 1 Mb grid: for lags
`l=1..10` Mb within the same sequence, `cov_l=mean((h_i-p)(h_j-p))` over all
window pairs at that lag. A lag is supported if it has at least 20 pairs; a
direction has `spatial_status=ok` if at least three lags are supported and
lag-1 pair count/n_core_windows is at least 0.10. For supported lag
autocorrelations `rho_l=clip(cov_l/var_w,-0.99,0.99)` (unsupported lags
contribute zero), the weighted correlation form gives

`wRw = sum(w_i^2) + 2 sum_l rho_l sum_{pairs at lag l} w_i w_j`,
`DEFF = wRw/sum(w_i^2)`, `B_eff = min(n_core, 1/wRw)`,
`SE_dir = sqrt(var_w * wRw)`.

Directions failing spatial support are explicitly flagged; fragmented
assemblies are never assigned high effective counts from block weights alone.
For species with all estimable directions spatially supported,
`precision_status=ok` and `se_total` combines `sum_d(SE_d^2)/D^2` with the
direction discrepancy `var_d(pi_d)/D`. For species with at least one supported
and one unsupported direction, `precision_status=partial_spatial_support` uses
a lower-bound `se_total` from supported directions plus the direction
discrepancy and is never treated as fully verified. Species with no supported
direction would be `insufficient_spatial_support`.

## 3. Concentration, null calibration and covariates

Concentration summaries cover both masks and frozen nonoverlapping bins and
cumulative thresholds from 1e4 to 1e10. The **log-scale contraction is strong**:
legacy `log10(pi_total)` SD by bins is `0.446`, `0.350`, `0.442`, `0.384`,
`0.130`, `0.099`; current-PAF is `0.400`, `0.345`, `0.572`, `0.316`, `0.120`,
`0.080`. For the cumulative nine-species `Nc>=1e9` group SD is `0.1329` legacy
/ `0.1252` current-PAF; the five-species `Nc>=1e10` group SD is `0.0988` /
`0.0804`. These are the correct nine- and five-species values; the earlier
discovery note/table confusion with the four-species bin (`0.1304` legacy /
`0.1203` current) is corrected here.

**Absolute-scale interpretation:** the absolute `pi_total` SD does not drop
dramatically. Legacy absolute SD is `0.00270`, `0.00258`, `0.00294`, `0.00321`,
`0.00259`, `0.00259` across the six bins, and `0.002943` for `Nc>=1e9`; current
is `0.00292`, `0.00264`, `0.00301`, `0.00327`, `0.00252`, `0.00217`, and
`0.002842` for `Nc>=1e9`. What contracts sharply is **relative dispersion**:
the coefficient of variation falls from `1.056` (`[1e4,1e6)` legacy) to `0.302`
(`Nc>=1e9`) and `0.233` (`Nc>=1e10`); current falls from `1.000` to `0.278` and
`0.184`. The ceiling is therefore a compression of log/relative dispersion and
an upper-edge cluster, not a collapse of absolute SD. The sample maximum is
descriptive only and is not used as a tautological test of an upper edge.

Because an independently constrained mutation/life-history neutral-growth null
is not available in Stage 1, we report an **empirical lower-census linear-growth
trend calibration**: fit `log10(pi) ~ log10(Nc)` on `[1e7,1e9)` (n=100),
residualize the high groups, and compare residual SD. Legacy `Nc>=1e9` has low
residual SD `0.4233`, high residual SD `0.1488`, lower-tail `p=0.00168`,
required sigma at 0.05 `0.2546`; legacy `Nc>=1e10` gives `p=0.00910`,
required sigma `0.2669`. Current-PAF gives `p=0.000691`, required sigma
`0.2694` (`Nc>=1e9`) and `p=0.00631`, required sigma `0.2900` (`Nc>=1e10`).
The raw and residual variance-ratio bootstrap intervals exclude one:
raw ratios `0.0965` `[0.0288,0.210]` legacy and `0.0602` `[0.0159,0.185]`
current (`Nc>=1e9`), `0.0533` `[0.0063,0.117]` and `0.0248` `[0.0030,0.0756]`
(`Nc>=1e10`); residual ratios `0.1236` `[0.0280,0.290]` and `0.0969`
`[0.0250,0.318]`, `0.0707` `[0.0011,0.179]` and `0.0584` `[0.0039,0.203]`.
The Gaussian sigma grid (0.15/0.25/0.40) is retained only as a sensitivity
diagnostic; it is **not** an independently constrained neutral-growth null, and
all p-values are model-relative and exploratory. The lower-census trend is a
calibration, not an independent mutation/demography model.

Covariate sensitivity is deliberately exploratory. Adding `log10(mass_g)` and
clade to the lower-census model (`n=99` with mass available) raises high-group
residual SD to `0.365` legacy / `0.391` current-PAF (low `0.391`/`0.475`), with
`p=0.461`/`0.288`. Thus this mass/clade proxy model does **not** retain the
compression signal; mass is not an independent mutation-rate or life-history
measurement, one species lacks mass, and high-census clade imbalance makes the
proxy adjustment unstable. Formal demography, mutation and phylogenetic models
are Stage 2 requirements, not established here.

Clade sensitivity: high-census groups are dominated by fish (7 fish, 2 birds).
Legacy within-Fish log10 SD is `0.1338` (n=7), within-Birds `0.0303` (n=2),
leave-one-taxon-out range `0.1150–0.1421`; current within-Fish `0.1148`,
within-Birds `0.0468`, range `0.1138–0.1338`. Compression is present within
the Fish subset, but the fish dominance and lack of a formal phylogenetic
covariance model remain limitations.

## 4. Genomic precision results and measurement variance

All 511 mask-species rows map and have estimable core directions; every species
has at least one spatially supported direction: 372 species have full
`precision_status=ok` and 139 have `partial_spatial_support`; no species has
`insufficient_spatial_support`. Of 1,056 direction rows, 907 are spatially
supported. Core-sum consistency error is at most `1.73e-18`; the two independent
block-jackknife algebra paths agree to `1.06e-21`; reconstructed primary
`pi_total` matches tabulated values to `4.95e-12` (v1's large reconstruction
errors from non-estimable directions are fixed). For high-census rows, 8/18
(mask-species rows; four species per mask: Hirundo, Passer, Scomber japonicus,
Sardina) are fully supported and 10/18 are partial; no high-census row fails
all spatial support. High-census `DEFF_min` is `1.195–9.80` (median `5.00`),
`B_eff_min` median `167` (not thousands of unverified blocks); relative total
SE ranges `0.013–0.260`, median `0.038` legacy / `0.034` current, with the
large upper values reflecting direction discrepancy in Scomber japonicus and
Sardina, not hidden within-direction noise. The four fully supported
high-census species per mask have log10 SD `0.1146` legacy / `0.1247` current,
similar to the full nine-species values.

Measurement variance uses the **same core direction-averaged estimator** and
reports both full-support and partial-support sensitivities
(`stage1_measurement_variance.tsv`; all 20 bins including `[1e10,inf)`
included). Full-support coverage in high-census groups is only `0.44`
(`Nc>=1e9`) and `0.20` (`Nc>=1e10`), below the 0.70 reporting threshold, so
`latent_between_species_sd_full` is deliberately `NaN` for those groups.
Partial-support sensitivity (all high-census species have at least one
supported direction; partial values are lower-bound measurement variances) gives
legacy `Nc>=1e9` observed log variance `0.01767`, mean partial measurement
variance `0.00236`, latent SD `0.1237`; current `0.01568`, `0.00169`, `0.1183`;
legacy `Nc>=1e10` `0.009759`, `0.00161`, `0.0903`; current `0.006458`,
`0.000656`, `0.0762`. For all lower/mid groups full-support latent SDs are
reported where coverage≥0.70. Thus approximate genomic/direction measurement
variance is small relative to high-census between-species variance, but the
full-spatial-support coverage limitation is explicit: 10/18 high-census
mask-species rows rely on the partial lower-bound sensitivity because one
direction is fragmented.

## 5. What the prior rejection did and did not establish

`stage1_rejection_scope.tsv` records six claims:

* empirical high-census concentration/common upper edge — descriptively
  supported, not falsified by prior model rejections;
* Stage 3 fitted cap/cap-fraction predictive requirement — weakly identified
  (`k=0` within 1% near-optimal in 30/30 fits; full-grid bootstrap k=0
  near-optimal `0.925`/`0.975`);
* Stage 4 restricted conditional logit-p share-slope correction — rejected as
  a predictive correction (`overall=negative`, `strict_overall=negative`);
* universal asymptotic ceiling/exact functional form — not identified;
* biological/causal mechanism — not identified (model-relative diagnostics
  and Stage 1 proxies only);
* audit rejections during prior stages — procedural/reproducibility gates, not
  biological falsification.

The prior rejection therefore does not answer the operator's scientific
question; it constrains particular model parameterizations and leaves the
within-species-observability critique open.

## 6. Validation, limitations and recommendation

`analysis/plateau_effective_sampling_checks.py` passes: every concentration
summary is recomputed from the audited primary rows; all 511 species map and
reconstruct within `4.95e-12`; direction core sums and the independent
raw-window spatial recomputation agree; high-census DEFF/B_eff bounds pass;
the measurement table contains all 20 groups including the open-ended bin and
nonnegative latent SDs; null probabilities and bootstrap intervals are valid;
clade and covariate tables are complete; and the rejection-scope classifications
are populated.

Key limitations are stated rather than hidden: (i) high-census groups have
n=9 and n=5, are phylogenetically concentrated, and 10/18 high-census
mask-species rows have only partial spatial support; (ii) no independent
mutation, historical-demography or phylogenetic covariance model is fitted in
Stage 1; (iii) the lower-census linear trend and Gaussian grid are exploratory
model-relative calibrations, not an independently constrained neutral-growth
null; (iv) adding mass and clade to the proxy regression removes the residual
compression signal, so the anomaly's robustness to life-history/demographic
covariates is unresolved; (v) the identifiable signal is relative/log-scale
compression and CV contraction, not a large absolute-SD collapse, and the
sample maximum is not evidence of a ceiling; (vi) formal treatment of
fragmented assemblies and genealogical covariance is deferred to Stage 2.

Recommendation for Stage 1 reporting: treat the high-census log-scale/relative
compression and CV contraction as a real, high-within-species-precision
empirical anomaly that prior cap/correction rejections did not test away; do
not claim a universal asymptotic ceiling, causal mechanism, or fully verified
precision for fragmented-direction species. Stage 2 should fit a hierarchical
phylogenetic/demographic/mutation model with explicit genomic sampling variance,
including partial-support sensitivity and an independently constrained
neutral-growth null.

## 7. Reproducibility and claim boundaries

Run `python3 analysis/plateau_effective_sampling.py` followed by
`python3 analysis/plateau_effective_sampling_checks.py`. Frozen protocol:
`analysis/plateau_effective_sampling/stage1_design.json` (revision 3). Outputs
and README are under `analysis/plateau_effective_sampling/`; discovery note is
`.pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-1.md`.
`analysis/plateau_effective_sampling_checks.py` passes. No manuscript,
supplement, release tag or public deposit was modified.
