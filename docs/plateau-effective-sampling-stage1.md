# Stage 1 (revision 4) — Sampling observability, effective genomic replication and empirical compression

New dialectic run `d-20261226T173537-aa575a53`, stage 1, on the research branch
following approved Stage 3/4 (49d44ac / a19a318). This is a descriptive baseline
and frozen sampling design; no biological mechanism is favored. The manuscript,
supplement, release tags and public deposits are unchanged.

## 1. Seed critique and scope

The operator critique is that high-census compression cannot be dismissed as a
null result because few species occupy the high-census regime. Globally few
species can dominate enormous biomass, but one sampled diploid individual
samples two haplotypes at every locus across a recombined genome and therefore a
very large number of local genealogical trajectories. Within-species
heterozygosity precision can be very high while species-level replication is
necessarily small. The sharp fall in among-species variance at high census is a
strong empirical signal that must be measured and explained, not dismissed by a
species-count argument.

Stage 1 reconstructs the empirical concentration with an explicit genomic
sampling model targeting the exact Stage 3 primary estimator, estimates
within-chromosome spatial covariance and effective replication, reports
measurement variance with full and partial support separated, adds empirical
growth-trend, clade, covariate and precision-scaling sensitivities, and
separates the empirical phenomenon from prior model/cap/correction and audit
rejections. Revision 4 is the final frozen protocol
(`analysis/plateau_effective_sampling/stage1_design.json`; v1–v3 are retained
as superseded design files). Earlier revisions had a single-direction/all-window
estimator mismatch, non-estimable direction inclusion, and a lenient partial
support rule; revision 4 corrects these and does not use partial support to
claim demonstrated small measurement error.

## 2. Primary estimator, core masks and reciprocal directions

The primary response is the Stage 3 audited `pi_total`: per species, the
arithmetic mean over alignment directions of the per-direction **core-masked**
`pi_core` from the exact two-compartment rule (`d0=median(mm/aligned)` for
aligned>10,000; core is `density<=2*d0`). All mapped directions were
reconstructed; ten directions with zero estimable core windows were excluded
from direction means (the earlier note's count of seven was incorrect). The
maximum absolute difference between reconstructed direction means and
tabulated `pi_total` is `4.95e-12` across all 511 mask-species rows. For example
current-PAF Passer domesticus core directions are `0.006687` and `0.006832`
(mean `0.006760`); legacy Scomber japonicus is `0.008659` and `0.014719`
(mean `0.011689`), matching the primary table exactly within floating error.

For a direction, core-window heterozygosities `h_i=mm_i/aligned_i` use weights
`w_i=aligned_i/sum(aligned_i)` and `p=sum(w_i h_i)`. Reciprocal directions are
**technical measurements of the same two haplotypes/genome**, not independent
genomic replicates. Therefore species-level genomic variance is
`max_{supported directions}(SE_dir^2)` (no `D^-2` halving), and the direction
choice/discrepancy component is `((max p_dir - min p_dir)/2)^2` (zero when
identical); `SE_total=sqrt(genomic_var+direction_var)`. This removes the
pseudoreplication of identical reciprocal alignments.

## 3. Spatial covariance, effective replication and support

Within each direction, core-window pairs on the same sequence at physical lags
`1..10 Mb` give `cov_l=mean((h_i-p)(h_j-p))` and
`rho_l=clip(cov_l/var_w,-0.99,0.99)`. A lag is supported with at least 20
same-sequence pairs. A direction is spatially supported only if at least **five**
lags are supported and lag-1 pair count/n_core_windows is at least **0.20**;
otherwise it is `insufficient_spatial_support` and receives no effective-count
estimate. For supported lags,
`wRw=sum(w_i^2)+2 sum_l rho_l sum_{pairs at lag l} w_i w_j`,
`DEFF=wRw/sum(w_i^2)`, `B_eff=min(n_core,1/wRw)`,
`SE_dir=sqrt(var_w*wRw)`. This explicitly estimates lag covariance rather than
using block weights, and fragmented assemblies are never assigned large
effective counts on an independence assumption.

Of 1,056 direction rows, 852 are spatially supported, 194 are insufficient and
10 have no core windows. All 511 mask-species rows have at least one supported
direction: 318 have `precision_status=ok` (all estimable directions supported)
and 193 have `partial_spatial_support`; no species lacks all support. At high
census (`Nc>=1e9`), 4 of 18 mask-species rows are fully supported and 14 are
partial; no high-census row has no supported direction. High-census
`DEFF_min` is `1.512–9.804` (median `5.890`), `B_eff_min` median `167.1`; the
combined relative total SE is median `0.0519` (range `0.0246–0.2634`; legacy
median `0.0563`, current-PAF `0.0476`). The large upper values include
direction discrepancy for Scomber japonicus/Sardina. The fully supported
high-census subset is only two species per mask (Passer + Scomber japonicus
legacy; Passer + Sardina current), with log10 SD `0.1642`/`0.1690`; because
`n=2`, this is not a precise group SD.

## 4. Concentration, absolute versus log dispersion, and calibration

Log10 `pi_total` SD by bin is legacy `0.446`, `0.350`, `0.442`, `0.384`,
`0.130`, `0.099`, and current-PAF `0.400`, `0.345`, `0.572`, `0.316`, `0.120`,
`0.080`; cumulative `Nc>=1e9` (n=9) is `0.1329`/`0.1252` and `Nc>=1e10` (n=5)
is `0.0988`/`0.0804` (legacy/current). Absolute `pi_total` SD is nearly flat:
legacy bins `0.00270, 0.00258, 0.00294, 0.00321, 0.00259, 0.00259`
(`Nc>=1e9` `0.002943`); current `0.00292, 0.00264, 0.00301, 0.00327, 0.00252,
0.00217` (`Nc>=1e9` `0.002842`). Relative dispersion contracts sharply: CV
falls from `1.056` to `0.302`/`0.233` legacy and `1.000` to `0.278`/`0.184`
current. The empirical anomaly is therefore **relative/log compression and CV
contraction**, not an absolute-SD collapse. The sample maximum is descriptive
only and is not used as a tautological upper-edge test.

An independent mutation/life-history neutral-growth null is not available in
Stage 1. As an exploratory calibration, `log10(pi)` was regressed on `log10(Nc)`
in `[1e7,1e9)` (n=100); high-group residual SDs are much lower than the lower
residual SD (`0.423` legacy/`0.506` current): legacy `Nc>=1e9` high residual SD
`0.1488`, `p=0.00168`, required sigma `0.2546`; `Nc>=1e10` `p=0.00910`,
required sigma `0.2669`; current-PAF `p=0.000691`, required sigma `0.2694` and
`p=0.00631`, required sigma `0.2900`. Raw and residual variance-ratio
bootstrap intervals (2,000 replicates, seed 20261233) exclude one. The Gaussian
sigma grid (0.15/0.25/0.40) is retained only as a sensitivity diagnostic, not an
independently constrained neutral null; all probabilities are model-relative
and exploratory. The lower trend is a calibration, not independent demography
or mutation evidence.

The covariate proxy fit (n=99 with mass and clade) raises high-census residual
SD to `0.365` legacy/`0.391` current (low `0.391`/`0.475`; `p=0.461`/`0.288`):
adding mass and clade removes the compression signal. Mass is not an
independent mutation-rate or life-history measurement and one species lacks
mass. Clade sensitivity: high-census is dominated by fish (7 fish, 2 birds);
legacy within-Fish SD `0.1338` (n=7), within-Birds `0.0303` (n=2),
leave-one-taxon-out range `0.1150-0.1421`; current within-Fish `0.1148`,
within-Birds `0.0468`, range `0.1138-0.1338`. The precision-scaling OLS models
(`stage1_precision_scaling.tsv`, full-support species only: n=158 legacy/160
current for census; n=154/156 with covariates) show weak census-only
association (`R^2<0.01`) and stronger genome-length/clade associations for
`B_eff` (`R^2~0.53-0.59`); no recombination maps or independent historical
demography are available for the primary panel, so dependence on recombination
and demography remains unexamined. These are calibration diagnostics, not
causal models.

## 5. Measurement variance: what is and is not established

Measurement precision targets the same core direction-averaged estimator and
includes reciprocal-direction covariance. The full-support and partial-support
tables are kept distinct (`stage1_measurement_variance.tsv`, all 20 census
groups including `[1e10,inf)`). Full-support coverage in high-census groups is
only `0.22` (`Nc>=1e9`) and `0.0`/`0.20` (`Nc>=1e10`); therefore
`latent_between_species_sd_full` is deliberately `NaN` for those groups and
partial support is **not** used as proof of small measurement error. As a
lower-bound sensitivity only, partial-support high-census values are: legacy
`Nc>=1e9` observed log variance `0.01767`, mean partial measurement variance
`0.00261`, latent SD `0.1227`; legacy `Nc>=1e10` `0.009759`, `0.00182`,
`0.0891`; current `Nc>=1e9` `0.01568`, `0.00187`, `0.1175`; current
`Nc>=1e10` `0.006458`, `0.000832`, `0.0750`. Because actual measurement
variance could be larger in unsupported directions, these lower-bound values
cannot establish that total species-level measurement error is negligible.
Individual representativeness (one individual per species, relatedness/inbreeding
and population structure) is not identifiable from these data and is not
subtracted; under panmixia the expected single-individual deviation is
`O(1/(2Ne))`, but that is an assumption, not a measured variance.

Thus the defensible Stage 1 statement is: **within-direction genomic spatial
precision is high for supported chromosome-level directions, and the
descriptive log/CV compression survives approximate lower-bound measurement
variance subtraction; but full species-level precision is not established for
14/18 high-census mask-species rows because reciprocal covariance and
fragmented-direction support cannot be resolved.** This limitation is central,
not hidden.

## 6. Rejection scope and scientific interpretation

`stage1_rejection_scope.tsv` separates six claims: empirical high-census
compression/common upper edge (descriptively supported, not falsified by prior
model rejections); Stage 3 cap/cap-fraction predictive requirement (weakly
identified; k=0 within 1% in 30/30 fits, bootstrap near-optimal k=0
`0.925`/`0.975`); Stage 4 share-slope correction (rejected as predictive
correction; overall/strict overall negative); universal asymptote/functional
form (not identified); biological/causal mechanism (not identified);
prior audit rejections (procedural/reproducibility, not biological
falsification).

The operator's critique is quantitatively plausible but not fully established:
the descriptive concentration is genuine, within-species direction precision is
very high where spatial support is attained, and the log/CV compression is very
unusual under the empirical lower-census trend. However Stage 1 cannot
demonstrate full species-level measurement error or an independently constrained
neutral-growth null, and mass/clade adjustment removes the residual compression
signal. Stage 2 must fit a hierarchical phylogenetic/demographic/mutation model
with proper reciprocal-direction covariance and fragmentation/individual
sampling, and an independent neutral-growth calibration.

## 7. Validation, reproducibility and claim boundaries

`analysis/plateau_effective_sampling_checks.py` passes: all 20 concentration
groups recompute; 511 primary rows reconstruct within `4.95e-12`; core-sum
consistency `1.73e-18`; two independent block-jackknife algebra paths agree to
`1.06e-21`; every finite B_eff is positive and `<= n_core_windows_used`; no
insufficient-support direction has a finite B_eff; high-census DEFF/B_eff
bounds and full/partial statuses pass; an independent raw-window spatial
recomputation matches; all 20 measurement rows including `[1e10,inf)` are
present; null probabilities and bootstrap intervals are valid; clade,
covariate and 12 precision-scaling rows exist; rejection-scope
classifications are populated. The earlier discovery-note count of seven
zero-core directions is corrected to ten in this revision.

Run `python3 analysis/plateau_effective_sampling.py` and
`python3 analysis/plateau_effective_sampling_checks.py`. Frozen protocol:
`analysis/plateau_effective_sampling/stage1_design.json` (revision 4; superseded
v1–v3 retained). Outputs and README are under
`analysis/plateau_effective_sampling/`; discovery note:
`.pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-1.md`. No
manuscript, supplement, release tag or public deposit was modified.
