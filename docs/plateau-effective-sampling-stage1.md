# Stage 1 (revision 5): sampling observability, effective genomic replication and empirical compression

New dialectic run `d-20261226T173537-aa575a53`, stage 1, on the research branch
following approved Stage 3/4 (`49d44ac` / `a19a318`). This is a descriptive
baseline and frozen sampling design; no biological mechanism is favoured. The
manuscript, supplement, release tags and public deposits are unchanged.

## 1. Seed critique, scope and audit corrections

The operator critique is that high-census compression cannot be dismissed as a
null result because few species occupy the high-census regime. Globally few
species can dominate enormous biomass, but one sampled diploid individual
samples two haplotypes at every locus across a recombined genome and therefore a
large number of local genealogical trajectories. Within-species heterozygosity
precision can be high while species-level replication is necessarily small. The
sharp fall in among-species relative dispersion at high census is an empirical
signal that must be measured and explained, not dismissed by a species-count
argument.

Stage 1 reconstructs the empirical concentration with a genomic sampling model
targeting the exact Stage 3 primary estimator, estimates within-chromosome
spatial covariance and effective replication, separates assembly-pair,
reciprocal-direction and genomic-precision components, adds empirical
growth-trend, clade, covariate, precision-scaling and phylogenetic sensitivity,
and separates the empirical phenomenon from prior model/cap/correction and
audit rejections. Revision 5 is the current frozen protocol
(`analysis/plateau_effective_sampling/stage1_design.json`; v1-v4 are retained
as superseded design files). It corrects four audit findings at `4a85def`:

1. Current-PAF precision scaling now uses the current core-mask summary for
   `aligned`, `n_win`, `ratio_core`, `ts_core`, `f_core`, `f_fringe` and
   `f_junk`, not legacy values. All 156 current-mask complete cases differ from
   their legacy covariate values and all current covariate fields match the
   current summary (`stage1_current_covariate_audit.tsv`).
2. Spatial covariance now uses a weighted Newey-West/Bartlett-kernel HAC
   variance, which is positive semidefinite by construction, with explicit
   5/10/20 Mb lag-range sensitivity and a numerical PSD check on the largest
   core sequence of every supported high-census direction. The earlier raw
   Toeplitz autocorrelation estimator is retired.
3. Seven species have multiple assembly accession pairs. Pair-level and
   reciprocal-direction components are separated in
   `stage1_window_pair_precision.tsv`; distinct assembly pairs are not pooled
   into reciprocal-direction technical error. The combined species variance is
   labelled a descriptive conservative proxy, not an established lower bound on
   measurement variance.
4. The available VGP phylogeny is now used for PGLS and high-census
   phylogenetic independent-contrast sensitivity. Genome-aligned length is
   explicitly treated only as a genome-length proxy, not genetic map length;
   no primary-panel genetic map, recombination map or independent demographic
   and mutation-rate calibration is available. Accordingly, the biological
   comparison remains exploratory and unresolved.

## 2. Primary estimator, core masks and multi-pair components

The primary response is the Stage 3 audited `pi_total`: per species, the
arithmetic mean over alignment directions of the per-direction core-masked
`pi_core` from the two-compartment rule (`d0=median(mm/aligned)` for
aligned>10,000; core is `density<=2*d0`). All mapped directions were
reconstructed; ten directions with zero estimable core windows were excluded
from direction means. The maximum absolute difference between reconstructed
direction means and tabulated `pi_total` is `4.95e-12` across all 511
mask-species rows. For example current-PAF *Passer domesticus* core directions
are `0.006687` and `0.006832` (mean `0.006760`); legacy *Scomber japonicus* is
`0.008659` and `0.014719` (mean `0.011689`), matching the primary table exactly
within floating error.

For a direction, core-window heterozygosities `h_i=mm_i/aligned_i` use weights
`w_i=aligned_i/sum(aligned_i)` and `p=sum(w_i h_i)`. Reciprocal directions within
one accession pair are technical measurements of the same two haplotypes or
genome, not independent genomic replicates. Distinct accession pairs are
separate assemblies and are never treated as reciprocal directions. The
species-level components are:

- within-pair genomic variance: the maximum supported direction `SE_dir^2`
  across directions/pairs (no `D^-2` pseudoreplicated reduction);
- within-pair reciprocal-direction component: the maximum across pairs of
  `((max p_dir-min p_dir)/2)^2`;
- between-pair component: the sample variance (`ddof=1`) of all estimable pair
  means when a species has more than one pair, including pairs without spatial
  support so known between-pair differences are not hidden;
- `SE_total=sqrt(within_pair_genomic_var + within_pair_direction_var +
  between_pair_var)`.

This `SE_total` is a **descriptive conservative proxy**, not an established
lower bound on species-level measurement variance. The pair table has 524 rows;
seven unique species have multiple assembly pairs (nine mask-species rows:
seven legacy, two current-PAF). Examples show why components must remain
separate: *Melopsittacus undulatus* legacy has between-pair SE `0.002021`
versus within-pair genomic SE `0.000168`; *Arvicanthis niloticus* has
between-pair SE `0.000271` even though one of its two pairs lacks spatial
support. Measurement precision for multi-pair species is therefore not
identified from reciprocal directions alone.

## 3. Spatial covariance, PSD validation and effective replication

For each direction, core windows are grouped on unique `(seq, bin)` rows with
`h_i=mm_i/aligned_i`, `w_i=aligned_i/sum(aligned)` and residuals
`x_i=h_i-p`. The primary spatial covariance estimator is a weighted
Newey-West/Bartlett-kernel HAC variance:

`Var_dir(L) = sum_i w_i^2 x_i^2 + 2 sum_{l=1..L} (1-l/(L+1)) sum_{pairs at
bin lag l} w_i w_j x_i x_j`,

with physical lag `L=10 Mb` primary and `L=5/10/20 Mb` sensitivity. The quadratic
form is `x^T K x` with `K=(k_{bin_i-bin_j}) o (w w^T)`, a Schur product of the
positive-semidefinite Fejer (Bartlett) kernel and a rank-one
positive-semidefinite weight matrix; hence `Var_dir(L)>=0` for every sequence
arrangement and every `L`. This removes the non-PSD raw Toeplitz problem:
the weighted Bartlett kernel matrix passes a numerical largest-sequence
eigenvalue check for all 22 supported high-census directions (minimum eigenvalue
`2.96e-12`), and every high-census supported direction has finite positive
variance, DEFF and `B_eff` at 20 Mb (the *Scomber scombrus* 20 Mb design effect
is positive under both masks).

A lag among 1-10 Mb is supported with at least 20 same-sequence pairs. A
direction is spatially supported only if at least five lags among 1-10 Mb are
supported and lag-1 pair count/n_core_bins is at least 0.20; otherwise it is
`insufficient_spatial_support` and receives no effective-count estimate. For
supported directions, `DEFF=Var_dir(L)/sum_i w_i^2 x_i^2`,
`B_eff=min(n_core_bins, var_w/Var_dir(L))` with
`var_w=sum_i w_i x_i^2`, and `SE_dir=sqrt(Var_dir(L))`.

Of 1,056 direction rows, 852 are spatially supported, 194 are insufficient and
10 have no core windows. All 511 mask-species rows have at least one supported
direction: 318 have `precision_status=ok` and 193 have
`partial_spatial_support`. At high census (`Nc>=1e9`), 4 of 18 mask-species rows
are fully supported and 14 are partial; none lacks a supported direction.
High-census `DEFF_min` is `1.921-5.958` (median `deff_mean` `4.240` legacy /
`4.060` current), `B_eff_min` median `233.5`/`230.4`, and combined relative
total SE is median `0.0504` legacy / `0.0425` current (range
`0.0193-0.2616`). Across the three lag ranges, high-census minimum DEFF rises
from `1.712` (5 Mb) to `1.921` (10 Mb) and `2.040` (20 Mb), and minimum
`B_eff` falls from `182.3` to `145.3` to `118.9`; no negative design effect
occurs. The fully supported high-census subset is only two species per mask
(*Passer domesticus* + *Scomber japonicus* legacy; *Passer domesticus* +
*Sardina pilchardus* current), with log10 SD `0.1642`/`0.1690`; because `n=2`,
this is not a precise group SD.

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
adding body mass and clade removes the compression signal. Mass is not an
independent mutation-rate or life-history measurement and one species lacks
mass. Clade sensitivity: high-census is dominated by fish (7 fish, 2 birds);
legacy within-Fish SD `0.1338` (n=7), within-Birds `0.0303` (n=2),
leave-one-taxon-out range `0.1150-0.1421`; current within-Fish `0.1148`,
within-Birds `0.0468`, range `0.1138-0.1338`.

## 5. Measurement variance: what is and is not established

Measurement precision targets the same core direction-averaged estimator and
includes reciprocal-direction and assembly-pair components. The full-support
and partial-support tables are kept distinct (`stage1_measurement_variance.tsv`,
all 20 census groups including `[1e10,inf)`). Full-support coverage in
high-census groups is only `0.22` (`Nc>=1e9`) and `0.0`/`0.20` (`Nc>=1e10`);
therefore `latent_between_species_sd_full` is deliberately `NaN` for those
groups and partial support is **not** used as proof of small measurement error.
As a **descriptive partial-support proxy only, not a lower bound**, the
high-census values are: legacy `Nc>=1e9` observed log variance `0.01767`, mean
partial measurement proxy variance `0.002533` (within `0.000272`, direction
`0.002261`, between-pair `0`), proxy latent SD `0.1230`; legacy `Nc>=1e10`
`0.009759`, `0.001719` (within `0.000193`, direction `0.001525`, between-pair
`0`), proxy latent SD `0.0897`; current `Nc>=1e9` `0.01568`, `0.001825`
(within `0.000219`, direction `0.001606`, between-pair `0`), proxy latent SD
`0.1177`; current `Nc>=1e10` `0.006458`, `0.000752` (within `0.000164`,
direction `0.000588`, between-pair `0`), proxy latent SD `0.0755`. Because
actual measurement variance could be larger in unsupported directions or
unresolved assembly pairs, these values cannot establish that total
species-level measurement error is negligible. Individual representativeness
(one individual per species, relatedness/inbreeding and population structure)
is not identifiable from these data and is not subtracted; under panmixia the
expected single-individual deviation is `O(1/(2Ne))`, but that is an assumption,
not a measured variance.

## 6. Phylogeny, genome-length proxy and biological comparison

The available VGP phylogeny covers all nine high-census taxa. PGLS fits on the
matched primary taxa (245 legacy/244 current tips; 9 high-census) give, for
`log10(pi)~log10(Nc)`, Pagel lambda `0.498`/`0.320`, slope `0.1168`/`0.0995`
(SE `0.0191`/`0.0196`), low/mid residual SD `1.084`/`1.213`, high-census
residual SD `0.327`/`0.287` (ratio `0.302`/`0.237`). Adding log mass (240/239
tips) gives lambda `0.390`/`0.285`, high residual SD `0.386`/`0.328` (ratio
`0.348`/`0.264`). High-census phylogenetic independent contrasts on the
minimum subtree (8 contrasts from 9 taxa) give slope `-0.0063`/`-0.0092` (SE
`0.108`/`0.093`) and residual SD `0.944`/`0.813`, versus raw high-census log10
SD `0.133`/`0.125` and raw slope `0.059`/`0.059`. These are exploratory
phylogenetic sensitivity checks with very few high-census contrasts; they do not
provide an independently constrained neutral-growth calibration and cannot
establish that observed compression is caused by a universal constraint.

Precision scaling uses only species with `precision_status=ok` and **current
core-mask covariates** for the current-PAF frame. Census-only association is
near zero for relative SE (R² `0.0001` legacy / `0.0054` current) but not for
effective counts (`log10_b_eff_min` R² `0.0978` legacy / `0.0899` current,
approximately `0.09`, not `<0.01`). The extended relative-SE models give
aligned-length coefficients `-0.457` legacy and `-0.069` current (the current
model without mutation-spectrum proxies gives `-0.058`; the earlier
legacy-covariate error gave `-0.309`). Effective-count models have R²
`0.68-0.70` legacy and `0.62-0.64` current. Aligned sequence length is a
**genome-aligned-length proxy, not genetic map length**; no primary-panel
genetic map/recombination map or independent historical demography and mutation
calibration is available. These regressions are calibration diagnostics, not
causal models and cannot establish compatibility with independently constrained
neutral genealogical growth.

## 7. Rejection scope and scientific interpretation

`stage1_rejection_scope.tsv` separates six claims: empirical high-census
compression/common upper edge (descriptively supported, not falsified by prior
model rejections); Stage 3 cap/cap-fraction predictive requirement (weakly
identified; k=0 within 1% in 30/30 fits, bootstrap near-optimal k=0
`0.925`/`0.975`); Stage 4 share-slope correction (rejected as predictive
correction; overall/strict overall negative); universal asymptote/functional
form (not identified); biological/causal mechanism (not identified); prior
audit rejections (procedural/reproducibility, not biological falsification).

The defensible Stage 1 statement is therefore narrower than an establishment of
a constraint: the empirical relative/log compression and CV contraction are
measured patterns; within-direction genomic spatial precision is positive and
bounded for supported chromosome-level directions under a PSD-guaranteed HAC
estimator; the descriptive log/CV compression survives approximate
partial-support proxy subtraction. However full species-level precision is not
established for 14/18 high-census mask-species rows, multi-pair species have
unresolved between-assembly components, and a single sampled individual cannot
separate individual representativeness from species mean. The empirical
lower-census trend, clade/mass proxies and PGLS/PIC sensitivities are
exploratory; adding mass/clade removes the residual compression signal, and no
independent demographic/mutation neutral-growth calibration or genetic map
length is available. The biological comparison therefore remains unresolved,
not a claim of compatibility with independently constrained neutral growth.
Stage 2 must fit a hierarchical phylogenetic/demographic/mutation model with
explicit reciprocal-direction/assembly-pair covariance, individual sampling and
an independent neutral-growth calibration.

## 8. Validation, reproducibility and claim boundaries

`analysis/plateau_effective_sampling_checks.py` passes: all 20 concentration
groups recompute; 511 primary rows reconstruct within `4.95e-12`; core-sum
consistency `3.47e-18`; two independent block-jackknife algebra paths agree to
`1.06e-21`; every finite `B_eff` is positive and `<= n_core_windows_used`; no
insufficient-support direction has a finite `B_eff`; all 22 supported
high-census directions were independently recomputed at 5/10/20 Mb with
positive HAC variance/DEFF/`B_eff` and no negative design effect; the weighted
Bartlett kernel PSD check passes for all 22 (minimum largest-sequence
eigenvalue `2.96e-12`); all 20 measurement rows including `[1e10,inf)` are
present with pair/direction/within components; all 156 current-mask complete
cases differ from legacy covariates and match the current summary; all 12
precision-scaling rows use the corrected current covariates (verified by
independent OLS); pair-level between-pair variance and within-pair direction
components recompute for every multi-pair species; PGLS and high-census PIC
outputs cover all nine high-census taxa with finite statistics; and
rejection-scope classifications are populated. The earlier raw Toeplitz spatial
estimator, disabled assertion, zero-core count error, legacy-covariate current
frame and lower-bound wording are retired.

Run:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

Frozen protocol: `analysis/plateau_effective_sampling/stage1_design.json`
(revision 5; superseded v1-v4 retained). Outputs and README are under
`analysis/plateau_effective_sampling/`; the phylogenetic helper is
`analysis/plateau_effective_phylogeny.R`; discovery note:
`.pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-1.md`. No
manuscript, supplement, release tag or public deposit was modified.
