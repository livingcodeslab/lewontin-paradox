# Stage 1 (revision 45): sampling observability, effective genomic replication and empirical compression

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
spatial covariance and effective window counts, separates assembly-pair,
reciprocal-direction and genomic-precision components, adds empirical
growth-trend, clade, covariate, precision-scaling and phylogenetic sensitivity,
and separates the empirical phenomenon from prior model/cap/correction and
audit rejections. Revision 45 is the current protocol
(`analysis/plateau_effective_sampling/stage1_design.json`; v1-v44 are retained as
superseded design files), and `stage1_protocol_provenance.json` records the
protocol history. Revision 6 corrective analyses and revision-7/8/9/10/11/12
sensitivity results were audited and are documented in the provenance file.
The revision-10 species-level break-even calculation observed at 19:03:47 UTC
is classified as an inspected corrective analysis; revision 43 recorded prior corrections as post-inspection; revision 44 introduced the user-directed census-proxy neutral null (Ne=Nc);
revision 45 corrects the mutation-model formula, deduplicates mutation species,
separates level from concentration, and records the v44 chronology. It addresses all prior audit findings and
keeps the earlier `4a85def` corrections:

1. Current-PAF precision scaling uses the current core-mask summary for
   `aligned`, `n_win`, `ratio_core`, `ts_core`, `f_core`, `f_fringe` and
   `f_junk`, not legacy values. All 156 current-mask complete cases differ from
   their legacy covariate values and all current covariate fields match the
   current summary (`stage1_current_covariate_audit.tsv`).
2. Spatial covariance uses a weighted Newey-West/Bartlett-kernel HAC variance,
   which is positive semidefinite by construction, with 5/10/20 Mb lag-range
   sensitivity and a numerical PSD check on the largest core sequence of every
   supported high-census direction.
3. Seven species have multiple assembly accession pairs. Pair-level and
   reciprocal-direction components are separated in
   `stage1_window_pair_precision.tsv`; distinct assembly pairs are not pooled
   into reciprocal-direction technical error. The combined species variance is
   a descriptive conservative proxy, not an established lower bound.
4. Phylogenetic contrasts align and name trait vectors explicitly to tree
   tip order; PGLS dispersion uses order-invariant response residuals with an
   input-row reversal check; covariate residuals are diagnosed for systematic
   extrapolation; and the residual bootstrap refits the lower-census trend in
   every replicate. Claims about window counts, individual representativeness
   and the independent neutral-growth comparison are explicitly restricted.
5. Genomic precision is additionally tested by re-estimating the two-compartment
   core threshold after every 10 Mb delete-block; the primary spatial HAC
   precision remains explicitly conditional on the original core mask.
6. Concentration calibration includes a birds+fishes clade-matched lower
   comparator, census-source restriction/leave-one-out sensitivities, archived
   census-interval endpoint substitutions and model-relative
   required-compensation diagnostics; none is an independent neutral-growth
   calibration or a mechanism test. Clade composition is explicitly quantified
   (54 birds/9 fishes lower versus 2 birds/7 fishes high), a
   clade-proportion-reweighted lower comparator is added, and only 2/9
   high-census taxa have archived census intervals, so unchanged high-group
   membership is weak evidence about census uncertainty.
7. Genealogical sensitivity holds technical reciprocal-direction variance fixed
   and inflates only genomic within-direction variance, using species-level
   genomic/technical variances and general effective genealogy units G;
   mutation-ancestry covariance / genealogical-shortening bounds use distinct
   comparator IDs, and discrimination tests are data-evaluated rather than
   prose-only. These remain model-relative sensitivity bounds, not independent
   biological calibration or mechanism identification.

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

## 3. Spatial covariance, PSD validation and effective window counts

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
arrangement and every `L`. The weighted Bartlett kernel matrix passes a
numerical largest-sequence eigenvalue check for all 22 supported high-census
directions (minimum eigenvalue `2.96e-12`), and every high-census supported
direction has finite positive variance, DEFF and `B_eff` at 20 Mb (the *Scomber
scombrus* 20 Mb design effect is positive under both masks).

A lag among 1-10 Mb is supported with at least 20 same-sequence pairs. A
direction is spatially supported only if at least five lags among 1-10 Mb are
supported and lag-1 pair count/n_core_bins is at least 0.20; otherwise it is
`insufficient_spatial_support` and receives no effective-count estimate. For
supported directions, `DEFF=Var_dir(L)/sum_i w_i^2 x_i^2`,
`B_eff=min(n_core_bins, var_w/Var_dir(L))` with
`var_w=sum_i w_i x_i^2`, and `SE_dir=sqrt(Var_dir(L))`.

`B_eff` is an effective count of 1 Mb core-window units under the spatial HAC
estimator. It is a precision weight for spatial autocorrelation, **not an
estimated number of independent genealogies** or ancestral histories, and it is
not an individual-representativeness correction. Chromosome-wide and long-range
genealogical correlation remain unmodeled. The single sampled individual cannot
be assumed to represent the species mean; no panmictic single-individual
variance formula is asserted or subtracted.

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

**Mask-re-estimation sensitivity.** The primary spatial HAC precision and the
block-jackknife check both condition on the original two-compartment core
threshold. As a sensitivity (`stage1_mask_reestimation_sensitivity.tsv`), for
every spatially supported direction we delete each 10 Mb block containing
original core windows, re-estimate the core threshold on the remaining raw
windows and recompute `pi_core`; the delete-block jackknife SE is then compared
with the fixed-mask jackknife. For *Scomber scombrus* the fixed-mask relative
jackknife SE is `7.57%` legacy and `7.00%` current, rising to `24.23%` legacy
and `13.98%` current after threshold re-estimation (factors `3.20` and `2.00`).
Across all 852 spatially supported directions the re-estimated relative SE
ranges from `0.0063` to `2.5948` (median factor `1.25`, maximum `14.88`), and
the 22 supported high-census directions include *Sprattus sprattus*
(re-estimated relative SE `0.1069` legacy/`0.0942` current) and *Sardina
pilchardus* (`0.0448`/`0.0451`). The reported spatial HAC precision is
therefore explicitly conditional on the fixed original core mask, and the
re-estimated jackknife is a descriptive sensitivity, not a replacement primary
estimator.

**Operational genealogical-replication sensitivity.** The high-census
measurement proxy is decomposed into genomic within-direction spatial HAC
variance and technical reciprocal-direction/assembly variance. Technical
variance is **held fixed** and only genomic variance is inflated by `phi`:
`Var_total(phi)=Var_technical + phi*Var_genomic`. Technical components account
for 89.3% legacy/88.0% current of the proxy. With technical variance fixed, the
group genomic break-even `phi=(observed_log_var-Var_technical)/Var_genomic` is
**56.71 legacy/64.15 current** for `Nc>=1e9` (42.57/35.81 for `Nc>=1e10`).
For species-level inference we use each high-census species's own genomic
variance `g_s`, technical variance `t_s` and `B_eff_min` `b_s`, averaging
`Var_pred_s(G)=t_s+(b_s/G)g_s` over species before solving
`mean_s(Var_pred_s(G))=observed_group_var`. This gives break-even general
effective genealogical units **G=3.46 legacy/3.06 current** for `Nc>=1e9`
(G-1 equivalents 2.46/2.06), rather than a median-count approximation; species
scenarios use each species's actual variance rather than copying group
averages. `G` is an unknown operational scale and no coalescent scaling law or
recombination/demographic relation is assumed; the genomic `phi` and
effective-units `G` results are model-relative sensitivity envelopes, not an
estimate of true genealogical replication, genetic map length or Ne.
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
`p=0.00631`, required sigma `0.2900`. Raw variance-ratio bootstrap intervals
and trend-refit residual variance-ratio bootstrap intervals are reported with
2,000 species-bootstrap replicates (seed 20261233):
legacy `Nc>=1e9` residual ratio point `0.1236`, trend-refit 95% interval
`[0.0175, 0.8156]` (fixed-trend reference `[0.0280, 0.2901]`);
legacy `Nc>=1e10` point `0.0707`, trend-refit `[0.0021, 0.3969]`
(fixed `[0.0011, 0.1787]`);
current-PAF `Nc>=1e9` point `0.0969`, trend-refit `[0.0102, 0.7408]`
(fixed `[0.0250, 0.3184]`);
current-PAF `Nc>=1e10` point `0.0584`, trend-refit `[0.0018, 0.3701]`
(fixed `[0.0039, 0.2035]`).
The raw variance-ratio intervals are `[0.0288, 0.2101]` legacy and
`[0.0159, 0.1851]` current for `Nc>=1e9`, and `[0.0063, 0.1172]` /
`[0.0030, 0.0756]` for `Nc>=1e10`. Refitting the lower-census trend in each
residual replicate materially widens the residual uncertainty; the fixed-trend
intervals are retained only as conditional references and understate
uncertainty. The Gaussian sigma grid (0.15/0.25/0.40) is retained only as a
sensitivity diagnostic, not an independently constrained neutral null; all
probabilities are model-relative and exploratory. The lower trend is a
calibration, not independent demography or mutation evidence.

The covariate proxy fit (n=99 with mass and clade) gives high-census residual
SD `0.365` legacy/`0.391` current (low `0.391`/`0.475`; `p=0.461`/`0.288`), but
this **does not show compression removed**. All nine high-census residuals are
negative (mean `-0.489` legacy/`-0.567` current; median `-0.421`/`-0.485`),
their residual slope on `log10(Nc)` is `-0.225`/`-0.247`, and census explains
`88.3%`/`93.2%` of their residual variance. The increased residual SD largely
reflects systematic extrapolation error and model misspecification, not
demonstrated removal of biological compression. Mass is not an independent
mutation-rate or life-history measurement and one species lacks mass. Clade
sensitivity: high-census is dominated by fish (7 fish, 2 birds); legacy
within-Fish SD `0.1338` (n=7), within-Birds `0.0303` (n=2), leave-one-taxon-out
range `0.1150-0.1421`; current within-Fish `0.1148`, within-Birds `0.0468`,
range `0.1138-0.1338`.

**Composition, source and interval sensitivity of the calibration.** The
exploratory lower-tail probability is materially composition-sensitive.
Restricting the lower `[1e7,1e9)` comparator to the clades represented at high
census (Birds and Fish; n=63 lower) changes the `Nc>=1e9` lower-tail
probabilities from `0.00168` legacy/`0.000691` current to `0.117` legacy/`0.146`
current, with high residual SD `0.179`/`0.180` and required sigma
`0.307`/`0.307` (`stage1_clade_matched_null.tsv`). However this comparator is
**not composition-matched**: it contains **54 birds and 9 fish**, versus
**2 birds and 7 fish** at high census. Reweighting the lower comparator to the
high-census clade proportions changes the probabilities to `0.048` legacy/
`0.086` current (weighted lower SD `0.324`/`0.304`), confirming the calibration
is materially composition-sensitive. Restricting the lower comparator to
census source groups represented at high census (n=64) gives `p=0.070`
legacy/`0.091` current; leaving out one high-census source group at a time
ranges from `p=0.00119` to `0.109` legacy and `0.000416` to `0.097` current
(`stage1_source_sensitivity.tsv`). Substituting the archived 89 documented
census intervals (`stage1_interval_sensitivity.tsv`) leaves high-census
membership unchanged at 9 species (`Nc>=1e9`) and 5 (`Nc>=1e10`), with
high-census log10 SD unchanged (`0.1329` legacy/`0.1252` current); all-clade
`p` ranges from `0.000197` (high endpoints) to `0.0228` (low endpoints) legacy
and `0.000029` to `0.0198` current, while the clade-matched `p` ranges from
`0.113` to `0.125` legacy and `0.139` to `0.158` current. Only **2/9**
high-census `Nc>=1e9` taxa have archived intervals (*Protomyctophum bolini* and
*Electrona antarctica*), so unchanged high-group membership is limited evidence
about census uncertainty. Thus the apparent strength of the exploratory
Gaussian lower-tail calibration depends strongly on comparator composition,
interval coverage and census endpoints, and cannot be presented as an
independent neutral-growth test.

`stage1_required_compensation.tsv` reports, under each empirical comparator,
the model-relative additional log10 dispersion that would be required to match
the lower comparator: legacy all-clade required additional log10 SD `0.396`
(multiplicative factor `2.49`) for `Nc>=1e9` and `0.408` (`2.56`) for
`Nc>=1e10`; current all-clade `0.481` (`3.02`) and `0.491` (`3.10`); clade-
matched missing SD `0.193` (`1.56`) legacy and `0.178` (`1.51`) current;
source-matched `0.212` (`1.63`) and `0.197` (`1.57`). These are descriptive
variance-compensation summaries under the empirical comparator, not biological
calibration, genealogical replication or mechanism evidence.

**Mutation-ancestry compensation and discrimination criteria.**
`stage1_compensation_bounds.tsv` implements the operational neutral
decomposition `log10(pi)=a+b log10(Nc)+delta_T+delta_mu`, where `delta_T` is a
genealogical-shortening term and `delta_mu` a mutation-rate term. For the
all-clade lower comparator the high-census residual mean is `+0.045`
legacy/`+0.026` current (mean multiplicative shift `1.109`/`1.061`), the
model-relative pure-genealogical T-SD fraction is `0.352`/`0.311`, and
minimum mutation SD for perfect negative mutation-ancestry covariance is
`0.274`/`0.348`; for the unweighted Birds+Fish comparator the mean residual is
negative (`-0.130`/`-0.144`; multiplicative shift `0.742`/`0.718`), required
mean log10 shortening is `0.130`/`0.144`, pure T-SD fraction is
`0.680`/`0.710`, and minimum mutation SD is `0.084`/`0.073`; source-matched values are mean `-0.103`/`-0.119`,
required mean log10 shortening `0.103`/`0.119`, pure T SD fraction
**`0.619`/`0.649`** (T SD `0.167`/`0.168`), and minimum mutation SD
`0.103`/`0.091`. The table also reports required covariance and correlation for a mutation-SD
grid and a combined `(sigma_T, sigma_mu)` grid, with feasibility `|rho|<=1`;
many combined scenarios are infeasible, showing that compensation requires
either genealogical shortening or a strongly negative mutation-ancestry
covariance under this operational model. Unweighted and reweighted clade
comparators have distinct machine-readable identifiers
(`clade_matched_Birds_Fish`, `clade_proportion_reweighted`), with reweighted
T-SD fractions `0.581`/`0.643`. These are model-relative sensitivity bounds,
not an independent mutation/demography calibration or biological evidence.
`stage1_discrimination_criteria.tsv` stores `computed_statistic`,
`threshold_or_requirement`, `passes_criterion`, `test_status` and `decision`
for every hypothesis, evaluated from **parsed numeric tracked tables** rather
than filenames or prose. A candidate table must exist in the tracked
repository, parse, contain the required numeric columns and cover all **9
unique** high-census species (18 mask-species rows are not counted as 18
species); dummy filenames such as notes or failure logs never pass. The
finite-range-versus-extrapolation criterion is correctly oriented so smaller
lower-tail p supports compression: it requires all reweighted and
source-matched `p<=0.05` (plus interval coverage `>=0.50` and non-universal
negative residual fraction) and therefore fails here (legacy reweighted p
`0.048`, current `0.086`, source p `0.070`/`0.091`, interval coverage `2/9`,
all-negative covariate residuals); with other conditions met, `p=0.0001`
passes and `p=0.9999` fails in the helper test. Linked selection, mutation
compensation, demography, repair/gBGC and genealogical calibration each require
a parsed tracked table with the specified schema and high-census coverage; none
is present, so every such row is `computed_required_data_absent` and fails.
Demography uses tracked tables only (local untracked PSMC directories are not
counted). Individual representativeness requires a parsed tracked
`pair_id`->`individual_id` mapping linking each assembly pair to a distinct
biological individual and at least two distinct individuals for every one of
the 9 unique high-census species; assembly-pair counts or a null column named
for individuals cannot pass, and the current criterion fails with min zero.
For repair/gBGC, prior cap/share-slope model rejection is **context only, not a
gate**: the criterion depends solely on direct conversion-exposure numeric
evidence, which is absent. Mechanism evaluators now distinguish
`computed_criterion_not_met` when a parsed table covers the required species but
the computed prediction fails (for example median ancestry slope `>=1`,
exposure-share correlation `>=0`, disjoint low/high groups, identical mutation
rates, invented pairs absent from the QC inventory, or insufficient derived
`4*Ne*M`) from `computed_required_data_absent` when no valid parsed table or
coverage exists. Individual linkage requires `pair_id`->`individual_id` rows to match the exact
**`(species,pair_id)`** associations in the **qc** inventory, cover each of the 9
unique high species with at least two analyzed QC pairs and two distinct
individuals, and reject rotated species labels or invented pair IDs. Linked
selection requires **within-species** low-versus-high recombination contrast for
at least one high species, with numeric low recombination strictly below high
recombination and every paired species showing low-minus-high compression >0;
identical recombination values or a majority of opposite contrasts fail.
Mutation compensation aggregates mutation rates at the species level before
computing log-rate dispersion, so repeated within-species measurements cannot
inflate SD; identical species means fail. Demography requires median ancestry
log slope below `1 - 1e-6`, so an exactly proportional trajectory fails through
rounding. gBGC requires both negative exposure–GC-changing-share correlation
and positive GC-conserving passenger/genealogical evidence; prior cap/share
model rejection remains context only. Genealogical calibration derives
`4*Ne*M` from parsed map/Ne values and, under the explicitly assumption-
qualified mapping `G=min(B_eff,max(1,4NeM))`, checks predicted group variance
against observed variance in all four mask–threshold groups; passing requires
predicted <= observed everywhere, and the `4NeM`–`G` relation is not claimed as
established. No mechanism is claimed. Revision 14 adds: independence validation for
genealogy/mutation calibrations (circular Ne derived from observed diversity
fails); species-level aggregation for gBGC and mutation dispersion so row
duplication cannot create pseudoreplication; a positive mutation-normalized
log10(pi/mu)-on-log10(Nc) census-slope requirement in both masks; current
implementation-aligned criterion text and thresholds; and missing-coverage
classification (`computed_required_data_absent`) for incomplete mutation and
no-matching-species linked-selection tables.

Revision 15 adds structured independent provenance validation requiring
`source_type` in an allowlist, a structured DOI/URL/accession
`source_reference`, and true independence for genealogy, mutation and
demographic calibrations; formula/circular/blank sources and false flags fail.
Mutation normalization must increase the positive census slope over the raw
slope in both masks. gBGC deduplicates exact observations before species
aggregation so heterogeneous within-species duplication cannot change results.

Revision 16 tightens provenance to structured `source_type` plus a concise
nonempty DOI/URL/PMID/accession `source_reference` and allowlisted
`Ne_source`/`independent_source` labels; unicode/formula/blank/whitespace
sources and bare `doi:` fail. Mutation aggregation deduplicates exact
within-species observations before averaging, preventing duplicate weighting
pseudoreplication. The mutation criterion requires the mutation-normalized
census slope to be **strictly greater than raw** slope and positive in both
masks, and a committed regression test covers a normalization that reduces
slope.

Revision 17 tightens provenance further with an exact allowlist of source
labels (pedigree, mutation_accumulation, life_table, mark_recapture,
external_demographic_model, independent_experiment, independent_survey,
published_estimate) and strict DOI/URL/PMID/accession references; substring
labels, whitespace, unicode formulas and bare `doi:`/`doi:unknown` fail.
Mutation dispersion and normalization both use the species-level geometric mean
from mean log rates, and a committed isolated slope regression with permissive
covariance bounds verifies normalization reducing slopes fails. Individual IDs
are trimmed and blank IDs rejected, so whitespace/trailing-space variants
cannot create distinct individuals.

Revision 18 rejects formula-like DOI payloads (`=`/parentheses), unknown
accessions, zero-valued PMIDs, non-finite calibration values and exactly
diversity-proportional Ne, and requires the normalized mutation slope to exceed
the raw slope by at least `1e-6` in both masks; its committed regression test
uses positive-but-reduced slopes with feasible covariance so only the strict
improvement requirement triggers failure. Species-level genealogical rows now
compute species-specific G_break (`b_s g_s/(observed_group_var - t_s)`) rather
than copying the group value; legacy values vary widely (about 0.9-12).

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
is not identifiable from these data and is not subtracted; no panmictic
single-individual variance formula is asserted. The independent neutral-growth
comparison remains deferred.

## 6. Phylogeny, genome-length proxy and biological comparison

The available VGP phylogeny covers all nine high-census taxa. PGLS fits on the
matched primary taxa (all 256 legacy/255 current tips matched with unique taxon
keys; 9 high-census) use order-invariant response residuals (verified unchanged
under input-row reversal). For `log10(pi)~log10(Nc)`, Pagel lambda is
`0.436`/`0.307`, slope `0.1184`/`0.1013` (SE `0.0185`/`0.0190`), low/mid
response residual SD `0.423`/`0.506`, high-census response residual SD
`0.133`/`0.109` (ratio `0.314`/`0.216`). Adding log mass (251/250 tips) gives
lambda `0.391`/`0.295`, high residual SD `0.147`/`0.129` (ratio
`0.343`/`0.251`). High-census
phylogenetic independent contrasts on the minimum subtree (8 contrasts from 9
taxa), with named trait vectors explicitly matched to tree tip order, give
slopes `+0.1780`/`+0.1399` (SE `0.114`/`0.097`) and residual SD `0.934`/`0.809`,
versus raw high-census log10 SD `0.133`/`0.125` and raw slope `0.059`/`0.059`.
These are exploratory phylogenetic sensitivity checks with very few high-census
contrasts; they do not provide an independently constrained neutral-growth
calibration and cannot establish that observed compression is caused by a
universal constraint. The independent neutral-growth comparison remains
deferred.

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
estimator; the descriptive log-variance compression survives approximate
partial-support proxy subtraction. CV contraction is reported descriptively
only: `_measurement_variance` corrects log variance, not absolute-scale or CV
variance, so no adjusted-CV survival claim is made. However full species-level precision is not
established for 14/18 high-census mask-species rows, multi-pair species have
unresolved between-assembly components, and a single sampled individual cannot
separate individual representativeness from species mean. The empirical
lower-census trend, clade/mass proxies, covariate diagnostics and PGLS/PIC
sensitivities are exploratory; the covariate model shows systematic negative
extrapolation residuals rather than compression removal, and no independent
demographic/mutation neutral-growth calibration or genetic map length is
available. The biological comparison therefore remains unresolved, not a claim
of compatibility with independently constrained neutral growth. The independent
neutral-growth comparison remains deferred. Stage 2 must fit a hierarchical
phylogenetic/demographic/mutation model with explicit reciprocal-direction and
assembly-pair covariance, individual sampling and an independent neutral-growth
calibration.

**Rejection reassessment and model-misspecification context.** The Stage 3
fitted cap was not identified because the flexible comparator allows a
contracting spread slope to absorb high-census compression, making k=0
near-optimal; adding that cap worsened GC-conserving loss in **29/30**
profiles. Programmatic re-computation from `stage4_predictions.tsv`
(`stage1_forecast_evidence.tsv`) qualifies the exploratory Stage 4
exceedances by forecast split: under the `nc_ge_1e7` continuing-growth census
holdout, **9/9** `Nc>=1e9` high-census taxa exceed total-median forecasts and
**5/5** `Nc>=1e10` taxa exceed GC-conserving q95 forecasts under both masks;
the legacy `nc_ge_1e6` holdout gives **8/9** total-median exceedances. These
are exploratory holdout-qualified diagnostics, not independent calibration. These facts directly constrain the distinction
between relative compression and parametric model misspecification and are
reported here alongside the descriptive anomaly; they do not reinstate the
rejected cap or share-slope correction.

**Revision 19 calibration and sensitivity details.** Genealogical calibration
rejects exact affine/proportional Ne derived from each mask's actual
`pi_total`, `pi_ch` or `pi_co` responses, handles exact duplicate rows safely
and rejects conflicting duplicates. Species-level genealogical rows use
species-specific `phi_break` (legacy range about 16.4-258.0) and species-
specific `G_break` separately from labeled group values; group phi break
remains 56.71/64.15.

**Revision 20 calibration-lineage safeguards.** Circularity checks now include
both per-mask and cross-mask median responses (`pi_total`, `pi_ch`, `pi_co`),
with exact and integer-rounded affine relations rejected. Structured provenance
also requires a `lineage_id` matching the tracked auditable independence
registry and explicitly excluding diversity responses; self-declared labels or
non-proportionality alone cannot establish independent calibration.

**Revision 21 chronology and lineage binding.** Complete Stage 4 forecast results
were obtained at 2026-12-26T19:55:42Z before the revision-20 design write at
19:55:48Z; the forecast evidence is therefore classified as a post-inspection
corrective analysis, not a prospective revision-20 test. Calibration lineage is
now bound to a row in the tracked independence registry containing a tracked
`artifact_path`, its `artifact_sha256`, and a canonical `estimate_sha256` over
the calibration species/values; the empty committed registry authorizes no
synthetic calibration and a supplied in-memory registry cannot bypass it.

**Revision 22 lineage value binding.** Calibration-specific columns are now
required and hashed explicitly: demography hashes `census_scale` and
`ancestry_scale`, genealogy hashes `genetic_map_length_M` and `Ne`, and
mutation hashes `mutation_rate`; missing columns fail rather than being
silently omitted. Checks exercise the actual lineage validator with matching
and changed calibration values, so changing Ne or demographic ancestry values
invalidates a previously matching registry row.

**Revision 23 canonical calibration observations.** Lineage hashing and metric
scoring now operate on the same canonical observation frame: demography ignores
unrelated note columns and filters only positive finite census/ancestry values,
mutation case-normalizes source labels before deduplication/scoring, and
genealogy canonicalizes source labels and values. Complete-evaluator tests with
valid matching registries verify that adding unrelated missing note values or
changing source-label case does not alter estimated slopes/SDs and decisions.

**Revision 24 canonical booleans and finite demographic values.** Independence
boolean flags are canonicalized (`true/1/yes` -> true; `false/0/no` -> false)
and all metadata used for deduplication/scoring are authenticated in lineage
hashes. Demographic inputs are filtered to finite positive census/ancestry
values, preventing LinAlgError on infinite inputs. Complete-evaluator regression
tests use heterogeneous mutation duplicates and verify that true->yes flag
changes and source-label case changes preserve lineage validity, SD and
decision; genealogy true->yes invariance and infinite demographic rejection are
also tested.

**Revision 25 individual-variance sensitivity and upper-edge depletion.**
A hierarchical sensitivity model treats individual deviation as unidentifiable
within the residual after genomic/technical measurement variance:
`Var_obs = Var_species_latent + Var_individual + Var_proxy`; it reports
latent species SD over an individual-SD grid and the maximum individual SD
before latent variance reaches zero (`stage1_individual_variance_sensitivity.tsv`),
without claiming an individual-effect estimate. To distinguish an upper-edge
restriction from relative compression caused by a rising mean with constant
absolute dispersion, `stage1_upper_edge_sensitivity.tsv` constructs an
additive-shift null preserving the observed high mean and lower-census absolute
SD; both masks satisfy upper-edge shortfall >=0.05, lower-tail elevation >=0.05
and range ratio <=0.95. Linked selection now rejects nonfinite metrics and
deduplicates exact observations; gBGC excludes infinite values before species
aggregation.

**Revision 26 sample-size-matched upper-edge calibration and infeasible
individual scenarios.** Revision 25 upper-edge group means/extrema/tail
diagnostics observed at 20:22:44Z preceded the 20:23:12Z protocol write and are
classified as inspected exploratory analyses. To separate scientific outcomes
from validation support, the additive-shift upper-edge/lower-tail test is now
calibrated against 200,000 sample-size-matched n=9 resamples from the lower
comparator (recentered to high mean, seed 42): the raw threshold criterion
passes in 76.9% legacy/78.4% current resamples and both observed tail
displacements or larger occur in 38.2%/22.1%, so
`calibrated_upper_edge_supported` is false and the criterion cannot establish
an upper-edge restriction. Individual-variance scenarios where proxy plus
individual variance exceeds observed variance (22/32) are marked infeasible with
NaN latent variance/SD rather than clipped to zero.

**Revision 27 discriminating upper-edge criterion and infeasible genealogy
flags.** Exact 200,000-resample results were observed at 20:27:38Z before the
20:28:00Z revision-26 design write and are classified as inspected exploratory
analyses. The calibrated upper-edge criterion no longer gates support on the
independent null criterion rate: support requires raw tail/range thresholds and
matched-null both-tail two-sided displacement probability <=0.05.
Perfectly concentrated high-census values are supported in the detection-power
test, while current data are not; numerical validation checks computation and
invariance rather than a predetermined negative outcome. Genealogical sensitivity
marks 161/576 rows (including 25/72 group scenarios) infeasible with NaN latent
variance/SD when predicted measurement variance exceeds observed variance.

**Revision 28 calibrated scalar upper-edge test and outcome-agnostic validation.**
Upper-edge support uses the scalar `T=min(shortfall,elevation)` against a
sample-size-matched null (B=200,000, seed 42): calibrated p=0.5465 legacy/
0.2534 current (threshold q95 0.3580/0.3543), so current calibrated support is
false for both masks. Independent validation (B=200,000, seed 20261226) gives
false-support rates 5.073%/4.9865% (seed 20261226) and paired-mask simultaneous 3.801%; perfect concentration
has power 1.0, and nondegenerate scale 0.5/0.25/0.1 tests give 61.8%/99.99%/100%
legacy and 55.5%/99.93%/100% current. Validation gates no longer require
negative covariate residuals, low interval coverage, or a negative scientific
upper-edge outcome; `upper_edge_supported` reports actual scientific support
(false) separately from `upper_edge_support_consistency` (true).

**Revision 29 paired-mask validation and outcome-agnostic checks.** The two
masks share the same lower-comparator species, so validation restores paired
resampling with shared species indices (seed 20261226), giving per-mask
false-support 5.073%/4.9865% and simultaneous 3.801%. The chronology is: the
original paired validation result was 3.808%; a temporary post-inspection
independent-seed change gave 0.245%; revision 29 restored species pairing to
yield 3.801% simultaneous (5.073%/4.9865% marginal). Checks now recompute
expected discrimination decisions from inputs and test positive and negative
cases rather than requiring every real criterion to fail, requiring a negative
finite-range/upper-edge outcome, or fixing interval coverage to 2/9; covariate
residual sign/magnitude assertions are likewise outcome-agnostic.

**Revision 30 outcome-agnostic finite-range validation.** The finite-range row
now requires evidence from every mask and reports `computed_criterion_met` when
its criteria pass (otherwise `computed_criterion_not_met`), independent of any
preferred scientific outcome. Validation no longer imposes negative scientific
requirements, and checks no longer require report text to assert all-negative
residuals or fixed 2/9 interval coverage. Paired calibration outputs are
reconciled exactly: marginal false-support 5.073% legacy/4.9865% current and
simultaneous 3.801% (seed 20261226).

**Revision 31 mask-keyed finite-range validation and source-table checks.**
Covariate residual fractions are keyed explicitly by mask; the finite-range
decision helper requires both masks, distinct upper-edge mask identities, and
returns `computed_criterion_met` iff its criteria pass. Checks independently
reconstruct the complete finite-range decision from source tables and test
positive, negative, duplicate-mask and missing-mask cases; fixed observed
scientific p-value assertions were removed. Paired calibration numbers are
reconciled throughout at 5.073%/4.9865% marginal and 3.801% simultaneous.

**Revision 32 independent discrimination and PIC verification.** Upper-edge
support requires explicit nonmissing Boolean support from each mask (NaN or
duplicate masks fail). Checks independently reconstruct the finite-range
decision from source tables, recompute the empirical scalar upper-edge
p-values and null thresholds directly from primary data (seed 42, B=200,000),
and verify every serialized mechanism criterion against tracked source
availability rather than calling the production decision helper. PIC slopes and
residual SDs are independently recomputed from exported phylogenetic contrasts;
fixed observed p-value and PIC-slope thresholds were removed from validation
checks, and calibration numbers are reconciled everywhere as 5.073%/4.9865%
marginal and 3.801% simultaneous.

**Revision 33 strict upper-edge Boolean validation and direction-agnostic PIC
checks.** A shared production helper enforces exactly two distinct required
masks and explicit nonmissing Boolean `passes_criterion` values in finite-range
and validation fields; NaN, duplicate-mask and integer support values fail.
Checks exercise these production helpers directly alongside independent
source-table reconstruction. PIC validation requires independently recomputed
contrast slopes and residual SDs but no positive-slope requirement; observed
slope signs are reported, not gates.

**Revision 34 independent R²/bootstrap checks and chronological clarity.**
Checks independently recompute census-only effective-count R² and both
fixed-trend and trend-refit bootstrap intervals from the primary data (with no
fixed R² range or required interval ordering). The chronology now distinguishes
the original paired validation result (3.808%) from the temporary post-
inspection independent-seed result (0.245%) and the restored paired calibration
(3.801% simultaneous; 5.073%/4.9865% marginal).

**Revision 35 outcome-agnostic bootstrap validation.** Production validation
no longer requires refitted bootstrap upper bounds to exceed fixed-trend upper
bounds; it checks structural presence, finiteness and ordered interval bounds
only. The report chronology consistently records original paired 3.808%,
temporary independent-seed 0.245%, and restored paired 3.801%.

**Revision 36 unavailable upper-edge calibrations and finite bootstrap bounds.**
If the shifted null maximum/minimum/range is nonpositive or nonfinite, the
upper-edge row is marked `calibration_valid=false` and
`calibration_status=unavailable`, with NaN p-value/threshold, support false,
and rejection by both consistency and finite-range helpers; tiny p-values from
NaN comparisons can no longer create positive support. Production bootstrap
validation now requires all interval bounds explicitly finite (not merely
nonmissing), and checks verify positive-infinity substitutions fail.

**Revision 37 complete bootstrap bounds and pre-run manifest integrity.**
Bootstrap validation now requires both refit and raw variance-ratio CI columns
present, explicitly finite, positive and ordered low<=high; missing, infinite
or reversed raw bounds fail. The required-window manifest is validated before
analysis: any missing required file raises an error before tasks run, and the
discovered mapped inventory is compared to the tracked manifest before any
write, so missing inputs cannot silently redefine it.

**Revision 38 positive bootstrap bounds, pre-write manifest check and block-deletion
reconciliation.** All raw, refitted and fixed-trend bootstrap CI bounds must be
strictly positive and ordered; zero/negative bounds fail. Required-window
manifest comparison now occurs before writing species, pair, direction and
manifest output files, so any mismatch aborts with no output overwrite. An
preliminary 1.09% statement about 10 Mb fixed-mask directional block deletions
is validated for the five-taxon `Nc>=1e10` cohort, whose maxima are 1.0885%
legacy and 0.9015% current (`stage1_block_deletion_cohorts.tsv`). The broader
nine-taxon `Nc>=1e9` cohort reaches 1.3962% legacy and 1.3437% current, with
the maximum at Atlantic mackerel; these cohort-specific values are reconciled
rather than one superseding the other.

**Revision 39 cohort-specific block-deletion reconciliation and narrowed CV
claim.** Fixed-mask 10 Mb block-deletion maxima are reported separately for
`Nc>=1e10` (five taxa: 1.0885% legacy/0.9015% current, matching the rounded
1.09% preliminary claim) and `Nc>=1e9` (nine taxa: 1.3962%/1.3437%, Atlantic
mackerel) in `stage1_block_deletion_cohorts.tsv` and checks. The measurement
proxy corrects log10 variance only; CV contraction is descriptive raw evidence
and no adjusted-CV survival claim is made.

**Revision 40 neutral-growth recombination/demography sensitivity and
chronology correction.** Cohort-specific deletion results were obtained at
21:34:57Z before the revision-39 design write at 21:35:26Z and are classified
as an inspected corrective calculation; the active design field now records
both cohorts (Nc>=1e10: 1.0885%/0.9015%; Nc>=1e9: 1.3962%/1.3437%) without
superseding the narrower 1.09% finding. Revision 40 introduced the executable
model-relative neutral-growth sensitivity grid (`stage1_census_neutral_null.tsv`,
2,160 combinations); revision 41 corrects its probability calibration and
physical validity bound as follows.

**Revision 41 conditional neutral-growth probability and physical G validity.**
Quadrature SD combination and the census-conditional noncentral chi-square
probability are frozen in both design and execution. For x=log10(Nc),
y=log10(pi), df=n-1 and scale=sigma_mu^2+valid_genomic_var, the observed
statistic is df*Var(y)/scale and the noncentrality is
alpha^2*sum((x-mean(x))^2)/scale; the lower-tail probability is
p=ncx2.cdf(statistic, df, noncentrality). For the current `Nc>=1e9` cohort at
alpha=0.1 and sigma_mu=0.05 this gives p=0.02298 (legacy 0.06089), rather than
the central-chi-square 0.228/0.295; compatibility at alpha=0.05 is 15%/20%
current and 25%/30% legacy for `Nc>=1e9`/`Nc>=1e10`. Each grid cell computes
G=1+4*Ne*M per high-census species and requires G<=aligned bases; species-grid
exceedances are 70.8% (`Nc>=1e9`) and 91.9% (`Nc>=1e10`), and no complete grid
scenario passes that bound. Consequently `genomic_precision_valid` is false
throughout, genomic precision is undefined and not established, and no genomic
SD is claimed. Demographic, mutation and Ne/Nc multipliers remain arbitrary
scenario assumptions; the independent calibration registry is empty and no
independent empirical mutation/demography calibration or genetic map length is
available. The independent neutral-growth comparison remains deferred and
unresolved, not claimed compatible.


**Revision 42 independent publication-calibrated neutral-growth comparison.**
The calibration registry is populated from tracked `stage1_neutral_calibration.tsv`
with audited lineage hashes: published clade per-generation mutation means and
95% CIs (Bergeron et al. 2023, DOI:10.1038/s41586-023-05752-y), published
recombination map means (1.99 cM/Mb birds, 1.60 cM/Mb teleost), and published
Ne/Nc points (0.1 general empirical range, 0.001 for highly fecund marine
fish, and 1e-6 for reported tiny marine-fish estimates). The grid no longer uses arbitrary 0.1/1/10 demographic multipliers:
`demography_scale` is fixed at 1, while `Ne_over_Nc` and recombination are
calibrated values, and mutation log-SD is derived from the published CI widths
plus the reported 40-fold across-vertebrate range. Genomic precision uses the
physical bound `G_eff=min(1+4*Ne*M, aligned_bp)`; raw G exceeds aligned bases
in 0--100% of species within calibrated scenarios (mean 51.9% for `Nc>=1e9`;
66.7% for `Nc>=1e10`) and the excess is capped rather than substituted by zero.
The bounded predicted genomic log10 SD is 1.5e-5--1.16e-3. Conditional
noncentral chi-square probabilities now vary with calibrated recombination and
Ne/Nc as well as census elasticity and mutation SD: compatible-cell fractions
at p>=0.05 are 13.3% (`Nc>=1e9`) and 26.7% (`Nc>=1e10`) current, and 26.7% at
both thresholds legacy. The deterministic zero-scale rule is p=1 when predicted
dispersion <= observed dispersion and 0 otherwise, verified by synthetic tests.
This provides a model-relative post-inspection sensitivity using published
clade proxies; it does not establish independent neutral compatibility, a
universal ceiling or a mechanism, and the independent species-specific
comparison remains deferred.


**Revision 43 species-level mutation calibration and audit chronology correction.**
Revision 42 is reclassified in provenance as a post-inspection corrective
analysis: calibration results were inspected at 22:04:17Z before the recorded
22:04:47Z design write; validation failed at 22:05:47Z and the 1e-6 Ne/Nc
scenario was added at 22:05:56Z outside the v42 design. Revision 43 is likewise
explicitly post-inspection, not claimed as a prospective or confirmatory freeze.
Mutation calibration now uses tracked species-level bird/fish rates from the
PLOS Biology supplementary dataset (`stage1_neutral_mutation_species.tsv`,
DOI:10.1371/journal.pbio.3003799): clade geometric mean rates are used to
transform the response as z=log10(pi)-log10(mu_clade), and between-species
log10 mutation SDs (bird 0.0697, fish 0.1774, combined 0.1736) replace the
invalid conversion of clade-mean confidence intervals or the 40-fold range into
an SD. The grid includes Ne/Nc 0.1, 0.001 and 1e-6; raw G exceeds aligned bases
in 66.7% of cells (240/360) and is physically capped at aligned bases, with
genomic precision bounded at 1.5e-5--1.16e-3 log10 SD. All row probabilities and
classifications were independently recomputed in checks (noncentral chi-square
and zero-rule branch), covering capped and uncapped G; model-relative
compatibility fractions are 40.0%/26.7% current and 40.0%/40.0% legacy for
Nc>=1e9/Nc>=1e10. Recombination and Ne/Nc remain published clade proxies rather
than species-specific high-census calibration; population histories and
phylogenetic covariance are explicitly omitted from the compatibility
calculation. This revision does not establish a universal ceiling or independent
neutral compatibility; the independent neutral-growth comparison remains
deferred and unresolved.


**Revision 44 census-proxy neutral null (user-directed).** The previous
free-Ne/clade-proxy neutral grid is superseded and removed from the reported
null. The new null is explicit: **Ne = Nc** (census size is used as the best
available, assumed-unbiased proxy for effective size) with published clade
mutation rates `mu`. The primary prediction is the finite-allele neutral
equilibrium `pi = theta/(1+theta)` with `theta = 4*Nc*mu`; the low-diversity
approximation `pi = 4*Nc*mu` is reported only as a secondary diagnostic and is
invalid at the enormous theta values of high-census taxa (finite predicted
median 0.9974 for Nc>=1e9 and 0.999925 for Nc>=1e10). Required mutation rate is
`mu_required = pi/(4*Nc*(1-pi))`; required effective size is
`Ne_required = pi/(4*mu*(1-pi))`; the implied census overestimate is
`Nc/Ne_required`.

Across all calibrated species the null is rejected by a large margin:
254 legacy and 253 current species have mutation calibration (2 amphibians
lack a clade mean), and required mutation is below published mutation for
92.1%/91.3%. For the 9 high-census species per mask (`Nc>=1e9`), required
mutation spans 4.30e-16--1.77e-12 legacy and 4.18e-16--1.84e-12 current
(medians 9.29e-14/1.00e-13), while published clade mutation rates are
~5.9e-9/3.3e-9: published/required ratios are 2.4e3--3.5e4-fold at minimum
and median 3.50e4/3.24e4. Required mutation falls with census with log10 slope
-0.940/-0.941, a 4,112/4,415-fold drop across the ~8,000-fold census span. For
`Nc>=1e10` (n=5), required mutation spans 4.30e-16--9.29e-14 legacy and
4.18e-16--1.00e-13 current (medians 2.07e-15/2.29e-15), published/required
ratios median 1.57e6/1.42e6 (minimum 3.5e4/3.2e4), slope -0.944/-0.958, and
the implied census overestimate is median 1.57e6/1.42e6. Required Ne/Nc is
median 2.86e-5/3.08e-5 for `Nc>=1e9` and 6.36e-7/7.04e-7 for `Nc>=1e10`; only
2/9 high-census species have archived census intervals and applying their
endpoint range changes required mutation by median factor 1.907, far short of
the orders-of-magnitude gap.

Under this null, rejecting requires either mutation rate to fall by thousands
of times and decrease approximately as 1/Nc, or census size to overestimate
effective size in a similarly census-dependent way. This rejects the
census-proxy neutral equilibrium null; it does not prove Ne=Nc is true, prove a
universal biological ceiling, or identify a mechanism. Demographic effective-size
decoupling, linked selection/genetic drift, and mutation-rate feedback remain
open and require independent data.


**Revision 45 corrected symmetric four-nucleotide prediction and level/concentration separation.**
Revision 44's `theta/(1+theta)` expression is the infinite-alleles result, not a
finite-allele prediction. Revision 45 uses the symmetric four-nucleotide
equilibrium **H = theta/(1+4*theta/3)** with `theta = 4*Nc*mu` as the primary
prediction; the infinite-alleles expression is retained only as a labelled
historical diagnostic, and the low-diversity approximation is flagged invalid
at high theta. Required mutation is `mu_required = pi/(4*Nc*(1 - 4*pi/3))` and
required effective size is `pi/(4*mu*(1 - 4*pi/3))`. The mutation species table
is deduplicated to 12 species (7 birds, 5 fish; duplicate zebra-finch
observations combined geometrically), and checks reconstruct the clade and
combined means/SDs from those observations. Provenance records the v44
chronology explicitly: results inspected 23:10:44Z before the 23:10:55Z design
write, initial validation failed, and validation conditions were changed
afterward; revision 44 is classified as post-inspection. Revision 45 was
frozen at 23:15:45Z before corrected execution.

Under the corrected census-proxy null, high-census `Nc>=1e9` (n=9 per mask)
required mutation spans 4.32e-16--1.77e-12 legacy and 4.20e-16--1.85e-12
current (medians 9.33e-14/1.01e-13), with published/required ratios median
3.49e4/3.23e4 (minimum 2.39e3/2.33e3), slopes versus log10 Nc of
-0.940/-0.941, and 4,102/4,405-fold required-mutation decline across the census
range. Required Ne/Nc median is 2.87e-5/3.10e-5; implied census-overestimate
factor median 3.49e4/3.23e4. For `Nc>=1e10` (n=5), required mutation medians
are 2.07e-15/2.30e-15, published/required median 1.57e6/1.42e6 (minimum
3.49e4/3.23e4), slopes -0.944/-0.958, and implied census-overestimate median
1.57e6/1.42e6. Only 2/9 high species have archived census intervals; endpoint
substitution changes required mutation by median factor 1.907.

**Levels versus concentration.** The census-proxy null predicts high-census
median diversity 0.74854 (`Nc>=1e9`) and 0.74996 (`Nc>=1e10`), far above
observed 0.00920/0.01086 (legacy) and 0.009999/0.01172 (current). Its predicted
high-census log10 diversity SD is only 0.00630 (`Nc>=1e9`) and 0.00036
(`Nc>=1e10`), whereas observed SD is 0.1329/0.1252 (`Nc>=1e9`) and
0.0988/0.0804 (`Nc>=1e10`). The null therefore fails the diversity **levels**
massively, but it does not itself establish unusually tight **concentration**
relative to its own prediction; the empirical concentration remains a separate
finding from the lower-census comparison and forecasts. The census-proxy null
is rejected unless mutation rate declines by orders of magnitude approximately
as 1/Nc or census overestimates effective size in a matching census-dependent
way. This does not assert Ne=Nc is true, prove a universal ceiling, or identify
a mechanism.

## 8. Validation, reproducibility and claim boundaries

`analysis/plateau_effective_sampling_checks.py` passes: every required mapped
window file is verified (529 legacy and 527 current), with the documented
1,045-file upstream legacy override and the working 1,053-entry (1,045 symlinks
plus 8 local files) directory both supported and dependency/staging
instructions in the README; all 20 concentration groups recompute; 511 primary
rows reconstruct within `4.95e-12`; core-sum consistency `3.47e-18`; two
independent block-jackknife algebra paths agree to `1.06e-21`; every finite
`B_eff` is positive and `<= n_core_windows_used`; no insufficient-support
direction has a finite `B_eff`; all 22 supported high-census directions were
independently recomputed at 5/10/20 Mb with positive HAC variance/DEFF/`B_eff`
and no negative design effect; the weighted Bartlett kernel PSD check passes
for all 22 (minimum largest-sequence eigenvalue `2.96e-12`); fixed-mask and
reclassified-mask block jackknife sensitivity reproduces the Scomber scombrus
values (`7.57% -> 24.23%` legacy, `7.00% -> 13.98%` current); all 20
measurement rows including `[1e10,inf)` are present with pair/direction/within
components; all 156 current-mask complete cases differ from legacy covariates
and match the current summary; all 12 precision-scaling rows use the corrected
current covariates (verified by independent OLS); pair-level between-pair
variance and within-pair direction components recompute for every multi-pair
species; PGLS response-residual summaries and PIC slopes are verified invariant
to reversed input row order; PIC outputs use named vectors matched to tree tip
order and cover all nine high-census taxa; residual bootstrap intervals are
trend-refit (fixed-trend reference columns retained); covariate high-residual
diagnostic columns verify 9/9 negative residuals and census-explained residual
variance; clade-matched, census-source and 89-interval endpoint sensitivities
and model-relative required-compensation rows recompute independently; the
protocol provenance file records post-inspection v6 corrective analyses, the
documented 19:03:47 UTC revision-10 inspected calculation, and the prospective
v7/v8/v9/v11/v12/v13 freezes; parsed-table discrimination checks with in-memory
negative tests (rotated species–pair labels, duplicated within-species mutation
rows, identical recombination metrics, eight-of-nine opposite recombination
contrasts, proportional ancestry slope, exposure-share correlation `+1`
without passenger evidence, and positive map/Ne whose predicted variance
exceeds observed), unique-species individual linkage, direct-exposure-only
gBGC logic, and override-aware raw window recomputation are verified; decomposed species-level genomic/technical
genealogical bounds (technical fractions `0.893`/`0.880`, phi break-evens
`56.71`/`64.15`, effective-units G break-evens `3.46`/`3.06`), mutation-ancestry
compensation bounds with distinct comparator IDs (including source T-SD fraction
`0.619`/`0.649`), clade counts/reweighting, interval coverage (`2/9`) and
data-evaluated tracked-input discrimination criteria recompute independently;
and rejection-scope classifications are populated. The
independent neutral-growth comparison remains deferred and no claim of
genealogical replication, required biological compensation or mechanism
discrimination is made. Earlier raw Toeplitz spatial covariance, disabled
assertions, zero-core count error, legacy-covariate current frame, unnamed PIC
vectors, order-dependent normalized PGLS residuals, fixed-trend bootstrap
intervals, compressed covariate interpretation and lower-bound wording are
retired.

Run:

```sh
python3 analysis/plateau_effective_sampling.py
python3 analysis/plateau_effective_sampling_checks.py
```

Frozen protocol: `analysis/plateau_effective_sampling/stage1_design.json`
(revision 45; superseded v1-v44 retained; provenance in
`stage1_protocol_provenance.json`). Outputs and README (including input-staging
and dependency instructions) are under
`analysis/plateau_effective_sampling/`; the phylogenetic helper is
`analysis/plateau_effective_phylogeny.R`; discovery note:
`.pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-1.md`. No
manuscript, supplement, release tag or public deposit was modified.
