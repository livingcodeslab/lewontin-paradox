# Unit `methods`

Starts at `'= Methods'`; ends before `'= Funding, acknowledgments, contributions'`. Prose target: **950** words.
Current prose words: **3141**.

## Unit-specific notes

This is the big cut: roughly 3,140 prose words to a target of about 950. Keep sample definitions, the one-individual interpretation of the assemblies, how the aligned core was identified, the two alignment filters, census sources, which fits used which observations and weights, tract assumptions, the phase null, preregistration status, reproducibility pointers, and model scope. Consolidate detail that already exists in the supplement; point readers to the relevant supplementary section instead of duplicating it. Do not append new duplicate descriptions. Numbers that belong to a cut methodological detail may be omitted only when that detail is preserved in the supplement: record every omitted detail/number in candidate_report.md so the orchestrator can verify the supplement contains it. Never alter or contradict a number or scope statement. Keep concise mention of data/code availability and the Lean formalization scope. Do not edit the preregistration paragraph's history.

## Original excerpt (frozen base `9680e1a`)

```typst
= Methods

== Notation

Three effective-size quantities are used. $N_e = pi \/ (4 mu)$ uses total
within-individual heterozygosity and $mu = 10^(-8)$. $N_(e,c o)$ uses the
GC-conserving component, $pi_(c o) = (n_(A T) + n_(C G)) \/ n_"aligned"$
and, unless stated otherwise, $mu_(c o) = 10^(-8)$. $N_(e,c o r e)$ is the
same construction on the orthologous-core compartment. None is an
independent demographic calibration; the last two are proxies chosen
because a single-site conversion bias cannot directly change those
classes. Under tract coupling they can inherit genealogical effects.

The model's $pi_(W/S) = E[2f(1-f)]$ is heterozygosity at a W/S site.
The survey's $pi_(c h)$ is GC-changing mismatches per aligned core
column. When mutation and conversion rates are expressed per aligned
base, averaging $2f(1-f)$ over columns gives the same mismatch-density
units. The observed GC-changing *share of diversity* is not a W/S-site
density and is not used to make that conversion. Every figure states
whether its horizontal axis is census size or an effective-size proxy.

== Within-individual diversity from paired assemblies

We estimated heterozygosity from pairs of assemblies assigned to the
same individual. The alignment team selected pairs using project,
species and haplotype records. Of 528 candidate
pairs, 493 had matching specimen identifiers (ToLIDs) in the two
assembly names. The other 35 lacked a comparable identifier in at least
one name. The pairing procedure did not compare BioSample identifiers.
Supplementary Methods report a sensitivity analysis for these assignments.

The team aligned each ordered pair separately with FastGA (`5671357`) at default
settings, using `-pafx` to report matches and mismatches in the CIGAR
string and no soft-masking. We used the unfiltered alignments in
pairwise mapping format (PAF) for two analyses. For the census
comparison (Figures 1 and 3), we ran SweepGA (`018e4ce`)
with `--num-mappings 1:1` and otherwise default settings. We repeated
the filter with SweepGA 0.2.0 (`59ecb30`). After normalizing chain
labels and record order, the two runs agreed on all 1,053 input
directions (Supplementary Table S17). For the tract
analyses (Figures 4 and 5), we retained alignments in decreasing order
of score, skipping any that overlapped a retained interval on either
assembly. We rebuilt windows and masks for this set. Neither analysis
used the producer’s separately filtered SweepGA files.

Of 1,056 directions in the producer inventory, 1,053 were present in
our input for 527 pairs. We could read 1,050 directions for the tract
analysis (523 reciprocal and four single-direction pairs). Among
reciprocal pairs the median absolute difference in SNV estimates
divided by their mean was 2.92% (Supplementary Fig. S7). Median
target coverage was 69.7%.

We counted substitutions from the alignment CIGAR strings and
excluded runs of at least 20 consecutive mismatches from both the
mismatch count and its denominator. The pair-level SNV estimate
averages the available directions (`analysis/vgp500_pi.py`); the tract
statistics weight directions by eligible focal sites. Comparisons
flagged for potential duplication, uncertain sample identity or
direction disagreement were separated.

The frozen tables group the 527 pairs under 515 survey labels.
Of these, 503 were assigned to vertebrates, 11 to non-vertebrates and
one was unclassified at analysis time. The primary table retained 463
labels after triage. Of 279 with census estimates, 275 also had legacy
compartment estimates.
Four named census-bearing species lacking those estimates are recovered
in current-PAF windows and retained as an alignment sensitivity, not
silently added to the legacy core tables. The 275 fitted observations
include named subspecies as separate assembly entries. Primary and
alternate paths provide local phase, but collapse, polishing and
misassembly can create or obscure differences @rhie2021. In
particular, _Canis lupus_ and _C. l. baileyi_ share the display label
"Canis lupus" but have distinct alignments and tree tips; full species
labels distinguish the two core estimates. Leave-one-out
removes one full entry at a time, and a shared census estimate is not
treated as a shared assembly.

== Classifying alignment windows

Every 1 Mb window of every direction is
classified, species-relative, into orthologous core (density at or below
2× the species' median), fast fringe (density above that and transition
fraction within 0.05 of the species' low-density baseline), or high divergence (dense and transversion-heavy, labelled
`junk` in the tables); 100 kb windows are computed as the
scale check and agree. Per species: compartment fractions of aligned
sequence, per-compartment $pi$, transition fraction, and class ratio;
per-compartment $N_e$ is derived from core GC-conserving $pi$. Code:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/two_compartment.R")[analysis/two\_compartment.R];
per-species table:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv")[two\_compartment\_1mb.tsv].
This partition supersedes the pre-registered flag-and-exclude
primary/sensitivity rule (amendment A4, cited below): the compartments
are the report, not an exclusion device.

== Upper-edge and W/S fits

The curve in @fig_pi_vs_nc uses the 275-row primary figure table and
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$ with $mu = 10^(-8)$. For a grid of
$u delta$, $A = mu \/ (u delta)$ is estimated by the 99th-percentile
weighted quantile loss with weights $log_(10) N_c$. The fit gives
its asymptote $A = 0.0149729$ and $u delta = 6.68 times 10^(-7)$; the
latter is only a descriptive bend parameter, not an independent molecular conversion
estimate. Its half-height is $x = A \/ (4 mu) = 374,322$. The W/S fit in
Supplementary Fig. S29 uses the same quantile and weights on $pi_(c h)$ and
gives $u delta = 8.21 times 10^(-7)$ and a 1.22% upper scale. The
legacy empirical reference $L = 0.0165$ is the census-bearing maximum
plus a margin, not a fitted limit. Fits and loss functions:
`analysis/fig01_plateau.R`, `analysis/ceiling_quantile_fit.py`; outputs
`results/vgp500/v1/swdef_audit/fig01_curve.tsv` and
`ceiling_quantile_fit.tsv`.

The free conditional-quantile regressions have an intercept and no
asymptote. They use equal observation weights and the full species label
as the leave-one-out key. Half-decade bins have at least four species
and are weighted by bin size. The survey series uses core estimates
for flagged entries and whole-alignment estimates for the remaining
entries with compartment data. Four entries without those data retain
their original SNV estimates. We report the screened core series separately. Census-threshold
slopes, matched-alignment fits and the proxy-crossover calculation are
implemented in `analysis/edge_sensitivity.py`, with outputs in
`results/vgp500/v1/swdef_audit/edge_sensitivity/`. The 99th-percentile
leave-one-out range is a sensitivity interval, not a sampling-confidence
interval.

== Conversion-rate parameterization

The two conversion-rate estimates have different ascertainment and
denominators. #cite(<halldorsson2016>, form: "prose") report 7.0 SNP
noncrossover conversions per megabase per generation in an Icelandic
pedigree set, which is $7.0 times 10^(-6)$ per base per generation;
#cite(<narasimhan2017>, form: "prose") report $8.75 times 10^(-6)$ from
autozygous segments in
exome-sequence data. They are endpoint sensitivities, not a confidence
interval or two measurements of one genome-wide rate. Likewise, the GC transmission
fraction is measured per informative conversion event; the model's
$delta$ is that fraction minus $1/2$. The analysis takes $u$ to be
coverage of a W/S heterozygote per generation on the same event
ascertainment, so $d = u delta$ has no additional diploidy factor.
Coverage and conditional bias are assumed to combine over the sampled
contexts; sex-, age-, sequence- and tract-length-dependent bias would
require a weighted model rather than the single product. A converted
marker is an observed non-Mendelian allele in one tract, a gamete is one
of the four products of a meiosis, and a meiosis includes all four.
Here $d$ is an excess per W/S heterozygote per generation; a marker
fraction or a per-meiosis count must first be put on that coverage and
time unit.

The mutation input is a scale, not a direct estimate for every clade.
The autozygous-segment study estimates total coding mutation per base
per generation; the GC-to-AT component and the $10^(-8)$ value used here
are a scenario normalization. Empirical observation and model
normalization are therefore kept separate throughout.

== Stratified ceiling test

The total-diversity census regression (Supplementary Table S20) uses core $pi_"total"$
from the committed figure table
(`results/vgp500/v1/swdef_audit/figure_data_species.tsv`), with
independent contrasts on the official VGP tree
(`analysis/pgls_census_core.R`). The stratified tests use the same
species table and tree, with $pi_"ch"$ and $pi_"co"$ taken from the
orthologous-core compartment rather than from whole-genome class counts.
The screened fits use 192 species; the $N_c > 10^7$ subsets use 82.
For the proxy $N_(e,c o) = pi_(c o) \/ (4mu_(c o))$, both the central
crossover $1\/(4u delta)$ and the fitted-W/S crossover are reported. The
multiplier is arbitrary: with $mu_(c o) = 10^(-8)$ no screened entry
exceeds either, while $2 times 10^(-9)$ gives 30 and 9 crossings,
respectively. `analysis/edge_sensitivity.py` computes the maximum from
the same scenario rather than a different diversity column.
`analysis/ws_stratified_core.R` writes
`results/vgp500/v1/pgls/ws_stratified_core_results.tsv`,
`ws_stratified_core_ne_axis.tsv` and the high-census
`ws_core_high_census_sensitivity.tsv`. The earlier whole-genome regression is
a sensitivity analysis, not the core estimator; its inputs and outputs
are retained in Supplementary Methods.

== Tract-sharing opportunity

We calculated tract opportunity directly from the exact one-to-one
alignments and assemblies (`analysis/vc_count_tract.c`). We accepted
each directional histogram only
if its `matches`, `mismatches` and `target_cols` reproduce the corresponding
`.complete.json` counts. Within each query contig, sites are sorted in
query-forward coordinates. For every GC-conserving heterozygote, the
pass finds the nearest GC-changing heterozygote on each side and
accumulates the joint $(a,b)$ distance histogram: 24 logarithmic bins
(four per decade) plus an edge bin, with one-sided and no-neighbour
sites retained. For the core-restricted calculation, a 1 Mb window census
is regenerated from the same PAFs (`analysis/run_tract_windows.sh`) and
classified with the compartment rule (`analysis/core_mask.py`); only
core focal sites and core neighbours enter the second histogram. The
classifier reproduces the legacy compartment metrics on the legacy
windows; masks for the tract calculation use the current PAFs, and the
difference is quantified in Supplementary Methods. A mixed-strand,
shuffled-record, two-contig synthetic alignment with a full-core mask is
the regression test (`analysis/test_vc_count_tract.sh`), and a
contiguity check rejects query contigs that reappear after another
contig.

For a tract-length distribution $L$, let
$K(d) = E[(L-d)_+] slash E[L]$, the probability that a tract covering a
focal site also covers a second site $d$ bp away, and write
$x_+ = max(x,0)$. If the nearest GC-changing neighbours of a
GC-conserving site are at distances $a$ and $b$ on opposite sides, the
probability that a covering tract carries at least one of them is
$q_"any" (a,b) = K(a) + K(b) - K(a+b)$; the last term removes tracts
that cover both. If a tract covers both flanks, it includes their full
separation, so the intersection is $q_"both" (a,b) = K(a+b)$. For an
absent flank the corresponding $K$ terms vanish. The two-sided statistic
misses multiple W/S differences on one side and is therefore a lower
bound on modeled tracts with at least two W/S differences. Both
statistics are model-based estimates from binned distances. The
histogram is joint, so any tract model can be applied without re-reading
the alignments (`analysis/tract_opportunity.R`). We use the two-component human
noncrossover fit of #cite(<masaki2025>, form: "prose"): geometric
components with
means 16.9 and 724.7 bp and long-component event fraction 0.00525. Its
exact kernel is $K(d) = [sum_j f_j m_j (1 - 1 slash m_j)^d] slash
[sum_j f_j m_j]$. Sensitivities use the short component alone, a
mean-matched single component, and a 2% long-component fraction. The
per-species statistic is the conserving-site-weighted mean of
$q(a,b)$; directions and then pairs are pooled by the same weights. The frozen taxon label `?` corresponds to
_Callospermophilus lateralis_ in the producer inventory. We color this
entry as a mammal in Figures 3 and S21 and retain the original analysis
groups. One of 515 entries lacks classifiable core windows.
For the random-spacing reference, replace the observed nearest-neighbor
distances by independent exponentials at rate $rho$ equal to the
whole-genome or core GC-changing heterozygosity, matching the statistic
under comparison. For geometric components with event weights $f_j$,
means $m_j$, $lambda_j = -log(1 - 1 \/ m_j)$ and length-biased weights
$w_j = f_j m_j \/ sum_k f_k m_k$, define
$z_j = rho \/ (rho + lambda_j)$. Then
$q_"any"^0 = sum_j w_j (2 z_j - z_j^2)$ and
$q_"both"^0 = sum_j w_j z_j^2$. The squared term is averaged within
mixture components because both flanks belong to one tract. This is a
descriptive Poisson benchmark, not a fitted model. No parameter of the
plateau fit enters either calculation. Conservative and permissive
integer bin-edge assignments, and alternative human tract-length
mixtures, are sensitivity analyses, not confidence intervals.

== Directional exposure and local phase

We reused the one-to-one PAFs and core masks. Let $s_j$ be $+1$ for
a W/S difference with G/C on the query, $-1$ for G/C on the target,
and zero for a GC-conserving site. For focal W/S sites set $a_i=-s_i$
to orient the contrast to W. At GC-conserving sites set $a_i=1$ to
orient to the query. The contrast over a tract $T$ is
$ D_i(T) = a_i sum_(j in T) s_j. $
We average the sign of this contrast or, for the bounded sensitivity,
$D_i(T) \/ (1+|D_i(T)|)$ over eligible tracts covering $i$. For the
linear response we compute
$ B_i^"lin" = a_i sum_(j in "run"(i)) s_j K(|x_i-x_j|). $
This sum includes the focal position and all callable differences in
the same contiguous run. It omits unseen sequence outside that run
without rejecting kernel mass that extends beyond the run.
The 5- and 20-kb margin analyses assess sensitivity to this truncation.
For the sign and saturated responses, the full tract must lie in one
contiguous, unmasked, ungapped core run of one record. Missing or
ambiguous sequence, indels, non-core windows and record boundaries
break a run.

For the sign and bounded responses we attempt 16 draws per component
per site. A complete site has at least two accepted draws in each
component of positive weight. We combine component means using
the length-biased weights $f_j m_j \/ E[L]$. Their mean square is
estimated from cross-products between distinct draws, avoiding the
upward bias of squaring a one-draw mean. Per-site $|B_i|$ histograms
remain finite-draw estimates and are described separately from the
mean-square statistic. A fixed-site comparison of first-16 and all-64
draws on 15 parent-labelled entries preserves the signs of the W/S
mean-square and reversal contrasts for the sign response. Two C/G sign-mean-square
contrasts change sign (Supplementary). This stability does not remove
the threshold uncertainty of an individual near-zero $B_i$. The direct
linear response needs no sampling and is evaluated on all callable
positions and, for like-for-like comparison, on the same complete sites
as the sign response.

For reinforcement, the focal W contribution is removed from the linear
response and orientation is reversed toward the S-bearing homolog:
$R_i^"obs" = -1-B_i^"lin"$, $R_i^"null" = -1-(B_i^"lin")^"null"$, and
$Delta_i^R = R_i^"obs"-R_i^"null"$. A positive value means that the
surrounding sequence carries more weighted GC contrast on the
S-bearing homolog than expected under the conditional null. The same
calculation uses complete-site responses and all four tract models.
The entry estimate is the sum of $Delta_i^R$ divided by the number of
eligible W/S observations in that entry. Medians and quartiles summarize
these entry estimates with equal weight. For reinforcement we use
1,000 bootstrap replicates. Each replicate uses
the raw observed and null block sums and resamples the same 5-Mb
blocks within assembly pair and alignment direction. Null-block-size,
edge-margin, clade and retention sensitivities are in the Supplement.
Source and tests: `analysis/phase2/reinforcement.py`,
`reinforcement_bootstrap.py`, and `test_reinforcement.py`.

Four tract models are retained: human two-component, short-only,
long-shift and mean-only. The 125-entry estimate uses the
maternal/paternal and haplotype 1/2 classes only. The 302
pseudohaplotype and 100 other pairs are separate assembly classes and
are not pooled into it; both flagship species belong to the
pseudohaplotype class. Across categories, attempt-weighted retention
is 77% for the 16.9-bp component, 16% for the 724.7-bp component and
74% for the 20.6-bp component. Complete two-draw site fractions are
consequently model-dependent. The median human-model complete fraction
is 46% for GC-conserving variants and 53% for W/S variants; ranges
across entries are 7--77% and 9--81%. Censoring is part of the estimand,
and inferred components are never silently reweighted after selection.

The local-null model permutes the signs of W/S differences within blocks
of 20 consecutive W/S variants inside 5-Mb genomic blocks. It preserves
W/S positions, variant density, regional GC counts and the focal
genotype, while destroying phase order at that scale. A separate
independent fair-swap reference is retained for the earlier pair-sign
summary. The conditional exchange returns the original focal label to
its destination, including when the exchanged signs are equal.
Null-block sizes 5, 20 and 100 give the same qualitative contrasts on
the 15-entry pilot. For the other exposure summaries we resample 5-Mb blocks
within each assembly pair and alignment direction (200 replicates);
reciprocal directions are not treated as independent biological blocks.
We report entry-direction intervals and a conservative concordance
count: every available direction for a pair must exclude zero with
the same sign. This is genomic-block uncertainty, not population,
phylogenetic or assembly-class uncertainty. Source, tests and exact
commands: `analysis/phase2/README.md`. Compact outputs:
`results/vgp500/v1/phase2_pilot/hap125/phase2_entries.tsv`,
`phase2_response_summary.tsv`, `phase2_retention.tsv`,
`phase2_bootstrap.tsv`, `phase2_bootstrap_summary.tsv`,
`null_block_sensitivity.tsv`,
`convergence64_parents/phase2_convergence_summary.tsv`, and the
`reinforcement/` directory.

== Census-axis substitution fit

With $N_e := N_c$, the
single-site interpolation gives the one-parameter W/S curve
$H(N_c) = 4 N_c mu \/ (1 + 4 N_c u delta)$ at $mu = 10^(-8)$. For a
chosen set of species, a one-sided fit requires $pi_(c h,i) <=
H(N_(c,i))$ for every species; because $H$ decreases in $u delta$, the
tightest such curve has the largest admissible value,

$ u delta <= mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)) quad "for every" i, $

and the optimum is the minimum right-hand side over the set. The
all-census fit is infeasible: 33 species (20 screened) have
$pi_(c h) > 4 N_c mu$, so no positive $u delta$ exists. These are taxa
with small current census but substantial long-term effective size:
low-$N_c$ populations are typically bottlenecked, subdivided or recently
expanded, so current census is a poor proxy for coalescent $N_e$ there.
The substitution is more defensible in the large-census regime, where
populations approach panmixia more nearly (though high fecundity can still
decouple $N_e$ from $N_c$). Removing these 33 entries
gives a tight fit for the remaining 242 at $u delta=3.35 times 10^(-7)$.
This is 4.2-fold below the central value, so the implied W/S scale of
0.0298 is 4.2-fold above 0.0071.
For the high-census regime the tight fit is $u delta = 8.23 times
10^(-7)$ at $N_c >= 10^7$ (82 screened species; all 109 give the same
value), binding on _Peromyscus maniculatus_ ($pi_(c h) = 0.012145$ at
$N_c = 4.0 times 10^8$), with W/S ceiling $mu \/ (u delta) = 0.01215$.
This is
consistent with the height budget, not an independent estimate: the
high-census arm constrains the ratio $mu \/ (u delta)$, and the
substitution remains an assumption even there. A free-$mu$,
free-$u delta$ envelope of total core $pi$ recovers the empirical limit
$A = 0.01646$ only at $mu = 3.87 times 10^(-6)$ and $u delta = 2.35
times 10^(-4)$ ($approx 387$ and $168 times$ the measured scales),
which is parameter non-identifiability, not support. Script and full
sensitivity table (thresholds, screened/all, nonviolators, free-$mu$):
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/central_gbgc_fit.py")[analysis/central_gbgc_fit.py],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv")[central_gbgc_fit.tsv].

== Census sizes

Census estimates are compiled from global abundance
models (birds: #cite(<callaghan2021>, form: "prose")\; land mammals:
#cite(<greenspoon2023>, form: "prose")), stock-assessment total biomass
(RAM Legacy v4.63; #cite(<ricard2023>, form: "prose")) converted to
individuals by adult body mass, and species-specific literature totals
extracted from IUCN assessment text; sub-global values are excluded from
the axis and retained separately. Body mass comes from Myhrvold et al.
(2015), FishBase, GBIF, and targeted literature. Every value carries its
source; derived conversions are flagged. Compilation and merges:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1")[results/vgp500/v1].

== Phylogenetic correction

The primary phylogeny is the official VGP
Phase 1 species tree (ROADIES v1.1.16b from the
#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees] repository:
123,141 gene trees sampled by ROADIES deep mode over the Phase 1 data
freeze, reconciled by a constrained ASTRAL-Pro3 search; 581 tips,
branch lengths in expected substitutions per site), matching 512 of our
514 named species labels after synonym reconciliation (99.6%; the name map ships with
the results). Independent contrasts use these branch lengths directly—substitution-unit lengths are the natural scale for normalizing
contrasts in $pi$, itself a substitution-scale quantity; regressions
through contrasts are forced through the origin. The legacy whole-genome sensitivity on dated class-level trees
(mammals: #cite(<upham2019>, form: "prose")\; birds:
#cite(<mctavish2025>, form: "prose")\; ray-finned fishes:
#cite(<rabosky2018>, form: "prose")) is retained in Supplementary
Methods; it is
not a core-stratum result. Scripts and results:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1/pgls")[results/vgp500/v1/pgls].

== Pre-registration and amendments

The survey plan was pre-registered
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration.md")[docs/vgp500_preregistration.md])
and amended in a dated supersession packet
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration_amendment_2026-12-12.md")[docs/vgp500_preregistration_amendment_2026-12-12.md]);
the original plan remains available. It specified a test of the
high-census segment slope. The amendment reports a separate test of
the binned 90th percentile across the survey ($+0.0655$ per decade,
$p=0.006$), so the original prediction remains unconfirmed. The
amendment also records the factor-of-two correction, the
pairwise-asymmetry change, the revised handling of flagged alignments
and the GC3 and PSMC analyses; the local-phase and reinforcement
analyses are exploratory.

== Formalization

The Lean 4 library (28 modules and a root file) machine-checks the
balance's algebra, the asymmetric-mutation bounds, the stationary-mean
bound on expected W/S heterozygosity, a per-mismatch orientation-invariance
result, the two-locus biased tract-transmission kernel and its sampling
moments, partial randomization, mutation and the neutral low-mutation
baseline, the tract reach kernel, the whole-tract choice rule, an identity
for stationary passenger heterozygosity and a bound on lineage
concentration, with no `sorry` and one imported
probabilistic hypothesis, the Kingman mean coalescence time. It does not
prove sequence-dependent D-loop survival, preferential transmission of
higher-GC haplotypes, or an all-class genomic ceiling. The module
inventory and proof boundary are in Supplementary Methods.

== Analysis implementation

AI coding agents implemented and ran analysis code under the authors’ direction. We tested the local-phase permutation on synthetic
data, checked alignment-boundary handling, and repeated affected
analyses after correcting the code. `docs/ai-use.md` records tool
roles, versions and dates.
```
