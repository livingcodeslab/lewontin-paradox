= Methods

== Notation

Three effective-size quantities are used, none of them an independent
demographic calibration. $N_e = pi \/ (4 mu)$ uses total
within-individual heterozygosity with $mu = 10^(-8)$. $N_(e,c o)$ uses
the GC-conserving component, $pi_(c o) = (n_(A T) + n_(C G)) \/
n_"aligned"$, with $mu_(c o) = 10^(-8)$ unless stated otherwise, and
$N_(e,c o r e)$ is the same construction on the orthologous-core
compartment. The last two are proxies chosen because a single-site
conversion bias cannot directly change those classes, although under
tract coupling they can inherit genealogical effects. The model's
$pi_(W/S) = E[2f(1-f)]$ is heterozygosity at a W/S site; the survey's
$pi_(c h)$ is GC-changing mismatches per aligned core column. Averaging
$2f(1-f)$ over columns gives the same mismatch-density units, but the
observed GC-changing *share of diversity* is not a W/S-site density
and is not used to make that conversion. Every figure states whether
its horizontal axis is census size or an effective-size proxy.

== Within-individual diversity from paired assemblies

Each estimate compares two assemblies of one individual; the estimand
is within-individual diversity, not population $pi$. Of the alignment
team's 528 candidate pairs, 493 had matching specimen identifiers
(ToLIDs) in both assembly names, the other 35 lacked a comparable
identifier in at least one name, and the pairing did not compare BioSample
identifiers (sensitivity analysis in Supplementary Methods).

Each ordered pair was aligned separately with FastGA (`5671357`) at
default settings, and we used the unfiltered pairwise mapping format
(PAF) records for two analyses. For the census comparison (Figure 1
and Supplementary Fig. S29) we ran SweepGA (`018e4ce`) with
`--num-mappings 1:1`; for the tract analyses (Figure 3 and
Supplementary Fig. S30) we retained alignments in decreasing order of
score, skipping any that overlapped a retained interval on either
assembly. Neither analysis
used the producer’s separately filtered SweepGA files. Substitutions
were counted from the alignment CIGAR strings, excluding runs of at
least 20 consecutive mismatches from both the mismatch count and its
denominator. The pair-level SNV estimate averages the available
directions (`analysis/vgp500_pi.py`); the tract statistics weight
directions by eligible focal sites, and among reciprocal pairs the
median absolute difference in SNV estimates divided by their mean was
2.92% (Supplementary Fig. S7). Triage set aside flagged
comparisons (criteria in Supplementary Methods). The frozen tables
group the 527 pairs under 515 survey labels; after triage, the 275
census-bearing entries with legacy compartment estimates are Figure
1’s fitted observations, and the full sample accounting—named
subspecies as separate entries, the two wolf entries sharing a display
label, the set-aside labels—is in Supplementary Methods. Primary and
alternate paths provide local phase, but collapse, polishing and
misassembly can create or obscure differences @rhie2021.

== Classifying alignment windows

Every 1 Mb window of every direction is classified, species-relative,
into orthologous core (density at or below 2× the species' median),
fast fringe (density above that and transition fraction within 0.05
of the species' low-density baseline), or high divergence (dense and
transversion-heavy, labelled `junk` in the tables). Per-compartment
$N_e$ is derived from core GC-conserving $pi$; code and per-species
compartment tables:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/two_compartment.R")[analysis/two\_compartment.R] and
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv")[two\_compartment\_1mb.tsv].
This partition supersedes the pre-registered flag-and-exclude
primary/sensitivity rule (amendment A4, cited below): the compartments
are the report, not an exclusion device.

== Upper-edge and W/S fits

The curve in @fig_pi_vs_nc uses the 275-row primary figure table and
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$ with $mu = 10^(-8)$: for a grid
of $u delta$, $A = mu \/ (u delta)$ is estimated by the 99th-percentile
weighted quantile loss with weights $log_(10) N_c$. The fit gives its
asymptote $A = 0.0149729$ and $u delta = 6.68 times 10^(-7)$—the
latter is only a descriptive bend parameter, not an independent
molecular conversion estimate—with half-height $x = A \/ (4 mu) =
374,322$. The W/S fit on $pi_(c h)$ (Supplementary Fig. S29) uses the
same quantile and weights and gives $u delta = 8.21 times 10^(-7)$ and
a 1.22% upper scale. The legacy empirical reference $L = 0.0165$ is
the census-bearing maximum plus a margin, not a fitted limit. The free
conditional-quantile regressions (an intercept and no asymptote,
equal observation weights, the full species label as the leave-one-out
key) supply the sensitivity slopes; the 99th-percentile leave-one-out
range is a sensitivity interval, not a sampling-confidence interval.
Fits and loss functions: `analysis/ceiling_quantile_fit.py`.

== Conversion-rate parameterization

The two conversion-rate estimates have different ascertainment and
denominators. #cite(<halldorsson2016>, form: "prose") report 7.0 SNP
noncrossover conversions per megabase per generation in an Icelandic
pedigree set, which is $7.0 times 10^(-6)$ per base per generation;
#cite(<narasimhan2017>, form: "prose") report $8.75 times 10^(-6)$ from
autozygous segments in exome-sequence data. They are endpoint
sensitivities, not a confidence interval or two measurements of one
genome-wide rate. The GC transmission fraction is measured per
informative conversion event, and the model's $delta$ is that fraction
minus $1/2$. The analysis takes $u$ to be coverage of a W/S heterozygote
per generation on the same event ascertainment, so $d = u delta$ has no
additional diploidy factor, and coverage and conditional bias are
assumed to combine over the sampled contexts; sex-, age-, sequence- and
tract-length-dependent bias would require a weighted model rather than
the single product. Here $d$ is an excess per W/S heterozygote per
generation: a converted marker is an observed non-Mendelian allele in
one tract, a gamete is one of the four products of a meiosis, and a
meiosis includes all four, so a marker fraction or a per-meiosis count
must first be put on that coverage and time unit.

The mutation input is a scale, not a direct estimate for every clade:
the autozygous-segment study estimates total coding mutation per base
per generation, and the GC-to-AT component and the $10^(-8)$ value used
here are a scenario normalization. Empirical observation and model
normalization are kept separate throughout.

== Stratified ceiling test

The total-diversity census regression (Supplementary Table S20) uses
core $pi_"total"$ from the committed figure table, with independent
contrasts on the official VGP tree. The stratified tests use the same
species table and tree, with $pi_"ch"$ and $pi_"co"$ taken from the
orthologous-core compartment rather than from whole-genome class
counts; the screened fits use 192 species and the $N_c > 10^7$ subsets
82. For the proxy $N_(e,c o) = pi_(c o) \/ (4mu_(c o))$, both the
central crossover $1\/(4u delta)$ and the fitted-W/S crossover are
reported, and the multiplier is arbitrary: it cancels from log-scale
slopes while controlling regime assignment
(`analysis/ws_stratified_core.R`). The earlier whole-genome
regression is a sensitivity analysis, not the core estimator; its
inputs and outputs are retained in Supplementary Methods.

== Tract-sharing opportunity

We calculated tract opportunity directly from the exact one-to-one
alignments and assemblies (`analysis/vc_count_tract.c`), accepting each
directional histogram only if its `matches`, `mismatches` and
`target_cols` reproduce the corresponding `.complete.json` counts.
Within each query contig, sites are sorted in query-forward
coordinates; for every GC-conserving heterozygote, the pass finds the
nearest GC-changing heterozygote on each side and accumulates the
joint $(a,b)$ distance histogram: 24 logarithmic bins (four per
decade) plus an edge bin, with one-sided and no-neighbour sites
retained. The histogram is joint, so any tract model can be applied to
the binned distances without re-reading the alignments
(`analysis/tract_opportunity.R`); for an absent flank the corresponding
$K$ terms vanish. A contiguity check rejects query contigs that reappear
after another contig, and a mixed-strand, shuffled-record, two-contig
synthetic alignment with a full-core mask is the regression test
(`analysis/test_vc_count_tract.sh`). For the core-restricted
calculation, the 1 Mb window census is regenerated from the same PAFs
under the compartment rule, so only core focal sites and core
neighbours enter the second histogram (the classifier reproduces the
legacy compartment metrics; the alignment-set difference is in
Supplementary Methods).

We use the two-component human noncrossover fit of #cite(<masaki2025>,
form: "prose"): geometric components with means 16.9 and 724.7 bp and
long-component event fraction 0.00525. Its exact kernel is $K(d) =
[sum_j f_j m_j (1 - 1 slash m_j)^d] slash [sum_j f_j m_j]$. The
per-species statistic is the conserving-site-weighted mean of
$q(a,b)$. The frozen taxon label `?` is _Callospermophilus
lateralis_; we colour it as a mammal in Figure 3 and Supplementary
Fig. S21 and retain the original analysis groups. For the random-spacing
reference, replace the observed nearest-neighbour distances by
independent exponentials at rate $rho$ equal to the whole-genome or
core GC-changing heterozygosity, matching the statistic under
comparison. For geometric components with event
weights $f_j$, means $m_j$, $lambda_j = -log(1 - 1 \/ m_j)$ and
length-biased weights $w_j = f_j m_j \/ sum_k f_k m_k$, define
$z_j = rho \/ (rho + lambda_j)$. Then $q_"any"^0 = sum_j w_j (2 z_j -
z_j^2)$ and $q_"both"^0 = sum_j w_j z_j^2$; the squared term is
averaged within mixture components because both flanks belong to one
tract. This is a descriptive Poisson benchmark, not a fitted model,
and no parameter of the plateau fit enters either calculation.

== Directional exposure and local phase

We reused the one-to-one PAFs and core masks. Let $s_j$ be $+1$ for
a W/S difference with G/C on the query, $-1$ for G/C on the target,
and zero for a GC-conserving site; orient $a_i=-s_i$ at focal W/S
sites and $a_i=1$ at GC-conserving sites. The contrast over a tract
$T$ is
$ D_i(T) = a_i sum_(j in T) s_j. $
We average its sign—or, for the bounded sensitivity,
$D_i(T) \/ (1+|D_i(T)|)$—over eligible tracts covering $i$; the full
tract must lie in one contiguous, unmasked, ungapped core run of one
record (missing or ambiguous sequence, indels, non-core windows and
record boundaries break a run). The linear response is
$ B_i^"lin" = a_i sum_(j in "run"(i)) s_j K(|x_i-x_j|). $
It includes the focal position and all callable differences in the
same contiguous run, and omits unseen sequence outside that run
without rejecting kernel mass that extends beyond it; it needs no
sampling.

For the sign and bounded responses we attempt 16 draws per component
per site, combining component means with the length-biased weights
$f_j m_j \/ E[L]$ and estimating mean squares from cross-products
between distinct draws; per-site $|B_i|$ histograms remain
finite-draw estimates. Four tract models are retained: human
two-component, short-only, long-shift and mean-only. The 125-entry
estimate uses the maternal/paternal and haplotype 1/2 classes only;
the 302 pseudohaplotype and 100 other pairs are separate assembly
classes, not pooled into it, and both flagship species are
pseudohaplotypes. Attempt-weighted retention is 77% for the 16.9-bp
component, 16% for the 724.7-bp component and 74% for the 20.6-bp
component, so complete-site fractions are model-dependent: median
human-model complete fractions are 46% (GC-conserving) and 53%
(W/S), with entry ranges 7--77% and 9--81%. Censoring is part of the
estimand, and inferred components are never silently reweighted
after selection.

For reinforcement, the focal W contribution is removed from the
linear response and orientation is reversed toward the S-bearing
homolog: $R_i^"obs" = -1-B_i^"lin"$, $R_i^"null" =
-1-(B_i^"lin")^"null"$, $Delta_i^R = R_i^"obs"-R_i^"null"$, positive
when the surrounding sequence carries more weighted GC contrast on
the S-bearing homolog than expected under the conditional null. The
entry estimate is the sum of $Delta_i^R$ divided by the number of
eligible W/S observations in the entry; the same calculation runs
under all four tract models and on complete sites as a sensitivity. The local-null model permutes the
signs of W/S differences within blocks of 20 consecutive W/S
variants inside 5-Mb genomic blocks, preserving W/S positions,
variant density, regional GC counts and the focal genotype while
destroying phase order at that scale; a separate independent
fair-swap reference is retained for the earlier pair-sign summary.
Genomic-block uncertainty is assessed by resampling 5-Mb blocks
within assembly pair and alignment direction, reciprocal directions
not being independent biological blocks. Source, tests and exact
commands: `analysis/phase2/README.md`.

== Census-axis substitution fit

With $N_e := N_c$, the single-site interpolation gives the one-parameter
W/S curve $H(N_c) = 4 N_c mu \/ (1 + 4 N_c u delta)$ at $mu = 10^(-8)$.
A one-sided fit requires $pi_(c h,i) <= H(N_(c,i))$ for every species;
because $H$ decreases in $u delta$, the tightest such curve takes the
largest admissible value,

$ u delta <= mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)) quad "for every" i, $

the optimum being the minimum over the set. The all-census fit is
infeasible: 33 species (20 screened) have $pi_(c h) > 4 N_c mu$, so no
positive $u delta$ exists. These are taxa with small current census
but substantial long-term effective size—current census is a poor
proxy for coalescent $N_e$ there (Supplementary Methods)—while the
substitution is more defensible in the large-census regime, where
populations approach panmixia more nearly. Removing these 33 entries
gives a tight fit for the remaining 242 at $u delta = 3.35 times 10^(-7)$,
which is 4.2-fold below the central value, so the implied W/S scale of
0.0298 is 4.2-fold above 0.0071. For the high-census regime the tight fit is $u delta =
8.23 times 10^(-7)$ at $N_c >= 10^7$ (82 screened species; all 109 give
the same value), binding on _Peromyscus maniculatus_ ($pi_(c h) =
0.012145$ at $N_c = 4.0 times 10^8$), with W/S ceiling $mu \/ (u delta)
= 0.01215$. This is consistent with the height budget, not an
independent estimate: the high-census arm constrains the ratio $mu \/
(u delta)$, and the substitution remains an assumption even there. A
free-$mu$, free-$u delta$ envelope of total core $pi$ recovers the
empirical limit $A = 0.01646$ only at $mu = 3.87 times 10^(-6)$ and
$u delta = 2.35 times 10^(-4)$—parameter non-identifiability, not
support. Script and full sensitivity table:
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

The primary phylogeny is the official VGP Phase 1 species tree (ROADIES
v1.1.16b from the
#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees] repository:
123,141 gene trees sampled by ROADIES deep mode over the Phase 1 data
freeze, reconciled by a constrained ASTRAL-Pro3 search; 581 tips,
branch lengths in expected substitutions per site), matching 512 of our
514 named species labels after synonym reconciliation (99.6%; the name
map ships with the results). Independent contrasts use these branch
lengths directly—substitution-unit lengths are the natural scale for
normalising contrasts in $pi$, itself a substitution-scale
quantity—and regressions through contrasts are forced through the
origin. The legacy whole-genome sensitivity on dated class-level trees
(mammals: #cite(<upham2019>, form: "prose")\; birds:
#cite(<mctavish2025>, form: "prose")\; ray-finned fishes:
#cite(<rabosky2018>, form: "prose")) is retained in Supplementary
Methods; it is not a core-stratum result.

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
