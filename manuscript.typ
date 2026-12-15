// Lewontin's Plateau
// Draft manuscript.  Math is inlined where feasible; the full machine-checked
// argument is in the Lean 4 library at lean/src/LewontinParadox/.

#set page(paper: "us-letter", margin: (x: 0.95in, y: 0.95in), numbering: "1")
#set text(font: "New Computer Modern", size: 11pt)
#set par(justify: true, leading: 0.72em, first-line-indent: 1.2em, spacing: 0.8em)
#set heading(numbering: "1.")
#show heading: set text(weight: "bold", size: 12pt)
#show heading: it => v(0.6em) + it + v(0.3em)

#show link: it => text(fill: rgb("#1a5276"), it)

// figures: a caption is a label, not a section
#set figure(numbering: "1", supplement: [Figure], gap: 0.9em)
#show figure.caption: set text(size: 9.5pt)
#show figure.where(kind: image): set figure(supplement: [Figure])
#show figure.where(kind: table): set figure(supplement: [Table])

#show figure.caption: set par(justify: false, first-line-indent: 0em, leading: 0.6em)
#show figure.caption: it => align(left, it)

#align(center)[
  #text(size: 16pt, weight: "bold")[
    Lewontin's Plateau
  ]
  #v(0.5em)
  #text(size: 11pt)[Erik Garrison, Shuo Cao, Farnaz Salehi]
  #v(0.2em)
  #text(size: 9pt, fill: luma(90))[
    Department of Genetics, Genomics and Informatics, University of Tennessee
    Health Science Center, Memphis, TN, USA
  ]
  #v(0.2em)
  #text(size: 9pt, fill: luma(90))[
    Correspondence: E. Garrison (ORCID 0000-0003-3821-631X), egarris5\@uthsc.edu.
    Lean 4 formalization: #link("https://github.com/livingcodeslab/lewontin-paradox")[github.com/livingcodeslab/lewontin-paradox]
  ]
]
#v(0.6em)

#block(inset: (x: 0.6em, y: 0.4em), stroke: (left: 1.5pt + luma(40)))[
  *Abstract.* The plains spadefoot toad and Antarctic lanternfish differ
  roughly sixteen-millionfold in estimated census size, yet both have
  about 1.5% heterozygosity in their aligned cores. Across 275 vertebrate
  taxa, typical heterozygosity rises with census size. Among 256 taxa
  with at least 10,000 estimated individuals, exploratory log–log slopes
  fell from 0.117 at the median to 0.003 at the 99th percentile, with
  the latter sensitive to individual taxa. We call this shallow upper
  edge Lewontin's Plateau. Could recombination impose a diversity limit?
  During noncrossover repair, a GC-richer donor might sustain pairing
  with newly synthesized DNA for longer, favoring transmission of linked
  alleles. At an isolated GC-changing site, mutation opposing biased
  transmission bounds expected heterozygosity at stationarity. Under a
  human tract-length model, a tract covering a GC-conserving variant
  reached GC-changing differences on both sides with median probability
  0.213 across 514 survey entries, versus 0.088 under random spacing.
  In 112 of 125 haplotype-labelled entries, neighboring GC alleles
  showed a small excess on the focal GC allele's haplotype relative to
  randomized phase. We found no consistent excess of cases in which
  the local A or T allele occupied the GC-richer tract. Linked
  transmission reduced passenger diversity in a simple model. Whether
  repeated transmission of tracts containing several differences can
  account for a low diversity limit across species remains unresolved.
]

#text(size: 9pt, fill: luma(90))[Keywords: Lewontin's paradox of variation; nucleotide diversity; GC-biased gene conversion; effective population size; census size; vertebrate genomes; population genomics]

= Introduction

The plains spadefoot toad (_Spea bombifrons_) and the Antarctic
lanternfish (_Electrona antarctica_) differ roughly sixteen-millionfold
in estimated census size, yet both have about 1.5% heterozygosity in the
aligned core of their genomes. Each value measures differences between
paired assemblies of one individual. Their contrast poses the
question carried through this paper: how can typical diversity keep
rising with population size when its highest observed values change so
little?

The familiar neutral benchmark at low mutation-scaled diversity is
$E[pi] approx 4 N_e mu$. It concerns effective population size, whereas
the survey measures census size, $N_c$. Lewontin's question therefore
contains two distinct objects: the height of the upper edge and the
distribution of species below that height. We call the shallow upper edge *Lewontin's Plateau*. We ask whether
it reflects a limit approached as effective population size grows.

Linked selection, reproductive skew, population structure and weak
genetic draft can reduce $N_e$ below $N_c$ and lower diversity, with
effects that depend on demography and genomic context (Buffalo 2021;
Corbett-Detig et al. 2015; Charlesworth & Jensen 2022; Achaz &
Schertzer 2023). These processes help explain why species fall below a
neutral census-size expectation. They do not by themselves identify a
nearly size-independent upper boundary. A transmission bias in
recombination could add that boundary while leaving the initial rise
intact.

A difficulty for this explanation is that G and C can still vary even
if biased conversion has driven A and T to low frequency
(Charlesworth & Jensen 2022, “Biased Gene Conversion”). A C/G
polymorphism gives neither allele a direct advantage under a rule that
favors GC, but the two alleles occupy different stretches of DNA. If
the fate of a repair intermediate depends on that surrounding sequence,
the two alleles may have different probabilities of transmission.
Paired vertebrate assemblies let us identify nearby differences and
establish which alleles lie together on each homolog. A single pair
can reveal the combinations available to repair, although it cannot
measure their population frequencies.

Can biased transmission at one difference reduce diversity at another?
If it can, the next question is whether that reduction grows strong
enough as population size increases to limit total diversity.

= The empirical plateau

_Spea bombifrons_ has core heterozygosity 1.643% at an estimated census
size of 550,000; _Electrona antarctica_ has 1.497% at about
$8.83 times 10^(12)$ individuals. These values are not equally precise.
The lanternfish value is a model-based Southern Ocean estimate (95% CI
6.46--12.32 trillion; Yang et al. 2026). The toad value is the midpoint
of NatureServe's 100,000--1,000,000 category, which may exceed one
million. The full survey places the observations within a broad cloud
whose upper edge is much less variable than its median
(@fig_pi_vs_nc); their ratio is an illustration, not an exact
measurement.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig01_plateau.pdf", width: 100%),
  caption: [Lewontin's Plateau. Points show core heterozygosity estimated
  from paired assemblies of individual vertebrates, plotted against
  estimated census size. A spadefoot toad and an Antarctic lanternfish
  lie near the same upper edge despite a difference of more than seven
  orders of magnitude in census size. The curve illustrates a candidate
  transition from approximately neutral scaling to saturation; its fitted
  upper scale is near 1.5%. Substituting census size for effective size
  places the rising limb too low for many small populations. The survey
  constrains the height of the upper edge more clearly than the location
  of the transition.],
) <fig_pi_vs_nc>

The dark curve in @fig_pi_vs_nc illustrates a possible limit,
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$, with $mu = 10^(-8)$ and
$A = 0.01497$ estimated by a 99th-percentile fit weighted by
$log_(10) N_c$ (Methods). It is not a strict bound or a calibrated
prediction interval. Thirty-nine of 275 observations lie above it,
including all 19 below $N_c = 10^4$ and none of the 109 at or above
$10^7$. At _Spea_ it gives 0.89%, against the observed 1.64%; its
half-height is at $N_c approx 374,000$. The $10^4$ cutoff used below defines a sample for
comparing slopes. Outside the census sample, _Coilia mystus_ (1.954%)
and _Nannobrachium achirus_ (1.757%) both exceed the fitted scale.
The numerical height therefore depends on which taxa can be placed
on the census axis.

Typical diversity nevertheless continues to rise. The phylogenetic
regression of log core heterozygosity on $log N_c$ has slope $+0.217$
($p = 1.8 times 10^(-25)$, $n = 275$; Table 1). We then allowed the slope
to vary across the distribution without imposing a plateau. Among the
256 observations with $N_c >= 10^4$, the equal-weight log–log slope
declines from $0.117$ at the median to $0.054$ at the 90th percentile
and $0.003$ at the 99th. Omitting either _Spea bombifrons_ or
_Tachyglossus aculeatus_ raises the last estimate to $0.043$. Among the 109 entries with $N_c >= 10^7$, the median and
99th-percentile slopes are 0.104 and 0.095. Only about one observation
lies in the top 1% of a sample that size. The upper edge looks shallow
across the broader range, but its slope depends on a few entries and
on the census range. These exploratory fits omit phylogenetic covariance.

Does the shallow upper edge extend to variants that preserve GC content?
We separated A/T and C/G differences from differences between an A or T
and a G or C. Among the 256 entries with $N_c >= 10^4$, the log–log
slope for GC-conserving diversity fell from 0.150 at the median to
0.018 at the 99th percentile. For GC-changing diversity it fell from
0.114 to 0.003. Thus the upper slope was shallow even for differences that preserve GC
content (Supplementary Methods).


#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: center,
    table.header([*group*], [*n*], [*log–log slope*], [*p*]),
    [all vertebrates ($log N_c$)], [275], [$+0.217$], [$1.8 times 10^(-25)$],
    [all vertebrates (log mass)], [427], [$-0.163$], [$3.1 times 10^(-4)$],
    [birds ($log N_c$)], [118], [$+0.119$], [$5.7 times 10^(-11)$],
    [birds (log mass)], [121], [$-0.459$], [$1.6 times 10^(-9)$],
    [mammals ($log N_c$)], [102], [$+0.338$], [$2.7 times 10^(-15)$],
    [mammals (log mass)], [119], [$-0.187$], [$0.130$],
    [ray-finned fishes ($log N_c$)], [31], [$+0.0829$], [$3.3 times 10^(-3)$],
    [ray-finned fishes (log mass)], [122], [$-0.0394$], [$0.177$],
  ),
  caption: [Separate regressions of phylogenetic independent contrasts
  in log core heterozygosity on contrasts in log census size or log body
  mass, through the origin on the VGP Phase 1 tree. Vertebrate rows exclude non-vertebrate entries; ray-finned
  excludes elasmobranchs, chimaeras and jawless fishes.
  `analysis/pgls_census_core.R`.],
) <tab_pgls>

Our original plan predicted a flat high-census segment. A subsequent
test of the survey's binned 90th percentile gave a positive slope
($+0.0655$ per decade, $p=0.006$). The core-maximum analysis was
exploratory. A rising quantile can approach a limit from below.

A process that limits diversity can leave the initial rise intact. What
could bring mutation and the loss of variation into balance at a level
that becomes nearly independent of effective population size? We ask
whether the repair of meiotic DNA breaks could do this. A break can be
repaired without an exchange of chromosome arms, yet the sequence
inherited across a short tract can change.

= A physical model of biased transmission

== Recombination acts on contiguous DNA

Meiotic double-strand breaks are resected to single-stranded tails that
recognize and invade a homologous duplex. The invading end forms a
D-loop and primes DNA synthesis. The extended strand can disengage,
reinvade, extend again and even use a different template before repair
is completed. Noncrossover resolution retains the original flanking
chromosome; crossover-associated branch migration shares early
intermediates but resolves them differently. High-resolution yeast
tetrads support repeated invasion in both outcome classes (Ahuja et al.
2021). The inherited tract is the surviving record of this potentially
more complicated molecular history.

== Sequence can affect the lifetime of repair intermediates

The sequence dependence of these interactions is experimentally
accessible. The lifetime of short Rad51 recognition intermediates
scales with the melting temperature of the paired microhomology (Qi et
al. 2015), and homology recognition and strand exchange proceed through
successive stabilization of base triplets (Lee et al. 2015, 2017).
Disruption is sequence-dependent too. Bacterial RecQ unwinds less
stable DNA more readily and pauses at more stable duplex regions; its
HRDC domain amplifies those pauses. This provides a physical precedent
for sequence-dependent processing that could discriminate between strand
invasions (Seol et al. 2019); the meiotic counterpart remains to be
established.
GC pairs can also increase the residence time of a migrating Holliday
junction (Karymov et al. 2008). Mismatch tolerance differs between
RAD51 and DMC1 and depends on mismatch identity, position and
distribution (Borgogno et al. 2016; Luo et al. 2021; Xu et al. 2021).
The complete sequence context, not a GC count alone, is therefore the
relevant physical object.

== The persistence hypothesis

What could give a GC-richer donor a transmission advantage? Once
synthesis begins, the newly copied strand may remain paired longer
with a GC-richer template. If that extra time allows further synthesis
and more of the copied DNA survives repair, neighboring alleles can
travel together. A variant that leaves GC content unchanged could
then benefit from the sequence around it.

Write W for A or T and S for G or C. GC-biased gene conversion
(gBGC) describes preferential transmission of S at W/S differences.
The persistence hypothesis predicts a further effect. Even an allele
that decreases GC locally can travel with a favored tract. Changing its
phase can change the predicted direction of transmission (@fig_repair).


#figure(
  image("results/vgp500/v1/figs/fig02_theory.pdf", width: 100%),
  caption: [A physical hypothesis for tract-level GC-biased transmission.
  _A:_ resected-end invasion, synthesis, D-loop disassembly and
  reinvasion, followed by annealing and noncrossover repair; branch
  migration and Holliday-junction resolution are the related
  crossover pathway. Strand polarity and the recipient, donor and newly
  synthesized DNA are distinguished. Pathway after Ahuja et al. (2021).
  _B:_ lower- and higher-GC donor extensions have three and five G·C
  pairs in the nine-base copied segment. Gold marks the GC-conserving
  A/T variant. Conditional on synthesis having begun, the dashed line
  predicts greater persistence of the higher-GC paired segment at a
  fixed elapsed time, with other determinants matched; it is a
  hypothesis, not data or a fitted relationship. _C:_ the three diploid
  examples have the same unphased genotypes and spacing. Under
  preferential transmission of the complete higher-GC tract, ATT/GAC
  favors A at the central GC-conserving site, AAT/GTC favors T, and
  ATC/GAT supplies no direction from GC count. Sequence order, mismatch
  structure and stacking can still differ in the last example. These
  are conditional predictions for a tract-level mechanism, not
  measurements of transmission.],
) <fig_repair>

The three diploids in panel C have identical unphased genotypes
(A/G, A/T, T/C), spacing and total GC content. Swapping the central
alleles changes which passenger travels with the higher-GC tract.
Swapping one flanking pair instead places one GC gain on each homolog
and removes the contrast. The arrangement of the same differences
changes the prediction.

A separate ATG/GCT comparison shows how a local change can oppose the
tract-level direction. GCT has one more GC base than ATG, so preferential
copying of the higher-GC tract can favor T over G at the third site
while producing a net gain of one GC base. The local allele and the
whole haplotype need not point the same way.

== The physical complication

GC-rich pairing can stabilize an existing intermediate while a GC-rich
donor duplex resists the opening required for initial invasion. Human
DMC1 and RAD51 studies separate homologous pairing from productive
strand exchange and show that substrate GC content can affect the two
differently (Gupta et al. 1998, 1999, 2001). The net transmission bias
therefore integrates recognition, invasion, extension, disengagement,
annealing and subsequent repair. GC content alone does not determine
the relevant free energies, and a longer intermediate lifetime does
not necessarily mean greater donor transmission. The proposed effect
concerns persistence and productive processing after an intermediate
has become established; its sign requires experimental confirmation. Equal-length, gap-free homologs
differing only by A/T or C/G substitutions can have identical GC counts;
shared GC richness then supplies no directional contrast, although
sequence order may.

= From one mismatch to linked variation

== From repair histories to the isolated-mismatch limit

Let $H$ be the local sequence inherited after repair and $C$ the
parental sequences, phase and event conditions, including coverage of
the focal site. Assign each outcome a weight $w(H | C)$ summarizing
the probability of the repair histories that produce it, and normalize
the weights:
$ P(H | C) = w(H | C) \/ sum_(H') w(H' | C). $
The time origin matters. Let $T_D$ be the elapsed time from initiation
of extension to disruption of the D-loop intermediate, and define a
conditional survival function
$ S(t | C) = P(T_D > t | "extension initiated", C). $
The origin $t = 0$ is the start of DNA synthesis, not initial strand
recognition or completion of repair. The compared donor interval is
defined before extension at matched initial extension length. Computing
GC over the tract ultimately copied would define the predictor through
the survival outcome itself.
The directional hypothesis above is that otherwise comparable
GC-richer copied segments can have greater conditional persistence at
a fixed elapsed time after extension begins. Persistence is only one
factor in final transmission, which also depends on later processing.
At a W/S heterozygote $i$, sum over outcomes carrying a strong allele to
obtain
$ b_i(C) = sum_(H: H_i in {"G","C"}) P(H | C). $
Averaging $b_i(C)$ over sampled repair contexts gives $b$, and the
conditional excess is $delta = b - 1/2$. With only one informative
difference, the alternatives reduce to W and S; this is the
analytically tractable marginal limit of the physical model.

With unbiased conversion, the expected allele frequency is unchanged.
Conversion can alter associations among sites without changing the
marginal allele-frequency expectation. The tetrad calculation and the
connection to the marginal coalescent are in Supplementary Theory.

Let $u$ be the noncrossover conversion coverage of a W/S heterozygote
per generation and let $delta$ be the excess probability of transmitting
S among covered informative events. On the same sampling unit, the
per-generation excess is $d = u delta$, and the genic coefficient is
$s = 2d$. The product assumes that coverage and conditional bias can be
combined over the sampled contexts; it does not distinguish a converted
marker from a complete meiosis (Methods).

If $f$ is the W-allele frequency, fixed rates give the mean update
$ E[Delta f] = mu_(S arrow W)(1-E[f]) - mu_(W arrow S)E[f]
      - 2 u delta E[f(1-f)]. $
At stationarity of the mean, for $u delta > 0$ and zero-mean sampling
noise conditional on $f$,
$ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
      \/ (u delta) <= mu_(S arrow W) \/ (u delta). $
This is a bound on expected heterozygosity at a W/S site, not on every
generation, every species, or total heterozygosity. For a finite state
space, we verified in Lean that the specified conditional mean update and
stationarity of the mean imply this bound on expected W/S heterozygosity.
Individual generations may exceed the bound.

In the weak-bias, low-diversity regime the symmetric-mutation
approximation recovers approximately $4 N_e mu$. As $N_e$ grows, the
population-scaled strength of a fixed bias increases. The crossover is
$N_e^* approx 1\/(4u delta)$. With weak drift and W rare, the balance
approaches $f^* approx mu_(S arrow W)\/(2u delta)$ and
$E[2f(1-f)] approx mu_(S arrow W)\/(u delta)$. We use
$H(N_e) = 4 mu N_e \/ (1 + 4 mu N_e \/ B)$, with
$B = mu\/(u delta)$, only as a smooth interpolation between those
limiting regimes. Its precise shape, and the behavior of total
diversity, remain to be established.

== How close is the single-site calculation?

Three scales summarize the comparison. The central human-parameter scale
is 0.71%, the W/S upper-quantile fit is 1.22%, and the largest observed
W/S component in the census sample is 1.27% (_Spea_). The fit is about 1.7 times the
central scale. It falls inside the wider sensitivity interval
0.4–1.8%, but outside the 0.635–0.812% interval obtained from the
separate conversion and bias point estimates. That quantitative
discrepancy requires explanation. The central value is exceeded by 23
of 275 species and is not itself an empirical bound
(@fig_single_site).

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig03_ceiling_quantile_fit.pdf", width: 100%),
  caption: [The isolated-W/S-site calculation and its survey counterpart.
  _A:_ neutral rise and a smooth interpolation to the central W/S scale
  on the theoretical effective-size axis; the teal interval is the wider
  parameter sensitivity range. _B:_ measured GC-changing mismatches per
  aligned core column against census size, not effective size. The dashed
  and dotted lines are the central 0.71% scale and the 1.22%
  upper-quantile fit. _Spea_ has the largest W/S value in this sample. With
  mutation and conversion rates expressed per aligned base, averaging
  $2f(1-f)$ over columns gives the surveyed mismatch density. The
  GC-changing share of observed diversity is not a site-density
  conversion factor.],
) <fig_single_site>

== GC-changing and GC-conserving diversity rise together

On screened core strata the two components rise at $+0.131$ and $+0.124$
per decade ($n = 192$). On the proxy effective-size axis constructed
from GC-conserving diversity, they scale almost one-to-one in fishes,
mammals and birds. A shared change in local genealogies could move both
classes together and disappear from their ratio. Shared demography and
background selection can do the same, so parallel slopes do not identify
biased tract transmission.

This sample does not test the predicted high-effective-size limit. With
$mu_(c o) = 10^(-8)$, the largest screened
$N_(e,c o) = pi_(c o)\/(4mu_(c o))$ is 94,692, below the central
crossover of about 178,000. The multiplier is not independently
calibrated. Lowering it to $2 times 10^(-9)$ moves 30 and 9 entries above
the central and fitted-W/S crossovers, respectively; the multiplier
cancels from log-scale slopes but controls regime membership. The
absence of selective flattening here limits the explanation of typical
diversity, not the high-$N_e$ prediction. That is the reason to examine
coupled inheritance.

== How often can phase matter within a repair tract?

Suppose a noncrossover tract covers a heterozygous site at which the two
alleles have the same GC class. How often does that tract also contain
a difference that changes GC content? A tract covering a focal position
is length-biased relative to a randomly selected event. Given the
closest GC-changing neighbors on either side, we calculate the
probability of reaching at least one, counting tracts spanning both only
once. For distances $a$ and $b$,
$q_"any" = K(a) + K(b) - K(a+b)$, where
$K(d) = E[(L-d)_+] \/ E[L]$ is the probability that a tract covering the
focal site also reaches distance $d$. Under the human tract-length
mixture (@fig_tract_opportunity), the median opportunity is 0.490 across 514 core survey
entries, against 0.240 for the reference with homogeneous random spacing. In the 191 screened census-bearing entries the medians are
0.471 and 0.242.

Two GC-changing differences can reinforce one another if their GC
alleles occur on the same homolog, or cancel in a count-based model if
they occur on opposite homologs. For the same distances, a contiguous
tract covers both flanks exactly when it spans their separation, so
$q_"both" = K(a+b)$. The median estimated two-sided opportunity is
0.213 across the 514 entries, against 0.088 under the matched random
reference. In the screened census-bearing entries the medians are
0.202 and 0.089. The median within-entry ratio
$q_"both" \/ q_"any"$ is 0.434, and the quartiles of the two-sided
distribution are 0.179 and 0.262. Every primary estimate exceeds its
entry-specific random reference. This is a lower bound on modeled
multiple-W/S configurations because multiple differences on one side
are missed, and it is a model-based estimate from binned distances.

The modeled probability of reaching both flanks was 0.277 in _Spea_
and 0.335 in _Electrona_. Random spacing at the same densities gave
0.176 and 0.164, respectively.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig4_phase.pdf", width: 100%),
  caption: [Tract opportunity, conditional on a tract covering a
  GC-conserving heterozygote. _A:_ probability of reaching at least one
  W/S difference; medians are 0.490 and 0.240 for the observed spacing
  and matched random reference. _B:_ probability of reaching a W/S
  difference on each side; medians are 0.213 and 0.088. Each point represents one
  of 514 core survey entries. “Other” denotes 11 non-vertebrate entries.
  Points use observed spacing. The dark curve in each panel gives
  the homogeneous random-spacing prediction at the density on the
  horizontal axis. Both use the same human tract-length mixture. These are modeled co-coverage
  probabilities, not transmission probabilities or estimates of lost
  diversity.],
) <fig_tract_opportunity>

Alternative tract-length models move the two-sided median from 0.110
with the short component alone to 0.375 with a 2% long component; moving
all distances to conservative versus permissive integer bin edges gives
0.190 and 0.241 under the primary mixture. These sensitivities are not
confidence intervals (Supplementary Results).

An initial draw-level summary gives the scale of the configuration.
Across the 15 maternal/paternal-labelled entries, a median 31.0% of
retained windows contained at least one W/S difference and 14.7%
contained at least two; 27.3% had a nonzero net GC difference, rising to
72.1% among multi-W/S windows and 70.1% for the long component alone.
Net nonzero contrast correlates with core W/S density (Spearman
$rho = 0.946$), but the exact fair-swap reference has the same
correlation, so much of this trend is geometric. These are censored,
model-based window fractions, not fractions of the genome under
selection.

== Which allele shares the GC-richer tract?

We compared two haplotypes over tracts containing a focal variant $i$.
Write $D_i$ for the GC count on the focal allele's haplotype minus the
count on the other haplotype. The sign response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$
measures how consistently the focal allele lies on the GC-richer
tract. The linear response $B_i^"lin"$ instead measures the expected
difference in GC counts within the callable run. Both describe sequence
configurations. Transmission would have to be measured in repair products.

We used 125 haplotype-labelled pairs (15 maternal/paternal and 110
haplotype 1/2). Within each entry we compared observed phase with a
local permutation that preserves variant positions, regional GC counts
and the focal genotype. We report medians across entries
(@fig_exposure). For GC-conserving variants, either allele can serve
as the focal allele because swapping the orientation leaves $|B_i|$
unchanged. The median entry mean of $|B_i|$ was 0.222. The mean square
was 0.1004 versus 0.0999 under permutation. Both tracked local W/S
density similarly (Spearman $rho = 0.870$ and $0.859$). Much of the
modeled exposure therefore arises from the spacing of nearby differences.

*Reversal.* At W/S sites we orient the contrast to W. A positive
response favors W under the corresponding tract rule, opposing the
single-site prediction. The median fraction with a positive sign
response was 2.30% versus 2.27% under permutation. For the linear
response it was 7.41% versus 7.34%. Only 51 and 44 of 125 entries,
respectively, exceeded their own null. The two responses also use
different sites. The sign calculation retained a median 53% of W/S
sites after requiring sufficient complete tracts. The linear calculation
used all callable W/S sites.

*Reinforcement.* Do neighbors tend to add to the GC advantage of S?
The focal W contributes exactly $-1$ to the linear response. Removing
it and orienting to S gives $R_i = -1-B_i^"lin"$. We averaged the
observed minus permuted $R_i$ over W/S sites within each entry. This
excess was positive in 112 of 125 entries. The median was 0.00884
weighted GC bases per focal site (interquartile range 0.00305--0.01739).
In 107 entries the excess was positive under all four tract models.
Of the 125 pairs, 101 had 95% genomic-block bootstrap intervals
entirely above zero in every available alignment direction. Five had
intervals entirely below zero and 19 were unresolved.

The excess was larger where fewer sites passed the complete-tract
criterion ($rho = -0.560$). Restricting both sides of the comparison to
those sites reduced the median to 0.00459, with 113 of 125 entries
positive. The positive direction persists even as the median nearly halves. Shared ancestry,
clustered mutation, regional GC structure and assembly error could
also generate this pattern.

In sensitivity analyses the excess was positive for 279 of 301
pseudohaplotype and 82 of 91 other entries. Both _Spea_ and _Electrona_
are pseudohaplotypes; their reversal fractions were slightly below
their own nulls (4.05% versus 4.23% and 3.17% versus 3.27%), with 19.8%
and 11.9% of W/S sites retained.

#figure(
  image("results/vgp500/v1/figs/fig05_exposure.pdf", width: 100%),
  caption: [Local phase and modeled tract exposure in 125 haplotype-labelled
  pairs under the human tract mixture. _A–C:_ blue shows observed phase,
  rust the local permutation. _A:_ median fraction of eligible sites per
  $|B_i|$ bin and interquartile range across entries. _B:_ mean squared
  sign response by entry. _C:_ fractions of W/S variants with a positive
  W-oriented response. Each facet has its own vertical scale. _D:_ each
  point is an entry's mean excess reinforcement of S over its permutation
  reference. Open circles and bars give medians and interquartile ranges.
  The dashed line marks zero excess. Both columns use the same linear
  response, first on all callable sites and then on sites eligible for
  the sign calculation.],
) <fig_exposure>

#pagebreak(weak: true)
= Discussion

The empirical question is whether diversity approaches a limit as
effective size grows. Our census survey shows a rising median and a
shallow upper edge over a broad range. The isolated-site calculation
shows how a fixed transmission bias can generate a limit for one class
of variants. Extending that argument to total diversity requires an
effect on the genealogies of linked variants that persists as
recombination changes their backgrounds.

The assembly comparisons separate three questions. Nearby variants
share modeled tracts more often than homogeneous spacing predicts.
Once their positions are fixed, local phase adds a small excess of
reinforcement, with little evidence for excess reversals. Whether a
GC-richer tract is actually transmitted more often is not measured by
these assemblies. Pedigree data show that a GC-conserving passenger can
travel with a favored neighboring allele (next paragraph), but because
both markers were converted that observation does not separate
whole-tract GC preference from ordinary co-copying. A passenger can
switch backgrounds, so even a transmission advantage in one event could
average away across generations. Shared demography and background selection could also
produce similar diversity slopes across nucleotide classes.

A GC-conserving allele can travel with a favored neighbor even if
the bias originates at a single mismatch. We examined Icelandic
pedigree data (Pálsson et al. 2025, Supplementary Methods). In 459
noncrossovers with one GC-changing and one GC-conserving SNP, the
allele linked to S was transmitted in 286 events. Because both markers
were converted by definition, this count illustrates how a passenger
can inherit the bias at the neighboring marker. It measures
co-transmission, not preferential transmission of a GC-richer tract;
the phase-controlled comparison below is needed for that.

The models separate transmission in one event from its effects over
generations. In a three-site simulation with observed marker spacings
and synthetic rates, carrying the passenger with the winning tract
reduced its mean heterozygosity by 1.10% relative to fair
transmission of the passenger with the same bias at the flanks.
In a separate two-locus model with strong bias, linked transmission
shortened the time to common ancestry, yet that time nearly doubled
when the number of gene copies rose from 256 to 512. A reduction in
diversity can therefore coexist with continued growth of genealogical
time (Supplementary Methods).

Does tract composition itself affect transmission? The prediction in
@fig_repair is that changing phase can reverse which passenger is
favored. A test of the additional contribution of tract composition
would compare transmission with that expected under mismatch-specific
bias and ordinary co-copying. It would require events identified
independently of the passenger outcome and controls for break
initiation, donor orientation, marker spacing, mismatch context and
event detection. In yeast crossovers, terminal mismatches were more
informative than total GC content (Lesecque et al. 2013). Identifying
D-loop persistence as the mediator would additionally require a
measure of intermediate stability after synthesis begins.

Multi-variant conversion measurements bear directly on this regime,
but the observations are not uniform. A high-resolution mouse study
found no aggregate GC bias in multi-SNP noncrossovers (Li et al. 2019).
Gergelits et al. (2021) reported substantial bias in both single- and
multi-SNP noncrossovers and cautioned that historical GC bias in the
surrounding sequence and hotspot ascertainment complicate the
comparison. Long-read primate and human sperm data also found bias in
multi-variant events (Porsborg et al. 2025). Schweiger et al. (2026)
report 60.7% GC bias among 1,815 converted SNPs in 1,692 human sperm
noncrossovers, 65.7% among converted SNPs in NCO reads overlapping a
DSB–PRDM9 motif ($n = 841$), and 62.3% in multi-SNP tracts ($n = 218$
converted SNPs, 95% CI 55.7--68.6%). Substantial GC bias can therefore
persist in multi-variant tracts. These observations do not distinguish
preferential whole-tract transmission from mismatch processing or their
combination. Schweiger et al. also identify an apparently pre-meiotic
component with little evidence of GC bias, so these percentages cannot
be inserted directly into the population-genetic calibration without
matching event classes and conditioning.

A diversity limit must explain both the initial rise and the eventual
flattening. The isolated-site calculation supplies this behavior for
GC-changing polymorphisms under a fixed bias. The assemblies show how
often linked variants could share a tract. The quantitative challenge
is to predict how much repeated biased transmission shortens their
shared genealogies as effective population size grows.

#pagebreak(weak: true)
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
misassembly can create or obscure differences (Rhie et al. 2021). In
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
@fig_single_site uses the same quantile and weights on $pi_(c h)$ and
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
denominators. Halldorsson et al. (2016) report 7.0 SNP noncrossover
conversions per megabase per generation in an Icelandic pedigree set,
which is $7.0 times 10^(-6)$ per base per generation; Narasimhan et al.
(2017) report $8.75 times 10^(-6)$ from autozygous segments in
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

The total-diversity census regression (Table 1) uses core $pi_"total"$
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
noncrossover fit of Masaki & Browning (2025): geometric components with
means 16.9 and 724.7 bp and long-component event fraction 0.00525. Its
exact kernel is $K(d) = [sum_j f_j m_j (1 - 1 slash m_j)^d] slash
[sum_j f_j m_j]$. Sensitivities use the short component alone, a
mean-matched single component, and a 2% long-component fraction. The
per-species statistic is the conserving-site-weighted mean of
$q(a,b)$; directions and then pairs are pooled by the same weights. The frozen taxon label `?` corresponds to
_Callospermophilus lateralis_ in the producer inventory. We color this
entry as a mammal in Figures 4 and S21 and retain the original analysis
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
models (birds: Callaghan et al. 2021; land mammals: Greenspoon et al.
2023), stock-assessment total biomass (RAM Legacy v4.63) converted to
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
(mammals: Upham et al. 2019; birds: McTavish et al. 2025; ray-finned
fishes: Rabosky et al. 2018) is retained in Supplementary Methods; it is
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

= Funding, acknowledgments, contributions

E.G. is funded by NSF PPoSS Award #2118709, NIH R01HG013618,
U01HG013760, U01DA057530, U41HG010972, and R01HG013017; computational
resources were supported by the UTHSC Center for Integrative and
Translational Genomics. We thank the Vertebrate Genomes Project and the
G10K consortium for producing the assemblies and the alignment resource
surveyed here. All authors wrote the manuscript. E.G. conceived the
study, designed the theoretical model and the data analysis, developed
the measurement pipeline and the Lean formalization, and compiled the
census sizes. S.C. developed the alignments from which the
within-genome diversity information is derived (the whole-genome
assembly alignment pipeline). F.S. contributed the segmental-
duplication exclusion methodology.

= AI-use declaration

E.G., S.C. and F.S. designed the study and directed the analyses. AI coding agents in
pi.dev, on LunaRoute-served models (DeepSeek-V4.1-Flash including the
1214 build, GLM-5.3 and GLM-5.3-Flash, Amazon Ergo, Muse-Spark-Open),
helped implement and run analyses, test code, prepare figures and
edit the manuscript in November–December 2026. We used the OpenAI
web interface (GPT-6.3 Astra and GPT-6.2 Astra) for secondary review
of the argument, code and results, numerical checks, proposed
sensitivity analyses, figure design and revisions to the text,
including the abstract. The authors take responsibility for
the manuscript and its conclusions.

= Data availability

#link("https://doi.org/10.5281/zenodo.25220683")[Zenodo (10.5281/zenodo.25220683)]
archives the analysis code, Lean formalization, summary tables and
alignment manifest at release `v2.0-biorxiv`, with the manuscript,
supplement and a combined PDF. The
#link("https://github.com/livingcodeslab/lewontin-paradox")[project repository]
holds the full commit history. The manifest lists public GenomeArk URLs
and SHA-256 checksums for all 1,053 raw input files. See
`docs/alignment-provenance.md` for retrieval and filtering instructions
and the availability of intermediate files.

= References

#text(size: 9pt)[
  #set par(leading: .55em, spacing: .44em)
  - Achaz G, Schertzer E (2023). Weak genetic draft and Lewontin's paradox. _bioRxiv_ 2023.07.19.549703. \
  - Charlesworth B, Jensen JD (2022). How can we resolve Lewontin's Paradox? _Genome Biol Evol_ 14: evac096. \
  - NatureServe (n.d.). NatureServe Explorer: _Spea bombifrons_, ELEMENT_GLOBAL.2.100558. #link("https://explorer.natureserve.org/")[explorer.natureserve.org] (accessed 13 December 2026). \
  - Corbett-Detig R et al. (2015). Natural selection constrains neutral diversity across a wide range of species. _PLOS Biol_ 13: e1002112. \
  - Ahuja JS et al. (2021). Repeated strand invasion and extensive branch migration are hallmarks of meiotic recombination. _Mol Cell_ 81: 4258. \
  - Qi Z et al. (2015). DNA sequence alignment by microhomology sampling during homologous recombination. _Cell_ 160: 856--869. \
  - Seol Y, Harami GM, Kovács M, Neuman KC (2019). Homology sensing via non-linear amplification of sequence-dependent pausing by RecQ helicase. _eLife_ 8: e45909. \
  - Karymov MA, Bogdanov A, Lyubchenko YL (2008). Single molecule fluorescence analysis of branch migration of Holliday junctions: effect of DNA sequence. _Biophys J_ 95: 1239--1247. \
  - Borgogno MV et al. (2016). Tolerance of DNA mismatches in Dmc1 recombinase-mediated DNA strand exchange. _J Biol Chem_ 291: 4928--4938. \
  - Lee JY et al. (2017). Sequence imperfections and base triplet recognition by the Rad51/RecA family of recombinases. _J Biol Chem_ 292: 11125--11135. \
  - Xu J et al. (2021). Mechanisms of distinctive mismatch tolerance between Rad51 and Dmc1 in homologous recombination. _Nucleic Acids Res_ 49: 13135--13149. \
  - Gupta RC et al. (1998). Polarity of DNA strand exchange promoted by recombination proteins of the RecA family. _PNAS_ 95: 9843--9848. \
  - Gupta RC, Folta-Stogniew E, Radding CM (1999). Human Rad51 protein can form homologous joints in the absence of net strand exchange. _J Biol Chem_ 274: 1248--1256. \
  - Gupta RC, Golub E, Bi B, Radding CM (2001). The synaptic activity of HsDmc1, a human recombination protein specific to meiosis. _PNAS_ 98: 8433--8439. \
  - Schweiger R et al. (2026). Long-read sequencing reveals pre-meiotic gene conversion in sperm. _Nature_ 657: 981--987. \
  - Gergelits V, Parvanov E, Simecek P, Forejt J (2021). Chromosome-wide characterization of meiotic noncrossovers (gene conversions) in mouse hybrids. _Genetics_ 217: iyaa013. \
  - Lee JY et al. (2015). Base triplet stepping by the Rad51/RecA family of recombinases during strand exchange. _Science_ 349: 977--981. \
  - Luo S-C et al. (2021). Identification of fidelity-governing factors in human recombinases DMC1 and RAD51 from cryo-EM structures. _Nat Commun_ 12: 115. \
  - Li R et al. (2019). A high-resolution map of non-crossover events reveals impacts of genetic diversity on mammalian meiotic recombination. _Nat Commun_ 10: 3900. \
  - Pálsson G et al. (2025). #link("https://doi.org/10.1038/s41586-024-08450-5")[Complete human recombination maps]. _Nature_ 639: 700--707. \
  - Porsborg PS et al. (2025). Long-read sequencing of primate testis and human sperm allows identification of recombination events in individuals. _Nat Commun_ 16: 10337. \
  - Buffalo V (2021). Quantifying the relationship between genetic diversity and population size suggests natural selection cannot explain Lewontin's Paradox. _eLife_ 10: e67509. \
  - Leffler EM et al. (2012). Revisiting an old riddle: what determines intraspecific variation? _PLOS Biology_ 10: e1001388. \
  - Romiguier J et al. (2014). Comparative population genomics in animals uncovers the determinants of genetic diversity. _Nature_ 515: 261--263. \
  - Singhal S, Leffler EM et al. (2015). Stable recombination hotspots in birds. _Science_ 350: 928–932. \
  - Kivikoski M, Rastas P, Löytynoja A, Merilä J (2022). Predicting recombination frequency from map distance. _Heredity_ 130: 114–121. \
  - Elferink MG, van As P, Veenendaal T, Crooijmans RP, Groenen MAM (2010). Regional differences in recombination hotspots between two chicken populations. _BMC Genet_ 11: 11. \
  - Peichel CL, Sullivan ST, Liachko I, White MA (2017). Improvement of the threespine stickleback genome using a Hi-C-based proximity-guided assembly. _J Hered_ 108: 693–700. \
  - Lewontin RC (1974). _The Genetic Basis of Evolutionary Change._ Columbia Univ. Press. \
  - Wiuf C, Hein J (2000). The coalescent with gene conversion. _Genetics_ 155: 451–462. \
  - Callaghan CT, Nakagawa S, Cornwell WK (2021). Global abundance estimates for 9,700 bird species. _PNAS_ 118: e2023170118. \
  - Greenspoon L, Krieger E, Sender R et al. (2023). The global biomass of wild mammals. _PNAS_ 120: e2204892120. \
  - Ricard D, Minto C, Jensen OP, Baum JK (2012--2023). RAM Legacy Stock Assessment Database v4.63. _Zenodo_ 10357891. \
  - Yang ZJ et al. (2026). Dynamics of daily vertical migration in mesopelagic fish communities across the Southern Ocean. _Proc. R. Soc. B_ 293: 20252264. \
  - Formenti G et al. (2026). The Vertebrate Genomes Project Phase I: a global reference genome resource. _bioRxiv_ 2026.06.24.732306. \
  - VGP (2025). vgp-trees: trees related to VGP (ROADIES v1.1.16b). #link("https://github.com/VGP/vgp-trees")[github.com/VGP/vgp-trees]. \
  - Upham NS, Esselstyn JA, Jetz W (2019). Inferring the mammal tree: species-level sets of phylogenies for questions in ecology, evolution, and conservation. _PLOS Biology_ 17: e3000494. \
  - McTavish EJ et al. (2025). A complete and dynamic tree of birds. _PNAS_ 122: e2409658122. \
  - Rabosky DL et al. (2018). An inverse clade-age--richness effect suffices to slow the diversification of ray-finned fishes. _Nat. Ecol. Evol._ 2: 1312. \
  - Rhie A et al. (2021). Towards complete and error-free genome assemblies of all vertebrate species. _Nature_ 592: 737--746. \
  - Cole F, Jasin M, Keeney S (2012). Preaching about the converted. _DNA Repair_ 11: 617. \
  - Lesecque Y, Mouchiroud D, Duret L (2013). GC-biased gene conversion in yeast is specifically associated with crossovers: molecular mechanisms and evolutionary significance. _Mol Biol Evol_ 30: 1409--1419. \
  - Liu H et al. (2017). Tetrad analysis in plants and fungi finds large differences in gene conversion rates but no GC bias. _Nat Ecol Evol_ 1: 1650. \
  - Halldorsson BV et al. (2016). The rate of meiotic gene conversion varies by sex and age. _Nat Genet_ 48: 1377--1384. \
  - Williams AL et al. (2015). Non-crossover gene conversions show strong GC bias and unexpected clustering in humans. _eLife_ 4: e04637. \
  - Narasimhan VM et al. (2017). Estimating the human mutation rate from autozygous segments reveals population differences in human mutational processes. _Nat Commun_ 8: 303. \
  - Boman J, Mugal CF, Backström N (2021). The effects of GC-biased gene conversion on patterns of genetic diversity among and across butterfly genomes. _Genome Biol Evol_ 13: evab064. \
  - Clessin A, Joseph J, Lartillot N (2025). Evolution of GC-biased gene conversion by natural selection. _Genetics_ 230: iyaf111. \
  - Clément Y, Sarah G, Holtz Y et al. (2017). Evolutionary forces affecting synonymous variations in plant genomes. _PLOS Genet_ 13: e1006799. \
  - Galtier N, Roux C et al. (2018). Codon usage bias in animals: disentangling the effects of natural selection, effective population size, and GC-biased gene conversion. _Mol Biol Evol_ 35: 1092–1103. \
  - Browning SR, Browning BL (2025). Estimating gene conversion rates from population data using multi-individual identity by descent. _Am J Hum Genet_. \
  - Masaki N, Browning SR (2025). Modeling the length distribution of gene conversion tracts in humans from the UK Biobank sequence data. _PLOS Genetics_ 21: e1011951. \
]
