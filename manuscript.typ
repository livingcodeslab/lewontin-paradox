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
  *Abstract.* Census estimates for the plains spadefoot toad and
  Antarctic lanternfish differ by over seven orders of magnitude, yet
  both have about 1.5% heterozygosity in their aligned cores. Across
  275 vertebrate taxa with census estimates, typical heterozygosity
  rises while the upper edge changes much less. We call this pattern
  Lewontin's Plateau. We propose that meiotic recombination could
  generate a limit on diversity: a GC-rich donor segment may support
  persistent pairing with newly synthesized DNA, favoring transmission
  of a contiguous haplotype. Single-site GC-biased gene conversion is
  its tractable limit; for an isolated polymorphism, mutation
  replenishes the alleles that biased transmission removes. Can an
  allele with no GC advantage of its own acquire a transmission bias
  from its surrounding sequence? Using observed heterozygote spacing
  and a human noncrossover tract distribution, we estimate that a
  modeled tract covering a GC-conserving site reaches a GC-changing
  difference on each side with median probability 0.21 across 514
  survey entries, compared with 0.09 under homogeneous random spacing.
  A minority of W/S variants have their local A/T allele on the
  GC-richer tract, but their frequency is not elevated above a
  conditional local-phase null. Whether repeated biased transmission
  reduces total diversity enough to explain the plateau remains open.
]

#text(size: 9pt, fill: luma(90))[Keywords: Lewontin's paradox of variation; nucleotide diversity; GC-biased gene conversion; effective population size; census size; vertebrate genomes; population genomics]

= Introduction

The plains spadefoot toad (_Spea bombifrons_) and the Antarctic
lanternfish (_Electrona antarctica_) differ roughly sixteen-millionfold
in estimated census size, yet both have about 1.5% heterozygosity in the
aligned core of their genomes. Each value measures differences between
the two phased assemblies of one individual. Their contrast poses the
question carried through this paper: how can typical diversity keep
rising with population size when its highest observed values change so
little?

The familiar neutral benchmark at low mutation-scaled diversity is
$E[pi] approx 4 N_e mu$. It concerns effective population size, whereas
the survey measures census size, $N_c$. Lewontin's question therefore
contains two distinct objects: the height of the upper edge and the
distribution of species below that height. We call the observed upper
edge *Lewontin's Plateau*. It is not a claim that typical diversity is
constant.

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
the two alleles may have different probabilities of transmission. We
use paired vertebrate assemblies to ask how often nearby differences
could participate in the same repair event and what additional
information their phase would provide. Genotype positions suffice for
spacing; local phase assigns neighboring GC alleles to the same or
opposite paths. This is a local comparative-pangenomic question, not a
requirement for a whole-genome graph or telomere-to-telomere
completeness. The present resource is mostly one pair per entry, not a
population pangenome for each species. The central question is whether
an allele with no GC advantage of its own can acquire a transmission
bias from the sequence surrounding it.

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
  from phased assemblies of individual vertebrates, plotted against
  estimated census size. A spadefoot toad and an Antarctic lanternfish
  lie near the same upper edge despite a difference of more than seven
  orders of magnitude in census size. The curve illustrates a candidate
  transition from approximately neutral scaling to saturation; its fitted
  upper scale is near 1.5%. Substituting census size for effective size
  places the rising limb too low for many small populations. The survey
  constrains the height of the upper edge more clearly than the location
  of the transition.],
) <fig_pi_vs_nc>

The descriptive curve in @fig_pi_vs_nc is
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$, with $mu = 10^(-8)$ and
$A = 0.01497$ estimated by a 99th-percentile fit weighted by
$log_(10) N_c$ (Methods). It is not a strict bound or a calibrated
prediction interval. Thirty-nine of 275 observations lie above it,
including all 19 below $N_c = 10^4$ and none of the 109 at or above
$10^7$. At _Spea_ it gives 0.89%, against the observed 1.64%; its
half-height is at $N_c approx 374,000$. The descriptive $10^4$ scale in
the binned analysis is a different quantity.

Typical diversity nevertheless continues to rise. The phylogenetic
regression of core heterozygosity on $log N_c$ has slope $+0.217$
($p = 1.8 times 10^(-25)$, $n = 275$; Table 1). We then allowed the slope
to vary across the distribution without imposing a plateau. Among the
256 observations with $N_c >= 10^4$, the equal-weight log–log slope
declines from $0.117$ at the median to $0.054$ at the 90th percentile
and $0.003$ at the 99th. Omitting either _Spea bombifrons_ or
_Tachyglossus aculeatus_ raises the last estimate to $0.043$. The pattern
supports a much shallower upper edge, with limited precision about its
exact slope; these exploratory regressions do not include phylogenetic
covariance.

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: center,
    table.header([*group*], [*n*], [*PGLS slope*], [*p*]),
    [all vertebrates ($log N_c$)], [275], [$+0.217$], [$1.8 times 10^(-25)$],
    [all vertebrates (log mass)], [411], [$-0.164$], [$3.6 times 10^(-4)$],
    [birds ($log N_c$)], [118], [$+0.119$], [$5.7 times 10^(-11)$],
    [birds (log mass)], [115], [$-0.466$], [$3.8 times 10^(-10)$],
    [mammals ($log N_c$)], [102], [$+0.338$], [$2.7 times 10^(-15)$],
    [mammals (log mass)], [112], [$-0.188$], [$0.142$],
    [ray-finned fishes ($log N_c$)], [31], [$+0.0829$], [$3.3 times 10^(-3)$],
    [ray-finned fishes (log mass)], [122], [$-0.0394$], [$0.177$],
  ),
  caption: [Independent-contrasts regressions of core within-individual
  heterozygosity on census size and body mass, on the official VGP Phase
  1 tree. Vertebrate rows exclude non-vertebrate entries; ray-finned
  excludes elasmobranchs, chimaeras and jawless fishes.
  `analysis/pgls_census_core.R`.],
) <tab_pgls>

The original pre-registered whole-alignment 90th-percentile test rose
significantly ($+0.065$ per decade, $p = 0.006$). The core maximum
analysis was exploratory. A rising quantile can remain below a slowly
changing limit; a conditional quantile and an endpoint are different
statistical objects.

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

== Sequence determines the lifetime of the interactions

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

We hypothesize that the sequence dependence of recombination
intermediate stability contributes to GC-biased gene conversion. Once an
invading strand has begun synthesis, a GC-rich donor may support more
persistent pairing between the newly synthesized strand and its
template. Greater resistance to disruption could allow additional
synthesis and increase the probability that donor-derived sequence
survives subsequent repair. Under this mechanism, the transmission
advantage arises from the physical properties of a contiguous sequence
and can extend to variants of any nucleotide class carried within it.

An individual SNP reports one coordinate of this larger event. A
GC-conserving allele can travel with a favored tract. Even an allele
that locally decreases GC can be favored when its haplotype has
properties that favor transmission. Reversing its phase relative to
those haplotypes reverses the predicted passenger advantage
(@fig_repair). We write W for A or T and S for G or C, and call the
observable preference GC-biased gene conversion (gBGC). The dashed line
in panel B is a qualitative prediction
for persistence at a fixed elapsed time after synthesis begins, with
other determinants matched; it is neither a measurement nor a fitted
function.

#figure(
  placement: top,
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
At stationarity of the mean, with zero-mean sampling noise conditional
on $f$,
$ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
      \/ (u delta) <= mu_(S arrow W) \/ (u delta). $
This is a bound on expected heterozygosity at a W/S site, not on every
generation, every species, or total heterozygosity. The analytic
argument is not part of the checked Lean library.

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
legacy W/S component is 1.27% (Spea). The fit is about 1.7 times the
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
  upper-quantile fit; Spea is the largest legacy W/S observation. With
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
mixture, the median opportunity is 0.490 across 514 core survey
entries, against 0.240 for the like-for-like homogeneous-random-spacing
reference. In the 191 screened census-bearing entries the medians are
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

The two leading species also have frequent two-sided opportunities:
0.277 for _Spea_ and 0.335 for _Electrona_, against entry-specific
random references of 0.176 and 0.164. Their census contrast does not
remove the local opportunity.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig4_phase.pdf", width: 100%),
  caption: [Tract opportunity, conditional on a tract covering a
  GC-conserving heterozygote. _A:_ probability of reaching at least one
  W/S difference; medians are 0.490 and 0.240 for the observed spacing
  and matched random reference. _B:_ probability of reaching a W/S
  difference on each side; medians are 0.213 and 0.088. Each point is
  one of 514 core survey entries, including non-vertebrates and one
  unresolved entry; they are not 514 independently sampled vertebrate
  species. Curves use each entry's core W/S mismatch density and the
  human tract-length mixture. These are modeled co-coverage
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

== Directional exposure of individual alleles

A nonzero $|D|$ says that a tract has a GC contrast; it does not say
which allele benefits. For each heterozygous variant $i$, we therefore
orient the contrast to one focal allele and estimate
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$. For an A/T or C/G
variant the absolute value is independent of the chosen allele. For a
W/S variant we orient to the local W allele, so $B_i > 0$ means that W sits on the GC-richer
tract and the tract-level direction opposes the single-site direction.
We also calculate the linear response
$B_i^"lin" = sum_j s_(i j) K(|x_i-x_j|)$ and a bounded response
$B_i^"sat" = D_i \/ (1+|D_i|)$ (Methods).

The expanded local-exposure analysis covers 125 explicitly
haplotype-labelled assembly pairs: 15 maternal/paternal and 110
haplotype 1/2 entries. Pseudohaplotype and other assembly classes are
not in this estimate; in particular, neither flagship species is in
these 125 entries. Across the entries, the median per-entry mean
absolute signed exposure for GC-conserving variants is 0.22. Their
median mean-squared signed exposure is 0.1004, against 0.1000 under the
conditional local null. That null preserves W/S positions, regional GC
counts, variant density and the focal W/S genotype while permuting
neighboring phase. Observed and null correlations with W/S density are
nearly identical ($rho = 0.870$ and $0.859$), so most of this exposure
is geometric. GC-conserving linear exposure is slightly higher than the
null (median 0.846 versus 0.834; Supplementary Tables).

The W/S response is not directional enrichment. The median sign
mean square is 0.748, against 0.747 under the conditional null, and
the linear mean square is 2.069, against 2.014. The W-on-GC-richer
fraction is 2.30% against 2.27% for the sign response and 7.41% against
7.34% for the linear response. Only 51 and 44 of the 125 entries have
a positive point-estimate contrast. Direction-concordant intervals are
negative more often than positive for both responses (Supplementary
Tables). Mean-square contrasts are response-dependent, so this is not
evidence for a GC transmission advantage.

Both flagship species are in the separate pseudohaplotype sensitivity.
Their W/S opposition fractions are slightly below their conditional
nulls: sign opposition is 4.05% against 4.23% for _Spea_ and 3.17%
against 3.27% for _Electrona_; their complete W/S fractions are 19.8%
and 11.9%. The class-stratified sensitivity gives the same qualitative
answer for 302 pseudohaplotype and 100 other pairs: median opposition
fractions are at or below their conditional nulls, and
direction-concordant intervals are negative more often than positive.
One pseudohaplotype pair and five other-class pairs contribute no
callable phase blocks. Assembly classes are not pooled.

A complementary question is whether the sequence around a W/S variant
reinforces the GC allele's local advantage even when it does not
reverse it. Because $K(0)=1$, the focal W allele contributes $-1$ to
its own linear response. Removing that contribution and orienting to
the S-bearing homolog gives
$R_i^"obs" = -1-B_i^"lin"$, with a matched null
$R_i^"null" = -1-(B_i^"lin")^"null"$. Under the human tract model, the
median paired excess $R_i^"obs"-R_i^"null"$ is positive in 112 of 125
haplotype-labelled entries, 279 of 301 pseudohaplotypes and 82 of 91
other-class entries. The median excess is 0.0088 weighted GC bases per
focal site in the haplotype-labelled class, and 0.0046 under the
matched complete-site restriction, where 113 entries are positive.
The excess is positive under all four tract-length models in 107 of
125 entries. Direction-concordant block-bootstrap intervals are
positive in 101 of 106 haplotype-labelled entries, 255 of 266
pseudohaplotypes and 79 of 86 other-class entries. This exploratory
reinforcement is a property of local haplotype organization, distinct
from reversal; shared ancestry, clustered mutation, regional GC
structure and assembly errors remain alternative explanations.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig05_exposure.pdf", width: 100%),
  caption: [Potential tract-mediated directional exposure of individual
  alleles. _A:_ distributions of per-site $|B_i|$ estimates for
  GC-conserving and GC-changing variants, with the local sign-permutation
  reference; bands are interquartile ranges across entries. _B:_ mean
  squared signed exposure against core W/S density, with the local
  permutation reference in grey. _C:_ the fraction of W/S variants whose
  local A/T allele is on the GC-richer tract, for sign and linear
  responses; this is the subset opposing the single-site direction.
  The sign calculation uses sampled-tract-complete sites; the linear
  calculation uses all callable core positions. The conditional null is
  not systematically exceeded.
  _D:_ sensitivity of the run-local linear response to the tract-length
  model, relative to the human mixture. Each point is one tract-model
  ratio for one of the 125 haplotype-labelled entries. Exposure is not a
  transmission measurement.],
) <fig_exposure>

= Discussion

If repair favors particular haplotypes, overlapping noncrossover tracts
could expose every nucleotide class to biased transmission. A
GC-conserving allele
can change its genealogical fate without changing its own base, and
repeated copying of local haplotypes could accumulate effects on
pairwise diversity across the genome. That is the biological extension
of the isolated-site calculation. The empirical plateau, the
stationary W/S bound, this tract-level hypothesis and the measured
opportunity for joint coverage are four distinct objects. A passenger
can switch backgrounds, and opposing phases can cancel. Near-parallel
class slopes are compatible with shared genealogies under several
mechanisms, including shared demography and background selection. To
explain the plateau, repeated biased transmission must ultimately limit
the accumulation of pairwise differences across both classes as
effective size grows. The opportunity and directional-exposure statistics measure the
configurations in which a tract-level mechanism could act; neither
quantifies transmission or the resulting reduction in diversity. The
conditional null reproduces the observed frequency of W alleles on
GC-richer tracts, so the present phase data do not supply positive
evidence for the proposed directional bias. Even real passenger bias
can cancel as linkage changes. Its long-term influence on genealogies
and the height of a genome-wide diversity limit still needs
quantitative explanation.

Lesecque et al. (2013) provide the closest prior test. In yeast
crossover tracts, the composition of terminal mismatches was more
informative than aggregate GC richness. That is a substantive challenge
to a simple total-GC rule, but it concerns crossovers rather than the
noncrossover mechanism proposed here. A useful discriminator holds the
outer mismatch types fixed and varies the internal GC contrast. A
phase-dependent passenger effect would challenge a model in which the
focal mismatch alone determines transmission. It would still be
compatible with several forms of context-dependent repair, and it would
not uniquely identify helicase-mediated D-loop stabilization.

The decisive comparison is a phase-swap of otherwise identical
backgrounds. An A/T polymorphism has two W alleles and a C/G
polymorphism has two S alleles, so a simple GC-counting rule gives
neither allele an intrinsic advantage. Under preferential tract
transmission, however, the focal allele's transmission can depend on
the GC contrast between the surrounding haplotypes. Reversing its phase
relative to those haplotypes should reverse the predicted advantage.
The strongest version places a W allele on the otherwise higher-GC
haplotype at a W/S mismatch: the locally disfavored allele can then be
transmitted as a passenger. The comparison must account for which
homolog initiates the break, donor and recipient orientation, local
mismatch identity, tract coverage and ascertainment, surrounding
sequence and mismatch density, and recombination pathway and event
class. This challenges models in which the focal mismatch alone
determines transmission. It does not uniquely identify helicase-mediated
D-loop stabilization among context-dependent mechanisms. Distinguishing
them requires transmission observations that resolve the participating
haplotypes.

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

Lewontin's paradox asks why diversity varies so little across enormous
differences in population size. Our survey suggests that the answer has
two parts. Typical diversity continues to rise, while the highest values
change much less. Sequence-dependent transmission during recombination
offers one possible explanation. For an isolated GC-changing
polymorphism, mutation opposing biased transmission gives a bound on
expected heterozygosity. Across the genome, the spacing of variants
gives frequent opportunities for this bias to affect neighboring
alleles. The remaining question is whether repeated biased transmission
shortens their shared genealogies enough to account for the height of
Lewontin's Plateau.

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

== VGP-500: within-individual diversity from phased assemblies

For each
species we take the two haploid (primary/alternate) assemblies of the same
individual and the precomputed whole-genome alignments
(#link("https://genomeark.org")[GenomeArk] pri/alt wave; dv/cg
PAFs), one file per direction. Each direction is reduced to a maximal
one-to-one syntenic backbone by SweepGA's plane-sweep filter
(#link("https://github.com/ekg/sweepga")[commit 018e4ce]; default
log-length-ANI scoring, 0.95 overlap tolerance, block chaining enabled,
`--num-mappings 1:1`), and the retained cg CIGARs
are censused for matches, mismatches, and indels, and $pi$ is computed on
target-consuming columns. Runs of $>= 20$ consecutive mismatches are
masked from both numerator and denominator (counted, never silent); the
median retained base coverage of each assembly is 69.7%. Both directions
are processed and averaged; the per-pair forward/reverse discrepancy
(median 1.2%) is reported as QC. Triage removes non-heterozygosity
comparisons and sets aside segmental-duplication-screen candidates,
biosample-unconfirmed pairs, and direction-inconsistent pairs to a
sensitivity set. Pipeline:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/vgp500_pi.py")[analysis/vgp500\_pi.py];
all per-pair artifacts carry SHA-256 provenance.

The 527 pairs give 515 survey entries: 503 named vertebrates, 11 named
non-vertebrates and one unresolved entry. Both directions were processed
for 523 pairs. The primary table has 463 rows (462 named plus the
unresolved entry); 52 named labels are outside it by triage. Its 279
census-bearing rows reduce to 275 with legacy compartment estimates.
Four named census-bearing species lacking those estimates are recovered
in current-PAF windows and retained as an alignment sensitivity, not
silently added to the legacy core tables. The 275 fitted observations
include named subspecies as separate assembly entries. Primary and
alternate paths provide local phase, but collapse, polishing and
misassembly can create or obscure differences (Rhie et al. 2021). In
particular, _Canis lupus_ and _C. l. baileyi_ share the display label
"Canis lupus" but have distinct alignments and tree tips; full species
labels, not the short plotting name, are the join keys. Leave-one-out
removes one full entry at a time, and a shared census estimate is not
treated as a shared assembly.

== Two-compartment partition

Every 1 Mb window of every direction is
classified, species-relative, into orthologous core (density at or below
2× the species' median), fast fringe (density above that and transition
fraction within 0.05 of the species' low-density baseline), or saturated
junk (dense and transversion-heavy); 100 kb windows are computed as the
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
and are weighted by bin size; both the original whole-alignment series
and the screened core series are reported separately. Census-threshold
slopes, matched-alignment fits and the proxy-crossover calculation are
implemented in `analysis/edge_sensitivity.py`, with outputs in
`results/vgp500/v1/swdef_audit/edge_sensitivity/`. The 99th-percentile
leave-one-out range is a sensitivity interval, not a sampling-confidence
interval.

== Conversion-rate parameterization

The two conversion-rate estimates have different ascertainment and
denominators. Halldorsson et al. (2016) report 7.0 SNP noncrossover
conversions per megabase per generation in an Icelandic pedigree set,
which is $7.0 times 10^(-6)$ per base per generation. Narasimhan et al.
(2017) report $8.75 times 10^(-6)$ per base per generation from
autozygous segments in exome-sequence data. They are endpoint
sensitivities, not a confidence interval or two exchangeable
measurements of one genome-wide rate. Likewise, the GC transmission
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

The opportunity calculation repeats no
alignment generation. It is a second, read-only pass over the same
exact-1:1 PAFs and assemblies used for $pi$, implemented in
`analysis/vc_count_tract.c`; a direction's histogram is accepted only
if its `matches`, `mismatches` and `target_cols` reproduce the committed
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
$q(a,b)$; directions and then pairs are pooled by the same weights. One
assembly pair has no resolved species label and is retained as `?`, not
assigned a clade. The full tract table has 515 entries; one named entry
has no classifiable current-PAF core windows, leaving 514 core entries.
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

The phase pilot reused the same one-to-one PAFs and current-PAF core
masks without realignment. At each W/S difference $j$, $s_(i j) = +1$
if the query carries G/C and $-1$ if the target does. A sampled tract
containing focal variant $i$ has $D_i = sum_j s_(i j)$, the GC-count
contrast between the two haplotypes. For a W/S focal variant we orient
$D_i$ to the local W allele, written $D_i^W$, so a positive value puts
W on the GC-richer tract. For A/T and C/G variants the homolog label is
arbitrary and we use $|B_i|$.

For the sign response, the directional exposure is
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$, or the corresponding
W-oriented quantity for a W/S variant. We also report the saturated
response $B_i^"sat" = D_i \/ (1+|D_i|)$ and the linear response
$B_i^"lin" = sum_j s_(i j) K(|x_i - x_j|)$, where $K$ is the same tract
kernel used for co-coverage. The linear sum uses callable core differences in the
same PAF record, with no tract-span rejection; it is a run-local
approximation because differences beyond a callable run and in masked
sequence are not observed. Edge margins of 5 and 20 kb change it
substantially and are reported as sensitivity analyses, not hidden.
For the sign and saturated responses, the full tract must lie in one
contiguous, unmasked, ungapped core run of one record. Missing or
ambiguous sequence, indels, non-core windows and record boundaries
break a run.

The sign and saturating responses are estimated from 16 independent
draws per component per site, stratified by component and combined with
the length-biased weights $f_j m_j \/ E[L]$. Their mean square is
estimated from cross-products between distinct draws, avoiding the
upward bias of squaring a one-draw mean. Per-site $|B_i|$ histograms
remain finite-draw estimates and are described separately from the
mean-square statistic. A fixed-site comparison of first-16 and all-64
draws on 15 parent entries leaves the principal W/S sign-mean-square
and both opposition contrast signs unchanged; two C/G sign-mean-square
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
The quantity is computed from existing sufficient statistics, so it
needs no new alignments or C-probe draws. Its block uncertainty uses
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
across entries are 7–77% and 9–81%. Censoring is part of the estimand,
and inferred components are never silently reweighted after selection.

The local-null model permutes the signs of W/S differences within blocks
of 20 consecutive W/S variants inside 5-Mb genomic blocks. It preserves
W/S positions, variant density, regional GC counts and the focal
genotype, while destroying phase order at that scale. A separate
independent fair-swap reference is retained for the earlier pair-sign
summary. The conditional exchange returns the original focal label to
its destination, including when the exchanged signs are equal.
Null-block sizes 5, 20 and 100 give the same qualitative contrasts on
the 15-entry pilot. Uncertainty is estimated by resampling 5-Mb blocks
within each assembly pair and alignment direction (200 replicates);
reciprocal directions are not treated as independent biological blocks.
We report entry-direction intervals and a conservative concordance
count: every available direction for an entry must exclude zero with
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
neutral-plus-gBGC expectation is the one-parameter W/S-stratum curve
$H(N_c) = 4 N_c mu \/ (1 + 4 N_c u delta)$ at $mu = 10^(-8)$. For a
chosen set of species, a one-sided fit requires $pi_(c h,i) <=
H(N_(c,i))$ for every species; because $H$ decreases in $u delta$, the
tightest such curve has the largest admissible value,

$ u delta <= mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)) quad "for every" i, $

and the optimum is the minimum right-hand side over the set. The
all-census fit is infeasible: 33 species (20 screened) have
$pi_(c h) > 4 N_c mu$, so no positive $u delta$ exists. Dropping the
33 witnesses does not restore a global fit—the tight fit over the
remaining 242 species is $u delta = 3.35 times 10^(-7)$, with W/S
ceiling 0.0298, $4.2 times$ *below*
the measured central $u delta = 1.40 times 10^(-6)$ and $4.2 times$
*above* the central ceiling 0.0071; mid-census species constrain it.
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

Actual $N_c$ values are compiled from global abundance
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
the original is not rewritten. The pre-registered flat-slope falsifier
*fired* for the q90 estimand ($+0.065$ per decade, $p = 0.006$): the
q90 envelope rises. The per-bin maxima and free-tail slopes are *post hoc*
diagnostics, not confirmatory limit claims; both facts are stated and no
confirmation is claimed. The amendment records the factor-2
normalization restatement (with its height budget and the
u-underestimation direction-of-effect warning), the pairwise-relative
estimand, the post hoc declarations (including the two-compartment
partition's supersession of the flag-and-exclude rule), P3 (the GC3 cut,
superseded by the stratified framework) and P4 (the PSMC block), and the
data-integrity records (row-eroded `all.tsv`; the exact named-label count
of 503 vertebrates; and triage-not-junk-filter).

== Formalization

The 19-module Lean 4 library machine-checks the balance's algebra, the
asymmetric-mutation bounds and a per-mismatch orientation-invariance
result, with no `sorry` and one imported probabilistic hypothesis, the
Kingman mean coalescence time. `PhaseReversal` stipulates a per-mismatch
GC-resolution probability and proves its expected-GC-gain algebra. It
does not prove sequence-dependent D-loop survival, preferential
transmission of higher-GC haplotypes, or the phase-dependent passenger
prediction in @fig_repair. It does not establish an all-class genomic
ceiling or tract-level genealogical coupling. The module inventory,
proof boundary and CI procedure are in Supplementary Methods.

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

= Data availability

All analysis code, the machine-checked Lean formalization, and per-species
result tables are archived at
#link("https://github.com/livingcodeslab/lewontin-paradox")[github.com/livingcodeslab/lewontin-paradox]
(with SHA-256 provenance). The windowed class censuses and raw alignment
data are available from the corresponding author on reasonable request.

= References

#text(size: 9pt)[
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
