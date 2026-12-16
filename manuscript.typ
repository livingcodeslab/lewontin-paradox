// Lewontin's Plateau
// Draft manuscript.  Math is inlined where feasible; the full machine-checked
// argument is in the Lean 4 library at lean/src/LewontinParadox/.

#set page(paper: "us-letter", margin: (x: 0.95in, y: 0.95in), numbering: "1")
#set document(title: [Lewontin’s Plateau], author: ("Erik Garrison", "Shuo Cao", "Farnaz Salehi"))
#set page(header: context {
  if counter(page).get().first() > 1 {
    set text(size: 8.5pt, fill: luma(78))
    [#emph[Lewontin’s Plateau]#h(1fr)Garrison, Cao and Salehi]
    v(4pt)
    line(length: 100%, stroke: 0.4pt + luma(178))
  }
})
#set text(font: "New Computer Modern", size: 11pt)
#set par(justify: true, leading: 0.72em, first-line-indent: 1.2em, spacing: 0.85em)
#set heading(numbering: "1.")
#show heading.where(level: 1): set text(size: 13pt, weight: "bold")
#show heading.where(level: 2): set text(size: 11.5pt, weight: "bold")
#show heading: set text(hyphenate: false)
#show heading: set block(above: 1.25em, below: 0.65em, sticky: true)

#show link: it => text(fill: rgb("#1a5276"), it)

// figures: a caption is a label, not a section
#set figure(numbering: "1", supplement: [Figure], gap: 0.9em)
#show figure.caption: set text(size: 9.5pt)
#show figure.where(kind: image): set figure(supplement: [Figure])
#show figure.where(kind: table): set figure(supplement: [Table])

#show figure.caption: set par(justify: false, first-line-indent: 0em, leading: 0.6em)
#show figure.caption: it => align(left)[
  #strong[#it.supplement~#it.counter.display(it.numbering):] #it.body
]
#show figure.caption: set text(hyphenate: false)

#align(center)[
  #text(size: 19pt, weight: "bold")[
    Lewontin's Plateau
  ]
  #v(0.5em)
  #text(size: 11pt)[Erik Garrison, Shuo Cao, Farnaz Salehi]
  #v(0.2em)
  #text(size: 9pt, fill: luma(90))[
    Department of Genetics, Genomics and Informatics, University of Tennessee
    Health Science Center, Memphis, TN, USA
  ]
  #v(0.35em)
  #text(size: 9pt, fill: luma(65))[
    Correspondence: E. Garrison, #link("mailto:egarris5@uthsc.edu")[egarris5\@uthsc.edu] #h(0.22em) · #h(0.22em)
    #link("https://orcid.org/0000-0003-3821-631X")[ORCID 0000-0003-3821-631X] #h(0.22em) · #h(0.22em)
    #link("https://github.com/livingcodeslab/lewontin-paradox")[Code and Lean 4]
  ]
]
#v(0.6em)

#block(width: 100%, inset: (y: 0.7em), stroke: (top: 0.5pt + luma(130)))[
  #set text(size: 10.5pt)
  #set par(first-line-indent: 0pt, spacing: 0.96em)
  *Abstract.* The plains spadefoot toad and Antarctic lanternfish differ
  roughly sixteen millionfold in estimated abundance, yet both have
  about 1.5% heterozygosity in their aligned genome cores. Across 275
  vertebrate taxa, typical heterozygosity rose with census size. The
  upper edge, which we call Lewontin’s Plateau, rose more slowly. Its
  slope depended on taxon sampling and census range.

  In exploratory fits, this pattern extended to variants that preserve
  guanine and cytosine (GC) content. At GC-changing sites, mutation
  opposing GC-biased gene conversion can bound expected heterozygosity
  at equilibrium regardless of effective population size. At a C/G
  site, neither allele has a direct advantage. Could the surrounding
  sequence confer one?

  A GC-richer template might sustain pairing longer after synthesis
  begins, favouring transmission of neighbouring alleles. Using paired
  assemblies and a human tract-length model, we estimated how often
  tracts covering GC-conserving variants reached a GC-changing
  neighbour. Across 514 entries, the median probability was 49%, versus
  24% under random spacing. Linked transmission reduced GC-conserving
  diversity in a three-site simulation with synthetic rates. In a
  separate model with strong bias, mean time to common ancestry remained
  about 20% below the neutral expectation as population size doubled.
  Whether linked transmission can limit total diversity remains open.
]

#text(size: 9pt, fill: luma(60))[*Keywords*#h(0.4em)Lewontin’s paradox; heterozygosity; pangenomics; population size; GC-biased gene conversion; genetic linkage]

= Introduction

The plains spadefoot toad (_Spea bombifrons_) and the Antarctic
lanternfish (_Electrona antarctica_) differ roughly sixteen-millionfold
in estimated census size, yet both have about 1.5% heterozygosity in
their aligned genome cores. Each heterozygosity estimate comes from
comparing paired assemblies of one individual. How can typical
diversity rise with census size while the highest observed values
change so little? We call the shallow upper edge *Lewontin's Plateau*.

At low mutation-scaled diversity, neutral theory gives
$E[pi] approx 4 N_e mu$, where $N_e$ is effective population size and
$mu$ the mutation rate. Our survey estimates census size $N_c$
instead. Lewontin's question @lewontin1974 therefore contains two distinct
objects: the height of the upper edge and the distribution of species
beneath it. We ask whether
the edge reflects a limit approached as effective size grows.

Linked selection, reproductive skew, population structure and weak
genetic draft can reduce $N_e$ below $N_c$, lowering diversity in ways
that depend on demography and genomic context @buffalo2021
@corbettdetig2015 @charlesworth2022 @achaz2023. These processes help
explain why species fall below the neutral census-size expectation but
do not by themselves identify a nearly size-independent upper boundary.
We examine whether biased transmission during recombination could
supply such a boundary while leaving the initial rise intact.

Even if conversion favouring guanine and cytosine (GC) drives A and T
to low frequency, variation between C and G can remain
@charlesworth2022[“Biased Gene Conversion”]. Neither allele has a
direct advantage under that rule, but the sequence around the site
can differ between homologues. If those differences affect the fate
of a repair intermediate, one allele may be transmitted more often
than the other.

Paired vertebrate assemblies reveal nearby differences and, where
phase is resolved, show which alleles share a homologue. A single
pair can reveal combinations available to repair, not their population
frequencies. Can biased transmission at one site reduce diversity at
another? If so, does the reduction strengthen enough as population
size grows to limit total diversity?

= What a diversity limit would require

What could slow the neutral rise $E[pi] approx 4 N_e mu$ while
heterozygosity is still only a few per cent?

Write W for A or T and S for G or C. At an isolated GC-changing (W/S)
site, mutation at rate $mu_(S arrow W)$ restores W while biased
conversion favours S. Conversion covers the site with probability $u$
per generation; among covered events, the chance of transmitting S
exceeds one half by $delta$. At stationarity of the mean, our fixed-rate
model gives an $N_e$-independent bound on expected W/S-site
heterozygosity
$ E[H_(W\/S)] <= frac(mu_(S arrow W), u delta). $
We derive the bound below.

To illustrate a possible transition from a neutral rise to a limit in
total heterozygosity, we use the descriptive curve
$ H(x) = frac(4 mu x, 1 + (4 mu x) \/ A). $
It follows $4 mu x$ at small $x$
and approaches the fitted height $A$ at large $x$. In @fig_pi_vs_nc we
set $x = N_c$, substituting estimated census size for effective size.
That substitution can shift the apparent bend. The isolated-site bound
does not predict this curve or say whether total diversity levels off,
let alone at what height.

= The empirical plateau

The toad and lanternfish sit near the same upper edge in @fig_pi_vs_nc,
but far apart on the census axis. _Spea bombifrons_ has 1.643% core
heterozygosity at an estimated 550,000 individuals; _Electrona
antarctica_ has 1.497% at about $8.83 times 10^(12)$ individuals.
The census estimates differ in precision. The toad's is the midpoint
of NatureServe's 100,000--1,000,000 category, though the population may
exceed one million. The lanternfish estimate comes from a Southern
Ocean model, with 95% CI 6.46--12.32 trillion @yang2026. Their census
ratio is illustrative, not exact. Across the survey's broad cloud, the
upper edge varies much less with census size than the median.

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

Fixing the mutation rate at $10^(-8)$, we fitted the curve's height to
the upper tail of all 275 observations, weighting by log census size.
The fitted height of 1.497% is not a strict bound or a calibrated
prediction interval. Thirty-nine of 275 observations lie above the
curve, including all 19 below $N_c = 10^4$; none of the 109 at or above
$10^7$ do. The curve reaches half-height at $N_c approx 374,000$ and
gives just 0.89% at _Spea_'s census, against 1.64% observed. The fitted
scale depends on which taxa have census estimates: _Coilia mystus_
(1.954%) and _Nannobrachium achirus_ (1.757%) both exceed it but are
outside the census sample.

Typical diversity rises with census size: the phylogenetic regression
of log core heterozygosity on $log N_c$ has slope $+0.217$
($p = 1.8 times 10^(-25)$, $n = 275$; Supplementary Table S20).
Because the fitted curve has a horizontal asymptote by construction, we
also estimated quantile slopes directly, without assuming that the upper
edge flattens. Among the 256 observations with $N_c >= 10^4$, the
equal-weight log–log slope drops from $0.117$ at the median to $0.054$
at the 90th percentile and $0.003$ at the 99th.

The last estimate rises to $0.043$ if we omit either _Spea bombifrons_
or _Tachyglossus aculeatus_. With a census cutoff of $10^7$ rather than
$10^4$, 109 entries remain; the slopes are 0.104 at the median and 0.095
at the 99th percentile. Only about one observation lies in the top 1%
of a sample that size. The upper edge looks shallow over the broader
range, but its slope depends on a few entries and on the range itself.

The shallow upper edge extends to GC-conserving differences. Among the
256 entries with $N_c >= 10^4$, the log–log slope for GC-conserving
(A/T or C/G) diversity falls from 0.150 at the median to 0.018 at the
99th percentile. For GC-changing (W/S) diversity it falls from 0.114 to
0.003 (Supplementary Table S21). All these quantile fits are exploratory
and omit phylogenetic covariance. The component fits are an internal
check: their slopes and the total slope come from separate regressions
on the same genomes and are neither additive nor independent replications.

Our original plan predicted a flat high-census segment. A subsequent
test of the survey's binned 90th percentile gave a positive slope
($+0.0655$ per decade, $p=0.006$). The core-maximum analysis was
exploratory. A rising quantile can approach a limit from below.

A limit need not erase the initial rise. We ask whether meiotic break
repair could balance mutation and the loss of variation at a level
that becomes nearly independent of effective population size. Even
without an exchange of chromosome arms, repair can change the sequence
inherited across a short tract.

= A physical model of biased transmission

At a C/G site, a conversion bias towards GC gives neither allele a
direct advantage. But the DNA around those alleles may differ at
several other sites. Paired assemblies locate those differences and,
where phase is resolved, show which alleles lie together. Could repair
give one allele an advantage by favouring transmission of the whole
stretch that carries it?

At a resected meiotic double-strand break, a single-stranded tail
invades a homologous duplex, forms a D-loop and primes synthesis.
The extended strand can disengage, reinvade and extend again, even
on a different template. Noncrossovers keep the original flanks;
crossovers share early intermediates but proceed through branch
migration and junction resolution. High-resolution yeast tetrads
support repeated invasion in both outcomes @ahuja2021. The inherited
tract records only what survived.

== The persistence hypothesis

After synthesis begins, a new strand might stay paired longer with a
GC-richer template, all else equal. If further synthesis follows and
the extra DNA survives repair, neighbouring alleles could gain a
transmission advantage together.

GC-biased gene conversion (gBGC) favours S (G or C) over W (A or T)
at W/S differences. A tract preference, beyond mismatch-specific bias
and ordinary co-copying, could also favour a GC-conserving passenger
or even W (@fig_repair).

#figure(
  placement: top,
  gap: 1.2em,
  image("results/vgp500/v1/figs/fig02_theory.pdf", width: 100%),
  caption: [#set text(size: 9.85pt)
  A physical hypothesis for tract-level GC-biased transmission.
  _A:_ resected-end invasion, synthesis, D-loop disassembly and
  reinvasion, followed by annealing and noncrossover repair; branch
  migration and Holliday-junction resolution are the related
  crossover pathway. Strand polarity and the recipient, donor and newly
  synthesised DNA are distinguished. Pathway after
  #cite(<ahuja2021>, form: "prose").
  _B:_ lower- and higher-GC donor extensions have three and five G·C
  pairs in the nine-base copied segment. Gold marks the GC-conserving
  A/T variant. Conditional on synthesis having begun, the dashed line
  predicts greater persistence of the higher-GC paired segment at a
  fixed elapsed time, with other determinants matched; it is a
  hypothesis, not data or a fitted relationship. _C:_ the three diploid
  examples have the same unphased genotypes and spacing. Under
  preferential transmission of the complete higher-GC tract, ATT/GAC
  favours A at the central GC-conserving site, AAT/GTC favours T, and
  ATC/GAT supplies no direction from GC count. Sequence order, mismatch
  structure and stacking can still differ in the last example. These
  are conditional predictions for a tract-level mechanism, not
  measurements of transmission.],
) <fig_repair>

In panel C, the three diploids share unphased genotypes (A/G, A/T,
T/C), spacing and total GC. If the GC-richer tract is preferred, swapping
the central alleles switches the favoured passenger. A flanking swap
gives each homologue one GC gain, erasing the count contrast.
Preferential copying of GCT over ATG would favour T over G at the
third site despite a net gain of one GC base across the tract.
`PhaseReversal.lean` proves orientation invariance for a stipulated
per-mismatch resolution probability, not these tract-level predictions.

Sequence-dependent processing has precedents. Short Rad51 recognition
intermediates last longer as the paired microhomology's melting
temperature rises @qi2015; homology recognition and strand exchange
stabilise successive base triplets @lee2015 @lee2017. Bacterial RecQ
unwinds less stable DNA more readily and pauses at stable regions; its
HRDC domain amplifies the pauses @seol2019. Whether meiotic repair
behaves similarly is open. GC pairs can prolong Holliday junction
residence during migration @karymov2008; RAD51 and DMC1 tolerate
mismatches differently depending on identity, position and distribution
@borgogno2016 @luo2021 @xu2021.

#block(breakable: false)[
GC-rich pairing may stabilise intermediates even as GC-rich duplexes
resist opening for invasion. In human DMC1 and RAD51 studies, substrate
GC can affect homologous pairing and productive strand exchange
differently @gupta1998 @gupta1999 @gupta2001. GC count does not set the
energetics, and longer pairing need not increase transmission. The net
bias reflects the whole pathway; its sign needs testing. Equal-length,
gap-free homologues differing only at A/T or C/G sites can have identical
GC counts; direction then requires an independently motivated asymmetry,
perhaps in sequence order.
]

Let $T_D$ measure time from extension initiation ($t = 0$) to D-loop
disruption. For parental sequences, phase and event conditions $C$
(including focal-site coverage), persistence at elapsed time $t$ is
$ S(t | C) = P(T_D > t | "extension initiated", C). $
Fix the compared donor intervals before extension, matching initial
extension length; computing GC over the tract ultimately copied would
define the predictor through the survival outcome itself.

== From repair histories to the isolated-mismatch limit

For each inherited sequence $H$, normalise the probability weight
$w(H | C)$ of the repair histories producing it:
$ P(H | C) = frac(w(H | C), sum_(H') w(H' | C)). $
Transmission of S at a covered W/S heterozygote $i$ has probability
$ b_(i)(C) = sum_(H: H_i in {"G","C"}) P(H | C). $
Averaging $b_(i)(C)$ over sampled contexts gives $b$ and conditional
excess $delta = b - 1/2$. With one informative difference, the alternatives reduce to W and
S: the analytically tractable marginal limit of the physical model.
Unbiased conversion can change associations among
sites but not expected allele frequencies (Supplementary Theory).

With per-generation noncrossover coverage $u$ of a W/S heterozygote,
the per-generation excess is $d = u delta$ and the genic coefficient
$s = 2d$. The product assumes that coverage and conditional bias combine across
sampled contexts on the same sampling unit, and does not distinguish a
converted marker from a complete meiosis (Methods).

With fixed rates, W-allele frequency $f$ has mean update
$ E[Delta f] = mu_(S arrow W)(1-E[f]) - mu_(W arrow S)E[f]
      - 2 u delta E[f(1-f)]. $
At stationarity of the mean, with $u delta > 0$ and zero-mean sampling
noise conditional on $f$,
$ E[2 f(1-f)] = frac(mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f], u delta)
      <= frac(mu_(S arrow W), u delta). $
Lean verifies this implication on a finite state space. The
$N_e$-independent bound concerns expected W/S-site heterozygosity at
these rates, not individual generations, all species or total diversity.

With symmetric mutation, weak bias and low diversity, heterozygosity
approaches $4 N_e mu$. The population-scaled bias increases with $N_e$,
with crossover $N_e^* approx 1\/(4u delta)$. With weak drift and W rare,
$f^* approx mu_(S arrow W)\/(2u delta)$ and
$E[2f(1-f)] approx mu_(S arrow W)\/(u delta)$. We use
$H(N_e) = 4 mu N_e \/ (1 + 4 mu N_e \/ B)$, with
$B = mu\/(u delta)$, only as a smooth interpolation. The actual
transition and the behaviour of total diversity remain open.

== How close is the single-site calculation?

Taking the midpoints of the human conversion-coverage and transmission-bias
estimates gives $u = 7.875 times 10^(-6)$ and $delta = 0.178$. With
$mu_(S arrow W) = 10^(-8)$, these values yield an expected heterozygosity
bound of 0.71% and a crossover near $N_e = 178,000$. This central W/S scale
is not an empirical bound: the observed GC-changing component exceeds it
in 23 of 275 census entries (@fig_single_site). The exploratory
upper-quantile fit puts the GC-changing scale at 1.22%, about 1.7 times
the central scale. In the census sample, _Spea_ has the largest observed
GC-changing component, 1.27%. The fitted scale falls within the wider
sensitivity interval (0.4--1.8%) but outside the interval from separate
conversion and bias point estimates (0.635--0.812%). The gap between
the fitted and central scales remains unexplained.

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

= Linked variation: opportunity, phase and transmission

== GC-changing and GC-conserving diversity rise together

In phylogenetic regressions on screened cores ($n = 192$), slopes per
decade of $N_c$ were $+0.131$ for GC-changing and $+0.125$ for
GC-conserving diversity. In fishes, mammals and birds, GC-changing diversity scaled almost
one-to-one with the effective-size proxy $N_(e,c o) = pi_(c o)\/(4mu_(c o))$
derived from GC-conserving diversity.

The lack of selective flattening limits the single-site explanation of
typical diversity but leaves the high-$N_e$ prediction untested.
With $mu_(c o) = 10^(-8)$, the largest screened $N_(e,c o)$ is 94,692,
below the central crossover of about 178,000. The multiplier $mu_(c o)$
lacks independent calibration. It cancels from log slopes, yet lowering
it to $2 times 10^(-9)$ puts 30 entries above the central crossover and
9 above the fitted-W/S crossover.

A change in local genealogies could affect both components yet vanish
from their ratio. Parallel slopes cannot distinguish biased tract
transmission from shared demography or background selection.

== The reach of a repair tract

How often does a noncrossover tract covering a GC-conserving
heterozygote reach a W/S neighbour? Conditioning on coverage favours
longer tracts. For tract length $L$, the probability of reaching
distance $d$ is $K(d) = E[(L-d)_+] \/ E[L]$. If the nearest W/S
neighbours flank the site at distances $a$ and $b$, the probability of
reaching at least one is $q_"any" = K(a) + K(b) - K(a+b)$.

Under the human tract-length mixture (@fig_tract_opportunity), median
$q_"any"$ across 514 core survey entries was 0.490 for observed
spacing (binned distances) versus 0.240 for homogeneous random spacing
at matched W/S density. Among 191 screened census-bearing entries the
corresponding medians were 0.471 and 0.242.

The term we subtracted to avoid double counting is the probability
that a contiguous tract reaches both neighbours, $q_"both" = K(a+b)$.
In a GC count, their S alleles reinforce each other on the same
homologue and cancel on opposite homologues. Since $q_"both"$ misses
multiple differences confined to one side, it gives a lower bound on
modelled multi-W/S opportunity.

All 514 two-sided estimates exceeded their entry-specific random
references. Median $q_"both"$ was 0.213 (quartiles 0.179 and 0.262)
versus 0.088 under random spacing; the median within-entry ratio
$q_"both" \/ q_"any"$ was 0.434. In the screened subset, median
$q_"both"$ was 0.202 versus 0.089. For _Spea_, $q_"both"$ was 0.277
versus 0.176 under random spacing; for _Electrona_, 0.335 versus 0.164.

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
  horizontal axis. Both use the same human tract-length mixture. These are modelled co-coverage
  probabilities, not transmission probabilities or estimates of lost
  diversity.],
) <fig_tract_opportunity>

The two-sided median was 0.110 with the short component alone and
0.375 with a 2% long component. Under the primary mixture, conservative
and permissive integer bin edges gave 0.190 and 0.241, respectively.
These are sensitivities, not confidence intervals (Supplementary Results). The draw-level window pilot is summarised in Supplementary Results.

== Which allele shares the GC-richer tract?

To separate phase from spacing, we permuted phase locally in 125
haplotype-labelled pairs (15 maternal/paternal, 110 haplotype 1/2),
preserving variant positions, regional GC counts and the focal genotype
within each entry (@fig_exposure).

For a tract $T$ covering variant $i$, let $D_i$ be the GC count on the
focal allele's haplotype minus that on the other. The sign response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$ measures how
consistently the focal allele lies on the GC-richer tract. The linear
response $B_i^"lin"$ measures the expected GC-count difference within
the callable run. Both describe exposure. Measuring transmission
requires repair products.

At GC-conserving sites, either focal allele gives the same $|B_i|$
(median entry mean 0.222). The mean square tracked local W/S density
similarly before permutation (median 0.1004, Spearman $rho = 0.870$)
and afterwards (median 0.0999, $rho = 0.859$). Much of the modelled
exposure thus reflects spacing.

*Reversal.* At W/S sites a positive W-oriented response would favour W
under the corresponding tract rule, reversing the single-site
prediction. The sign response required sufficient complete tracts
(median retention 53% of W/S sites). The median reversal fraction was
2.30% versus 2.27% under permutation; 51 of 125 entries exceeded their
own null. For the linear response, using all callable W/S sites, the
medians were 7.41% versus 7.34%; 44 entries exceeded their null.

*Reinforcement.* Do neighbours add to the GC advantage of S?
Removing the focal W's $-1$ contribution and orienting the linear
response to S gives $R_i = -1-B_i^"lin"$. We averaged observed minus
permuted $R_i$ over each entry's W/S sites. This excess was positive
in 112 of 125 entries (median 0.00884 weighted GC bases per focal site;
interquartile range 0.00305--0.01739) and in 107 under all four tract
models. Of 125 pairs, 101 had 95% genomic-block bootstrap intervals
entirely above zero in every available alignment direction, five
entirely below and 19 unresolved.

The excess was greater where the sign response retained a smaller
fraction of sites ($rho = -0.560$). Restricting observed and permuted
estimates to those sites nearly halved the median to 0.00459, yet 113
of 125 entries showed positive excess. Shared ancestry, clustered
mutation, regional GC structure or assembly error could produce this
pattern.

In sensitivity analyses, 279 of 301 pseudohaplotype and 82 of 91 other
entries showed positive excess. Sign reversal fractions fell slightly
below local nulls in both flagship pseudohaplotypes: _Spea_ (4.05%
versus 4.23%; 19.8% of W/S sites retained) and _Electrona_ (3.17%
versus 3.27%; 11.9% retained).

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig05_exposure.pdf", width: 100%),
  caption: [Local phase and modelled tract exposure in 125 haplotype-labelled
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

== What human pedigrees show

In Icelandic pedigrees @palsson2025, we selected 459 noncrossovers in
which a W/S and a GC-conserving marker copied the same source. The 286
events transmitting the S-linked passenger were therefore exactly those
transmitting S.

Selecting 33 events by their flanking markers let us observe both
copying and retention at the middle marker. In 20 events the middle
allele on the GC-richer background was transmitted, versus 21.3 expected
from randomly pairing observed flank sources and middle-marker copying
outcomes (Supplementary theory, “Conditional co-transmission in human
noncrossovers”). Co-transmission does not establish preferential
transmission of a GC-richer tract.

== Linked diversity in finite models

Can linked transmission reduce diversity? In a three-site simulation
with observed marker spacings and synthetic rates, we held the flank
bias constant. Heterozygosity at the middle site was 1.10% lower when
its allele followed the selected tract than under fair transmission.

A separate matched-scale experiment at fixed spacing did not resolve
this difference.

In a two-locus model with strong bias, mean time to common ancestry
was 0.798 times the neutral expectation at 256 gene copies and 0.794
at 512. Doubling the number of copies scarcely changed the proportional
reduction (Supplementary theory, “Linked pseudoselection at a
GC-conserving passenger”).

= Discussion

The empirical question is whether Lewontin's Plateau reflects a limit
as effective population size grows. Our census survey shows a rising median and a
shallow upper edge over a broad range of census sizes. The
isolated-site calculation shows how a fixed transmission bias can
bound expected W/S-site heterozygosity. Extending that argument to
total diversity requires an effect on the genealogies of linked
variants that persists as recombination changes their backgrounds.

The assembly comparisons separate three questions. The first is
opportunity: nearby variants share modelled tracts more often than
homogeneous spacing predicts. The second is phase: once the variant
positions are fixed, local phase adds a small excess of reinforcement,
with little evidence for excess reversals. The third is transmission:
whether a GC-richer tract is actually transmitted more often is not
measured by these assemblies.

Pedigree data address the third question: a GC-conserving passenger
can travel with a favoured neighbouring allele (see above), but
because both markers were converted that observation does not separate
whole-tract GC preference from ordinary co-copying. A passenger can
switch backgrounds, so even a transmission advantage in one event could
average away across generations. Shared demography and background
selection could also produce similar diversity slopes across
nucleotide classes.

#block(breakable: false)[
Does tract composition itself affect transmission? The prediction in
@fig_repair is that changing phase can reverse which passenger is
favoured. A test of the additional contribution of tract composition
would compare transmission with that expected under mismatch-specific
bias and ordinary co-copying. It would require events identified
independently of the passenger outcome, and controls for break
initiation, donor orientation, marker spacing, mismatch context and
event detection. In yeast crossovers, terminal mismatches were more
informative than total GC content @lesecque2013. Identifying D-loop
persistence as the mediator would additionally require a measure of
intermediate stability after synthesis begins.
]

Multi-variant conversion measurements bear directly on this regime,
but the observations are not uniform. A high-resolution mouse study
found no aggregate GC bias in multi-SNP noncrossovers @li2019.
#cite(<gergelits2021>, form: "prose") reported substantial bias in
both single- and multi-SNP noncrossovers and cautioned that historical
GC bias in the surrounding sequence and hotspot ascertainment
complicate the comparison. Long-read primate and human sperm data also
showed bias in multi-variant events @porsborg2025.
#cite(<schweiger2026>, form: "prose") report 60.7% GC bias among 1,815
converted SNPs in 1,692 human sperm noncrossovers; 65.7% among
converted SNPs in NCO reads overlapping a DSB–PRDM9 motif ($n = 841$);
and 62.3% in multi-SNP tracts ($n = 218$ converted SNPs, 95% CI
55.7--68.6%). Substantial GC bias can therefore persist in multi-variant
tracts. These observations do not distinguish preferential whole-tract
transmission from mismatch processing or their combination. Schweiger
et al. also identify an apparently pre-meiotic component with little
evidence of GC bias, so these percentages cannot be inserted directly
into the population-genetic calibration without matching event classes
and conditioning.

The assembly comparisons identify where biased transmission could
reach variants that preserve GC content. The models show why that
reach alone may be insufficient: if biased transmission always shortens
genealogies by the same fraction, their lengths can still grow with
population size. The next test is whether repeated conversion shortens
the genealogies of linked variants by an increasing fraction as
effective population size grows, even as recombination changes which
alleles travel together.

#pagebreak(weak: true)
#set par(leading: 0.67em, spacing: .78em)
= Methods

== Notation

$N_e = pi \/ (4 mu)$ uses total within-individual diversity;
$N_(e,c o) = pi_(c o) \/ (4 mu_(c o))$ uses
$pi_(c o) = (n_(A T) + n_(C G)) \/ n_"aligned"$, and $N_(e,c o r e)$
restricts it to the orthologous core. By default $mu = mu_(c o) = 10^(-8)$.
None calibrates demography: tract coupling can affect GC-conserving
genealogies without direct bias. Model $pi_(W\/S) = E[2f(1-f)]$ is
heterozygosity per W/S site; survey $pi_(c h)$ is GC-changing mismatch
density per aligned core column (@fig_single_site).

== Paired assemblies and the aligned core

Each pair is assigned to one individual by project, species and
haplotype records. Of 528 candidate pairs, 493 match specimen identifiers
(ToLIDs) in both names; 35 lack a comparable identifier in at least one
name. BioSample identifiers were not compared. FastGA aligned directions
separately at defaults with `-pafx`. Census analyses filtered raw pairwise
mapping format (PAF) files with SweepGA `--num-mappings 1:1`; tract analyses
greedily kept records disjoint on both assemblies in descending score
order (Supplementary Methods).

CIGAR counts and denominators omit runs of at least 20 consecutive
mismatches. SNV estimates average available directions (`analysis/vgp500_pi.py`);
tract statistics weight directions, then pairs, by eligible focal sites.
Median relative SNV discrepancy across reciprocal pairs was 2.92%
(Supplementary Fig. S7). Primary and alternate paths give local phase,
but collapse, polishing and misassembly can distort differences @rhie2021.

We classify 1 Mb windows in each direction: orthologous core at or below
2× the species' median mismatch density; fast fringe above it with
transition fraction at least the low-density baseline minus 0.05; otherwise
transversion-heavy high divergence (`junk`). We report aligned fractions,
$pi$, transition fractions and class ratios by compartment rather than
excluding windows (amendment A4; `analysis/two_compartment.R`).

== Census sizes and survey fits

Global census estimates come from bird and land-mammal abundance models
@callaghan2021 @greenspoon2023,
RAM Legacy v4.63 stock biomass @ricard2023 divided
by adult mass, and literature totals from IUCN assessments. Mass comes
from Myhrvold et al. (2015), FishBase, GBIF and targeted literature. We
record sources, flag conversions and keep sub-global values off the
census axis (`results/vgp500/v1`).

The fit in @fig_pi_vs_nc uses the 275 census-bearing entries with legacy
core estimates: 99th-percentile loss on total core $pi$, a $u delta$ grid
and entry weights $log_(10) N_c$. Its asymptote is
$A = mu \/ (u delta) = 0.0149729$; half-height is at
$N_c = A \/ (4 mu) = 374,322$. Here $u delta = 6.68 times 10^(-7)$ describes
the bend, not a molecular rate. The same procedure on $pi_(c h)$ gives
$u delta = 8.21 times 10^(-7)$ (@fig_single_site). The historical
$L = 0.0165$ is the maximum in the screened census sample plus a margin,
not a fitted limit.

Exploratory log–log quantile regressions have free intercepts and slopes,
equal entry weights and no phylogenetic covariance. Total and component
slopes are neither additive nor independent replications: separate fits
share the same genomes. Half-decade bins have at least four entries and are weighted by size. The
survey uses core values for flagged entries, whole-alignment values for
other entries with compartments, and original SNV estimates otherwise.
Screened core maxima are exploratory (“Independent checks on the upper edge”).

The official VGP Phase 1 tree (#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees];
ROADIES v1.1.16b, 123,141 deep-mode gene trees reconciled by constrained
ASTRAL-Pro3, 581 tips) matches 512 of 514 named labels after synonym
reconciliation (99.6%; map with results). Independent contrasts use
branch lengths in expected substitutions per site; regressions through
the origin use total core diversity (Supplementary Table S20) and core
components (192 screened entries; 82 at $N_c > 10^7$). Only the whole-genome
sensitivity analysis uses dated class trees for mammals @upham2019,
birds @mctavish2025 and ray-finned fishes @rabosky2018.

== Conversion and the census substitution

Pedigree and autozygous exome conversion rates @halldorsson2016
@narasimhan2017 are denominator-specific sensitivities,
not a confidence interval. Coverage $u$ and informative-event GC
transmission $1/2 + delta$ share ascertainment; $d = u delta$ gives the
excess per W/S heterozygote per generation without a diploidy factor.
A converted marker is a non-Mendelian allele in a tract; a gamete is one
of four meiotic products. Marker fractions and meiosis counts need
rescaling. Coverage and conditional bias are assumed to combine over
the sampled contexts; bias varying by sex, age, sequence or tract
length would require a weighted model rather than the single product. The exome study measures total coding mutation per base per
generation; GC-to-AT is a scenario input.

Under $N_e := N_c$, the tightest one-sided W/S envelope takes
$u delta = min_i (mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)))$ if positive.
No positive fit covers all entries: $pi_(c h) > 4 N_c mu$ in 33 entries
(20 screened). Removing those 33 leaves 242 entries. Their
$u delta = 3.35 times 10^(-7)$ is 4.2-fold below the central product;
their W/S scale 0.0298 is 4.2-fold above the central scale 0.0071.
At $N_c >= 10^7$ the tight fit is $u delta = 8.23 times 10^(-7)$ (82
screened entries; all 109 give the same value), binding on _Peromyscus
maniculatus_ ($pi_(c h) = 0.012145$ at $N_c = 4.0 times 10^8$), with W/S
ceiling $mu \/ (u delta) = 0.01215$. This is consistent with the height
budget, not an independent estimate: the high-census arm constrains
$mu \/ (u delta)$, and the substitution remains an assumption even there. Freeing both parameters for total core $pi$
gives $A = 0.01646$ only at about 387 times the measured mutation scale
and 168 times the central bias product: non-identifiability, not support
(“Census-axis substitution details”; `analysis/central_gbgc_fit.py`).

== Tract-sharing opportunity

`analysis/vc_count_tract.c` sorts sites query-forward within contigs.
For each GC-conserving heterozygote it bins the nearest W/S distances on
both sides jointly: 24 logarithmic bins (four per decade) plus an edge
bin, retaining sites with one or no neighbour. Directional `matches`,
`mismatches` and `target_cols` must match `.complete.json`. The regression
test uses a shuffled, mixed-strand, two-contig alignment with a full-core
mask; interleaved contigs are rejected. For core estimates both focal
sites and neighbours must pass the current-PAF masks. Per-species
values are conserving-site-weighted means of $q(a,b)$.

The human noncrossover mixture @masaki2025 has
geometric means 16.9 and 724.7 bp and long-event fraction 0.00525.
`analysis/tract_opportunity.R` reuses the histogram across length models.
Event fractions $f_j$ and means $m_j$ give reach
$K(d) = sum_j w_j (1 - 1 \/ m_j)^d$, which combines the component means
with length-biased weights $w_j = f_j m_j \/ sum_k f_k m_k$.
Four tract models are retained: human two-component, short-only,
long-shift and mean-only.
For flank distances $a$ and $b$, $q_"both" = K(a+b)$ and
$q_"any" = K(a) + K(b) - K(a+b)$; absent flanks contribute zero. The
two-sided statistic is a model-based lower bound missing same-side
multiples.

#block(breakable: false)[
The Poisson benchmark takes independent exponential flank distances at
matching whole-genome or core GC-changing heterozygosity~$rho$. With
$z_j = rho \/ (rho - log(1 - 1 \/ m_j))$, the any-side and two-sided
references are $sum_j w_j (2 z_j - z_j^2)$ and $sum_j w_j z_j^2$:
both flanks share one component. Co-coverage is not transmission and
uses no plateau parameters. The `?` entry is coloured as a mammal only
for display.
]

== Directional exposure and local phase

On the same core masks, orient $D_(i)(T) = a_i sum_(j in T) s_j$ to W
($a_i = -s_i$) at W/S sites and to the query ($a_i = 1$) otherwise:
$s_j = +1$ for query G/C, $-1$ for target G/C, and zero for GC-conserving
differences. Sign and bounded responses require tracts within one
unmasked, ungapped core run. Missing or ambiguous bases, indels, non-core
windows and record boundaries break runs. Complete sites require at least
two accepted draws per positive-weight component (16 attempts each).
Censoring defines the estimand without changing length weights. Across
classes, attempt-weighted retention is 77% for the short component, 16%
for the long component and 74% for the 20.6-bp component. Human-mixture
median complete fractions are 46% for GC-conserving sites (entry range
7--77%) and 53% for W/S sites (9--81%).

The run-local linear response
$B_i^"lin" = a_i sum_(j in "run"(i)) s_j K(|x_i - x_j|)$ includes the focal
position and omits unseen sequence without rejecting kernel mass beyond
the run. Reinforcement averages observed-minus-null contrasts over W/S
sites within each equally weighted entry. We analyse 125 maternal/paternal
or haplotype 1/2 pairs separately from 302 pseudohaplotype pairs (both
flagships) and 100 other pairs.

The null shuffles signs within blocks of 20 consecutive W/S variants
inside 5-Mb genomic blocks, preserving positions, regional GC counts
and focal genotype. Within each pair and direction, reinforcement
resamples identical blocks for raw observed and null sums. See
“Directional exposure of individual alleles” and “Haplotypic reinforcement
of the focal GC allele” (Supplementary Results; `analysis/phase2/README.md`).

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

== Formalisation and reproducibility

Lean 4 checks the stationary-mean W/S bound and model algebra, including
partial phase randomisation, mutation and the neutral low-mutation
baseline. `PhaseReversal.lean` proves orientation invariance only for a
stipulated per-mismatch resolution probability. The library does not
prove sequence-dependent D-loop survival, preferential transmission of
GC-richer tracts or an all-class ceiling (“Formalisation”, Supplementary
Methods).

Data and code are listed under Data availability. AI agents implemented
and ran code under author direction; synthetic permutation tests,
boundary checks and corrected reruns are documented in `docs/ai-use.md`.

#pagebreak(weak: true)
= Funding, acknowledgements, contributions

E.G. is funded by NSF PPoSS Award #2118709, NIH R01HG013618,
U01HG013760, U01DA057530, U41HG010972, and R01HG013017; computational
resources were supported by the UTHSC Center for Integrative and
Translational Genomics. We thank the Vertebrate Genomes Project and the
G10K consortium for producing the assemblies and the alignment resource
surveyed here. All authors wrote the manuscript. E.G. conceived the
study, designed the theoretical model and the data analysis, developed
the measurement pipeline and the Lean formalisation, and compiled the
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

#link("https://doi.org/10.5281/zenodo.25267028")[Zenodo (10.5281/zenodo.25267028)]
archives the analysis code, Lean formalisation, summary tables,
alignment manifest and agentic session traces at release `v3.0-ptrsb`,
with the manuscript, supplement and a combined PDF. The
#link("https://github.com/livingcodeslab/lewontin-paradox")[project repository]
holds the full commit history. The manifest lists public GenomeArk URLs
and SHA-256 checksums for all 1,053 raw input files. See
`docs/alignment-provenance.md` for retrieval and filtering instructions
and the availability of intermediate files.

= References

#text(size: 9.65pt)[
  #set par(justify: false, first-line-indent: 0pt, hanging-indent: 1.25em, leading: .61em, spacing: 1em)
  // Typst 0.15 renamed the CSE name-year style; support both 0.14 and 0.15.
  #let cse-style = if sys.version >= version(0, 15) { "cse-name-year" } else { "council-of-science-editors-author-date" }
  #bibliography("references.bib", style: cse-style, full: true, title: none)
]
