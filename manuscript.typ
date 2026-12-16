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
#set par(justify: true, leading: 0.69em, first-line-indent: 1.2em, spacing: 0.85em)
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
  *Abstract.* The plains spadefoot toad and Antarctic lanternfish
  differ roughly sixteen millionfold in estimated abundance, yet both
  have about 1.5% heterozygosity in their aligned genome cores. We
  compare 275 vertebrate taxa. For the 256 with at least 10,000
  individuals, we estimate the median and 99th percentile of
  heterozygosity at each census size. Per tenfold increase in
  abundance, the fitted median rises by 31% and the 99th percentile by
  less than 1%. The contrast depends on the taxa sampled. Does
  diversity approach a limit, Lewontin’s Plateau, as effective
  population size increases?

  Gene conversion can favour guanine and cytosine (GC) over adenine
  and thymine, limiting diversity at GC-changing sites. The contrast
  between percentiles persists for GC-conserving diversity, the
  fraction of aligned sites where the two genome copies differ by A
  versus T or C versus G. Neither allele has a direct GC advantage.

  We propose that a GC-richer template may stay paired longer with
  newly synthesised DNA, favouring transmission of neighbouring
  alleles. A model combining paired assemblies and human tract lengths
  predicts that GC-conserving variants share tracts with GC-changing
  neighbours about twice as often as random spacing predicts. In a
  three-site simulation, linked transmission reduces diversity.
  Whether it explains the plateau remains open.
]

#text(size: 9pt, fill: luma(60))[*Keywords*#h(0.4em)Lewontin’s paradox; heterozygosity; pangenomics; population size; GC-biased gene conversion; genetic linkage]

= Introduction

How much genetic variation can a species maintain? Estimates of
abundance put the plains spadefoot toad (_Spea bombifrons_) in the
hundreds of thousands and the Antarctic lanternfish (_Electrona
antarctica_) in the trillions. Yet in both species, the two copies
of the genome in a single individual differ at roughly one in every
65 sites in the aligned core.

This comparison illustrates one aspect of Lewontin's paradox
@lewontin1974. Species differ enormously in abundance, but their
genetic diversity spans a much narrower range. Why do even the most
abundant species harbour so little variation? And why do species of
similar abundance differ so much in diversity? The two questions may
have different answers.

When heterozygosity is low, neutral theory gives $E[pi] approx 4 N_e mu$,
where $mu$ is the mutation rate and $N_e$ is effective population size.
We estimate census size $N_c$, the number of individuals. Even at the
same census size, species can differ in $N_e$ because of population
history, unequal reproductive success, population structure and
selection at linked sites @buffalo2021 @corbettdetig2015
@charlesworth2022 @achaz2023.

We ask whether heterozygosity initially rises with $N_e$ and then
approaches a low limit even as $N_e$ continues to grow. We call
this proposed limit *Lewontin's Plateau*. Could the way chromosomes
repair breaks during meiosis set such a limit?

Gene conversion during recombination can favour guanine and cytosine
(GC) over adenine and thymine. But as #cite(<charlesworth2022>, form: "prose")
point out, even if A and T become rare, C and G can still vary.

Compare the same position on two chromosomes, reading both in the
same direction. If one carries A and the other G, copying one allele
over the other changes the GC count. A and T each contribute zero to
that count. C and G each contribute one. We call A/T and C/G
differences *GC-conserving*. A direct preference for G or C cannot
distinguish the alleles in either pair.

Suppose the chromosome carrying C at a C/G site also has more G or C
bases nearby. If repair favours copying the
GC-richer stretch, C may be transmitted more often. Move those nearby
bases to the other chromosome and the advantage could switch to G.
Paired assemblies show us how far apart the differences lie and, where
phase is resolved, which alleles occur together. A single pair shows
which combinations repair could copy, although it cannot tell us how
common either sequence is in the population.

= What a diversity limit would require

Write W for A or T and S for G or C. At a W/S site, mutation and
biased transmission can act in opposite directions. Mutation
restores W at rate $mu_(S arrow W)$. Suppose conversion covers a W/S
heterozygote with probability $u$ per generation and transmits S with
probability $1\/2 + delta$ when it does. At equilibrium, the loss of W
through biased conversion cannot exceed the supply of W by mutation.
With fixed rates and $u delta > 0$, this bounds expected heterozygosity
at the site independently of $N_e$.
$ E[H_(W\/S)] <= frac(mu_(S arrow W), u delta). $
We derive this result below. It leaves open what happens at A/T and
C/G sites, where conversion has no direct GC preference.

What would we see if total diversity also approached a limit?
We draw a curve that follows the neutral approximation at small
population sizes and approaches a value $A$ at large sizes.
$ H(x) = frac(4 mu x, 1 + (4 mu x) \/ A). $
When $4 mu x$ is small compared with $A$, the denominator is close
to one. As $x$ grows, the numerator and denominator grow in proportion,
so $H(x)$ approaches $A$. In @fig_pi_vs_nc we use census size for
$x$ because that is what we can estimate across species. This choice
affects where the curve turns. We fit $A$ to total heterozygosity.
The single-site calculation supplies neither its value nor the exact
shape of the curve.

= How does heterozygosity vary with abundance?

We measured heterozygosity as the fraction of sites that differ
between the two assemblies in the aligned core of each genome.
We have census estimates for 275 vertebrate taxa. Across these taxa,
typical heterozygosity rises with census size (phylogenetic regression
of log heterozygosity on log census size, slope $+0.217$,
$p = 1.8 times 10^(-25)$, Supplementary Table S20).

In _Spea_ we find 1.643% heterozygosity and in _Electrona_ 1.497%
(@fig_pi_vs_nc). The census estimates differ in precision. For
_Spea_ we use 550,000, the midpoint
of NatureServe's 100,000--1,000,000 category, although the population
may exceed one million. A Southern Ocean model estimates
$8.83 times 10^(12)$ lanternfish (95% CI 6.46--12.32 trillion)
@yang2026.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig01_plateau.pdf", width: 100%),
  caption: [*Within-individual heterozygosity and estimated census size.*
  Each point represents a vertebrate taxon. The toad and lanternfish have
  similar heterozygosity despite a difference of more than seven orders
  of magnitude in estimated abundance. The black curve illustrates
  how diversity could rise with population size and approach a limit.
  We fitted its asymptote (1.497%) to all 275 taxa using weighted
  99th-percentile loss and census size in place of effective size. The
  curve underestimates heterozygosity in many small populations. The
  percentile slopes reported in the text come from separate fits that
  allow heterozygosity to keep rising.],
) <fig_pi_vs_nc>

The black curve levels off by construction. We therefore ask a
separate question. At a given census size, how diverse are typical
taxa and how diverse are the most variable ones? We fit the median
and higher percentiles of heterozygosity as functions of census size.
The fitted 99th percentile estimates the heterozygosity below which
99% of taxa of that abundance would fall. We estimate each percentile
across the 256 taxa with at least 10,000 individuals, giving each
taxon equal weight.

For each tenfold increase in estimated abundance, fitted median
heterozygosity rises by 31% and the 99th percentile by less than 1%.
The log–log slopes are 0.117 at the median, 0.054 at the 90th
percentile and 0.003 at the 99th.

The contrast depends on which species we include. Omitting either
_Spea bombifrons_ or _Tachyglossus aculeatus_ raises the 99th-percentile
slope to 0.043. Among the 109 taxa with at least ten million individuals,
the slopes at the median and 99th percentile are similar (0.104 and
0.095). In a sample of that size, about one observation falls in the
top 1%. We cannot establish a flat relationship among the most
abundant species alone.

How much diversity does the curve approach? With $mu = 10^(-8)$,
fitting the curve to all 275 observations with log census weights
gives $A = 0.01497$ (1.497%). Thirty-nine observations lie above the curve,
including all 19 below $N_c = 10^4$ and none at $N_c >= 10^7$.
It reaches half its asymptote at $N_c approx 374,000$ and gives
0.89% at the toad's census size, well below the observed 1.64%.
Two species without census estimates exceed the fitted asymptote,
_Coilia mystus_ (1.954%) and _Nannobrachium achirus_ (1.757%).
The value of $A$ describes this sample. It cannot serve as a strict
bound or a calibrated prediction interval.

Our original plan predicted a flat relationship at high census sizes.
A separate test of the binned 90th percentile across the survey gives
a positive slope ($+0.0655$ per decade, $p=0.006$). The analysis of maximum core diversity and the separate
quantile fits are exploratory.
The latter give taxa equal weight and omit phylogenetic covariance.

To measure *GC-conserving diversity*, we count sites where one genome
copy carries A and the other T, or one carries C and the other G. We
divide by the number of *all aligned core sites*, including sites
where the two copies agree.
These differences account for 0.377% of aligned core sites in the toad
and 0.379% in the lanternfish, the two highest values among the 275 taxa. We chose these species for high total
heterozygosity, so this comparison illustrates the pattern within
our sample.

Across the 256 taxa, a tenfold difference in census size corresponds
to a 41% increase in median GC-conserving diversity and a 4% increase
at the 99th percentile (slopes 0.150 and 0.018). For GC-changing
diversity the corresponding slopes are 0.114 and 0.003 (Supplementary
Table S21). These separate regressions
use the same genomes. Their slopes cannot be added or treated as
independent evidence. The result poses a specific problem for a
single-site explanation. How could GC bias affect the diversity of
alleles that contribute equally to GC content?

= A physical model of biased transmission

Repair can copy a stretch of DNA, called a tract, from one chromosome
to another. What could make one of two sequences more likely to be
transmitted?

When a chromosome breaks during meiosis, resection exposes a
single-stranded tail. The tail invades a homologous duplex, forming
a displacement loop (D-loop), and primes DNA synthesis.
The extended strand can disengage, reinvade and extend again, even
on a different template. Noncrossovers keep the original flanks;
crossovers share early intermediates but proceed through branch
migration and junction resolution. High-resolution yeast tetrads
support repeated invasion in both outcomes @ahuja2021. The inherited
tract records only what survived.

== The persistence hypothesis

We propose that once DNA synthesis begins, the newly copied strand
may stay paired longer with a GC-richer template. Longer pairing could
allow more DNA synthesis. If the extra sequence survives repair, the
alleles it carries would be transmitted together.

GC-biased gene conversion (gBGC) describes the preferential transmission
of S over W at sites where the two differ. A neighbouring A/T or C/G
variant can travel with S simply because both are copied. Our hypothesis
makes a further prediction. The surrounding sequence could influence
which stretch is copied, even favouring W at a particular site
(@fig_repair). We call a linked allele carried along with the copied
sequence a passenger.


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

The middle site in panel C of @fig_repair carries A on one chromosome and T
on the other. In the first example A sits between G and C. In the
second T does. Only *phase*, the arrangement of alleles on the two
chromosomes, changes. A preference for the GC-richer tract favours
A in the first example and T in the second. In the third the GC
counts are equal. The same rule can even favour T over G at the last
site of GCT versus ATG. For a fixed per-mismatch resolution
probability, `PhaseReversal.lean` shows that reversing orientation
leaves the probability unchanged.

Several experiments show how sequence can influence repair. Short Rad51 recognition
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

The same sequence can be inherited after several different histories
of invasion, synthesis and repair. Let $w(H | C)$ sum the weights of
the histories that yield sequence $H$ under conditions $C$. Normalising
over possible sequences gives
$ P(H | C) = frac(w(H | C), sum_(H') w(H' | C)). $
To find the transmission probability of S at a covered W/S heterozygote
$i$, sum over all inherited sequences with G or C at that position.
$ b_(i)(C) = sum_(H: H_i in {"G","C"}) P(H | C). $
Averaging over the sampled contexts gives $b$ and the conditional excess
$delta = b - 1\/2$. If the tract contains just one informative
difference, every outcome at that site is either W or S. We can then
describe transmission with one probability, whatever the underlying
repair pathway. Unbiased conversion can change associations among
sites while leaving expected allele frequencies unchanged
(Supplementary theory).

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

== What do human conversion rates predict for a GC-changing site?

Taking the midpoints of the human estimates of conversion coverage and
transmission bias gives $u = 7.875 times 10^(-6)$ and $delta = 0.178$.
With $mu_(S arrow W) = 10^(-8)$, the bound on expected heterozygosity
at a W/S site is 0.71%. The model places the transition near
$N_e = 178,000$ (@fig_single_site).

In 23 of the 275
taxa, GC-changing differences alone exceed 0.71% of aligned core sites.
The highest observed value is 1.27% in _Spea_. Fitting the curve to
GC-changing diversity gives an asymptote of 1.22%, about 1.7 times the
value calculated from the central human parameters. The fit lies
outside the range obtained from the individual point estimates
(0.635--0.812%) but inside the wider range that allows for uncertainty
in transmission bias (0.4--1.8%). We cannot yet account for the gap.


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

= Can biased transmission affect neighbouring variants?

== The two components of diversity rise together

In 192 taxa that pass the alignment screen, the phylogenetically
adjusted log–log slopes against census size are $+0.131$ for GC-changing
diversity and $+0.125$ for GC-conserving diversity. In fishes, mammals
and birds, the former rises almost in proportion to the effective
size inferred from the latter, $N_(e,c o) = pi_(c o)\/(4mu_(c o))$.

Do we sample populations large enough to test the predicted slowdown?
At $mu_(c o) = 10^(-8)$ the largest estimated effective size is
94,692, below the predicted transition near 178,000. At $2 times 10^(-9)$
30 estimates exceed 178,000 and nine exceed the transition inferred
from the fitted W/S curve. The rate changes these estimates without
changing the log–log slopes. It lacks independent calibration.

If a process shortens genealogies for both classes, their ratio
could stay the same. Similar slopes are compatible with biased
transmission, shared demography and background selection.

== How often do neighbouring variants share a tract?

For each A/T or C/G difference, we located the nearest GC-changing
difference on each side. Longer tracts are more likely to cover a
given site. For tract length $L$, the probability that a tract covering
that site also reaches distance $d$ is $K(d) = E[(L-d)_+] \/ E[L]$.
For neighbours at distances $a$ and $b$, the probability of reaching
at least one is $q_"any" = K(a) + K(b) - K(a+b)$.

Applying a human tract-length distribution to the observed distances
grouped into bins gives a median probability of 49.0% across 514 survey
entries (@fig_tract_opportunity). Random spacing at the same W/S density
gives 24.0%. The corresponding medians are 47.1% and 24.2% among the
191 screened entries with census data.

The last term, $q_"both" = K(a+b)$, counts tracts that reach both
neighbours. When the two G or C alleles lie on the same chromosome,
they add to its GC advantage. When they lie on opposite chromosomes
their contributions cancel. A tract may also contain several W/S
differences on one side alone, so this calculation gives a lower
bound on the probability of encountering multiple W/S differences.

All 514 entries have a higher probability of reaching both neighbours
than random spacing predicts. The median is 0.213 (quartiles 0.179
and 0.262), compared with 0.088 under random spacing. The median
within-entry ratio $q_"both" \/ q_"any"$ is 0.434. In the screened
subset the medians for $q_"both"$ are 0.202 and 0.089. For _Spea_
the estimate is 0.277 against 0.176 under random spacing, and for
_Electrona_ it is 0.335 against 0.164.


#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig4_phase.pdf", width: 100%),
  caption: [*How often does a tract covering an A/T or C/G difference
  also reach a GC-changing difference?* _A:_ probability of reaching at least one
  W/S difference; medians are 0.490 and 0.240 for the observed spacing
  and matched random reference. _B:_ probability of reaching a W/S
  difference on each side; medians are 0.213 and 0.088. Each point represents one
  of 514 survey entries with usable core alignments. “Other” denotes 11 non-vertebrate entries.
  Points use observed spacing. The dark curve in each panel gives
  the homogeneous random-spacing prediction at the density on the
  horizontal axis. Both use the same human tract-length mixture. These are modelled co-coverage
  probabilities, not transmission probabilities or estimates of lost
  diversity.],
) <fig_tract_opportunity>

Tract length matters. With short tracts alone, the median probability
of reaching both neighbours is 0.110. If 2% of events have long tracts,
it rises to 0.375. Using opposite ends of the distance bins under the
primary model gives 0.190 and 0.241. These comparisons show how the
assumptions affect the estimate. Supplementary results describe the
initial sampling of windows.

== Which allele shares the GC-richer tract?

Spacing tells us which sites could be copied together. Phase tells
us which alleles would travel together.

We compared 125 pairs with haplotype labels (15 maternal/paternal and
110 haplotype 1/2) with copies in which we shuffled phase locally.
This preserves the positions of variants, regional GC counts and
the genotype at the focal site (@fig_exposure).

For each tract $T$ covering site $i$, let $D_i$ be the difference in
GC count between the chromosome carrying the focal allele and the other
chromosome. We use two summaries. The first,
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$, asks how often
the focal allele lies on the GC-richer stretch rather than the
GC-poorer one. The second, $B_i^"lin"$, measures the expected difference
in GC count within the uninterrupted aligned sequence. Neither
quantity measures transmission.

At A/T and C/G sites either focal allele gives the same $|B_i|$.
The median across entries of the mean $|B_i|$ is 0.222. Shuffling
phase scarcely changes the median of the mean squared responses
(0.1004 before and 0.0999 after shuffling) or their correlation with
local W/S density (Spearman $rho = 0.870$ and $0.859$). The spacing of the differences explains
much of this pattern.

*Can the surrounding sequence favour A or T over G or C?* At a W/S
site we take W as the focal allele. A positive value then predicts a
reversal of the single-site preference. For $B_i$ we require enough
complete tracts to compare both chromosomes (median retention 53% of
W/S sites). The median fraction of predicted reversals is 2.30% versus
2.27% after shuffling. Only 51 of 125 entries exceed their shuffled
values. For $B_i^"lin"$, which uses all callable W/S sites, the medians
are 7.41% and 7.34%, with 44 entries above their shuffled values.

*Do nearby differences reinforce the preference for G or C?* We removed
the focal W's $-1$ contribution and viewed the difference from the
chromosome carrying S, giving $R_i = -1-B_i^"lin"$. We averaged the
difference between observed and shuffled $R_i$ over W/S sites within
each entry. Neighbours add a small excess of GC to the chromosome
carrying S in 112 of 125 entries (median 0.00884 weighted GC bases per
site, interquartile range 0.00305--0.01739). The excess is positive in
107 entries under all four tract models. For 101 pairs the 95% genomic
block bootstrap intervals lie above zero in every available alignment
direction. Five lie below zero and 19 are unresolved.

The excess is greater where fewer sites have enough complete tracts
($rho = -0.560$). Restricting both comparisons to those sites nearly
halves the median to 0.00459, with 113 of 125 entries still positive.
Shared ancestry, clustered mutation, regional GC structure or assembly
error could also produce this pattern.

The excess is positive in 279 of 301 pseudohaplotype entries and 82 of
91 other entries. The toad and lanternfish are both pseudohaplotypes.
In each, the fraction of predicted reversals falls slightly below its
shuffled value (_Spea_, 4.05% versus 4.23%, with 19.8% of sites retained,
and _Electrona_, 3.17% versus 3.27%, with 11.9% retained).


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

The assemblies show what could travel together. Icelandic pedigrees
@palsson2025 let us ask what offspring inherit. We selected 459
noncrossovers in which both a W/S marker and a GC-conserving marker
were copied from the same chromosome. In 286 events the offspring
inherited the GC-conserving allele linked to S. Because we required
both markers to be copied together, these are exactly the 286 events
in which S was transmitted.

We then selected 33 events by the two outer markers, regardless of
whether the middle marker was copied. Offspring inherit the
middle allele on the GC-richer background in 20 events. Randomly pairing
the observed sources of the outer markers with the observed copying
outcomes at the centre gives an expectation of 21.3 (Supplementary
theory, “Conditional co-transmission in human noncrossovers”).
These data show co-transmission but leave open whether repair favours
the GC content of the tract as a whole.

== Can linked transmission limit diversity?

In a three-site simulation we used observed marker spacings and
synthetic rates. We kept the same bias at the two outer markers and
changed how the middle allele was transmitted. Heterozygosity at the
GC-conserving middle site is 1.10% lower when that allele travels with
the copied tract than when either allele is equally likely to be
transmitted. In a separate experiment with markers 20 bases apart
and rates scaled to $N_e = 10^6$, the effect is too uncertain to resolve.

A two-locus model with strong bias illustrates why a reduction need
not imply a limit. At 256 gene copies, the mean time to common
ancestry is 0.798 times the neutral expectation. At 512 copies it is
0.794 times the neutral expectation. The reduction is about 20% in
both cases, yet the time available for mutations to accumulate nearly
doubles (Supplementary theory, “Linked pseudoselection at a
GC-conserving passenger”).

= Discussion

In the spadefoot toad, the two copies of the genome differ by A/T or
C/G at about 38 of every 10,000 aligned core sites. In the lanternfish,
the count is also about 38. Across the broader survey the highest values
of both GC-changing and GC-conserving diversity vary less with
abundance than their medians do. The comparison depends on a few species and on the range of
census sizes. It motivates the hypothesis that diversity approaches a
limit as effective population size grows. We cannot infer such a limit
from present-day census sizes alone.

Why should an A/T or C/G difference matter to an explanation based on
GC bias? Mutation and biased transmission can balance each other at a
W/S site. An A/T or C/G difference has no such direct bias, but the
same repair event can copy both sites. The assemblies show how often
that opportunity arises under a human tract-length model. Nearby variants cluster more closely than the random spacing model
predicts. At fixed positions, G and C alleles show a small tendency to
occur on the same chromosome. We find little evidence that phase
reverses the predicted preference more often than we see after shuffling.

Even if repair favours G or C at just one mismatch, copying the
surrounding DNA can carry a neighbouring allele with it. The pedigree
counts illustrate why observing both alleles in an offspring cannot,
by itself, identify a preference for a GC-richer tract. Across
generations, recombination can move the same allele between backgrounds
and erase its advantage. Shared demography and background selection
could also explain why both components vary together.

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

The key question for Lewontin's Plateau is how long two copies of a
sequence take to trace back to a common ancestor. With a fixed mutation
rate and low diversity, twice as much time allows roughly twice as many
differences to accumulate. Shortening that time by a fixed fraction
in every population still permits diversity to rise. To explain a low
limit on total diversity, repeated biased conversion would have to
offset the additional time available for mutation in larger populations,
even as recombination changes which alleles travel together.

#set par(leading: 0.67em, spacing: .78em)
= Methods

== Measuring diversity

We count single-base differences between homologues. Both components
use all aligned core sites, including matches, as their denominator.
$ pi_(c o) = frac(n_(A T) + n_(C G), n_"aligned"), quad
  pi_(c h) = frac(n_(A C) + n_(A G) + n_(T C) + n_(T G), n_"aligned"), $
and $pi = pi_(c o) + pi_(c h)$. The share of differences that
conserve GC is $pi_(c o) \/ pi$. In the toad, for example, these
differences account for 0.377% of aligned sites and about 23% of all
single-base differences. The model quantity
$pi_(W\/S) = E[2f(1-f)]$ is expected heterozygosity at a W/S site
(@fig_single_site).

We use $pi \/ (4 mu)$ and $N_(e,c o) = pi_(c o) \/ (4 mu_(c o))$ as
effective-size proxies, the latter denoted $N_(e,c o r e)$ for the
core. Both can reflect linked transmission. We use
$mu = mu_(c o) = 10^(-8)$ unless stated otherwise.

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

We fitted the curve in @fig_pi_vs_nc to 275 taxa with census estimates using the
original core alignments. We minimised 99th-percentile loss for total
core $pi$ over a grid of $u delta$, weighting each taxon by $log_(10) N_c$. Its asymptote is
$A = mu \/ (u delta) = 0.0149729$; half-height is at
$N_c = A \/ (4 mu) = 374,322$. Here $u delta = 6.68 times 10^(-7)$ describes
the bend, not a molecular rate. The same procedure on $pi_(c h)$ gives
$u delta = 8.21 times 10^(-7)$ (@fig_single_site). The historical
$L = 0.0165$ is the maximum in the screened census sample plus a margin,
not a fitted limit.

Exploratory log–log quantile regressions have free intercepts and slopes,
equal entry weights and no phylogenetic covariance. For a fitted slope $b$, a tenfold difference in census size corresponds
to a relative change of $100 (10^b - 1)$ per cent at that percentile. Half-decade bins have at least four entries and are weighted by size. The
survey uses core values for flagged entries, whole-alignment values for
other entries with compartments, and original SNV estimates otherwise.
Screened core maxima are exploratory (“Sensitivity of the estimated slopes”).

The official VGP Phase 1 tree (#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees];
ROADIES v1.1.16b, 123,141 deep-mode gene trees reconciled by constrained
ASTRAL-Pro3, 581 tips) matches 512 of 514 named labels after synonym
reconciliation (99.6%; map with results). Independent contrasts use
branch lengths in expected substitutions per site; regressions through
the origin use total core diversity (Supplementary Table S20) and core
components (192 screened entries; 82 at $N_c > 10^7$). Only the whole-genome
sensitivity analysis uses dated class trees for mammals @upham2019,
birds @mctavish2025 and ray-finned fishes @rabosky2018.

== Using census size in the conversion model

The pedigree and exome studies @halldorsson2016 @narasimhan2017 count
conversion events in different ways and use different denominators.
We use their estimates to test sensitivity. To calculate the excess
$d = u delta$ per heterozygote per generation, the coverage $u$ and
conditional transmission probability $1\/2 + delta$ must refer to the
same set of eligible events. Rates per marker, gamete or meiosis require consistent units.
No extra diploidy factor is needed. If bias varies by sex, age, sequence
or tract length, the product must be averaged over those contexts.
We assume a GC-to-AT mutation rate for the model. The exome study
measures total coding mutation per base per generation.

How large could $u delta$ be if we set $N_e = N_c$ and require the
W/S curve to lie at or above every observation? The largest admissible
value is $min_i (mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)))$ if positive.
For 33 taxa (20 screened), $pi_(c h) > 4 N_c mu$, so no positive value
works for the full sample. Removing those taxa leaves 242. For them
the largest admissible $u delta$ is $3.35 times 10^(-7)$, giving an
asymptote of 0.0298, 4.2 times the central value of 0.0071.

At $N_c >= 10^7$, the 82 screened taxa and all 109 taxa give the same
result. _Peromyscus maniculatus_ ($pi_(c h) = 0.012145$ at
$N_c = 4.0 times 10^8$) sets the maximum $u delta = 8.23 times
10^(-7)$, giving $mu \/ (u delta) = 0.01215$. At high census sizes
the fit primarily constrains this ratio. It provides no independent
estimate of the molecular rates or of $N_e$. Fitting both parameters
to total core $pi$ gives $A = 0.01646$ at roughly 387 times the reference
mutation rate and 168 times the central bias product. The data cannot
reliably distinguish the two rates (“Census-axis substitution details”,
`analysis/central_gbgc_fit.py`).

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

The human model @masaki2025 mixes two geometric tract-length
distributions with means of 16.9 and 724.7 bp. Long events account
for a fraction 0.00525 of the total.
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
We estimate the sign response only from tracts we can observe in full,
retaining the original weights for short and long tracts. Across
classes, attempt-weighted retention is 77% for the short component, 16%
for the long component and 74% for the 20.6-bp component. Human-mixture
median complete fractions are 46% for GC-conserving sites (entry range
7--77%) and 53% for W/S sites (9--81%).

The linear response
$B_i^"lin" = a_i sum_(j in "run"(i)) s_j K(|x_i - x_j|)$ includes the focal
position. We sum contributions from sites in the same uninterrupted
alignment without redistributing the weight beyond its ends. Reinforcement averages observed-minus-null contrasts over W/S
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

The #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration.md")[pre-registered survey plan] specified a test of the slope at high
census sizes. The #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration_amendment_2026-12-12.md")[amendment] reports a separate test of the binned
90th percentile across the survey ($+0.0655$ per decade, $p=0.006$).
It also records the factor-of-two correction, the change to pairwise
asymmetry, revised handling of flagged alignments and the GC3 and
PSMC analyses. We added the local phase and reinforcement analyses
after pre-registration.

#block(breakable: false)[
== Formalisation and reproducibility

Lean 4 checks the stationary-mean W/S bound and model algebra, including
partial phase randomisation, mutation and the neutral low-mutation
baseline. `PhaseReversal.lean` proves orientation invariance only for a
stipulated per-mismatch resolution probability. The library does not
prove sequence-dependent D-loop survival, preferential transmission of
GC-richer tracts or an all-class ceiling (“Formalisation”, Supplementary
Methods).

AI agents implemented and ran code under author direction.
`docs/ai-use.md` records synthetic permutation tests, boundary
checks and corrected reruns.
]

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
with that release’s manuscript, supplement and combined PDF. The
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
