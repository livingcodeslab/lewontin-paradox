// Shared article content for standalone manuscript and combined review PDF.
// Formatting rules are scoped inside the article-document content block.
#import "submission-refs.typ": choose-ref

#let article-document(mode: "standalone") = [
#set page(paper: "us-letter", margin: (x: 0.95in, y: 0.95in), numbering: "1")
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
    #link("https://github.com/livingcodeslab/lewontin-paradox")[Code and formal proofs]
  ]
  #v(0.2em)
  #text(size: 8.5pt, fill: luma(65))[
    ORCIDs: #link("https://orcid.org/0000-0003-3821-631X")[E. Garrison 0000-0003-3821-631X] #h(0.22em) · #h(0.22em)
    #link("https://orcid.org/0009-0006-5754-7332")[S. Cao 0009-0006-5754-7332] #h(0.22em) · #h(0.22em)
    #link("https://orcid.org/0009-0003-8541-8579")[F. Salehi 0009-0003-8541-8579]
  ]
]
#v(0.6em)

#block(width: 100%, inset: (y: 0.7em), stroke: (top: 0.5pt + luma(130)))[
  #set text(size: 10.5pt)
  #set par(first-line-indent: 0pt, spacing: 0.96em)
  *Abstract.* Neutral theory predicts that genetic diversity increases
  with effective population size. Yet species differ far more in abundance
  than in diversity. This is Lewontin’s paradox. In paired genome
  assemblies from 275 vertebrate taxa, most species with small census
  populations have low heterozygosity, but a few are as diverse as the most
  abundant species. High heterozygosity becomes more common as census size
  increases, while the highest values change little. We
  call the apparent upper limit on heterozygosity at large effective
  population sizes Lewontin’s Plateau. Its recurrence suggests a shared
  cause. We investigate GC-biased gene conversion, which can explain why
  diversity levels off where G or C competes with A or T. Yet the same
  flattening appears where neither allele changes GC content.
  Gene conversion copies tracts, so a bias favouring GC-rich sequence can
  also carry neighbouring alleles that contribute nothing to it.
  Genome-wide, such events could produce linked selection favouring
  GC-rich haplotypes. In simulations, this linkage reduces GC-conserving
  diversity without setting a low ceiling independent of population size.
  Direct bias and linkage can therefore reduce diversity at both
  GC-changing and GC-conserving sites. Whether they limit total
  heterozygosity, and whether the plateau is flat or has a shallow gradient,
  remain open.
]

#text(size: 9pt, fill: luma(60))[*Keywords*#h(0.4em)Lewontin’s paradox; heterozygosity; pangenomics; population size; GC-biased gene conversion; genetic linkage]

= Introduction

At any one position in the genome, the two copies an individual
inherits trace back to a common ancestor. The longer the two
lineages have been separate, the more time mutations have had to
accumulate along each. At neutral sites in a diploid population at
equilibrium, expected pairwise diversity $pi$, the fraction of
differences between two genome copies, is
$pi = frac(4 N_e mu, 1 + 4 N_e mu)$, where $N_e$ is the effective
population size and $mu$ is the mutation rate per site per
generation. At the low diversity typical of most species, this is
approximately $pi approx 4 N_e mu$. Using census size $N_c$ in place
of $N_e$ gives the neutral expectation $pi approx 4 N_c mu$: at a
fixed mutation rate, diversity would then rise in direct proportion
to abundance.

Under this neutral expectation, species with very large populations
should have proportionally higher genetic diversity. Our survey of 275
vertebrate taxa shows otherwise: heterozygosity tends to rise with
census size, but varies far less than abundance does. That mismatch is
Lewontin's paradox @lewontin1974. For instance, an
estimated 8 trillion Antarctic lanternfish (_Electrona antarctica_)
outnumber roughly half a million plains spadefoot toads (_Spea bombifrons_)
by a factor of sixteen million, yet both species have pairwise
diversity around 1.5%. Most vertebrates with small census populations
have low heterozygosity, though some are highly diverse. However, the five
most abundant species in the survey, all fishes, fall within a narrow
band of high heterozygosity—the same upper range reached across the
census range (@fig_pi_vs_nc).

How much diversity should a species of a given abundance have?
Inferring long-term effective population size from heterozygosity
would assume a mutation rate and the neutral relationship above, and
would reuse the diversity we are trying to explain. We therefore
compare heterozygosity with independently estimated census sizes, as
#cite(<buffalo2021>, form: "prose") did across metazoans. Census size
is a proxy for effective size, not a direct estimate: a census counts individuals
alive today, whereas the time their genome copies have spent evolving
apart depends on how many individuals reproduced and how population
size changed over generations.

After a population expands, diversity can take a long time to reach
the level expected for its new size @charlesworth2022. Selection can
also remove diversity: when an advantageous allele spreads, it can
carry nearby variants with it. Corbett-Detig and colleagues
estimated a larger reduction in diversity from linked selection
in species thought to be more abundant @corbettdetig2015.
#cite(<buffalo2021>, form: "prose") found
that standard models of selective sweeps and background selection
fell short of explaining the size of the discrepancy.

Another possibility is GC-biased gene conversion. At a site where G or
C competes with A or T, the balance between mutation and biased
conversion can impose a ceiling on expected heterozygosity that does not
depend on population size. We call differences that change GC content
GC-changing. At A/T or C/G sites, a bias for G or C cannot distinguish
either allele, because both contribute equally to GC content; we call
these differences GC-conserving. #cite(<charlesworth2022>, form: "prose")
pointed out that even if A and T become rare, C and G can still vary.

Conversion copies stretches of DNA, however, so bias at one site can
carry a GC-conserving neighbour with it. Paired genome assemblies from
long reads let us see which neighbouring alleles occur together on each
chromosome. We use them to ask how often a tract reaches a GC-conserving
site, whether transmission then favours one allele, and whether such
linkage can flatten diversity where direct bias cannot act. We also ask
whether the observed plateau is truly flat, and whether variation in
mutation supply could move the single-site ceiling itself.

= How does heterozygosity vary with abundance?

For 275 vertebrate taxa with census estimates, we compared the
two genome assemblies of one individual per taxon, measuring
heterozygosity as single-base differences per aligned core site in
that individual. Heterozygosity generally rises with census size
(@fig_pi_vs_nc). Among the 192 screened taxa, a phylogenetically
adjusted log–log fit gives a slope of $+0.130$
($p = 2.5 times 10^(-5)$, #choose-ref(mode, <tab_pgls>, [Supplementary Table S20], [Table S20])).

Two taxa illustrate the upper edge. _Spea_ and _Electrona_ have high
heterozygosity (1.643% and 1.497%) despite estimated census sizes
that differ roughly sixteen-millionfold. They serve as case studies
in the component and tract analyses below. Their census estimates
come from different sources. For _Spea_ we use 550,000 individuals, the
midpoint of NatureServe's 100,000--1,000,000 category, although
the population may exceed one million. For _Electrona_, a Southern
Ocean model estimates $8.83 times 10^(12)$ lanternfish (95% CI
6.46--12.32 trillion) @yang2026.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig01_plateau.pdf", width: 100%),
  caption: [*Heterozygosity and abundance in 275 vertebrate taxa.*
  Each point represents a taxon. The toad and the lanternfish have
  similar heterozygosity despite a roughly sixteen-millionfold
  difference in estimated census size. The black curve levels off
  by construction. We fitted its asymptote (1.497%) using weighted
  99th-percentile loss. The percentile slopes reported in the text
  come from separate fits that allow heterozygosity to keep rising. #label("fig_pi_vs_nc_cap")],
) <fig_pi_vs_nc>

The pattern is not confined to the typical value: high
heterozygosity becomes more common as census size increases
(@fig_pi_vs_nc). A ceiling would constrain this upper edge first.
To compare a typical species with an unusually diverse one at the
same census size, we fitted separate log–log regressions for the
median, 90th and 99th percentiles of heterozygosity across the
256 taxa with at least 10,000 individuals. For each tenfold increase
in census size, fitted median heterozygosity rises by 31% and the
fitted 99th percentile by less than 1%; the log–log slope falls from
0.117 at the median to 0.054 at the 90th percentile and 0.003 at
the 99th.

== A proposed upper limit on within-species heterozygosity

Similar heterozygosity at very different census sizes could mean
that effective population sizes are also similar, or that
heterozygosity initially rises with $N_e$ as neutral theory
predicts and then levels off even as $N_e$ continues to grow. We
call this proposed upper limit on within-species heterozygosity
*Lewontin's Plateau*. The black curve in @fig_pi_vs_nc illustrates
this second possibility.

To describe that possibility, we use
$ H(x) = frac(4 mu x, 1 + (4 mu x) \/ A). $
Here $x$ is population size, $mu$ is the mutation rate per site per
generation and $A$ is the upper asymptote. When $4 mu x$ is small
compared with $A$, the denominator is close to one and
$H(x) approx 4 mu x$; at large $x$ the numerator and denominator
grow in proportion, so $H(x)$ approaches $A$. Because census sizes
can be estimated across species, we use $N_c$ for $x$. The position
of the bend therefore depends on how $N_c$ relates to $N_e$.

With $mu = 10^(-8)$ fixed, a weighted 99th-percentile fit to all 275
taxa gives $A = 1.497%$. The curve reaches half this value at
$N_c approx 374,000$. For example, at the toad's census size, the
curve predicts 0.89% heterozygosity, well below the observed 1.64%.

In all, 39 taxa lie above the curve, including all 19 below
$N_c = 10^4$ and none at $N_c >= 10^7$. Two species without census
estimates, and therefore outside the fit, also exceed the
asymptote: _Coilia mystus_ (1.954%) and _Nannobrachium achirus_
(1.757%). We imposed the flattening and estimated its height, so
the resulting curve gives neither a strict bound nor a calibrated
prediction interval.

== Is the plateau truly flat?

The curve imposes a horizontal asymptote, so it cannot test whether
the upper edge is itself flat. The separate percentile fits, by contrast,
have free intercepts and slopes. The 99th-percentile slope is sensitive
to single taxa: omitting either _Spea bombifrons_ or _Tachyglossus
aculeatus_ raises that slope from 0.003 to 0.043. Among the 109 taxa with
at least ten million individuals, however, the median and
99th-percentile slopes are similar (0.104 and 0.095). With only 109
taxa, about one observation falls in the top 1%.

We had predicted that heterozygosity would level off among the most
abundant species, but these checks leave that prediction unresolved.
In a separate analysis across the whole survey, the binned 90th
percentile increases with abundance (slope $+0.0655$ per decade,
$p=0.006$). These percentile fits are exploratory, as is the analysis
of maximum core diversity. The data therefore cannot distinguish a
flat plateau from one with a shallow gradient over the sampled census
range.

= What can a single-site bias explain?

During recombination, GC-biased gene conversion (gBGC) can favour G
or C over A or T. Write W for A or T and S for G or C; W/S differences
are GC-changing and A/T or C/G differences are GC-conserving. Suppose
conversion covers a W/S heterozygote with probability $u$ per
generation and transmits S with probability $1\/2 + delta$ when it
does. As conversion removes W, mutation restores it at rate
$mu_(S arrow W)$. At equilibrium the loss cannot exceed the supply.
With fixed rates and $u delta > 0$ this gives an upper bound on
expected heterozygosity at a W/S site.
$ E[H_(W\/S)] <= frac(mu_(S arrow W), u delta). $
Both the supply of W by mutation and its loss through conversion
are rates per generation. Balancing them bounds the expected
heterozygosity at equilibrium without specifying $N_e$. The time
to reach equilibrium can still depend on $N_e$.

That bound concerns W/S differences. As
#cite(<charlesworth2022>, form: "prose") point out, even if A and T
become rare, C and G can still vary. A bias for G or C cannot
distinguish C from G, or A from T, because both alleles in each pair
contribute equally to GC content. The single-site bound therefore
places no limit on GC-conserving differences.

To ask whether the survey pattern extends to variation that this
bias cannot affect, we measure *GC-conserving diversity* as A/T and
C/G differences divided by all aligned core sites, including matches.
The same two case-study taxa also have the highest GC-conserving
diversity among the 275 taxa (0.377% and 0.379%, respectively).

Across the 256 taxa, fitted median GC-conserving diversity rises by
41% per tenfold increase in census size and the fitted 99th
percentile by 4% (slopes 0.150 and 0.018, #choose-ref(mode, <tab_component_slopes>, [Supplementary Table S21], [Table S21])).
The corresponding slopes for GC-changing (W/S) diversity are 0.114
and 0.003. Both components come from the same genomes and together make up
total heterozygosity. Thus the contrast between a rising median and
a nearly flat 99th percentile is not confined to differences that
change GC content.

== Could mutation supply shift the ceiling?

The single-site bound assumes a fixed mutation supply. If mutation
spectra vary with abundance, life history or sequence context, the
ceiling itself can move. Genome-wide GC content offers one check: across
89 species spanning eleven orders of magnitude in census size, it ranges
from 0.386 to 0.457, with a weak pooled phylogenetic slope ($+0.0008$,
$p=0.075$), a slight rise in mammals ($+0.0009$, $p=0.033$) and no
association in birds. These estimates offer little evidence that shifts
in overall GC content account for the differences among groups.

The ratio of GC-changing to GC-conserving differences gives a more direct
comparison. It rises with census size in mammals ($+0.014$ per decade,
$p=0.035$), falls in fishes ($-0.007$, $p=0.039$) and shows no clear
trend in birds ($p=0.31$), whereas a direct GC preference predicts a
decrease. Changes in the spectrum of new mutations as repair evolves
could contribute to the mammalian pattern. These exploratory patterns do
not establish such a change.

= How can a preference for G or C affect the transmission of A or T?

The single-site bound leaves open whether a conversion tract can carry a
GC-conserving allele along with a favoured GC-changing neighbour. Gene
conversion copies stretches of DNA, called tracts. In the
first example in @fig_repair, panel C, one chromosome carries ATT
and the other GAC. If repair favours G at the first site and copies
the middle site with it, A gains an advantage. In the second example,
AAT and GTC, the same preference for G carries T instead. The
genotypes and spacing are identical. Only the arrangement of alleles
on the chromosomes, or *phase*, has changed.

In both cases, a bias at one site suffices. Could the composition of
the whole stretch also influence which sequence is transmitted?

During meiosis, resection of a broken chromosome exposes a
single-stranded tail. It invades a homologous duplex, forming a
displacement loop (D-loop), and primes DNA synthesis. The extended
strand can disengage and invade again, even on a different template.
Noncrossovers retain the original flanks. In crossovers, branch
migration and junction resolution can lead to exchange of the flanks.
Yeast tetrads support repeated invasion in both outcomes @ahuja2021.
A single inherited tract can therefore reflect several rounds of
invasion and synthesis.

== The persistence hypothesis

A GC-rich duplex may resist opening during invasion. Once synthesis
begins, however, the newly synthesised strand may stay paired longer
with a GC-richer template. Longer pairing could allow the copying
of more neighbouring bases. For this to favour transmission, the
extra sequence must survive the remaining steps of repair. We call
an allele carried along with the copied sequence a passenger.

In @fig_repair, ATC and GAT each contain one G or C base, so a rule
based only on the GC count of the tract cannot distinguish them. A
bias confined to the first site could carry the middle A with G,
whereas a bias confined to the last site could carry T with C. The
same rule could favour T over G at the last site of GCT versus ATG.
With a fixed resolution probability at each mismatch, reversing
orientation leaves that probability unchanged (`PhaseReversal.lean`).

Several biochemical observations suggest that sequence composition
could affect pairing and strand exchange. Short Rad51 recognition
intermediates last longer as the melting temperature of the paired
microhomology rises @qi2015. Homology
recognition and strand exchange stabilise successive base triplets
@lee2015 @lee2017. Bacterial RecQ unwinds less stable DNA more readily
and pauses at stable regions. Its HRDC domain prolongs these pauses
@seol2019. GC pairs can also prolong Holliday junction residence
during migration @karymov2008. RAD51 and DMC1 differ in their
tolerance of mismatches according to mismatch identity, position and
distribution @borgogno2016 @luo2021 @xu2021.

#block(breakable: false)[
Longer pairing after synthesis could have little effect on
transmission if the GC-richer duplex is invaded less often. In
human DMC1 and RAD51 studies, substrate GC affects pairing and
productive strand exchange differently @gupta1998 @gupta1999
@gupta2001. Equal-length, gap-free sequences differing only at A/T
or C/G sites necessarily have equal GC counts. Any bias between them
would require some other asymmetry, such as a difference in base
order.
]

A comparison of persistence must start at the onset of synthesis.
Let $T_D$ be the time from that point until D-loop disruption.
For given parental sequences, phase and event conditions $C$
(including focal-site coverage), the probability of remaining paired
at time $t$ is
$ S(t | C) = P(T_D > t | "extension initiated", C). $
The comparison requires matched initial extension lengths and donor
intervals specified in advance. Otherwise, longer pairing might
itself determine how much sequence enters the GC count.

#figure(
  placement: top,
  gap: 1.2em,
  image("results/vgp500/v1/figs/fig02_theory.pdf", width: 100%),
  caption: [#set text(size: 9.85pt)
  *How could tract composition influence transmission?*
  _A:_ The invading strand can extend, disengage and invade again.
  The upper route ends in a noncrossover. The lower route shows
  branch migration and resolution in a crossover. Pathways after
  #cite(<ahuja2021>, form: "prose").
  _B:_ The two nine-base segments contain three and five G·C pairs.
  Gold marks the A/T difference. The dashed line depicts the
  hypothesis that, at a fixed time after synthesis begins, more of
  the GC-richer intermediates remain paired, other conditions being
  equal. _C:_ Under preferential copying of the GC-richer tract,
  the middle A is favoured in ATT/GAC and the middle T in AAT/GTC.
  In ATC/GAT the two sequences have equal GC counts. The rule then
  gives no preference, although the sequences differ in base order,
  mismatch structure and stacking. #label("fig_repair_cap")],
) <fig_repair>

== How does the model reduce to one mismatch?

Different sequences of invasion, extension and repair can yield
the same inherited DNA. A longer-lived D-loop could change the
relative frequencies of these histories. We leave that dependence
unspecified. If $w(H | C)$ is the sum of the weights of all histories
that yield sequence $H$ under conditions $C$, then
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
(#choose-ref(mode, <appendix-b>, [Supplementary theory], [Appendix B, Theory])).

If noncrossover conversion covers a W/S heterozygote with probability
$u$ per generation, the excess transmission per generation is
$d = u delta$ and the genic coefficient is $s = 2d$. Coverage and
conditional bias must refer to the same events. A meiosis can yield
several converted markers (Methods).

At fixed rates the mean change in W frequency $f$ is
$ E[Delta f] = mu_(S arrow W)(1-E[f]) - mu_(W arrow S)E[f]
      - 2 u delta E[f(1-f)]. $
At stationarity of the mean, with $u delta > 0$ and zero-mean sampling
noise conditional on $f$,
$ E[2 f(1-f)] = frac(mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f], u delta)
      <= frac(mu_(S arrow W), u delta). $
Lean verifies this implication on a finite state space. The bound
applies to the expected W/S heterozygosity at these rates. It
leaves the contribution of A/T and C/G differences undetermined.

At the other extreme, with symmetric mutation, weak bias and low
diversity, heterozygosity approaches $4 N_e mu$. The effect of bias
relative to drift grows with $N_e$, and the neutral expectation
reaches the bound near $N_e^* approx 1\/(4u delta)$. With weak drift and W rare,
$f^* approx mu_(S arrow W)\/(2u delta)$ and
$E[2f(1-f)] approx mu_(S arrow W)\/(u delta)$.
To join these regimes smoothly we use
$H(N_e) = 4 mu N_e \/ (1 + 4 mu N_e \/ B)$, with $B = mu\/(u delta)$.
The bound alone does not specify the curve between these limits. In
@fig_pi_vs_nc we use the same shape for total heterozygosity and
estimate its asymptote separately.

== What do human conversion rates predict for a GC-changing site?

At the midpoints of the human estimates of conversion coverage and
bias, $u = 7.875 times 10^(-6)$ and $delta = 0.178$. Taking
$mu_(S arrow W) = 10^(-8)$ gives a bound of 0.71% for expected
W/S heterozygosity and places the crossover between these regimes
near $N_e = 178,000$ (@fig_single_site).

In 23 of 275 taxa, GC-changing differences alone exceed 0.71% of
aligned core sites. The largest value is 1.27% in _Spea_. Fitting
the curve to GC-changing diversity gives an asymptote of 1.22%,
about 1.7 times the central human estimate. That fitted asymptote
lies above the range from the individual point estimates
(0.635--0.812%) but within the wider range that allows for
uncertainty in transmission bias (0.4--1.8%).

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig03_ceiling_quantile_fit.pdf", width: 100%),
  caption: [*How much GC-changing variation do human rates predict?*
  _A:_ The grey dashed line shows the neutral approximation as
  effective population size increases. The black curve approaches
  the W/S bound calculated from central human estimates. Teal
  shading shows the wider sensitivity range. _B:_ Each point
  shows GC-changing differences per aligned core site against
  estimated census size. The dashed line marks the human calculation
  (0.71%) and the dotted line the fitted asymptote (1.22%).
  _Spea_ has the largest value. With rates per aligned base,
  averaging $2f(1-f)$ across columns gives the expected density
  of differences. The share of differences that change GC content
  uses all differences as its denominator. #label("fig_single_site_cap")],
) <fig_single_site>

= Can biased transmission affect neighbouring variants?

== The two components of diversity rise together

Among the 192 taxa that pass the alignment screen, the
phylogenetically adjusted log–log slopes of both components against
census size are similar: $+0.131$ for GC-changing and $+0.125$ for
GC-conserving diversity. Biased transmission, shared demography and
background selection could each shorten genealogies for both
components.

Do these species span the predicted transition near 178,000?
In fishes, mammals and birds, GC-changing diversity rises almost
in proportion to the effective size inferred from GC-conserving
diversity, $N_(e,c o) = pi_(c o)\/(4mu_(c o))$. With
$mu_(c o) = 10^(-8)$ the largest estimate is 94,692. Lowering the
assumed rate to $2 times 10^(-9)$ puts 30 estimates above 178,000
and nine above the transition inferred from the fitted W/S curve.

== How often do neighbouring variants share a tract?

If a tract covers an A/T or C/G difference, how often would it also
reach a GC-changing neighbour? This question depends on distances
along the chromosome, so we can include assemblies from species
without census estimates.

We located the nearest GC-changing difference on each side. Applying
a human tract-length distribution to the binned distances gives a
median probability of reaching at least one neighbour of 49.0% across
514 entries (@fig_tract_opportunity). Random spacing at the same
W/S density gives 24.0%. In 191 screened entries with census data,
the corresponding medians are 47.1% and 24.2%.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig4_phase.pdf", width: 100%),
  caption: [*Which variants can one tract cover?* Given a tract
  covering an A/T or C/G difference, we estimate the probability
  of reaching a W/S difference on at least one side (_A_) or on
  both sides (_B_). Points use observed distances for 514 survey
  entries. “Other” includes 11 non-vertebrate entries. The dark
  curves use random spacing at the same W/S density. Both use
  the same human tract lengths. Median probabilities for observed
  and random spacing are 0.490 and 0.240 in A, and 0.213 and 0.088
  in B. These probabilities describe which sites a tract spans.
  They leave open which alleles are transmitted. #label("fig_tract_opportunity_cap")],
) <fig_tract_opportunity>

Long tracts are more likely to cover a given site. For tract length
$L$, the probability of also reaching a site at distance $d$ is
$K(d) = E[(L-d)_+] \/ E[L]$. With neighbours at distances $a$ and $b$
on opposite sides, adding $K(a)$ and $K(b)$ counts tracts reaching
both neighbours twice. Subtracting $q_"both" = K(a+b)$ gives
$q_"any" = K(a) + K(b) - K(a+b)$.

Two S alleles on the same chromosome each add to its GC count; on
opposite chromosomes their contributions cancel. Because a tract can
also reach multiple W/S sites on one side, $q_"both"$ gives a lower
bound on the probability of reaching multiple W/S sites.

All 514 entries have a higher probability of reaching both neighbours
than random spacing predicts. The median is 0.213 (quartiles 0.179
and 0.262), compared with 0.088 under random spacing. The median
within-entry ratio $q_"both" \/ q_"any"$ is 0.434. In the screened
subset the medians for $q_"both"$ are 0.202 and 0.089. For _Spea_
the estimate is 0.277 against 0.176 under random spacing, and for
_Electrona_ it is 0.335 against 0.164.

With short tracts alone, the median probability of reaching both
neighbours is 0.110. Allowing just 2% of events to have long tracts
raises it to 0.375. Under the primary tract model, using the upper
integer ends of the distance bins gives a lower bound of 0.190,
and using the lower ends gives an upper bound of 0.241
(#choose-ref(mode, <appendix-c>, [Supplementary results], [Appendix C, Additional results])).

== Which allele shares the GC-richer tract?

Spacing tells us which sites could be copied together. Phase tells
us which alleles would travel together.

We compared 125 pairs with haplotype labels (15 maternal/paternal and
110 haplotype 1/2) with phase-shuffled copies. Local shuffling
preserves the positions of variants, regional GC counts and the
genotype at the focal site (@fig_exposure).

For tract $T$ covering site $i$, let $D_i$ be the GC count on the
chromosome carrying the focal allele minus that on the other
chromosome. Positive values favour the focal chromosome under the
tract rule. The sign response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$ measures the
balance of the two directions. The linear response $B_i^"lin"$
retains the magnitude of the GC-count difference rather than only
its sign.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig05_exposure.pdf", width: 100%),
  caption: [*What changes when we shuffle phase?* We compare 125
  haplotype-labelled pairs using human tract lengths. Blue marks
  observed phase and rust the local permutation in A–C. _A:_ median
  fraction of eligible sites per $|B_i|$ bin and interquartile range.
  _B:_ mean squared sign response by entry. _C:_ fraction predicted
  to favour W. Vertical scales differ. _D:_ points above zero indicate
  excess GC around S compared with shuffled phase. Open circles and
  bars give medians and interquartile ranges of entry means. We use
  the linear measure for all callable sites (left) and for sites
  eligible for the sign calculation (right). #label("fig_exposure_cap")],
) <fig_exposure>

At A/T and C/G sites, both alleles contribute the same number of G
or C bases, so either focal allele gives the same $|B_i|$. Within
entries we averaged $|B_i|$ over sites; the median across entries is
0.222. We also calculated the mean of $B_i^2$ in each entry. Its
median is 0.1004 under observed phase and 0.0999 after shuffling, and
its correlation with local W/S density barely changes (Spearman
$rho = 0.870$ versus $0.859$).

#block(breakable: false)[
*Can W lie on the GC-richer stretch?* When W is the focal allele,
a positive $B_i$ predicts a reversal of the single-site preference.
We estimated $B_i$ at sites with enough complete tracts (median 53%
of W/S sites retained). Predicted reversals occur at a median 2.30%
of W/S sites versus 2.27% after shuffling.
]

For the sign response, 51 of 125 entries exceed their shuffled
values. For $B_i^"lin"$ across all callable W/S sites, the fraction
with a positive W-oriented response has observed and shuffled medians
of 7.41% and 7.34%, respectively; 44 entries exceed their shuffled
values.

*Does S tend to lie beside other G or C alleles?* Removing the
focal W contribution ($-1$) and reversing the sign to view the
neighbours from S gives $R_i = -1-B_i^"lin"$. We averaged observed
minus shuffled $R_i$ over W/S sites within entries. The S-bearing
chromosome has an excess of neighbouring G or C alleles in 112
of 125 entries (median 0.00884 weighted GC bases per
site, interquartile range 0.00305--0.01739). The excess is positive in
107 entries under all four tract models. For 101 pairs the 95% genomic
block bootstrap intervals lie above zero in every available alignment
direction. Five lie below zero and 19 are unresolved.

The excess is greater where fewer sites have enough complete tracts
($rho = -0.560$). Restricting the observed and shuffled estimates to
those sites nearly halves the median to 0.00459, with 113 of 125
entries still positive.
Shared ancestry, clustered mutation, regional GC structure or assembly
error could also produce this pattern.

The excess is positive in 279 of 301 pseudohaplotype entries and
82 of 91 other entries. Both the toad and the lanternfish are
represented by pseudohaplotype assemblies. Predicted reversals
are slightly less frequent than after shuffling in _Spea_ (4.05%
versus 4.23%, 19.8% of sites retained) and _Electrona_ (3.17%
versus 3.27%, 11.9% retained).

== What human pedigrees show

In Icelandic pedigrees @palsson2025 we identified 459 noncrossovers
in which a W/S marker and a GC-conserving marker were copied
together. Because joint copying was required, the 286 offspring
inheriting the GC-conserving allele linked to S are simply the events
that transmitted S.

We then used a different selection rule. In 33 events with three
informative markers, both outer W/S markers were copied together.
Both S alleles lay on one chromosome.
The middle marker could come from either chromosome. Offspring
inherited the middle allele on the GC-richer background in 20
events. Randomly pairing the observed sources of the outer markers
with copying outcomes at the centre gives an expectation of 21.3
(#choose-ref(mode, <sec-conditional-co-transmission>, [Supplementary theory, “Conditional co-transmission in human noncrossovers”], [Appendix B, Conditional co-transmission in human noncrossovers])).

== Can linked transmission limit diversity?

In a three-site simulation with observed spacings and synthetic
rates, we kept bias at both outer markers fixed. Heterozygosity
at the GC-conserving centre is 1.10% lower under joint copying
than under equal transmission of either allele. With markers 20 bases
apart and rates scaled to $N_e = 10^6$, we cannot resolve the effect.

In a two-locus model with strong bias, mean time to common ancestry
is 0.798 of the neutral expectation at 256 gene copies and 0.794 at
512. The reduction stays near 20% even as the time available for
mutation nearly doubles (#choose-ref(mode, <sec-linked-pseudoselection>, [Supplementary theory, “Linked pseudoselection at a GC-conserving passenger”], [Appendix B, Linked pseudoselection at a GC-conserving passenger])). Let $M$ be the number of
gene copies, $b$ the strength of marker drive transmitted to a
GC-conserving passenger, and
$epsilon = min(alpha, beta, 1-alpha, 1-beta)$ the mutation margin for
marker mutation rates $alpha$ ($S arrow W$) and $beta$ ($W arrow S$).
Provided each pair state's one-step coalescence probability lies
between $epsilon^2 \/ M$ and $(1+b) \/ (epsilon M)$, which follows
from the pair-block inequalities proved symbolically in
#choose-ref(mode, <appendix-b>, [Supplementary theory], [Appendix B, Theory]), expected
coalescence time is bounded between $epsilon M \/ (1+b)$ and
$M \/ epsilon^2$ (#choose-ref(mode, <sec-two-locus-bound>, [Supplementary theory, “Two-locus coalescence-time bound”], [Appendix B, Two-locus coalescence-time bound])). For fixed rates with
$epsilon > 0$, linked transmission in this model can therefore shorten
genealogies but cannot cap genealogical time as copy number grows. The
same bound holds for symmetric four-nucleotide mutation under a GC-only
tract rule.

= Discussion

The survey changes the question from whether abundance matters to what
more abundance can buy. In the broad sample, median heterozygosity rises
while the 99th percentile barely moves: abundance can make a species
diverse, but more abundance adds little to the most diverse. The same
flattening appears in GC-changing and GC-conserving differences; it is
not known to be flat. Its 99th-percentile slope is sensitive to a few
species, taxa above ten million have similar median and upper slopes, and
demographic history or background selection could move both components
together. The survey therefore gives us a flattening to explain, not a
proven asymptote; a plateau can have a shallow gradient.

Single-site bias gives the clean positive result. If conversion removes
W and mutation restores it, expected W/S heterozygosity is bounded by the
ratio of mutation supply to conversion loss, and that bound does not
depend on effective population size. This is a true ceiling for
GC-changing diversity. It cannot act on GC-conserving sites: there a
preference for G or C cannot distinguish the two alleles, and yet the
same flattening appears there. Even for GC-changing diversity, the fitted
upper scale lies above the central human-rate prediction, leaving its
height not fully accounted for. Single-site bias is therefore a genuine ceiling
for one component, not a solution to total diversity.

This ceiling need not be fixed across species. If mutation spectra vary
with abundance, life history or GC context, the mutation supply—and
therefore the ceiling—can shift. The survey gives mixed hints: in
mammals the ratio of GC-changing to GC-conserving differences rises with
census size, in fishes it falls, and birds show no clear trend, while
overall GC content varies only slightly. These exploratory patterns do
not establish a changing mutation spectrum, but they identify a simple
way for the upper edge to slope rather than remain flat.

Linkage is the natural way to bring the unexplained component within
reach. Conversion copies tracts rather than single bases, so a tract
covering a GC-conserving site has roughly twice the chance of reaching
a GC-changing neighbour as random spacing predicts. Where phase is
resolved, we can see which alleles lie together: an offspring can
inherit A together with G even when only G has a direct advantage.
But opportunity is not transmission, and the Icelandic pedigrees show
the difficulty directly. In the two-marker events, both markers were
identified because they copied together, so the count of GC-linked
passengers is simply the transmission of S. That cannot distinguish
bias at one mismatch from a preference for a GC-richer tract. The
three-marker events let the middle site choose; offspring inherited
the GC-richer allele at about the random expectation. Those data leave
a preference for GC-richer tracts possible, not demonstrated.

The wider literature sharpens the same distinction between what
happens at a marker and what happens to a tract. One mouse study
found no aggregate GC bias in noncrossovers involving several SNPs
@li2019. By contrast, #cite(<gergelits2021>, form: "prose") found
substantial bias in both single- and multi-SNP noncrossovers and noted
that historical GC bias in the surrounding sequence and hotspot
ascertainment complicate the comparison. Long-read primate and human
sperm data also show bias in multi-variant events @porsborg2025.
#cite(<schweiger2026>, form: "prose") report 60.7% GC bias among
1,815 converted SNPs in 1,692 human sperm noncrossovers; the
corresponding estimate is 65.7% for converted SNPs in noncrossover
reads overlapping a DSB–PRDM9 motif ($n = 841$) and 62.3% in
multi-SNP tracts ($n = 218$ converted SNPs, 95% CI 55.7--68.6%). These
data show that multi-variant events carry GC bias, but both whole-tract
preference and mismatch processing could produce it. The same study
identifies an apparently pre-meiotic component with little evidence of
GC bias, so the choice of events also changes the bias estimate used in
the population model.

Even a genuine tract-level bias would have to clear a second barrier:
it must change the genealogy, not merely tilt a single transmission.
Gene conversion can carry an allele with a favoured neighbour, but
recombination can separate them again, so the effect over many
generations depends on how long the association lasts. At a given
mutation rate and low diversity, doubling the time since two copies
shared a common ancestor roughly doubles the expected number of
differences. Shortening that time by a fixed fraction still allows
diversity to rise. The two-locus coalescence-time bound makes the
requirement explicit: at fixed rates, even strong bias shortens
genealogies without capping genealogical time as copy number grows
(#choose-ref(mode, <sec-two-locus-bound>, [Supplementary theory, “Two-locus coalescence-time bound”], [Appendix B, Two-locus coalescence-time bound])). In this
model, linked transmission can lower and flatten the diversity curve,
but does not by itself set a fixed upper limit. The two mechanisms
therefore differ in their population-size dependence: the single-site
ceiling is independent of $M$, whereas the linked additional rate of
diversity loss, $C_M$, is $O(1\/M)$. Ordinary drift also scales as
$1\/M$, so the linked effect can remain substantial relative to drift
even as both rates vanish. In the strong-bias example above,
genealogical time is still about 20% shorter than neutral. To cap total
heterozygosity, biased transmission would need to offset the extra
time for mutation as populations grow, even as recombination changes
which alleles travel together.

#block(breakable: false)[
The decisive test is to change phase rather than read it backwards
from the passenger. With the focal mismatch and marker spacing held
fixed, changing which chromosome carries the surrounding G and C
alleles could alter transmission beyond what mismatch-specific bias
and joint copying predict (@fig_repair). Tests of this prediction
would require events identified independently of the passenger
outcome, accounting for break initiation, donor orientation, mismatch
context and event detection. In yeast crossovers the terminal
mismatches were more informative than total GC content @lesecque2013.
To attribute an effect to D-loop persistence we would also need to
measure how long the intermediate remains paired after synthesis
begins. Linked GC-biased transmission is a plausible bridge between
the two components and a candidate contributor to Lewontin's Plateau.
In the two-locus model at fixed rates, it can shorten genealogies
without stopping their growth as copy number increases. Whether linked
transmission measurably contributes to the observed flattening, and what
sets its height, remain open.
]

#set par(leading: 0.67em, spacing: .78em)
= Methods <sec-methods>

== Measuring diversity

We count single-base differences between homologues. Both components
use all aligned core sites, including matches, as their denominator.
$ pi_(c o) = frac(n_(A T) + n_(C G), n_"aligned"), quad
  pi_(c h) = frac(n_(A C) + n_(A G) + n_(T C) + n_(T G), n_"aligned"), $
and $pi = pi_(c o) + pi_(c h)$. Here $pi_(c o)$ is GC-conserving
diversity and $pi_(c h)$ is GC-changing diversity. The share of
differences that conserve GC is $pi_(c o) \/ pi$. In the toad, for
example, GC-conserving differences account for 0.377% of aligned
sites and about 23% of all single-base differences. The model quantity
$pi_(W\/S) = E[2f(1-f)]$, with $f$ the W frequency, is expected
heterozygosity at a W/S site (@fig_single_site).

We approximate effective size by $pi \/ (4 mu)$ or, for the core, by
$N_(e,c o) = pi_(c o) \/ (4 mu_(c o))$, denoted $N_(e,c o r e)$. Both estimates reuse heterozygosity and could
themselves reflect linked transmission. We estimate census size
independently from abundance records. Unless stated otherwise,
$mu = mu_(c o) = 10^(-8)$.

== Paired assemblies and the aligned core

We paired assemblies using project, species and haplotype records.
Of 528 candidate pairs, 493 have matching specimen identifiers
(ToLIDs) in both names. The other 35 lack a comparable identifier
in at least one name. We did not compare BioSample identifiers.
FastGA aligned the assemblies in each direction at default settings
with `-pafx`. For census analyses we filtered the pairwise mapping
format (PAF) files with SweepGA `--num-mappings 1:1`. For tract
analyses we considered records in descending score order, keeping
each only if it overlapped no retained record on either assembly
(#choose-ref(mode, <appendix-d>, [Supplementary Methods], [Appendix D, Extended methods])).

CIGAR counts and denominators omit runs of at least 20 consecutive
mismatches. SNV estimates average available directions (`analysis/vgp500_pi.py`);
tract statistics weight directions, then pairs, by eligible focal sites.
Median relative SNV discrepancy across reciprocal pairs was 2.92%
(#choose-ref(mode, <fig_s7>, [Supplementary Fig. S7], [Figure S7])). Primary and alternate assembly paths give local
phase, but collapse, polishing and misassembly can distort differences
@rhie2021.

We classify 1 Mb windows separately in each direction. Core windows
have at most twice the species’ median mismatch density. Among
denser windows, we assign those whose transition fraction falls no
more than 0.05 below the low-density baseline (the median transition
fraction of the core windows) to the fast fringe. We group the
remainder as transversion-rich windows (`junk` in the code). For each
group we report aligned fractions, $pi$, transition fractions and
class ratios of GC-changing to GC-conserving differences (amendment
A4, `analysis/two_compartment.R`).

== Census sizes and survey fits

We used global abundance estimates for birds and land mammals
@callaghan2021 @greenspoon2023, RAM Legacy v4.63 stock biomass
@ricard2023 divided by adult mass to give numbers of individuals, and
totals from IUCN assessments.
Body masses came from Myhrvold et al. (2015), FishBase, GBIF and
the primary literature. We recorded conversions and excluded
estimates covering only part of a species’ range (`results/vgp500/v1`).

For the 256 taxa with $N_c >= 10^4$, we fitted a separate log–log
regression of heterozygosity on census size at each percentile,
giving each taxon equal weight.
These exploratory fits have free intercepts and slopes and omit
phylogenetic covariance. A slope $b$ gives a relative change of
$100 (10^b - 1)$ per cent per tenfold difference in census size.
Within a genome the two components of heterozygosity add. Their
separately fitted percentile slopes need not sum to the slope of
total heterozygosity.

For the black curve in @fig_pi_vs_nc we used the original core
alignments of all 275 taxa, weighting each by $log_(10) N_c$. We
minimised 99th-percentile loss for total core $pi$ over a grid of
$u delta$. The asymptote is $A = mu \/ (u delta) = 0.0149729$ and
the curve reaches half that value at $N_c = A \/ (4 mu) = 374,322$.
Here $u delta = 6.68 times 10^(-7)$ sets the bend in the curve.
The fit cannot identify a molecular rate. Fitting $pi_(c h)$ gives
$u delta = 8.21 times 10^(-7)$ (@fig_single_site). The historical
reference $L = 0.0165$ is the maximum diversity in the screened
census sample plus a margin.

For the binned analysis we retained half-decade bins with at least
four entries and weighted each bin by its entry count. The survey uses core estimates
for flagged entries, whole-alignment values for other entries with
compartments, and original SNV estimates otherwise. Analyses of
screened core maxima are exploratory (“Sensitivity of the estimated
slopes”).

Phylogenetic analyses use the official VGP Phase 1 tree
(#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees]; ROADIES
v1.1.16b, 123,141 deep-mode gene trees reconciled by constrained
ASTRAL-Pro3, 581 tips), which matches 512 of 514 named labels after
synonym reconciliation (99.6%; name map with results). Independent contrasts use
branch lengths in expected substitutions per site; regressions through
the origin use total core diversity (#choose-ref(mode, <tab_pgls>, [Supplementary Table S20], [Table S20])) and core
components (192 screened entries; 82 at $N_c > 10^7$). Only the whole-genome
sensitivity analysis uses dated class trees for mammals @upham2019,
birds @mctavish2025 and ray-finned fishes @rabosky2018.

== Using census size in the conversion model

Pedigree and exome studies @halldorsson2016 @narasimhan2017
count different events and use different denominators. We therefore
vary the rates in sensitivity analyses. To calculate $d = u delta$
per heterozygote per generation, coverage $u$ and transmission
probability $1\/2 + delta$ must refer to the same eligible events.
Rates per marker, gamete or meiosis must first be expressed on the
same basis. No further diploidy factor is needed. If bias varies
by sex, age, sequence or tract length, the product must be averaged
over those contexts. We assume a GC-to-AT mutation rate because
the exome study measures total coding mutation per base per generation.

How large could $u delta$ be if we set $N_e = N_c$ and require the
W/S curve to lie at or above every observation? The largest admissible
value is $min_i (mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)))$ if positive.
For 33 taxa (20 screened), $pi_(c h) > 4 N_c mu$, so no positive value
works for the full sample. Removing those taxa leaves 242. For them
the largest admissible $u delta$ is $3.35 times 10^(-7)$, giving an
asymptote of 0.0298, 4.2 times the central value of 0.0071.

At $N_c >= 10^7$, the 82 screened taxa and all 109 taxa give the same
maximum $u delta$. _Peromyscus maniculatus_ ($pi_(c h) = 0.012145$ at
$N_c = 4.0 times 10^8$) sets this maximum at $u delta = 8.23 times
10^(-7)$, giving $mu \/ (u delta) = 0.01215$. At high census sizes
the fit primarily constrains this ratio. It provides no independent
estimate of the molecular rates or of $N_e$. Fitting both rates
to total core $pi$ gives $A = 0.01646$ at roughly 387 times the reference
mutation rate and 168 times the central $u delta$ product. The data cannot
reliably distinguish the two rates (“Census-axis substitution details”,
`analysis/central_gbgc_fit.py`).

== Probability that a tract spans neighbouring differences <sec-tract-prob>

For every GC-conserving difference, `analysis/vc_count_tract.c`
records the joint distances to the nearest W/S difference on each
side, including sites with one or both neighbours missing. It sorts
sites by query coordinate within contigs and uses 24 logarithmic
bins (four per decade) plus an edge bin. Focal sites and neighbours
must pass the current PAF core masks. We average each of $q_"both"$ and
$q_"any"$ within species, weighting bins by their counts of
GC-conserving sites.

For each direction, the program's `matches`, `mismatches` and
`target_cols` counts must agree with those in `.complete.json`. Its
regression test uses a shuffled two-contig alignment with both
strands and a full-core mask. The program rejects interleaved contigs.

The human model @masaki2025 mixes two geometric tract-length
distributions with means of 16.9 and 724.7 bp. Long events account
for a fraction 0.00525 of the total.
`analysis/tract_opportunity.R` reuses the histogram across length models.
Event fractions $f_j$ and means $m_j$ give reach
$K(d) = sum_j w_j (1 - 1 \/ m_j)^d$, which combines the component means
with length-biased weights $w_j = f_j m_j \/ sum_k f_k m_k$.
We compare the human mixture with the short-only, long-shift
and mean-only models. For flank distances $a$ and $b$,
$q_"both" = K(a+b)$ and $q_"any" = K(a) + K(b) - K(a+b)$.
Absent flanks contribute zero. A tract can cover two W/S sites on
the same side, so $q_"both"$ undercounts tracts with multiple
W/S differences.

#block(breakable: false)[
In the Poisson reference, distances on either side are independent
exponential variables at the whole-genome or core W/S density~$rho$.
One tract spans both sides, so they share its length component.
With $z_j = rho \/ (rho - log(1 - 1 \/ m_j))$, the reference probabilities
for at least one side and both sides are $sum_j w_j (2 z_j - z_j^2)$
and $sum_j w_j z_j^2$. Neither calculation uses the asymptote
fitted in Figure 1. For plotting only, the unclassified entry (`?`) uses the mammal
colour.
]

== Directional exposure and local phase

On the same core masks, orient $D_(i)(T) = a_i sum_(j in T) s_j$ to W
($a_i = -s_i$) at W/S sites and to the query ($a_i = 1$) otherwise:
$s_j = +1$ for query G/C, $-1$ for target G/C, and zero for GC-conserving
differences. The sign response and the bounded response
($D_i(T) \/ (1 + |D_i(T)|)$) require tracts within one unmasked,
ungapped core run. Missing or ambiguous bases, indels, non-core
windows and record boundaries break runs. Complete sites require at least
two accepted draws per positive-weight component (16 attempts each).
We estimate the sign response only from tracts we can observe in full,
retaining the original weights for short and long tracts. Across
classes, attempt-weighted retention is 77% for the short component, 16%
for the long component and 74% for the 20.6-bp component of the
mean-only model. Human-mixture
median complete fractions are 46% for GC-conserving sites (entry range
7--77%) and 53% for W/S sites (9--81%).

The linear response
$B_i^"lin" = a_i sum_(j in "run"(i)) s_j K(|x_i - x_j|)$ includes
the focal position. We sum within the same uninterrupted alignment
without redistributing weight beyond its ends. We analyse 125
maternal/paternal or haplotype 1/2 pairs separately from 302
pseudohaplotype pairs (including _Spea_ and _Electrona_) and
100 other pairs.

We shuffle signs in groups of 20 consecutive W/S variants within
5-Mb blocks, preserving positions, regional GC counts and the focal
genotype. We average observed minus shuffled reinforcement over W/S
sites within each entry and weight entries equally. For each pair
and direction we resample the same blocks for the observed and
shuffled sums
(#choose-ref(mode, <sec-directional-exposure>, [“Directional exposure of individual alleles”], [“Directional exposure of individual alleles”]) and #choose-ref(mode, <sec-haplotypic-reinforcement>, [“Haplotypic reinforcement of the focal GC allele”], [“Haplotypic reinforcement of the focal GC allele”]), #choose-ref(mode, <appendix-c>, [Supplementary Results], [Appendix C, Additional results]),
`analysis/phase2/README.md`).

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

Lean 4 verifies the W/S bound at stationarity of the mean, the algebra
for partial phase randomisation, mutation and the neutral low-mutation
baseline, and the two-locus passenger pair bounds. `PhaseReversal.lean` proves orientation
invariance for a stipulated per-mismatch resolution probability.
Sequence-dependent D-loop survival, preferential transmission of
GC-richer tracts and an upper limit on within-species heterozygosity remain hypotheses
(#choose-ref(mode, <sec-formalisation>, [“Formalisation”, Supplementary Methods], [Appendix D, Formalisation])).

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
surveyed here.

All authors wrote the manuscript. E.G. conceived the
study, designed the theoretical model and the data analysis, developed
the measurement pipeline and the Lean formalisation, and compiled the
census sizes. S.C. developed the alignments used to estimate
within-individual diversity from whole-genome assemblies. F.S.
contributed the method for excluding segmental duplications.

= AI-use declaration

E.G., S.C. and F.S. designed the study and directed the analyses. AI coding agents in
pi.dev, on LunaRoute-served models (DeepSeek-V4.1-Flash including the
1214 build, GLM-5.3 and GLM-5.3-Flash, inkling-2-small, Amazon Ergo,
Muse-Spark-Open), helped implement and run analyses, test code, prepare
figures, and edit the manuscript in November–December 2026. We used the
OpenAI web interface (GPT-6.3 Astra and GPT-6.2 Astra) for secondary
review of the argument, code and results, numerical checks, proposed
sensitivity analyses, and figure design. Final copy editing suggestions
were aided by these models. Appendix F records all provider/model
identifiers and token usage observed in the pi session traces,
including exploratory and review-subagent sessions. The authors take
responsibility for the manuscript and its conclusions.

= Data availability

#link("https://doi.org/10.5281/zenodo.25267028")[Zenodo (10.5281/zenodo.25267028)]
archives the analysis code, formal proofs, summary tables,
alignment manifest and AI session records for release `v3.0-ptrsb`,
alongside that release’s manuscript, supplement and combined PDF. The
#link("https://github.com/livingcodeslab/lewontin-paradox")[project repository]
holds the full commit history. The alignment manifest lists public GenomeArk URLs
and SHA-256 checksums for all 1,053 raw input files. See
`docs/alignment-provenance.md` for retrieval and filtering instructions,
and for the availability of intermediate files.

= References

#text(size: 9.65pt)[
  #set par(justify: false, first-line-indent: 0pt, hanging-indent: 1.25em, leading: .61em, spacing: 1em)
  // Typst 0.15 renamed the CSE name-year style; support both 0.14 and 0.15.
  #let cse-style = if sys.version >= version(0, 15) { "cse-name-year" } else { "council-of-science-editors-author-date" }
  #bibliography("references.bib", style: cse-style, full: true, title: none)
]
]
