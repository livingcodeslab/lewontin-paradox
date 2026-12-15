= A physical model of biased transmission

== Recombination acts on contiguous DNA

Meiotic double-strand breaks are resected to single-stranded tails that
invade a homologue. The invading end forms a D-loop and primes synthesis;
the extended strand can disengage, reinvade and switch templates before
repair. Noncrossovers retain the original flanking chromosome; branch
migration shares early intermediates but resolves crossovers differently.
High-resolution yeast tetrads support repeated invasion in both outcome
classes @ahuja2021; inherited tracts record potentially complicated molecular
histories.

== Sequence can affect the lifetime of repair intermediates

Short Rad51 recognition-intermediate lifetimes scale with
paired-microhomology melting temperature @qi2015, homology recognition and
strand exchange proceed through base-triplet stabilisation @lee2015 @lee2017,
and GC pairs can prolong Holliday-junction residence during migration
@karymov2008.
Bacterial RecQ/HRDC provides a physical precedent for sequence-dependent
processing @seol2019; the meiotic counterpart remains unestablished. RAD51
and DMC1 mismatch tolerance depends on mismatch identity, position and
distribution @borgogno2016 @luo2021 @xu2021.

== The persistence hypothesis

Once synthesis begins, the copied strand may remain paired longer with a
GC-richer template. If this extra pairing permits further synthesis and more
copied DNA survives repair, neighbouring alleles can travel together,
including a variant that leaves GC content unchanged. Persistence means
survival after extension begins, not mismatch-specific resolution or ordinary
copying alone.

Write W for A or T and S for G or C. GC-biased gene conversion (gBGC) is
preferential S transmission at W/S differences; persistence adds a
tract-level effect: even a locally GC-decreasing allele can travel with a
favoured tract. Phase can change predicted transmission (@fig_repair).

#figure(
  image("results/vgp500/v1/figs/fig02_theory.pdf", width: 100%),
  caption: [A physical hypothesis for tract-level GC-biased transmission.
  _A:_ resected-end invasion, synthesis, D-loop disassembly and
  reinvasion, followed by annealing and noncrossover repair; branch
  migration and Holliday-junction resolution are the related
  crossover pathway. Strand polarity and the recipient, donor and newly
  synthesized DNA are distinguished. Pathway after
  #cite(<ahuja2021>, form: "prose").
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

== The physical complication

GC-rich pairing may stabilise an established intermediate while a GC-rich
donor duplex resists opening for invasion. Human DMC1 and RAD51 studies show
that substrate GC content affects homologous pairing and productive strand
exchange differently @gupta1998 @gupta1999 @gupta2001. GC content alone
does not determine the relevant free energies, and longer lifetime need not
increase donor transmission. The hypothesis concerns persistence
and productive processing after an intermediate is established; its sign
requires experimental confirmation. Equal-length, gap-free homologues
differing only by A/T or C/G substitutions can have identical GC counts, so
shared GC richness supplies no directional contrast, although sequence order
may.

= From one mismatch to linked variation

== From repair histories to the isolated-mismatch limit

For local sequence $H$ inherited after repair, context $C$ includes parental
sequences, phase, event conditions and focal-site coverage. Weight histories
by $w(H | C)$ and normalise:
$ P(H | C) = w(H | C) \/ sum_(H') w(H' | C). $
Define $T_D$ as time from extension initiation to D-loop disruption:
$ S(t | C) = P(T_D > t | "extension initiated", C). $
The origin $t = 0$ is the start of synthesis, not recognition or completed
repair. Fix the compared donor interval before extension at matched initial
extension length; measuring GC on the final tract would define the predictor
through survival.

The hypothesis is that otherwise comparable GC-richer copied segments can
have greater conditional persistence at a fixed elapsed time after extension
begins; later processing also shapes transmission.
At a W/S heterozygote $i$, strong-allele outcomes give
$ b_i(C) = sum_(H: H_i in {"G","C"}) P(H | C). $
Averaging over repair contexts gives $b$ and conditional excess
$delta = b - 1/2$. One informative difference leaves W and S as alternatives:
the physical model's analytically tractable marginal limit.

Let $u$ be noncrossover coverage of a W/S heterozygote per generation and
$delta$ the excess S-transmission probability among covered informative
events. On the same sampling unit, the per-generation excess is
$d = u delta$ and the genic coefficient is $s = 2d$. This assumes coverage
and bias can be combined over sampled contexts; it does not distinguish a
converted marker from a complete meiosis (Methods).

For W-allele frequency $f$, fixed rates give the mean update
$ E[Delta f] = mu_(S arrow W)(1-E[f]) - mu_(W arrow S)E[f]
      - 2 u delta E[f(1-f)]. $
At stationarity, with $u delta > 0$ and zero-mean sampling noise conditional
on $f$,
$ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
      \/ (u delta) <= mu_(S arrow W) \/ (u delta). $
It bounds expected W/S-site heterozygosity, not total heterozygosity or every
generation or species. For this bound, Lean checks the finite-state
implication of the stipulated mean update and stationarity, not the
tract-level phase prediction.

Under weak bias and low diversity, the symmetric-mutation approximation
recovers approximately $4 N_e mu$; fixed bias strengthens against drift as
$N_e$ grows. The crossover is $N_e^* approx 1\/(4u delta)$. With weak drift
and W rare, the balance approaches
$f^* approx mu_(S arrow W)\/(2u delta)$ and
$E[2f(1-f)] approx mu_(S arrow W)\/(u delta)$. We use
$H(N_e) = 4 mu N_e \/ (1 + 4 mu N_e \/ B)$, with $B = mu\/(u delta)$, only
to interpolate smoothly between these limits. Its precise shape and
total-diversity behaviour remain open.

== How close is the single-site calculation?

Three scales summarise the comparison: the central human-parameter scale is
0.71%, the W/S upper-quantile fit is 1.22%, and the largest observed W/S
component in the census sample is 1.27% (_Spea_). The fit is about 1.7 times
the central scale, inside the wider sensitivity interval 0.4–1.8%, but outside
the 0.635–0.812% interval from separate conversion and bias point estimates.
That quantitative discrepancy requires explanation. The central value is
exceeded by 23 of 275 survey entries; it is not an empirical bound
(Supplementary Fig. S29).
