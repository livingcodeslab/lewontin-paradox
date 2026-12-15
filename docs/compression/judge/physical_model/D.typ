= A physical model of biased transmission

== Recombination acts on contiguous DNA

Meiotic double-strand breaks are resected to single-stranded tails that
invade a homologous duplex, forming a D-loop that primes DNA synthesis.
The extending strand can disengage, reinvade and switch templates before
repair completes; high-resolution yeast tetrads support repeated invasion
in both crossover and noncrossover outcomes @ahuja2021.
The inherited tract is the surviving record of this potentially more
complicated molecular history.

== Sequence can affect the lifetime of repair intermediates

These interactions are experimentally sequence-dependent: the lifetime
of short Rad51 recognition intermediates scales with the melting
temperature of the paired microhomology @qi2015, GC pairs increase the
residence time of a migrating Holliday junction @karymov2008, and
mismatch tolerance differs between RAD51 and DMC1, depending on
mismatch identity, position and distribution @borgogno2016 @luo2021
@xu2021. The complete sequence context, not a GC count alone, is
therefore the relevant physical object.

== The persistence hypothesis

What could give a GC-richer donor a transmission advantage? Once
synthesis begins, the newly copied strand may remain paired longer
with a GC-richer template. If that extra time allows further synthesis
and more of the copied DNA survives repair, neighbouring alleles can
travel together, and a variant that leaves GC content unchanged can
benefit from the sequence around it.

GC-biased gene conversion (gBGC) describes preferential transmission of
S at W/S differences; the persistence hypothesis predicts a further
effect: even an allele that decreases GC locally can travel with a
favoured tract, and changing its phase can change the predicted
direction of transmission (@fig_repair).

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

In panel C, swapping the central alleles changes which passenger travels
with the higher-GC tract, while swapping one flanking pair instead
places one GC gain on each homolog and removes the contrast. A separate
ATG/GCT comparison shows how a local change can oppose the tract-level
direction: GCT has one more GC base than ATG, so preferential copying of
the GC-richer haplotype can favour T over G at the third site while
producing a net gain of one GC base.

== The physical complication

GC-rich pairing stabilizes an existing intermediate, yet a GC-rich
donor duplex resists the opening that initial invasion requires; human
DMC1 and RAD51 studies separate homologous pairing from productive
strand exchange, with substrate GC content affecting the two
differently @gupta1998 @gupta1999 @gupta2001. Net transmission
integrates recognition, invasion, extension, disengagement, annealing
and repair, so a longer intermediate lifetime does not necessarily
mean greater donor transmission, and the sign of the proposed effect
requires experimental confirmation. Equal-length, gap-free homologs
differing only by A/T or C/G substitutions can have identical GC
counts; shared GC richness then supplies no directional contrast,
although sequence order may.

= From one mismatch to linked variation

== From repair histories to the isolated-mismatch limit

Let $H$ be the local sequence inherited after repair and $C$ the
parental sequences, phase and event conditions, including coverage of
the focal site. Assign each outcome a weight $w(H | C)$ summarizing
the repair histories that produce it, normalized:
$ P(H | C) = w(H | C) \/ sum_(H') w(H' | C). $

The time origin matters. Let $T_D$ be the elapsed time from initiation
of extension to disruption of the D-loop intermediate, with conditional
survival function
$ S(t | C) = P(T_D > t | "extension initiated", C). $
The origin $t = 0$ is the start of DNA synthesis, not initial strand
recognition or completion of repair; the compared donor interval is
fixed before extension at matched initial extension length, because
computing GC over the tract ultimately copied would define the
predictor through the survival outcome itself. The directional
hypothesis is that otherwise comparable GC-richer copied segments can
have greater conditional persistence at a fixed elapsed time after
extension begins; persistence is only one factor in final transmission,
which also depends on later processing.

At a W/S heterozygote $i$, sum over outcomes carrying a strong allele:
$ b_i(C) = sum_(H: H_i in {"G","C"}) P(H | C). $
Averaging $b_i(C)$ over sampled repair contexts gives $b$, with
conditional excess $delta = b - 1/2$. With only one informative
difference, the alternatives reduce to W and S: the analytically
tractable marginal limit of the physical model.

With unbiased conversion the expected allele frequency is unchanged,
though conversion can still alter associations among sites; the tetrad
calculation and the marginal-coalescent connection are in Supplementary
Theory.

Let $u$ be the noncrossover conversion coverage of a W/S heterozygote
per generation and $delta$ the excess probability of transmitting S
among covered informative events. On the same sampling unit, the
per-generation excess is $d = u delta$. The product assumes coverage
and conditional bias combine over the sampled contexts, and does not
distinguish a converted marker from a complete meiosis (Methods).

If $f$ is the W-allele frequency, fixed rates give the mean update
$ E[Delta f] = mu_(S arrow W)(1-E[f]) - mu_(W arrow S)E[f]
      - 2 u delta E[f(1-f)]. $
At stationarity of the mean, for $u delta > 0$ and zero-mean sampling
noise conditional on $f$,
$ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
      \/ (u delta) <= mu_(S arrow W) \/ (u delta). $
This is a bound on expected heterozygosity at a W/S site, not on every
generation, every species, or total heterozygosity, and individual
generations may exceed it. For a finite state space, we verified in
Lean that the specified conditional mean update and stationarity of the
mean imply the bound on expected W/S heterozygosity.

In the weak-bias, low-diversity regime the symmetric-mutation
approximation recovers approximately $4 N_e mu$; as $N_e$ grows, the
population-scaled strength of a fixed bias increases, with crossover
$N_e^* approx 1\/(4u delta)$. We use
$H(N_e) = 4 mu N_e \/ (1 + 4 mu N_e \/ B)$, with
$B = mu\/(u delta)$, only as a smooth interpolation between those
limiting regimes; its precise shape, and the behaviour of total
diversity, remain to be established.

== How close is the single-site calculation?

Three scales summarize the comparison: the central human-parameter
scale 0.71%, the W/S upper-quantile fit 1.22%, and the largest
observed W/S component in the census sample, 1.27% (_Spea_). The fit
is about 1.7 times the central scale. It falls inside the wider
sensitivity interval 0.4–1.8%, but outside the 0.635–0.812% interval
from the separate conversion and bias point estimates. That
quantitative discrepancy requires explanation. The central value is
exceeded by 23 of the 275 census-bearing entries and is not itself an
empirical bound (Supplementary Fig. S29).
