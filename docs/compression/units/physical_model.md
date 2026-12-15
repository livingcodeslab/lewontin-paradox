# Unit `physical_model`

Starts at `'= A physical model of biased transmission'`; ends before `'== GC-changing and GC-conserving diversity rise together'`. Prose target: **720** words.
Current prose words: **1143**.

## Unit-specific notes

This unit covers the physical model and the single-site calculation (including "How close is the single-site calculation?"). Keep the mechanism (a GC-richer template might support longer pairing after synthesis begins), the distinction from mismatch-specific bias and ordinary copying, the persistence definition from extension initiation, and the scope of PhaseReversal. Keep the isolated-site inequality and its 0.71% central value, the 1.22% fitted GC-changing scale, the 23 of 275 comparison, and the honest discrepancy statement. Refer to main Figure 2 (repair schematic) and to Supplementary Fig. S29 (single-site figure). Do not say gBGC is dropped; do not infer a D-loop lifetime or donor preference as fact. Avoid repeating the later linked-variation results.

## Original excerpt (frozen base `9680e1a`)

```typst
= A physical model of biased transmission

== Recombination acts on contiguous DNA

Meiotic double-strand breaks are resected to single-stranded tails that
recognize and invade a homologous duplex. The invading end forms a
D-loop and primes DNA synthesis. The extended strand can disengage,
reinvade, extend again and even use a different template before repair
is completed. Noncrossover resolution retains the original flanking
chromosome; crossover-associated branch migration shares early
intermediates but resolves them differently. High-resolution yeast
tetrads support repeated invasion in both outcome classes @ahuja2021.
The inherited tract is the surviving record of this potentially
more complicated molecular history.

== Sequence can affect the lifetime of repair intermediates

The sequence dependence of these interactions is experimentally
accessible. The lifetime of short Rad51 recognition intermediates
scales with the melting temperature of the paired microhomology
@qi2015, and homology recognition and strand exchange proceed through
successive stabilization of base triplets @lee2015 @lee2017.
Disruption is sequence-dependent too. Bacterial RecQ unwinds less
stable DNA more readily and pauses at more stable duplex regions; its
HRDC domain amplifies those pauses. This provides a physical precedent
for sequence-dependent processing that could discriminate between strand
invasions @seol2019; the meiotic counterpart remains to be
established.
GC pairs can also increase the residence time of a migrating Holliday
junction @karymov2008. Mismatch tolerance differs between
RAD51 and DMC1 and depends on mismatch identity, position and
distribution @borgogno2016 @luo2021 @xu2021.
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
differently @gupta1998 @gupta1999 @gupta2001. The net transmission bias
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
(Supplementary Fig. S29).
```
