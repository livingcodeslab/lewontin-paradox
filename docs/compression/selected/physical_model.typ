= A physical model of biased transmission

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

GC-rich pairing may stabilise intermediates even as GC-rich duplexes
resist opening for invasion. In human DMC1 and RAD51 studies, substrate
GC can affect homologous pairing and productive strand exchange
differently @gupta1998 @gupta1999 @gupta2001. GC count does not set the
energetics, and longer pairing need not increase transmission. The net
bias reflects the whole pathway; its sign needs testing. Equal-length,
gap-free homologues differing only at A/T or C/G sites can have identical
GC counts; direction then requires an independently motivated asymmetry,
perhaps in sequence order.

Let $T_D$ measure time from extension initiation ($t = 0$) to D-loop
disruption. For parental sequences, phase and event conditions $C$
(including focal-site coverage), persistence at elapsed time $t$ is
$ S(t | C) = P(T_D > t | "extension initiated", C). $
Fix the compared donor intervals before extension, matching initial
extension length; computing GC over the tract ultimately copied would
define the predictor through the survival outcome itself.

= From one mismatch to linked variation

== From repair histories to the isolated-mismatch limit

For each inherited sequence $H$, normalise the probability weight
$w(H | C)$ of the repair histories producing it:
$ P(H | C) = w(H | C) \/ sum_(H') w(H' | C). $
Transmission of S at a covered W/S heterozygote $i$ has probability
$ b_i(C) = sum_(H: H_i in {"G","C"}) P(H | C). $
Averaging $b_i(C)$ over sampled contexts gives $b$ and conditional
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
$ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
      \/ (u delta) <= mu_(S arrow W) \/ (u delta). $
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

The central W/S scale from human parameters is 0.71%, not an empirical
bound: the observed GC-changing component exceeds the central scale
in 23 of 275 census entries (Supplementary Fig. S29). The exploratory
upper-quantile fit puts the GC-changing scale at 1.22%, about 1.7 times
the central scale. In the census sample, _Spea_ has the largest observed
GC-changing component, 1.27%. The fitted scale falls within the wider
sensitivity interval (0.4--1.8%) but outside the interval from separate
conversion and bias point estimates (0.635--0.812%). The gap between
the fitted and central scales remains unexplained.
