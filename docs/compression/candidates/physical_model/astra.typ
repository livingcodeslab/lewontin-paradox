= A physical model of biased transmission

== The persistence hypothesis

An inherited tract need not record every round of copying. Resection at
meiotic double-strand breaks exposes single-stranded tails. A tail
recognises and invades a homologous duplex, forming a D-loop and priming
DNA synthesis. The extended strand can disengage, reinvade and resume
copying, even on another template. Noncrossovers retain the original
flanks; crossovers share early intermediates but resolve them differently
(@fig_repair).
High-resolution yeast tetrads support repeated invasion in both pathways
@ahuja2021.

A GC-richer template might stay paired longer with the newly copied
strand. If that permits further synthesis and more copied DNA survives
repair, neighbouring alleles could share a transmission advantage.

Sequence affects both pairing and disruption. The lifetime of short Rad51
recognition intermediates scales with microhomology melting temperature
@qi2015. Recognition and strand exchange proceed by stabilising successive
base triplets @lee2015 @lee2017. Bacterial RecQ preferentially unwinds
less stable DNA; its HRDC domain accentuates pauses at more stable
duplexes @seol2019. Whether meiotic repair similarly distinguishes
invasions is unknown. GC pairs can prolong the residence of a migrating
Holliday junction @karymov2008. Mismatch tolerance differs between RAD51
and DMC1 and varies with mismatch identity, position and distribution
@borgogno2016 @luo2021 @xu2021.

Yet GC-rich DNA may resist opening for invasion while stabilising
subsequent pairing. In human DMC1 and RAD51 assays, substrate GC content
can affect homologous pairing and productive strand exchange differently
@gupta1998 @gupta1999 @gupta2001. GC count alone cannot determine free
energies. Experiments must establish whether longer pairing favours
donor transmission after disengagement, annealing and repair.

Let $C$ specify parental sequences, phase and event conditions including
focal-site coverage. Measure $T_D$ from the start of DNA synthesis
($t = 0$) to D-loop disruption. Conditional persistence is
$ S(t | C) = P(T_D > t | "extension initiated", C). $
At fixed $t$ we predict higher $S(t | C)$ for otherwise comparable
GC-richer segments. Fix the donor interval before extension and match
initial extension lengths so survival cannot determine which bases count.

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

== What phase can change

GC-biased gene conversion (gBGC) describes preferential transmission of
S (G or C) over W (A or T). Ordinary co-copying can carry a neighbour
with S under mismatch-specific bias alone. `PhaseReversal.lean` proves
only that swapping donor and recipient leaves the stipulated per-mismatch
probability of resolving to S unchanged.

If repair favours the whole GC-richer tract, swapping the central alleles
in panel C switches the favoured GC-conserving passenger from A to T.
Unphased genotypes, spacing and total GC stay fixed. Swapping one flank
instead leaves one GC gain per homologue. GC counts also match between
equal-length, gap-free homologues differing only by A/T or C/G
substitutions. Direction then requires an independently motivated
asymmetry, for example in sequence order.

Even W can benefit. In ATG/GCT, preferential copying of GCT favours T
over G at the third site while adding one GC base overall.

= From one mismatch to linked variation

== The isolated W/S site

For each inherited local sequence $H$, the weight $w(H | C)$ reflects
the probability of its repair histories:
$ P(H | C) = w(H | C) \/ sum_(H') w(H' | C). $
At a W/S heterozygote $i$, the probability of transmitting S is
$ b_i(C) = sum_(H: H_i in {"G","C"}) P(H | C). $
One informative difference leaves only W and S. Averaging $b_i(C)$ over
covered informative events gives $b$ and the conditional excess
$delta = b - 1/2$.

Unbiased conversion can alter associations among sites without changing
expected allele frequencies (Supplementary theory, tetrad calculation and
marginal coalescent). Let $u$ denote per-generation noncrossover
conversion coverage at a W/S heterozygote. Then $d = u delta$ is the
excess per generation and $s = 2d$ the genic coefficient. We assume
$u$ and $delta$ combine across contexts on the same sampling unit.
Converted markers and meioses are not interchangeable (Methods).

At fixed rates, W-allele frequency $f$ changes in expectation by
$ E[Delta f] = mu_(S arrow W)(1-E[f]) - mu_(W arrow S)E[f]
      - 2 u delta E[f(1-f)]. $
For $u delta > 0$ and zero-mean sampling noise conditional on $f$,
stationarity of the mean implies
$ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
      \/ (u delta) <= mu_(S arrow W) \/ (u delta). $
This bound, verified in Lean for finite state spaces, concerns expected
W/S-site heterozygosity, not every generation, every species or total
diversity.

With symmetric mutation, weak bias and low diversity, heterozygosity is
near $4 N_e mu$. A fixed bias strengthens relative to drift as $N_e$
grows, with crossover at $N_e^* approx 1\/(4u delta)$. With weak drift
and W rare, $f^* approx mu_(S arrow W)\/(2u delta)$ and
$E[2f(1-f)] approx mu_(S arrow W)\/(u delta)$. The curve
$H(N_e) = 4 mu N_e \/ (1 + 4 mu N_e \/ B)$, with $B = mu\/(u delta)$,
is only a smooth interpolation. The transition's shape and the behaviour
of total diversity remain open.

== How close is the single-site calculation?

The central W/S scale from human parameters is 0.71%, not an empirical
bound. GC-changing diversity exceeds this scale in 23 of 275 census
entries and peaks at 1.27% in _Spea_ (Supplementary Fig. S29).

The exploratory upper-quantile fit against census size gives a GC-changing
scale of 1.22%, about 1.7 times the central value. The fit lies within
the wider sensitivity interval (0.4--1.8%) but outside the range from
separate conversion and bias point estimates (0.635--0.812%). The
discrepancy remains unexplained.
