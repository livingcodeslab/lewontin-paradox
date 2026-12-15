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
heterozygosity: $E[H_(W\/S)] <= mu_(S arrow W) \/ (u delta)$. We derive
the bound below.

To illustrate a possible transition from a neutral rise to a limit in
total heterozygosity, we use the descriptive curve
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$. It follows $4 mu x$ at small $x$
and approaches the fitted height $A$ at large $x$. In @fig_pi_vs_nc we
set $x = N_c$, substituting estimated census size for effective size.
That substitution can shift the apparent bend. The isolated-site bound
does not predict this curve or say whether total diversity levels off,
let alone at what height.
