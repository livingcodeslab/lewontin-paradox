= Introduction

The plains spadefoot toad (_Spea bombifrons_) and Antarctic lanternfish
(_Electrona antarctica_) differ roughly sixteen-millionfold in estimated
census size, yet each has about 1.5% heterozygosity in its aligned genome
core, measured between paired assemblies of one individual. Their contrast
frames our question: how can typical diversity keep rising with population
size when its highest observed values change so little?

At low mutation-scaled diversity, the familiar neutral benchmark
$E[pi] approx 4 N_e mu$ concerns effective population size, whereas the
survey measures census size, $N_c$. Lewontin's question @lewontin1974
therefore contains two distinct objects: the height of the upper edge and
the distribution of species below it. We call the shallow upper edge
*Lewontin's Plateau* and ask whether it reflects a limit approached as
effective population size grows.

Linked selection, reproductive skew, population structure and weak
genetic draft can reduce $N_e$ below $N_c$ and lower diversity, with
effects that depend on demography and genomic context @buffalo2021
@corbettdetig2015 @charlesworth2022 @achaz2023. These processes help
explain why species fall below a neutral census-size expectation, but do
not by themselves identify a nearly size-independent upper boundary. Here,
we examine whether a transmission bias in recombination could add that
boundary while leaving the initial rise intact.

A difficulty is that guanine and cytosine (GC) can still vary even if
biased conversion has driven A and T to low frequency
@charlesworth2022[“Biased Gene Conversion”]. At a C/G polymorphism, a rule
favouring GC gives neither allele a direct advantage, but the two alleles
occupy different sequence contexts. If the fate of a repair intermediate
depends on that surrounding sequence, the alleles may differ in transmission
probability. Paired vertebrate assemblies let us identify nearby differences
and phase them along each homolog. A single pair can reveal the combinations
available to repair, but not their population frequencies.

Can biased transmission at one difference reduce diversity at another? If
so, does that reduction grow strong enough with population size to limit
total diversity?

= What a diversity limit would require

At low diversity, the neutral approximation $E[pi] approx 4 N_e mu$
predicts an initial rise with effective population size $N_e$. What could
slow that rise while diversity is still only a few per cent?

Write W for A or T and S for G or C. At an isolated W/S site, mutation can
restore W while biased conversion favours S. If conversion covers the site
with probability $u$ per generation and raises the chance of transmitting S
by $delta$ above one half, our fixed-rate model gives
$E[H_(W\/S)] <= mu_(S arrow W) \/ (u delta)$ at stationarity of the mean.
The bound, derived below, is independent of $N_e$.

For total heterozygosity, we use the descriptive curve
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$ to ask how an initial rise might give
way to a plateau. It follows $4 mu x$ for small $x$ and approaches
the fitted height $A$ for large $x$. Because @fig_pi_vs_nc uses estimates
of census size $N_c$, we plot the curve with $x = N_c$. This substitution
can move the apparent bend. The isolated-site calculation leaves the height
of a possible limit on total diversity open.
