= Introduction

The plains spadefoot toad (_Spea bombifrons_) and the Antarctic
lanternfish (_Electrona antarctica_) differ roughly sixteen-millionfold
in estimated census size, yet both have about 1.5% heterozygosity in the
aligned core of their genomes. Each value measures differences between
one individual's paired assemblies. Their contrast poses the question
carried through this paper: how can typical diversity keep rising with
population size when its highest observed values change so little?

The familiar neutral benchmark at low mutation-scaled diversity,
$E[pi] approx 4 N_e mu$, concerns the effective population size $N_e$,
whereas the survey measures census size, $N_c$. Lewontin's question
@lewontin1974 therefore contains two distinct objects: the height of
the upper edge and the distribution of species beneath it. We call the
shallow upper edge *Lewontin's Plateau* and ask whether it reflects a
limit approached as $N_e$ grows.

Linked selection, reproductive skew, population structure and weak
genetic draft can reduce $N_e$ below $N_c$ and lower diversity, with
effects that depend on demography and genomic context @buffalo2021
@corbettdetig2015 @charlesworth2022 @achaz2023. Such processes help
explain why species fall below a neutral census-size expectation, but
by themselves do not identify a nearly size-independent upper boundary.
Here, we examine whether a transmission bias in recombination could
add that boundary while leaving the initial rise intact.

This explanation faces a difficulty: G and C can still vary even if
biased conversion has driven A and T to low frequency
@charlesworth2022[“Biased Gene Conversion”]. A C/G polymorphism gives
neither allele a direct advantage under a rule favouring GC, but the
two alleles occupy different stretches of DNA. If the fate of a repair
intermediate depends on that surrounding sequence, they may have
different probabilities of transmission. Paired vertebrate assemblies
establish which alleles lie together on each homolog—the combinations
available to repair—though a single pair cannot measure their
population frequencies.

Can biased transmission at one difference reduce diversity at another?
If it can, does that reduction grow strong enough as population size
increases to limit total diversity?

= What a diversity limit would require

At low diversity, the benchmark $E[pi] approx 4 N_e mu$ predicts an
initial rise with $N_e$. What could slow that rise while diversity is
still only a few per cent?

Write W for A or T and S for G or C. At an isolated W/S site, mutation
can restore W while biased conversion favours S. If conversion covers
the site with probability $u$ per generation and transmits S with
excess probability $delta$ above one half, our fixed-rate model gives
$E[H_(W\/S)] <= mu_(S arrow W) \/ (u delta)$ at stationarity of the
mean. This bound is independent of $N_e$. We derive it below.

For total heterozygosity, the descriptive curve
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$ illustrates what a transition from
initial rise to plateau might look like: it follows $4 mu x$ at small
$x$ and approaches the fitted height $A$ at large $x$. Because the
survey provides census sizes, @fig_pi_vs_nc plots the curve with
$x = N_c$; the substitution can move the apparent bend. The
isolated-site calculation leaves the height of a possible limit on
total diversity open.
