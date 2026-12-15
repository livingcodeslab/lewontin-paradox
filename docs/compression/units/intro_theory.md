# Unit `intro_theory`

Starts at `'= Introduction'`; ends before `'= The empirical plateau'`. Prose target: **470** words.
Current prose words: **516**.

## Unit-specific notes

This unit covers the Introduction and the early theory section. Preserve the empirical opening contrast, the move from effective to census size, the neutral benchmark, the distinction between processes that lower $N_e$ and a size-independent boundary, and the statement of what the paper examines. Section 2 should remain the readable explanation of where the Figure 1 curve comes from: the low-diversity neutral approximation, the isolated W/S bound, the descriptive curve H(x) with fitted height A, and the census substitution. Do not duplicate the later derivation or imply that the stationary-mean inequality proves convergence or a particular functional form. Define GC and W/S before first use; the abstract already defines GC. Do not reintroduce "without imposing a plateau".

## Original excerpt (frozen base `9680e1a`)

```typst
= Introduction

The plains spadefoot toad (_Spea bombifrons_) and the Antarctic
lanternfish (_Electrona antarctica_) differ roughly sixteen-millionfold
in estimated census size, yet both have about 1.5% heterozygosity in the
aligned core of their genomes. Each value measures differences between
paired assemblies of one individual. Their contrast poses the
question carried through this paper: how can typical diversity keep
rising with population size when its highest observed values change so
little?

The familiar neutral benchmark at low mutation-scaled diversity is
$E[pi] approx 4 N_e mu$. It concerns effective population size, whereas
the survey measures census size, $N_c$. Lewontin's question @lewontin1974 therefore
contains two distinct objects: the height of the upper edge and the
distribution of species below that height. We call the shallow upper edge *Lewontin's Plateau*. We ask whether
it reflects a limit approached as effective population size grows.

Linked selection, reproductive skew, population structure and weak
genetic draft can reduce $N_e$ below $N_c$ and lower diversity, with
effects that depend on demography and genomic context @buffalo2021
@corbettdetig2015 @charlesworth2022 @achaz2023. These processes help
explain why species fall below a
neutral census-size expectation. They do not by themselves identify a
nearly size-independent upper boundary. Here, we examine the possibility
that a transmission bias in recombination could add that boundary while
leaving the initial rise intact.

A difficulty for this explanation is that G and C can still vary even
if biased conversion has driven A and T to low frequency
@charlesworth2022[“Biased Gene Conversion”]. A C/G
polymorphism gives neither allele a direct advantage under a rule that
favors GC, but the two alleles occupy different stretches of DNA. If
the fate of a repair intermediate depends on that surrounding sequence,
the two alleles may have different probabilities of transmission.
Paired vertebrate assemblies let us identify nearby differences and
establish which alleles lie together on each homolog. A single pair
can reveal the combinations available to repair, although it cannot
measure their population frequencies.

Can biased transmission at one difference reduce diversity at another?
If it can, the next question is whether that reduction grows strong
enough as population size increases to limit total diversity.

= What a diversity limit would require

When diversity is low, the neutral approximation $E[pi] approx 4 N_e mu$
predicts an initial rise with effective population size $N_e$. What
could slow that rise while diversity is still only a few per cent?

Write W for A or T and S for G or C. At an isolated W/S site, mutation
can restore W while biased conversion favours S. If conversion covers
the site with probability $u$ per generation and increases the chance
of transmitting S by $delta$ above one half, our fixed-rate model gives
$E[H_(W\/S)] <= mu_(S arrow W) \/ (u delta)$ at stationarity of the
mean. This bound is independent of $N_e$. We derive it below.

For total heterozygosity we ask what a transition from an initial rise
to a plateau might look like. We use the descriptive curve
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$. For small $x$ it follows
$4 mu x$. For large $x$ it approaches the fitted height $A$.
In @fig_pi_vs_nc we have estimates of census size $N_c$, so we plot
the curve with $x = N_c$. This substitution can move the apparent bend.
The isolated-site calculation leaves the height of a possible limit on
total diversity open.
```
