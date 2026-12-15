= Introduction

The plains spadefoot toad (_Spea bombifrons_) and the Antarctic
lanternfish (_Electrona antarctica_) differ roughly sixteen-millionfold
in estimated census size. Yet in each species, paired assemblies from
one individual show about 1.5% heterozygosity in the aligned genome
core. How can typical diversity keep rising with census size while the
highest observed values change so little?

We call this shallow upper edge *Lewontin's Plateau*. To address the
paradox @lewontin1974, we distinguish the height of the edge from the
distribution of species below it.

At low mutation-scaled diversity, the neutral benchmark
$E[pi] approx 4 N_e mu$ uses effective population size $N_e$, not the
census size $N_c$ estimated in our survey. Depending on demography and
genomic context, linked selection, reproductive skew, population
structure and weak genetic draft can reduce $N_e$ below $N_c$ and lower
diversity @buffalo2021 @corbettdetig2015 @charlesworth2022 @achaz2023.
These processes help explain why diversity can fall below the neutral
expectation based on $N_c$, but do not by themselves identify a nearly
size-independent upper boundary.

We ask whether the upper edge reflects a limit approached as $N_e$
grows. Could biased transmission during recombination set such a limit
yet leave the initial rise intact?

Even if gene conversion favouring guanine and cytosine (GC) makes A
and T rare, G and C can still vary
@charlesworth2022[“Biased Gene Conversion”]. At a C/G site this bias
gives neither allele a direct advantage. But C and G can have different
neighbours. If the surrounding sequence affects the fate of a repair
intermediate, transmission could favour one allele.

Paired vertebrate assemblies reveal nearby differences and, where
phase is resolved, which alleles lie together on each homologue. A
single pair can show the combinations available to repair, but not
their population frequencies.

Can biased transmission at one site reduce diversity at another? If so,
does the effect strengthen enough as $N_e$ grows to limit total diversity?

= What a diversity limit would require

At low diversity, the neutral approximation $E[pi] approx 4 N_e mu$
predicts an initial rise proportional to $N_e$ for a given mutation
rate $mu$. What could slow that rise while diversity is still only a
few per cent?

Write W for A or T and S for G or C. At an isolated W/S site, biased
conversion favours S while mutation can restore W. Suppose conversion
covers the site with probability $u$ per generation. Given coverage,
the probability of transmitting S exceeds one half by $delta$. If the
mean frequency of W is stationary, our fixed-rate model bounds
expected W/S-site heterozygosity:
$E[H_(W\/S)] <= mu_(S arrow W) \/ (u delta)$. This bound is independent
of $N_e$. It does not tell us whether total heterozygosity approaches a
limit or how high that limit might be.

To illustrate how total heterozygosity might level off with population
size $x$, we use the descriptive curve
$H(x) = 4 mu x \/ (1 + 4 mu x \/ A)$. For small $x$ the curve follows
$4 mu x$, the neutral approximation when $x = N_e$. For large $x$ it
approaches the fitted height $A$. Because our survey estimates census
size, we set $x = N_c$ in @fig_pi_vs_nc. Substituting $N_c$ for $N_e$
can shift the apparent bend.
