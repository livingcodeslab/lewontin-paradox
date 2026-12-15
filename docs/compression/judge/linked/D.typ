== GC-changing and GC-conserving diversity rise together

Separate exploratory phylogenetic regressions on core estimates from the
same screened entries ($n = 192$) gave census slopes of $+0.131$ per decade
for GC-changing diversity and $+0.124$ for GC-conserving diversity.
GC-changing diversity scaled nearly one-to-one with the GC-conserving
effective-size proxy in fishes, mammals and birds. A shift in local
genealogies could move both components without changing their ratio. So
could shared demography or background selection: parallel slopes do not
identify biased tract transmission.

At $mu_(c o) = 10^(-8)$, the largest screened proxy
$N_(e,c o) = pi_(c o)\/(4mu_(c o))$ is 94,692, below the central crossover
near 178,000. Setting $mu_(c o) = 2 times 10^(-9)$ instead puts 30 entries
above the central crossover and 9 above the fitted-W/S crossover. This
uncalibrated rate changes regime membership, not log-scale slopes. The
lack of selective flattening here constrains explanations of typical
diversity but does not test the predicted high-$N_e$ limit.

== How often can phase matter within a repair tract?

How often does a noncrossover tract covering a GC-conserving heterozygote
also reach a W/S neighbour? Tracts covering a focal site are length-biased:
for tract length $L$, the chance of reaching a site $d$ away is
$K(d) = E[(L-d)_+] \/ E[L]$. For nearest W/S neighbours at distances $a$
and $b$ on opposite sides, a contiguous tract reaches both by spanning
their separation: $q_"both" = K(a+b)$. Counting that overlap once gives
$q_"any" = K(a) + K(b) - K(a+b)$ for reaching at least one.

With the human tract-length mixture (@fig_tract_opportunity), medians
across 514 core survey entries were 0.490 versus 0.240 for reaching at
least one flank and 0.213 versus 0.088 for reaching both (observed versus
homogeneous random spacing at matched densities). In 191 screened
census-bearing entries, the medians were 0.471 versus 0.242 for at least
one flank and 0.202 versus 0.089 for both.

All 514 primary two-sided estimates exceeded their matched references.
The two-sided interquartile range was 0.179--0.262; the median within-entry
ratio $q_"both" \/ q_"any"$ was 0.434. Two-sided estimates were 0.277
versus 0.176 for _Spea_ and 0.335 versus 0.164 for _Electrona_ (observed
versus density-matched random spacing). These binned-distance estimates
describe co-coverage, not transmission. The two-sided estimate bounds
modelled multi-W/S coverage from below: it misses tracts with multiple
W/S differences on just one flank.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig4_phase.pdf", width: 100%),
  caption: [Tract opportunity, conditional on a tract covering a
  GC-conserving heterozygote. _A:_ probability of reaching at least one
  W/S difference; medians are 0.490 and 0.240 for the observed spacing
  and matched random reference. _B:_ probability of reaching a W/S
  difference on each side; medians are 0.213 and 0.088. Each point represents one
  of 514 core survey entries. “Other” denotes 11 non-vertebrate entries.
  Points use observed spacing. The dark curve in each panel gives
  the homogeneous random-spacing prediction at the density on the
  horizontal axis. Both use the same human tract-length mixture. These are modeled co-coverage
  probabilities, not transmission probabilities or estimates of lost
  diversity.],
) <fig_tract_opportunity>

Two-sided medians ranged from 0.110 with the short component alone to
0.375 with a 2% long component; moving distances to conservative and
permissive integer bin edges gave 0.190 and 0.241 under the primary
mixture. These are sensitivities, not confidence intervals
(Supplementary Results).

In a GC-count model, two W/S differences add if their S alleles share a
haplotype and cancel if they do not. In the 15 maternal/paternal-labelled
pilot entries, median retained-window fractions were 31.0% with any W/S
difference and 14.7% with multiple W/S differences. The median fraction
with nonzero GC contrast was 27.3% across all retained windows, 72.1%
among retained multi-W/S windows and 70.1% among retained long-component
windows. The observed and exact fair-swap fractions with nonzero contrast
tracked core W/S density equally closely (Spearman $rho = 0.946$ for
both), suggesting a largely geometric trend. These censored, modelled
window fractions are not fractions of the genome under selection.

== Which allele shares the GC-richer tract?

In a tract $T$ covering variant $i$, let $D_i$ be the GC count on the
focal allele’s haplotype minus that on the other. The sign response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$ gauges how consistently
the focal allele shares the GC-richer tract; the linear response
$B_i^"lin"$ gives the expected GC-count difference within the callable
run. Neither measures transmission, which requires observing repair
products.

For 125 haplotype-labelled pairs (15 maternal/paternal, 110 haplotype
1/2), we compared observed phase with a local permutation preserving
variant positions, regional GC counts and the focal genotype
(Supplementary Fig. S30). At GC-conserving sites, swapping the focal
allele leaves $|B_i|$ unchanged. The median entry mean of $|B_i|$ was
0.222. Similar sign mean-square medians (0.1004 observed, 0.0999
permuted) and correlations with core W/S density (Spearman $rho = 0.870$
and $0.859$, respectively) suggest that much of the modelled exposure
reflects spacing.

*Reversal.* A positive W-oriented response favours W under its tract
rule, reversing the single-site prediction. For observed and permuted
phase, the median reversal fractions were 2.30% and 2.27% by the sign
response, and 7.41% and 7.34% by the linear response. Only 51 of 125
entries exceeded their sign null and 44 their linear null. The sign
response required sufficient complete tracts (median retention 53% of W/S
sites); the linear response used all callable W/S sites.

*Reinforcement.* To measure the neighbours’ contribution to S, remove
the focal W contribution of $-1$ and reverse orientation:
$R_i = -1-B_i^"lin"$. The observed-minus-permuted $R_i$, averaged over W/S
sites per entry, was positive in 112 of 125 entries (median 0.00884
weighted GC bases per focal site; interquartile range 0.00305--0.01739),
and in 107 under all four tract models. In every available alignment
direction, 95% genomic-block bootstrap intervals lay above zero for 101
of 125 pairs and below zero for five; 19 were unresolved.

Excess reinforcement was larger at lower complete-site retention
($rho = -0.560$). On matched complete sites, the median nearly halved to
0.00459 but 113 of 125 entries were positive. Shared ancestry, clustered
mutation, regional GC structure and assembly error could contribute.

In separate class sensitivities, excess reinforcement was positive in
279 of 301 pseudohaplotype and 82 of 91 other entries. Among the
pseudohaplotypes, _Spea_ had 4.05% sign reversal versus a 4.23% null
(19.8% of W/S sites retained); _Electrona_ had 3.17% versus 3.27%
(11.9% of W/S sites retained).

== Human pedigrees and finite models

In Icelandic pedigrees @palsson2025, 286 of 459 noncrossovers converting
both a W/S and a GC-conserving marker transmitted the S-linked passenger.
Because both markers had to copy the same source, co-transmission follows
from S transmission and does not demonstrate preference for a GC-richer
tract. In 33 events selected on flanking-marker conversion, the middle
allele could be copied or retained. The GC-richer background’s middle
allele was transmitted in 20 events versus 21.3 expected by randomly
pairing observed flank sources with middle-marker copying outcomes
(Supplementary theory, “Conditional co-transmission in human
noncrossovers”).

In a three-site simulation with observed marker spacings and synthetic
rates, copying the middle allele with the selected tract reduced
middle-site heterozygosity by 1.10% relative to fair middle-site
transmission with the same flanking bias. A separate matched-scale
experiment at fixed spacing did not resolve the linked effect.

In a separate two-locus model with strong synthetic bias, mean time to
common ancestry for the passenger was 0.798 of the neutral expectation
at 256 gene copies and 0.794 at 512 gene copies. The proportional
reduction scarcely changed as the number of gene copies doubled
(Supplementary theory, “Linked pseudoselection at a GC-conserving
passenger”).
