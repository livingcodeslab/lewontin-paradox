== GC-changing and GC-conserving diversity rise together

In phylogenetic regressions on screened cores ($n = 192$), slopes per
decade of $N_c$ were $+0.131$ for GC-changing and $+0.124$ for
GC-conserving diversity. In fishes, mammals and birds, GC-changing diversity scaled almost
one-to-one with the effective-size proxy $N_(e,c o) = pi_(c o)\/(4mu_(c o))$
derived from GC-conserving diversity.

The lack of selective flattening limits the single-site explanation of
typical diversity but leaves the high-$N_e$ prediction untested.
With $mu_(c o) = 10^(-8)$, the largest screened $N_(e,c o)$ is 94,692,
below the central crossover of about 178,000. The multiplier $mu_(c o)$
lacks independent calibration. It cancels from log slopes, yet lowering
it to $2 times 10^(-9)$ puts 30 entries above the central crossover and
9 above the fitted-W/S crossover.

A change in local genealogies could affect both components yet vanish
from their ratio. Parallel slopes cannot distinguish biased tract
transmission from shared demography or background selection.

== The reach of a repair tract

How often does a noncrossover tract covering a GC-conserving
heterozygote reach a W/S neighbour? Conditioning on coverage favours
longer tracts. For tract length $L$, the probability of reaching
distance $d$ is $K(d) = E[(L-d)_+] \/ E[L]$. If the nearest W/S
neighbours flank the site at distances $a$ and $b$, the probability of
reaching at least one is $q_"any" = K(a) + K(b) - K(a+b)$.

Under the human tract-length mixture (@fig_tract_opportunity), median
$q_"any"$ across 514 core survey entries was 0.490 for observed
spacing (binned distances) versus 0.240 for homogeneous random spacing
at matched W/S density. Among 191 screened census-bearing entries the
corresponding medians were 0.471 and 0.242.

The term we subtracted to avoid double counting is the probability
that a contiguous tract reaches both neighbours, $q_"both" = K(a+b)$.
In a GC count, their S alleles reinforce each other on the same
homologue and cancel on opposite homologues. Since $q_"both"$ misses
multiple differences confined to one side, it gives a lower bound on
modelled multi-W/S opportunity.

All 514 two-sided estimates exceeded their entry-specific random
references. Median $q_"both"$ was 0.213 (quartiles 0.179 and 0.262)
versus 0.088 under random spacing; the median within-entry ratio
$q_"both" \/ q_"any"$ was 0.434. In the screened subset, median
$q_"both"$ was 0.202 versus 0.089. For _Spea_, $q_"both"$ was 0.277
versus 0.176 under random spacing; for _Electrona_, 0.335 versus 0.164.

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

The two-sided median was 0.110 with the short component alone and
0.375 with a 2% long component. Under the primary mixture, conservative
and permissive integer bin edges gave 0.190 and 0.241, respectively.
These are sensitivities, not confidence intervals (Supplementary Results).

An initial draw-level summary gives the scale of the configuration.
Across the 15 maternal/paternal-labelled entries, a median 31.0% of
retained windows contained at least one W/S difference and 14.7%
contained at least two; 27.3% had a nonzero net GC difference, rising to
72.1% among multi-W/S windows and 70.1% for the long component alone.
Net nonzero contrast correlates with core W/S density (Spearman
$rho = 0.946$), but the exact fair-swap reference has the same
correlation, so much of this trend is geometric. These are censored,
model-based window fractions, not fractions of the genome under
selection.

== Which allele shares the GC-richer tract?

To separate phase from spacing, we permuted phase locally in 125
haplotype-labelled pairs (15 maternal/paternal, 110 haplotype 1/2),
preserving variant positions, regional GC counts and the focal genotype
within each entry (Supplementary Fig. S30).

For a tract $T$ covering variant $i$, let $D_i$ be the GC count on the
focal allele's haplotype minus that on the other. The sign response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$ measures how
consistently the focal allele lies on the GC-richer tract. The linear
response $B_i^"lin"$ measures the expected GC-count difference within
the callable run. Both describe exposure. Measuring transmission
requires repair products.

At GC-conserving sites, either focal allele gives the same $|B_i|$
(median entry mean 0.222). The mean square tracked local W/S density
similarly before permutation (median 0.1004, Spearman $rho = 0.870$)
and afterwards (median 0.0999, $rho = 0.859$). Much of the modelled
exposure thus reflects spacing.

*Reversal.* At W/S sites a positive W-oriented response would favour W
under the corresponding tract rule, reversing the single-site
prediction. The sign response required sufficient complete tracts
(median retention 53% of W/S sites). The median reversal fraction was
2.30% versus 2.27% under permutation; 51 of 125 entries exceeded their
own null. For the linear response, using all callable W/S sites, the
medians were 7.41% versus 7.34%; 44 entries exceeded their null.

*Reinforcement.* Do neighbours add to the GC advantage of S?
Removing the focal W's $-1$ contribution and orienting the linear
response to S gives $R_i = -1-B_i^"lin"$. We averaged observed minus
permuted $R_i$ over each entry's W/S sites. This excess was positive
in 112 of 125 entries (median 0.00884 weighted GC bases per focal site;
interquartile range 0.00305--0.01739) and in 107 under all four tract
models. Of 125 pairs, 101 had 95% genomic-block bootstrap intervals
entirely above zero in every available alignment direction, five
entirely below and 19 unresolved.

The excess was greater where the sign response retained a smaller
fraction of sites ($rho = -0.560$). Restricting observed and permuted
estimates to those sites nearly halved the median to 0.00459, yet 113
of 125 entries showed positive excess. Shared ancestry, clustered
mutation, regional GC structure or assembly error could produce this
pattern.

In sensitivity analyses, 279 of 301 pseudohaplotype and 82 of 91 other
entries showed positive excess. Sign reversal fractions fell slightly
below local nulls in both flagship pseudohaplotypes: _Spea_ (4.05%
versus 4.23%; 19.8% of W/S sites retained) and _Electrona_ (3.17%
versus 3.27%; 11.9% retained).

== Human pedigrees and finite models

In Icelandic pedigrees @palsson2025, we selected 459 noncrossovers in
which a W/S and a GC-conserving marker copied the same source. The 286
events transmitting the S-linked passenger were therefore exactly those
transmitting S.

Selecting 33 events by their flanking markers let us observe both
copying and retention at the middle marker. In 20 events the middle
allele on the GC-richer background was transmitted, versus 21.3 expected
from randomly pairing observed flank sources and middle-marker copying
outcomes (Supplementary theory, “Conditional co-transmission in human
noncrossovers”). Co-transmission does not establish preferential
transmission of a GC-richer tract.

Can linked transmission reduce diversity? In a three-site simulation
with observed marker spacings and synthetic rates, we held the flank
bias constant. Heterozygosity at the middle site was 1.10% lower when
its allele followed the selected tract than under fair transmission.

A separate matched-scale experiment at fixed spacing did not resolve
this difference.

In a two-locus model with strong bias, mean time to common ancestry
was 0.798 times the neutral expectation at 256 gene copies and 0.794
at 512. Doubling the number of copies scarcely changed the proportional
reduction (Supplementary theory, “Linked pseudoselection at a
GC-conserving passenger”).
