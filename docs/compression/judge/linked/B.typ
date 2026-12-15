== GC-changing and GC-conserving diversity rise together

On screened core strata the two components rise at $+0.131$ and $+0.124$
per decade ($n = 192$), and on the proxy effective-size axis built from
GC-conserving diversity they scale almost one-to-one in fishes, mammals
and birds. Parallel slopes do not identify biased tract transmission:
shared changes in local genealogies, shared demography and background
selection could each move both classes together, leaving their ratio
untouched.

This sample does not test the predicted high-effective-size limit. With
$mu_(c o) = 10^(-8)$, the largest screened
$N_(e,c o) = pi_(c o)\/(4mu_(c o))$ is 94,692, below the central
crossover of about 178,000, and the multiplier is not independently
calibrated: lowering it to $2 times 10^(-9)$ moves 30 and 9 entries above
the central and fitted-W/S crossovers, respectively. The multiplier
cancels from log-scale slopes but controls regime membership. The
absence of selective flattening here limits the explanation of typical
diversity, not the high-$N_e$ prediction. That is the reason to examine
coupled inheritance.

== How often can phase matter within a repair tract?

How often does a noncrossover tract covering a GC-conserving
heterozygote also contain a difference that changes GC content? A tract
covering a focal position is length-biased relative to a randomly
selected event. Given the nearest GC-changing neighbours at distances
$a$ and $b$ on either side, we calculate the probability of reaching at
least one, counting tracts spanning both only once:
$q_"any" = K(a) + K(b) - K(a+b)$, where
$K(d) = E[(L-d)_+] \/ E[L]$ is the probability that a tract covering the
focal site also reaches distance $d$. Under the human tract-length
mixture (@fig_tract_opportunity), the median opportunity is 0.490 across 514 core survey
entries, against 0.240 for the homogeneous random-spacing reference.

Two GC-changing differences can reinforce one another if their GC
alleles share a homolog, or cancel in a count-based model if they lie on
opposite homologs. A contiguous tract covers both flanks exactly when it
spans their separation, so $q_"both" = K(a+b)$: the median two-sided
opportunity is 0.213 across the 514 entries, against 0.088 under the
matched random reference. The median within-entry ratio
$q_"both" \/ q_"any"$ is 0.434, with quartiles 0.179 and 0.262, and
every primary estimate exceeds its entry-specific random reference.
This is a lower bound on modelled multiple-W/S configurations, because
multiple differences on one side are missed, and a model-based estimate
from binned distances.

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

Alternative tract-length models move the two-sided median from 0.110
with the short component alone to 0.375 with a 2% long component. These
sensitivities are not confidence intervals (Supplementary Results).

== Which allele shares the GC-richer tract?

We compared two haplotypes over tracts containing a focal variant $i$.
Write $D_i$ for the GC count on the focal allele's haplotype minus that
on the other haplotype: the sign response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$
measures how consistently the focal allele lies on the GC-richer tract,
and the linear response $B_i^"lin"$ the expected GC-count difference
within the callable run. Both describe sequence configurations;
transmission would have to be measured in repair products.

We used 125 haplotype-labelled pairs (15 maternal/paternal and 110
haplotype 1/2), comparing observed phase within each entry with a local
permutation that preserves variant positions, regional GC counts and the
focal genotype; we report medians across entries (Supplementary Fig. S30).
For GC-conserving variants either allele can serve as the focal allele,
since swapping orientation leaves $|B_i|$ unchanged. The median entry mean of
$|B_i|$ was 0.222, and the mean square 0.1004 versus 0.0999 under
permutation. Both tracked local W/S density similarly (Spearman
$rho = 0.870$ and $0.859$), so much of the modelled exposure arises
from the spacing of nearby differences.

*Reversal.* At W/S sites we orient the contrast to W, so a positive
response favours W under the corresponding tract rule, opposing the
single-site prediction. The median fraction with a positive sign response
was 2.30% versus 2.27% under permutation, and for the linear response
7.41% versus 7.34%; only 51 and 44 of 125 entries, respectively,
exceeded their own null. The two responses also use different sites: the
sign calculation retained a median 53% of W/S sites after requiring
sufficient complete tracts, while the linear calculation used all
callable W/S sites.

*Reinforcement.* Do neighbours tend to add to the GC advantage of S? The
focal W contributes exactly $-1$ to the linear response; removing it and
orienting to S gives $R_i = -1-B_i^"lin"$, and we averaged the observed
minus permuted $R_i$ over W/S sites within each entry. This excess was
positive in 112 of 125 entries, with median 0.00884 weighted GC bases
per focal site (interquartile range 0.00305--0.01739), and positive
under all four tract models in 107 entries. Of the 125 pairs, 101 had
95% genomic-block bootstrap intervals entirely above zero in every
available alignment direction; five were entirely below zero and 19
unresolved.

The excess was larger where fewer sites passed the complete-tract
criterion ($rho = -0.560$): restricting both sides of the comparison to
those sites nearly halved the median, to 0.00459, with 113 of 125
entries still positive. Shared ancestry, clustered mutation, regional GC
structure and assembly error could also generate this pattern.

In sensitivity analyses the excess was positive for 279 of 301
pseudohaplotype and 82 of 91 other entries. Both _Spea_ and _Electrona_
are pseudohaplotypes; their reversal fractions were slightly below
their own nulls (4.05% versus 4.23% and 3.17% versus 3.27%), with 19.8%
and 11.9% of W/S sites retained.

== Human pedigrees and finite models

In Icelandic pedigrees @palsson2025, 286 of 459 noncrossovers converting
both a GC-changing and a GC-conserving marker transmitted the allele
linked to G or C at the first marker; because both markers copied the
same source in the selected events, this count follows directly from
transmission at the GC-changing marker. In 33 events selected using the
flanking markers, retention of the middle allele could also be observed:
the allele on the GC-richer background was transmitted in 20, against
21.3 expected from randomly pairing the observed flank sources and
middle-marker copying outcomes (Supplementary theory,
“Conditional co-transmission in human noncrossovers”).

In a three-site simulation with observed marker spacings and synthetic
rates, copying the middle allele with the selected tract reduced its
heterozygosity by 1.10% relative to fair transmission at that site with
the same bias at the flanks; a separate scaled experiment at fixed
spacing did not resolve this difference. In a two-locus model with
strong bias, the mean time to common ancestry was 0.798 and 0.794 times
the neutral expectation at 256 and 512 gene copies, and the proportional
reduction changed little as copies doubled (Supplementary theory,
“Linked pseudoselection at a GC-conserving passenger”).
