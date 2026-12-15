== GC-changing and GC-conserving diversity rise together

On screened core strata, GC-changing and GC-conserving diversity rise at
$+0.131$ and $+0.124$ per decade ($n = 192$), and scale almost one-to-one
on the GC-conserving proxy effective-size axis in fishes, mammals and
birds. Shared demography, background selection or other common genealogical
changes could move both classes together and cancel from their ratio;
parallel slopes therefore do not identify biased tract transmission.

These data do not test the predicted high-effective-size limit. With
$mu_(c o) = 10^(-8)$, the largest screened
$N_(e,c o) = pi_(c o)\/(4mu_(c o))$ is 94,692, below the central
crossover of about 178,000. The multiplier is not independently calibrated:
lowering it to $2 times 10^(-9)$ puts 30 and 9 entries above the central
and fitted-W/S crossovers. It cancels from log-scale slopes but controls
regime membership. The absence of selective flattening here constrains
typical diversity, not the high-$N_e$ prediction.

== How often can phase matter within a repair tract?

How often does a noncrossover tract covering a GC-conserving heterozygote
also reach a GC-changing difference? Covering tracts are length-biased
relative to random events. For the nearest GC-changing neighbours at
distances $a$ and $b$ on either side, the probability of reaching at least
one is
$q_"any" = K(a) + K(b) - K(a+b)$, where
$K(d) = E[(L-d)_+] \/ E[L]$ is the probability that a tract covering the
focal site also reaches distance $d$; the final term counts tracts spanning
both neighbours once. Under the human tract-length mixture
(@fig_tract_opportunity), the median modelled opportunity is 0.490 across
514 core survey entries, against 0.240 for the homogeneous random-spacing
reference. Among the 191 screened census-bearing entries, the
corresponding medians are 0.471 and 0.242.

Two GC-changing differences reinforce one another when their GC alleles
share a homolog, and cancel in a count-based model when on opposite
homologs. A contiguous tract covers both flanks exactly when it spans
their separation, so $q_"both" = K(a+b)$. The median two-sided opportunity
is 0.213 across the 514 entries, against 0.088 under the matched random
reference; in the screened census-bearing entries, it is 0.202 against
0.089. The median within-entry $q_"both" \/ q_"any"$ was 0.434; quartiles
of the two-sided distribution were 0.179 and 0.262. Every primary estimate exceeds
its entry-specific random reference. Omitting multiple differences on one
side makes this a lower bound on modelled multiple-W/S configurations; all
estimates derive from binned distances.

The modelled probability of reaching both flanks is 0.277 in _Spea_ and
0.335 in _Electrona_, against 0.176 and 0.164 for random spacing at the
same densities.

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
with the short component alone to 0.375 with a 2% long component;
conservative and permissive integer bin edges give 0.190 and 0.241 under
the primary mixture. These are sensitivities, not confidence intervals
(Supplementary Results).

== Which allele shares the GC-richer tract?

To describe sequence configurations, not transmission, I compared two
haplotypes over tracts covering a focal variant $i$. Let $D_i$ be the GC
count on the focal allele's haplotype minus that on the other. The sign
response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$
measures how consistently the focal allele lies on the GC-richer tract;
the linear response $B_i^"lin"$ measures the expected GC-count difference
within the callable run. Transmission must be measured in repair products.

For 125 haplotype-labelled pairs (15 maternal/paternal and 110 haplotype
1/2), I compared observed phase with a local permutation preserving
variant positions, regional GC counts and the focal genotype, and report
entry medians (Supplementary Fig. S30). At GC-conserving variants, either
allele can be focal because swapping orientation leaves $|B_i|$ unchanged.
The median entry mean of $|B_i|$ was 0.222; the mean-square response was
0.1004, versus 0.0999 under permutation. Observed and null values tracked
local W/S density similarly (Spearman $rho = 0.870$ and $0.859$), so much
of the modelled exposure reflects the spacing of nearby differences.

*Reversal.* At W/S sites, orienting the contrast to W makes a positive
response favour W under the corresponding tract rule, opposing the
single-site prediction. Median positive fractions were 2.30% versus 2.27%
under permutation for the sign response, and 7.41% versus 7.34% for the
linear response. Only 51 and 44 of 125 entries, respectively, exceeded
their own nulls. The sign calculation retained a median 53% of W/S sites
after requiring sufficient complete tracts; the linear calculation used
all callable W/S sites.

*Reinforcement.* Do neighbours add to the GC advantage of S? The focal W
contributes exactly $-1$ to the linear response; removing it and orienting
to S gives $R_i = -1-B_i^"lin"$. Within-entry averages of observed minus
permuted $R_i$ over W/S sites were positive in 112 of 125 entries; the
median was 0.00884 weighted GC bases per focal site (interquartile range
0.00305--0.01739). The excess was positive under all four tract models in
107 entries. In every available alignment direction, 101 of 125 pairs had
95% genomic-block bootstrap intervals entirely above zero, five entirely
below zero, and 19 unresolved.

The excess grew as fewer sites passed the complete-tract criterion
($rho = -0.560$). Restricting observed and null responses to those sites
nearly halved the median to 0.00459, with 113 of 125 entries positive.
Shared ancestry, clustered mutation, regional GC structure and assembly
error could also generate this pattern.

In sensitivity analyses, the excess was positive for 279 of 301
pseudohaplotype and 82 of 91 other entries. Both _Spea_ and _Electrona_
are pseudohaplotypes; their reversal fractions were slightly below their
own nulls (4.05% versus 4.23% and 3.17% versus 3.27%), with 19.8% and
11.9% of W/S sites retained.

== Human pedigrees and finite models

In Icelandic pedigrees @palsson2025, 286 of 459 noncrossovers converting
both a GC-changing and a GC-conserving marker transmitted the allele
linked to G or C at the first marker. Because events were selected for
both markers copying the same source, this count follows directly from
transmission at the GC-changing marker: it demonstrates co-transmission,
not preferential transmission of a GC-richer tract. In 33 events selected
using flanking markers, the middle allele on the GC-richer background was
transmitted 20 times, against 21.3 expected when the observed flank sources
and middle-marker copying outcomes were paired randomly (Supplementary
theory, “Conditional co-transmission in human noncrossovers”).

In a three-site simulation with observed marker spacings and synthetic
rates, copying the middle allele with the selected tract reduced its
heterozygosity by 1.10% relative to fair transmission at that site with
the same flank bias. A separate scaled experiment at fixed spacing did
not resolve this difference. In a distinct two-locus model with strong
bias, mean time to common ancestry was 0.798 and 0.794 times the neutral
expectation at 256 and 512 gene copies; the proportional reduction
therefore changed little as copy number doubled (Supplementary theory,
“Linked pseudoselection at a GC-conserving passenger”).
