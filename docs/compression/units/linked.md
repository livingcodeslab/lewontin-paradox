# Unit `linked`

Starts at `'== GC-changing and GC-conserving diversity rise together'`; ends before `'#pagebreak(weak: true)\n= Discussion'`. Prose target: **950** words.
Current prose words: **1170**.

## Unit-specific notes

This unit covers the linked-variation results: the two-component empirical slopes, tract opportunity, local phase, the Icelandic pedigrees and the finite models. Preserve every model distinction and key number: 49%/24% and 21.3%/8.8%; 125 haplotype-labelled entries versus 514 survey entries; component slopes and their exploratory status; the 1.10% three-site reduction and the separate matched-scale null; 0.798 and 0.794 of neutral at 256 and 512 gene copies; 33 events and 20 versus 21.3 expected; phase reinforcement and reversal results with their nulls; and the statement that co-transmission is not preferential transmission of a GC-richer tract. Keep the separate-model paragraphs distinct. Refer to main Figure 3 (tract opportunity) and Supplementary Fig. S30 (local phase/exposure). Reader goal: the section should make the sequence of questions and answers feel inevitable and exciting, while stopping at what each measurement can support.

## Original excerpt (frozen base `9680e1a`)

```typst
== GC-changing and GC-conserving diversity rise together

On screened core strata the two components rise at $+0.131$ and $+0.124$
per decade ($n = 192$). On the proxy effective-size axis constructed
from GC-conserving diversity, they scale almost one-to-one in fishes,
mammals and birds. A shared change in local genealogies could move both
classes together and disappear from their ratio. Shared demography and
background selection can do the same, so parallel slopes do not identify
biased tract transmission.

This sample does not test the predicted high-effective-size limit. With
$mu_(c o) = 10^(-8)$, the largest screened
$N_(e,c o) = pi_(c o)\/(4mu_(c o))$ is 94,692, below the central
crossover of about 178,000. The multiplier is not independently
calibrated. Lowering it to $2 times 10^(-9)$ moves 30 and 9 entries above
the central and fitted-W/S crossovers, respectively; the multiplier
cancels from log-scale slopes but controls regime membership. The
absence of selective flattening here limits the explanation of typical
diversity, not the high-$N_e$ prediction. That is the reason to examine
coupled inheritance.

== How often can phase matter within a repair tract?

Suppose a noncrossover tract covers a heterozygous site at which the two
alleles have the same GC class. How often does that tract also contain
a difference that changes GC content? A tract covering a focal position
is length-biased relative to a randomly selected event. Given the
closest GC-changing neighbors on either side, we calculate the
probability of reaching at least one, counting tracts spanning both only
once. For distances $a$ and $b$,
$q_"any" = K(a) + K(b) - K(a+b)$, where
$K(d) = E[(L-d)_+] \/ E[L]$ is the probability that a tract covering the
focal site also reaches distance $d$. Under the human tract-length
mixture (@fig_tract_opportunity), the median opportunity is 0.490 across 514 core survey
entries, against 0.240 for the reference with homogeneous random spacing. In the 191 screened census-bearing entries the medians are
0.471 and 0.242.

Two GC-changing differences can reinforce one another if their GC
alleles occur on the same homolog, or cancel in a count-based model if
they occur on opposite homologs. For the same distances, a contiguous
tract covers both flanks exactly when it spans their separation, so
$q_"both" = K(a+b)$. The median estimated two-sided opportunity is
0.213 across the 514 entries, against 0.088 under the matched random
reference. In the screened census-bearing entries the medians are
0.202 and 0.089. The median within-entry ratio
$q_"both" \/ q_"any"$ is 0.434, and the quartiles of the two-sided
distribution are 0.179 and 0.262. Every primary estimate exceeds its
entry-specific random reference. This is a lower bound on modeled
multiple-W/S configurations because multiple differences on one side
are missed, and it is a model-based estimate from binned distances.

The modeled probability of reaching both flanks was 0.277 in _Spea_
and 0.335 in _Electrona_. Random spacing at the same densities gave
0.176 and 0.164, respectively.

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
with the short component alone to 0.375 with a 2% long component; moving
all distances to conservative versus permissive integer bin edges gives
0.190 and 0.241 under the primary mixture. These sensitivities are not
confidence intervals (Supplementary Results).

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

We compared two haplotypes over tracts containing a focal variant $i$.
Write $D_i$ for the GC count on the focal allele's haplotype minus the
count on the other haplotype. The sign response
$B_i = P(D_i > 0 | i in T) - P(D_i < 0 | i in T)$
measures how consistently the focal allele lies on the GC-richer
tract. The linear response $B_i^"lin"$ instead measures the expected
difference in GC counts within the callable run. Both describe sequence
configurations. Transmission would have to be measured in repair products.

We used 125 haplotype-labelled pairs (15 maternal/paternal and 110
haplotype 1/2). Within each entry we compared observed phase with a
local permutation that preserves variant positions, regional GC counts
and the focal genotype. We report medians across entries
(Supplementary Fig. S30). For GC-conserving variants, either allele can serve
as the focal allele because swapping the orientation leaves $|B_i|$
unchanged. The median entry mean of $|B_i|$ was 0.222. The mean square
was 0.1004 versus 0.0999 under permutation. Both tracked local W/S
density similarly (Spearman $rho = 0.870$ and $0.859$). Much of the
modeled exposure therefore arises from the spacing of nearby differences.

*Reversal.* At W/S sites we orient the contrast to W. A positive
response favors W under the corresponding tract rule, opposing the
single-site prediction. The median fraction with a positive sign
response was 2.30% versus 2.27% under permutation. For the linear
response it was 7.41% versus 7.34%. Only 51 and 44 of 125 entries,
respectively, exceeded their own null. The two responses also use
different sites. The sign calculation retained a median 53% of W/S
sites after requiring sufficient complete tracts. The linear calculation
used all callable W/S sites.

*Reinforcement.* Do neighbors tend to add to the GC advantage of S?
The focal W contributes exactly $-1$ to the linear response. Removing
it and orienting to S gives $R_i = -1-B_i^"lin"$. We averaged the
observed minus permuted $R_i$ over W/S sites within each entry. This
excess was positive in 112 of 125 entries. The median was 0.00884
weighted GC bases per focal site (interquartile range 0.00305--0.01739).
In 107 entries the excess was positive under all four tract models.
Of the 125 pairs, 101 had 95% genomic-block bootstrap intervals
entirely above zero in every available alignment direction. Five had
intervals entirely below zero and 19 were unresolved.

The excess was larger where fewer sites passed the complete-tract
criterion ($rho = -0.560$). Restricting both sides of the comparison to
those sites reduced the median to 0.00459, with 113 of 125 entries
positive. The positive direction persists even as the median nearly halves. Shared ancestry,
clustered mutation, regional GC structure and assembly error could
also generate this pattern.

In sensitivity analyses the excess was positive for 279 of 301
pseudohaplotype and 82 of 91 other entries. Both _Spea_ and _Electrona_
are pseudohaplotypes; their reversal fractions were slightly below
their own nulls (4.05% versus 4.23% and 3.17% versus 3.27%), with 19.8%
and 11.9% of W/S sites retained.

== Human pedigrees and finite models

In Icelandic pedigrees @palsson2025, 286 of 459 noncrossovers converting
both a GC-changing and a GC-conserving marker transmitted the allele
linked to G or C at the first marker. Because we selected events in which
both markers copied the same source, this count follows directly from
transmission at the GC-changing marker. In 33 events selected using the
flanking markers, we could also observe retention of the middle allele.
The middle allele on the GC-richer background was transmitted in 20
events, compared with 21.3 expected from randomly pairing the observed
flank sources and middle-marker copying outcomes (Supplementary theory,
“Conditional co-transmission in human noncrossovers”).

In a three-site simulation with observed marker spacings and synthetic
rates, copying the middle allele with the selected tract reduced its
heterozygosity by 1.10% relative to fair transmission at that site with
the same bias at the flanks. A separate scaled experiment at fixed
spacing did not resolve this difference. In a two-locus model with strong
bias, the mean time to common ancestry was 0.798 and 0.794 times the
neutral expectation at 256 and 512 gene copies, respectively. The
proportional reduction changed little as the number of copies doubled
(Supplementary theory, “Linked pseudoselection at a GC-conserving
passenger”).
```
