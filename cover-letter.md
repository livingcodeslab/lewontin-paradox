# Cover letter—Proceedings of the Royal Society B

Dear Editors,

We are pleased to submit "Lewontin's Plateau" for consideration as a
research article in *Proceedings of the Royal Society B*.

Lewontin's paradox of variation—neutral nucleotide diversity varying
by only about two orders of magnitude across metazoans whose census
sizes span seven—has stood for fifty years as a central tension in
population genetics. The leading proposed resolutions have been shown
quantitatively insufficient: linked selection cannot flatten the
relationship (Buffalo 2021), and weak genetic draft gives a sub-linear
but not flat scaling (Achaz & Schertzer 2023). Charlesworth & Jensen
(2022) catalog the candidate forces and conclude that none is
sufficient.

We suggest that the paradox is a pattern with an upper edge. In a uniform
survey of within-individual heterozygosity from 527 phased assembly pairs
(515 pair-derived labels; VGP-500), diversity rises toward an empirical
limit. Among 275 species with census estimates, the fitted total-face
envelope is near 0.015 and the observed maxima are 0.0164–0.0169 across
alignment sets; per-bin maxima above N_c ~ 10^4 are approximately flat.
We call this empirical edge Lewontin's Plateau. The cause is open.

Recombination copies and processes multi-base tracts. We therefore develop
a tract/haplotype-level physical hypothesis first, then derive single-site
gBGC as its analytically tractable marginal limit. At GC-changing sites,
mutation--selection--drift balance supplies a candidate ceiling
mu_(S→W) / (u delta), whose W/S upper-quantile fit is 0.0122. The paper
machine-checks the algebra in a 19-module Lean 4 library with its modeling
assumptions explicitly imported. Forces that suppress diversity—linked
selection, demography, structure, census error—move species below the
GC-changing ceiling in the single-site account; they do not set it. Whether
the ceiling governs total pi is a separate, open question.

The central gBGC ceiling is 0.0071 at the central parameters (midpoints of
the cited conversion and bias ranges), 0.00635–0.00812 over the separate
point-estimate ranges, and 0.004–0.018 over the wider transmission-CI
sensitivity interval at mu_(S→W) = 1e-8. The core cap implies
u-delta = mu_(S→W) / cap_ch ~ 7.9e-7, a factor ~1.78 below the measured
central 1.40e-6, with total-pi quantities compared against the
f_ch-converted sensitivity interval (0.0048–0.0216 at f_ch 0.835). The neutrality deficit—every
species' distance below the plateau—is structured: the median
census-bearing screened species realizes ~19% of the limit, the deficit
falls with census size, and the census-tail lanternfish, at ~90%, is
among the closest to neutral. But the GC-changing stratum does not
saturate in the bulk, so the single-site mechanism does not account for
the compression of typical diversity in the sampled range. Repair biases a mismatch, but inheritance transmits a tract; biased
conversion can therefore affect neighboring GC-conserving variation as
well. On orthologous-core windows, the median geometric opportunity for
such co-transmission is 0.490 versus 0.240 for a like-for-like random
reference. That is an opportunity statistic, not evidence of biased
transmission. How far the coupling extends, and whether it accounts for the
height of the plateau, is the question the survey leaves open.

All analysis code, the machine-checked Lean formalization, and
per-species result tables are archived at
github.com/livingcodeslab/lewontin-paradox with SHA-256 provenance.

We believe this work fits Proc B's scope in evolutionary genetics and
population genomics, and we hope you will consider it.

Sincerely,

Erik Garrison (corresponding author), Shuo Cao, Farnaz Salehi
Department of Genetics, Genomics and Informatics, University of
Tennessee Health Science Center, Memphis, TN, USA
