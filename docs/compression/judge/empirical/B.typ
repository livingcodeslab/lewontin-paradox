= The empirical plateau

The toad and lanternfish sit near the same upper edge in @fig_pi_vs_nc,
but far apart on the census axis. _Spea bombifrons_ has 1.643% core
heterozygosity at an estimated 550,000 individuals; _Electrona
antarctica_ has 1.497% at about $8.83 times 10^(12)$ individuals.
The census estimates differ in precision. The toad's is the midpoint
of NatureServe's 100,000--1,000,000 category, though the population may
exceed one million. The lanternfish estimate comes from a Southern
Ocean model, with 95% CI 6.46--12.32 trillion @yang2026. Their census
ratio is illustrative, not exact. Across the survey's broad cloud, the
upper edge varies much less with census size than the median.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig01_plateau.pdf", width: 100%),
  caption: [Lewontin's Plateau. Points show core heterozygosity estimated
  from paired assemblies of individual vertebrates, plotted against
  estimated census size. A spadefoot toad and an Antarctic lanternfish
  lie near the same upper edge despite a difference of more than seven
  orders of magnitude in census size. The curve illustrates a candidate
  transition from approximately neutral scaling to saturation; its fitted
  upper scale is near 1.5%. Substituting census size for effective size
  places the rising limb too low for many small populations. The survey
  constrains the height of the upper edge more clearly than the location
  of the transition.],
) <fig_pi_vs_nc>

Fixing the mutation rate at $10^(-8)$, we fitted the curve's height to
the upper tail of all 275 observations, weighting by log census size.
The fitted height of 1.497% is not a strict bound or a calibrated
prediction interval. Thirty-nine of 275 observations lie above the
curve, including all 19 below $N_c = 10^4$; none of the 109 at or above
$10^7$ do. The curve reaches half-height at $N_c approx 374,000$ and
gives just 0.89% at _Spea_'s census, against 1.64% observed. The fitted
scale depends on which taxa have census estimates: _Coilia mystus_
(1.954%) and _Nannobrachium achirus_ (1.757%) both exceed it but are
outside the census sample.

Typical diversity rises with census size: the phylogenetic regression
of log core heterozygosity on $log N_c$ has slope $+0.217$
($p = 1.8 times 10^(-25)$, $n = 275$; Supplementary Table S20).
Because the fitted curve has a horizontal asymptote by construction, we
also estimated quantile slopes directly, without assuming that the upper
edge flattens. Among the 256 observations with $N_c >= 10^4$, the
equal-weight log–log slope drops from $0.117$ at the median to $0.054$
at the 90th percentile and $0.003$ at the 99th.

The last estimate rises to $0.043$ if we omit either _Spea bombifrons_
or _Tachyglossus aculeatus_. With a census cutoff of $10^7$ rather than
$10^4$, 109 entries remain; the slopes are 0.104 at the median and 0.095
at the 99th percentile. Only about one observation lies in the top 1%
of a sample that size. The upper edge looks shallow over the broader
range, but its slope depends on a few entries and on the range itself.

The shallow upper edge extends to GC-conserving differences. Among the
256 entries with $N_c >= 10^4$, the log–log slope for GC-conserving
(A/T or C/G) diversity falls from 0.150 at the median to 0.018 at the
99th percentile. For GC-changing (W/S) diversity it falls from 0.114 to
0.003 (Supplementary results). All these quantile fits are exploratory
and omit phylogenetic covariance. The component fits are an internal
check: their slopes and the total slope come from separate regressions
on the same genomes and are neither additive nor independent replications.

Our original plan predicted a flat high-census segment. A subsequent
test of the survey's binned 90th percentile gave a positive slope
($+0.0655$ per decade, $p=0.006$). The core-maximum analysis was
exploratory. A rising quantile can approach a limit from below.

A limit need not erase the initial rise. We ask whether meiotic break
repair could balance mutation and the loss of variation at a level
that becomes nearly independent of effective population size. Even
without an exchange of chromosome arms, repair can change the sequence
inherited across a short tract.

At a C/G site, a conversion bias towards GC gives neither allele a
direct advantage. But the DNA around those alleles may differ at
several other sites. Paired assemblies locate those differences and,
where phase is resolved, show which alleles lie together. Could repair
give one allele an advantage by favouring transmission of the whole
stretch that carries it?
