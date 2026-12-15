= The empirical plateau

_Spea bombifrons_ has core heterozygosity 1.643% at an estimated census
size of 550,000; _Electrona antarctica_ has 1.497% at about
$8.83 times 10^(12)$ individuals. Census precision differs. The
lanternfish value is a model-based Southern Ocean estimate
@yang2026, with 95% CI 6.46--12.32 trillion; the toad value is the midpoint
of NatureServe's 100,000--1,000,000 category, which may exceed one
million. Their contrast illustrates, rather than precisely measures,
the survey's broad cloud, whose upper edge varies much less than its
median (@fig_pi_vs_nc).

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

We fixed the mutation rate at $10^(-8)$ and fitted the height of the
curve to the upper tail of all 275 observations, weighting each by the
logarithm of census size. The fitted height was 1.497%, neither a strict
bound nor a calibrated prediction interval. Thirty-nine of 275
observations lie above it, including all 19 below $N_c = 10^4$ and none
of the 109 at or above $10^7$. At _Spea_ the curve gives 0.89%, against
the observed 1.64%; its half-height is at $N_c approx 374,000$. The
$10^4$ cutoff defines the slope-comparison sample below.
Outside the census sample, _Coilia mystus_ (1.954%) and
_Nannobrachium achirus_ (1.757%) both exceed the fitted scale, so the
numerical height depends on which taxa have census estimates.

Because the fitted curve has a horizontal asymptote by construction, we
also estimated quantile slopes directly, without assuming that the upper
edge flattens. Typical diversity continues to rise. The
phylogenetic regression of log core heterozygosity on $log N_c$ has slope
$+0.217$ ($p = 1.8 times 10^(-25)$, $n = 275$; Supplementary Table S20).
Among the 256 observations with $N_c >= 10^4$, the equal-weight log–log
slope declines from $0.117$ at the median to $0.054$ at the 90th
percentile and $0.003$ at the 99th. Omitting either _Spea bombifrons_ or
_Tachyglossus aculeatus_ raises the last estimate to $0.043$. Among the
109 entries with $N_c >= 10^7$, the median and 99th-percentile slopes
are 0.104 and 0.095; only about one observation lies in the top 1% of a
sample that size. The upper edge thus looks shallow across the broader
range, but its slope depends on a few entries and on the census range.

Does the shallow upper edge extend to variants that preserve GC content?
We separated A/T and C/G differences (GC-conserving) from differences
between an A or T and a G or C (GC-changing). Among the same 256 entries
with $N_c >= 10^4$, the log–log slope for GC-conserving diversity fell
from 0.150 at the median to 0.018 at the 99th percentile. For
GC-changing diversity it fell from 0.114 to 0.003. The upper slope was shallow even for GC-conserving
differences, which preserve GC content (Supplementary results). These
component and total slopes come from separate regressions on the same
genomes; they are neither additive nor independent replications. The
fits are exploratory and omit phylogenetic covariance.

Our original plan predicted a flat high-census segment. A subsequent
test of the survey's binned 90th percentile gave a positive slope
($+0.0655$ per decade, $p=0.006$). The core-maximum analysis was
exploratory. A rising quantile can approach a limit from below.

A diversity limit can leave the initial rise intact. What could balance
mutation and the loss of variation at a level nearly independent of
effective population size? Could meiotic DNA-break repair do this?
Repair without exchange of chromosome arms can still change the sequence
inherited across a short tract.

At a site where one chromosome carries C and the other G, conversion
favouring G or C gives neither chromosome a direct advantage. But one of
those alleles may share a stretch of DNA with several other differences.
Paired assemblies locate those differences and, where phase is
resolved, reveal which alleles lie together. Could repair transmit that
whole stretch preferentially?
