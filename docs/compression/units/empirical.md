# Unit `empirical`

Starts at `'= The empirical plateau'`; ends before `'= A physical model of biased transmission'`. Prose target: **550** words.
Current prose words: **564**.

## Unit-specific notes

This is the pilot unit. It carries the empirical upper edge and its sensitivity analysis. Keep the two flagship species contrast, the fitted height (1.497%), the 39 observations above it, the poor fit for small populations, the two above-scale examples, the sensitivity to census range, the two-component slopes, the preregistered positive binned 90th-percentile test, and the ending question about a C/G site and surrounding sequence. Keep claim boundaries: exploratory fits, no phylogenetic covariance, components not additive or independent replications. The unit contains main Figure 1 (<fig_pi_vs_nc>); leave the figure block and caption untouched. Reference to the moved table is now Supplementary Table S20. Do not reintroduce "without imposing a plateau". Reader goal: this is the empirical heart of the paper and should read as an exciting discovery with honest caveats, not a defence.

## Original excerpt (frozen base `9680e1a`)

```typst
= The empirical plateau

_Spea bombifrons_ has core heterozygosity 1.643% at an estimated census
size of 550,000; _Electrona antarctica_ has 1.497% at about
$8.83 times 10^(12)$ individuals. These values are not equally precise.
The lanternfish value is a model-based Southern Ocean estimate
@yang2026, with 95% CI 6.46--12.32 trillion. The toad value is the midpoint
of NatureServe's 100,000--1,000,000 category, which may exceed one
million. The full survey places the observations within a broad cloud
whose upper edge is much less variable than its median
(@fig_pi_vs_nc); their ratio is an illustration, not an exact
measurement.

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
logarithm of census size. The fitted height was 1.497%. It is not a
strict bound or a calibrated prediction interval. Thirty-nine of 275
observations lie above it,
including all 19 below $N_c = 10^4$ and none of the 109 at or above
$10^7$. At _Spea_ it gives 0.89%, against the observed 1.64%; its
half-height is at $N_c approx 374,000$. The $10^4$ cutoff used below defines a sample for
comparing slopes. Outside the census sample, _Coilia mystus_ (1.954%)
and _Nannobrachium achirus_ (1.757%) both exceed the fitted scale.
The numerical height therefore depends on which taxa can be placed
on the census axis.

Because the fitted curve has a horizontal asymptote by construction, we
also estimated quantile slopes directly, without assuming that the upper
edge flattens. Typical diversity nevertheless continues to rise. The
phylogenetic regression of log core heterozygosity on $log N_c$ has slope
$+0.217$ ($p = 1.8 times 10^(-25)$, $n = 275$; Supplementary Table S20). Among the
256 observations with $N_c >= 10^4$, the equal-weight log–log slope
declines from $0.117$ at the median to $0.054$ at the 90th percentile
and $0.003$ at the 99th. Omitting either _Spea bombifrons_ or
_Tachyglossus aculeatus_ raises the last estimate to $0.043$. Among the 109 entries with $N_c >= 10^7$, the median and
99th-percentile slopes are 0.104 and 0.095. Only about one observation
lies in the top 1% of a sample that size. The upper edge looks shallow
across the broader range, but its slope depends on a few entries and
on the census range. These exploratory fits omit phylogenetic covariance.

Does the shallow upper edge extend to variants that preserve GC content?
We separated A/T and C/G differences from differences between an A or T
and a G or C. Among the 256 entries with $N_c >= 10^4$, the log–log
slope for GC-conserving diversity fell from 0.150 at the median to
0.018 at the 99th percentile. For GC-changing diversity it fell from
0.114 to 0.003. Thus the upper slope was shallow even for differences that preserve GC
content (Supplementary results).

Our original plan predicted a flat high-census segment. A subsequent
test of the survey's binned 90th percentile gave a positive slope
($+0.0655$ per decade, $p=0.006$). The core-maximum analysis was
exploratory. A rising quantile can approach a limit from below.

A process that limits diversity can leave the initial rise intact. What
could bring mutation and the loss of variation into balance at a level
that becomes nearly independent of effective population size? We ask
whether the repair of meiotic DNA breaks could do this. A break can be
repaired without an exchange of chromosome arms, yet the sequence
inherited across a short tract can change.

At a site where one chromosome carries C and the other G, conversion
favouring G or C gives neither chromosome a direct advantage. But one of
those alleles may share a stretch of DNA with several other differences.
Paired assemblies let us locate those differences and, where phase is
resolved, ask which alleles lie together. Could repair transmit that
whole stretch preferentially?
```
