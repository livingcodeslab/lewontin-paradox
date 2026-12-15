= The empirical plateau

On the census axis of @fig_pi_vs_nc, the toad and the lanternfish lie
far apart. On the diversity axis they almost coincide: 1.643% core
heterozygosity in _Spea bombifrons_, 1.497% in _Electrona antarctica_.
Their census estimates differ in precision. For the toad we used
550,000, the midpoint of NatureServe's 100,000--1,000,000 category,
though the population may exceed one million. A Southern Ocean model
@yang2026 puts the lanternfish population at about $8.83 times 10^(12)$
individuals (95% CI 6.46--12.32 trillion). The ratio of census sizes is
illustrative, not exact.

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

Across the survey, typical diversity rises with census size. The
phylogenetic regression of log core heterozygosity on $log N_c$ gives a
slope of $+0.217$ ($p = 1.8 times 10^(-25)$, $n = 275$; Supplementary Table S20).
Within the broad scatter of observations, the upper edge changes much
less than the median.

In an exploratory fit to the upper tail of all 275 observations, we
fixed the mutation rate at $10^(-8)$ and weighted each entry by $log N_c$.
The curve approaches a fitted height of 1.497%, reaching half that
height at $N_c approx 374,000$. It is not a strict bound or a calibrated
prediction interval. Thirty-nine of 275 observations lie above the curve,
including all 19 below $N_c = 10^4$ but none of the 109 at or above
$10^7$. For _Spea_ the curve gives only 0.89% against the observed 1.64%.

The fitted height depends on which taxa have census estimates. Outside
the census sample, _Coilia mystus_ (1.954%) and _Nannobrachium achirus_
(1.757%) both exceed that height.

Because the fitted curve has a horizontal asymptote by construction, we
also estimated quantile slopes directly, without assuming that the upper
edge flattens. These exploratory regressions for total diversity and its
components omit phylogenetic covariance. Among the 256 entries with
$N_c >= 10^4$, the equally weighted log–log slope for total diversity
falls from $0.117$ at the median to $0.054$ at the 90th percentile and
$0.003$ at the 99th.

That last estimate depends on a few entries. Omitting either
_Spea bombifrons_ or _Tachyglossus aculeatus_ raises it to $0.043$.
Over a narrower census range the contrast weakens. Raising the cut-off
from $10^4$ to $10^7$ leaves 109 entries, with median and 99th-percentile
slopes of 0.104 and 0.095. The top 1% then represents about one
observation.

Our original plan predicted a flat high-census segment. A subsequent
test of the survey's binned 90th percentile gave a positive slope
($+0.0655$ per decade, $p=0.006$). The core-maximum analysis was
exploratory. A rising quantile can approach a limit from below.

Among the 256 entries with $N_c >= 10^4$, even GC-conserving diversity
(A/T or C/G) shows a shallow upper edge. Its log–log slope falls from
0.150 at the median to 0.018 at the 99th percentile. For GC-changing
diversity (W/S) it falls from 0.114 to 0.003 (Supplementary results).
These separate fits to the same genomes provide an internal check, not
independent replications. The component slopes do not add to the slope
for total diversity.

A limit on diversity need not prevent the initial rise. What could bring
mutation and the loss of variation into balance at a level nearly
independent of effective population size? Consider the repair of a
meiotic DNA break. Even when chromosome arms are not exchanged, the
sequence inherited across a short tract can change.

At a C/G site, conversion favouring G or C gives neither allele a direct
advantage. But the tract carrying C may differ from the tract carrying G
at several other sites. Paired assemblies let us locate those differences
and, where phase is resolved, see which alleles lie together. Could repair
transmit one whole tract more often than the other, carrying the C or
the G with it?
