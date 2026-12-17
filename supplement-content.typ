// Shared appendix content for standalone supplement and combined review PDF.
// Formatting rules are scoped inside the appendix-document content block.
#import "submission-refs.typ": choose-ref, appendix-title

#let appendix-document(mode: "standalone") = [
#let page-numbering = if mode == "standalone" { "S1" } else { "1" }
#let running-heading = if mode == "standalone" { [Supplementary material] } else { [Appendices] }
#set page(paper: "us-letter", margin: (x: 0.95in, y: 0.95in), numbering: page-numbering)
#set page(header: context {
  if counter(page).get().first() > 1 {
    set text(size: 8.5pt, fill: luma(78))
    [#emph[Lewontin’s Plateau]#h(1fr)#running-heading]
    v(4pt)
    line(length: 100%, stroke: 0.4pt + luma(178))
  }
})
#set text(font: "New Computer Modern", size: 10.5pt)
#set par(leading: .62em)
#set figure(numbering: n => [S#n])
#show figure.where(kind: image): set figure(supplement: [Figure], numbering: n => [S#n])
#show figure.where(kind: table): set figure(supplement: [Table], numbering: n => [S#n])
#show figure.caption: set text(size: 9.5pt)
#show figure.caption: set par(justify: false, leading: .52em)
#show figure.caption: it => align(left)[
  #strong[#it.supplement~#it.counter.display(it.numbering):] #it.body
]
#show figure.caption: set text(hyphenate: false)
#set table(inset: (x: 4pt, y: 4pt), stroke: .35pt + luma(180),
  fill: (_, y) => if y == 0 { luma(242) })
#show link: set text(fill: rgb("#1a5276"))
#show heading: set text(hyphenate: false)
#show table: set text(size: 9pt)

#if mode == "standalone" [
  #align(center)[
    #text(size: 18pt, weight: "bold")[Lewontin’s Plateau]
    #v(0.3em)
    #text(size: 12pt)[Supplementary material]
    #v(0.3em)
    #text(size: 10.5pt)[Erik Garrison, Shuo Cao, Farnaz Salehi]
  ]
  #v(0.65em)
  #line(length: 100%, stroke: 0.5pt + luma(150))
  #block[
    #set text(size: 10pt)
    #set par(leading: 0.44em, spacing: 0.58em)
    #show outline.entry.where(level: 1): set text(weight: "bold")
    #show outline.entry.where(level: 1): set block(above: 1em)
    #outline(title: none, depth: 2, indent: 1.15em)
  ]
  #pagebreak(weak: true)
] else [
  #block[
    #set text(size: 10pt)
    #set par(leading: .45em, spacing: .45em, first-line-indent: 0pt)
    *Appendices* \
    #link(<appendix-a>)[Appendix A—Additional figures] \
    #link(<appendix-b>)[Appendix B—Theory] \
    #link(<appendix-c>)[Appendix C—Additional results] \
    #link(<appendix-d>)[Appendix D—Extended methods] \
    #link(<appendix-e>)[Appendix E—Regression tables] \
    #link(<appendix-f>)[Appendix F—AI systems used]
  ]
  #v(0.8em)
  #counter(figure.where(kind: image)).update(0)
  #counter(figure.where(kind: table)).update(0)
]

#appendix-title(mode, "A", [Additional figures], [Supplementary figures], <appendix-a>)

We write W for A or T and S for G or C. At a W/S difference
the two genome copies differ in GC content. At an A/T or C/G
difference they contribute equally to GC content. Dividing the
number of A/T and C/G differences by all aligned sites, including
matches, gives GC-conserving diversity. Dividing the same count by all
single-base differences gives the GC-conserving share of variation.

Figures S1A--S6, S9 and S10 draw on 434 entries with positive
single-nucleotide variant (SNV) heterozygosity and body mass
(`analysis_dataset_primary_swdef.tsv`). The survey estimate uses core
SNV heterozygosity for 98 entries after screening, whole-alignment
values for 332 and original SNV values for four without compartment
estimates.

We substituted the secondary mass field when necessary, took range
midpoints and converted three ranges from milligrams to grams.
The factor of ten for _Eleutherodactylus coqui_ is an inferred
correction (`mass_range_corrections.tsv`). Figures S7 and S8 use
pair-level checks, S11 the original screening tables, S12--S14 the
core sample with census estimates and S15 Buffalo's compilation.
`analysis/figS_survey.R` generates Figures S1--S15.

#figure(
  image("results/vgp500/v1/figs/survey_s01.pdf", width: 100%),
  caption: [Estimated census size and diversity. _A:_ the 30 mass-annotated survey entries
  with a Buffalo census estimate. _B:_ 172 metazoan taxa in Buffalo (2021).
  Lines are separate least-squares fits on log scales. The survey measures
  within-individual SNV heterozygosity, whereas the compilation combines
  published population estimates.],
) <fig_s1>

#figure(
  image("results/vgp500/v1/figs/survey_s02.pdf", width: 100%),
  caption: [Survey SNV heterozygosity ranked across 434 primary entries
  with positive mass estimates. Points include non-vertebrate entries.
  The ranking uses the same sample as the subsequent mass plots.],
) <fig_s2>

#figure(
  image("results/vgp500/v1/figs/survey_s03.pdf", width: 100%),
  caption: [Survey SNV heterozygosity by vertebrate group. Numbers in
  parentheses give entry counts. Boxes span the middle half of values,
  lines mark medians and whiskers end at the furthest values within
  1.5 interquartile ranges. Points show all observations.],
) <fig_s3>

#figure(
  image("results/vgp500/v1/figs/survey_s04.pdf", width: 100%),
  caption: [Body mass and survey SNV heterozygosity in four vertebrate
  groups. Lines are descriptive least-squares fits on log scales. These fits
  omit phylogeny. See @tab_pgls for phylogenetically adjusted estimates
  using the core compartment.],
) <fig_s4>

#figure(
  image("results/vgp500/v1/figs/survey_s05.pdf", width: 100%),
  caption: [Survey SNV heterozygosity by recorded IUCN category, with entry
  counts. Boxes and points follow #choose-ref(mode, <fig_s3>, [Figure S3], [Figure S3]). DD and NE denote data deficient
  and not evaluated. Categories do not measure census size.],
) <fig_s5>

#figure(
  image("results/vgp500/v1/figs/survey_s06.pdf", width: 100%),
  caption: [Diversity-derived effective size $pi \/ (4 mu)$ against body mass
  for $mu=10^(-8)$. This is an algebraic rescaling of SNV heterozygosity,
  conditional on the neutral approximation.],
) <fig_s6>

#figure(
  image("results/vgp500/v1/figs/survey_s07.pdf", width: 100%),
  caption: [Reciprocal-alignment agreement for the 523 pairs with two directions.
  The dashed line marks the median absolute difference in SNV
  heterozygosity divided by the pair mean (2.92%). Four further
  single-direction pairs are excluded. Source `pi_per_pair_qc.tsv`.],
) <fig_s7>

#figure(
  image("results/vgp500/v1/figs/survey_s08.pdf", width: 100%),
  caption: [Pairs with higher SNV heterozygosity tend to have lower
  mean target coverage (527 pairs, Spearman $rho=-0.356$). Divergent
  sequences may align less completely. Assembly and alignment errors
  can also affect both measurements. Source `base_coverage_per_pair.tsv`.],
) <fig_s8>

#figure(
  image("results/vgp500/v1/figs/survey_s09.pdf", width: 100%),
  caption: [Body mass and SNV heterozygosity summarised by order for orders with
  at least four entries. Each row shows the two medians for the same
  order, sorted by heterozygosity. Parentheses give sample sizes.],
) <fig_s9>

#figure(
  image("results/vgp500/v1/figs/survey_s10.pdf", width: 100%),
  caption: [Survey SNV heterozygosity for the 162 mass-annotated primary
  entries below 100 g. Bins are equally spaced on the log scale. The
  dashed line is the historical core reference $L=0.0165$. The survey estimates can include sequence outside that compartment.],
) <fig_s10>

#figure(
  image("results/vgp500/v1/figs/survey_s11.pdf", width: 100%),
  caption: [*How does screening change the frequency of high values?*
  Of 434 primary and 46 set-aside entries, 12 and 18, respectively,
  exceed the historical core reference $L=0.0165$. Both sets use the
  same positive-mass filter and whole-alignment estimates, which
  include sites outside the core (`analysis_dataset_primary.tsv` and
  `analysis_dataset_sensitivity.tsv`).],
) <fig_s11>

#figure(
  image("results/vgp500/v1/figs/survey_s12.pdf", width: 100%),
  caption: [*What happens if census size replaces effective size?*
  _A:_ The neutral line $4 N_c mu$ with $mu=10^(-8)$ falls below
  33 of 275 observations (rust). A positive bias lowers the curve
  further. The solid curve bounds only the observations used for
  the constraint, $N_c >= 10^7$ ($u delta=8.23 times 10^(-7)$).
  _B:_ Fitting both parameters to total diversity gives
  $mu=3.87 times 10^(-6)$ and $u delta=2.35 times 10^(-4)$,
  about 387 and 168 times their respective reference values.],
) <fig_s12>

#figure(
  image("results/vgp500/v1/figs/survey_s13.pdf", width: 100%),
  caption: [*How does the assumed relationship between census size and
  effective size affect the fit?* _A:_ Fits of $A \/ (1+(K \/ N_c)^b)$
  to GC-changing heterozygosity at three exponents. _B:_ Each exponent
  implies a different relationship $N_e=a N_c^b$ between effective
  size and census size. The dashed line marks equality. The
  unconstrained fit gives very large effective sizes
  (`central_gbgc_scaling_fit.tsv`).],
) <fig_s13>

#figure(
  image("results/vgp500/v1/figs/survey_s14.pdf", width: 100%),
  caption: [*Where does the human prediction fall among vertebrates?*
  _A:_ GC-changing diversity exceeds the central estimate of 0.71%
  (dashed) in 23 of 275 taxa. The two distributions use equal and
  log-census weights. _B:_ Fraction above 0.71% as the minimum census
  size rises. Each successive sample is a subset of the preceding one.],
) <fig_s14>

#figure(
  image("results/vgp500/v1/figs/survey_s15.pdf", width: 100%),
  caption: [Buffalo (2021) compilation. _A:_ the log–log power law (solid)
  and saturating power law (dashed) have similar support over 172 taxa
  ($Delta "AIC" approx 0$). _B:_ residuals of log diversity and map
  length after separate regressions on log census size within the 39
  taxa with map lengths. The partial correlation is $-0.22$.],
) <fig_buffalo_supp>

#figure(
  image("results/vgp500/v1/figs/fig17_anchor_panel.pdf", width: 100%),
  caption: [Total nucleotide diversity in vertebrates, yeast and dipterans.
    Each coloured point is one vertebrate species. The vertical axis shows
    within-individual heterozygosity in core aligned sequence; the horizontal
    axis shows effective size derived from its GC-conserving component,
    $N_(e,c o) = pi_(c o) slash (4 mu_(c o))$, with $mu_(c o) = 10^(-8)$.
    Both axes are logarithmic. The points at right use only the
    vertical scale because we lack comparable effective-size estimates.
    They show, for 21 triploid yeast isolates, the median (0.0014) and
    range (0.0002--0.0032), plus one primary/alternate assembly pair
    for _Anopheles coluzzii_ (0.0128) and published dipteran population
    estimates (0.001--0.033). The sampling units differ, so we cannot
    infer a common upper bound on GC-changing heterozygosity.],
) <fig_anchor_supp>

#figure(
  table(
    columns: (auto, auto, auto),
    align: center,
    table.header([*conditional quantile*], [*fitted upper scale $A$*], [*fraction above the curve*]),
    [50%], [0.0037], [0.516],
    [60%], [0.0048], [0.415],
    [70%], [0.0059], [0.327],
    [80%], [0.0071], [0.262],
    [90%], [0.0103], [0.189],
    [95%], [0.0117], [0.164],
    [99%], [0.0150], [0.142],
  ),
  caption: [Fitted asymptote of the curve for total core heterozygosity
    at each percentile, weighting each taxon by $log_(10) N_c$.
    The last row gives the fit in #choose-ref(mode, <fig_pi_vs_nc_cap>, [main Figure 1], [Figure 1]). The molecular W/S
    calculation uses separate inputs. `analysis/fig01_plateau.R` and
    `results/vgp500/v1/swdef_audit/ceiling_total_quantile_fit.tsv`.],
) <tab_quantile_sweep>

#figure(
  image("results/vgp500/v1/figs/fig_s_upper_edge.pdf", width: 100%),
  caption: [*How sensitive are the fits to taxon sampling?*
  _A:_ Maximum screened heterozygosity and number of species in each
  eligible half-decade of census size. The dashed line marks the
  earlier maximum plus a margin ($L=0.0165$). _B:_ Slopes of percentiles fitted without
  assuming that heterozygosity levels off. The quantile labels are equally spaced. The vertical
  interval spans estimates obtained by omitting one taxon at a time.
  The triangle gives the 99th-percentile slope for the
  $N_c >= 10^7$ subset ($n = 109$, slope $0.095$). _C:_ fitted scales and
  observed maxima on the same 274 species for both alignment sets. Total
  fitted scales are 1.497% and 1.480%; total observed maxima are 1.643% and
  1.690%; GC-changing fitted scales are 1.215% and 1.254%; GC-changing
  observed maxima are 1.266% and 1.306%. _D:_ slopes as the census
  threshold changes. `analysis/fig_s_upper_edge.R`;
  `analysis/edge_sensitivity.py`.],
) <fig_upper_edge_checks>

#figure(
  image("results/vgp500/v1/figs/fig_s_single_site_diagnostics.pdf", width: 100%),
  caption: [*Predictions when only W/S differences experience bias.*
  _A:_ Curves for different $u delta$ values. The dashed line gives
  the neutral expectation. _B:_ In this model the GC-changing
  component levels off while the GC-conserving component continues
  to rise. _C:_ Fitted W/S asymptotes by percentile with the wider
  sensitivity interval shaded. _D:_ In the log-census-weighted
  distribution, the central human calculation lies near the 90th
  percentile and the fitted asymptote near the 99.7th.
  `analysis/fig_s_single_site_diagnostics.R`.],
) <fig_single_site_diagnostics>

#figure(
  image("results/vgp500/v1/figs/fig_s_tract_sensitivity.pdf", width: 100%),
  caption: [*How often does a tract covering an A/T or C/G difference
  reach a W/S neighbour?* _A:_ Under the human mixture the median
  probability is 0.634 across all windows and 0.490 in the core.
  _B:_ Core medians are 0.392, 0.425, 0.490 and 0.642 under the
  short-only, mean-matched, human two-component and 2%-long models.
  Each model predicts more sharing than random spacing.
  `analysis/fig_s_tract_sensitivity.R`.],
) <fig_tract_sensitivity>

#pagebreak(weak: true)
#appendix-title(mode, "B", [Theory], [Supplementary theory], <appendix-b>)

== Symmetric copying and the marginal coalescent

Suppose conversion covers a site in an `Aa` heterozygote. A
double-strand break is equally likely on either homologue, and
the unbroken copy serves as donor, so a conversion gives a 3:1
tetrad either way. With symmetric resolution, the probability that
a gamete carries `A` is

$ "P"("A" | "Aa", "conversion") = 1/2 dot 1/4 + 1/2 dot 3/4 = 1/2, $

so the mean and variance for a single gamete are unchanged by
conversion.
With unbiased gene conversion, each site's marginal genealogy
follows the Kingman coalescent even though associations among
sites can change (Wiuf & Hein 2000). In this model, heterozygosity
can still rise with effective population size. `Transmission.lean` and
`Coalescent.lean` check the algebra; the latter takes the Kingman mean
coalescence time as an input.

== Linked pseudoselection at a GC-conserving passenger <sec-linked-pseudoselection>

What happens to variation at a middle A/T site when the two
flanking sites carry W/S differences? We call the middle allele a
passenger when it is copied with the flanks. With synthetic rates
and $M = 2, 3, 4$ gene copies, we solve the eight-haplotype chain
exactly (`analysis/passenger/passenger_reference.py`). At $M = 4$,
centre heterozygosity is 0.0707901 under neutrality and with bias
confined to the flanks. Copying the centre with the tract gives
0.0684876, a reduction of 3.25%.

A separate two-locus model with one W/S marker and a permanently
GC-conserving passenger gives 0.0696376 at the same $M$, a reduction
of 1.63% from neutrality. The two models use different rules for copying.

For the passenger frequency $p$ with expected pre-mutation shift $a(x)$,
symmetric centre mutation $nu$ and $lambda = (1 - 2 nu)^2$, stationarity
plus the sampling moments gives

$ [1 - lambda(1 - 1\/M)] H_* = 2 nu(1 - nu) + lambda{2E[(1 - 2p)a] - 2E[a^2]}, $

with $H_* = M\/(M - 1) dot E[2p(1 - p)]$ (`PassengerEquilibrium.lean`,
`passenger_equilibrium`). Opposite phases can cancel in $E[a]$.
Diversity can still change because it depends on $E[(1-2p)a]$ and
$E[a^2]$ as well. For a tract covering interval $I$, with subscripts
indexing the two haplotypes, $z$ indicating a central A allele and $G$
counting GC bases in $I$,
$a(x) = delta dot E[1_("centre" in I)(z_2 - z_1) "sgn"(G_2 - G_1) | x]$,
and the fair part, the unbiased choice between the two haplotypes,
cancels by exchangeability (`tract_shift`).

Define the additional rate
$ C_M = (2E[(2p-1)a] + 2E[a^2]) \/ H_* . $
The equilibrium identity rearranges to
$ H_* = frac(2 nu(1 - nu), 4 nu(1 - nu) + (1 - 2 nu)^2 (1\/M + C_M)) . $
This rearrangement is proved in `PassengerCM.lean`
(`passengerCM_fixed_point`). The systematic term $2E[(2p-1)a]\/H_*$
and the quadratic term $2E[a^2]\/H_*$ are defined separately as
`systematicCM` and `quadraticCM`.

The two-locus example uses strong bias ($s = 0.25$, with marker
mutation rates $alpha = 0.125$ and $beta = 0.0625$ and centre
mutation $nu = 0.01$). For comparison, the human estimate
$u delta = 1.40 times 10^(-6)$ gives $s = 2 u delta$, about 89,000
times smaller than 0.25. The neutral and biased-flank controls give
a mean time to common ancestry $T = M$ at the centre. With full
coupling at $M = 256$, $T\/M = 0.798$, so time falls by 20.2%
relative to the controls while $H_*$ falls by 1.79% at $nu = 0.01$.
At $M = 512$, $T\/M = 0.794$. Thus $T$ still grows nearly in
proportion to $M$.

Using the human tract-length mixture rather than full coupling, so that
$k = K(d)$ is the probability that a tract covering the passenger also
reaches the flanking marker $d$ bases away, gives $T\/M$ from 0.818 at
1 bp to 0.996 at 100 bp ($M = 256$, $r = 0$). The model keeps the
passenger GC-conserving throughout.

We also simulated the eight-haplotype rule at the original synthetic
rates from $M = 4$ to 64, with 300 replicates and replicate-level
standard errors. Exact values at $M = 4$ are 0.07079 for both
controls and 0.06849 under linked transmission. Relative to neutrality,
centre diversity under linked transmission falls by 6.2%, 9.9%, 9.4%
and 7.0% at $M = 8$, 16, 32 and 64. At $M = 64$, extrapolating $H_* \/ (2 nu)$ to
$nu = 0$ gives $T = 64.21$ under neutrality (expected 64) and
$T\/M = 0.81$ under linked transmission.

We varied the spacing between the passenger and its two flanking W/S
markers in a separate simulation. We drew 60 distance pairs with
replacement, in proportion to their frequencies in the two-sided core
histogram. The distances came from the assemblies. The rates were
synthetic ($M = 32$, $u = 0.25$, $delta = 0.25$, $alpha = 0.125$,
$beta = 0.0625$, $nu = 0.01$), with no additional recombination step.
Each distance pair used 20 replicates per arm. We used one random seed
per draw and shared it across arms. Mean centre heterozygosity was
0.28423 under neutrality, 0.28463 with biased flanks and equal
transmission at the centre, and 0.28151 with joint copying.
Linked transmission reduced centre heterozygosity by 1.10% relative
to the biased-flank control (paired difference $-0.00312$, Monte Carlo
SE 0.00058) and by 0.96% relative to neutrality ($-0.00272$, SE 0.00064).
These SEs describe variation among simulated draws.

In a second experiment we fixed both distances at 20 bp and scaled
rates to a target $N_e = 10^6$ with $u = 7.87 times 10^(-6)$,
$delta = 0.178$ and $mu = r = 10^(-8)$ before scaling. The additional
recombination step mixed the gamete distribution with the product of
its three marginal distributions. At $M = 64$ and $M = 128$, respectively,
mean centre heterozygosity was 0.03663 and 0.03633 under neutrality,
0.03853 and 0.03783 with biased flanks and equal centre transmission,
and 0.03566 and 0.03778 with linked transmission. The two copy counts
represent the same target population size. Neither the $M = 64$ nor the
$M = 128$ comparison clearly resolved the effect of carrying the
passenger. See the scripts
`tract_empirical_mc.py`, `tract_matched.py` and `tract_final.py`
under `analysis/passenger/`.

== Two-locus coalescence-time bound <sec-two-locus-bound>

Let $M$ be the number of gene copies, $s$ the marker drive, $k$ the
fraction of drive transmitted to a GC-conserving passenger ($b = s k$),
and $epsilon = min(alpha, beta, 1-alpha, 1-beta)$, where $alpha$ and
$beta$ are the marker mutation probabilities $S arrow W$ and $W arrow S$.
In the two-locus model of `analysis/passenger/passenger_reference.py`,
write $Q$ for the transient pair transition matrix and $rho$ for the
stationary weights of a random pair. The expected coalescence time is
$ E[T] = sum_(t >= 0) rho^T Q^t 1. $
If every transient state has one-step coalescence probability
$c_i = 1 - sum_j Q_(i j)$ in $[epsilon^2 \/ M, (1+b)\/(epsilon M)]$,
the survival probability $S_t = rho^T Q^t 1$ obeys
$S_(t+1) <= (1 - epsilon^2\/M) S_t$ and, when
$(1+b)\/(epsilon M) <= 1$, also
$S_(t+1) >= (1 - (1+b)\/(epsilon M)) S_t$. Summing the geometric
series gives
$ epsilon M \/ (1+b) <= E[T] <= M \/ epsilon^2. $
When $(1+b)\/(epsilon M) > 1$ the lower bound is trivial because
$E[T] >= 1$. `TwoLocusCoalescence.lean` formalises this absorption
argument.

For a pair block in `passenger_reference.py`, let $i$ be the parental
S count, $q=i\/M$, and let $a_0,a_1$ be the conditional parental-S
probabilities for the two sampled lineages. The block is
$ C = 1\/M + (a_0-q)(a_1-q)\/(M q(1-q)) = (a_0 a_1 \/ q + (1-a_0)(1-a_1)\/(1-q))\/M. $
From $|a_0-a_1| <= 1-2 epsilon$ and $0 <= a_0, a_1 <= 1$,
$ a_0 a_1 + (1-a_0)(1-a_1) >= epsilon^2, $
which gives the lower step bound because $1\/q >= 1$ and
$1\/(1-q) >= 1$. From
$(a_0-q)^2 <= q(1-q)(1-epsilon)\/epsilon$ and the same for $a_1$,
using $x y <= (x^2+y^2)\/2$ gives
$ (a_0-q)(a_1-q) <= q(1-q)(1-epsilon)\/epsilon, $
which gives $C <= 1\/(epsilon M) <= (1+b)\/(epsilon M)$.
In this pair representation the bound on $1\/M+C_M$ is
$ epsilon^2 \/ M <= 1\/M + C_M <= 1\/(epsilon M) . $
`PassengerCM.lean` proves this from the pair-block bounds and the
stationarity identity (`passengerCM_two_locus_bounds`), given the
pair-process decomposition described above. The additional rate is
therefore $O(1\/M)$ at fixed positive mutation margin.

`ParentalBounds.lean` proves the structural inequalities symbolically
for every real parameter tuple in the stated domain
(`two_locus_structural_bounds`, `parentalS_pairCoal_bounds`).
`PassengerCM.lean` derives the pair-coalescence bound on $1\/M+C_M$
from them and the pair-block decomposition
(`passengerCM_two_locus_bounds`). `verify_bounds.py` remains a
numerical regression check against `passenger_reference.py` on
deterministic and random parameter sets. The reduction from the full
haplotype chain to the reversed pair process and the averaging of
blocks over stationary marker counts are paper arguments, not
formalised end to end in Lean.

*Four nucleotides.* If mutation is symmetric among A, C, G and T and
tract choice depends only on GC content, the GC/AT class process is
the two-state mutation process. With total per-base mutation
probability $theta$ divided equally among the three alternative bases,
the class transition probability is $2 theta \/ 3$ in each direction.
Mutations within a GC class do not enter the GC-only tract rule, so
the same pair process and bound apply with
$epsilon = min(2 theta \/ 3, 1 - 2 theta \/ 3)$. `verify_bounds.py`
checks the class lumping on the symmetric four-state matrices.

== Conditional co-transmission in human noncrossovers <sec-conditional-co-transmission>

We used the #link("https://doi.org/10.5281/zenodo.14025565")[public
Icelandic pedigree tables] of Pálsson et al. (2025). Of 28,660 observed
noncrossovers, 28,498 lacked an ambiguous-owner flag. We required
informative SNPs with consistent grandparental phase. We defined the
GC-richer background using the typed markers in each comparison.

In 459 events with two converted SNPs, one W/S and one A/T or C/G,
the allele on the S-bearing haplotype at the GC-conserving marker was
transmitted in 286 events (62.3%, approximate 95% interval clustered by
proband 57.8--66.8%). At A/T markers, A was transmitted in 51 of 79
events when on the S-bearing haplotype and 25 of 66 when on the
W-bearing haplotype. At C/G markers the corresponding counts for C
were 103 of 158 and 65 of 156. Because
we required both markers to be converted from the same source, copying
the S-linked passenger and copying S are the same outcome in this set.

For 33 events with exactly three informative SNPs, we required
both outer W/S markers to be converted and both S alleles to lie
on one haplotype. We included the central A/T or C/G site whether
or not it was copied. The centre followed the flanks in 19 of
27 events with an S-richer donor and in 5 of 6 with a W-richer
donor, so in one of those 6 events the centre came from the S-bearing
haplotype. The S-linked allele therefore reached the offspring
in $19 + (6 - 5) = 20$ events (60.6%, Wilson 95% interval 43.7--75.3%).

Of the 33 events, 27 had an S-richer donor and 24 copied the centre.
Those totals alone imply at least 18 transmissions of the S-linked
allele. Pairing donor status and centre copying at random gives an
expectation of $(27 times 24 + 6 times 9) \/ 33 approx 21.3$, where 9 is
the number of events that did not copy the centre.
The median span between outer markers, inclusive, was 3,269 bp.
Only eight spanned at most 1 kb.

As a separate check, we required both converted outer markers to be
GC-conserving and the interior SNPs to give a nonzero net GC contrast,
including interior markers whether converted or retained. The source of
the outer alleles was richer at the interior markers in 17 of 38 events
(median span 7,882 bp). Neither the centre-copying comparison nor this
interior-marker contrast resolves a preference for the GC content of
the tract as a whole.

We used `analysis/passenger/passenger_check.py` with the
#link("https://github.com/DecodeGenetics/PalssonEtAl_Nature_2024/tree/eb30d9114012a17710d1d5f0e8088de97466316d")[pinned data release].

== Why might a transmission bias persist?

Meiotic recombination contributes to chromosome segregation and
fertility, so why should repair favour G or C? One hypothesis is that
homology promotes conversion, which in turn maintains homology.
Repeated invasion and template switching occur in both crossover
and noncrossover repair (Ahuja et al. 2021). Whether this feedback
would maintain a particular conversion rate or a preference for GC
remains unclear. Phylogenetic models of stabilising selection on
GC-biased gene conversion (gBGC; Clessin et al. 2025) leave the
molecular origin of the bias unspecified. `RecombinationHomology.lean` checks the algebra of
the proposed feedback.

== Relating transmission odds to energy

One way to assign weights to the repair outcomes in the main text
is to assume equilibrium. Under that additional assumption, an
outcome $H$ in context $C$ can be given the Boltzmann weight

$ w(H | C) prop exp[-G(H | C) \/ (k_B T)], $

so that two equally accessible outcomes satisfy
$ln[P(H_1) \/ P(H_2)] = -(G_1-G_2) \/ (k_B T)$, where $G$ is a free
energy and $T$ is temperature. A driven, nonequilibrium
repair history can give different odds. We did not fit molecular
energies or kinetic parameters. Equal-length, gap-free sequences
differing only by A/T or C/G have equal GC counts. Predicting a
direction then requires another difference, such as sequence order
or repair kinetics.

#pagebreak(weak: true)
#appendix-title(mode, "C", [Additional results], [Supplementary results], <appendix-c>)

== Which comparisons depend on the sample?

Among the screened taxa with $N_c > 10^7$, omitting one bat,
_Pipistrellus pipistrellus_, gives slopes of $+0.135$ for GC-changing
diversity ($p = 0.204$) and $+0.140$ for GC-conserving diversity
($p = 0.157$).
Both estimates are positive, but neither is clearly distinguishable
from zero in this subset
(`results/vgp500/v1/pgls/ws_core_high_census_sensitivity.tsv`).

@fig_upper_edge_checks shows how the choice of species and census
range affects the fitted percentiles. @fig_single_site_diagnostics
varies the single-site parameters. @fig_tract_sensitivity compares
tract lengths and alignment compartments. #if mode == "combined" [The main Methods section #link(<sec-tract-prob>)[“Probability that a tract spans neighbouring differences”] and Appendix D, #link(<sec-current-paf-masks>)[“Current-PAF compartment masks”]] else [The Methods section “Probability that a tract spans neighbouring differences” and the Supplementary methods section “Current-PAF compartment masks”]
describe the spacing reference, distance bins, contig boundaries and
pooling of alignment directions.

== Multi-variant conversion observations

Schweiger et al. (2026) counted 1,815 converted SNPs in 1,692
noncrossovers from 15 sperm samples from 13 donors. The motif and
multi-SNP subsets draw on these same SNPs. The comparison with
pre-meiotic events uses the study's blood and low-recombination
sperm data (“GC bias in NCO tracts” and Extended Data Fig. 4).

#figure(
  table(
    columns: (auto, auto, auto),
    align: (left, right, left),
    table.header([*subset*], [*GC bias*], [*sampling unit and interval*]),
    [all sperm NCOs], [60.7%], [1,815 converted SNPs in 1,692 events; 95% CI 58.4--63.0%],
    [NCO reads overlapping a DSB–PRDM9 motif], [65.7%], [841 converted-SNP observations; 95% CI 62.4--68.9%],
    [multi-SNP tracts], [62.3%], [218 converted-SNP observations; 95% CI 55.7--68.6%],
    [blood NCOs], [44.4%], [converted-SNP observations; 95% CI 40.9--47.9%],
  ),
  caption: [GC bias among converted SNPs. In the multi-SNP row a
  tract contributes more than one observation. The percentage
  therefore describes converted markers, whereas the probability
  of copying a whole tract would require counting events.
  Schweiger et al. (2026),
  #link("https://doi.org/10.1038/s41586-026-10901-0")[doi:10.1038/s41586-026-10901-0].],
) <tab_multivariant_conversion>

== When does one tract reach both neighbours?

Suppose the nearest W/S differences lie $a$ bases to the left and
$b$ to the right of a GC-conserving site. A tract spanning both
must cover the distance $a+b$. Conditional on covering the focal
site, its probability of covering both neighbours is
$q_"both" = K(a+b)$, where $K(d)$ is the probability that a tract
covering the focal site also reaches a site at distance $d$. A tract
may reach two W/S differences on the same side, so this criterion
misses some tracts carrying several W/S differences.

Across 514 core entries, the median $q_"both"$ under the human
two-component model is 0.213 (quartiles 0.179 and 0.262), compared
with 0.088 under random spacing. Each entry exceeds its own random
reference. In the 191 screened entries with census estimates, the
medians for observed and random spacing are 0.202 and 0.089. The
median within-entry ratio $q_"both" \/ q_"any"$, where $q_"any"$ is
the probability of reaching at least one neighbour, is 0.434. These exploratory model
estimates date from 13 December 2026.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    table.header([*tract model*], [*any W/S*], [*both sides*], [*random both*], [*bin low*], [*bin high*]),
    [human two-component], [0.490], [0.213], [0.088], [0.190], [0.241],
    [short only], [0.392], [0.110], [0.002], [0.091], [0.134],
    [mean-matched], [0.425], [0.130], [0.003], [0.109], [0.157],
    [2% long], [0.642], [0.375], [0.219], [0.345], [0.409],
  ),
  caption: [Probability of reaching both neighbours under four
  tract-length models for 514 core entries. Bin low uses the upper
  integer endpoint of each distance bin, giving a lower bound; bin
  high uses the lower integer endpoint, giving an upper bound. Their
  separation measures the effect of grouping distances.
  `analysis/phase/both_flanks.py`;
  `results/vgp500/v1/swdef_audit/phase/both_flanks_summary.tsv`.],
) <tab_both_flanks_models>

== Which alleles lie together in a tract?

For 15 entries with maternal and paternal haplotype labels, we
retained sampled tracts contained in a single alignment record.
Long tracts cross boundaries more often. The median retained
fraction is 0.69 (range 0.39--0.82), so the retained sample contains
fewer long tracts than the mixture used to estimate 0.490 in
#choose-ref(mode, <fig_tract_opportunity_cap>, [main Figure 4], [Figure 4]). We compare observed and shuffled arrangements on the
same retained intervals.

Fourteen of the 15 entries have two alignment directions and one
has a single direction. Across the 14, median absolute differences
between directions are
0.0064 for reaching at least one W/S neighbour, 0.0021 for reaching
both and 0.0012 for the pair-sign product defined below. The maxima
are 0.0555, 0.0229 and 0.0188. Both directions measure the same
individual, so the differences between them reflect the alignment
direction, not a difference between individuals.

Across entries, the median fraction of retained windows with at
least one W/S difference is 31.0%, and the median fraction with at
least two is 14.7%.
The two sequences differ in GC count in 27.3% of retained windows,
72.1% of windows with multiple W/S differences and 70.1% of windows
from the long component.

For the fair-swap reference, each W/S difference has an equal and
independent chance of carrying S on either chromosome. Positions,
genotypes and window boundaries stay fixed. The fraction of windows
with unequal GC counts correlates with W/S density just as strongly
after this randomisation as before (Spearman $rho = 0.946$ in both).

For two W/S differences in one window, the sign product is $+1$
if both S alleles lie on the same chromosome and $-1$ otherwise.
The mean pair-sign product is positive in all 15 entries in two
runs using two and eight replicate draws, respectively. The median
is 0.024 in both runs (ranges 0.008--0.169 and 0.008--0.172).
In both runs every entry has more multi-W/S windows with all S
alleles on one chromosome than its fair-swap reference predicts
(first-run medians 0.308 observed and 0.289 fair-swap). The two runs
resample the same genomes.

#figure(
  image("results/vgp500/v1/figs/fig_s_phase_pilot.pdf", width: 100%),
  caption: [Local phase in 15 maternal/paternal entries, 13 December
  2026. _A:_ Among windows with multiple W/S differences, how often
  do all S alleles lie on one chromosome? Points compare observed
  fractions with the fair-swap prediction. _B:_ Mean pair-sign
  products for two runs with different seeds and replicate counts
  are positive in every entry. `analysis/phase/README.md` and
  `results/vgp500/v1/phase_pilot/parents.entries.tsv`.],
) <fig_phase_pilot>

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    table.header([*entry*], [*retained*], [*one-path GC*], [*fair-swap*], [*pair-sign*]),
    [Equus caballus], [0.75], [0.267], [0.266], [0.008],
    [Gopherus flavomarginatus], [0.68], [0.272], [0.270], [0.008],
    [Columba livia], [0.77], [0.266], [0.254], [0.011],
    [Rissa tridactyla], [0.81], [0.254], [0.246], [0.011],
    [Lonchura striata], [0.71], [0.296], [0.275], [0.016],
    [Taeniopygia guttata], [0.69], [0.334], [0.316], [0.018],
    [Grus americana], [0.78], [0.292], [0.289], [0.018],
    [Anolis sagrei], [0.58], [0.332], [0.318], [0.024],
    [Xenopus petersii], [0.56], [0.364], [0.338], [0.036],
    [Dama dama], [0.78], [0.297], [0.287], [0.039],
    [Dendropsophus ebraccatus], [0.53], [0.341], [0.302], [0.048],
    [Engystomops pustulosus], [0.54], [0.346], [0.316], [0.052],
    [Coilia mystus], [0.39], [0.339], [0.306], [0.053],
    [Camelus dromedarius], [0.82], [0.308], [0.286], [0.090],
    [Lycaon pictus], [0.67], [0.356], [0.306], [0.169],
  ),
  caption: [Exploratory local-phase entries, ordered by pair-sign product.
  One-path GC is the fraction of multi-W/S windows with all GC changes
  favouring one chromosome; fair-swap is its exact reference. Two directions
  are present for every entry except _Camelus dromedarius_. Complete
  raw direction files remain on lab storage; compact pooled outputs and
  commands are in `analysis/phase/README.md`.],
) <tab_phase_entries>

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig18_tract_opportunity.pdf", width: 100%),
  caption: [Given a tract covering a GC-conserving difference,
  what is the probability of reaching at least one W/S difference
  under the human mixture? _A:_ Black shows the prediction under
  random spacing. _B:_ The histogram uses observed spacing, with
  dashed and dotted lines at the observed and reference medians.
  #choose-ref(mode, <fig_tract_sensitivity>, [Figure S19], [Figure S19]) compares tract models. Colours follow #choose-ref(mode, <fig_tract_opportunity_cap>, [main Figure 4], [Figure 4]),
  whose panel B requires a neighbour on both sides.
  `analysis/fig18_tract_opportunity.R`.],
) <fig_tract_baseline>

== Directional exposure of individual alleles <sec-directional-exposure>

At a W/S difference we ask whether the chromosome carrying W has
more G or C bases across the tract. At an A/T or C/G difference
either homologue can be the reference, so we use the absolute
response. The sign response $B$ is a difference between probabilities
and lies between $-1$ and $1$. The linear response is an expected
difference in GC count, in bases. We also average the saturating
measure $D \/ (1+|D|)$ over eligible tracts to limit the weight of
large differences.

An earlier permutation changed the focal W/S sign along with
neighbouring signs. This changed the comparison at the focal site.
We fixed its sign and corrected two other errors involving the
boundary after a match-only alignment record and normalisation of
the W/S histogram. We added tests of the conditional permutation,
record boundaries, convergence at fixed sites and alignment direction,
then reran the analysis from the original PAFs and masks. Results
through commit `82f8a21` predate these corrections
(`docs/phase2-review-82f8a21`).

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    table.header([*15-entry W/S comparison*], [*observed, old / new*], [*null, old / new*], [*positive entries, old / new*], [*negative entries, old / new*]),
    [sign $B^2$], [0.7303 / 0.7305], [0.7648 / 0.7303], [0 / 14], [15 / 1],
    [linear $B^2$], [1.9929 / 1.9929], [2.3217 / 1.9846], [0 / 14], [15 / 1],
    [sign opposition], [2.371% / 2.374%], [1.821% / 2.300%], [15 / 8], [0 / 7],
    [linear opposition], [7.038% / 7.038%], [4.559% / 6.930%], [15 / 5], [0 / 10],
  ),
  caption: [Effect of the conditional-null correction on the 15
  maternal/paternal entries, human tract mixture. Old and new observed
  medians are similar. The corrected null is larger for both opposition
  rows and slightly smaller for the two mean-square exposure rows. The
  old apparent depletion of W/S mean-square exposure and apparent
  enrichment of opposition were artefacts of overwriting the focal
  sign. Positive/negative counts are entry-level observed-minus-null
  contrasts before and after correction (`correction_comparison.tsv`).],
) <tab_null_correction>

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    table.header([*class/response*], [*mean $|B|$*], [*observed $B^2$*], [*local-null $B^2$*], [*linear $B^2$*], [*local-null linear $B^2$*]),
    [A/T], [0.220], [0.100], [0.100], [0.847], [0.828],
    [C/G], [0.227], [0.102], [0.102], [0.842], [0.829],
    [GC-conserving, combined], [0.222], [0.100], [0.100], [0.846], [0.834],
    [W/S, W-oriented], [0.837], [0.748], [0.747], [2.069], [2.014],
  ),
  caption: [Exposure summaries over 125 haplotype-labelled entries, human
  tract mixture. Sign $|B|$ is the mean per-entry absolute signed
  response. The sign mean square uses independent-draw cross-products.
  The linear mean square uses deterministic run-local sums.
  `analysis/phase2/key_metrics.py`;
  `results/vgp500/v1/phase2_pilot/hap125/phase2_response_summary.tsv`.],
) <tab_response_metrics>

A positive W-oriented response means that the surrounding sequence
could favour W under a rule favouring GC-richer tracts. Across 125 entries the
median fraction of sites with a positive sign response is 2.30%
before shuffling and 2.27% afterwards.

#figure(
  table(
    columns: (auto, auto, auto),
    align: (left, right, right),
    table.header([*response*], [*observed median*], [*local-null median*]),
    [sign, $B_i > 0$], [2.30%], [2.27%],
    [linear, $B_i > 0$], [7.41%], [7.34%],
  ),
  caption: [Fraction of W/S sites with a positive W-oriented
  response. The sign calculation uses sites with enough fully
  observed tracts and the linear calculation uses all callable
  sites. Across entries the ranges are 0.25--7.13% and 2.22--14.40%,
  respectively. The observed fraction exceeds the shuffled fraction
  in 51/125 and 44/125 entries, respectively. `phase2_entries.tsv`.],
) <tab_ws_opposition>

The local permutation preserves the number of S alleles on each
chromosome within 20 consecutive W/S variants in a 5-Mb block.
We restore the focal label by exchange, even when the two
exchanged signs are equal.
The earlier fair-swap reference randomises each site independently,
so regional GC differences can disappear. The correction to the
conditional permutation leaves the fair-swap results unchanged.

In the 15-entry subset the W/S mean squared sign response is
0.7305. Local permutations in groups of 5, 20 and 100 W/S sites
give 0.7300, 0.7303 and 0.7300. The corresponding fractions opposing
the single-site preference are 2.374% observed and 2.320%, 2.300%
and 2.320% after permutation. For GC-conserving differences the
linear statistic is 0.732 versus 0.731, 0.727 and 0.730.

The linear calculation stops at the boundary of each uninterrupted
alignment. To examine that dependence we retained only sites at
least 5 or 20 kb from either end in 15 maternal/paternal entries
(eight draws per component). Median callable W/S counts fall from
5.34 million to 34,692 and 1,257. Median linear $B^2$ falls from
0.798 to 0.109 and 0.112 for A/T, from 0.747 to 0.115 and 0.081
for C/G, and from 1.993 to 1.136 and 1.089 for W/S. Increasing the
margin selects a small subset of long alignments. The sign and
saturating measures use only fully contained tracts, with coverage
reported separately (`edge_sensitivity.tsv`).

We resampled 5 Mb blocks 200 times within each assembly pair and
alignment direction. Two directions measure the same pair. We
call an entry direction-concordant when every available interval
excludes zero with the same sign (`phase2_bootstrap.tsv` and
`phase2_bootstrap_summary.tsv`).

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: (left, left, right, right),
    table.header([*class/response*], [*metric*], [*entry-direction intervals, + / - / 0*], [*direction-concordant entries, + / -*]),
    [GC-conserving], [$|B|$], [35 / 28 / 185], [10 / 12],
    [GC-conserving], [$B^2$], [38 / 34 / 176], [12 / 13],
    [GC-conserving], [saturated $B^2$], [57 / 32 / 159], [18 / 14],
    [GC-conserving], [linear $B^2$], [196 / 1 / 51], [94 / 0],
    [W/S], [$|B|$], [164 / 15 / 69], [77 / 6],
    [W/S], [$B^2$], [174 / 13 / 61], [83 / 6],
    [W/S], [saturated $B^2$], [180 / 11 / 57], [85 / 5],
    [W/S], [linear $B^2$], [237 / 1 / 10], [118 / 0],
    [W/S], [sign opposition], [73 / 109 / 66], [33 / 50],
    [W/S], [linear opposition], [63 / 137 / 48], [26 / 67],
  ),
  caption: [Observed minus locally shuffled responses by alignment
  direction. In the + / - / 0 column, 0 counts intervals containing
  zero. Concordance requires the same nonzero sign in every
  available direction.
  A larger mean square can arise without more positive W-oriented
  responses. Intervals reflect variation among genomic blocks
  within an assembly pair.],
) <tab_direction_bootstrap>

Do more draws change the result at the same sites? For the 15
maternal/paternal entries we compared the first 16 draws with all
64 using the same eligible sites and tract spans. Under the human
tract mixture, all 15 entries retain the direction of the
observed-minus-null difference in both W/S mean squared sign response
and the fraction
opposing the single-site preference. For the latter, the median
absolute change is 0.000026 (0.0026 percentage points). The C/G
sign-$B^2$ difference changes sign in two entries. Individual
estimates near zero remain sensitive to sampling. At fixed sites
the linear response is deterministic and so requires no draws
(`phase2_convergence_summary.tsv`).

We summarise each assembly class separately. One pseudohaplotype
pair and five of 100 other pairs lack callable phase blocks.
The other class includes nine additional assembly pairs for species
already represented, giving 91 distinct species entries in that class.
Three species occur in two classes, so adding the class counts
would count them twice (`class_sensitivity.tsv`).

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right, right),
    table.header([*assembly class*], [*pairs / entries*], [*GC mean $|B|$*], [*W/S sign $B^2$*], [*W/S linear $B^2$*], [*sign opposition*], [*linear opposition*]),
    [haplotype-labelled], [125 / 125], [0.222], [0.748 / 0.747], [2.069 / 2.014], [2.30 / 2.27%], [7.41 / 7.34%],
    [pseudohap.], [302 / 301], [0.224], [0.757 / 0.755], [2.128 / 2.075], [2.19 / 2.28%], [7.10 / 7.19%],
    [other], [100 / 91], [0.206], [0.767 / 0.766], [2.064 / 2.006], [1.94 / 1.94%], [6.89 / 6.93%],
  ),
  caption: [Medians by assembly class. Paired values give observed
  and locally shuffled estimates. We combine A/T and C/G within each
  species before taking the median of mean $|B|$. Mean $|B|$ depends
  on the number of draws. W/S sign $B^2$ uses independent
  draws at sites with enough fully observed tracts. Linear $B^2$ uses
  all callable sites. Opposition denotes a positive W-oriented response.
  “Pseudohap.” abbreviates pseudohaplotype. Component retention,
  direction inventories and class-specific estimates are in
  `results/vgp500/v1/phase2_pilot/class_sensitivity.tsv` and the three
  class directories.],
) <tab_exposure_classes>

#figure(
  table(
    columns: (auto, auto, auto),
    align: (left, right, right),
    table.header([*assembly class*], [*sign opposition, + / -*], [*linear opposition, + / -*]),
    [haplotype-labelled], [33 / 50], [26 / 67],
    [pseudohap.], [65 / 129], [43 / 177],
    [other], [18 / 30], [14 / 49],
  ),
  caption: [Direction-concordant block-bootstrap opposition contrasts by
  assembly class. Entries are counted only when every available
  direction excludes zero in the same direction; positive is
  observed-minus-null enrichment and negative is depletion. The
  pseudohaplotype intervals cover 301 pairs; the other-class intervals
  cover 95 of 100 pairs, with five pairs lacking callable phase blocks
  (`phase2_bootstrap_summary.tsv` in the class directories).],
) <tab_opposition_classes>

The toad and lanternfish have pseudohaplotype assemblies. In
both species, the squared responses exceed the shuffled values,
but the fraction of sites predicted to favour W is slightly lower.

In _Spea bombifrons_, observed and shuffled values are 0.676 and
0.672 for sign $B^2$, and 2.355 and 2.278 for linear $B^2$.
Opposition fractions are 4.05% versus 4.23% and 8.84% versus 9.09%.
In _Electrona antarctica_ the corresponding values are 0.733 and
0.731, 3.835 and 3.698, 3.17% and 3.27%, and 7.92% and 8.10%.
Only 19.8% and 11.9% of W/S sites, respectively, have enough
fully observed tracts for the sign calculation.

== Haplotypic reinforcement of the focal GC allele <sec-haplotypic-reinforcement>

A few tracts may favour W even when the average GC count around
S exceeds the shuffled expectation. We measure the first pattern
by the frequency of reversals and the second by reinforcement.
For the linear response, $K(0)=1$ makes the focal W contribution exactly $-1$.
Removing it and orienting toward the S-bearing homologue gives
$R_i^"obs" = -1-B_i^"lin"$, $R_i^"null" = -1-(B_i^"lin")^"null"$ and
$Delta_i^R = R_i^"obs"-R_i^"null"$. A positive value is excess
reinforcement relative to the conditional local null. The same
calculation uses the complete-site linear response. We first average $Delta_i^R$ over eligible W/S observations
in an entry, then summarise those entry means across each assembly class.

#figure(
  table(
    columns: (1.4fr,1fr,.95fr,.95fr,1.6fr),
    align: (left,left,right,right,right),
    table.header([*Assembly class*],[*Sites*],[*Positive / n*],[*Median*],[*IQR*]),
    [Haplotype-labelled],[All],[112 / 125],[0.00884],[0.00305--0.01739],
    [Haplotype-labelled],[Complete],[113 / 125],[0.00459],[0.00225--0.00903],
    [Pseudohaplotype],[All],[279 / 301],[0.01175],[0.00509--0.01835],
    [Pseudohaplotype],[Complete],[261 / 301],[0.00551],[0.00278--0.01034],
    [Other],[All],[82 / 91],[0.00972],[0.00362--0.01632],
    [Other],[Complete],[80 / 91],[0.00459],[0.00252--0.00823],
  ),
  caption: [Under the human tract mixture, positive values mean
  that the chromosome carrying S has a larger excess of neighbouring
  G or C bases than expected after shuffling. Units are weighted GC
  bases per focal site. The interval spans the middle half of entry
  means. Complete sites have at least two accepted draws for each
  component with positive weight. `reinforcement_summary.tsv`.],
) <tab_reinforcement>

The excess is positive under all four tract-length models in 107/125
haplotype-labelled entries (13/15 maternal/paternal and 94/110
haplotype 1/2), 270/301 pseudohaplotypes and 81/91 other-class
entries. The complete-site version is positive under all four models
in 100/125, 245/301 and 73/91 entries. Increasing the local
permutation block from 20 to 100 W/S variants leaves 14/15 positive in
the 15-entry sensitivity (median 0.01053), while reducing to 5 leaves
11/15 positive (median 0.00412). Requiring a 5-kb or 20-kb margin
from the alignment boundary leaves 14/15 and 11/15 positive, with
medians 0.00372 and 0.00941. These restrictions also change the set
of eligible sites.

Across haplotype-labelled, pseudohaplotype and other entries,
reinforcement increased with core W/S heterozygosity (Spearman
$rho=0.315$, $0.226$, $0.361$) and decreased with the fraction of
sampled-tract-complete sites ($rho=-0.560$, $-0.589$, $-0.618$). Restricting the
comparison to complete sites reduced the magnitude of the excess. Within assembly
classes, the median excess was positive in each recorded taxonomic group with
at least two entries. The taxonomic-group tables omit unannotated entries.
Shared ancestry, clustered mutation, regional GC structure
and assembly errors could all contribute.

To quantify genomic-block uncertainty, we resampled 5-Mb blocks 1,000
times within each pair and direction, weighting by callable W/S
counts. We assigned a sign only when the 95% bootstrap percentile
intervals excluded zero with that sign in every available direction. Repeated species labels reduce 95 other-class pairs
to 91 entry estimates.

Among the 123 haplotype-labelled pairs with both directions, 110 had
positive excess on all callable sites (median 0.00901 weighted GC bases
per focal site). Intervals were positive in both directions for 99 pairs,
negative in both for five and unresolved for 19.

#figure(
  table(
    columns: (1.55fr,.85fr,1.4fr,.65fr,.65fr,.65fr,1fr),
    align: (left,left,right,right,right,right,right),
    table.header([*Assembly class*],[*Sites*],[*Directions*],[*Pairs*],[*Pos.*],[*Neg.*],[*Unresolved*]),
    [Haplotype-labelled],[All],[204 / 13 / 31],[125],[101],[5],[19],
    [Haplotype-labelled],[Complete],[197 / 12 / 39],[125],[97],[5],[23],
    [Pseudohaplotype],[All],[531 / 30 / 40],[301],[255],[11],[35],
    [Pseudohaplotype],[Complete],[482 / 49 / 70],[301],[234],[22],[45],
    [Other],[All],[163 / 14 / 12],[95],[79],[7],[9],
    [Other],[Complete],[153 / 11 / 25],[95],[75],[4],[16],
  ),
  caption: [Genomic-block uncertainty for haplotypic reinforcement
  under the human tract mixture. Directions list positive, negative
  and zero-containing intervals, in that order. The final columns
  count pairs across all available alignment directions. “All sites” uses
  every callable W/S position; “complete” uses matched complete sites.
  Intervals quantify within-pair block heterogeneity.
  They do not estimate variation among populations or uncertainty
  in transmission
  (`reinforcement_bootstrap_summary.tsv`).],
) <tab_reinforcement_bootstrap>

#figure(
  placement: top,
  image("results/vgp500/v1/figs/figS_reinforcement.pdf", width: 100%),
  caption: [Haplotypic reinforcement by assembly class. _A:_ density of
  paired reinforcement contrasts; labels give positive counts. _B:_
  contrast against core GC-changing heterozygosity. _C:_ median
  contrast under four tract-length models. _D:_ Each point compares
  all callable sites and sites with enough complete tracts in the
  same entry. The dotted line marks agreement. Colours match A--C.
  Positive values indicate that S lies beside more G or C alleles
  than expected after local shuffling. The calculation uses
  sequence and phase, without observing inheritance.],
) <fig_s_reinforcement>
#place.flush()

== A test against compiled cross-species data

Do published population estimates distinguish a continuing rise in
diversity from a curve that levels off? We fitted both relationships
in Buffalo's (2021) compilation of 172 metazoan taxa (@fig_buffalo_supp).
Buffalo estimated census sizes from body mass and range and compiled
diversity estimates from
#link("https://doi.org/10.1371/journal.pbio.1001388")[Leffler et al. 2012],
#link("https://doi.org/10.1371/journal.pbio.1002112")[Corbett-Detig et al. 2015]
and #link("https://doi.org/10.1038/nature13685")[Romiguier et al. 2014].

The log–log power law has slope 0.110 and $R^2=0.264$. A saturating
power law with low-census slope 0.16 and fitted asymptote near 0.026
gives $R^2=0.272$. Their AIC values are nearly identical. Relative to
the power law, a quadratic adds little ($Delta "AIC" = +1.0$), and
forcing a unit low-census slope in a simple saturating model fits
poorly ($Delta "AIC"=+179$).

Among 39 taxa with genetic maps, map length and log diversity have
a partial correlation of $-0.22$ after adjustment for log census
size. Total diversity combines the W/S differences subject to
direct bias with A/T and C/G differences that could respond through
linkage. The separate responses of the two kinds of difference cannot
be recovered from the total.
See `analysis/extend_buffalo.py` and Buffalo's
#link("https://github.com/vsbuffalo/paradox_variation")[compilation].

== Body mass and heterozygosity

The mass comparison includes 434 entries with positive survey SNV
estimates (#choose-ref(mode, <fig_s2>, [Figure S2], [Figure S2])) and 430 with positive core estimates (#choose-ref(mode, <fig_s23>, [Figure S23], [Figure S23])). After the screen and matching to tree tips, 329 vertebrates
remain (@tab_pgls). Because mass only indirectly reflects census
size, a weak relationship with mass need not mean that diversity has
stopped increasing with abundance.

The vertebrate log–log slope of core heterozygosity on mass was
$-0.1375$ ($n=329$). Omitting _E. coqui_, whose mass carries an
inferred correction, gave $-0.1374$ ($n=328$). Omitting range-valued
mass entries gave $-0.1397$ ($n=317$)
(`analysis/pgls_census_core.R`).

#figure(
  image("results/vgp500/v1/figs/fig03_mass.pdf", width: 100%),
  caption: [Body mass and estimated diversity. _A:_ core heterozygosity
  with the historical core reference (dashed). _B:_ estimated census
  size. _C:_ effective size inferred from GC-conserving diversity.
  Each panel uses entries with both measurements.],
) <fig_s23>

== Distance from the historical reference

The reference $L=0.0165$ is the maximum in the screened census sample
plus a margin. Zero exceedances in that sample follow by construction.
Two of the 354 screened vertebrates with core estimates exceed $L$,
_Coilia mystus_ and _Nannobrachium achirus_. Both lack census estimates.
Of 515 survey entries, 463 enter the primary survey, 279 have census
estimates and 275 have both census estimates and the original core
measurements. Of those 275, 192 pass the alignment screen and have
species-specific composition controls. Within this set the largest
GC-changing contribution is about 0.0127 and the largest GC-conserving
contribution about 0.0038. The highest *total* core heterozygosity is
about 0.0164, just below the historical reference $L=0.0165$. Each
component has its own maximum, so their sum need not occur in any
one individual.

Among the 192 screened census entries, maximum core GC-changing diversity
is 0.0112 in fishes, 0.0122 in mammals and 0.0095 in birds. Equating these maxima to the W/S bound
at $mu = 10^(-8)$ would give $u delta$ values of $8.95 times 10^(-7)$,
$8.23 times 10^(-7)$ and $1.05 times 10^(-6)$, respectively.

For the ten species with the highest GC-changing diversity in the
192-entry set, the ratio of GC-changing to GC-conserving diversity
(the class ratio) is 1.14--1.33 times the ratio predicted from each
species' base composition (median 1.21). This composition-based
prediction approximately excludes CpGs.
In a separate comparison we subtracted CpG mismatches from
GC-changing counts in whole alignments. The resulting class ratios
are 10--26% lower than the core ratios. In _Peromyscus_ the ratio
changes from 5.20 to 3.90. Both the sequence included and the
treatment of CpGs differ (`analysis/cap_ratio_null.R`).

For the 192 screened census entries, the distance from the historical
reference is $D = -log_(10)(pi \/ L)$, where $pi$ is total core
heterozygosity (@fig_deficit). Median $D$ is 0.72, so median
heterozygosity is 19% of the reference value.
Distance declines with estimated census size (Spearman
$rho=-0.430$). The lanternfish, _Electrona_, lies about 0.05 log units
below $L$.
The distance measures proximity to the sample reference regardless
of the processes that generated the differences.

#figure(
  image("results/vgp500/v1/figs/fig04_deficit.pdf", width: 100%),
  caption: [How close are the 192 screened taxa with census estimates
  to the historical core reference? _A:_ Taxa ranked by observed
  heterozygosity, highest first. Each value is divided by $L$, the
  screened maximum plus a margin. _B:_ Distance $-log_(10)(pi \/ L)$
  against census size. The black line is a least-squares fit on
  log census size.],
) <fig_deficit>

*Sequence compartments.* We partition the one-to-one alignment into
1-Mb windows. We use the core for the main comparison. The more
divergent fringe may contain old polymorphisms. Transversion-rich
windows with high divergence (`junk` in the data) can include
retained haplotigs or alignments between paralogues. Windows of
different origins can have similar divergence.

The chimpanzee core estimate is 0.0013, compared with a published
estimate of 0.00176, whereas a second mode in the distribution is
near 0.15. The mouse
core estimate is approximately 0.008. Across entries, both the fringe
fraction and the high-divergence fraction decline with census size
(phylogenetic slopes of $-0.017$ and $-0.006$ per decade,
$p=1.2 times 10^(-5)$ and $0.003$). The high-divergence compartment
accounts for a median 11% of aligned sequence in flagged entries
and 4% in unflagged entries.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig05_two_speed.pdf", width: 100%),
  caption: [Heterogeneity across alignment compartments. _A:_ fringe
  fraction against census size. Black points show medians for decades
  with at least 20 entries. _B:_ within-entry heterozygosity in each
  compartment with a positive estimate. Lines connect observations
  within entries. Boxes summarise distributions on the log scale.],
) <fig_two_speed>

== Diversity-derived effective size and estimated census size

Census estimates span about 11.24 orders of magnitude, from
$5 times 10^(1)$ to $9 times 10^(12)$. Effective sizes inferred as
$N_e = pi_(c o) slash (4 mu_(c o))$ span about 2.91 orders of magnitude
(@fig_ne_nc). Multiplying every GC-conserving diversity estimate by
the same constant leaves its rank correlation with census size
(Spearman $rho = 0.456$) and ordinary log–log slope ($+0.135$)
unchanged. Only the census estimates supply independent information
about abundance.

#figure(
  image("results/vgp500/v1/figs/fig06_ne_vs_nc.pdf", width: 100%),
  caption: [Effective size inferred from GC-conserving diversity,
  $N_e = pi_(c o) slash (4 mu_(c o))$, against estimated census size.
  The dashed line marks equality. The common rate $mu_(c o) = 10^(-8)$
  sets the vertical scale.],
) <fig_ne_nc>

== Pairwise GC asymmetry and relative effective size

When two species differ at a site, comparison with one extant
relative cannot tell us which lineage changed. We therefore ask
whether the member of a pair with the larger inferred effective
size tends to carry more G or C at the sites where the two species
differ. We exclude CpGs. The expected direction follows from the
increasing strength of biased conversion relative to drift as
$N_e$ grows.

We could estimate effective size for 510 species from A/T and C/G
(GC-conserving) differences, $pi_"gc" = (n_"AT" + n_"CG") \/ n_"aligned"$, with
$N_e = pi_"gc" \/ (4 mu_"gc")$. The common transversion rate
$mu_"gc" = 10^(-8)$ cancels in log differences. A single-site GC
preference cannot favour either allele in these pairs. Linkage to
W/S differences could affect their diversity, so these estimates
may themselves reflect biased transmission.

Using one row per pair on the VGP Phase 1 tree, we relate the
excess of G or C in the query relative to its partner to the
difference in their estimated log effective sizes.

$ "asym" = (n_"GCinc" - n_"GCdec") \/ (n_"GCinc" + n_"GCdec"), quad
Delta log_(10) N_e = log_(10) N_e^("query") - log_(10) N_e^("outgroup"). $

The pooled phylogenetic slope is $+0.0543$ per decade of difference
in $N_e$ ($p = 3.65 times 10^(-9)$, 325 contrasts from 326 pairs).
Retaining both orientations (two rows for each reciprocal pair), with
errors clustered by pair, gives $+0.036$ ($p = 0.0018$). Mean
$Delta log_(10) N_e$ is 0.000 for reciprocal rows and $+0.046$ for
non-reciprocal (single-orientation) rows.

Only fishes have slopes distinguishable from zero in both analyses
($+0.0745$, $p = 0.002$ and $+0.050$, $p = 0.044$). In birds only
the phylogenetic slope is distinguishable from zero ($+0.0498$,
$p = 0.001$), and in mammals only the clustered slope is
($+0.036$, $p = 0.022$). These exploratory comparisons also depend
on alignment choice. The divergence counts predate the alignment
correction used for the core analysis.

A contamination calculation (`analysis/contamination_check.R`)
estimates a median polymorphism contribution of 4% of observed
asymmetry (maximum 6.7%) under its assumptions. Directly masking
polymorphic sites would provide a stronger check.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig07_conversion.pdf", width: 100%),
  caption: [Pairwise GC asymmetry against the difference in $log_(10) N_e$ between the
  paired species for 326 eligible pairs. The dashed line marks zero.
  The solid line and shaded 95% band describe ordinary regression on
  the plotted points. The phylogenetic slope reported in the text
  uses 325 independent contrasts.],
) <fig_gbgc_ne>

== Within-genome recombination gradients

Do regions with more recombination carry more variation within the
same chromosome? We matched recombination maps to assemblies for
three species. We used population LDhelmet maps for zebra finch
(_Taeniopygia guttata_,
#link("https://doi.org/10.1126/science.aad0843")[Singhal et al. 2015]),
a dense linkage map for three-spined stickleback (_Gasterosteus aculeatus_,
#link("https://doi.org/10.1038/s41437-022-00585-3")[Kivikoski et al. 2022])
and pedigree maps for chicken (_Gallus gallus_,
#link("https://doi.org/10.1186/1471-2156-11-11")[Elferink et al. 2010]).
We used whole-genome alignments to match map and assembly coordinates.
The stickleback map already used the assembly of
#link("https://doi.org/10.1093/jhered/esx058")[Peichel et al. 2017].

A 3 Mb window contains about 1--3 Mb of one-to-one alignment.
Smaller windows contain fewer informative sites, while larger
windows leave few observations per chromosome in small genomes.
After excluding CpG-rich windows we compared recombination with
GC-changing and GC-conserving diversity, $pi_"ch"$ and $pi_"co"$,
and their ratio on the corrected SweepGA alignments. We first pooled windows, then centred values within
chromosomes and finally adjusted the centred values for GC content
(`analysis_recomb/swdef/` and `analysis/f6b_within_genome_triad.R`).

In the zebra finch, within-chromosome correlations with
recombination after GC adjustment were $+0.3022$ for GC-changing and
$+0.3029$ for GC-conserving diversity ($p=2.3 times 10^(-7)$ and
$1.3 times 10^(-7)$). Both classes also showed positive pooled
correlations in chicken ($+0.34$ and $+0.28$), which weakened within
chromosomes ($+0.12$ and $+0.05$). In stickleback, within-chromosome
evidence was weak ($+0.21$, $p=0.06$ for GC-changing diversity).
These patterns are compatible with relief of linked selection.

In the finch, the pooled correlation between recombination and
the class ratio changes from $-0.20$ to $+0.002$ after adjustment
for GC content ($p=0.97$ for the adjusted value). Within chromosomes,
the adjusted correlations are $-0.229$ with 3 Mb windows
($p=4.3 times 10^(-4)$) and $-0.360$ with 6 Mb windows
($p=1.3 times 10^(-4)$). At 6 Mb the association
is weak in stickleback ($-0.123$, $p=0.48$) and chicken ($+0.043$,
$p=0.66$). These correlations do not identify which alleles were
transmitted.

== Reference observations in yeast and insects

#choose-ref(mode, <fig_anchor_supp>, [Figure S16], [Figure S16]) compares diversity measures across lineages. In 21 triploid
yeast isolates from a 235-haplotype panel, pairwise alignments within
individuals gave heterozygosity from $2 times 10^(-4)$ to
$3.2 times 10^(-3)$ (median $1.4 times 10^(-3)$). A single
_Anopheles coluzzii_ primary/alternate pair gave 0.0128, compared
with a published population estimate of 0.017. Published dipteran
estimates range from 0.001 to 0.033. Differences in sampling, ploidy
and genomic compartment limit these comparisons. Assigning a lineage
to a conversion regime would also require comparable estimates of
coverage, conditional bias and mutation per generation.

== What else could explain the association with census size?

We measure heterozygosity within an individual and compare it
across taxa. Several processes could make both components of
heterozygosity rise slowly with abundance.

- *Weak genetic draft.* Even sparse selective sweeps can make
  heterozygosity rise more slowly than population size
  (#link("https://doi.org/10.1101/2023.07.19.549703")[Achaz & Schertzer 2023]).

- *Reproductive skew and population structure.* When a few individuals
  leave most of the offspring, $N_e$ may be much smaller than $N_c$.
  Subdivision can also affect the time to common ancestry for both
  classes of variant.

- *Census uncertainty.* We varied the toad estimate and repeated
  the fit without the toad and lanternfish (@tab_flagship_sensitivity).
  This leaves uncertainty in the other census estimates unmodelled.

- *Alignment and sampling.* The divergence counts use earlier alignments.
  #choose-ref(mode, <fig_s8>, [Figure S8], [Figure S8]) shows the association of retained coverage with whole-alignment
  heterozygosity. If divergent sequence is preferentially lost, we may
  underestimate diversity in the most variable genomes. Inbreeding and population structure
  can also change the relationship between one individual's
  heterozygosity and population diversity.

- *Alignment quality.* We chose density and spectrum cut-offs for
  each species in 1 Mb windows. The results are similar with 100 kb
  windows. Both collapsed haplotigs and old polymorphisms maintained
  by balancing selection can give unusual spectra. Local k-mer
  coverage could help distinguish these explanations.

- *CpG sites.* Polymorphism counts include CpG transitions, whereas
  divergence asymmetry excludes CpGs and the composition nulls use
  CpG-excluded approximations. This affects comparisons of the
  fitted GC-changing upper scale (the asymptote) with the calculated
  bound.

- *Effective coverage.* With $mu=10^(-8)$ the upper GC-changing
  reference implies $u delta approx 7.9 times 10^(-7)$, about 1.78-fold
  below the central $u delta$ of $1.40 times 10^(-6)$. The corresponding
  heterozygosity scale of 0.0127 falls inside the wider sensitivity
  range $[0.004,0.018]$.
  The central coverage and bias estimates put the predicted W/S transition
  near $N_e = 1.8 times 10^5$.
  Some species with high GC-changing diversity have much lower
  estimates of effective size based on GC-conserving diversity.
  Undetected conversions would increase $u$ and lower the predicted
  bound, widening the gap between the central value and the maximum.

- *Mutation spectrum.* The ratio of GC-changing to GC-conserving
  differences in mammals rises with census size ($+0.014$ per
  decade). A direct GC bias predicts the opposite direction. One
  possible explanation is that the spectrum of new mutations changes
  with effective size as repair evolves under the drift-barrier
  hypothesis. The survey measures standing variation.

- *Pairwise divergence.* Across 326 species pairs, GC asymmetry
  rises with the difference in estimated log effective size (325
  phylogenetic contrasts, slope $+0.054$, $p = 3.65 times 10^(-9)$).
  Clustering errors by pair gives $+0.036$ ($p = 0.0018$). Only
  fishes have slopes distinguishable from zero under both analyses.
  Each observation compares two species and cannot assign a change
  to either lineage alone.

Of 618,192 single-base de novo substitutions in the Icelandic release,
520,763 (84.24%) changed GC class. Excluding the CpG-to-TpG category gave
407,157 of 504,586 (80.69%). These human mutation fractions illustrate the
sensitivity to sequence context. The expected fraction of standing
diversity also depends on population history and on which sites are
compared.

== How do human conversion rates compare with the survey?

Halldorsson et al. (2016) report 7.0 SNP noncrossover conversions
per megabase per generation from 3,176 converted SNP markers (marker
observations, not tracts), equivalent to $7.0 times 10^(-6)$ per base
per generation. Narasimhan et al. (2017)
estimate $8.75 times 10^(-6)$ from autozygous segments in the exomes
of 3,222 individuals. The two studies identify events differently
and use different denominators.

The G or C allele is transmitted in 67.6--68% of converted SNP
markers (Williams et al. 2015, 95% CI 58--78%, and Halldorsson et al.
2016); a tract can contribute more than one converted marker.
Subtracting one half gives the marker-level excess
$delta = 0.176$--$0.18$; their product is the per-marker excess used
below. A tract-event coverage and event-level bias would require event
counts and marker weights. The midpoints
of the coverage and bias ranges give
$u delta approx 7.875 times 10^(-6) times 0.178 approx 1.40 times 10^(-6)$.
At the reference mutation rate $mu_(S arrow W) = 10^(-8)$, the
resulting bound on expected W/S heterozygosity is

$ mu_(S arrow W) \/ (u delta) approx 0.0071 quad [0.004, 0.018], $

The bracket gives a sensitivity range. It combines $u = 7.0$--$8.75
times 10^(-6)$ and $delta = 0.08$--$0.28$ from the 58--78% transmission
confidence interval at the same reference mutation rate. Using only the point
estimates gives $0.00635$--$0.00812$. With a GC-to-AT mutation
rate of approximately 0.6 times $1.2$--$1.45 times 10^(-8)$ per
site per generation, the central coverage and bias estimates instead
give a bound of 0.51--0.62%. The pre-declared scenario range
$[0.0007, 0.27]$ is a separate sensitivity test.

The measured GC-changing component and the predicted W/S bound can
be compared directly. To relate that bound to *total* diversity we
would need to know the GC-changing share of diversity. At the median
share for species with census estimates ($f_(c h) = 0.835$), the
central value would correspond to total diversity of
$0.0071 \/ 0.835 approx 0.0085$. The wider range would become
$[0.0048, 0.0216]$, which includes the historical reference $L=0.0165$.
This rescaling assumes a fixed share for illustration.

The primary survey (463 entries) has median single-nucleotide
heterozygosity 0.00494 (`pi_snv` in `analysis_dataset_primary_swdef.tsv`).
For the aligned core, median heterozygosity is 0.00449 among the 109
taxa with $N_c >= 10^7$ and 0.00527 among the 82 of those that pass screening
(`pi_total` in `figure_data_species.tsv`). All three medians fall
below the rescaled central value, but none describes how much variation
the most diverse species harbour.

The largest screened GC-changing component (0.0127) falls within
the wider W/S range. Equating that maximum to the bound would give
$u delta = mu_(S arrow W) \/ pi_(c h)^"max" approx 7.9 times 10^(-7)$.
The central human $u delta$ estimate is about 1.78 times as large.
Unobserved conversions would increase the true coverage $u$ and
lower the predicted bound still further.

How much of this discrepancy could arise from estimating diversity
in one individual? In the 19-species comparison with published
population estimates, the median survey-to-published ratio is 1.37.
For the 16 wild comparisons,
the median is 1.33, with 10 of 16 ratios between 0.7 and 1.5. Dividing the maximum by
1.33 would give $0.0127 \/ 1.33 approx 0.0096$, about 1.35 times the
central value. We lack published population estimates for the species
with the highest diversity, so we do not apply this adjustment.

Other uncertainties include the mutation rate, variation in $u$
and $delta$ among species (Clessin et al. 2025) and processes
affecting both components. The 10--26% change in class ratios
described above compares core estimates with a whole-alignment
approximation that
subtracts CpG mismatches. Estimates of conversion coverage
could come from comparing local heterozygosity with detected tract
rates in UK Biobank or from multi-individual inference using identity
by descent (Browning & Browning 2025).

The central parameters give $N_e^* approx 1 \/ (4 u delta) approx
1.8 times 10^(5)$. Using 0.0127 in place of the predicted bound gives
$0.0127 \/ (4 mu) approx 3.2 times 10^(5)$. _Mantella_ illustrates
the uncertainty. Its effective size inferred from GC-conserving
diversity is about $8 times 10^4$, four times smaller than the latter
estimate, yet it has high GC-changing diversity. This GC-conserving
proxy may underestimate its effective size, or a process affecting both
components may contribute to the pattern.

(Lean formalisations:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/ObservableFraction.lean")[`ObservableFraction.lean`],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/Bounds.lean")[`Bounds.lean`].)

== Diversity at GC-changing and GC-conserving sites <sec-component-slopes>

For each taxon we divide A/T and C/G differences by all aligned
core sites to measure GC-conserving diversity. The remaining
single-base differences divided by the same denominator give
GC-changing diversity. We fitted separate log–log regressions for
each percentile of each component and their sum across 256 taxa
with $N_c >= 10^4$ (@tab_component_slopes).

At $N_c >= 10^7$ (109 entries) the 99th-percentile slopes are 0.095
(total), 0.115 (GC-changing) and 0.036 (GC-conserving). In the full
$N_c >= 10^4$ sample, the GC-conserving 99th-percentile slope was
0.0176 after screening (181 entries). For 255 matched entries it was
0.0178 on the primary core definition and 0.0165 on the alternate one. The leave-one-out range for the 256
primary entries was 0.0090--0.0306. These regressions omit phylogenetic
covariance and are sensitive to the census range and to single entries.
See `analysis/edge_sensitivity.py` and its `component_slopes.tsv` and
`component_conserving_loo.tsv` outputs.

A bound on GC-changing diversity would imply a bound on total
heterozygosity if the GC-changing share $f = pi_(c h)\/pi_"total"$
always exceeded some $f_0 > 0$. In the 18 taxa with total core
heterozygosity of at least 1%, the median share is 0.799 (range
0.728--0.858). Dividing the fitted GC-changing asymptote of 1.2176%
by 0.799 gives 1.524%, close to the total fit of 1.4973%. Both
fits use the same genomes and a sample median cannot establish
a lower bound on the share.

_Spea_ and _Electrona_, selected for high total diversity, also
have the two largest GC-conserving components among the 275 census
taxa (0.3768% and 0.3788% on the primary alignment, 0.3834% and
0.3610% on the alternate alignment).

== Upper-quantile fit details

The single-site interpolation $4 N_e mu \/ (1 + 4 N_e u delta)$
approaches $mu \/ (u delta)$ for large effective populations. The
fit to total core heterozygosity in #choose-ref(mode, <fig_pi_vs_nc_cap>, [Figure 1], [Figure 1]) uses the same shape
with estimated census size on the horizontal axis. It includes
GC-conserving differences, to which the single-site bound does not
apply. We set $mu = 10^(-8)$ throughout.

For total core heterozygosity (#choose-ref(mode, <fig_pi_vs_nc_cap>, [main Fig. 1], [Figure 1])) each entry receives weight
proportional to $log_(10) N_c$. The effective sample size under these
weights is 257 of 275. The fitted total-core asymptote is $A=0.01497$ (1.497%), about 9%
below the historical reference $L=0.0165$. At the median percentile the same
functional form gives $A=0.0037$ (#choose-ref(mode, <tab_quantile_sweep>, [Table S1], [Table S1])).

Fitting the same curve to the GC-changing component gives an asymptote
of 0.0122, equivalent to $u delta = 8.2 times 10^(-7)$ (#choose-ref(mode, <sec-methods>, [Methods], [Methods]),
#choose-ref(mode, <fig_single_site_diagnostics>, [Supplementary Fig. S18], [Figure S18]) and #choose-ref(mode, <fig_single_site_cap>, [main Fig. 3], [Figure 3])). Dividing 0.0122 by the median
GC-changing share of 0.835 gives 0.0146, close to the separately fitted
total of 0.01497. Both numbers use the same genomes and the share
varies. Agreement cannot establish a limit on total heterozygosity.

The GC-changing fit and observed maximum are about 1.7--1.8 times
the central single-site calculation (0.0071). Both lie within the
wider sensitivity interval of 0.004--0.018. The largest screened
observation, the one-sided fit at high census sizes and the quantile
fit give $u delta$ values of $7.9$, $8.2$ and $8.2$ times $10^(-7)$,
respectively. All three use overlapping observations.

== Census-axis substitution details

For this check we set $N_e = N_c$ and ask whether a single W/S
(GC-changing) curve can lie above every observation. Even the neutral line $4 N_c mu$
falls below the GC-changing component in 33 species (20 screened).
Any positive $u delta$ lowers the curve further. Current abundance
can be a poor guide to the time to common ancestry, particularly
after changes in abundance or in structured populations. Highly
variable reproductive success can also make effective size much
smaller than census size in very abundant species.

For the 109 taxa with $N_c >= 10^7$ and the 82 screened taxa in this
group, _Peromyscus maniculatus_ sets the largest compatible value
$u delta = 8.23 times 10^(-7)$. The fitted asymptote of 0.01215 is
1.71 times the central value of 0.0071. The GC-changing share differs
even between _Electrona_ (0.747) and _Peromyscus_ (0.839). Therefore
dividing the fitted value by one common fraction cannot bound each
species' total heterozygosity. The historical reference $L=0.0165$
is the screened maximum plus a margin.

When both $mu$ and $u delta$ are free, the fitted values are hundreds of
times the molecular estimates. Similar fits can arise from very different
assumptions about the rates (#choose-ref(mode, <sec-methods>, [Methods], [Methods]) and #if mode == "combined" [#link(<fig_s12>)[Figure S12]--#link(<fig_s13>)[Figure S13]] else [Supplementary Figs. S12--S13]).

== How do individual and population estimates compare?

The survey includes 527 assembly pairs with 515 labels (503 named
vertebrates, 11 named non-vertebrates and one unclassified entry).
For 523 pairs the exact one-to-one filter gave estimates in both
directions. The median relative difference was 2.92% (#choose-ref(mode, <fig_s7>, [Figure S7], [Figure S7]))
and median target coverage was 69.7%. By contrast, the core census
analysis used the separate SweepGA alignment set.

Screening removed one comparison unsuitable for estimating
heterozygosity and set aside 52 named labels because of possible
segmental duplication, uncertain specimen identity in divergent
pairs or disagreement between alignment directions. Of 463 primary
rows, 462 have names and one is unclassified. Five named entries
are non-vertebrates (four ascidiaceans and one asteroid). Six other
non-vertebrates are in the set-aside sample. The original taxon
assignments are retained. Divergent haplotigs can pass this screen,
so we also compare sequence compartments.

For 19 species with published population estimates the median
ratio of survey to published diversity is 1.37. In the 16 wild
comparisons the median is 1.33 and 10 ratios are between 0.7 and
1.5. The three captive or domestic comparisons give 2.30 in zebra
finch, 1.97 in zebrafish and 1.11 in chicken. A wild-caught
individual may be compared with a laboratory or bottlenecked
population. Given this roughly twofold uncertainty we report the
observed values without adjustment.

== Mixed-estimator and core estimates of diversity

The earlier mixed survey estimator gives a phylogenetically adjusted
log–log slope of $+0.097$ for diversity against census size
($p = 3.2 times 10^(-16)$, $n = 275$); it uses core values for flagged
entries, whole-alignment values for other entries with compartments,
and retained earlier estimates for four. The corresponding core
analysis on the 192 screened taxa gives $+0.130$ (@tab_pgls). The two
analyses use different sample sizes, estimators and site sets. In the
earlier analysis the slopes are $+0.094$ in birds, $+0.108$ in mammals
and $+0.085$ in ray-finned fishes ($n = 31$). In that analysis, diversity
declines with body mass in the pooled sample ($-0.046$, $p = 4 times
10^(-9)$) and in fishes ($-0.066$).

Using dated class trees (Upham et al. 2019, McTavish et al. 2025,
Rabosky et al. 2018) and screened survey values gives positive census
slopes in birds ($+0.095$, $p = 2 times 10^(-10)$), mammals ($+0.060$,
$p = 0.029$) and fishes ($+0.082$, $p = 1.1 times 10^(-4)$, $n = 30$).
All of these slopes are below one, the value expected if effective size
were proportional to census size and the low-diversity approximation
held with a common mutation rate.

In the core analysis, 23 of 275 taxa (8.4%, or 10.4% by weight)
exceed the central W/S value of 0.0071. The largest GC-changing
component, 0.012659 in _Spea bombifrons_, is about 1.78 times this
value. Only _Spea_ exceeds the 0.012155 asymptote obtained by requiring
the curve to cover all observations at $N_c >= 10^7$. Both values fall
within the wider sensitivity interval of 0.004--0.018 (#choose-ref(mode, <fig_single_site_diagnostics>, [Supplementary Fig. S18], [Figure S18])).

== Differences among vertebrate groups

The ratio of GC-changing to GC-conserving diversity rises with census
size in mammals ($+0.014$ per decade, $p=0.035$), falls in fishes
($-0.007$, $p=0.039$) and shows no clear trend in birds ($p=0.31$).
A direct GC preference predicts a decrease with census size. Changes in
the mutation spectrum as repair evolves could contribute to the mammalian
pattern. The estimated slopes of GC asymmetry in substitutions are
positive in all three groups.

Across 89 species spanning eleven orders of magnitude in census
size, genome-wide GC content ranges from 0.386 to 0.457. The pooled
phylogenetic slope of GC content against census size is $+0.0008$
($p=0.075$) and the mammalian slope is $+0.0009$ ($p=0.033$). We
detect no association in birds.
These estimates offer little evidence that shifts in overall GC
content account for the differences among groups.

== Alignment-set sensitivity of the upper-quantile fits

We held the set of 274 species with census estimates and both
alignments (legacy and current PAFs) fixed. For each alignment set,
we classified windows and refitted the curve to the resulting core
estimates. The current PAFs also supply the masks for the tract
analysis (`analysis/alignment_sensitivity.R`).

#figure(
  table(
    columns: (auto, auto, auto),
    align: center,
    table.header([*quantity*], [*legacy alignments*], [*current PAFs*]),
    [species], [274], [274],
    [total-$pi$ asymptote], [0.014966], [0.014804],
    [W/S asymptote], [0.012155], [0.012541],
    [highest total $pi$], [0.016427], [0.016895],
    [highest W/S $pi$], [0.012659], [0.013061],
  ),
  caption: [Alignment-set sensitivity of the upper-quantile fits on the
  274 shared census-bearing species. The total asymptote moves by 1.1%
  relative and the W/S asymptote by 3.2%; the maximum observed total value
  (in both sets, _Spea bombifrons_) moves above the historical reference
  $L = 0.0165$. The W/S fit on all 275 legacy species, without the
  common-species restriction, is $0.012176$ (`ceiling_quantile_fit.tsv`).
  `analysis/alignment_sensitivity.R`;
  `results/vgp500/v1/swdef_audit/alignment_sensitivity.tsv`.],
) <tab_alignment_sensitivity>

== Sensitivity of the estimated slopes

Each of the percentile columns below reports how one percentile of
total core heterozygosity changes with census size. We fitted
separate log–log regressions with equal weights, free slopes and no
phylogenetic correction. We use $N_c >= 10^4$ except in the last row
($N_c >= 10^7$).
Omitting either _Spea bombifrons_ or _Tachyglossus aculeatus_
changes the 99th-percentile slope from 0.0033 to 0.0429. The
high-census sample contains too few species to estimate that
percentile precisely.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    align: center,
    table.header([*sample*], [*n*], [*median*], [*q90*], [*q95*], [*q97.5*], [*q99*]),
    [all], [256], [0.117], [0.054], [0.039], [0.031], [0.003],
    [screened], [181], [0.122], [0.044], [0.029], [0.019], [0.003],
    [matched, legacy], [255], [0.115], [0.054], [0.039], [0.031], [0.003],
    [matched, current], [255], [0.111], [0.058], [0.042], [0.026], [0.009],
    [$N_c >= 10^7$], [109], [0.104], [0.042], [0.035], [0.023], [0.095],
  ),
  caption: [Equal-weight conditional-quantile slopes of log10 core $pi$ on
  log10 census size. The 99th-percentile leave-one-out range is
  $0.0018$--$0.0429$. `analysis/edge_sensitivity.py`;
  `results/vgp500/v1/swdef_audit/edge_sensitivity/quantile_slopes.tsv`.],
) <tab_edge_slopes>

Two assemblies labelled _Canis lupus_ share a census estimate
but have different full labels and tree tips. We keep named
subspecies separate and omit only one full label at a time.

For _Spea_ (the toad) we use the midpoint (550,000) of NatureServe's
100,000--1,000,000 category. The NatureServe account allows totals
above one million. For _Electrona_ (the lanternfish) we use a Southern
Ocean model estimate of 8.83 trillion (95% CI 6.46--12.32 trillion,
Yang et al. 2026, Table 2). We varied the toad estimate and repeated
the analysis without either species.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    table.header([*scenario*], [*Spea $N_c$*], [*$n$ for $A$*], [*$n$ for q99*], [*asymptote $A$*], [*q99 slope*]),
    [category low], [100,000], [275], [256], [0.01497], [0.0033],
    [reported midpoint], [550,000], [275], [256], [0.01497], [0.0033],
    [category high], [1,000,000], [275], [256], [0.01497], [0.0429],
    [toad and fish omitted], [—], [273], [254], [0.01450], [0.0429],
  ),
  caption: [Varying the toad census estimate or omitting the toad
  and lanternfish. $A$ is the fitted asymptote of total core
  heterozygosity and q99 is the freely fitted log–log slope at
  $N_c >= 10^4$. One million is a scenario, not a population cap.
  `analysis/edge_sensitivity.py` and
  `edge_sensitivity/flagship_census_sensitivity.tsv`.],
) <tab_flagship_sensitivity>

Omitting one taxon at a time gives fitted asymptotes from 0.014496
to 0.014966. Removing _Electrona_ alone or both of these taxa gives
0.014496. Removing _Spea_ alone leaves the asymptote unchanged. The
freely fitted 99th-percentile slope ranges from 0.0018 to 0.0429 and
reaches 0.0429 when the toad estimate is one million. These ranges
reflect the omissions tested. They exclude uncertainty in the
lanternfish model and in the other census estimates.

A binned check groups entries into half-decade bins of census size,
keeps bins with at least four entries, and fits log10 $pi$ on log10
census size across the bins. On the survey SNV estimates there are 14
eligible bins (270 entries). Of
these entries, 81 use core values, 185 use whole-alignment values and
four retain original estimates. The slopes are 0.0655 for the 90th
percentile and 0.0391 for the maximum. On screened core values strictly
above $10^4$ there are ten eligible bins (167 entries), giving 0.0871
and 0.0094, respectively. Both the sample and the diversity measure
change between comparisons.

The proxy $N_(e,c o) = pi_(c o) \/ (4 mu_(c o))$ increases fivefold
when $mu_(c o)$ drops from $10^(-8)$ to $2 times 10^(-9)$. At the
first rate no screened species reaches either predicted transition in
W/S heterozygosity ($1.78 times 10^5$ at the human $u delta$, $3.05
times 10^5$ at the W/S fit). At the second rate, 30 and nine entries
reach the respective thresholds and the maximum $N_(e,c o)$ is
473,459. The rescaling leaves log–log
slopes unchanged. Neither rate is independently calibrated here.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, right, right, right, right),
    table.header([*$mu_(c o)$*], [*$u delta$*], [*crossover*], [*at or above*], [*max $N_(e,c o)$*]),
    [$10^(-8)$], [$1.40 times 10^(-6)$], [$1.78 times 10^5$], [0], [94,692],
    [$10^(-8)$], [$8.20 times 10^(-7)$], [$3.05 times 10^5$], [0], [94,692],
    [$2 times 10^(-9)$], [$1.40 times 10^(-6)$], [$1.78 times 10^5$], [30], [473,459],
    [$2 times 10^(-9)$], [$8.20 times 10^(-7)$], [$3.05 times 10^5$], [9], [473,459],
  ),
  caption: [How many entries reach the predicted transition in
  W/S heterozygosity? We recompute the largest inferred effective
  size, $pi_(c o) \/ (4mu_(c o))$, at each assumed mutation rate.
  `analysis/edge_sensitivity.py`;
  `results/vgp500/v1/swdef_audit/edge_sensitivity/crossover_sensitivity.tsv`.],
) <tab_crossover_sensitivity>

#pagebreak(weak: true)
#appendix-title(mode, "D", [Extended methods], [Supplementary methods], <appendix-d>)


== Alignment source and direction accounting

The producer inventory (`docs/upstream-alignment-record/pairs.tsv`)
lists 528 pairs for 516 main assemblies. Of these assemblies, 506
had one alternate, eight had two and two had three. The upstream
selection required a shared binomial, an alternate pseudohaplotype or
haplotype marker and no conflicting ToLIDs. The alignments used
FastGA revision `5671357`. The `cg:Z:` tag records the CIGAR.
The original and repeat SweepGA outputs contain `ch:Z:` and `st:Z:` tags,
so we distinguish the runs by their processing records.

To check whether pair assignment affects the estimates, we
restricted the fits to taxa with one assembly pair and matching
ToLIDs in both assembly names. Of 275 census entries, 251 remain,
including _Spea_ and _Electrona_. The fitted asymptote remains
0.01497. Median and 99th-percentile log–log slopes of core heterozygosity
on census size are 0.117 and 0.003 for $N_c >= 10^4$ ($n=233$)
and 0.104 and 0.095 for $N_c >= 10^7$ ($n=100$). In the restricted haplotype-labelled sample, 105 of 117
entries show positive reinforcement (all callable sites under the
human mixture, median 0.00878 weighted GC bases per focal site,
`analysis/check_pairing_sensitivity.py`).

#figure(
  table(
    columns: (1.25fr, 1.35fr, 1.85fr, .98fr),
    align: (left, left, left, left),
    table.header([*Files*], [*Program*], [*Settings*], [*Use*]),
    [Raw PAFs], [FastGA `5671357`], [`-pafx`, no soft-mask], [Both],
    [Producer filter], [SweepGA 0.1.1], [1:1, jump 70k, overlap 0.2206, distance 50k], [Unused],
    [Original filter], [SweepGA `018e4ce`], [1:1, otherwise defaults], [Census],
    [Repeat filter], [SweepGA `59ecb30`], [1:1, otherwise defaults], [Check],
    [Exact filter], [Greedy filter], [Disjoint on both axes], [Tracts],
  ),
  caption: [The census and tract analyses start from the same raw alignments.
  The producer used a separate SweepGA 0.1.1 build with explicit
  scaffolding thresholds. Its exact commit was not recorded. In the
  census analysis the original filtering run and its repeat with
  SweepGA 0.2.0 (`59ecb30`) produced identical record counts and
  content hashes for all 1,053 directions after sorting and
  normalising chain identifiers (`sweepga_v020_reproduction.tsv`).
  The exact filter (`enforce_exact_paf_multiplicity`) ranks records
  by alignment identity times the natural logarithm of one plus block
  length. See `docs/alignment-provenance.md` for run details.],
) <tab_alignment_representations>

#figure(
  table(
    columns: (1.5fr, .55fr, .88fr, 2fr),
    align: (left, right, right, left),
    table.header([*Stage*], [*Pairs*], [*Directions*], [*Note*]),
    [Producer inventory], [528], [1,056], [Both directions for every pair],
    [Study input], [527], [1,053], [One pair and one direction absent],
    [Tract analysis], [527], [1,050], [Three unreadable files],
    [Census windows], [523], [1,045], [Four pairs lack windows],
  ),
  caption: [The tract and census rows describe parallel analyses of
  the same 1,053 input directions.],
) <tab_direction_accounting>

The producer's `all_raw` collection lists both directions for
_Pristiophorus japonicus_ and both for _Pan paniscus_. Our `raw`
inventory lacks both directions for the former and one for the
latter. Synchronisation or job failures could account for the
omissions. We cannot reconcile an earlier count of 1,058
synchronised files with the study manifest.

For the tract analysis, a checksum error in one _Camelus dromedarius_
file and truncated gzip streams for _Saccopteryx leptura_ and
_Patagioenas fasciata_ prevented reading one direction each. Separately,
the legacy census lacked both window files for each of four birds
(@tab_sample_accounting). The logs give no reason for these omissions.

== Sample accounting

Counts here refer to the labels used at analysis time. The producer
inventory subsequently identified the sole `?` label in
`pi_per_pair_qc.tsv` as _Callospermophilus lateralis_
(`GCA_048772815.1` and `GCA_048772825.1`). We retain the original
group assignments in statistical summaries.
The primary analysis includes 463 rows (457 named vertebrates, five
named non-vertebrates and the unclassified entry). We set aside
the remaining 52 labels (46 vertebrates and six non-vertebrates).
The original
compartment table covers 511 labels (499 named vertebrates, 11 named
non-vertebrates and one initially unclassified entry). The primary
figure table includes 458 named species (453 vertebrates and five
non-vertebrates). We use full labels, keeping named subspecies
and the two wolf assemblies separate.

#figure(
  table(
    columns: (auto, auto),
    align: (left, right),
    table.header([*quantity*], [*count*]),
    [assembly pairs], [527],
    [pair-derived labels], [515],
    [named vertebrate labels], [503],
    [named non-vertebrate labels], [11],
    [originally unclassified labels], [1],
    [primary-table rows], [463],
    [named labels outside the primary table], [52],
    [primary named vertebrate rows], [457],
    [primary named non-vertebrate rows], [5],
    [primary rows with a census estimate], [279],
    [legacy compartment estimates], [511],
    [primary rows with legacy compartments], [458],
    [census-bearing core observations], [275],
    [screened census-bearing core observations], [192],
  ),
  caption: [Counts of assembly pairs, species labels and core
  measurements. The original compartment table lacks four species
  with census estimates, _Anas acuta_, _Larus fuscus_, _Larus
  michahellis_ and _Phalacrocorax carbo_. The analysis with new
  alignment masks recovers all four. We retain the original taxon
  assignments and the original table for the main comparison.],
) <tab_sample_accounting>

== Fits to Buffalo’s compilation

We used Buffalo's (2021) dataset of 172 metazoan taxa. Census sizes
come from body mass and range, and diversity from Leffler et al.
(2012), Corbett-Detig et al. (2015) and Romiguier et al. (2014).
We compared a log–log power law, a saturating two-segment model
and a Michaelis--Menten curve by AIC. We retained the original
class-fixed slopes and bootstrap intervals. For the map-length
comparison we first removed the association with census size
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/extend_buffalo.py")[analysis/extend\_buffalo.py]).

== Power-law $N_e$–$N_c$ scaling fit

To allow effective size to vary nonlinearly with abundance, we
substitute $N_e = a N_c^b$ into the curve for W/S heterozygosity.

$ pi_(c h)(N_c) = A (N_c \/ K)^b \/ (1 + (N_c \/ K)^b), quad
 A = mu \/ (u delta), quad K^b = 1 \/ (4 u delta a), $

with $mu = 10^(-8)$. For each $K$ and $b$ we found the smallest
$A$ that keeps the curve at or above every observation. We then
minimised the mean gap on the log scale. The free fit gives
$b = 2.276$, $A = 0.01269$ ($u delta = 7.9 times 10^(-7)$),
$K = 1.08 times 10^(3)$ and $a = 0.0393$. This implies effective
sizes of $1.8 times 10^(12)$ at one million individuals and
$8.0 times 10^(25)$ at $N_c = 10^(12)$.

Fixing $b = 1$ requires $N_e = 2{,}479 N_c$. Using the fixed sensitivity value $b = 0.087$ from the regression of
diversity-derived $N_e$ on $N_c$ drives $K$ to its lower boundary.
The curve then becomes nearly flat and the data cannot determine
the normalisation. A few observations at small census sizes impose
the tightest constraints. The script and parameter table are
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/central_gbgc_scaling_fit.py")[analysis/central_gbgc_scaling_fit.py],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/central_gbgc_scaling_fit.tsv")[central_gbgc_scaling_fit.tsv].

== Measuring pairwise GC asymmetry

We estimate effective size from the number of A/T and C/G differences
per aligned site, $N_e = pi_"gc" \/ (4 mu_"gc")$. Here $pi_"gc"$
denotes GC-conserving diversity, written $pi_(c o)$ in the main text.
The assumed rate $mu_"gc" = 10^(-8)$ cancels from the log-scale slopes.
We also tried fitting PSMC to this class of differences in 5 Mb windows.
Over half the fits failed to converge and estimates within one species
spanned four orders of magnitude. The sparse data appear insufficient
to resolve variation among windows, so we use the simpler estimate.

We measure the excess of G or C in each query relative to one
extant relative, excluding CpGs. The comparison cannot assign
changes to a terminal branch. We therefore use one row per pair
in a phylogenetic regression on the VGP Phase 1 tree. The predictor
is $Delta log_(10) N_e = log_(10) N_e^("query") - log_(10) N_e^("outgroup")$.
A second fit retains both orientations of each pair and clusters
errors by pair. The mean $Delta log_(10) N_e$ is 0.000 for reciprocal
rows and $+0.046$ for non-reciprocal rows.

For exploratory group fits of the same relationship, we pool ray-finned,
cartilaginous and jawless fishes, group Reptilia, Squamata and
Testudines together and retain mammals, birds and amphibians separately. The inputs are
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/ne_gccons_swdef.tsv")[results/vgp500/v1/ne_gccons_swdef.tsv],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/divergence_v2.tsv")[results/vgp500/v1/divergence_v2.tsv];
analysis scripts: #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/pairwise_asym_pgls.R")[analysis/pairwise_asym_pgls.R],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/fig04_remaining.R")[analysis/fig04_remaining.R].

== Yeast and dipteran comparisons

For each of 21 triploid yeast isolates,
we extracted the phased sequences and aligned all three pairs.
We applied the same procedure to an _Anopheles coluzzii_ primary
and alternate assembly pair from ENA/NCBI. We compiled published
dipteran diversity, mutation rates, conversion rates and transmission
bias with citations for individual values. The tables are in
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1")[results/vgp500/v1].

== Current-PAF compartment masks <sec-current-paf-masks>

The census analysis used windows from `pairs_swdef`
(`two_compartment_1mb.tsv`). Those windows do not cover every
contig in the exact one-to-one alignments used for tract spacing.
We therefore recomputed 1 Mb windows for the latter
(`analysis/run_tract_windows.sh`) and classified them with the same
rule (`analysis/core_mask.py`). Both the focal site and its
neighbours must pass the resulting mask.

On the original windows the classifier reproduces all 14 compartment
metrics for 511 species to within $1.3 times 10^(-13)$ relative error
(`results/vgp500/v1/swdef_audit/core_mask_validation.txt`).
Across the 510 species shared by the census and tract alignment sets,
rank correlations are 0.90 for core fraction, 0.91 for the fraction
labelled `junk` and 0.96 for core heterozygosity. Median absolute
differences are 0.023, 0.009 and 0.00031, respectively
(`core_mask_current_vs_legacy.tsv`).

The two directions can cover different sequence, so we calculate
each mask separately. The median absolute difference between
directions in the probability of reaching a W/S neighbour is 0.005
for all sites and 0.013 for the core. The largest core difference
is 0.69. We pool directions by core-site counts and repeat the
current-versus-legacy comparison for all sites and the screened census
subset. One of
515 entries has no classifiable core windows under these masks,
leaving 514 for the core tract analysis.

== Mixed-estimator and whole-alignment regression sensitivity

Across the 275 census taxa, the legacy mixed survey estimator gives a
phylogenetic log–log slope of total heterozygosity on census size of
$+0.09735$; the 192 screened core taxa give $+0.130$. The legacy fit uses
`results/vgp500/v1/dataset/analysis_dataset_swdef_legacy.tsv`
and `analysis/run_pgls_vgptree_swdef.R`.

In the screened sample the whole-alignment slopes are $+0.158$ for
GC-changing and $+0.136$ for GC-conserving diversity. At high census
sizes ($N_c > 10^7$) they are $+0.154$ and $+0.102$. We averaged the
two alignment directions for each species from
`results/vgp500/v1/variant_classes_swdef/all_swdef.tsv`
(`analysis/ws_stratified_ceiling.R`, results in
`results/vgp500/v1/pgls/ws_stratified_whole_genome.txt`).
The main-text component fits use aligned core sites in 192 screened taxa
and give slopes of $+0.131$ and $+0.125$, respectively
(`results/vgp500/v1/pgls/ws_stratified_core_results.tsv`).

== Formalisation <sec-formalisation>

The Lean 4 library has 31 modules and a root file. It depends on
Mathlib and is available at
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/lean/src/LewontinParadox")[`lean/src/LewontinParadox`].

*Expected heterozygosity.* The probabilistic input for the neutral
reference is the Kingman mean $E[T_"MRCA"] = 2 N_e$.
In `StationaryMean.lean` the stated conditional mean update on a
finite state space and stationarity of the mean imply
$E[2f(1-f)] <= mu_(S arrow W) \/ (u delta)$, with $f$ the W frequency.
A single generation may exceed this bound.
`AsymmetricMutation.heterozygosity_le_ceiling` gives the W/S bound
with the GC-to-AT mutation rate in the numerator. The relation
$s_"eff" = 2 u dot delta$ between genic coefficient and transmission
excess is checked in `genicCoeff_eq_double_drive`.

*Model inputs.* In `MutationSelectionDrift.lean`, `wsDiversityStrong`,
`equilibriumAT` and `s_eff` are definitions. The transition between
the neutral reference and the bound follows algebraically from them. This calculation leaves the finite-population
drift trajectory unspecified. Related modules check the algebra
of unbiased conversion, the dependence of scaled bias on $N_e$,
composition equilibrium, saturation, repeat and single-copy diversity,
mixtures of sequence classes and feedback between recombination
and homology.

*Mismatch resolution.* In `PhaseReversal.lean` the two mismatch phases
have the same stipulated resolution probability under independent
mismatch repair. For $k_W$ and $k_S$ mismatches in those phases the
expected gain is
$ E["recipient GC gain"] = (k_W - k_S)\/2 + (k_W + k_S) delta. $
Equal counts cancel the first term. An opposite-phase pair then
gives $2 delta$, and $k$ such pairs give $2k dot delta$.

*Tract choice.* `TractKernel.lean` derives the tract reach probability
`K(d) = E[(L − d)_+]/E[L]` for tract length $L$ and distance $d$.
Under a specified rule favouring the GC-richer sequence,
`TractChoice.lean` gives the conditional predictions in #choose-ref(mode, <fig_repair_cap>, [main Fig. 2C], [Figure 2C])
and compares them with independent mismatch
resolution. Demonstrating that meiotic repair follows this rule
would require evidence of preferential transmission. The calculation
does not derive a D-loop lifetime from sequence.

*Linked alleles.* In the two-locus model the expected shift in
passenger frequency is proportional to signed linkage disequilibrium
(`TwoLocus.lean`, `TractTransmission.lean`, `WrightFisherMoments.lean`
and `RandomPhase.lean`). Randomising phase at fixed allele counts
adds an extra one-generation loss of expected heterozygosity
proportional to the inverse number of gene copies. Recombination
multiplies the disequilibrium by `1 − r` per generation
(`LinkedDynamics.lean`). `LineageConcentration.lean` bounds co-ancestry
`Q_t` by a geometric series with ratio `R = (1 − 1/M)B²` for `M` gene
copies and bounded gamete-mass ratio
`B`. Whether repeated conversion can limit total heterozygosity
in natural populations depends on the persistence of these
associations and their effect on genealogies.

*Reproducibility.* `lean-toolchain` and `lake-manifest.json` fix
the Lean release and Mathlib commit. `TwoLocusCoalescence.lean`
proves the two-locus coalescence-time bound from the one-step bounds;
`ParentalBounds.lean` proves the structural inequalities for the
pair blocks, and `PassengerCM.lean` proves the resulting bound on
$1\/M+C_M$. `analysis/passenger/verify_bounds.py` remains a numerical
regression check. The reduction from the full haplotype chain to the
reversed pair process is set out above rather than formalised end to
end. Continuous
integration runs the build on each push and rejects `sorry`, `admit`
and `axiom` declarations. To reproduce the check locally, run

```sh
cd lean && ./ci.sh
```

== Tract-length sensitivity of linear exposure

#figure(
  image("results/vgp500/v1/figs/figS_exposure_length.pdf", width: 100%),
  caption: [Sensitivity of the mean squared linear response to tract
  length. For each haplotype-labelled entry we sum squared responses
  over all callable variants, divide by their count, then normalise by
  that entry's human-mixture estimate. The dotted line marks agreement
  with the human-mixture estimate. This statistic combines nucleotide
  classes and differs
  from the W/S reinforcement contrast in #choose-ref(mode, <fig_exposure_cap>, [main Figure 5D], [Figure 5D]).
  `analysis/fig05_exposure.R`.],
) <fig_length_linear>

#pagebreak(weak: true)
#appendix-title(mode, "E", [Regression tables], [Regression tables], <appendix-e>)

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: center,
    table.header([*group*], [*n*], [*log–log slope*], [*p*]),
    [screened vertebrates ($log N_c$)], [192], [$+0.130$], [$2.5 times 10^(-5)$],
    [screened vertebrates (log mass)], [329], [$-0.138$], [$3.3 times 10^(-4)$],
    [birds ($log N_c$)], [65], [$+0.172$], [$4.2 times 10^(-7)$],
    [birds (log mass)], [68], [$-0.437$], [$1.2 times 10^(-10)$],
    [mammals ($log N_c$)], [74], [$+0.177$], [$0.0097$],
    [mammals (log mass)], [86], [$-0.198$], [$0.067$],
    [ray-finned fishes ($log N_c$)], [31], [$+0.0829$], [$0.0033$],
    [ray-finned fishes (log mass)], [121], [$-0.0393$], [$0.18$],
  ),
  caption: [Regressions through the origin on the VGP Phase 1 tree
  for screened taxa. We regressed independent contrasts in log core
  heterozygosity on contrasts in log census size or log body mass.
  Rows labelled ray-finned fishes exclude elasmobranchs, chimaeras and
  jawless fishes. `analysis/pgls_census_core.R`.],
) <tab_pgls>

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: center,
    table.header([*component*], [*50th*], [*90th*], [*95th*], [*99th*]),
    [total], [0.117], [0.054], [0.039], [0.003],
    [GC-changing], [0.114], [0.066], [0.046], [0.003],
    [GC-conserving], [0.150], [0.090], [0.057], [0.018],
  ),
  caption: [For each measure of diversity, the columns give slopes
  at different percentiles of that measure among taxa of comparable
  census size. We fitted each log–log slope and intercept separately
  using the 256 taxa with $N_c >= 10^4$. See #choose-ref(mode, <sec-component-slopes>, [“Diversity at GC-changing and GC-conserving sites”], [“Diversity at GC-changing and GC-conserving sites”]) for sensitivity analyses.],
) <tab_component_slopes>

#pagebreak(weak: true)
#appendix-title(mode, "F", [AI systems used], [AI systems used], <appendix-f>)

These counts cover the local Lewontin pi session directory and the
two Lewontin session directories copied from `erik@puppost`,
spanning 2026-07-03 to 2026-12-17. They include production, review,
editorial and exploratory sessions and their subagents; the `puppost`
directories also contain earlier sessions from the `lewontin_paradox`
repository. The snapshot at `2026-12-17T04:22:56Z` reads explicit
provider `usage` metadata from canonical session files; transcript
mirrors are deduplicated by `responseId`. A main-session user prompt
is an operator message in a coordinating session, while a subagent
task prompt is an assignment sent by a coordinating agent to a child
session. Tool calls are counted from assistant `toolCall` records.
Web-interface use that did not run through pi is outside this tally
and is described in the AI-use declaration.

#figure(
  table(
    columns: (auto, auto),
    align: (left, right),
    table.header([*measure*], [*count*]),
    [main-session user prompts], [648],
    [subagent task prompts], [230],
    [total user-role messages], [878],
    [assistant responses with positive usage], [13,553],
    [tool calls], [15,330],
    [total tokens], [4,236,069,693],
    [input tokens], [44,804,180],
    [output tokens], [14,519,018],
    [cache-read tokens], [4,139,948,927],
    [cache-write tokens], [36,797,568],
    [reasoning tokens (logged separately)], [8,340,759],
  ),
  caption: [Trace totals for the local and `puppost` Lewontin pi
  sessions at the 2026-12-17 snapshot. Reasoning is reported as logged
  and is not added to total tokens. `analysis/tally_agent_tokens.py`.],
) <tab_ai_activity>

Tool calls were dominated by `bash` (9,229), `read` (1,687), `grep`
(812), `web_search` (684), `fetch_content` (623), `edit` (594),
`get_search_content` (494), `write` (346), `agent_comms` (229), and
`process` (216); all other tools accounted for 416 calls. Recorded
provider cost was \$70.34, though most providers did not report cost in
session metadata.

#figure(
  table(
    columns: (auto, 1fr, auto, auto, auto, auto, auto),
    align: (left, left, right, right, right, right, right),
    table.header([*provider*], [*model*], [*calls*], [*sessions*], [*tool calls*], [*total tokens*], [*share*]),
    [lunaroute], [`deepseek-4.1-flash-1214`], [3,311], [29], [3,518], [1,474,637,289], [34.81%],
    [lunaroute], [`ergo`], [2,895], [17], [3,129], [1,278,895,537], [30.19%],
    [lunaroute], [`deepseek-4.1-flash`], [3,600], [74], [4,477], [802,924,053], [18.95%],
    [lunaroute], [`glm-5.3`], [2,429], [25], [2,417], [530,290,907], [12.52%],
    [openrouter], [`z-ai/glm-5.2`], [249], [1], [244], [73,131,563], [1.73%],
    [openai-codex], [`gpt-6.3-astra`], [336], [13], [582], [32,402,314], [0.76%],
    [openai-codex], [`gpt-6.2-sol`], [173], [9], [339], [11,773,353], [0.28%],
    [lunaroute], [`glm-5.2-nvfp4`], [111], [1], [103], [7,559,254], [0.18%],
    [lunaroute], [`glm-5.3-flash`], [83], [2], [86], [5,180,982], [0.12%],
    [lunaroute], [`muse-spark-open`], [20], [3], [20], [4,003,736], [0.09%],
    [openai-codex], [`gpt-6.2-astra`], [82], [2], [145], [3,896,444], [0.09%],
    [openrouter], [`qwen/qwen3.6-35b-a3b`], [60], [1], [72], [3,721,073], [0.09%],
    [lunaroute], [`inkling-2-small`], [119], [32], [102], [3,062,546], [0.07%],
    [openrouter], [`nvidia/nemotron-3-ultra-550b-a55b:free`], [35], [1], [44], [2,795,808], [0.07%],
    [lunaroute], [`glm-5.3-vision`], [30], [6], [33], [907,362], [0.02%],
    [openai-codex], [`gpt-5.6-sol`], [18], [2], [18], [664,872], [0.02%],
    [lunaroute], [`deepseek-4.1-flash-1214-background`], [2], [1], [1], [222,600], [0.01%],
  ),
  caption: [Token usage by exact provider and model identifier at the
  2026-12-17 snapshot. Sessions may switch models, so session counts
  are not additive across rows. Shares are of 4,236,069,693 total
  tokens. `analysis/tally_agent_tokens.py`.],
) <tab_ai_models>
]
