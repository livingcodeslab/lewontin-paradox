// Lewontin's Plateau
// Draft manuscript.  Math is inlined where feasible; the full machine-checked
// argument is in the Lean 4 library at lean/src/LewontinParadox/.

#set page(paper: "us-letter", margin: (x: 0.95in, y: 0.95in), numbering: "1")
#set text(font: "New Computer Modern", size: 11pt)
#set par(justify: true, leading: 0.72em, first-line-indent: 1.2em, spacing: 0.8em)
#set heading(numbering: "1.")
#show heading: set text(weight: "bold", size: 12pt)
#show heading: it => v(0.6em) + it + v(0.3em)

#show link: it => text(fill: rgb("#1a5276"), it)

// figures: a caption is a label, not a section
#set figure(numbering: "1", supplement: [Figure], gap: 0.9em)
#show figure.caption: set text(size: 9.5pt)
#show figure.where(kind: image): set figure(supplement: [Figure])
#show figure.where(kind: table): set figure(supplement: [Table])

#show figure.caption: set par(justify: false, first-line-indent: 0em, leading: 0.6em)
#show figure.caption: it => align(left, it)

#align(center)[
  #text(size: 16pt, weight: "bold")[
    Lewontin's Plateau
  ]
  #v(0.5em)
  #text(size: 11pt)[Erik Garrison, Shuo Cao, Farnaz Salehi]
  #v(0.2em)
  #text(size: 9pt, fill: luma(90))[
    Department of Genetics, Genomics and Informatics, University of Tennessee
    Health Science Center, Memphis, TN, USA
  ]
  #v(0.2em)
  #text(size: 9pt, fill: luma(90))[
    Correspondence: E. Garrison (ORCID 0000-0003-3821-631X), egarris5\@uthsc.edu.
    Lean 4 formalization: #link("https://github.com/livingcodeslab/lewontin-paradox")[github.com/livingcodeslab/lewontin-paradox]
  ]
]
#v(0.6em)

#block(inset: (x: 0.6em, y: 0.4em), stroke: (left: 1.5pt + luma(40)))[
  *Abstract.* We measured within-individual heterozygosity in 527 phased
  assembly pairs spanning 515 pair-derived labels. Among the 275 species with census
  estimates, typical core heterozygosity increased with census size, while
  the highest values varied much less: the fitted total-face envelope is
  near $0.015$, and observed maxima are $0.0164$--$0.0169$ across alignment
  sets. We call this empirical upper edge Lewontin's Plateau. A single-site
  mutation--selection--drift balance supplies a candidate bound on
  GC-changing heterozygosity, $pi_(W/S)^max = mu_(S arrow W) \/ (u delta)$,
  but both site classes keep rising in the bulk. We therefore develop a
  tract-level reading: recombination copies and processes multi-base
  intermediates, so stability-weighted transmission could bias whole
  haplotypes without editing a base. On orthologous-core windows, the
  median probability that a tract covering a GC-conserving variant also
  carries a W/S mismatch is $0.490$, against $0.240$ for a like-for-like
  random-spacing reference. This is geometric opportunity, not evidence of
  biased transmission. The survey establishes an upper edge in this sample;
  its cause, and any extension to total diversity, remain open.
]

#text(size: 9pt, fill: luma(90))[Keywords: Lewontin's paradox of variation; nucleotide diversity; GC-biased gene conversion; effective population size; census size; vertebrate genomes; population genomics]

= Introduction

Lewontin's paradox, that census sizes span roughly seven orders of
magnitude while neutral diversity spans about two, may be a pattern
rather than a paradox (#link("https://archive.org/details/geneticbasisofev00lewo")[Lewontin 1974],
_The Genetic Basis of Evolutionary Change_). In a uniform
survey of phased assembly pairs, diversity rises toward an upper edge at
the low-$N_c$ end, and that edge is approximately flat above
$N_c approx 10^4$ (@fig_pi_vs_nc). The highest-diversity species at
opposite ends of the census axis approach the same edge. The empirical
object is therefore a rise to an upper edge, not a featureless narrow
range.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig01_plateau.pdf", width: 100%),
  caption: [Lewontin's Plateau. _A:_ core heterozygosity against census size
  for 275 species; diamonds are the ten eligible screened-bin maxima above
  $N_c = 10^4$, with bin counts. The dashed line is $L = 0.0165$, the
  census-bearing sample maximum plus a margin—not an independently validated
  cutoff. _B:_ equal-weight conditional-quantile slopes, which impose no
  asymptote; bars give the leave-one-out range at the 99th percentile and the
  triangle the $N_c >= 10^7$ subset. _C:_ fitted heights on the 274 shared
  species; circles are upper-quantile asymptotes and triangles observed
  maxima.],
) <fig_pi_vs_nc>

Across the vertebrates we surveyed, heterozygosity rises with census
size, yet its observed upper edge changes little. We call this upper
limit *Lewontin's Plateau*.

What sets the plateau? Neutral theory with always-on GC-biased gene
conversion supplies a candidate. At a weak/strong (W/S) site, biased
repair makes conversion selection-like, with genic coefficient
$s = 2 u delta$; mutation--selection--drift balance gives
$pi_(W/S) approx 4 N_e mu$ when $4 N_e u delta << 1$ and
$pi_(W/S) approx mu_(S arrow W) \/ (u delta)$ when
$4 N_e u delta >> 1$, with crossover $N_e approx 1 \/ (4 u delta)$.
The strong-regime ceiling is $N_e$-independent. We call it the *gBGC
ceiling*: a bound on diversity at directly affected sites, not a claim
that typical diversity is flat.


#block(breakable: false)[
Everything that suppresses diversity then has a defined place: linked
selection, demography, structure and census error move species below the
frontier; they do not set the theoretical W/S ceiling. The ceiling applies
only to GC-changing sites, while the empirical total edge also contains the
other stratum. Inheritance transmits tracts, so a GC-specific bias may
have class-wide genealogical effects; how far is the open question. We
first derive the ceiling, then test it against the survey and the bulk,
and finally measure the tract-sharing opportunity. Methods and the
machine-checked algebra follow the Discussion.
]

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig02_theory.pdf", width: 100%),
  caption: [The formalism. _A:_ $pi$ at W/S sites against $N_e$ for a grid of
  $u delta$, with the neutral expectation dashed. _B:_ the single-site
  prediction—the GC-changing stratum saturates while the GC-conserving
  stratum keeps scaling. _C:_ $mu \/ (u delta)$ against $delta$ for the two
  measured conversion rates, with the point-estimate $delta$ range shaded.
  Curves are drawn only where $pi <= 1$. _D:_ repair acts on tracts—the same
  bias at site 1 carries a different GC-conserving allele at site 2; the
  species-specific tract-sharing calculation is in @fig_tract_opportunity.],
) <fig_theory>

= Theoretical framework

== Recombination is a tract-level physical process

The word "selection-like" is deliberate. Meiotic double-strand-break
repair does not edit a base; it copies and processes tracts. High-resolution
tetrad analysis supports repeated strand invasion and template switching in
both noncrossovers and crossovers, with crossover-specific branch migration
and resolution-associated strand processing (Ahuja et al. 2021). Those are
physical steps at which the stability and fate of a multi-base
recombination intermediate could bias which sequence is transmitted. They
make a tract- or haplotype-level bias mechanistically intelligible without
a base editor. They do not establish that GC-rich sequence is the relevant
stability variable, however; that remains an open molecular question.
The effective $delta$ is therefore a transmission bias, not a measured
base-conversion probability.


A useful caricature of a bias in this process, not a biochemical claim, is
that a repair outcome $H$ is weighted by the free energy $G(H)$ of the
corresponding recombination intermediate:

$ P(H) prop exp[-G(H) \/ (k_B T)], $

so more stable tracts are transmitted more often. At one W/S site this
reduces to the effective bias $delta$ used below. Along a tract it becomes
a bias over the whole sequence: a haplotype with an independently favoured
repair outcome can be transmitted as a unit, and ordinary sites can be
carried with it. Kinetic weights could play the same role; the model does
not require an equilibrium repair process.

Two qualifications matter. First, Ahuja et al. (2021) identify physical
steps at which sequence-dependent stability could act, but do not show
that GC content is the relevant variable. Second, for equal-length,
gap-free homologs differing only by A/T or C/G substitutions, the two
tracts have the same GC count. Shared GC richness can change the chance of
conversion without favouring either homolog; a directional prediction
needs an independently specified asymmetry, such as a difference in
nearest-neighbour stacking free energy with the W/S mismatch and passenger
phase held fixed. In tracts lacking W/S differences, sequence order must
supply that asymmetry.

== Unbiased gene conversion is a martingale: the marginal coalescent

Consider a biallelic `Aa` heterozygote and a gene-conversion tract spanning
the focal site. With no DSB asymmetry, the DSB falls on each homolog with
probability $1\/2$; the donor is the uncut homolog. A *single gamete* from
this meiosis carries `A` with probability

$ "P"("A" | "Aa", "conversion") = 1/2 dot 1/4 + 1/2 dot 3/4 = 1/2, $

exactly Mendelian. The per-gamete variance is therefore $1\/4$ with or
without conversion, the binomial sampling variance $2 N p(1-p)$ is
unchanged, and conversion contributes *zero* drift variance at a single
site. This is the forward-time face of the coalescent result
(#link("https://doi.org/10.1093/genetics/155.1.451")[Wiuf & Hein 2000]): in the coalescent with gene
conversion, the *marginal* genealogy at any single site is the Kingman
coalescent, rate $1\/(2 N_e)$, independent of the conversion rate $c$.
Gene conversion reshuffles the *correlations between sites* (linkage
disequilibrium, the ancestral recombination graph); it does not change the
*marginal* diversity. Hence

$ "E"[pi] = 2 mu dot "E"[T_"MRCA"] = 2 mu dot 2 N_e = 4 N_e mu, quad c-"independent". $

An independent-site gBGC model is a tractable *marginal limit* of the
tract process: the physical repair tract is short compared with the
spacing of independently segregating variants, so at most one selected
site is copied per event. The Kingman marginal itself does not require
this short-tract condition; what it omits is the joint genealogy of
multiple sites. The analysis below relaxes that geometric restriction by
measuring multi-site tract opportunity, but does not claim a joint
coalescent solution.

Conversion therefore changes the *gamete*, not the *population* allele
frequency: a copying event across a heterozygous site reshuffles which
copy lands in which gamete, and the binomial sampling of gametes
re-averages it away in the next generation. The diversity ceiling derived
below cannot come from conversion alone—it exists only because the
repair bias $delta > 0$ breaks this neutrality. The bias also breaks the
neutrality of the reshuffling itself: within a conversion tract, the
genealogy of a GC-conserving site is coupled to the direction repair
takes at a nearby GC-changing mismatch—the marginal genealogy at a
single site remains Kingman under unbiased conversion, but the joint
genealogies within tracts are biased, with consequences for both
classes' diversity that the single-site calculation leaves out (the
stratified test, section 3.3). (Lean:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/Transmission.lean")[`Transmission.lean`],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/Coalescent.lean")[`Coalescent.lean`].)

== GC-biased gene conversion is always on and selection-like

The unbiased case $delta = 0$ (where $delta = b - 1/2$, $b =
"P"("transmit GC" | "W\/S, conversion")$) is a theoretical limit, not the
real regime. The GC bias is inherent to mismatch repair of heteroduplex
mismatches; empirically $b approx 0.68$ ($delta approx 0.18$, often higher
in hotspots). Any $delta > 0$ breaks the martingale and makes gBGC a
directional force favoring GC. For finite $N_e$, the scaled strength
$gamma = 8 N_e u delta$ is continuous at zero and vanishes linearly with
$delta$; the singular behaviour is in the order of limits. For any fixed
$delta > 0$, $gamma$ grows without bound as $N_e$ increases, whereas at
$delta = 0$ it is identically zero. "Always on" therefore means that no
positive threshold in $delta$ is required, not that there is a finite-$N_e$
jump.

Because gBGC only manifests when a conversion tract spans the site, the
effective per-site per-generation selection coefficient is

$ s_"eff" = 2 u dot delta, quad gamma = 8 N_e u delta, $

where $u = c dot L$ is the per-site conversion-coverage rate (the
probability a site lies in a conversion tract per generation). This is
*linear in* $N_e$, hence selection-like, so gBGC compresses the large-$N_e$
end of the diversity–size relationship (the right direction for the
paradox), in contrast to classic background selection, which for strong
deleterious selection is $N_e$-*independent* and thus does not compress
the *scaling* (#link("https://doi.org/10.1371/journal.pbio.1002112")[Corbett-Detig et al. 2015]). (Lean:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/GBGC.lean")[`GBGC.lean`].)

A naive estimate with the *genome-wide* $u approx 1.8 times 10^(-3)$ and
$delta approx 0.18$ gives enormous $gamma$ in every species (e.g. $gamma
approx 26$ in humans, $approx 2.6 times 10^3$ in _Drosophila_), which
would crush $pi$ far below observation. That this does not occur is the
self-limitation of gBGC: its rate is proportional to the W/S heterozygosity
$2 f (1-f)$ and vanishes at fixation—gBGC "wins" by depleting AT, at
which point it has no substrate and stops. (Lean:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/Saturation.lean")[`Saturation.lean`].)

== Mutation–selection–drift balance at W/S sites: the saturation

With $delta > 0$ always, gBGC acts as genic selection *against* the AT
allele at every W/S site, with $s = 2 u delta$. In a finite population this
is the textbook mutation–selection–drift balance, with two regimes:

$ "weak gBGC" (4 N_e u delta << 1): quad pi_"W\/S" approx 4 N_e mu quad ("neutral, " N_e "-scaled"); \
 "strong gBGC" (4 N_e u delta >> 1): quad pi_"W\/S" approx mu \/ (u delta) quad (N_e "-independent, saturated"). $

The crossover is at $N_e approx 1 \/ (4 u delta)$. In the strong regime
the AT allele is held at the mutation–selection balance frequency $q^* =
mu \/ s = mu \/ (2 u delta)$, so the heterozygosity $2 q^* (1 - q^*) approx
mu \/ (u delta)$. This saturation is
$N_e$-independent and is always on (since $delta > 0$); for $N_e$ past the
crossover it pins W/S diversity at the ceiling, below the neutral
expectation. Below the crossover, the ceiling is not in effect. In the drift
regime, conversion is disengaged, so $pi$ can sit well below $pi_"ceiling"$.
As census size grows, a species crosses into the conversion regime, and
its $pi$ rises toward the ceiling. The crossover describes a change of
regime; the high-$N_e$ asymptote is the ceiling itself.

Because mutation is not symmetric, the rate that enters the balance is
specifically the one that *creates* the disfavoured allele. Writing
$mu_(S arrow W)$ for the GC → AT rate and $mu_(W arrow S)$ for AT → GC,
the equilibrium frequency of the disfavoured W allele is
$q^*_W = mu_(S arrow W) \/ (2 u delta)$, so
$ pi_"ceiling" = mu_(S arrow W) \/ (u delta). $

The symmetric form above is the special case
$mu_(S arrow W) = mu_(W arrow S) = mu$. This distinction is not cosmetic:
mutation is GC → AT biased in many clades, because deamination of
methylated CpG makes GC → AT transitions hypermutable. The ceiling is
accordingly a *family* of levels indexed by the mutation spectrum rather
than one universal number, and the appropriate test for a given clade
specifies its GC → AT rate. The claim is directional and restricted to
W/S sites: it is compatible with, and does not contradict, the finding
that gBGC may raise or lower *total* diversity depending on mutational
bias (Boman et al. 2021), which concerns the summed diversity across all
site classes rather than the equilibrium heterozygosity at a single W/S
site. Charlesworth & Jensen (2022) raise a sharper objection: gBGC
cannot constrain *total* diversity below ~0.4--0.5, because
GC-conserving transversions remain. That is correct for complete W/S
suppression; our ceiling is the finite-$u delta$ mutation--selection--drift
balance. The total-$pi$ frontier is an empirical sum of per-stratum
maxima—a decomposition we examine, not a demonstrated mechanism
(the tract-coupled reading); the quantitative division of labor between
the cap and the compressor is the open question. (Lean:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/AsymmetricMutation.lean")[`AsymmetricMutation.lean`]
proves the symmetric model is a special case (`dAT_asym_eq_dAT`), that above
the level the AT frequency is always falling (`above_level_decreasing`), and
hence that heterozygosity is bounded by $mu_(S arrow W) \/ (u delta)$
(`heterozygosity_le_ceiling`); see also
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/MutationSelectionDrift.lean")[`MutationSelectionDrift.lean`],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/lean/src/LewontinParadox/Composition.lean")[`Composition.lean`].)

The maintenance of a positive $delta$ and substantial $u$ is a distinct
hypothesis, developed in Supplementary Theory.

== A stationary-mean bound

The same balance gives a direct bound on expected W/S heterozygosity. Let
$f$ be the weak-allele frequency, with fixed mutation rates, the stated
single-site drift function, and zero-mean sampling noise conditional on
$f$. At stationarity of the mean,

$ 0 = mu_(S arrow W) (1 - E[f]) - mu_(W arrow S) E[f]
      - 2 u delta E[f(1-f)], $

so, for $u delta > 0$,

$ E[2 f(1-f)] = [mu_(S arrow W) - (mu_(S arrow W) + mu_(W arrow S)) E[f]]
      \/ (u delta) <= mu_(S arrow W) \/ (u delta). $

This bounds the stationary expectation, not each generation or each
species: frequency excursions above the deterministic equilibrium remain
possible, the bound need not be approached, and it does not extend to
total heterozygosity without further assumptions. This argument is
analytic and is not part of the checked Lean library.

= Results

== The empirical upper edge

We measured within-individual heterozygosity by one modality for every
species: phased diploid assemblies aligned whole-genome and reduced to
exact one-to-one syntenic blocks on both axes. The survey covers 527 primary/alternate pairs, represented as 515
labels (514 named plus one unresolved); 523 pairs were processed in both
directions (median discrepancy 1.2%), with median one-to-one coverage
69.7%. The primary table has 463 rows (462 named plus the unresolved
label), so 52 named labels are outside it by triage (Supplementary
Methods). Five named non-vertebrate rows and the unresolved row are excluded from primary
vertebrate claims; the full tract census has 503 named vertebrate
labels, 11 named non-vertebrates and the unresolved row. Census
estimates exist for 279 primary rows, and 275 of these have legacy
compartment estimates; the four named exceptions are recovered in the
current-PAF windows but are not silently added to the legacy core tables
(Supplementary Methods). The estimand is within-individual
heterozygosity, not population $pi$.
The published-$pi$ concordance check gives a median survey/published
ratio of 1.37 (1.33 wild-only), but no frontier species has a published
population estimate, so the height comparison remains a budget rather
than a point agreement (Supplementary Results).

=== The census-size axis

For 279 primary species we compiled actual census sizes from global
abundance models (birds: Callaghan et al. 2021, $n = 122$; land mammals:
Greenspoon et al. 2023, $n = 98$), stock-assessment biomasses converted to
individuals via adult body mass (RAM Legacy v4.63; exploited fish spanning
$N_c approx 10^5$ to $10^(11)$), and species-specific literature totals
(mesopelagic lanternfish reaching $N_c approx 10^(12)$; Yang et al. 2026).
Body mass and actual $N_c$ are inversely rank-correlated across the
279-species census subset ($rho = -0.26$, $p = 2 times 10^(-5)$), as a
census proxy must be, and our $N_c$ values agree with the independent
estimates of Buffalo et al. (2021) for the 27 shared species ($rho = 0.60$,
$p = 0.001$).

The limit is constructed on core strata (the saturated-junk compartment
excluded): $L = 0.0165$ is the census-bearing sample maximum plus a
margin, so its zero exceedances in that sample are definitional, not
independent validation. On the full screened vertebrate survey the
exceedance is $2 slash 354 = 0.56%$ (Coilia and Nannobrachium, both
census-less). The location $N_c approx 10^4$ is descriptive. The
pre-registered test used the 90th percentile of whole-alignment $pi_"snv"$
across the census range and failed ($+0.065$ per decade, $p = 0.006$);
the per-bin maxima analyzed here are a post hoc change of estimand. The
frontier is not one-stratum: Spea (GC-changing 0.01266, GC-conserving
0.00377) and Electrona (0.01118 and 0.00379) show almost all their
difference in the GC-changing stratum, while both strata are elevated in
both species. The core cap implies
$u delta = mu_(S arrow W) \/ "cap"_(c h) approx 7.9 times 10^(-7)$—
a height budget, not a point-central agreement.

On the actual-$N_c$ axis, core $pi$ rises with $N_c$ overall. Because
class membership is phylogenetically clumped, we re-estimated the
relationships by
independent contrasts on the official VGP Phase 1 tree, pruned to the
512 matching named species labels (99.6% name match after synonym
reconciliation; Methods).

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: center,
    table.header([*group*], [*n*], [*PGLS slope*], [*p*]),
    [all vertebrates ($log N_c$)], [275], [$+0.217$], [$1.8 times 10^(-25)$],
    [all vertebrates (log mass)], [411], [$-0.164$], [$3.6 times 10^(-4)$],
    [birds ($log N_c$)], [118], [$+0.119$], [$5.7 times 10^(-11)$],
    [birds (log mass)], [115], [$-0.466$], [$3.8 times 10^(-10)$],
    [mammals ($log N_c$)], [102], [$+0.338$], [$2.7 times 10^(-15)$],
    [mammals (log mass)], [112], [$-0.188$], [$0.142$],
    [ray-finned fishes ($log N_c$)], [31], [$+0.0829$], [$3.3 times 10^(-3)$],
    [ray-finned fishes (log mass)], [122], [$-0.0394$], [$0.177$],
  ),
  caption: [Independent-contrasts (PGLS) regressions of core
  within-individual heterozygosity on the actual-$N_c$ and body-mass axes,
  on the official VGP Phase 1 tree. Vertebrate rows exclude non-vertebrate
  entries; ray-finned excludes elasmobranchs, chimaeras and jawless fishes.
  `analysis/pgls_census_core.R`.],
)

The rise is robust across classes, while every census slope remains far
below the neutral expectation of unity.
The central W/S value is exceeded by 23 of 275 species and is therefore
not a bound; the upper envelope stays within the wider sensitivity range.
The mass axis is only an inverse census proxy, and its class-internal
behaviour is reported in Supplementary Results.

The independent checks allow the edge to rise. Equal-weight conditional
quantile slopes above $N_c = 10^4$ are positive at the median ($0.117$)
and 90th percentile ($0.054$), but the 99th-percentile slope is only
$0.003$ and changes to $0.043$ when either _Spea bombifrons_ or
_Tachyglossus aculeatus_ is omitted; restriction to $N_c >= 10^7$ gives
$0.095$. The tail therefore provides little precision about a hard
endpoint. In the ten complete screened half-decade bins above $10^4$
(167 species, at least four per bin), the weighted q90 and maximum slopes
are $+0.087$ and $+0.009$. These are different responses and samples
from the original whole-alignment q90 test, not a contradiction of it.

== Magnitude and the effective conversion rate

Three measured inputs set the scale of the candidate ceiling:
noncrossover conversion rates $7.0$--$8.75 times 10^(-6)$ per generation
(Halldorsson et al. 2016; Narasimhan et al. 2017), GC transmission bias
$delta = 0.176$--$0.18$ (Williams et al. 2015; Halldorsson et al. 2016),
and a GC-to-AT mutation rate of order $10^(-8)$. Using $mu_(S arrow W) = 10^(-8)$ and the midpoints $u = 7.875 times
10^(-6)$ and $delta = 0.178$ gives the measured-parameter central value
$mu_(S arrow W) \/ (u delta) = 0.0071$ ($u delta = 1.40 times 10^(-6)$).
Keeping the conversion and bias point-estimate ranges separate gives
$0.00635$--$0.00812$. The wider interval $[0.004, 0.018]$ is a
*sensitivity* interval, not a confidence interval on the ceiling: it uses
$delta = 0.08$--$0.28$ from the 58--78% transmission-confidence interval
as well as the conversion-rate range. At the median GC-changing diversity
share $f_("ch") = 0.835$, the corresponding total-$pi$ sensitivity scale
is $[0.0048, 0.0216]$ (central $0.0085$). These are predicted scales, not
bounds: species have different GC-changing shares, so the empirical total
limit $L = 0.0165$ is measured directly instead. The cap-implied
$u delta = 7.9 times 10^(-7)$ is below the measured central value;
calibration, mutation-rate and CpG sensitivity are collected in
Supplementary Results.

=== The ceiling fitted to the upper quantile

The theory's curve is a W/S-stratum prediction. A curve of that shape
fitted to total $pi$ is a phenomenological envelope, not the prediction
itself, so the two faces must be reported separately. On total core $pi$
(Fig. 1A), weighting by $log_(10) N_c$ and fitting the upper quantile
($tau = 0.99$) gives $A = 0.015$, or $0.91 L$; fitting the median instead
returns $0.0037$, showing why a bound cannot be estimated from a typical
value. On the W/S face (Fig. 3), the same fit gives $0.0122$ with $u delta
= 8.2 times 10^(-7)$, about $1.7$ times the measured central value and inside the wider sensitivity
interval. The central value itself is not a bound: 23 of
275 species exceed it. Full budget details are in Supplementary Results.

=== The census-axis fit and its substitution

The neutral-plus-gBGC expectation reaches the census axis only through
the substitution $N_e := N_c$. That substitution fails globally: 33
species have $pi_"ch" > 4 N_c mu$, so no positive $u delta$ puts every
species below the curve. At $N_c >= 10^7$ the tight one-sided envelope
has $u delta = 8.23 times 10^(-7)$ and W/S ceiling $0.01215$, binding on
_Peromyscus maniculatus_. This is a diagnostic of the substitution, not
a theory test: the ceiling acts through $N_e$, and a single
GC-changing share cannot convert it into a total-$pi$ bound. Full
sensitivity fits are in Supplementary Results.

The fitted height is robust to the alignment set; the exact empirical
limit is not. Repeating the upper-quantile fits on the 274 species shared
by the legacy and current compartment tables gives a total-face asymptote
of $0.01497$ versus $0.01480$ (a 1.1% relative change), while the W/S
asymptote moves from $0.01215$ to $0.01254$. The highest observed total
value, _Spea bombifrons_, moves from $0.01643$ to $0.01690$, slightly above
the legacy $L = 0.0165$. Both alignment sets are reported rather than
attach false precision to the empirical limit (Supplementary Results).

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig03_ceiling_quantile_fit.pdf", width: 100%),
  caption: [The upper-quantile fit on the theory's own stratum. _A:_
  $pi_"ch"$ against $N_c$ with the fitted W/S ceiling $0.0122$, the
  measured central $0.0071$ (dashed) and the wider sensitivity interval
  $[0.004,0.018]$ (band); pale grey points are GC-conserving. _B:_ fitted ceiling against
  quantile level. _C:_ weighted cumulative distribution of $pi_"ch"$;
  the central value is near the 90th percentile and the fit near the
  99.6th, so the central value is not itself a bound.],
) <fig_quantile_fit>

== The single-site prediction fails in the bulk

The mechanism can compress diversity only at sites where the GC class
can flip—under the single-site assumption. Its discriminating
prediction is stratum-specific: the GC-changing component of standing
diversity must stop growing with population size while the
GC-conserving component (immune to the directional force at the
single-site scale) keeps scaling. We measured both components for every
species from the same census: $pi_"ch"$ (AG+CT+AC+GT mismatches per
aligned column) and $pi_"co"$ (AT+CG per aligned column), clean set,
phylogenetically corrected.

Under the single-site assumption the prediction fails in every clade.
On the theory-native axis—the conversion-immune $N_e$ built from
$pi_"co"$—the core GC-changing component scales approximately one-to-one
with the immune component in fishes ($+0.94$), mammals ($+1.08$) and
birds ($+0.98$; all $p < 10^(-28)$): the class *mix* of standing
variation is conserved along the population-size axis, where the
single-site ceiling requires the touchable class to decouple. On the
screened core strata the two components rise at $+0.131$ and $+0.124$
per decade ($n = 192$). Above $N_c = 10^7$ the point estimates are
$+0.258$ and $+0.250$ ($n = 82$; both $p < 0.02$), but that high-census
significance is sensitive to one species: excluding _Pipistrellus
pipistrellus_ gives $+0.135$ ($p = 0.204$) and $+0.140$ ($p = 0.157$)
($n = 81$). The robust result is the near-one-to-one coupling of the two
strata, not significant growth in the high-census segment. The limit fit
locates an upper-envelope
fingerprint at the frontier rather than in the bulk: the maxima of the
GC-changing stratum are approximately flat, but only Spea touches
$pi_"ch" = 0.0127$ and the top-diversity species span $approx
0.0090$--$0.0127$ (Fig. 3A), while the bulk scales
proportionally—a mostly-below-cap cloud.

The single-site assumption is, however, exactly what the tract-level
reading calls into question. What repair biases is the direction at a
mismatch; what gets inherited is a stretch of sequence. In a conversion
tract carrying two mismatches, the allele transmitted at the second
site rides along with whichever homolog repair favors at the first,
regardless of the second site's GC class; reversing the phase reverses
the rider. The second site can therefore show no consistent preference
for either allele even though its transmission repeatedly depends on
biased repair nearby—a GC-specific molecular bias with genealogical
consequences across both classes. Lesecque et al. (2013) found in a
yeast crossover dataset that the mismatches at the ends of a conversion
tract predict which donor haplotype is copied, carrying the internal
mismatches with it regardless of base composition; a later tetrad
analysis found no overall GC bias in its yeast data (Liu et al. 2017),
so the prevalence and strength of the mechanism remain empirical
questions—but the tract-level hypothesis has a concrete molecular
precedent. Under this reading the near-one-to-one scaling of the two strata
is compatible with both classes
sharing the genealogical consequences of biased tract transmission;
their coupling also arises under ordinary shared demography, so the
figure leaves those explanations open—and the ratio itself can erase
the effect it is used to look for: if biased tract transmission shortens
the genealogy shared by nearby GC-changing and GC-conserving variants,
both classes lose diversity together and the shared reduction cancels
in the ratio, so near-one-to-one scaling is compatible with substantial
shared compression as well as with shared demography. The stratified
test decides the
single-site mechanism, not the tract-level one.

These tests do not independently calibrate effective size. With the
placeholder $mu_(c o) = 10^(-8)$, the largest screened
$N_(e,c o) = pi_(c o) \/ (4 mu_(c o))$ is 94,692, below both the measured
central crossover ($1.78 times 10^5$) and the fitted W/S crossover
($3.05 times 10^5$). The multiplier cancels from log-scale slopes but not
from regime assignment: lowering it to $2 times 10^(-9)$ moves 30 and 9
species, respectively, above those thresholds. Testing the predicted
high-$N_e$ limit therefore requires an independent calibration of the
population-size axis (Supplementary Results).

== Tract-sharing is common, but its use is undemonstrated

The phase-reversal schematic makes a species-specific prediction that uses
no parameter of the plateau fit. For a GC-conserving variant whose nearest
GC-changing neighbours are at distances $a$ and $b$, the probability that a
conversion tract covering the variant also carries a W/S mismatch is
$q(a,b) = K(a) + K(b) - K(a+b)$, with $K$ defined in Methods. Evaluating
this over the observed nearest-neighbour distances gives one number per
species: the opportunity for biased repair elsewhere in the tract to
influence what is transmitted at the focal site.

#figure(
  placement: top,
  image("results/vgp500/v1/figs/fig18_tract_opportunity.pdf", width: 100%),
  caption: [Tract-sharing opportunity. For a GC-conserving variant with
  nearest GC-changing neighbours at $a$ and $b$, $q(a,b) = K(a) + K(b) -
  K(a+b)$ is the probability that a covering tract also carries a W/S
  mismatch. _A:_ core distribution under the human two-component geometric
  tract model (means 16.9 and 724.7 bp; long-component fraction 0.00525),
  median marked. _B:_ all-site and core sensitivities (short-only,
  mean-matched, human two-component and 2%-long). _C:_ core opportunity
  against core $pi_"ch"$; the black curve is the like-for-like
  homogeneous-Poisson spacing reference, not a fit. Clade colours follow
  the shared table where available; remaining species are grey. Opportunity
  is not evidence of biased transmission.],
) <fig_tract_opportunity>


#block(breakable: false)[
The compartment matters. On all aligned windows the median opportunity is
$0.634$, but this statistic is positively associated with the saturated-junk
fraction (Spearman $rho = 0.539$). A fresh window census on the same PAFs,
with both focal sites and neighbours restricted to the orthologous-core
compartment, lowers the median to $0.490$ across 514 species (IQR
$0.424$--$0.573$); one species has no classifiable core windows. The
tract-model sensitivities give medians from $0.392$ to $0.642$
(Fig. 4A,B). Every one of the 514 species exceeds the like-for-like
random-spacing reference, whose median is $0.240$ (Fig. 4C). On the 191
screened census-bearing species with core estimates, the median is
$0.471$ against a reference median of $0.242$.
]

#block(breakable: false)[
This is an opportunity, not evidence of biased transmission: it measures
where a tract can couple the two strata. The falsifiable prediction is
that high-opportunity species should show greater tract-scale coupling of
GC-changing and GC-conserving genealogies, even where the stratum ratio
shows no net GC bias.
]

= Discussion

Three objects must stay distinct. *Lewontin's Plateau* is the empirical
upper edge: the approximately flat set of per-bin maxima of core
heterozygosity above $N_c approx 10^4$, with $L = 0.0165$ the
census-bearing sample maximum plus a margin. The *gBGC ceiling* is the
theoretical strong-gBGC mutation--selection--drift balance at W/S sites:
$pi_(W/S)^max = mu_(S arrow W) \/ (u delta)$, independent of $N_e$—
an upper bound on the GC-changing stratum; whether it bounds total
$pi$ is the question. The *bulk* is everything below the edge: typical
diversity rises with census size, and the median and upper quantiles
rise with it.
A shallow average slope does not establish a ceiling, and a flat maximum
does not show that gBGC sets it. Evidence for one object is not evidence
for the others.

The survey establishes that per-bin maxima above $N_c approx 10^4$ are
approximately flat and not one clade's artifact, and that the W/S cap ($0.0127$) lies inside the wider W/S sensitivity
interval $[0.004, 0.018]$, while the total upper edge ($0.0165$) lies
inside its stratum-converted equivalent $[0.0048, 0.0216]$. That is
consistency with the parameter scale, not ownership. It
does not establish who owns the edge. The single-site mechanism predicts that the GC-changing stratum
should stop growing while the GC-conserving stratum continues; the bulk
shows the opposite, with both strata scaling together. At the frontier
both strata are elevated. The W/S cap may therefore be only one term in
a sum whose other term is set by a class-blind compressor, or biased
tract transmission may extend the reach of gBGC beyond directly
affected mismatches. The present data do not decide between those
possibilities.

Everything that suppresses diversity has a place in this framing:
linked selection, weak genetic draft, demography, structure, and census
error move species below the frontier within the single-site model;
they do not set the theoretical ceiling, and whether one owns the
empirical edge is open. The recombination requirement explains why the bias and conversion rate are
maintained, not why the cap has its observed height. The decisive
theoretical step is tract-level—the frequency of joint repair, the
persistence of linkage, and coalescence at coupled sites—and the
decisive empirical steps are correspondingly specific: CpG-free caps,
more than one individual per species, pair-level asymmetry, and
within-genome recombination maps. Until those land, the plateau is a
measured bound and a candidate mechanism, not a demonstrated
resolution. The question is no longer why diversity is nearly constant,
but why there is an upper edge and why species sit below it.

== What the tract-sharing opportunity does—and does not—establish

The tract calculation measures an opportunity for hitchhiking, not a
realized transmission bias. Conditional on a conversion tract covering a
GC-conserving variant, $q(a,b)$ is the probability that the same tract also
covers at least one W/S mismatch. The median core $q = 0.490$
(@fig_tract_opportunity) therefore says that the geometric substrate for
coupled transmission is common but not ubiquitous: in roughly half of such
tracts, biased repair has a mismatch at which it could act. It does not say
that repair acts there, that a donor is chosen, or that the passenger allele
is transmitted more often. It is not a per-generation conversion rate, an
estimate of $delta$, or evidence that any fraction of GC-conserving
diversity is governed by gBGC.

The generous reading is that this weakens the sparsity objection to the
tract-level mechanism. A GC-conserving allele can ride with a W/S mismatch
whose repair is biased; phase reversal then changes the passenger's
genealogy without requiring a net allelic preference at the passenger
site. Core spacing makes that configuration about twice as available as
the like-for-like random reference, and it is not an artifact of the
saturated-junk compartment. Near-one-to-one scaling of the two strata, or
cancellation of the effect in their ratio, therefore does not count against
the mechanism. The prediction is correspondingly concrete: high-$q$
species should show greater tract-scale coupling of GC-changing and
GC-conserving genealogies.

The minimal reading is that this is a spacing statistic, and nothing more.
Exceeding a Poisson reference demonstrates clustering, not its cause;
mutation-rate variation, CpG effects, selection, demography and alignment
structure can all cluster heterozygotes. Nor does co-occurrence guarantee a
realized bias: conversion may rarely cover the focal site, the W/S mismatch
may not determine donor choice, and several W/S mismatches with opposing
phases may cancel. The tract-length distribution is borrowed from human
noncrossovers, and its sensitivity range is substantial. On this reading,
$q$ is an opportunity statistic: a value near zero would challenge the
W/S-hitchhiking route, but would not falsify every stability model. A
W/S-free tract could still be transmitted directionally if an independent
sequence asymmetry distinguishes its homologs; co-occurrence with a W/S
mismatch is therefore not a universal necessary condition. The two
readings are not currently distinguishable by the cross-species data.

== A stability-weighted reading of linked diversity

This gives a specific meaning to *linked $pi$* between W/S and ordinary
sites. A GC-conserving allele on a GC-rich tract experiences the tract's
transmission bias even though it creates no W/S mismatch itself. Selection
on the linked haplotype can therefore suppress or reshape ordinary-site
heterozygosity alongside W/S heterozygosity. The linkage is genealogical,
not a shared mutation rate: the two site classes sit in the same tract
genealogies, so a bias that shortens or lengthens those genealogies moves
both. Recombination makes the coupling decay with distance, and phase
determines which ordinary allele is carried. The expected pattern is
near-parallel scaling of the two strata, with the GC-conserving component
attenuated by recombination distance, phase and the fraction of sites in
GC-variable tracts. A plot of $pi_"co"$ against $pi_"ch"$ can look almost
one-to-one while both are compressed; their ratio can hide the effect. Shared demography
and background selection also produce correlated strata, so the
near-parallel core slopes reported here do not identify this mechanism.

The two readings make different predictions. If proximity to a W/S
heterozygote is required, regular-site effects should vanish when the
tract contains no W/S mismatch. If tract stability is the relevant
variable, ordinary sites in GC-rich or otherwise stabilized tracts should
show the attenuated pattern even without a nearby W/S heterozygote. The
phase-resolved measurement is therefore not optional: it must establish
which homolog carries the GC-rich tract and whether that homolog is
transmitted or retained more often. The present opportunity statistic is
phase-blind and cannot make that distinction.

== Limits and open questions

The plateau is measured; its cause is not. The surviving explanations are
class-blind by construction and testable against the same survey. Weak
genetic draft, reproductive skew and metapopulation structure can compress
$N_e$ against $N_c$; census measurement error attenuates the observed
slope and is especially important in the extreme lanternfish tail. The
$u$ budget remains open: the cap implies $u delta approx 7.9 times 10^(-7)$,
below the measured central $1.40 times 10^(-6)$, and underestimating $u$
would lower the ceiling further rather than close that gap. The estimator
also has limits: within-individual heterozygosity is not population $pi$,
alignment retention may covary with diversity, the polymorphism W/S stratum
includes CpG transitions that the divergence asymmetry excludes, and the
substitution association is relative and per-clade fragile. The full
sensitivity list is in Supplementary Results.

== Conclusion

The survey turns Lewontin's paradox from an apparently narrow range of
diversity into a measurable upper edge with structure below it. It separates
the empirical plateau from the theoretical gBGC ceiling and establishes that
the bulk is not saturated. The single-site mechanism is rejected in the
bulk, while tract coupling remains a concrete, falsifiable route by which a
GC-specific bias could have class-wide genealogical consequences. Deciding
whether that route operates, and what class-blind compressor owns the rest of
the deficit, is the next empirical step.
Testing the predicted high-$N_e$ limit requires an independent calibration
of the population-size axis.

= Methods

== Notation

Three $N_e$ estimators appear in this paper. $N_e$ (unsubscripted)
means the effective size derived from total within-individual heterozygosity:
$N_e = pi \/ (4 mu)$ with $mu = 10^(-8)$. $N_e"gc"$ means the effective size
derived from GC-conserving heterozygosity only:
$pi_"gc" = (n_"AT" + n_"CG") \/ n_"aligned"$, $N_e"gc" = pi_"gc" \/ (4 mu_"gc")$ —
the sites the directional conversion bias cannot act on at the
single-site scale—the axis is immune to the directional force, though
under tract-level coupling it may inherit the genealogical consequences
of biased transmission nearby; it remains the best available proxy for
the coalescent $N_e$. $N_e"core"$ means the effective size derived from the
orthologous-core compartment's $pi_"gc"$ (the compartment partition
above). Every regression and figure caption states which estimator it uses.

== VGP-500: within-individual diversity from phased assemblies

For each
species we take the two haploid (primary/alternate) assemblies of the same
individual and the precomputed whole-genome alignments
(#link("https://genomeark.org")[GenomeArk] pri/alt wave; dv/cg
PAFs), one file per direction. Each direction is reduced to a maximal
one-to-one syntenic backbone by SweepGA's plane-sweep filter
(#link("https://github.com/ekg/sweepga")[commit 018e4ce]; default
log-length-ANI scoring, 0.95 overlap tolerance, block chaining enabled,
`--num-mappings 1:1`), and the retained cg CIGARs
are censused for matches, mismatches, and indels, and $pi$ is computed on
target-consuming columns. Runs of $>= 20$ consecutive mismatches are
masked from both numerator and denominator (counted, never silent); the
median retained base coverage of each assembly is 69.7%. Both directions
are processed and averaged; the per-pair forward/reverse discrepancy
(median 1.2%) is reported as QC. Triage removes non-heterozygosity
comparisons and sets aside segmental-duplication-screen candidates,
biosample-unconfirmed pairs, and direction-inconsistent pairs to a
sensitivity set. Pipeline:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/vgp500_pi.py")[analysis/vgp500\_pi.py];
all per-pair artifacts carry SHA-256 provenance.

== Two-compartment partition

Every 1 Mb window of every direction is
classified, species-relative, into orthologous core (density at or below
2× the species' median), fast fringe (density above that and transition
fraction within 0.05 of the species' low-density baseline), or saturated
junk (dense and transversion-heavy); 100 kb windows are computed as the
scale check and agree. Per species: compartment fractions of aligned
sequence, per-compartment $pi$, transition fraction, and class ratio;
per-compartment $N_e$ is derived from core GC-conserving $pi$. Code:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/two_compartment.R")[analysis/two\_compartment.R];
per-species table:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv")[two\_compartment\_1mb.tsv].
This partition supersedes the pre-registered flag-and-exclude
primary/sensitivity rule (amendment A4, cited below): the compartments
are the report, not an exclusion device.

== Stratified ceiling test

The total-diversity census regression (Table 1) uses core $pi_"total"$
from the committed figure table
(`results/vgp500/v1/swdef_audit/figure_data_species.tsv`), with
independent contrasts on the official VGP tree
(`analysis/pgls_census_core.R`). The stratified tests use the same
species table and tree, with $pi_"ch"$ and $pi_"co"$ taken from the
orthologous-core compartment rather than from whole-genome class counts.
The screened fits use 192 species; the $N_c > 10^7$ subsets use 82.
`analysis/ws_stratified_core.R` writes
`results/vgp500/v1/pgls/ws_stratified_core_results.tsv`,
`ws_stratified_core_ne_axis.tsv` and the high-census
`ws_core_high_census_sensitivity.tsv`. The earlier whole-genome regression is
a sensitivity analysis, not the core estimator; its inputs and outputs
are retained in Supplementary Methods.

== Tract-sharing opportunity

The opportunity calculation repeats no
alignment generation. It is a second, read-only pass over the same
exact-1:1 PAFs and assemblies used for $pi$, implemented in
`analysis/vc_count_tract.c`; a direction's histogram is accepted only
if its `matches`, `mismatches` and `target_cols` reproduce the committed
`.complete.json` counts. Within each query contig, sites are sorted in
query-forward coordinates. For every GC-conserving heterozygote, the
pass finds the nearest GC-changing heterozygote on each side and
accumulates the joint $(a,b)$ distance histogram: 24 logarithmic bins
(four per decade) plus an edge bin, with one-sided and no-neighbour
sites retained. For the core-restricted calculation, a 1 Mb window census
is regenerated from the same PAFs (`analysis/run_tract_windows.sh`) and
classified with the compartment rule (`analysis/core_mask.py`); only
core focal sites and core neighbours enter the second histogram. The
classifier reproduces the legacy compartment metrics on the legacy
windows; masks for the tract calculation use the current PAFs, and the
difference is quantified in Supplementary Methods. A mixed-strand,
shuffled-record, two-contig synthetic alignment with a full-core mask is
the regression test (`analysis/test_vc_count_tract.sh`), and a
contiguity check rejects query contigs that reappear after another
contig.

For a tract-length distribution $L$, let
$K(d) = E[(L-d)_+] slash E[L]$, the probability that a tract covering a
focal site also covers a second site $d$ bp away, and write
$x_+ = max(x,0)$. If the nearest GC-changing neighbours of a
GC-conserving site are at distances $a$ and $b$ on opposite sides, the
probability that a covering tract carries at least one of them is
$q(a,b) = K(a) + K(b) - K(a+b)$, the last term removing tracts that
cover both. For a one-sided or absent neighbour the corresponding
$K$ terms vanish. The histogram is joint, so any tract model can be
applied without re-reading the alignments
(`analysis/tract_opportunity.R`). We use the two-component human
noncrossover fit of Masaki & Browning (2025): geometric components with
means 16.9 and 724.7 bp and long-component event fraction 0.00525. Its
exact kernel is $K(d) = [sum_j f_j m_j (1 - 1 slash m_j)^d] slash
[sum_j f_j m_j]$. Sensitivities use the short component alone, a
mean-matched single component, and a 2% long-component fraction. The
per-species statistic is the conserving-site-weighted mean of
$q(a,b)$; directions and then pairs are pooled by the same weights. One
assembly pair has no resolved species label and is retained as `?`, not
assigned a clade. The random-spacing reference replaces the observed
nearest-neighbour distances with independent exponentials at a rate equal
to the whole-genome or core GC-changing heterozygosity, matching the
statistic under comparison; it is a descriptive Poisson benchmark, not a
fitted model. No parameter of the
plateau fit enters the calculation.

== Census-axis substitution fit

With $N_e := N_c$, the
neutral-plus-gBGC expectation is the one-parameter W/S-stratum curve
$H(N_c) = 4 N_c mu \/ (1 + 4 N_c u delta)$ at $mu = 10^(-8)$. For a
chosen set of species, a one-sided fit requires $pi_(c h,i) <=
H(N_(c,i))$ for every species; because $H$ decreases in $u delta$, the
tightest such curve has the largest admissible value,

$ u delta <= mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)) quad "for every" i, $

and the optimum is the minimum right-hand side over the set. The
all-census fit is infeasible: 33 species (20 screened) have
$pi_(c h) > 4 N_c mu$, so no positive $u delta$ exists. Dropping the
33 witnesses does not restore a global fit—the tight fit over the
remaining 242 species is $u delta = 3.35 times 10^(-7)$, with W/S
ceiling 0.0298, $4.2 times$ *below*
the measured central $u delta = 1.40 times 10^(-6)$ and $4.2 times$
*above* the central ceiling 0.0071; mid-census species constrain it.
For the high-census regime the tight fit is $u delta = 8.23 times
10^(-7)$ at $N_c >= 10^7$ (82 screened species; all 109 give the same
value), binding on _Peromyscus maniculatus_ ($pi_(c h) = 0.012145$ at
$N_c = 4.0 times 10^8$), with W/S ceiling $mu \/ (u delta) = 0.01215$.
This is
consistent with the height budget, not an independent estimate: the
high-census arm constrains the ratio $mu \/ (u delta)$, and the
substitution remains an assumption even there. A free-$mu$,
free-$u delta$ envelope of total core $pi$ recovers the empirical limit
$A = 0.01646$ only at $mu = 3.87 times 10^(-6)$ and $u delta = 2.35
times 10^(-4)$ ($approx 387$ and $168 times$ the measured scales),
which is parameter non-identifiability, not support. Script and full
sensitivity table (thresholds, screened/all, nonviolators, free-$mu$):
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/central_gbgc_fit.py")[analysis/central_gbgc_fit.py],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv")[central_gbgc_fit.tsv].

== Census sizes

Actual $N_c$ values are compiled from global abundance
models (birds: Callaghan et al. 2021; land mammals: Greenspoon et al.
2023), stock-assessment total biomass (RAM Legacy v4.63) converted to
individuals by adult body mass, and species-specific literature totals
extracted from IUCN assessment text; sub-global values are excluded from
the axis and retained separately. Body mass comes from Myhrvold et al.
(2015), FishBase, GBIF, and targeted literature. Every value carries its
source; derived conversions are flagged. Compilation and merges:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1")[results/vgp500/v1].

== Phylogenetic correction

The primary phylogeny is the official VGP
Phase 1 species tree (ROADIES v1.1.16b from the
#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees] repository:
123,141 gene trees sampled by ROADIES deep mode over the Phase 1 data
freeze, reconciled by a constrained ASTRAL-Pro3 search; 581 tips,
branch lengths in expected substitutions per site), matching 512 of our
514 named species labels after synonym reconciliation (99.6%; the name map ships with
the results). Independent contrasts use these branch lengths directly—substitution-unit lengths are the natural scale for normalizing
contrasts in $pi$, itself a substitution-scale quantity; regressions
through contrasts are forced through the origin. The legacy whole-genome sensitivity on dated class-level trees
(mammals: Upham et al. 2019; birds: McTavish et al. 2025; ray-finned
fishes: Rabosky et al. 2018) is retained in Supplementary Methods; it is
not a core-stratum result. Scripts and results:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1/pgls")[results/vgp500/v1/pgls].

== Pre-registration and amendments

The survey plan was pre-registered
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration.md")[docs/vgp500_preregistration.md])
and amended in a dated supersession packet
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration_amendment_2026-12-12.md")[docs/vgp500_preregistration_amendment_2026-12-12.md]);
the original is not rewritten. The pre-registered flat-slope falsifier
*fired* for the q90 estimand ($+0.065$ per decade, $p = 0.006$): the
q90 envelope rises. The flat per-bin maximum envelope is the *post hoc*
estimand on which the limit claims rest; both facts are stated and no
confirmation is claimed. The amendment records the factor-2
normalization restatement (with its height budget and the
u-underestimation direction-of-effect warning), the pairwise-relative
estimand, the post hoc declarations (including the two-compartment
partition's supersession of the flag-and-exclude rule), P3 (the GC3 cut,
superseded by the stratified framework) and P4 (the PSMC block), and the
data-integrity records (row-eroded `all.tsv`; the exact named-label count
of 503 vertebrates; and triage-not-junk-filter).

== Formalization

The 19-module Lean 4 library machine-checks the balance's algebra, the
asymmetric-mutation bounds and the two-mismatch phase-reversal
combinatorics, with no `sorry` and one imported probabilistic hypothesis,
the Kingman mean coalescence time. It does not establish the empirical
adequacy of those assumptions, and it does not formalize tract-level
genealogical coupling. The module inventory, proof boundary and CI
procedure are in Supplementary Methods.

= Funding, acknowledgments, contributions

E.G. is funded by NSF PPoSS Award #2118709, NIH R01HG013618,
U01HG013760, U01DA057530, U41HG010972, and R01HG013017; computational
resources were supported by the UTHSC Center for Integrative and
Translational Genomics. We thank the Vertebrate Genomes Project and the
G10K consortium for producing the assemblies and the alignment resource
surveyed here. All authors wrote the manuscript. E.G. conceived the
study, designed the theoretical model and the data analysis, developed
the measurement pipeline and the Lean formalization, and compiled the
census sizes. S.C. developed the alignments from which the
within-genome diversity information is derived (the whole-genome
assembly alignment pipeline). F.S. contributed the segmental-
duplication exclusion methodology.

= Data availability

All analysis code, the machine-checked Lean formalization, and per-species
result tables are archived at
#link("https://github.com/livingcodeslab/lewontin-paradox")[github.com/livingcodeslab/lewontin-paradox]
(with SHA-256 provenance). The windowed class censuses and raw alignment
data are available from the corresponding author on reasonable request.

= References

#text(size: 9pt)[
  - Achaz G, Schertzer E (2023). Weak genetic draft and Lewontin's paradox. _bioRxiv_ 2023.07.19.549703. \
  - Corbett-Detig R et al. (2015). Natural selection constrains neutral diversity across a wide range of species. _PLOS Biol_ 13: e1002112. \
  - Ahuja JS et al. (2021). Repeated strand invasion and extensive branch migration are hallmarks of meiotic recombination. _Mol Cell_ 81: 4258. \
  - Buffalo V (2021). Quantifying the relationship between genetic diversity and population size suggests natural selection cannot explain Lewontin's Paradox. _eLife_ 10: e67509. \
  - Leffler EM et al. (2012). Revisiting an old riddle: what determines intraspecific variation? _PLOS Biology_ 10: e1001388. \
  - Romiguier J et al. (2014). Comparative population genomics in animals uncovers the determinants of genetic diversity. _Nature_ 515: 261--263. \
  - Singhal S, Leffler EM et al. (2015). Stable recombination hotspots in birds. _Science_ 350: 928–932. \
  - Kivikoski M, Rastas P, Löytynoja A, Merilä J (2022). Predicting recombination frequency from map distance. _Heredity_ 130: 114–121. \
  - Elferink MG, van As P, Veenendaal T, Crooijmans RP, Groenen MAM (2010). Regional differences in recombination hotspots between two chicken populations. _BMC Genet_ 11: 11. \
  - Peichel CL, Sullivan ST, Liachko I, White MA (2017). Improvement of the threespine stickleback genome using a Hi-C-based proximity-guided assembly. _J Hered_ 108: 693–700. \
  - Lewontin RC (1974). _The Genetic Basis of Evolutionary Change._ Columbia Univ. Press. \
  - Wiuf C, Hein J (2000). The coalescent with gene conversion. _Genetics_ 155: 451–462. \
  - Callaghan CT, Nakagawa S, Cornwell WK (2021). Global abundance estimates for 9,700 bird species. _PNAS_ 118: e2023170118. \
  - Greenspoon L, Krieger E, Sender R et al. (2023). The global biomass of wild mammals. _PNAS_ 120: e2204892120. \
  - Ricard D, Minto C, Jensen OP, Baum JK (2012--2023). RAM Legacy Stock Assessment Database v4.63. _Zenodo_ 10357891. \
  - Yang ZJ et al. (2026). Dynamics of daily vertical migration in mesopelagic fish communities across the Southern Ocean. _Proc. R. Soc. B_ 293: 20252264. \
  - Formenti G et al. (2026). The Vertebrate Genomes Project Phase I: a global reference genome resource. _bioRxiv_ 2026.06.24.732306. \
  - VGP (2025). vgp-trees: trees related to VGP (ROADIES v1.1.16b). #link("https://github.com/VGP/vgp-trees")[github.com/VGP/vgp-trees]. \
  - Upham NS, Esselstyn JA, Jetz W (2019). Inferring the mammal tree: species-level sets of phylogenies for questions in ecology, evolution, and conservation. _PLOS Biology_ 17: e3000494. \
  - McTavish EJ et al. (2025). A complete and dynamic tree of birds. _PNAS_ 122: e2409658122. \
  - Rabosky DL et al. (2018). An inverse clade-age--richness effect suffices to slow the diversification of ray-finned fishes. _Nat. Ecol. Evol._ 2: 1312. \
  - Cole F, Jasin M, Keeney S (2012). Preaching about the converted. _DNA Repair_ 11: 617. \
  - Lesecque Y, Mouchiroud D, Duret L (2013). GC-biased gene conversion in yeast is specifically associated with crossovers: molecular mechanisms and evolutionary significance. _Mol Biol Evol_ 30: 1409--1419. \
  - Liu H et al. (2017). Tetrad analysis in plants and fungi finds large differences in gene conversion rates but no GC bias. _Nat Ecol Evol_ 1: 1650. \
  - Halldorsson BV et al. (2016). The rate of meiotic gene conversion varies by sex and age. _Nat Genet_ 48: 1377--1384. \
  - Williams AL et al. (2015). Non-crossover gene conversions show strong GC bias and unexpected clustering in humans. _eLife_ 4: e04637. \
  - Narasimhan VM et al. (2017). Estimating the human mutation rate from autozygous segments reveals population differences in human mutational processes. _Nat Commun_ 8: 303. \
  - Boman J, Mugal CF, Backström N (2021). The effects of GC-biased gene conversion on patterns of genetic diversity among and across butterfly genomes. _Genome Biol Evol_ 13: evab064. \
  - Clessin A, Joseph J, Lartillot N (2025). Evolution of GC-biased gene conversion by natural selection. _Genetics_ 230: iyaf111. \
  - Clément Y, Sarah G, Holtz Y et al. (2017). Evolutionary forces affecting synonymous variations in plant genomes. _PLOS Genet_ 13: e1006799. \
  - Galtier N, Roux C et al. (2018). Codon usage bias in animals: disentangling the effects of natural selection, effective population size, and GC-biased gene conversion. _Mol Biol Evol_ 35: 1092–1103. \
  - Browning SR, Browning BL (2025). Estimating gene conversion rates from population data using multi-individual identity by descent. _Am J Hum Genet_. \
  - Masaki N, Browning SR (2025). Modeling the length distribution of gene conversion tracts in humans from the UK Biobank sequence data. _PLOS Genetics_ 21: e1011951. \
]
