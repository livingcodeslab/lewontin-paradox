= Methods

== Notation

$N_e = pi \/ (4 mu)$ uses total within-individual diversity;
$N_(e,c o) = pi_(c o) \/ (4 mu_(c o))$ uses
$pi_(c o) = (n_(A T) + n_(C G)) \/ n_"aligned"$, and $N_(e,c o r e)$
restricts it to the orthologous core. By default $mu = mu_(c o) = 10^(-8)$.
None calibrates demography: tract coupling can affect GC-conserving
genealogies without direct bias. Model $pi_(W/S) = E[2f(1-f)]$ is
heterozygosity per W/S site; survey $pi_(c h)$ is GC-changing mismatch
density per aligned core column (Supplementary Fig. S29).

== Paired assemblies and the aligned core

Each pair is assigned to one individual by project, species and
haplotype records. Of 528 candidate pairs, 493 match specimen identifiers
(ToLIDs) in both names; 35 lack a comparable identifier in at least one
name. BioSample identifiers were not compared. FastGA aligned directions
separately at defaults with `-pafx`. Census analyses filtered raw pairwise
mapping format (PAF) files with SweepGA `--num-mappings 1:1`; tract analyses
greedily kept records disjoint on both assemblies in descending score
order (Supplementary Methods).

CIGAR counts and denominators omit runs of at least 20 consecutive
mismatches. SNV estimates average available directions (`analysis/vgp500_pi.py`);
tract statistics weight directions, then pairs, by eligible focal sites.
Median relative SNV discrepancy across reciprocal pairs was 2.92%
(Supplementary Fig. S7). Primary and alternate paths give local phase,
but collapse, polishing and misassembly can distort differences @rhie2021.

We classify 1 Mb windows in each direction: orthologous core at or below
2× the species' median mismatch density; fast fringe above it with
transition fraction within 0.05 of the low-density baseline; otherwise
transversion-heavy high divergence (`junk`). We report aligned fractions,
$pi$, transition fractions and class ratios by compartment rather than
excluding windows (amendment A4; `analysis/two_compartment.R`).

== Census sizes and survey fits

Global census estimates come from bird and land-mammal abundance models
(#cite(<callaghan2021>, form: "prose")\; #cite(<greenspoon2023>, form: "prose")),
stock biomass (RAM Legacy v4.63; #cite(<ricard2023>, form: "prose")) divided
by adult mass, and literature totals from IUCN assessments. Mass comes
from Myhrvold et al. (2015), FishBase, GBIF and targeted literature. We
record sources, flag conversions and keep sub-global values off the
census axis (`results/vgp500/v1`).

The fit in @fig_pi_vs_nc uses the 275 census-bearing entries with legacy
core estimates: 99th-percentile loss on total core $pi$, a $u delta$ grid
and entry weights $log_(10) N_c$. Its asymptote is
$A = mu \/ (u delta) = 0.0149729$; half-height is at
$N_c = A \/ (4 mu) = 374,322$. Here $u delta = 6.68 times 10^(-7)$ describes
the bend, not a molecular rate. The same procedure on $pi_(c h)$ gives
$u delta = 8.21 times 10^(-7)$ (Supplementary Fig. S29). The historical
$L = 0.0165$ is the maximum in the screened census sample plus a margin,
not a fitted limit.

Exploratory log–log quantile regressions have free intercepts and slopes,
equal entry weights and no phylogenetic covariance. Total and component
slopes are neither additive nor independent replications: separate fits
share the same genomes. Half-decade bins have at least four entries and are weighted by size. The
survey uses core values for flagged entries, whole-alignment values for
other entries with compartments, and original SNV estimates otherwise.
Screened core maxima are exploratory (“Independent checks on the upper edge”).

The official VGP Phase 1 tree (#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees];
ROADIES v1.1.16b, 123,141 deep-mode gene trees reconciled by constrained
ASTRAL-Pro3, 581 tips) matches 512 of 514 named labels after synonym
reconciliation (99.6%; map with results). Independent contrasts use
branch lengths in expected substitutions per site; regressions through
the origin use total core diversity (Supplementary Table S20) and core
components (192 screened entries; 82 at $N_c > 10^7$). Dated class trees
serve only the whole-genome sensitivity (mammals: #cite(<upham2019>, form: "prose")\;
birds: #cite(<mctavish2025>, form: "prose")\; ray-finned fishes:
#cite(<rabosky2018>, form: "prose")).

== Conversion and the census substitution

Pedigree and autozygous exome conversion rates (#cite(<halldorsson2016>, form: "prose")\;
#cite(<narasimhan2017>, form: "prose")) are denominator-specific sensitivities,
not a confidence interval. Coverage $u$ and informative-event GC
transmission $1/2 + delta$ share ascertainment; $d = u delta$ gives the
excess per W/S heterozygote per generation without a diploidy factor.
A converted marker is a non-Mendelian allele in a tract; a gamete is one
of four meiotic products. Marker fractions and meiosis counts need
rescaling. Coverage and conditional bias are assumed to combine over
the sampled contexts; bias varying by sex, age, sequence or tract
length would require a weighted model rather than the single product. The exome study measures total coding mutation per base per
generation; GC-to-AT is a scenario input.

Under $N_e := N_c$, the tightest one-sided W/S envelope takes
$u delta = min_i (mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)))$ if positive.
No positive fit covers all entries: $pi_(c h) > 4 N_c mu$ in 33 entries
(20 screened). Removing those 33 leaves 242 entries. Their
$u delta = 3.35 times 10^(-7)$ is 4.2-fold below the central product;
their W/S scale 0.0298 is 4.2-fold above the central scale 0.0071.
At $N_c >= 10^7$ the tight fit is $u delta = 8.23 times 10^(-7)$ (82
screened entries; all 109 give the same value), binding on _Peromyscus
maniculatus_ ($pi_(c h) = 0.012145$ at $N_c = 4.0 times 10^8$), with W/S
ceiling $mu \/ (u delta) = 0.01215$. This is consistent with the height
budget, not an independent estimate: the high-census arm constrains
$mu \/ (u delta)$, and the substitution remains an assumption even there. Freeing both parameters for total core $pi$
gives $A = 0.01646$ only at about 387 times the measured mutation scale
and 168 times the central bias product: non-identifiability, not support
(“Census-axis substitution details”; `analysis/central_gbgc_fit.py`).

== Tract-sharing opportunity

`analysis/vc_count_tract.c` sorts sites query-forward within contigs.
For each GC-conserving heterozygote it bins the nearest W/S distances on
both sides jointly: 24 logarithmic bins (four per decade) plus an edge
bin, retaining sites with one or no neighbour. Directional `matches`,
`mismatches` and `target_cols` must match `.complete.json`. The regression
test uses a shuffled, mixed-strand, two-contig alignment with a full-core
mask; interleaved contigs are rejected. For core estimates both focal
sites and neighbours must pass the current-PAF masks. Per-species
values are conserving-site-weighted means of $q(a,b)$.

The human noncrossover mixture (#cite(<masaki2025>, form: "prose")) has
geometric means 16.9 and 724.7 bp and long-event fraction 0.00525.
`analysis/tract_opportunity.R` reuses the histogram across length models.
Event fractions $f_j$ and means $m_j$ give reach
$K(d) = sum_j w_j (1 - 1 \/ m_j)^d$, which combines the component means
with length-biased weights $w_j = f_j m_j \/ sum_k f_k m_k$.
Four tract models are retained: human two-component, short-only,
long-shift and mean-only.
For flank distances $a$ and $b$, $q_"both" = K(a+b)$ and
$q_"any" = K(a) + K(b) - K(a+b)$; absent flanks contribute zero. The
two-sided statistic is a model-based lower bound missing same-side
multiples.
The Poisson benchmark takes independent exponential flank distances at
matching whole-genome or core GC-changing heterozygosity $rho$. With
$z_j = rho \/ (rho - log(1 - 1 \/ m_j))$, the any-side and two-sided
references are $sum_j w_j (2 z_j - z_j^2)$ and $sum_j w_j z_j^2$:
both flanks share one component. Co-coverage is not transmission and
uses no plateau parameters. The `?` entry is coloured as a mammal only
for display.

== Directional exposure and local phase

On the same core masks, orient $D_i(T) = a_i sum_(j in T) s_j$ to W
($a_i = -s_i$) at W/S sites and to the query ($a_i = 1$) otherwise:
$s_j = +1$ for query G/C, $-1$ for target G/C, and zero for GC-conserving
differences. Sign and bounded responses require tracts within one
unmasked, ungapped core run. Missing or ambiguous bases, indels, non-core
windows and record boundaries break runs. Complete sites require at least
two accepted draws per positive-weight component (16 attempts each).
Censoring defines the estimand without changing length weights. Across
classes, attempt-weighted retention is 77% for the short component, 16%
for the long component and 74% for the 20.6-bp component. Human-mixture
median complete fractions are 46% for GC-conserving sites (entry range
7--77%) and 53% for W/S sites (9--81%).

The run-local linear response
$B_i^"lin" = a_i sum_(j in "run"(i)) s_j K(|x_i - x_j|)$ includes the focal
position and omits unseen sequence without rejecting kernel mass beyond
the run. Reinforcement averages observed-minus-null contrasts over W/S
sites within each equally weighted entry. We analyse 125 maternal/paternal
or haplotype 1/2 pairs separately from 302 pseudohaplotype pairs (both
flagships) and 100 other pairs.

The null shuffles signs within blocks of 20 consecutive W/S variants
inside 5-Mb genomic blocks, preserving positions, regional GC counts
and focal genotype. Within each pair and direction, reinforcement
resamples identical blocks for raw observed and null sums. See
“Directional exposure of individual alleles” and “Haplotypic reinforcement
of the focal GC allele” (Supplementary Results; `analysis/phase2/README.md`).

== Pre-registration and amendments

The survey plan was pre-registered
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration.md")[docs/vgp500_preregistration.md])
and amended in a dated supersession packet
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration_amendment_2026-12-12.md")[docs/vgp500_preregistration_amendment_2026-12-12.md]);
the original plan remains available. It specified a test of the
high-census segment slope. The amendment reports a separate test of
the binned 90th percentile across the survey ($+0.0655$ per decade,
$p=0.006$), so the original prediction remains unconfirmed. The
amendment also records the factor-of-two correction, the
pairwise-asymmetry change, the revised handling of flagged alignments
and the GC3 and PSMC analyses; the local-phase and reinforcement
analyses are exploratory.

== Formalisation and reproducibility

Lean 4 checks the stationary-mean W/S bound and model algebra, including
partial phase randomisation, mutation and the neutral low-mutation
baseline. `PhaseReversal.lean` proves orientation invariance only for a
stipulated per-mismatch resolution probability. The library does not
prove sequence-dependent D-loop survival, preferential transmission of
GC-richer tracts or an all-class ceiling (“Formalization”, Supplementary
Methods).

Data and code are listed under Data availability. AI agents implemented
and ran code under author direction; synthetic permutation tests,
boundary checks and corrected reruns are documented in `docs/ai-use.md`.
