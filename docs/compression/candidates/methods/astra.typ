= Methods

== Paired assemblies

We estimated heterozygosity from assemblies assigned to one individual
by project, species and haplotype records, not BioSample identifiers.
Assembly names shared specimen identifiers (ToLIDs) in 493 of 528
candidate pairs; 35 lacked comparable identifiers. Collapse, polishing
and misassembly can mask or mimic differences between locally phased
primary and alternate paths @rhie2021.

We filtered raw directional FastGA alignments (defaults, `-pafx`) with
SweepGA `--num-mappings 1:1` for census comparisons. For tracts we
accepted records by descending score, rejecting overlaps on either
assembly (Supplementary Table S17).
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/vgp500_pi.py")[Pair estimates]
average directional SNV densities after excluding runs of at least
20 CIGAR mismatches from numerator and denominator. Absolute reciprocal
differences divided by pair means had median 2.92% (Supplementary Fig. S7).

In each direction the
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/two_compartment.R")[orthologous core]
comprised 1 Mb windows with mismatch density at most 2× the species
median. Denser windows formed the fast fringe if their transition fraction
lay within 0.05 of the low-density baseline, otherwise the transversion-rich
high-divergence compartment. Amendment A4 replaced flag-and-exclude with reporting
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv")[compartment fractions],
$pi$, transition fractions and class ratios by species.

Triage retained 463 of 515 survey labels (527 pairs), 279 with census
estimates and 275 also with legacy compartments (Supplementary Methods,
“Sample accounting”).

== Notation

$N_e=pi \/ (4 mu)$ and $N_(e,c o)=pi_(c o) \/ (4 mu_(c o))$ (core:
$N_(e,c o r e)$) are proxies, not independent demographic estimates.
Here $pi_(c o)=(n_(A T)+n_(C G)) \/ n_"aligned"$ and, by default,
$mu=mu_(c o)=10^(-8)$. GC-conserving sites escape direct single-site
bias but can inherit linked effects. $pi_(W\/S)=E[2f(1-f)]$ measures
W/S-site heterozygosity; $pi_(c h)$ counts GC-changing mismatches per
aligned core column.

== Census fits

#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1")[Census estimates]
came from global bird #cite(<callaghan2021>) and land-mammal
#cite(<greenspoon2023>) abundance models, IUCN assessment totals and RAM Legacy
v4.63 stock biomass #cite(<ricard2023>) divided by adult mass (Myhrvold
et al. 2015, FishBase, GBIF and targeted literature). We recorded
sources, flagged conversions and kept sub-global estimates separate.

Across 275 entries we minimised 99th-percentile loss for
$H(N_c)=4 mu N_c \/ (1+4 mu N_c \/ A)$ over a grid of $u delta=mu \/ A$,
weighting by $log_(10) N_c$. Total core diversity (@fig_pi_vs_nc) gave
$A=0.0149729$, half-height at $N_c=A \/ (4 mu)=374,322$ and
$u delta=6.68 times 10^(-7)$, a descriptive rather than molecular
parameter. The
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/ceiling_quantile_fit.py")[W/S fit]
gave $u delta=8.21 times 10^(-7)$ and a 1.22% upper scale for $pi_(c h)$
(Supplementary Fig. S29). The legacy $L=0.0165$ adds a margin to the
census sample's core maximum.

Exploratory log–log quantile regressions used equal weights, free
slopes and intercepts, and no phylogenetic covariance. Separate total
and component slopes on the same genomes are neither additive nor
independent replications. Leave-one-out distinguished named subspecies.
We weighted half-decade bins by size (minimum four entries), separating
screened cores from survey estimates (core if flagged, whole alignment
otherwise where compartments existed; Supplementary results on
upper-edge checks).

The #link("https://github.com/VGP/vgp-trees")[VGP Phase 1 tree]
(ROADIES v1.1.16b deep mode, 123,141 gene trees, constrained ASTRAL-Pro3,
581 tips) matched 512 of 514 named labels (99.6%) after synonym
reconciliation. We regressed independent contrasts through the origin
(branch lengths: expected substitutions per site) for total core
diversity (Supplementary Table S20) and its
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1/pgls")[components]
(192 screened species, 82 with $N_c > 10^7$). Dated mammal #cite(<upham2019>),
bird #cite(<mctavish2025>) and ray-finned fish #cite(<rabosky2018>) trees
served only as whole-genome checks.

== Conversion and census substitution

Conversion rates per base per generation differ in ascertainment and
denominator: Icelandic pedigrees $7.0 times 10^(-6)$ #cite(<halldorsson2016>),
autozygous exome segments $8.75 times 10^(-6)$ #cite(<narasimhan2017>).
These are sensitivity endpoints, not replicates or confidence limits.
The exome study estimated total coding mutation, not our assumed GC-to-AT rate.

A converted marker records a non-Mendelian allele in one tract; a gamete
is one of four meiotic products. Marker fractions and meiotic counts
require rescaling to W/S heterozygote coverage $u$ per generation.
Assuming matched ascertainment, $d=u delta$ needs no diploidy factor;
sex-, age-, sequence- or tract-length-dependent bias requires weighting.

Assuming $N_e := N_c$, the tightest
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/central_gbgc_fit.py")[W/S envelope]
takes $u delta=min_i (mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)))$.
No positive fit covers all entries: $pi_(c h)>4 N_c mu$ in 33 species.
The remaining 242 give $u delta=3.35 times 10^(-7)$, 4.2-fold below
the central estimate, hence $mu \/ (u delta)=0.0298 approx 4.2 times 0.0071$.
At $N_c >= 10^7$, _Peromyscus maniculatus_ ($pi_(c h)=0.012145$,
$N_c=4.0 times 10^8$) sets $mu \/ (u delta)=0.01215$, not the rates
individually (Supplementary results, “Census-axis substitution details”).
The free
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv")[total-core envelope]
gives $A=0.01646$ only at $mu=3.87 times 10^(-6)$ and
$u delta=2.35 times 10^(-4)$ ($approx 387$ and $168 times$ measured
scales), indicating non-identifiability.

== Tract-sharing opportunity

At GC-conserving heterozygotes we jointly binned nearest W/S flanking
distances $(a,b)$ (24 logarithmic bins, four per decade, plus an edge bin).
Models shared histograms. We weighted directions then pairs by eligible
focal-site counts. Rebuilt core masks covered focal sites and neighbours
(Supplementary Methods).
Figures 3 and S21 colour `?` (_Callospermophilus lateralis_) as mammalian
without regrouping it.

We sorted sites in query-forward order, rejecting reappearing contigs.
Directional match, mismatch and target-column counts had to match
`.complete.json`. A
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/test_vc_count_tract.sh")[synthetic test]
used shuffled mixed-strand records on two all-core contigs.

The human noncrossover model #cite(<masaki2025>) mixes geometric lengths
with means $m_j$ of 16.9 and 724.7 bp (long-event fraction 0.00525).
Event fractions $f_j$ give length-biased weights $w_j=f_j m_j \/ sum_k f_k m_k$
and $K(d)=E[(L-d)_+] \/ E[L]=sum_j w_j (1-1 \/ m_j)^d$, where
$x_+=max(x,0)$. Terms involving absent flanks vanish in
$q_"both"=K(a+b)$ and $q_"any"=K(a)+K(b)-K(a+b)$.

The Poisson benchmark uses independent exponential distances at matching
whole-genome or core W/S density $rho$. For $lambda_j=-log(1-1 \/ m_j)$
and $z_j=rho \/ (rho+lambda_j)$, $q_"any"^0=sum_j w_j (2 z_j-z_j^2)$
and $q_"both"^0=sum_j w_j z_j^2$. We square within components because
both flanks share one tract. Neither calculation uses upper-edge parameters.

== Local phase

We analysed 125 maternal/paternal or haplotype 1/2 pairs separately from
302 pseudohaplotype and 100 other pairs. At W/S sites $s_j=+1$ for
query S and $-1$ for target S, otherwise zero.
We oriented $D_i(T)=a_i sum_(j in T) s_j$ to W ($a_i=-s_i$) or,
at GC-conserving sites, the query ($a_i=1$).

For sign and bounded responses we attempted 16 covering tracts per site
per component. At least two per positive-weight component had to fit
inside one record's unmasked, unambiguous, ungapped core run.
Censoring defines the estimand; $w_j$ remain fixed.
Draw retention by component mean was 77% (16.9 bp), 16% (724.7 bp)
and 74% (20.6 bp). Median human-model completeness was 46% for
GC-conserving sites (7--77%) and 53% for W/S sites (9--81%).

The run-local linear sum $B_i^"lin"=a_i sum_(j in "run"(i)) s_j K(|x_i-x_j|)$
includes the focal site without discarding overhanging kernel mass.
The local null permutes signs among 20 consecutive W/S variants within 5-Mb
blocks, preserving positions, regional GC counts and focal genotype.
Within pair and direction we bootstrapped paired observed and null
block sums (1,000 reinforcement replicates; 200 for other exposures;
Supplementary results on reinforcement and exposure).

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

== Proofs and reproducibility

Lean 4 checks the stationary-mean bound on expected W/S-site heterozygosity,
tract and passenger algebra, and orientation invariance only for stipulated
per-mismatch probabilities. It does not establish sequence-dependent D-loop
survival, preferential transmission of GC-richer haplotypes or an
all-class ceiling (Supplementary Methods, “Formalization”).

Author-directed AI coding agents implemented and ran analyses
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/ai-use.md")[`docs/ai-use.md`]).
We tested local permutation on synthetic data, checked alignment
boundaries and reran
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/phase2/README.md")[corrected analyses].
See Data availability for code and inputs.
