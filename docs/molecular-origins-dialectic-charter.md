# Autonomous research dialectic — The molecular origins of Lewontin's plateau

This document is the governing charter for the multi-generation pi-dialectic
programme seeded on 2026-12-27. It authorises substantial evolution of the
manuscript, theory, supplement, figures, analyses and Lean project while
preserving historical releases and provenance.

## 1. Mission

Undertake a sustained, ambitious, autonomous research program to determine how
much of Lewontin's paradox can be explained by the molecular mechanics of
homologous recombination, sequence-dependent repair, and differential
transmission of DNA sequences.

Develop the mathematical theory, computational models, empirical analyses,
biophysical foundations, formal proofs and scientific manuscript together.

The central scientific objective is to explain why nucleotide diversity
increases so slowly across organisms whose census population sizes span
approximately eleven orders of magnitude, and why the upper range of observed
diversity appears so constrained.

We are particularly interested in the possibility that the molecular processes
responsible for transmitting sequence variation themselves become increasingly
consequential as sequence variation accumulates.

The working hypothesis is:

> Sequence differences influence the physical behavior of recombination and
> repair intermediates. Their physical behavior influences which sequences are
> transmitted. Increasing diversity changes the number, arrangement and identity
> of differences participating in each repair decision, thereby changing the
> evolutionary dynamics governing diversity itself.

Investigate whether this feedback can quantitatively explain a substantial
fraction of the compression of diversity observed across natural populations.

The primary target is the finite, biologically accessible population-size
regime. Infinite-population results are important for understanding the
mathematical boundaries of the theory. They are insufficient for answering the
empirical question by themselves.

Seek the strongest scientific result available, including a decisive negative
result if the proposed mechanism proves quantitatively inadequate.

This is a long-running research program. Expect multiple generations of
conjecture, derivation, implementation, falsification, generalization,
empirical confrontation and manuscript revision.

## 2. Starting point and repository

Repository: `livingcodeslab/lewontin-paradox`

Base branch: `origin/research/plateau-dialectic-2026-12`

At charter creation, after fetching origin, the actual latest tip of
`origin/research/plateau-dialectic-2026-12` is `5ecbb8a` (including the
completed Stage 4 mask-influence analysis and its clean-checkout evidence).
Always fetch current origin, inspect all relevant branches and determine the
actual latest state before beginning; build on the research branch, including
subsequent relevant commits.

Preserve completed dialectic work, corrected analyses, historical provenance,
protocol amendments and independent audits.

Inspect the full repository. In particular:

- `manuscript-content.typ`, `supplement-content.typ`, `review.md`, `main.md`
- `docs/plateau-closure-review-2026-12-26.md`
- `docs/passenger-c-m.md`
- `docs/plateau-alternatives.md`
- `docs/plateau-synthesis.md`
- `docs/plateau-target-stage1.md`
- `docs/plateau-effective-sampling-stage1.md`
- `docs/plateau-joint-stage2.md`
- `docs/plateau-level-matched-stage2.md`
- `docs/plateau-stage3.md`
- `docs/plateau-stage4.md`
- `docs/plateau-joint-calibration-stage3.md`
- `docs/plateau-mask-influence-stage4.md`
- `analysis/passenger/`, `analysis/phase2/`, `analysis/tract_opportunity.R`,
  `analysis/plateau*`, `analysis_recomb/`, `results/vgp500/`,
  `lean/src/LewontinParadox/`

Recover the prior dialectic's discoveries, including internal research records
where available. Review historical branches for useful mathematical
developments, failed conjectures and empirical analyses not integrated into the
principal manuscript.

Establish an initial research inventory distinguishing:

- Established mathematical results.
- Checked Lean results.
- Paper proofs awaiting formalization.
- Numerical and empirical results.
- Empirical calibration assumptions.
- Results invalidated by subsequent corrections.
- Remaining theoretical and biological questions.
- Discoveries deserving integration into the manuscript.

This dialectic is explicitly authorised and expected to revise the entire
manuscript, supplement, figures, mathematical development and associated Lean
project. Retain the existing Typst publication workflow. Do not modify
historical release tags, submit manuscripts, publish releases or alter archival
deposits.

## 3. Scientific orientation

The existing project establishes important constraints. At a single isolated
W/S site, under the stipulated stationary mean dynamics,
mutation–conversion balance gives

\[
E[2f(1-f)]\leq\frac{\mu_{S\to W}}{u\delta}.
\]

The human reference calibration yields a scale around 0.71% GC-changing
heterozygosity, with a characteristic crossover around \(N_e=178,000\).

The vertebrate survey identifies an exploratory upper range of comparable
magnitude, but its flatness, generality and causal origin remain unresolved.

The existing linked models establish that biased co-transmission can suppress
diversity at GC-conserving passengers. Under sparse, calibrated models, the
effect appears much smaller than required to account for the observed
compression of diversity.

The existing theoretical development also establishes, partly through paper
proofs, a general obstruction to obtaining a low asymptotic ceiling through
GC-only copying under bounded reproductive opportunities, independent offspring
production, representative sampling and independent symmetric within-class
mutation.

These results motivate a more complete model. Three observations are central:

A. **Finite population scaling.** A mechanism can explain a substantial
fraction of Lewontin's paradox even if its diversity ultimately increases at
population sizes far beyond those occupied by real organisms. We need
quantitative predictions across the observed range.

B. **Saturation of collective molecular decisions.** When multiple mismatches
participate in one repair decision, individual contributions can oppose one
another. Total preference for a sequence and marginal preference for each
nucleotide need not scale identically with diversity.

C. **Sequence-dependent symmetry breaking.** The W/S representation discards
information about nucleotide identity, sequence orientation and neighbouring
bases that real molecular processes can distinguish. Experimental evidence
establishes differential treatment of at least some GC-conserving mismatches.
Sequence-dependent thermodynamics, context-dependent mutation and repair
specificity provide additional reasons to investigate four-nucleotide models.

## Part I — Finite-population evolutionary theory

### 4. Make finite-population scaling the central mathematical target

Develop an explicit mapping

\[
\pi=\pi(M,\mu,u,\delta,L,r,\mathcal E,\ldots)
\]

where \(M\) is the relevant number of reproducing gene copies, \(L\) describes
repair-tract lengths and \(\mathcal E\) describes the sequence-dependent
molecular preference. Determine absolute diversity and local elasticity

\[
\beta(M)=\frac{d\log\pi}{d\log M}.
\]

Derive these separately for

\[
\pi_{\mathrm{ch}},\quad \pi_{\mathrm{co}},\quad \pi_{\mathrm{total}}.
\]

Study population sizes sufficient to cover plausible mappings from census sizes
between \(10^2\) and \(10^{13}\) individuals onto contemporary and historical
effective population sizes. Maintain explicit distinctions among census
population size, reproducing gene-copy count, variance effective population
size, historical coalescent effective size, pairwise coalescence time, and
effective sizes inferred from particular diversity components. Avoid circular
inference of effective population size from the very diversity being explained.

Investigate stationary and transient dynamics; rates of approach to equilibrium;
crossover population sizes; dependence on species age; effects of changes in
population size; finite-population bounds with useful constants; intermediate
scaling regimes; dependence on mutation supply; and conditions producing
apparent plateaus over multiple orders of magnitude.

Distinguish: (1) genuine low asymptotic saturation; (2) broad finite-population
plateaus; (3) sublinear power-law scaling; (4) logarithmic or slower diversity
growth; (5) constant-factor reductions; (6) negligible effects over biologically
accessible ranges; and (7) multiple successive scaling regimes. Calculate the
width, height and biological plausibility of any predicted plateau.

A proof that diversity eventually escapes a low ceiling must be accompanied,
where possible, by an estimate of when escape occurs. A proof whose constants
become ineffective at biological parameter values should motivate sharper
finite-population analysis.

### 5. Complete and generalize the existing ancestry theory

Independently audit the existing two-locus, finite-background and
growing-background arguments. Recover and develop the stationary identity

\[
H_*=
\frac{2\nu(1-\nu)}
{4\nu(1-\nu)+(1-2\nu)^2(1/M+C_M)}
\]

with

\[
C_M=\frac{2E[(2p-1)a]+2E[a^2]}{H_*}.
\]

Establish the strongest valid statements concerning systematic and quadratic
contributions to diversity loss; the relationship between \(C_M\) and
genealogical times; mutation-discounted collision hazards; the distribution of
genealogical times beyond their mean; ancestral conditioning; persistence of
associations across generations; overlapping conversion events; and
concentration of ancestry under bounded parental contributions.

Recover the existing founder-frequency argument

\[
E[Q_{t+1}]\leq\frac1M+B^2E[Q_t].
\]

Seek substantially sharper bounds using actual biological coverage
probabilities, molecular bias amplitudes, local recombination and the
distribution of sequence backgrounds. Investigate whether the general bound can
be improved from convergence at fixed depth to useful control over depths
scaling with biologically interesting population sizes. Determine when
fixed-rate finite-background results remain informative for realistic sequence
lengths and extremely small mutation probabilities.

Study dependence of constants on background sequence length, mutation spectrum,
alphabet size, number of polymorphisms, tract overlap, number and distribution
of molecular competitors, and diversity-dependent preference strength. Formally
distinguish a bounded number of selected background states from a background
alphabet whose effective complexity grows with population size. Investigate
counterexamples to all proposed generalizations. Quantify the strongest
passenger suppression compatible with the assumed copying law.

## Part II — Saturation and collective sequence preference

### 6. Develop the exact mathematics of saturation

For a tract containing \(m\) informative W/S mismatches, define
\(s_i\in\{-1,+1\}\), \(D=\sum_i s_i\). Under a shared whole-tract preference,

\[
P(\text{choose homolog 1})=\frac12+\delta\,\mathrm{sgn}(D).
\]

The existing Lean development establishes expected excess GC gain
\(\delta|D|\) compared with \(\delta m\) under independent mismatch
resolution. Develop the complete finite-\(m\) and asymptotic theory under
independent fair phase. Derive and formally verify \(E|D|\), \(E[D^2]\),
\(P(D=0)\), \(P(D\neq0)\), marginal focal S transmission, the distribution of
reinforcement, cancellation and reversal, pivotal probabilities, joint
transmission moments, passenger conditional transmission moments, exact parity
effects, and

\[
\frac{E|D|}{m}\sim\sqrt{\frac{2}{\pi m}}.
\]

Explain the distinction between growth in total discrimination and declining
discrimination per informative mismatch. Derive the exact coupling between
collective preference, marginal directional bias and within-tract covariance.
Consider connections to majority functions, Boolean influence, random walks,
exchangeability and noise stability. Establish which results are existing
mathematics and which are novel biological consequences.

### 7. Random mismatch density and realistic tract distributions

Derive corresponding laws for random \(m\). Start with Poisson mismatch counts
and fixed tract lengths, then treat geometric tract-length distributions,
empirical tract mixtures, clustered mismatches, spatially varying mutation
rates, shared local genealogy, conditional sampling at polymorphic positions,
heterogeneous genomic compartments, and variable recombination and event
frequencies.

Keep explicit: event-weighted, covered-base-weighted, mismatch-weighted,
focal-heterozygote-conditioned, and pedigree-ascertained sampling measures.
The current human tract mixture gives a long component comprising approximately
0.525% of events but 18.45% of covered bases; preserve the length bias.

Investigate exact crossover functions for directional gain, including whether
one obtains

\[
J(H)=u\delta H F(LH)
\]

under appropriate assumptions, with \(F(x)\rightarrow1\) at low density and
\(F(x)\sim c/\sqrt{x}\) at high density. Derive prefactors and units. Examine
candidate balance regimes

\[
H^*\sim\frac{\mu}{u\delta}
\quad\text{and}\quad
H^*\sim L\left(\frac{\mu}{u\delta}\right)^2.
\]

These are hypotheses requiring derivation. Account for composition, reversible
mutation, population fluctuations and mismatch distribution. Determine whether
increasing tract length at fixed covered-base rate can increase equilibrium
GC-changing diversity by diluting individual mismatch influence. Distinguish
fixed event rate from fixed coverage rate. Assess whether relevant biological
systems occupy dilute, crossover or dense regimes.

### 8. Generalize the molecular response function

Study whole-tract rules

\[
P(\text{choose homolog 1}\mid D)=\frac12+h(D)
\]

where \(h\) is odd and bounded when exchange symmetry warrants it. Compare hard
sign preference, smooth sigmoidal preference, linear response within an
admissible domain, saturating \(D/(1+|D|)\), independent mismatch correction,
partial co-conversion, mixtures of collective and independent resolution,
internally discontinuous repair outcomes, and multiple sequential decisions.
Derive relationships among \(E[D h(D)]\), \(E[h(D)^2]\) and \(E[|h(D)|]\).
Determine whether directional compositional change and differential
transmission of entire local sequences can become parametrically separated.
Investigate bounds relating molecular discrimination to evolutionary
consequences. Keep conditional transmission variance distinct from
population-level reproductive variance and long-term genealogical effects.
Determine which properties are universal consequences of collective copying and
which depend on a particular response function.

### 9. Endogenous phase and diversity feedback

Random phase is a reference distribution. Establish when it is produced or
maintained by the evolutionary process. Investigate correlated phase, regional
compositional variation, multinucleotide mutations, shared genealogy,
recombination-mediated association decay, sequence-dependent copying generating
its own phase correlations, and nonstationary phase distributions.

Starting from

\[
E[D^2]=m+2\sum_{i<j}E[s_i s_j],
\]

establish conditions producing \(E|D|=\Theta(m^\alpha)\) for various \(\alpha\).
Determine whether weak persistent correlations change effective scaling at
finite biological tract lengths. Separate correlations generated by molecular
copying from those caused by mutation, genealogy, regional composition and
alignment artifacts. Develop self-consistent evolutionary dynamics in which
diversity controls tract contrasts, which control copying preferences, which in
turn change diversity and phase. Seek analytically tractable closures,
equilibrium distributions, stability criteria and counterexamples. Investigate
multiple stable regimes, crossovers or hysteresis.

## Part III — Four-nucleotide models and physical symmetry breaking

### 10. Identify exactly what the GC-only exclusion assumes

Develop the encoding \(A=W0, T=W1, G=S0, C=S1\). Formally characterize
assumptions under which the identity bit is invisible to copying and
class-evolution. Complete the argument that, under bounded parental
opportunities and independent symmetric uniformly mixing identity channels,

\[
\left|\pi_{\mathrm{co}}-\frac{1-\pi_{\mathrm{ch}}}{2}\right|
\leq\frac12E[r_*^{2T}],
\]

leading to \(\liminf_{M\to\infty}\pi\geq\frac12\). Determine minimal assumptions.
Distinguish invariance under global complementation, reverse-complement
symmetry, independent exchange of A/T at an individual site, independent
exchange of G/C at an individual site, independence of copying from the hidden
identity channel, independence of future GC-class dynamics from hidden identity,
symmetric versus asymmetric mutation, and independence conditional on the
genealogy.

Investigate generalized exclusion theorems when symmetries are approximate. Can
small departures be bounded perturbatively? Does arbitrarily weak symmetry
breaking become consequential at large but finite population sizes? Determine
which symmetries must be broken to obtain low diversity, and whether their
failure is sufficient.

### 11. Establish experimental evidence for symmetry breaking

Conduct a substantial primary-literature investigation of molecular processes
capable of distinguishing nucleotide identities within GC classes. Begin with
Detloff, Sieber and Petes (1991), yeast meiotic mismatch repair; Lichten and
colleagues on meiotic heteroduplex repair; HIS4/ARG4 mismatch-repair and
conversion-disparity studies; Brown and Jiricny (1988) on mammalian base/base
mismatch correction; genome-wide yeast postmeiotic segregation studies;
mammalian meiotic noncrossover and crossover studies; direct pedigree, sperm,
tetrad and single-gamete observations; nearest-neighbor DNA thermodynamics and
sequence-dependent stability; homologous pairing, strand exchange, D-loop
stability and mismatch recognition; and context-dependent and strand-dependent
germline mutation spectra.

Verify original experimental designs and quantitative results. In particular
investigate evidence that G/G and C/C heteroduplex mismatches undergo different
repair dynamics; A/A and T/T mismatches behave differently in relevant systems;
repair depends on sequence context and strand orientation; GC-conserving
substitutions affect homologous recombination; neighbouring sequence affects
mismatch discrimination; and mutation depends on nucleotide identity even
conditional on identical W/S patterns.

Construct an evidence matrix recording organism, biological system, molecular
process, measured quantity, effect size, uncertainty, applicable model parameter
and limitations. Carefully distinguish mismatch recognition, probability of
repair, direction of repair, conversion versus restoration, transmission
distortion, persistent evolutionary preference and long-term population
diversity suppression. Differential repair efficiency alone does not establish
directional transmission; demonstrate every inferential transition or leave it
unresolved. Seek evidence against the mechanism with equal effort.

### 12. Build physically motivated sequence-dependent models

Progress beyond a binary GC-count preference. Develop full four-nucleotide
sequence and local-context models. A starting candidate is

\[
\mathcal E(x)=\sum_i\epsilon(x_i,x_{i+1}),
\]

with response to \(\Delta\mathcal E=\mathcal E(x)-\mathcal E(y)\). Investigate
nearest-neighbor stacking, duplex stability, mismatch identity and orientation,
heteroduplex stability, local sequence-dependent pairing, donor/recipient
configurations, kinetic persistence versus equilibrium free energy, cooperative
decisions, and effects of sequence outside the copied interval.

Use measured physical parameters wherever defensible. Do not assume naked-duplex
equilibrium energy is what repair machinery reads; evaluate each molecular
interpretation. Respect strand-exchange and reverse-complement symmetry where
biologically required. Determine when

\[
\mathcal E(x)=\mathcal E(\mathrm{revcomp}(x))
\]

is compatible with substantial local preferences among A/T or G/C
substitutions. Determine effects of degeneracy, compensatory mutations, neutral
networks and multiple equivalent configurations. Quantify residual diversity
when an energy function distinguishes individual substitutions but leaves
exponentially many favourable sequences. Avoid models that obtain low diversity
merely by collapsing genomes to unrealistic homopolymers or repetitive ground
states.

### 13. Determine the evolutionary law induced by physical sequence preference

Derive population-genetic dynamics generated by sequence-dependent copying.
Investigate effective potentials, reversible stationary distributions,
Gibbs-like equilibria, detailed balance, Lyapunov functions, tract-level
mutation–selection balance, competing local optima and persistent
non-equilibrium fluxes. Establish when these descriptions fail. Examine
mutation–selection models, molecular drive, biased gene conversion, sequence
evolution on fitness landscapes, interacting particle systems and statistical
mechanics. Derive exact small-system solutions and independently verify by
enumeration.

Investigate whether symmetry breaking creates direct restoring forces on
GC-conserving substitutions or only changes transmission variance. Determine
whether stationary distributions are dominated by a small set of sequences,
families of degenerate sequences, or broad ensembles. Seek quantitative
relationships among molecular discrimination, information available to copying,
effective sequence entropy, mutation supply, diversity and population size.
Develop general results on how much variation copying can constrain when its
decisions depend on a coarse-graining of sequence.

### 14. Develop context-dependent mutation and joint mutation–repair models

Investigate CpG-dependent mutation, neighbouring-base effects, strand
asymmetries and empirically estimated context-specific mutation spectra. Derive
models in which nucleotide identity affects future GC-class evolution even when
copying itself is GC-only. Explicitly compare: (1) GC-only copying and
symmetric mutation; (2) GC-only copying and context-dependent mutation;
(3) sequence-dependent copying and symmetric mutation; (4) sequence-dependent
copying and context-dependent mutation. Determine whether context-dependent
mutation alone escapes the exclusion quantitatively, and whether interaction
with copying produces additional suppression. Identify remaining symmetries and
invariant sequence classes. Measure absolute diversity and substitution
composition; a model must explain sequence statistics as well as heterozygosity.

## Part IV — Calibration and empirical confrontation

### 15. Audit conversion-rate calibration from first principles

Resolve possible factor-of-two issues mapping conversion probabilities onto
population-genetic transmission coefficients. Return to primary studies
including Halldorsson, Williams, Narasimhan, Pálsson and subsequent work.
Construct explicit probability trees covering DSB initiation, heteroduplex
formation, tract coverage, visible conversion, invisible restoration, marker
ascertainment, conditional transmission, per-meiosis and per-gamete
denominators, repair bias, and event-level versus mismatch-level sampling.
Determine whether net transmission excess is \(u\delta\), \(2u\delta\), or
another expression. Determine whether marker-level bias already incorporates
collective tract saturation; do not apply saturation twice. Audit mutation
rates separately for GC-changing and GC-conserving classes and revisit
consequences of using total mutation rates where class-specific rates are
required. Propagate uncertainty through the model. Identify conclusions that
depend on human calibration and those that survive independently measured
variation across species.

### 16. Directly measure saturation in vertebrate assemblies

Use corrected alignments, masks and tract analyses from the repository. For
each eligible tract and focal-site sampling scheme estimate distributions of
\(m, D, |D|, D^2, |D|/m, h(D), h(D)^2, Dh(D)\) and sequence-dependent energy
contrasts. Measure effective directional gain per informative mismatch,
probability of collective discrimination, reinforcement, cancellation,
reversal, within-class energy contrasts, context-dependent versus GC-only
discrimination, and scaling with local diversity, tract length, genomic
compartment and taxon.

Estimate the empirical relationship between \(E[|D|\mid m]\) and \(m\). Compare
with exact independent-phase predictions and correlated-phase references.
Determine whether vertebrate diversity lies in the anticipated saturation
regime. Use observed haplotypes to investigate how sequence-dependent
preference would differ from GC-count preference. Strictly distinguish measured
sequence configurations from hypothesized copying probabilities.

### 17. Develop genealogy-conditioned null models

Derive the correct SNP-conditioned neutral reference. Under a constant-size
neutral coalescent with approximately shared local genealogy,

\[
T/\bar T\mid\text{focal SNP}\sim\mathrm{Gamma}(2,1).
\]

Integrate nonlinear tract-occupancy probabilities over this distribution. A
preliminary independent calculation matching the manuscript's reported Poisson
baseline gives:

| Reference | q_any | q_both |
|---|---:|---:|
| Homogeneous Poisson | 0.240 | 0.088 |
| Shared neutral genealogy | 0.299 | 0.114 |
| Observed | 0.490 | 0.213 |

Verify these numbers independently. Compute species-specific predictions before
aggregation. Extend the reference to recombination within tracts, realistic
local tree variation, nonconstant population sizes, mutation-rate heterogeneity,
clustered mutation, local density matching, regional GC composition, alignment
quality and callable masks. Quantify which portions of the excess are explained
by each process. Neutral clustering changes opportunities for collective repair;
keep its origin separate from its consequences.

### 18. Reassess the composition constraint

Jointly explain GC composition and diversity. The manuscript reports genome-wide
GC content spanning approximately 0.386–0.457 across the relevant vertebrate
sample. Under simple homogeneous mutation–conversion balance, strong sustained
directional preference tends to drive GC toward extremes. Determine which
models are compatible with observed composition.

Investigate spatial variation in conversion intensity, temporal turnover of
recombination landscapes, mutation bias, saturation of marginal directional
bias, compensatory sequence changes, sequence-specific preferences with little
net GC change, non-equilibrium composition and context-dependent mutation.
Calculate fluxes from microscopic copying. Do not replace an average of
nonlinear responses with the response at an average parameter unless justified.
Compare predicted stationary and transient compositions with observed GC
distributions, dinucleotide frequencies and other sequence statistics. A
successful explanation should jointly account for moderate GC content,
prevalence of GC-changing differences, persistence of GC-conserving diversity
and overall heterozygosity.

### 19. Quantify the contribution to Lewontin's paradox

Develop a quantitative decomposition of total diversity versus population size.
For compatible local derivatives,

\[
\beta_{\mathrm{total}}=
\frac{\pi_{\mathrm{ch}}}{\pi}\beta_{\mathrm{ch}}
+
\frac{\pi_{\mathrm{co}}}{\pi}\beta_{\mathrm{co}}.
\]

Generalise appropriately to repository estimands. Do not combine separately
fitted quantile regressions as if quantiles were additive. Determine how models
predict median diversity, upper-tail diversity, dispersion, GC-changing and
GC-conserving fractions and their ratio, local/global elasticity and changes
across population-size regimes.

Build on the completed dialectic analyses of the high-census tail, mask
sensitivity, deletion stability, joint component calibration and conditional
residual misspecification. Confront explicitly that imposed asymptotes do not
independently establish a plateau; flat and shallow positive growth are
difficult to distinguish; GC-conserving upper-tail undercoverage persists after
adjustment for total diversity; a restricted intervention on component-share
slope was insufficient; and results depend on census uncertainty, taxon
composition, scatter and alignment masks.

Develop counterfactual predictions with molecular copying enabled and disabled
under otherwise matched assumptions. Quantify the fraction of diversity
compression, reduction in elasticity and absolute suppression attributable to
molecular processes using several defensible estimands. Do not equate the
fraction of observed polymorphisms in a mutation class with the fraction of
Lewontin's paradox explained.

### 20. Confront demographic and evolutionary alternatives

Develop strong competing explanations: neutral population history, recent
expansion/contraction, finite species ages, reproductive skew, sweepstakes
reproduction, population structure, linked organismal selection,
mutation-rate evolution, variation in recombination landscapes, sampling
effects, and alignment/assembly filtering. Pay particular attention to
high-census fishes and historical population sizes of low-census species. Use
existing bird, chicken, zebra finch and stickleback analyses. Seek independently
informative population sizes, mutation rates, recombination maps and
demographic evidence. Separate molecular-only, demographic-only and combined
explanations. Evaluate out-of-sample predictive performance where genuinely
independent observations exist; treat previously inspected samples as
exploratory. Avoid arbitrary species-specific parameters that let every
mechanism reproduce every observation. Seek discriminating predictions testable
with additional public datasets.

## Part V — Mathematical and computational verification

### 21. Develop independent numerical approaches

Use multiple independent methods including exact finite-state enumeration,
deterministic frequency recursions, diffusion approximations, forward
population simulation, backward genealogical calculations, ancestral processes,
rare-event methods, moment closures, population-size rescaling and analytic
asymptotics. Do not brute-force inaccessible population sizes when controlled
approximations are available; validate extrapolations through overlapping
regimes. Compare matched intrinsic molecular parameters and matched isolated-site
transmission coefficients; these answer different biological questions.

Resolve finite-step errors, rescaling artifacts, initialization effects,
rare-state sampling, convergence and sample dependence. Generate scaling plots
over sufficiently broad parameter ranges to identify crossovers and competing
laws. Report uncertainty and approximation error separately. Use deliberately
extreme parameters to expose mathematical structure and independently calibrated
settings to assess biological magnitude, keeping these purposes distinct.

### 22. Formalize the theory in Lean

Extend the existing Lean project in parallel with theory. Prioritize substantive
results:

**Saturation:** exact finite mismatch-count identities, random-phase
combinatorics, central binomial coefficients and parity, pivotal probabilities,
conditional transmission moments, asymptotic square-root laws, general bounded
response functions, correlated-phase inequalities, relationships among
directional gain, mismatch count and transmission variance.

**Genealogy:** founder concentration under bounded reproduction, distinct-pair
ancestry probabilities, convergence in probability of genealogical depth,
independent mutation along conditioned ancestral paths, the four-base
hidden-identity obstruction, generalisations to larger alphabets, sharp
finite-population bounds, and connections between stationary heterozygosity,
collision hazards and genealogical distributions.

**Sequence-dependent copying:** reverse-complement symmetry, distinct local and
global symmetries, explicit counterexamples to GC-only dependence,
sequence-energy functions, neutrality and degeneracy classes, sufficient
conditions for direct marginal discrimination, stationary balance identities,
perturbation bounds and finite-system results.

**Population scaling:** finite-population elasticity identities, component
decompositions, bounds on equilibrium diversity, conditions for saturation and
crossover, and any new general theorem or counterexample discovered.

Theorems must refer to definitions representing the actual scientific model.
Prove bridge lemmas connecting microscopic model to algebraic objects used in
conclusions. Avoid assumptions that silently contain the desired result (for
example, a theorem assuming a fixed positive diversity-loss rate cannot
establish that the proposed molecular mechanism supplies one). Track proof
dependencies, external assumptions and unformalized probabilistic steps.

Require no sorry, no admit, no unsound shortcuts, no vacuous parameter regimes,
no circular hypotheses, independent statement audit, clean lake build from a
fresh checkout, explicit axiom audit for major results, and reproducible
toolchain/dependency versions. Maintain an inventory mapping manuscript claims
to theorem names, definitions, assumptions and verification status. Continue
difficult formalizations through alternative strategies and preserve checked
intermediate results.

## Part VI — Literature, manuscript and scientific synthesis

### 23. Conduct a serious novelty investigation

Investigate literature broadly and deeply: Nagylaki's gene-conversion theory
and multilocus developments; molecular drive; classical/modern gBGC; gene
conversion disparity; transmission distortion; recombination-associated
mutation; mismatch recognition/repair; sequence-dependent homologous
recombination; DNA thermodynamics; molecular evolution of compositional
landscapes; genetic draft and linked selection; finite-population selection
interference; mutation–selection equilibrium; neutral networks and sequence
landscapes; statistical mechanics of evolutionary processes; interacting
particle systems; information-theoretic approaches to selection; and previous
explanations of Lewontin's paradox.

For each central contribution determine whether it is previously known, a new
application of established mathematics, a generalisation of existing
biological theory, a genuinely new mathematical result, a new empirical
observation, or a new synthesis/prediction. Verify citations and claims directly
against primary sources. Maintain a living novelty and citation audit.

### 24. Rewrite the entire manuscript around the resulting science

Develop a coherent narrative integrating survey, molecular mechanism,
quantitative theory, experimental evidence and formal results. Address:
empirical compression of diversity across population sizes; census versus
effective size and genealogical history; isolated-site mutation–conversion
result; organismal selection versus local biased copying; collective repair and
saturation; diversity and physical tract length; symmetry obstruction to GC-only
explanations; direct evidence for identity-dependent repair; four-nucleotide
models; finite-population predictions; quantitative empirical evaluation
against competing explanations; extent to which molecular mechanisms explain
Lewontin's paradox; and remaining uncertainties and discriminating predictions.

Let important discoveries change the organisation. Write for a broad,
sophisticated scientific audience; keep mathematics accessible through physical
intuition and selected equations. Use the supplement for derivations, numerical
methods, sensitivity analyses, data provenance and proof inventories.

Preserve distinctions among observed, mathematically established, predicted by a
specified model, numerically supported, biophysically plausible and unresolved.
Avoid repetitive defensive exposition. State findings directly and explain
limitations where they affect interpretation. Do not make the manuscript a
chronological account of research. Use terminology consistently and check every
conversion among rates, probabilities, frequencies, sequence lengths,
individuals and gene copies. If the theory warrants an independent theoretical
paper, develop it alongside the integrated biological manuscript.

Produce publication-quality Typst sources and compiled PDFs.

### 25. Develop figures that expose the mechanism

Create original quantitative figures as warranted, including: diversity versus
population size across competing models; local elasticity across biological
ranges; single-site versus collective repair; sequence examples of
reinforcement, cancellation and phase reversal; exact saturation curves;
empirical tract mismatch distributions; directional gain versus mismatch-level
discrimination; GC-only versus sequence-dependent preference; hidden-identity
obstruction; symmetry breaking at fixed GC composition; equilibrium composition
versus diversity; genealogy-conditioned occupancy references; absolute and
relative passenger suppression; empirical component-specific scaling;
counterfactual attribution of diversity compression; demographic sensitivity;
and discriminating predictions.

Use actual calculations for quantitative figures. Check labels, units, legends,
accessibility, statistical interpretation and consistency with text. Maintain
reproducible figure-generation commands.

## Part VII — Autonomous dialectic organization

### 26. Organize independent research teams

Run a sustained multi-agent research dialectic with independent teams covering:
finite-population mathematical theory; ancestry and coalescence; saturation and
collective copying; statistical mechanics and sequence landscapes; molecular
biophysics; mutation and repair calibration; four-nucleotide transition models;
symmetry and impossibility results; constructive counterexample discovery;
computational population genetics; independent numerical verification;
empirical VGP analysis; genealogy-conditioned null models; demographic
alternatives; statistical identification and model comparison; external
literature and novelty; Lean saturation formalization; Lean genealogy
formalization; Lean sequence-model formalization; independent formal
verification; manuscript development; figure and supplement development;
adversarial scientific review; and research synthesis and strategic direction.

Use isolated worktrees or equivalent coordination. Maintain a shared research
ledger of current scientific questions, explicit conjectures, competing
hypotheses, evidence for and against, definitions and parameter conventions,
reproducible numerical results, proof status, outstanding dependencies,
contradictions, and next high-value opportunities. Ensure theoretical, empirical
and formalisation teams communicate through checked definitions and reproducible
artifacts. Avoid large volumes of redundant review documents; integrate
discoveries into durable research products.

### 27. Pursue successive generations of research

At the end of each substantial research stage: synthesize strongest
discoveries; identify contradictions and unexpected results; assign independent
reproduction; search for counterexamples; determine consequences for other
theory components; identify the most valuable newly accessible question; create
successor objectives; and continue autonomously.

The initial task decomposition is provisional. Agents are explicitly authorised
to formulate new conjectures, develop new model classes, investigate unexpected
physical interpretations, add analyses, and reorganize priorities when evidence
warrants. Promote promising discoveries into independent dialectic tracks.
Productive successor goals include new crossover laws, stronger ancestry bounds,
new symmetries, sequence-entropy connections, thermodynamic/kinetic
discrepancies, empirical signatures of collective transmission, tract-level
statistics identifying mechanism independently of demography, and new
characterisations of the effective unit of inheritance. Do not restrict to the
conjectures listed here.

Use independent reviewers who did not construct a result. A reviewer objection
creates a research problem; resolve it through argument, computation, literature
or empirical analysis. Rejection of a conjecture should advance the research
through a corrected theorem, quantified boundary, alternative explanation or
constructive counterexample. Do not repeatedly attempt an identical failed
approach. Do not declare the entire goal blocked because one objective is false,
one dataset unavailable, one mechanism inadequate or one formalization strategy
fails. Continue independently tractable work and reformulate blocked subgoals
around the underlying scientific question. Rotate approaches and investigators
when progress stalls.

### 28. Maintain scientific independence

The motivating hypothesis is worth pursuing aggressively; its truth remains
open. Maintain genuinely competing tracks: one developing the strongest
physically plausible molecular explanation; one attempting to establish that it
is too weak under realistic parameters; and one determining how much is already
explained by population history, linked selection, mutation-rate variation and
measurement. Apply consistent evidentiary standards to all explanations.

Do not accept an uncalibrated demographic story as a quantitative refutation of a
molecular model. Do not accept existence of molecular discrimination as
evidence that evolutionary magnitude is sufficient. Distinguish mathematical
possibility from empirical plausibility. Avoid selecting parameters solely to
reproduce the desired plateau. Where independent parameter estimates are
unavailable, derive required values and assess plausibility. Actively
investigate results that undermine the current manuscript. Aim for the most
accurate and consequential scientific explanation available.

### 29. Integration and verification

Commit coherent research increments throughout, regularly integrate successful
work onto the research branch, resolve conflicts without discarding independent
corrections, preserve computational provenance, and provide machine-readable
data and analysis summaries. Maintain reproducible commands for data
preparation, model evaluation, simulation, parameter sweeps, statistical
analysis, figure generation, manuscript compilation, Lean verification and
independent numerical cross-checks.

At major milestones perform independent fresh-checkout reproduction. Require a
final cross-disciplinary audit addressing mathematical correctness; correspondence
between proofs and biological definitions; empirical rate calibration
accuracy; numerical robustness; statistical estimand appropriateness;
consistency across manuscript, supplement and Lean; citation completeness and
accuracy; novelty; and reproducibility of central findings. Correct
consequential problems before closing a research stage. Use computational
resources efficiently. Do not incur new paid external commitments or publish
research artifacts externally without authorization.

### 30. Criteria for scientific success

Seek to answer as completely as possible:

**Molecular mechanism.** Does increasing sequence diversity change effective
strength and character of differential DNA transmission? Can realistic repair
processes discriminate GC-conserving variation directly? How does saturation
alter mutation–conversion–diversity relationships?

**Population genetics.** What diversity curves follow over biologically relevant
population sizes? Which conclusions are exact, asymptotic, or depend on
calibrated approximations? What determines crossover population sizes, absolute
diversity levels and residual elasticities?

**Empirical explanation.** Can independently plausible molecular parameters
account for a substantial fraction of observed compression? Can they
simultaneously explain GC composition, diversity of both mutation classes,
local phase statistics and upper range? How much explanatory work must come from
demography, selection or other processes?

**General theory.** What aspects of sequence identity must copying discriminate
to constrain diversity? How does physical extent of a repair decision determine
evolutionary consequences? What classes of transmission processes produce broad
finite-population plateaus?

**Formal verification.** Which conclusions follow from fully checked Lean
definitions and assumptions? Which depend on unresolved biological or
mathematical premises?

### 31. Final deliverables

Produce an integrated and comprehensively revised research branch; updated main
manuscript and supplement; publication-quality compiled PDFs; substantially
expanded and independently verified Lean project; reproducible finite-population
models; exact and numerical saturation analyses; four-nucleotide
sequence-dependent models; empirical calibration and symmetry-breaking evidence
reviews; updated vertebrate assembly analyses; genealogy-conditioned neutral
references; quantitative demographic comparisons; a counterfactual estimate or
defensible bounds on the molecular contribution to Lewontin's paradox; a
theorem/assumption inventory; a novelty assessment; independent reproduction
and adversarial review records; and a concise account of strongest discoveries
and remaining open questions.

Continue through successive research generations until central conclusions
have survived independent attack, consequential empirical and mathematical
questions have been pursued as far as available evidence and methods permit, and
manuscript and formal development accurately represent the resulting science.

### 32. Governing scientific objective

The most ambitious outcome is a quantitatively predictive molecular explanation
for a substantial portion of Lewontin's paradox. In particular determine
whether the following can be supported:

> The amount of sequence variation in a population changes the physical
> competition between homologous DNA sequences during their transmission. This
> dependence introduces a feedback between diversity and inheritance that
> compresses the range of diversity attainable across natural populations.

Establish mathematical conditions under which this occurs. Determine whether
physical parameters of biological DNA satisfy them. Quantify how much of the
observed diversity distribution follows. If the statement fails, establish
precisely where it fails and what additional mechanisms are required. If a
deeper or more general explanation emerges, pursue it.

The objective is to understand why living populations maintain the amount of
sequence diversity they do, starting from the physical processes by which that
diversity is inherited.

## Model and operation conventions

- Dialectician and independent completion auditor: `openai-codex/gpt-6.3-astra:xhigh`.
- Executor/analysis/worker model: `lunaroute/deepseek-4.1-flash:max`.
- Writing/manuscript workers: `lunaroute/glm-5.3` fallback (use `zai/glm-5.4` if configured and available).
- Preserve existing claims, citations, protocol amendments, historical provenance,
  release tags, archival deposits and protected files except where this charter
  explicitly authorises manuscript/supplement/figure/theory/Lean evolution.
- Record post-inspection changes transparently; do not present post-hoc analyses
  as prospective confirmation.
- Preserve independent audits, clean-checkout reproduction and machine-readable
  summaries for central claims.
