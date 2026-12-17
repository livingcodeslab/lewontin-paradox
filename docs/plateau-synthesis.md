# Lewontin’s Plateau: keep the question, change the conclusion

Decision on `055b180`. Sources: **C**, `research/c-m-stationary` at `d2b8b67`,
`docs/passenger-c-m.md`; **A**, `research/plateau-alternatives` at `9374c49`,
`docs/plateau-alternatives.md`. Section numbers refer to those commits. A used a draft
of C; their agreement on the obstruction is not independent replication.

## Decision

**Proceed with the survey and the mechanistic question, not with the current causal
ending.** Keep the title if *Plateau* consistently names a hypothesis. Delete “and a
plausible cause of Lewontin’s Plateau.” Linked GC-biased transmission is a plausible way
for bias at one difference to affect another. That is not evidence for an effect large
enough, persistent enough or sufficiently widespread to set the upper edge. If copying
ignores the passenger’s identity, there is now a mathematical argument **against** a low
asymptotic limit under the paper’s sampling assumptions, not merely an experiment still
to do.

The defensible result is a positive but shallow abundance association and a stronger
rise in the middle than near the top of the **broad-sample fits**, including for
GC-conserving differences. The high-abundance tail is not resolved. Start with shared
genealogical histories imperfectly predicted by present census, varying mutation spectra
and a changing spread of observations. This is the first explanation to **test**, not a
finding that demography caused the pattern. Prioritize replication over a larger tract
simulation. Do not merge either branch wholesale or delay submission for a causal study.
Only the proof of the existing two-locus step bounds merits a selective port now.

## What is the phenomenon?

| Question | What would count | What we have |
|---|---|---|
| Statistical upper edge | A small slope of a specified conditional quantile of individual core heterozygosity against present census $N_c$ | Exploratory evidence over a broad range. Neither a maximum nor a within-population trajectory. |
| Apparent plateau | Little change over a finite range of sizes, histories or ages | Possible from slow recovery after a bottleneck, weak scaling of breeder number, changing mutation rates, linked selection or ascertainment. No limiting law required. |
| Genealogical cap | As baseline reproducing copies $M$ grow, ancestry is repeatedly confined to few founders | Can cap diversity **by capping** realized pair effective size $E[T]/2$. Not a ceiling despite increases in that size. |
| Molecular ceiling in the paper’s strong sense | A low stationary limit, distinct from ordinary mutation saturation, despite independently increasing opportunities to accumulate neutral mutations at nonvanishing rates | Single-site W/S balance constrains one component. No such explanation for total diversity is established. |

Here $T$ is time to common ancestry of a distinct pair. A small fraction of extremely
old pairs can drive up its mean while most pairs coalesce quickly. The survey typically
samples one individual per taxon, not that time distribution or $M$. Indeed the very
same curve with asymptote $A$ arises in the low-hit neutral approximation $4\mu N_e$ by
setting $N_e=N_c/(1+4\mu N_c/A)$. That is an algebraic alternative, not an estimate:
now it is $N_e$ that stops growing.

### Neither a flat line nor a slope match identifies a cause

* The screened phylogenetic slope is +0.130 (192 taxa). In separate, unadjusted,
  equal-weight log–log fits at $N_c\ge10^4$ (256), total slopes are .117/.054/.039/.003
  at q50/90/95/99; the median/q99 pairs are .114/.003 for W/S and .150/.018 for
  conserving differences. At $N_c\ge10^7$ (109) total median/q99 are .104/.095, although
  q95 is still .035. Removing either *Spea* or *Tachyglossus* from the broad fit makes
  q99 .043. The five largest censuses are all fishes. Do not turn the high-cutoff result
  into proof of *no* compression either.
* **The fitted lines cross inside the data.** With $x=\log_{10}(N_c/10^7)$ the total q50
  and q99 lines on the log scale are $-2.497709+.116768x$ and $-1.844404+.003282x$. At
  *Electrona* ($8.83\times10^{12}$), they imply **1.572% and 1.497%**, respectively; q90
  gives 1.693%. These are separate straight-line summaries, not an ordered conditional
  distribution at the top as the Discussion opening implies. The free q99 passes through
  *Electrona*; its agreement there with the black curve is not independent
  corroboration.
* The black curve uses **275** taxa, different weights and an imposed horizontal
  asymptote (1.497%). There are 39 observations above the *curve*, not 39 above its
  asymptote; two taxa lacking census estimates exceed even the asymptote. The
  preregistered plateau prediction was not confirmed. Amendment A1’s rising binned q90
  (+.0655, $p=.006$, mixed estimator) is not the original segmented high-census test or
  the later free q99. Do not substitute estimands.
* A §3 is a good **non-identification example**, not a successful demographic model. Let
  the spread of log diversity decrease linearly with log census. For normal
  location/scale quantiles, $b_{99}=b_{50}+1.8153(b_{90}-b_{50})$. This gives .0023
  versus .0033 fitted, but at $10^7$ gives 1.744% versus 1.431%, and component slopes
  .027 and .042 versus .003 and .018. Repeating the arithmetic at the archived $10^6$
  cutoff gives **.0850 versus .0033**, and at $10^7$ **−.0081 versus .0953**. The
  agreement is sample-dependent. A common competing hazard can also compress the top
  first. Neither check selects a cause. Quantiles of the summands need not add or come
  from the same taxa.

Checks: `results/vgp500/v1/swdef_audit/figure_data_species.tsv`, `has_census` and
`nc >= 1e4`, `pi_total`, A’s `plateau_survey.py:quantiles` (intercept at $10^7$); for
the cutoff comparison use `edge_sensitivity/threshold_sensitivity.tsv`, `sample=all`,
and $\Phi^{-1}(.99)/\Phi^{-1}(.9)$. These are in-sample diagnostics, not new tests of
significance.

## What the mathematics settles

**Direct versus linked bias.** The manuscript’s additive mean balance gives
$E[H_{W/S}]\le\mu_{S\to W}/(u\delta)$ at fixed rates and stationarity. That is not a
predicted trajectory. The central human calculation is 0.71%; 23 of 275 exceed it and
the fitted W/S asymptote is 1.22%. These are not violations of a species-independent
law. Stronger direct bias would *lower* the bound. Extending it to total diversity by
dividing by a sample W/S share assumes the very control of the other component at issue.

**One rate, two limits.** For a permanently binary passenger, let $p$ be one
allele’s frequency, $a$ its conditional pre-mutation shift, $H_*$ distinct-copy
mismatch, $\nu$ the symmetric flip rate and $\lambda=(1-2\nu)^2$. Under stationary
conditionally iid sampling,

$$
H_* = \frac{2\nu(1-\nu)}{1-\lambda+\lambda(1/M+C_M)},\qquad
C_M=\underbrace{2E[(2p-1)a]/H_*}_{L_M}+\underbrace{2E[a^2]/H_*}_{B_M}.
$$

For label-blind inheritance with independent flips, $H_*=(1-E\lambda^T)/2$. The total
rate $1/M+C_M$ is a mutation-discounted collision rate. It equals $1/E[T]$ for geometric
$T$ and tends to it as $\nu\downarrow0$ at fixed model with integrable $T$, **not** in
general. At fixed $0<\nu<1/2$, a limiting $H_*<1/2$ needs a nonvanishing rate. Even
$MC_M\to\infty$ does not suffice.

* **C §§2–5:** With fixed finite autonomous backgrounds, exchangeable parents within
  class, parental mass at most $B/M$ per copy for fixed $B$, iid births, a fixed
  positive mutation margin for all background outputs and representative stationary
  sampling, $E[T]=\Theta(M)$ and $L_M,B_M=O(1/M)$ **separately**, even for vanishing
  passenger mutation. A persistent nonzero shift in parental class mass gives
  $C_M=\Theta(1/M)$ eventually; sufficiently weak carry can instead *increase* diversity
  at fixed finite $M$ in the two-locus model. C uses concentration at one equilibrium
  for the fixture coefficients, not for the order. The bounds are not uniform as the
  mutation margin shrinks with background length. The synthetic two-locus and three-site
  limits of $E[T]/M$ are .790075 and .723998: fractions of a growing time, not diversity
  limits or estimates for vertebrates. Do not invert the fixed-$\nu=.01$ table’s
  $1+MC_M$ to get these numbers.
* **C §6B and A §§1,6:** The broader exclusion needs **weaker** premises. With iid
  births, founder mass at most a fixed multiple of founder frequency, and uniform
  distinct sampling, the chance of coalescence within any fixed depth vanishes. Thus at
  fixed positive flip rate the blind tag tends to mutation saturation even with growing
  backgrounds. If $\nu_M\to0$, $C_M$ still vanishes but saturation need not follow.
  A’s unbounded inherited score can amplify a rare family so that at fixed rates
  $MC_M\to\infty$ while $C_M\to0$. No contradiction: no uniform posterior bound, no
  demonstrated finite plateau, no inference about $E[T]/M$ from the discounted lower
  bound. Conversely $(1-r)B<1$ suffices for $O(1/M)$ under A’s independent complete
  phase reset with parental mass bound $B/M$. A map distance or a crossover that leaves
  other drivers linked is not that reset. Slower reset does not imply a ceiling.
* **The observable matters.** Lumping four bases to W/S gives class mutation
  probabilities, not the binary passenger formula for measured $\pi_{co}$ (A/T plus C/G
  per **all** aligned core sites). A §1 supplies the missing conditional argument: if
  copying and class evolution ignore the within-class bit and its independent symmetric
  flips mix uniformly along both class paths, $\pi_{co}=(1-\pi_{ch})/2+o(1)$ as pair
  times escape to infinity. Total mismatch then has limit inferior at least 1/2, not
  1.5%. At finite sizes the same inequality gives only
  $\pi_{co}+\pi_{ch}/2\ge (1-E[r_*^{2T}])/2$, with $r_*<1$ the maximum absolute
  bit-retention factor per step. Thus even a lower bound for this auxiliary binary tag
  is **not** the same lower bound for $\pi_{co}$. Context-dependent class changes,
  label-sensitive repair and nonrepresentative local sampling need separate analyses.

**How much room at finite sizes?** C §§1,6–7 ask a surrogate question. At
$\nu=2\times10^{-9}$, holding *binary* $H_*=.0038$ requires
$C_M=1.04463\times10^{-6}-1/M$ per generation. Below about 957,000 copies even
neutrality is below that target. At two and ten million copies the required $MC_M$ is
1.089 and 9.446. Under one independent sign-rule mask, $|a|\le d\,2p(1-p)$ with
$d=u\delta$ (coverage times conditional excess). For $d\simeq1.40\times10^{-6}$,
$B_M\le d^2\simeq1.96\times10^{-12}$; the heterozygosity-weighted mean of
$(2p-1)a/[d\,2p(1-p)]$ would have to be about **.195 and .337**, approaching .373, not
merely positive. This is a required alignment with the common allele, not a fraction of
tracts reaching a driver.

* C’s inequalities and integer calculations give $H_*>.0038$ at every $M\ge1.2$ million
  for a closed set of at most two flanks with symmetric $10^{-8}$ marker mutation, and
  at every $M\ge22$ million regardless of flank count under C’s founder-shift envelope
  ($u=7.87\times10^{-6}$, $\delta=.178$). These are **sufficient exclusions for that
  target**, not crossover estimates. The gap left for dense backgrounds is not evidence
  that they work. A GC-gain budget must include all sites affecting the choice; one mask
  does not grant a fresh full bias per mismatch.
* Around two million target copies at 20 bp, scaled two-locus solves and three-site path
  estimates give $MC_M$ of order $10^{-4}$, thousands of times short. This is
  diagnostic, not a controlled change of time units or a bound on a dense sequence. The
  supplement’s unresolved scaled experiment uses **$10^{-8}$** centre mutation, not C’s
  $2\times10^{-9}$; the reported 1.10% relative loss is a different, synthetic-rate
  spacing experiment. None measures the effect in a species.

**Proof status.** C’s Lean files cover posterior inequalities, collision and balance
algebra and conditional implications. Chain reversal, conditioning, asymptotics,
coupling and fourth-moment bounds are paper arguments. Enumeration uses floating point;
path averages have sampling and mixing uncertainty. A’s propositions are paper arguments
with toy checks. I reproduced both branches’ default Python checks and tables, including
the integer thresholds, not the long `--paths` sweep or Lean build.

### Which alternatives really escape?

1. **Shared histories first.** At low divergence with negligible multiple hits, both
   components can track $2\mu_i E[T]$ with different mutation inputs. A recent decline
   can leave an uncommon species unusually diverse; expansion need not make an abundant
   one proportionately diverse. Shrinking dispersion alone explains neither history nor
   sampling. Even saturation of the dominant W/S summand could temporarily flatten the
   total while conserving diversity grows.
2. **Family skew or local draft next.** A §4’s pulse (probability $\omega$, one founder
   assigned share $\psi$) gives exact limiting extra pair hazard $\omega\psi^2$ by
   violating bounded conditional parental mass (or iid births after averaging). A 10%
   winner needs roughly one pulse per 10,000 generations for the illustrative binary
   limit. A synchronized reset’s age quantiles need not even have the observed slope
   ordering. The local-deme example instead hides a long tail; its limiting
   differentiation is extreme. Sweep capture is a heuristic, not the pulse theorem. Test
   family shares, geographic structure, substitution supply, recombination and the
   weakly affected genomic fraction, not just average selection strength.
3. **Direct selection is a different hypothesis.** Heterozygote contribution $1-c$
   yields $H_*\to2\nu/c$ for $c>4\nu$ in A §5’s binary chain. The label affects
   reproduction; failed conversion followed by normal inheritance is not this cost.
   Literal multiplication of A’s illustrative costs gives a contribution near $e^{-20}$
   relative to a perfect match. Neither a viable multilocus model nor four-base
   stationarity follows; the diffusion curve is approximate. Pursue only with
   independent evidence for differential reproductive success or within-class
   preference. Put persistent-background models and further coverage tuning behind
   direct tests of the proposed carry rule.

## Submission and integration

**Do not merge either branch wholesale now.** For this submission I would port only C’s
`lean/src/LewontinParadox/ParentalBounds.lean` and its root import, with a short
accompanying supplement revision. It closes the existing grid-only gap without importing
the new rate theory. For marker drive, carry fraction and product-mixture probability
$0\le s,k,r\le1$ and marker mutation margin $\epsilon>0$, `parentalS_pairCoal_bounds`
gives block hazards in $[\epsilon^2/M,1/(\epsilon M)]$, including fixation. Explain on
paper why each reversed row averages those blocks with probability weights; sum the
survival bounds to get $\epsilon M\le E[T]\le M/\epsilon^2$ (lower bound trivial if
$\epsilon M<1$). The existing `two_locus_coalescence_bounds` can take $s=k=0$ **as slack
parameters of that abstract theorem**, not as the biological rates. Do not claim a
formal construction of the stochastic process.

Require review, `lean/ci.sh`, `analysis/passenger/verify_bounds.py` as regression
checks, updated proof descriptions and module count (29 to 30), and a matching archive.
Otherwise keep the existing conditional statement.

**Either way**, add the consequence of `LineageConcentration.lean` already on main:
“Under independent offspring sampling and bounded family amplification, a uniformly
sampled distinct pair has vanishing probability of common ancestry within any fixed
number of generations as copy number grows. With independent symmetric mutation at a
fixed positive rate, mismatch at a neutral binary label therefore tends to one half.”
Identify the final mutation argument as prose. Narrow the four-nucleotide paragraph to
marker lumping in the specified two-locus rule; remove the blanket “same bound” for a
GC-only tract. Do not substitute a general claim about total diversity.

Hold C’s `PassengerCM.lean`, solvers, coefficients and bounds and A’s counterexamples,
reset criterion, four-base bridge and estimators for a focused theory paper. Keep A’s
survey code as a starting diagnostic for a separately specified reanalysis, not as a new
positive result in this submission. The cover letter already respects this boundary.

**Proposed text, not edits:**

* **Abstract**, replacing the shared-molecular-cause inference: “We call a proposed
  upper limit on heterozygosity as effective population size grows Lewontin’s Plateau.
  Our survey measures present abundance, not effective size. We ask how much of the
  pattern GC-biased gene conversion could explain.” Keep the conditional W/S result; end
  with “Linked copying reduces neighbouring diversity in some simulations, but we find
  no evidence that it sets a common upper limit.”
* **Results and supplement**, after the slope sensitivity: “The prediction of levelling
  among the most abundant species was not confirmed. The separately fitted percentile
  lines can cross at large census sizes and should not be read as a distribution there.”
  Retain the actual slopes, binned result and exploratory labels. If reporting the
  crossing numerically, archive intercepts with the slope table first.
* **Discussion opening:** “Across the broader census range, the fitted median rises
  faster than the upper percentiles. Among the most abundant taxa we cannot resolve that
  contrast at the 99th percentile. A narrowing range of population histories could
  produce a shallow upper edge without a common molecular limit.” Call single-site
  balance a bound on an expectation, not a partial empirical solution.
* **Discussion close:** “Linked GC-biased transmission could connect the fates of
  GC-changing and GC-conserving variants. In the two-locus model at fixed rates, linked
  copying can shorten genealogies without stopping their growth as copy number
  increases. Whether linked transmission measurably contributes to the observed upper
  edge remains unknown.” Keep the phase experiment; distinguish demonstrating a
  transmission rule from explaining the survey.

## Ranked work that could change the decision

**1. Predict the edge out of sample (survey; days with existing summaries).** Freeze
cutoffs, masks and holdouts before refitting. Use `figure_data_species.tsv`, matched
current masks, census sources and the VGP tree. Fit log diversity with linear location
and positive log-linear spread. On the original scale compare $Y$ with $Y/(1+Y/A)$,
fitting the same baseline family and learning $A$ on training taxa only. Without
mutation calibration this tests shape, not hazard. Generate total and spectrum shares
jointly; enforce ordered quantiles. Score q90/q95 loss and calibration, leaving out
whole clades and sources, perturbing census intervals and resampling phylogenetic
blocks. Mark extrapolation where no clade overlap exists. Repeat on screened and
single-pair subsets. Predictive parity removes the need to posit a cap; reproducible
upper-tail improvement across independent groups justifies investigating a physical
scale, not naming its cause.

**2. Separate history, mutation and observation (survey; weeks for an overlap pilot, new
sampling for identification).** Recruit high- and moderate-census relatives without
selecting on diversity, with multiple individuals per locality and multiple localities.
Audit callable loss against independent reads/k-mers and divergence titrations. Fit
histories from independent cohorts, temporal parentage, IBD/ROH and held-out genomic
regions with map and pedigree mutation calibrations; do not recycle $\pi/(4\mu)$ or rely
on the blocked survey PSMC run. Predict transitions and both transversion classes on
matched callable/context strata. Use raw directional counts, not products of averaged
ratios. In A §2 the proxy changing/conserving transversion ratio is below one in 40
screened census taxa and above in 152. Age alone cannot reverse expected ordering under
a fixed symmetric spectrum; the counts are not a significance test, and solving for
three unknowns from three densities is not validation. Shared predictions that work
favour history; excess unlinked family sharing points to skew, local shortening tracking
map and functional density to draft. A replicated deficit despite long local trees and
adequate mutation input motivates a different readout or direct selection.

**3. Test the linked rule’s quantitative budget (mechanism; feasible now as a pilot,
needs population panels for inference).** Two complementary checks:

* **Composition.** For a homogeneous single-mask sign rule let $\eta$ be minus the mean
  W-oriented sign response $B_i$ over representative W/S mismatches and $H_{ch}$ their
  with-replacement density. Mean pre-mutation GC gain per site is $d H_{ch}\eta$, not
  $d H_{ch}$: opposite orientations cancel. With homogeneous post-copy S→W and W→S rates
  $\alpha,\beta$ and mean GC $q$, stationarity requires
  $(1-\alpha-\beta)d H_{ch}\eta=\alpha q-\beta(1-q)$. This mutation order introduces the
  factor absent from the manuscript’s additive update. For illustration, $q=.4$,
  $H_{ch}=.012$, $\alpha=10^{-8}$, $d=1.4\times10^{-6}$ allow at most $\eta\simeq.24$
  even as $\beta$ falls to zero. The *Spea* and *Electrona* proxies are .761 and .804,
  but on only 19.8% and 11.9% of W/S sites in pseudohaplotypes
  (`results/vgp500/v1/phase2_pilot/pseudo/phase2_entries.tsv`, `human_2comp`, `cat=2`,
  `null=0`, negate `sign_meanB`). **Not a rejection:** neither the assumed rates nor the
  retained tracts are known to be representative. Bound the missing contributions, then
  measure on matched panels with independent rates, averaging actual fluxes when rates
  vary. Incompatible composition rules out that calibration before simulation.
* **Signed effect.** A §7 needs a phased pair and an independent third **focal allele**
  (panel dosage suffices in expectation), not three fully phased genomes. For binary
  indicators $z$, set
  $X_{12}=\delta\,1_{\{i\in I\}}(z_2-z_1)\operatorname{sgn}(G_2-G_1)$ for mask $I$ and
  tract GC counts $G$. Then $(2z_3-1)X_{12}$ estimates $(2p-1)a$ conditional on the
  population; use A’s finite-sampling corrections and independent pairs for the square.
  Neither $E[a]=0$, 49% reach, median .222 absolute exposure, near-null shuffled sign
  squares nor S-neighbour reinforcement determines that projection. For actual bases,
  extend this by replacing $z_j$ with the one-hot base vector $e_j$. Let $v=E X_{12}$,
  $x$ be the frequency vector and $K$ the symmetric indicator matrix of a difference
  class. The pre-mutation change in $x^TKx$ is $2x^TKv+v^TKv$: estimate the first term
  by $2e_3^TKX_{12}$ and the second by $X_{12}^TKX_{34}$ under independent draws. Split
  by focal W/S versus conserving status, retain all callable sites, and bootstrap blocks
  and individuals. This estimates a predicted one-generation change, not the rule’s
  truth or equilibrium. Compare with the loss required under matched mutation, sampling
  and history, **not** the binary .373. An upper bound short of that loss stops the
  model; passing warrants an experiment.

**4. Identify transmission independently (mechanism; new experimental work).** Use
reciprocal phase swaps with focal mismatch, spacing and mismatch identities fixed,
opposing versus reinforcing flanks and equal-GC controls. Ascertain initiation/events
independently of the passenger; measure orientation, coverage, retention and
transmission including non-copying outcomes. Compare against mismatch-specific bias plus
ordinary joint copying. The 286/459 joint events recode S transmission; 20/33 versus
21.3 expected is not a positive tract test. Power for the minimum excess needed in
step 3, allowing for donor clustering. Even a five-point difference near 50% needs
roughly 1,570 independent events per arm (two-sided 5%, 80% power, normal approximation).
A residual phase effect supports a tract rule; a precise null can rule out a large
extra preference, not ordinary carry.
Attributing an effect to persistence requires post-initiation lifetime measurements.
Test mismatch costs separately by realized reproductive contribution, not gamete ratios
alone.

**5. Only then model the finite shoulder (theory and computation; substantial).** Use
measured joint rates and map turnover, dense evolving four-base backgrounds, founder
tags and fair, mismatch-only and linked controls. Vary true copy number separately from
scaled rates; check multiple starts, long ancestry tails, equilibrium GC, both
components and weakly affected regions. Require held-out improvement over the calibrated
history model and loss of that improvement when carry is disabled. Success would support
a **finite-range contribution**. Claiming a true ceiling would still require identifying
and testing which obstruction assumption fails.
