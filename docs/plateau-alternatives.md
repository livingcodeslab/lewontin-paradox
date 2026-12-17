# Which clock could stop? Alternatives to a linked passenger ceiling

Research memo on the survey at `055b180`. No change to the paper is proposed here.
The companion `docs/passenger-c-m.md` on `research/c-m-stationary` is a **working
draft**, not a dependency of the calculations below. I use its §§1–4 and 6–7,
`passenger_cm.py`, `passenger_cm_bounds.py`, `PassengerCM.lean` and
`ParentalBounds.lean` for the scope of its claims. New arguments below are paper
proofs or explicitly labelled approximations, not Lean theorems.

**Recommendation.** First distinguish a shallow upper *quantile against present
census* from a ceiling as the number of reproducing copies grows. A useful null is
a shared distribution of genealogical times for both components, a changing
spread of histories across species, and lineage-specific mutation spectra. It
already makes quantitative, falsifiable predictions (§§2–3). To get a genuine
sub-saturation limit, change either who can found a large fraction of a cohort
(§4) or whether a mismatched pair contributes at all (§5). The latter is a
molecular alternative to asking which of two alleles wins within a successful
meiosis. More GC-rich flanks alone are not that change (§6).

**Results worth distinguishing:**

* A narrowing distribution matched only to the median and q90 predicts
  a total q99 slope of .0023 versus .0033 observed, but misses its height
  and the component slopes. This is an identification check, not a fit to
  independent data.
* A shared reproductive pulse gives $C_\infty=\omega\psi^2$; a fair but
  less successful heterozygote gives $H_\infty=2\nu/c$ when $c>4\nu$.
  They make different predictions for ancestry, fertility and the shape
  near the crossover. Neither mechanism is established in these taxa.
* An unbounded, inherited advantage can give $MC_M\to\infty$ **and**
  $C_M\to0$ at fixed rates. A third phased copy directly tests the missing
  signed projection for a proposed carry rule (§7).

| Priority for this survey | Mechanism | What can flatten? | Tractability / main liability |
|---|---|---|---|
| 1 | Census-to-history mapping, finite time since expansion, varying mutation spectrum; audit the upper tail first | Both components against census; no molecular limit required | High; histories and mutation rates must be measured independently |
| 2 | Recurrent family skew, founder bottlenecks or local draft | A real pair-time cap against baseline copy number, or a long shoulder | Exact pulse model; hard to make the hazard large and ubiquitous, and a cap on realized pair effective size is not a cap *despite* it |
| 3 | Mismatch-dependent reproductive success or within-class sequence preference | A real stationary limit even with iid draws and fixed rates | Exact one-site result; direct selection, not passenger carriage; serious load and coverage constraints |
| 4 | Persistent selected backgrounds, spatially varying recombination, interference | Nonlinear finite-range scaling even with fixed per-copy rules | Constructive counterexample to universal inverse-size scaling, **not** a true ceiling for a bounded, blind copier |
| 5 | Tuning conversion coverage, phase, GC or tract count alone | At most a finite-range effect under the blind model | Direct signed test available; tight rate and composition budgets |

These ranks concern explanatory priority, not the strength of the proofs. In
particular the most tractable genuine molecular limit is not the most credible
explanation of the data.

## 1. What is obstructed, and by which assumption?

Write $M$ for copies in a baseline population, not $N_c$ (present census) and
not necessarily $2N_e$ measured from actual pair times. For an independently
flipping binary tag with probability $0<\nu<1/2$, let $e=2\nu(1-\nu)$,
$\lambda=(1-2\nu)^2$, $p$ its frequency, $a$ the change in its expected gamete
frequency before mutation, and $H_*=M E[2p(1-p)]/(M-1)$. At stationarity with
conditionally iid offspring,

$$
 H_* = \frac{e}{1-\lambda+\lambda R_M},\quad
 R_M=1/M+C_M,\qquad C_M=\frac{2E[(2p-1)a+a^2]}{H_*}.
$$

If the genealogy ignores the tag and its flips, with $T$ the common-ancestor
time of two distinct copies, this is also

$$
 H_*=\tfrac12(1-E\lambda^T),\qquad
 R_M=\frac{(1-\lambda)E\lambda^T}{\lambda(1-E\lambda^T)}.
$$

Only as $\nu\downarrow0$ at fixed model with integrable $T$ is the rate
$1/E T$ in general. A nonvanishing probability of recent ancestry can coexist
with a divergent mean (§4). On changing the reproduction model one must recheck
the conditional sampling identity; on selecting the label one loses the
independent-tree formula. Real $\pi_{co}$ counts A/T and C/G differences per
**all aligned core sites**. It is not $H_*$ conditional on a permanent A/T
site. A four-base bridge, under different explicit assumptions, is in §2.

**Three distinct restrictions.**

1. The companion's inverse-size result uses an autonomous finite background,
   exchangeability within class, iid output draws, bounded per-copy parental
   mass $B/M$, and a fixed positive lower bound $\epsilon$ on all entries
   of the background mutation matrix. Conditional on the background history,
   the parental law of any observed child has mass at most $B/(M\epsilon)$
   per copy and a common component of mass at least $\epsilon$. Hence pair
   collisions are between $\epsilon^2/M$ and $B/(M\epsilon)$. Forgetting the
   child class also controls the two fluxes separately. Nonvanishing class
   bias suffices for strict eventual positivity; the finite-size sign is not
   a law. The draft uses concentration at an attracting background for its
   explicit coefficients, not the order bound. Its fixture limits for
   $E T/M$, about 0.7901 and 0.7240, are fractional effects. The Lean files
   check algebra and specified inequalities, not the entire stochastic limit.
2. It is **uniform control of retrospective parental probabilities**, not the
   word “finite”, that matters. With fixed length, even very slow positive
   independent mutation can give an exponentially bad constant. Length growing
   with $M$, rare haplotypes with long memory or a vanishing mutation margin
   can lose that control. §6 gives both a fixed-rate counterexample to
   $O(1/M)$ and a different sufficient condition restoring it. Conversely,
   changing carry, crossover or hotspot activity with $M$ while keeping the
   same uniform bounds cannot give a positive limiting rate. No equilibrium
   of linkage disequilibrium, weak-selection approximation or fixed sign of
   phase is needed for this exclusion.
3. The draft's stronger *no positive limit* argument (§6B) needs much less.
   Start with distinct founder tags at the focal position. Under iid births,
   if a family of frequency $F_i$ has gamete probability $w_i\le B F_i$,
   then $E\sum F_i(t+1)^2\le 1/M+B^2 E\sum F_i(t)^2$. For every fixed depth
   the chance of common ancestry goes to zero. Thus $H_*\to1/2$ at fixed
   $\nu$, and $C_M\to0$ even for $\nu_M\downarrow0$ (the discounted survival
   sum then diverges). This includes arbitrarily many ordinary flanks and
   many blind passengers, one marginal at a time. Independent label flips,
   bounded reproductive opportunities and sampling a representative pair
   are crucial. Stationarity connects this genealogy to the flux balance;
   a young population need not be at that balance. Fixed *per-generation*
   probabilities are not the same experiment as holding $Mu,M\nu,Mr$ fixed.

For magnitude, the **illustrative binary** $\nu=2\times10^{-9}$ and
$H_*=0.0038$ require $R_M=1.04463\times10^{-6}$ per generation, not that much
*extra* at every $M$. At $M=2\times10^6$, $MC_M$ must be 1.089; at $10^7$,
9.446. The companion's scaled two-locus and tract examples around two million
at 20 bp give orders of $10^{-4}$ in **$MC_M$**. Its sufficient finite
exclusions at $u=7.87\times10^{-6},\delta=.178$ are $M\ge1.2\times10^6$
for up to two flanks with symmetric $10^{-8}$ marker mutation, and
$M\ge2.2\times10^7$ for arbitrary flanks under the single-coverage envelope.
These are not estimates of a species' $M$, nor universal crossover values.

### Does letting the passenger change GC class suffice?

**No, if copying ignores the within-class label and mutation is symmetric
within the two label channels.** This is
an additional statement about the *observable*, not just lumping GC classes.
Code A,T,G,C as W0,W1,S0,S1. Let all parental decisions and class evolution
ignore the 0/1 label. Conditional on a class staying or switching, let the
label independently flip with probabilities $b_0,b_1$ respectively, neither
zero nor one. For example with discrete probabilities $v_1,v_2,v_3$ of a
transition, GC-changing transversion and conserving transversion, respectively,
$b_0=v_3/(1-v_1-v_2)$ and $b_1=v_2/(v_1+v_2)$. Uniform three-alternative
mutation makes $b_1=1/2$: a class change erases label memory.

Condition on the genealogy and class paths, **not** the label flips. The
probability of a 0/1 difference is half of one minus the product of the
$2T$ factors $1-2b_{\mathrm{switch}}$ along the two branches, by parity.
A conserving difference additionally requires matching final classes. Thus
with $r_* = \max_j |1-2b_j|<1$,

$$
 \left|\pi_{co}-\tfrac12(1-\pi_{ch})\right|\le\tfrac12 E[r_*^{2T}].
$$

For a uniform distinct pair under the bounded-family assumptions $T\to\infty$
in probability. The right side vanishes, so total mismatch is asymptotically
$(1+\pi_{ch})/2+o(1)$, at least half in the limit inferior. This is not a
finite-size prediction. It says that switching W/S status or summing many
such sites cannot by itself fix the asymptote. Context effects that let the
label change future class mutation or repair, strong asymmetric within-class
mutation, or a failure of uniform mixing require a new calculation.

## 2. A shared genealogy with testable spectrum constraints

### Four bases, three clocks that should agree

Consider a neutral symmetric four-state mutation model in continuous time.
The three moves with rates $u_1,u_2,u_3$ are transitions (AG/CT), GC-changing
transversions (AC/GT), and GC-conserving transversions (AT/CG). Each move is
its own inverse; composing two different moves gives the third. Let $d_i$ be
the per-site density of pair differences of type $i$, $\mu=\sum u_i$, and
$z_i=\sum_{j\ne i}d_j$. A binary partition preserved by move $i$ flips on
either of the other moves. Counting parity on two branches gives, exactly,

$$
 z_i=\frac{1-E\exp[-4(\mu-u_i)T]}{2},\qquad
 \pi_{ch}=z_3,\quad \pi_{co}=d_3.
$$

This assumes the same genealogy distribution for all three cuts and mutation
independent of the genealogy. It holds for arbitrary pair-time distributions,
not just neutral constant-size drift. At low divergence with negligible
multiple hits $d_i\simeq2u_i E T$; long tails can spoil that approximation.
Two tests follow.

* **Order test without a demographic model.** Since $d_i-d_j=z_j-z_i$,
  the ordering of the $d_i$ must match that of the $u_i$ for positive finite
  times. Even mixtures of ages and scalar rate multipliers cannot reverse
  it. In particular, changing the age of a shared tree cannot turn excess
  GC-changing transversions into a deficit if the mutation ordering stays
  fixed. Compare *transversions with transversions* before attributing the
  full W/S-to-conserving ratio to GC selection. With independently measured
  rates this can be sharpened: for two cuts with exponents $0<a<b$ (the
  corresponding $4(\mu-u_i)$ values), Jensen on $(e^{-aT})^{b/a}$ gives
  $z(a)\le z(b)\le[1-(1-2z(a))^{b/a}]/2$. A violation would rule out *any*
  common age distribution in this model, not just an exponential.
* **Clock inversion for the exponential benchmark.** If $T\sim\mathrm{Exp}(h)$,
  $b_i=z_i/(1-2z_i)=2(\mu-u_i)/h$. Consequently
  $$
     Y=\tfrac12\sum_i b_i=2\mu/h,\qquad u_i/\mu=1-b_i/Y.
  $$
  With independent pedigree rates, each $2(\mu-u_i)/b_i$ should give the
  same $h$. Without them the inversion just calculates what rates the
  hypothesis *requires*. Three free relative times/rates cannot validate
  themselves against three densities. A negative implied share would be an
  immediate failure. With non-exponential histories use the first display,
  not three different fitted effective sizes.

**Exploratory check on existing summaries.** `plateau_survey.py` uses the
committed `swdef_audit/figure_data_species.tsv` under `results/vgp500/v1`.
It reconstructs $d_1=\pi\,\texttt{ts\_core}$, $d_3=\pi/(1+\texttt{ratio\_core})$,
$d_2=\pi-d_1-d_3$ following `analysis/two_compartment.R` and
`analysis/export_figure_data.py`. These are summary-level proxies: products
of direction-averaged fractions need not equal averaged raw densities.

* Among the **192 screened census** rows, $d_2/d_3$ is below one in 40,
  above in 152. Among the **18 census** rows with total core diversity at
  least 1%, the range is 0.844–1.163, median 1.060. One fixed spectrum plus
  age variation cannot give both signs as exact expectations. This is not a
  significance test on noisy observations. Context, base composition,
  selection, alignment errors and genuine spectrum shifts all remain live.
* In those 18 the exponential null requires conserving mutation shares
  0.141–0.271 (median 0.200). In the screened census set the implied medians
  are 0.156 in birds (65), 0.163 in mammals (74), 0.236 in fishes (33).
  These are **predictions to check**, not de novo measurements. The
  supplement's human de novo conserving fractions, 0.158 including and
  0.193 excluding its CpG-to-TpG category, illustrate why a universal
  $\mu_{co}$ is risky. Neither that human reference nor standing ratios are
  a vertebrate mutation calibration.

The symmetric model is deliberately restrictive (in particular it does not
model AT mutational pressure). A better test uses lineage-specific parent-of-
origin and context spectra on the *same callable columns*, averages the two
branch transition matrices over inferred ages and ancestral states, and predicts
all three classes without fitting separate clocks. A residual W/S effect at
matched mutation and genealogy, especially with a phased direction, would be
more persuasive than co-movement of two summands of the same total.

### Scaling and time since expansion

In the low-hit regime write $X=N_c$, $M=B X^\beta$ for a history-dependent
baseline, $E T\simeq M/K$, $K\propto X^\zeta$ for additional shortening,
$u_i\propto X^{-\eta_i}$. Then the component elasticity is
$\beta-\zeta-\eta_i$ on a fixed trajectory. An inverse mutation-rate law
can flatten diversity **without** a constant $C_M$. With $M\propto X$ and
fixed $K$, it would require nearly a tenfold rate drop per census decade;
with a weak mapping, far less. A fixed fractional background-selection
reduction changes $K$'s level, not this exponent. A drift barrier on repair
could change $\eta_i$ differently for transitions and transversions. Test
with de novo spectra, generation time, stable pedigree or temporal estimates
of breeder number, historical range and size changes, not $\pi/(4\mu)$ as
an independent predictor. Divergence per year alone is not mutation per
generation, and selection also enters substitutions.

A concrete nonstationary alternative is a recent expansion with mismatch
$H_0$ at the start of the new constant-$M$ epoch. For the neutral binary tag
after $t$ generations,

$$
 H_t=H_N+(H_0-H_N)[\lambda(1-1/M)]^t,\qquad H_N=e/(1-\lambda+\lambda/M).
$$

As $M\to\infty$ at fixed $t$, the limit is
$H_0+(1/2-H_0)(1-\lambda^t)$, approximately $H_0+2\nu t$ if both terms are
small. From zero, 0.0038 requires roughly $9.5\times10^5$ generations at
the illustrative rate, less with inherited variation. If a reset is dated
in years and $\nu_{gen}\simeq g\nu_{year}$ for generation length $g$, the
product with generations since reset cancels $g$. This is a reason to test
calendar history, not to assume a common date. Expansion by itself does not
erase old variation. Ancient large populations, admixture or different
mutation clocks defeat a shared upper scale. Look for concordant changes in
unlinked ancestry, IBD/ROH length distributions and rare variants, using
multiple individuals and independent mutation and map calibrations.

## 3. Does the upper quantile require any rate floor?

**No, as a matter of identification.** The survey fits a locus-averaged
outcome in *one individual per taxon* against present abundance. The weighted
99th-loss curve flattens by construction; the free slopes are different
statistics. At $N_c\ge10^4$ there are 256 rows; at $10^7$, 109, about one
observation in the top 1%. The high-census median/99th total slopes are
0.104/0.095, not 0.117/0.003. Omitting either of two influential taxa raises
the latter 0.003 to 0.043. The two high-diversity entries without census
estimates in the paper are a warning about selection into the sample.

**A spread-only check.** Let $x=\log_{10}(N_c/10^7)$. Over the surveyed range,
model the central through extreme log quantiles as
$Q_\tau=\alpha+\beta x+(\sigma_0+\sigma_1 x)\Phi^{-1}(\tau)$.
This is a local location/scale working law, not an extrapolation of an
unbounded lognormal to impossible heterozygosities. Only $0.1\le\tau\le0.99$
is used; tails can be extended within the physical range. Match just the
free median and 90th straight lines. A shrinking spread in bottleneck
severity, population structure or measurement error can now mimic a bound.
The predicted slope is $b_{50}+(b_{90}-b_{50})\Phi^{-1}(\tau)/\Phi^{-1}(.9)$.
For total diversity this requires a log10 spread of .318 at $10^7$, declining
by .049 per census decade to about .072 at $10^{12}$, a testable prediction
for additional abundant taxa. The scales stay positive across all 256 rows.

| Component | q10 predicted / fitted | q95 predicted / fitted | q99 predicted / fitted | q99 level at $10^7$, predicted / fitted |
|---|---:|---:|---:|---:|
| Total | .180 / .172 | .036 / .039 | .002 / .003 | .01744 / .01431 |
| W/S | .162 / .179 | .052 / .046 | .027 / .003 | .01266 / .01202 |
| Conserving | .210 / .163 | .073 / .057 | .042 / .018 | .00320 / .00297 |

The total slope is strikingly easy to reproduce; the height and component
tails are not. These are same-sample summaries, not validation. The marginal
fits are not a joint generative model for three additive responses. A joint
version should generate total plus two spectrum shares, predicting the rest.

**A competing shape check.** In the exponential benchmark suppose instead
$h=h_0+1/(B X^\beta)$, with fixed $\mu,h_0$, random $B>0$ independent of
$X$. The clock $Y$ from §2 then has $A=2\mu/h_0$ and

$$
 \log[Y/(1-Y/A)]=\log(2\mu B)+\beta\log X,\qquad
 \frac{d\log Q_\tau(Y\mid X)}{d\log X}=\beta[1-Q_\tau(Y\mid X)/A].
$$

Higher quantiles flatten first because **baseline histories vary against a
common competing hazard**. Equivalently *all transformed slopes should agree*.
This is a shape restriction, not a regression of measured effective size.
The following free log slopes use two illustrative caps above both observed
maxima of $Y$ (primary .01681, matched alternate .01730); infinity is the
no-floor transform. No rate was optimized. $A$ is a cap on the corrected
clock, not the paper's asymptote for raw total diversity.

| Rows | $A$ | q10 | q50 | q90 | q95 | q99 |
|---|---:|---:|---:|---:|---:|---:|
| Primary 256 | infinity | .173 | .117 | .054 | .040 | .003 |
| Primary 256 | .020 | .180 | .170 | .112 | .091 | .013 |
| Primary 256 | .018 | .181 | .183 | .140 | .115 | .019 |
| Screened 181 | .018 | .160 | .175 | .118 | .103 | .016 |
| Matched primary 255 | .018 | .164 | .183 | .140 | .113 | .019 |
| Matched alternate 255 | .018 | .164 | .175 | .117 | .095 | .052 |
| High census 109 | .018 | .248 | .197 | .133 | .120 | .392 |

A floor narrows some central contrasts, not all; the extreme result is
unstable and the transform amplifies error near $A$. Neither simple null
is established or formally rejected. In particular, increasing certainty
about a far-tail slope from the quality of the central fit would be a mistake.

**Selection and ascertainment.** In a window with local divergence $D$ and
retention probability $w(D)$ the observed density is $E[D w]/E[w]$ (equal
window lengths); decreasing $w$ lowers it by a covariance term. A fixed
alignability cutoff could impose a false endpoint on both components. But
a relative core rule $D\le 2\,\mathrm{median}(D)$ *alone* cannot do so for
a pure scale family $D=sZ$: the retained mean still scales with $s$.
Test absolute mapping loss and divergence-dependent assembly collapse by
read/k-mer and orthologous callable panels, raw and reciprocal alignments,
and synthetic divergence titrations. Similar results across two alignment
sets constrain pipeline differences, not shared blind spots. A serious
comparison should model census-source intervals and missingness, specimens
and flag status, leave out whole clades (all five most abundant are fishes),
resample phylogenetic blocks, and score q90/q95 predictions and exceedance
counts on held-out taxa. The current free fits do none of this. Include
taxa recruited without reference to diversity and replicate individuals
before treating q99 as a target with a known height.

## 4. A common extra collision hazard: when is it real?

### Exact family-pulse model

With probability $\omega$ each generation, choose one copy $J$ uniformly.
Each offspring independently uses $J$ with probability $\psi$, otherwise a
uniform parent. Without a pulse all choices are uniform. No label has a
directional advantage. Conditional on the pulse and $J$ the gamete shift is
$a=\psi(z_J-p)$, with $z_J$ the binary label. Thus $E[a\mid p]=0$ but
$E[a^2\mid p]=\omega\psi^2p(1-p)$. Exactly,

$$
 C_M=(1-1/M)\omega\psi^2,\quad
 T\sim\mathrm{Geom}(1/M+C_M),\quad
 H_\infty=\frac{e}{1-\lambda+\lambda\omega\psi^2}.
$$

The last two claims follow by summing squared parent weights and using fresh
independent generations. This is entirely a **quadratic** effect. Conditional
on the pulse there is no $B/M$ upper bound; integrating the pulse out restores
uniform parental marginals but **not iid** births. Using $a=0$ in the original
balance after that integration would omit covariance. Purely local, independent
per-gamete bursts of conversion do not do this.

For the binary target a 10% replacement would require a pulse probability
about $1.04\times10^{-4}$ per generation at very large $M$; a 1% replacement
would require about .0104. These are burdens of proof, not measurements.
If multiple winners have relative shares $f_j$ in the replaced fraction,
the excess concentrates roughly as $\omega\psi^2\sum f_j^2$ (independent
uniform founder draws give this factor exactly times $1-1/M$). A bounded
family-size variance at large $M$ cannot maintain this. The one-founder
three-lineage collision probability is

$$
 M^{-2}+(1-1/M)\omega\psi^2[3/M+(1-2/M)\psi].
$$

Thus a third lineage or parentage data can distinguish rare large families
from ordinary small populations with the same pair hazard. Look for multiple
mergers, skewed cohort contributions, correlated IBD and temporal frequency
jumps across unlinked regions for demographic shocks, versus local correlations
with maps and selected substitutions for draft. If $N_e$ means half the actual
mean pair time, this model simply caps $N_e$; it does not refute neutral
mutation accumulation along the resulting tree.

**Synchrony matters for the survey.** If $\psi=1$ and the shock is genome-wide,
let $t\ge1$ be the age of the last pulse, including the pulse generation. The
expected diversity over loci conditional on age is
$e\sum_{j=0}^{t-1}[\lambda(1-1/M)]^j$. Its age quantile is
$\lceil\log(1-\tau)/\log(1-\omega)\rceil$ for $0<\omega<1$. At large $M$,
small $\omega$ and $\nu\ll\omega$, q99 is about 4.6 times the stationary
mean, not the mean. In fact, varying **only age** across species at fixed
shock law and $M$ determined by census gives the wrong slope ordering: the
log elasticity in $M$ is the weighted mean of $j$ in that sum divided by
$M-1$, increasing with $t$. Older, high-diversity quantiles are *steeper*.
This is the opposite of varying $B$ at fixed competing hazard in §3. Do not
interpret a stationary mean curve as a cross-species quantile without a
source of variation and an averaging model.

### Spatial alternative with no cap on the mean

Take $D$ equal demes of $n$ copies. A lineage chooses its natal deme with
probability $1-m$, otherwise a uniform deme, then a uniform copy. Sample two
distinct copies locally. Set $a=(1-m)^2$, $b=(1-a)/D$. The probabilities
of choosing the same parental deme, from same/different demes, are $a+b,b$.
For either row with probability $v$, the mean-time recursion is
$T_{row}=1+v(1-1/n)T_S+(1-v)T_D$, where subscripts denote same/different.
It gives $T_S=nD$ for every $m>0$. But the mismatch recursion has input $e$
and continuation multiplier $\lambda$. As $D\to\infty$ at fixed $m,\nu>0$,

$$
 H_D\to1/2,\qquad H_S\to\frac{1-\lambda a}{2(1-\lambda a+\lambda a/n)}.
$$

Thus a local individual can show a low plateau even as the **mean** pair time
diverges. The pair is not a uniform sample of the growing population. Rare
escapes to different demes have extremely long waiting times and saturate.
The price of this strict limit is absurdly strong differentiation for the
binary target ($1-H_S/H_D\simeq.9924$). It is a counterexample to inference
from the mean, not a fit. A finite-age spatial model could be much milder;
it predicts local versus range-wide diversity differences, isolation by
distance and a long ancestry tail. Test with multi-locality sampling, not
by giving a single assembly pair a global census label.

### When can linked selection emulate a pulse?

A diagnostic hard-sweep approximation: successful origins have density $J$
per base per generation, a sweep takes effective escape time $t_s$, and
recombination rate is $r$ per bp per generation. In a long homogeneous
region with independent escape on two branches, one hard founder and rare
nonoverlapping sweeps, the local capture hazard is

$$
 h_{sw}\simeq J\int_{-\infty}^{\infty}e^{-2r|x|t_s}\,dx
 =J/(r t_s),\qquad t_s\sim\log(Ms)/s\quad(Ms\gg1).
$$

The integral is exact for the stipulated capture kernel; the sweep time and
replacement by an instantaneous hazard are **heuristics**. When draft dominates
and $J,s,r$ stay approximately fixed, low-hit diversity grows as $\log(Ms)$,
with elasticity $1/\log(Ms)$ against $M$, then multiplied by the census
elasticity. This can look quite flat. It cannot be continued to arbitrary
$M$ as a fixed-duration, fixed-hazard hard event. A true constant hazard here
would need $J/r\propto t_s$; eventually overlapping sweeps invalidate the
approximation. Soft origins, partial sweeps, gene conversion escape, finite
map length and interference change both the kernel and $J$.

For scale, at $M=10^7$, $r=10^{-8}$ per bp and $s=.01$, the illustrative
extra hazard $9.45\times10^{-7}$ after subtracting drift would require
$t_s\sim1151$ generations and $J\sim1.09\times10^{-11}$ per bp per generation
(about .011 per Gb per generation). At $s=2.80\times10^{-6}$, the same
heuristic gives $t_s\sim1.19$ million generations and $h_{sw}t_s\sim1.12$:
the rare instantaneous approximation is already inconsistent. Do not count
every converted mismatch as a hard sweep. Compare required $J$ and footprint
widths with independently inferred adaptive substitution rates, softness, map
lengths, local tree shapes and functional density. The supplement's positive
recombination correlations for both components in finch are compatible with
linked selection, not diagnostic. See the manuscript's contrast between
Corbett-Detig et al. (2015) and the magnitude problem in Buffalo (2021), and
the supplement's weak-draft alternative (Achaz & Schertzer 2023).

For ordinary background selection a fixed $E T/M\simeq e^{-U/s_d}$ in a
simple completely linked, strong purifying-selection approximation ($U$ the
linked deleterious input, $s_d$ the cost) is only a multiplier. Holding
$E T$ fixed would require $U/s_d\simeq\log M+\mathrm{constant}$ and the
rare best class may then cease to be deterministic. For Hill–Robertson
interference, test whether the number of successful ancestral families per
recombining block grows, remains small or turns over on a fixed timescale;
substituting the total number of selected sites for that number is unjustified.

**Genome-wide leakage test.** In a mixture of regions with baseline hazard
$1/M$ and extra hazard $h$, the low-mutation coefficient is proportional to
$E[\mu_i/(h_i+1/M)]$, not $E\mu_i/(E h_i+1/M)$. Take the small-mutation
limit first, or work only before mutation saturation. With a fixed
mutation-weighted density near zero proportional to $h^{\alpha-1}$,
substitution $z=Mh$ gives growth $M^{1-\alpha}$ for $0<\alpha<1$,
$\log M$ at one, and a finite limit above one (assuming integrability away
from zero). An atom at zero leaks linearly. Thus even broad draft or direct
site preference must control the **weakly affected tail**. Map-rich,
function-poor regions and cold spots for conversion are particularly useful
negative controls; estimate the distribution, not just mean coverage.

## 5. A genuine molecular limit: reject mismatched pairs, not alleles

**Toy hypothesis, not evidence for a repair pathway.** Let a pair differing
at the focal site contribute a relative $1-c$ as many gametes as a matching
pair, $0<c<1$. Weight ordered pairs drawn with replacement from the population
and resample independently from that weighted law for every offspring.
A contributing heterozygote transmits either allele with probability one half.
This is underdominance (or compatibility-dependent reproductive success).
It might approximate a homology-dependent success step *if* failure affects
realized reproduction. Failed conversion followed by ordinary unbiased
inheritance has **no** such effect. Mere discrimination between the two
orientations of a GC difference is not required here.

For two alleles with symmetric flip probability $\nu$,

$$
 \begin{aligned}
 q&=\frac{p[1-c(1-p)]}{1-2cp(1-p)}, &
 a=q-p&=\frac{cp(1-p)(2p-1)}{1-2cp(1-p)},\\
 F(p)&=\nu+(1-2\nu)q, &
 F(p)-p&=\frac{(2p-1)[cp(1-p)-\nu]}{1-2cp(1-p)}.
 \end{aligned}
$$

The new copy count is $Mp'\sim\mathrm{Bin}(M,F(p))$.

The shift automatically aligns with the majority even though it averages
to zero by symmetry. The label is **not a passenger**. This is how bounded
parent weights and iid births can now coexist with positive limiting $C_M$.

**Proposition (fixed rates, stationary chain).** If $c>4\nu$ then

$$
 H_*\longrightarrow 2\nu/c,\qquad
 C_M\longrightarrow (1-\nu)(c-4\nu)/\lambda>0.
$$

Otherwise the limits are $1/2$ and zero. These are not a closure at the
mean allele frequency (the stationary mean is exactly one half).

*Proof.* $F$ is increasing: the odds of $q$ are the odds of $p$ times
$[1-c(1-p)]/[1-cp]$. The drift signs show monotone convergence of every
deterministic orbit to a fixed point. Stationary subsequential limits are
invariant for $F$ by compactness and the uniform vanishing binomial sampling
error; iterating a continuous test function and using dominated convergence
puts them on the fixed points. For $c\le4\nu$ only $1/2$ remains. For
$c>4\nu$ the stable points solve $p(1-p)=\nu/c$; it remains to exclude
the unstable midpoint, not merely assert instability.

Let $y=|p-1/2|$ and choose $b>0$ strictly inside the distance to the stable
points. On $0\le y\le b$ the deterministic distance expands by at least
$1+\eta$ for some $\eta>0$ by the drift formula. Outside, monotonicity
puts the next deterministic distance at least $\eta b$ beyond the boundary.
Reentry in any one step has probability at most $2e^{-2M\eta^2 b^2}$.
From inside, after one step the chance of $y\ge K/\sqrt M$ is bounded below
for each fixed $K$ and large $M$: the symmetric central binomial interval
has largest probability at success parameter $1/2$ (differentiate its two
tails), then use the binomial central limit theorem. From there require
expansion by $1+\eta/2$ until exit. The sum of failure probabilities is at
most $\sum_{j\ge0}2\exp[-\eta^2 K^2(1+\eta/2)^{2j}/2]$, less than half for
$K$ large. Thus in $O(\log M)$ steps exit has probability bounded below,
whereas reentry over that period is $o(1)$. Stationarity forces vanishing
mass inside. The stable points have identical heterozygosity; the balance
in §1 gives the rate. This proof is not uniform as $c-4\nu\downarrow0$.

**How the curve differs.** For small rates with $M\nu,Mc$ fixed, the
Wright–Fisher diffusion with variance $p(1-p)/M$ and first-order drift
$(2p-1)[cp(1-p)-\nu]$ has zero-current density proportional to
$[p(1-p)]^{2M\nu-1}e^{-2Mc p(1-p)}$. Equivalently $x=4p(1-p)$ has a
Beta$(2M\nu,1/2)$ law tilted by $e^{-Mc x/2}$; take half its mean.
`compatibility_diffusion` evaluates the ratio of these beta integrals.
This is a weak-rate approximation, **not** the proof above. With synthetic
$c=.04,\nu=.0001$, exact-state stationary $H_*$ at $M=16,64,128,256,512$
is .002665, .005956, .006429, .005778, .005303 versus limit .005. The
diffusion gives .006382 at 128 and .005300 at 512. An overshoot is possible.

| $M$ copies | Neutral | Family pulse, exact | Compatibility, diffusion |
|---:|---:|---:|---:|
| 200,000 | .000799 | .000661 | .000745 |
| 1,000,000 | .003968 | .001949 | .002838 |
| 2,000,000 | .007874 | .002576 | .004153 |
| 4,000,000 | .015504 | .003071 | .004860 |
| 10,000,000 | .037037 | .003470 | .004364 |
| 100,000,000 | .222222 | .003764 | .003837 |

Here both alternatives were **set** to the same illustrative binary limit
.0038 at $\nu=2\times10^{-9}$: $\omega\psi^2=1.04463\times10^{-6}$ or
$c=1.05263\times10^{-6}$. Neither calculation estimates the survey curve.

### Biological and four-base checks

* If sites are independent biallelic opportunities with common flip rate
  $\mu$ and fraction $f$ permanently W/S, the limiting contributions are
  exactly $2f\mu/c$ and $2(1-f)\mu/c$ above threshold. For real four-state
  frequencies $x_i$, the corresponding pre-mutation map is
  $q_i=x_i(1-c+cx_i)/(1-c+c\sum x_j^2)$. At zero mutation a monomorphic
  vertex has tangent derivative $(1-c)I$. By local continuation, for fixed
  $c$ and all off-diagonal mutation rates $O(\mu)$, a stable equilibrium near
  vertex $i$ has
  $x_j=\mu_{ij}/c+O_c(\mu^2)$ for $j\ne i$. Both components then scale with
  their mutation inputs. This proves a **local branch**, not which vertices
  a stationary linked genome occupies. Fit neither $f$ nor a shared $c$ by
  equating two sample maxima from different species.
* In the binary W/S version let $p$ denote S and add excess $d$ in a
  contributing heterozygote. The shift numerator becomes
  $p(1-p)[c(2p-1)+2(1-c)d]$. At zero mutation the W vertex loses stability
  when $2(1-c)d>c$. The central human $d\simeq1.4\times10^{-6}$ would
  exceed this threshold at the above costs. Uniform strong GC drive plus
  compatibility therefore has a serious GC-composition problem. The
  supplement reports overall GC 0.386–0.457 in its 89-species comparison;
  the preliminary strong-drive sequence runs in `analysis/passenger/VERDICT.md`
  reach very high GC and a low W/S share, not the observed high-diversity
  composition. A real model must predict these observables jointly.
* At $\mu=10^{-8}$ a total limit of .015 in the independent biallelic
  surrogate needs $c\simeq1.33\times10^{-6}$. If only covered mismatches
  matter and coverage is $7.875\times10^{-6}$ per site, this costs roughly
  **17%** of a covered pair's contribution. Independent multiplicative
  absolute losses over $10^9$ sites at .015 heterozygosity would give a
  typical multiplier about $e^{-20}$ relative to a perfect match. This is
  implausible as literal survival. Relative mating success, thresholding
  and tract-level redundancy avoid that calculation only by changing the
  model: derive the *marginal* cost after averaging other mismatches. For
  one block of $L$ independent sites and cost $w$ for any mismatch, that
  cost is $w(1-H)^{L-1}/[1-w+w(1-H)^{L-1}]$ at background mismatch $H$.
  It collapses for long blocks. Test fertility or realized parentage versus
  local heterozygosity after ancestry/inbreeding controls, and heterozygote
  deficits from conception to reproductive age. Gametes of heterozygotes
  alone can look perfectly fair.
* A different escape is a fixed **within-class** sequence preference:
  orientation, base order, motif or constraint changes even at A/T or C/G.
  A genic shift $s_i p(1-p)$ toward the preferred allele gives a rare
  disfavoured frequency about $\mu_{back}/s_i$ at deterministic balance.
  Averaging random directions across loci need not remove the diversity
  loss. Test repeatable context-oriented overtransmission in heterozygotes
  with no W/S difference in reach, reverse-complement controls and motif
  substitution spectra. A mutation-only saturation explanation would need
  extreme **asymmetry** at nearly every mutable site: for a binary equilibrium
  frequency $p$, $2p(1-p)=.0038$ requires a minority frequency about .0019.
  Unpreferred neutral sites leak as in §4. This too would be direct
  discrimination, not linked GC-only carry.

## 6. Can persistent linked backgrounds evade inverse-size scaling?

Yes for the **order**; no for a positive limiting extra rate under the bounded
blind-parent assumptions. Here are two results delimiting a useful search.

### A fixed per-copy counterexample: inherited records with finite lifetimes

Each copy carries a nonnegative integer score $L$ (remaining lifetime of a
linked advantage) and the independent binary tag. Each child samples two
uniform copies with replacement and copies the higher score and linked tag
with probability $(1+s)/2$ if scores differ, otherwise the lower; ties are
fair. Here $0<s\le1$. Decrement the inherited score by one, floored at zero.
With probability $\rho\in(0,1)$ replace it instead by an independent fresh
score with $P(L\ge k)=\theta^k$, $0<\theta<1$. Flip the tag independently at
rate $\nu$. All probabilities are fixed per offspring, independent of $M$;
there is no global synchronizing event. The process has a unique stationary
law at each finite $M$ (all scores can refresh together and tag mutation
has a positive common component). Each parent has mass at most $(1+s)/M$.
Even the score has a fixed reset probability and full support, but there
is no uniform lower bound on the probability of a particular high output.

**Proposition.** Choose $0<b<1$, $1<g<(1-\rho)[1+s(1-b)]$. If
$\alpha=-\log(\theta\lambda)/\log g<1$, then at fixed parameters

$$
 C_M\to0,\qquad C_M=\Omega(M^{-\alpha}),\qquad MC_M\to\infty.
$$

This is a **lower bound**, not an asymptotic equivalent or a demonstration
of a fitted quasi-plateau. The exponents allowed can be arbitrarily small.

*Proof.* Put $t=\lceil\log(bM)/\log g\rceil$ and choose the least integer
$K$ with $M\rho\theta^K/(1-\theta)\le1/2$ (large $M$). At birth time 0
require one exceptional fresh score at least $K+t$. For every other birth
slot at times $a\le t$, including the infinite past, forbid a fresh score
at least $K+t-a$. For a specified exceptional slot the other exclusions
have total failure probability at most $M\rho\sum_{j\ge0}\theta^{K+j}\le1/2$.
The $M$ choices are disjoint, so the event has probability at least
$M\rho\theta^{K+t}/2\ge(1-\theta)\theta^{t+1}/4$. Every extant score comes
from some finite past refresh almost surely (a whole cohort refreshes with
positive probability). Decrementing ensures that throughout $[0,t]$ the
unrefreshed exceptional descendants strictly outrank all competitors.

Conditionally on this event and the exceptional slot, the other slots are
still independent in their fresh-score draws, with **at least** probability
$1-\rho$ of no refresh. At frequency $x$ the top family wins a tournament
with probability $x[1+s(1-x)]$. Its unrefreshed count therefore dominates
the chain started at one with transition

$$
 X'\sim\mathrm{Bin}\big(M,(1-\rho)x[1+s(1-x)]\big),\quad x=X/M.
$$

The parameter is increasing in $x$. Up to $bM$ the mean is at least $dX$
for $d=(1-\rho)[1+s(1-b)]>g$. A binomial Chernoff bound gives probability
at most $\exp[-(d-g)^2X/(2d)]$ of failing to grow by $g$. The product
$\prod_{j\ge0}(1-\exp[-(d-g)^2g^j/(2d)])$ is strictly positive; hence there
is a uniform positive probability of reaching $bM$ by $t$. Once there, the
chance of dropping below it within $t$ steps is at most $t e^{-\Omega(M)}$
by monotonicity and the same tail bound. A uniform distinct pair then has
probability bounded below of both descending from that founder. Its tag
ancestry coalesces within $t$ even if the tag has since mutated.

Thus $E\lambda^T\ge\lambda^tP(T\le t)\gtrsim(\theta\lambda)^t$.
Use the second display of §1 and subtract $1/M$ for the lower bound. The
bounded-family argument of §1 gives the vanishing limit. Truncating the
fresh scores at $K+t$ in each population preserves this subevent proof
but now the alphabet depends on $M$; fixing a common cutoff does not.

**Numerical check, not a stationary simulation.** With $s=1,\rho=.1$,
$\theta=.97,\nu=.001,b=.3,g=1.4$ the exponent is .10243. Propagating the
binomial subchain exactly in state space gives the following bounds; the
script also verifies stochastic domination by the conditional chain using
no-refresh probability $(1-\rho)/(1-\rho\theta^{K+t-a})$ at step $a$.
Here $(n)_k=n(n-1)\cdots(n-k+1)$; lower bounds are rounded for display.

| $M$ | $K$ | $t$ | Lower $E[(X_t)_2]/(M)_2$ given record | Lower $P(T\le t)$ from this event |
|---:|---:|---:|---:|---:|
| 16 | 154 | 5 | .331 | .00208 |
| 64 | 199 | 9 | .451 | .00256 |
| 256 | 245 | 13 | .530 | .00262 |
| 512 | 268 | 15 | .550 | .00254 |

The last column is small and is **not** a per-generation hazard. The theorem
isolates a mechanism: extreme backgrounds last long enough for a single
lineage to amplify before its advantage decays. It is not a GC-count law.
For weak rates the existence condition $\theta\lambda(1-\rho)(1+s)>1$
requires approximately $(1-\theta)+\rho+4\nu<s$. At $s=2.8\times10^{-6}$
even the lifetime scale $1/(1-\theta)$ alone would have to exceed roughly
350,000 generations, before recombination, and the proof's success constant
can be tiny. A natural analog would need a measured upper tail of persistent
haplotype advantages, not merely large instantaneous GC differences. Look for
rare, very long-lived local backgrounds, expansion of descendant families,
long phase autocorrelation and highly uneven local ancestry. Turnover of the
map, soft origins, finite tract lengths or recombination can break the effect.

### A sufficient phase-reset condition even with unbounded backgrounds

Suppose the autonomous background and parent are drawn jointly iid for each
child. Write $v=(1/M,\ldots,1/M)$ and $w_j\le Bv$ componentwise for the
parental law before seeing the outputs at step $j$. Let $P_j$ be the
$M\times M$ matrix of posterior parent probabilities, rows indexed by the
actual children. Assume that **independently** with probability $r$ a child
instead gets an unlinked passenger parent from $w_j$, leaving its background
law unchanged. Conditional on the background path the backward matrix is
$A_j=zP_j+r\mathbf1 w_j$, $z=1-r$. This is a product-mixture reset, not
every crossover in a chromosome. The path conditioning uses autonomous
backgrounds with no future dependence on the parental arrows beyond those
backgrounds.

**Proposition.** Under the blind-tag, stationary sampling conditions of §1,
if $B,r$ are fixed and $zB<1$, then $C_M=O(1/M)$, with no finite-alphabet
or minimum-mutation assumption.

*Proof.* In the no-reset version the vector $vP_k\cdots P_1$ is the
conditional mean of the founder-frequency vector at depth $k$ given the
background path. Jensen and §1's founder recursion give
$E\|vP_k\cdots P_1\|_2^2\le(k+1)B^{2k}/M$. The same path law is used
with or without the independent reset. Expand the ancestry of one uniformly
sampled copy according to the reset nearest generation 0:

$$
 vA_j\cdots A_1=z^j vP_j\cdots P_1+
 r\sum_{k=0}^{j-1} z^k w_{k+1}P_k\cdots P_1.
$$

Positivity and $w_{k+1}\le Bv$ bound its root mean square Euclidean norm by
$B\sum_{k\ge0}(zB)^k\sqrt{k+1}/\sqrt M$. No independence between these
weights and earlier matrices is needed. Conditional on the path, two
independent ancestral walks from iid uniform samples agree at depth $j$ with
probability the squared norm. They can represent the true two lineages up to
their first meeting, by independence of different children's arrows. Restrict
to a distinct starting pair (cost at most two) and union bound depths:
$P(T\le t)\le D t/M$ for a constant $D$.

For completeness the discounted hazard is
$\sum_{j\ge0}\lambda^jP(T=j+1)/\sum_{j\ge0}\lambda^jP(T>j)$.
Summing the cumulative bound by parts bounds the numerator by
$\min(1,D/[M(1-\lambda)])$. Survival is at least half for the first
$\lfloor M/(2D)\rfloor$ terms, so the denominator is at least a constant
times $\min(M,1/(1-\lambda))$ for large $M$. This proves the order claim
even for varying $0<\nu<1/2$. It need not be a sharp finite bound.

For a two-candidate sign rule with $B=1+2u\delta$, complete phase reset
faster than $2u\delta/(1+2u\delta)$ suffices. The converse is false: slow
reset need not produce concentration. For multiple linked sites, measure the
probability of breaking linkage to the **whole relevant driver**, not a
single map distance. In a crude rare-driver calculation independent sites
at distance $x$ with similar effects and a persistence scale $\tau$ are
weighted by $K(x)^2 e^{-2r(x)\tau}$ for joint carry on two lineages, with
$K$ the conditional tract reach in the paper. This heuristic ignores overlapping
masks and correlated phases. At fixed tract law and positive linear map rate
the integrated weight is finite; longer required persistence narrows the
window. A whole-tract sign rule spends **one** coverage budget regardless
of how many mismatches lie in the mask. Additive selection across a whole
chromosome is a different model and must specify its per-parent weight bound.

## 7. What would actually change the decision?

### Measure the missing signed projection, not another opportunity count

For independent copies 1, 2, with binary labels $z_j$ at a permanent
passenger and tract GC counts $G_j$, define
$X_{12}=\delta\,1_{\{i\in I\}}(z_2-z_1)\operatorname{sgn}(G_2-G_1)$
under the independent mask law for passenger site $i$. Given the population,
$E X_{12}=a$. For fresh independent copies and masks,

$$
 E[(2z_3-1)X_{12}]=(2p-1)a,\qquad E[X_{12}X_{34}]=a^2.
$$

The first statistic is unchanged by exchanging allele labels. It needs a
**third haplotype**, not a reference allele or an ancestral-state call. With
three distinct copies sampled without replacement, multiply its expectation
by $(M-1)(M-2)/M^2$: an informative pair removes exactly one copy of each
label and occurs $M/(M-1)$ times as often. For the square let $g_{ij}$ be
$X_{ij}$ averaged over masks. Since $g_{ii}=0$ and $g_{ij}=g_{ji}$, grouping
the two ordered pairs by zero, one or two shared indices gives exactly

$$
 M^4a^2=(M)_4 E_{\ne}[g_{12}g_{34}]+4(M)_3 E_{\ne}[g_{12}g_{13}]
         +2(M)_2 E_{\ne}[g_{12}^2],
$$

where $E_{\ne}$ samples the displayed indices without replacement ($M\ge4$).
Use independent mask draws even for a repeated pair if estimating products
by Monte Carlo. `check_phase_moments` checks both corrections by enumeration
against the actual `choose` rule. Aggregate raw numerators and the
distinct-pair mismatch denominator on the same sites and histories,
not unweighted ratios from segregating loci. The statistic measures what the
**postulated rule** would do in that population. Test the rule separately in
events identified independently of the inherited passenger, controlling
orientation, initiation, mismatch identity and detection. A cross-section
also needs an explicit stationarity/representativeness argument.

For $d=u\delta$ constant and $a=d\,2p(1-p)R$, $|R|\le1$, the quadratic
piece is at most $d^2(1-1/M)$. At $d=1.4\times10^{-6}$ the large-$M$ binary
target needs a heterozygosity-weighted mean of $(2p-1)R$ near **.373**.
The mean absolute signed tract exposure $|B_i|$ over representative
heterozygous pairs is itself an upper bound on that projection by conditioning
on the pair and using $|2p-1|\le1$. The observed median of entry means .222
is **not that bound for an upper-edge taxon**: complete-tract censoring,
unknown allele frequencies, species weights, one pair and different masks
matter. The 49% opportunity and the near-null shuffled sign squares likewise
do not measure alignment. Fit rates, predicted projection, equilibrium GC
and W/S diversity jointly: the direct W/S scale constrains
$\mu_{S\to W}/(u\delta)$ only under its own assumptions. Increasing $u\delta$
to help passengers tightens that W/S bound; 23 of 275 already exceed the
central human .71% calculation. Sex, age, recombination landscape and event
class require matched **coverage times conditional bias** per heterozygote
per generation, not a product of two differently ascertained averages.

A further joint check uses composition, not just heterozygosity. In a direct
W/S model with S frequency $q$, S→W and W→S mutation probabilities
$\alpha,\beta$ after drive, and fixed heterozygote excess $d$, stationarity
requires

$$
 E q=\frac{\beta}{\alpha+\beta}+
 \frac{1-\alpha-\beta}{\alpha+\beta}\,d\,E[2q(1-q)].
$$

For $\alpha+\beta=2\times10^{-8}$, $d=1.4\times10^{-6}$ and W/S density
.012, the second term alone would be .84. Treating every column as such a
site is untenable at GC near .4. For heterogeneous rates one must average
actual products and mutation fluxes: high-coverage sites may have *less*
remaining variation. For a whole-tract rule substitute its actual marginal
GC gain, not $d$ times every W/S mismatch. Measure covariation of these
fluxes with abundance and generation time before invoking compensating rates.

### Next steps in order

1. **Replicate the edge and decompose the clocks.** Hold out clades and
   census sources, include small and very large taxa with replicate local
   and range-wide samples, and predict total plus the three disjoint
   difference classes. Compare spread-only, common-hazard and dated expansion
   models on the same callable and CpG strata using independent mutation
   inputs. Test time distributions, not diversity-derived $N_e$ against itself.
2. **Distinguish global from local ancestry compression.** Use temporal
   parentage, unlinked IBD covariance, multiple-lineage mergers and local
   ancestry versus physical and genetic distance. Estimate the weak-hazard
   tail in high-recombination controls. Reject a sweep explanation if
   substitution supply, footprint and softness cannot jointly supply the
   necessary capture rate. Test whether the relevant turnover is in years,
   generations or recombination units.
3. **Run the triplet test in phased panels** and separately estimate
   mismatch-dependent contribution and within-class preferences. If the
   carrier projection fails the budget, do not try to rescue it by counting
   more flanks. If it passes, instrument dense evolving backgrounds with
   founder tags, map turnover, measured mutation spectra and phase survival;
   vary true $M$ separately from any scaled-rate approximation. Check multiple
   starts, censoring of long genealogies, GC composition, opportunities and
   both components before interpreting a shoulder. For the compatibility
   route, derive the marginal cost from an explicit viable multilocus
   reproductive model before extrapolating the single-site result.

**Open choice.** Is the proposed limit against independently large baseline
reproductive populations, against independently long local genealogies, or
only an upper quantile against present census? A common collision clock can
explain the first and third while *preventing* the second from being tested.
A real ceiling despite long trees and nonvanishing mutation inputs would
require a different readout, such as direct mismatch selection, or a long
rare tail hidden by the pair-time transform. The current survey does not
choose among these targets.

### Reproduction

From the repository root, Python with NumPy, SciPy and pandas:

```sh
OPENBLAS_NUM_THREADS=1 python3 analysis/passenger/plateau_alternatives.py
OPENBLAS_NUM_THREADS=1 python3 analysis/passenger/plateau_survey.py
```

The first script uses the existing positive-sum stationary solver, checks
class switching with exact-state four-base chains at $M=3,6$, enumerates
shock and compatibility chains, checks the phase estimators and record
subchain, and prints the scenario tables. The second is read-only;
it checks the four-state inversion against a matrix resolvent, sample sizes
and the archived free slopes in `swdef_audit/edge_sensitivity/component_slopes.tsv`.
The matched alternate input is `swdef_audit/current_core_mask_species_summary.tsv`.
No simulated points are survey observations. No result requires files from
the companion worktree to run.
