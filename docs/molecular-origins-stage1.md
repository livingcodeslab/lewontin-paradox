# Molecular origins of Lewontin's plateau — Stage 1 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 1; base branch
`research/plateau-dialectic-2026-12` at `5ecbb8a`, charter commit
`0c19260`, and the repaired Stage 1 artifact commit on the same branch. This stage delivers (i) the initial research inventory
(`docs/molecular-origins-inventory.md`), (ii) an independent verification and
species-specific extension of the genealogy-conditioned neutral reference for
tract occupancy, and (iii) a transparent finite-population prototype comparing
neutral, direct/random-phase-saturated gBGC and demographic-deceleration
scenarios across census sizes (`analysis/molecular_origins_stage1/`).

## 1. Initial research inventory

The inventory classifies established mathematical results, checked Lean
results, paper-level proofs awaiting formalization, numerical/empirical
results, calibration assumptions, invalidated results, open questions and
manuscript-integration targets. Key conclusions from the audit:

- The single-site W/S bound and the transmission-martingale algebra are
  established and Lean-checked. Marginal-coalescent invariance at one site is
  a standard analytic result (Kingman coalescent); `Coalescent.lean` imports
  \(E[T_{\rm MRCA}]=2N_e\) as a definition/analytic hypothesis and verifies its
  algebraic consequences, rather than formalizing the coalescent process; the
  supplement distinguishes this assumption. The old conversion-homogenization
  ceiling \(\pi=\mu/(cL)\) is refuted.
- Linked-passenger and whole-tract calculations are established in Lean and
  paper analyses; sparse calibrated effects are far smaller than required for
  the survey compression.
- The four-base hidden-identity obstruction and finite-population plateaus are
  not yet fully formalized; exact saturation asymptotics and
  sequence-dependent stationary laws are major open frontiers.
- The Lean guard passes (`no sorry/admit/axiom`) and a local `lake build`
  completed (2,121 jobs, Lean `v4.32.0-rc1`, exit code 0; evidence and log
  hash in `analysis/molecular_origins_stage1/operational_evidence.json` and
  `lean_build.log`). This used prebuilt/replayed Mathlib jobs, so it is a
  cached local build rather than fresh-checkout formal verification; only
  unused-variable linter warnings were emitted. See inventory §B.
- Prior Stage 1–4 dialectic work was audited and preserved; invalidated
  corrections and local WIP branches are listed in the inventory.

## 2. Substantive Stage 1 result: genealogy-conditioned neutral reference

### 2.1 Question and data

The empirical both-flank calculation in `analysis/phase/both_flanks.py` and
`results/vgp500/v1/swdef_audit/phase/both_flanks_by_entry.tsv` compares
observed core-tract W/S opportunity to a homogeneous-Poisson reference. A
shared local genealogy changes the local density of W/S differences and
therefore the neutral expectation. We verified the preliminary values quoted
in the charter:

| quantity | homogeneous Poisson | shared genealogy Gamma(2,1) | observed |
|---|---:|---:|---:|
| any-side W/S opportunity, median | 0.240111 | 0.299443 | 0.490350 |
| both-side W/S opportunity, median | 0.087866 | 0.114493 | 0.212967 |

These use the primary `human_2comp` tract mixture and representative
\(\rho=\pi_{\rm ch,core}=0.0029757307\) (median of the 514 core species).
The preliminary rounded numbers in the charter (0.240/0.088, 0.299/0.114,
0.490/0.213) are independently reproduced.

### 2.2 Exact reference formulas

For tract mixture frequencies \(f_i\), means \(m_i\), covered weights
\(w_i=f_im_i/\sum_j f_jm_j\), and decay \(q_i=-\log(1-1/m_i)\), the tract
coverage kernel is \(K(d)=\sum_iw_i e^{-q_id}\). With nearest W/S distances
\(X,Y\) on the two sides of a focal GC-conserving SNP,
\[
q_{\rm any}=E[K(X)+K(Y)-K(X+Y)],\qquad q_{\rm both}=E[K(X+Y)].
\]
Under homogeneous Poisson density \(\rho\), \(X,Y\sim\mathrm{Exp}(\rho)\),
giving
\[
q_{\rm any}=2K_1-K_2,\qquad q_{\rm both}=K_2,\qquad
K_k=\sum_i w_i\left(\frac{\rho}{\rho+q_i}\right)^k.
\]
Under a constant-size shared neutral genealogy conditioned on a focal SNP,
the local tree multiplier is \(Z\sim\Gamma(2,1)\) and conditional density is
\(\rho Z\). Integrating over \(Z\) gives, with \(a_i=q_i/\rho\),
\[
K_{1,\Gamma}=\sum_iw_i\left(1-a_i+a_i^2e^{a_i}E_1(a_i)\right),\quad
K_{2,\Gamma}=\sum_iw_i\left(1-2a_i-a_i^2+a_i^2(3+a_i)e^{a_i}E_1(a_i)\right),
\]
and \(q_{\rm any,\Gamma}=2K_{1,\Gamma}-K_{2,\Gamma}\),
\(q_{\rm both,\Gamma}=K_{2,\Gamma}\). `genealogy_null.py` evaluates these
in 50-digit `mpmath` arithmetic;
`checks.py` verifies every one of the 2,056 stored Gamma values against
independent adaptive quadrature (maximum absolute error
\(1.29\times10^{-12}\) for any-side and \(8.59\times10^{-13}\) for both-side)
and checks 200,000 fixed-seed Monte Carlo draws (q_any 0.29973 vs exact
0.29944; q_both 0.11452 vs exact 0.11449). The previous large-\(a\) series
had incorrectly affected 392 rows (including 103 primary-model species); the
corrected chimpanzee (`Pan troglodytes`) Gamma any-side value is 0.203433
(not 0.174703), and the screened median both-side fraction explained is
0.267509 (26.75%, not 26.30%).

### 2.3 Species-specific results

Raw histogram recomputation independently reproduces the existing
`both_flanks_by_entry.tsv` values within \(10^{-10}\) for all 514 core
species. Results for the primary model:

| subset | n | observed any | observed both | Poisson any | Poisson both | Gamma any | Gamma both | median fraction of excess explained (any / both) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| all core | 514 | 0.490350 | 0.212967 | 0.240111 | 0.087866 | 0.299443 | 0.114493 | **0.2481 / 0.2309** |
| screened census | 191 | 0.471402 | 0.201582 | 0.241721 | 0.088853 | 0.301613 | 0.115481 | **0.2861 / 0.2675** |

Species-level median fractions of the Poisson-to-observed excess explained by
shared neutral genealogy have IQR 0.1661–0.4029 (any) and 0.1638–0.3165
(both) for all core species. Observed opportunity exceeds the Gamma reference
in 511/514 species (any) and 512/514 (both); it exceeds the homogeneous
Poisson reference in all species. The lower bin bounds still exceed the Gamma
reference for both-side opportunity in 497/514 species (upper bounds:
513/514), so the residual excess is not an artifact of the chosen bin
midpoints for most species. Gamma exceeds Poisson in all 514 species for both any-side and both-side
opportunity (minimum any-side excess 0.000208). The shared-genealogy correction adds median 0.0593 /
0.0269 to any/both opportunity, compared with median observed excesses
0.2379 / 0.1244 over Poisson.

### 2.4 Sensitivity to the tract mixture

| model | observed any/both | Poisson any/both | Gamma any/both | median fraction explained any/both |
|---|---:|---:|---:|---:|
| human_2comp | 0.4904 / 0.2130 | 0.2401 / 0.0879 | 0.2994 / 0.1145 | 0.2481 / 0.2309 |
| short_only | 0.3920 / 0.1097 | 0.0909 / 0.0022 | 0.1609 / 0.0102 | 0.2410 / 0.0789 |
| long_shift | 0.6422 / 0.3753 | 0.4683 / 0.2189 | 0.5112 / 0.2740 | 0.2857 / 0.3680 |
| mean_only | 0.4253 / 0.1299 | 0.1097 / 0.0032 | 0.1899 / 0.0143 | 0.2627 / 0.0922 |

The neutral-genealogy correction increases opportunity under every mixture,
but its quantitative share is strongly model-dependent for both-side
occupancy (7.9% to 36.8% median explained). Tract-length/mixture calibration
is therefore a first-order uncertainty for interpreting tract exposure.

### 2.5 Interpretation and limitations

Shared neutral genealogy accounts for roughly one quarter of the median
excess over homogeneous Poisson in the primary mixture, and slightly more in
the screened subset, but leaves a large residual excess in nearly every
species. This is a neutral opportunity correction, not evidence for biased
copying or any molecular mechanism. It must be treated as a baseline in
further tests, not as a cause.

Limitations: the Gamma(2,1) result is the constant-size shared-local-tree
approximation conditioned on a focal SNP; it ignores recombination within
tracts, variation among local trees, nonconstant demography, mutation-rate
heterogeneity, regional GC/callable-mask effects and linkage among multiple
mismatches. Tract lengths are represented by four empirical mixtures and bin
midpoints; all-core includes an unresolved `?` species row, and observations
among species/pairs are not independent. The representative-density check
uses the median core \(\pi_{\rm ch}\); species-specific references use each
species' own core density. These are descriptive occupancy baselines, not
estimates of transmission bias.

## 3. Finite-population prototype across biologically accessible census sizes

The occupancy analysis above conditions on observed \(\pi_{\rm ch}\) and therefore
does not by itself predict diversity as a function of population size. To address
that requirement we added `analysis/molecular_origins_stage1/finite_population.py`,
a deliberately transparent mean-field/diffusion prototype on a 45-point
log-spaced census grid \(N_c=10^2\text{--}10^{13}\) (303 retained rows with
\(M\ge2\) gene copies; outputs `finite_population_predictions.tsv`,
`finite_population_summary.tsv`, `finite_population_metrics.json`).

### 3.1 Model and parameterisation

For gene-copy number \(M=2N_e\), the W/S class frequency \(p\) evolves under
symmetric class mutation \(a=2\mu/3\) and effective genic selection
\(s_{\rm eff}=2u\delta F\) (favouring S), with stationary diffusion density on
\([0,1]\)
\[
  f(p)\propto p^{\alpha-1}(1-p)^{\alpha-1}e^{\gamma p},\qquad
  \alpha=2Ma,\quad \gamma=2Ms_{\rm eff}.
\]
The exact stationary W/S mismatch is evaluated by the confluent-hypergeometric
ratio
\[
  \pi_{\rm ch}=\frac{\alpha}{2\alpha+1}
  \frac{{}_1F_1(\alpha+1;2\alpha+2;\gamma)}
       {{}_1F_1(\alpha;2\alpha;\gamma)}
\]
in 50-digit `mpmath` across the whole grid (no quadrature endpoint approximation
or deterministic-root switch; the \(\gamma=0\) limit is \(\alpha/(2\alpha+1)\)).
The GC-conserving component uses the exact neutral two-state identity
heterozygosity \(H_{\rm id}(M,\nu)=2a_0M/[1+4a_0(M-1)]\),
\(a_0=\nu(1-\nu)\), \(\nu=\mu/3\), multiplied by the same-class pair probability
\((1-\pi_{\rm ch})\):
\[
  \pi_{\rm co}=(1-\pi_{\rm ch})H_{\rm id}(M_{\rm eff},\mu/3).
\]
Under neutrality this decomposition reproduces the exact symmetric four-allele
expectation \(\pi_0(M)=6M\mu/(3+8M\mu)\) up to the \(O(\nu)\) analytic
approximation error (maximum relative error \(1.54\times10^{-9}\) across the
grid). For the random-phase collective-saturation scenario, the event-weighted
tract mixture has frequencies \(f=(0.99475,0.00525)\) and component mean lengths
\(m=(16.9,724.7)\) bp; with \(\lambda_i=\rho m_i\) and
\(m\sim\mathrm{Poisson}(\lambda_i)\),
\[
  F(\rho)=\frac{\sum_i f_i\,E|D_{\lambda_i}|}{\sum_i f_i\lambda_i},
  \qquad \rho=\pi_{\rm ch},
\]
and \(s_{\rm eff}=s_0F(\pi_{\rm ch})\) is solved self-consistently. The long
component represents 18.46% of covered bases; using coverage-length weights
\(w_i=f_im_i/\sum_jf_jm_j\) in a second length multiplication would wrongly give
it a 90.66% effective weight, so coverage weights are used only in the spatial
reach kernel \(K(d)\), not in \(F\). The extra phase-decay hazard
\(\kappa=(2u\delta K_{20})^2/4=3.47\times10^{-13}\) acts as
\(M_{\rm eff}=M/(1+\kappa)\); here \(K_{20}\) is the tract-coverage kernel at an
illustrative 20 bp linked-mismatch separation and the hazard is numerically
negligible at human-calibrated parameters. Parameters are illustrative scenario
inputs, not fitted species estimates: bird/fish mutation calibration
\(\mu=4.608702686559481\times10^{-9}\) (Stage 1 neutral calibration table),
human conversion coverage \(u=7.87\times10^{-6}\), and GC bias
\(\delta=0.178\) (`s_0=2uδ=2.80172×10^{-6}`, `a=2μ/3`).

Scenarios are: neutral with \(N_e/N_c=0.1\) or \(0.001\); direct gBGC with
\(F=1\) and either \(N_e/N_c\); random-phase-saturated gBGC with the same two
mappings; and an illustrative demographic-deceleration competitor
\(N_e=10^6(N_c/10^7)^{0.116768}\) with neutral within-class evolution. All
scenarios use the same mutation calibration and the same four-allele identity
physics so that differences are attributable to copying or demography.

### 3.2 Representative predictions and elasticities

| scenario | census | \(N_e\) | \(\pi_{\rm ch}\) | \(\pi_{\rm co}\) | \(\pi_{\rm total}\) | \(\beta_{\rm total}\) vs \(M\) | F |
|---|---:|---:|---:|---:|---:|---:|---:|
| neutral (high ratio) | \(10^2\) | 10 | \(1.23\times10^{-7}\) | \(6.14\times10^{-8}\) | \(1.84\times10^{-7}\) | 1.000 | 1 |
| neutral (high ratio) | \(10^6\) | \(10^5\) | 0.001226 | 0.000613 | 0.001839 | 0.998 | 1 |
| neutral (high ratio) | \(10^9\) | \(10^8\) | 0.355407 | 0.177703 | 0.533110 | 0.289 | 1 |
| direct gBGC (high ratio) | \(10^6\) | \(10^5\) | 0.001112 | 0.000613 | 0.001725 | 0.881 | 1 |
| direct gBGC (high ratio) | \(10^9\) | \(10^8\) | 0.002188 | 0.275080 | 0.277268 | 0.445 | 1 |
| saturated gBGC (high ratio) | \(10^9\) | \(10^8\) | 0.002429 | 0.275013 | 0.277442 | 0.445 | 0.901 |
| direct gBGC (low ratio) | \(10^9\) | \(10^6\) | 0.002188 | 0.006057 | 0.008245 | 0.726 | 1 |
| saturated gBGC (low ratio) | \(10^9\) | \(10^6\) | 0.002428 | 0.006056 | 0.008483 | 0.706 | 0.901 |
| demographic competitor | \(10^9\) | \(1.71\times10^6\) | 0.020192 | 0.010096 | 0.030288 | 0.960 (vs M; 0.112 vs \(N_c\)) | 1 |

The main finite-population result is a **component-specific plateau** rather
than a total-diversity plateau under the calibrated parameters. Direct gBGC
drives \(\pi_{\rm ch}\) toward the deterministic mutation–drive balance.
Writing \(x=2a/s_0=2\mu/(3u\delta)\), the exact deterministic heterozygosity is
\(H_{\det}=x(\sqrt{1+x^2}-x)=0.002188467859\) (0.218847% at the large-\(M\)
direct-high calculation). Random-phase saturation weakens \(s_{\rm eff}\) by
\(F\approx0.901\) at high diversity, raising the W/S ceiling to 0.242881%—not
0.4669%, which resulted from the previously doubled tract length weighting. However, the GC-conserving identity component keeps growing
in the biologically accessible range and dominates the total once \(N_e\)
exceeds roughly \(10^5\text{--}10^6\). The total log-slope remains positive: over
the grid \(\beta_{\rm total}(M)\) ranges from 1.000 to
\(8.10\times10^{-5}\) for direct high-ratio gBGC and from 1.000 to
\(8.10\times10^{-5}\) for saturated high-ratio gBGC, with the tiny lower values
occurring only when recurrent four-allele mutation drives the total toward its
finite-allele ceiling at astronomically large \(M\). Local elasticities are
converged five-point central log-\(N_c\) derivatives (\(h=10^{-3}\)) evaluated
on the continuous model, not coarse grid differences: at
\(M=632455.532\) the direct high-ratio total elasticity is 0.587554 (not
0.618067), and at \(M=2\times10^6\) its W/S elasticity is 0.000632 (not
0.003571). The additive identity
\(\beta_{\rm total}=(\pi_{\rm ch}/\pi_{\rm total})\beta_{\rm ch}
+(\pi_{\rm co}/\pi_{\rm total})\beta_{\rm co}\) holds to
\(9.7\times10^{-12}\) absolute error across the grid. At \(N_c=10^9\) the
high-ratio direct and saturated scenarios both still have
\(\beta_{\rm total}=0.445\), not a shallow observed-scale slope. At the smallest
population \(M=2\), direct gBGC gives
\(\pi_{\rm ch}=1.228987\times10^{-8}\) and \(\beta_{\rm total}=1.000\), as
expected in the low-mutation limit; the earlier Gauss-Jacobi prototype's
spurious 28% W/S error and 1.400 elasticity are fixed by exact Kummer
evaluation. Random-phase sequence-dependent saturation alone therefore does not
flatten total diversity at human-calibrated parameters. The illustrative
demographic competitor produces
\(\beta_{\rm total}(N_c)=0.1039\text{--}0.1160\) across
\(N_c=10^2\text{--}10^{13}\), matching the shallow slope scale without any
molecular copying effect. Its exponent 0.116768 is chosen to coincide with the
survey slope, so this slope agreement is by construction and is not independent
evidence for or against molecular mechanisms; it is an explicit reminder that
elasticity alone cannot discriminate the explanations.

### 3.3 Checks and interpretation

`checks.py` independently evaluates every one of the 303 stored rows with a
60-digit Kummer ratio (maximum relative error \(5.4\times10^{-12}\)) and 227
rows additionally with `scipy.special.hyp1f1` (maximum relative error
\(5.4\times10^{-12}\)); it includes explicit regressions for the
\(M=2,\gamma\approx1.12\times10^{-5}\) row (exact W/S value and total elasticity
1.000). It also verifies exact neutral four-allele limits (maximum relative
error \(1.54\times10^{-9}\)), the identity decomposition, event-frequency
Poisson-binomial saturation sums (maximum error \(5.3\times10^{-13}\)) and
self-consistent fixed points (maximum relative error \(3.9\times10^{-12}\)),
the corrected long-component base share (18.455%), coverage-kernel \(K_{20}\)
and \(\kappa\), local elasticities against an independent Richardson-extrapolated
3-point continuous derivative (maximum absolute error \(7.8\times10^{-12}\)),
the component elasticity identity (maximum error \(9.7\times10^{-12}\)), and
demographic slopes against the analytic neutral derivative (maximum error
\(1.0\times10^{-11}\)), plus all summary/metrics projections. The model is a
first-stage diffusion/coalescent prototype: it assumes additive W/S selection,
independent within-class identity mixing, no recombination within tracts, a
single constant-size genealogy and no demographic age structure. Its predictions
are scenario-relative and should not be reported as a fitted explanation of the
vertebrate survey.

## 4. Independent review and competing-team checks

Three independent read-only adversarial review passes were run with a separate
reviewer model (`lunaroute/glm-5.3`, medium thinking, ephemeral no-session;
commands, timestamps, prompt/output hashes and inspected-file hashes recorded in
`analysis/molecular_origins_stage1/adversarial_review_evidence.json`). The first
pass (`adversarial_review_initial.md`) independently verified the Gamma repair,
finite-population mathematics and inventory corrections, and returned **REVISE**
only for uncommitted repairs, stale report numbers, stale clean-checkout evidence
and the missing review artifact. After those repairs and commits, the second
pass (`adversarial_review.md`, raw output `adversarial_review_raw.md`) returned
**APPROVE**, conditional on packaging. Following the independent auditor's
finite-population objections (double length weighting and small-population
instability), a third pass (`adversarial_review_round3.md`, raw output
`adversarial_review_round3_raw.md`) reviewed commit `1cc9bfa`, independently
recomputed the Skellam-series saturation factor (`0.90082674` at
`M=2×10^8`), the high-M W/S ceiling (`0.242881%`), all 303 rows via
high-precision Kummer ratios (maximum relative error `5.4×10^{-12}`), the
`M=2` regression (`π_ch=1.22898735×10^{-8}`, `beta_total=0.99999997`), central-difference
elasticities, report/table consistency, Lean scope and inventory §C2. It returned
**APPROVE**, with only minor non-blocking wording/digit fixes (applied in the
subsequent packaging commit); earlier clean-checkout evidence listed 14 hashes,
while the final evidence is regenerated after packaging and hashes every compared
tracked Stage 1 code/data/document/review file. Residual limitations carried to Stage 2 include
constant-size/single-tree Gamma baseline, tract-mixture and any-side binning
sensitivity, scenario/demographic model circularity, the unresolved total
diversity plateau, and the need for programmatic report-number assertions and a
fresh non-cached Lean build. A fourth independent pass
(`adversarial_review_round4.md`, raw output `adversarial_review_round4_raw.md`)
then reviewed commit `e4d172f` after the converged-elasticity, prior-finding,
deterministic-balance and discovery-note repairs. It independently recomputed
the elasticities (`0.5875540488` at `M=632455.532`, `0.0006317077` at
`M=2×10^6`), verified the component identity (`9.7×10^{-12}`), prior-dialectic
corrections, exact `H_det` and tracked note, and returned **REVISE** solely
because clean-checkout evidence predated those edits; all four scientific
objections were verified repaired. The clean-checkout evidence was then
regenerated against the subsequent packaging commit, and per-fit profile paths
were added to the inventory, as recommended.

## 5. Highest-value next steps identified

1. **Extend the neutral baseline** with recombination within tracts, local
   tree variability and species-specific demography/mutation heterogeneity;
   quantify how much residual excess survives. This directly tests whether
   observed exposure requires anything beyond neutral history.
2. **Audit calibration and independent evidence** for conversion-rate factor
   of two, tract mixture, mutation class rates and identity-dependent repair;
   construct the evidence matrix linking molecular discrimination to
   transmission bias.
3. **Extend the finite-population prototype** into a full finite-m parameter
   sweep with recombination/local-tree variation, exact random-phase/finite-\(m\)
   identities, four-allele joint dynamics and Lean-formalized saturation results.
   Retain explicit competing demographic/linked-selection baselines as in §3.
4. **Build discriminating data tests** for demographic/linked-selection
   alternatives and sequence-dependent copying; preserve competing
   explanations rather than selecting parameters to reproduce a plateau.
5. **Extend the verified Lean library** with statement audits and proofs for
   the next saturation and four-base obstruction results (the existing library
   already builds cleanly, as recorded in §1 and inventory §B).

## 6. Reproducibility

Run:

```sh
python3 analysis/molecular_origins_stage1/genealogy_null.py
python3 analysis/molecular_origins_stage1/finite_population.py
python3 analysis/molecular_origins_stage1/checks.py
```

`checks.py` independently replays the raw-histogram calculation for all four
models, verifies every stored Gamma reference against quadrature and Monte
Carlo, confirms agreement with the legacy `both_flanks_by_entry.tsv` and the
charter's preliminary rounded numbers, recomputes every aggregate count, and
independently verifies all finite-population outputs. Both scripts are
deterministic and require no untracked `.pi` files. They also pass in a clean
`git archive` checkout; see `analysis/molecular_origins_stage1/clean_checkout_evidence.json`.
