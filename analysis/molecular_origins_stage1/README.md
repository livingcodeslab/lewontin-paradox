# Stage 1 molecular-origins analysis: genealogy-conditioned tract occupancy

Independent replay of the core-tract union/both-flank opportunity baseline and
extension to a shared neutral genealogy conditional on a focal SNP.

## Files

- `genealogy_null.py` — reads the committed `results/vgp500/v1/tract_opportunity.tsv.gz`
  histogram and `tract_opportunity` species metadata; recomputes observed
  `any_ws` and `both_sides` opportunity for four tract mixtures; evaluates
  homogeneous-Poisson and Gamma(2,1) shared-genealogy references for every
  core species; writes the tables below.
- `checks.py` — independent numerical-quadrature and fixed-seed Monte Carlo
  verification, raw-histogram recomputation, model/output consistency checks
  and verification of the preliminary published rounded values.
- `finite_population.py` — finite-M diffusion/coalescent prototype comparing
  neutral, direct gBGC, random-phase-saturated gBGC and demographic-deceleration
  scenarios on a 45-point census grid; writes `finite_population_predictions.tsv`,
  `finite_population_summary.tsv` and `finite_population_metrics.json`.
- `genealogy_null_by_species.tsv` — 2,056 rows (514 species × 4 models) with
  observed and reference opportunities, binning bounds and fraction of excess
  explained.
- `genealogy_null_summary.tsv` — model/subset summaries.
- `genealogy_null_metrics.json` — headline representative-density and primary
  model metrics.
- `adversarial_review.md`, `adversarial_review_initial.md`, `adversarial_review_raw.md`,
  `adversarial_review_round3.md`, `adversarial_review_round3_raw.md` and
  `adversarial_review_evidence.json` — independent adversarial review reports
  and provenance, including the final round-3 APPROVE verdict and independently
  recomputed values.
- `clean_checkout_evidence.json` — clean `git archive` reproduction hashes and exit
  codes; `operational_evidence.json` and `lean_build.log` — fetch and full Lean build
  evidence.

## Run

```sh
python3 analysis/molecular_origins_stage1/genealogy_null.py
python3 analysis/molecular_origins_stage1/finite_population.py
python3 analysis/molecular_origins_stage1/checks.py
```

## Method summary

For a tract mixture with event frequencies \(f_i\), mean lengths \(m_i\),
covered-base weights \(w_i=f_im_i/\sum_j f_jm_j\), and decay rates
\(q_i=-\log(1-1/m_i)\), the coverage kernel is
\(K(d)=\sum_i w_i e^{-q_id}\) (with \(K(\infty)=0\)).  Given nearest W/S
distances \(X,Y\) on the two sides of a focal GC-conserving SNP, the
probabilities of any-side and both-side W/S occupancy are
\(q_{\rm any}=E[K(X)+K(Y)-K(X+Y)]\) and \(q_{\rm both}=E[K(X+Y)]\).

Under homogeneous Poisson W/S positions at density \(\rho\), \(X,Y\sim
\mathrm{Exp}(\rho)\):
\[
q_{\rm any}=2K_1(\rho)-K_2(\rho),\quad q_{\rm both}=K_2(\rho),\quad
K_1(\rho)=\sum_iw_i\frac{\rho}{\rho+q_i},\quad
K_2(\rho)=\sum_iw_i\left(\frac{\rho}{\rho+q_i}\right)^2.
\]

Under a shared constant-size neutral genealogy conditional on a focal SNP,
the local tree-length multiplier is \(Z\sim\Gamma(2,1)\); conditional W/S
density is \(\rho Z\).  Integrating over \(Z\) gives closed forms with
\(a_i=q_i/\rho\):
\[
E\!\left[\frac{Z}{Z+a}\right]=1-a+a^2e^aE_1(a),\qquad
E\!\left[\left(\frac{Z}{Z+a}\right)^2\right]
=1-2a-a^2+a^2(3+a)e^aE_1(a),
\]
and the same mixture \(q_{\rm any}=2K_{1,\Gamma}-K_{2,\Gamma}\),
\(q_{\rm both}=K_{2,\Gamma}\).  `genealogy_null.py` evaluates these in 50-digit `mpmath`
arithmetic (no large-\(a\) truncation), and `checks.py` verifies every stored
value against independent adaptive quadrature and Monte Carlo.

The primary tract mixture is `human_2comp` (frequencies 0.99475/0.00525,
means 16.9/724.7 bp).  All-core has 514 species; the screened census subset is
191 species with finite census and `flag == 0`.  No claim of copying bias is
made: this is a neutral-opportunity reference.


## Finite-population prototype

`finite_population.py` is a transparent scenario prototype, not a fitted
mechanistic model. It evaluates the stationary W/S class diffusion with
symmetric class mutation \(a=2\mu/3\) and effective selection
\(s_{\rm eff}=2u\delta F\) via exact Kummer ratios in 50-digit mpmath, the
exact neutral two-state within-class identity heterozygosity, and the neutral
four-allele limit check \(\pi_0=6M\mu/(3+8M\mu)\). For random-phase
saturation, \(F(\rho)=\sum_i f_i E|D_{\lambda_i}|/\sum_i f_i\lambda_i\)
uses event frequencies \(f_i\) and \(\lambda_i=\rho m_i\); coverage-length
weights are reserved for the spatial reach kernel \(K(d)\). It compares
high/low \(N_e/N_c\) mappings, direct and random-phase-saturated gBGC, and an
illustrative demographic mapping \(N_e=10^6(N_c/10^7)^{0.116768}\).
`checks.py` independently validates all 303 stored rows with high-precision
Kummer ratios (plus scipy hyp1f1 in its safe range), checks exact neutral
four-allele limits, exact Kummer/direct Poisson-binomial event-weighted
saturation sums and fixed points, converged continuous-model elasticities
(five-point log-Nc, \(h=10^{-3}\)) checked against an independent Richardson
3-point derivative and the component weighted-average identity, and exact
summary projections.
