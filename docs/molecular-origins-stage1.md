# Molecular origins of Lewontin's plateau — Stage 1 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 1; base branch
`research/plateau-dialectic-2026-12` at `5ecbb8a` plus charter commit
`0c19260`. This stage delivers (i) the initial research inventory
(`docs/molecular-origins-inventory.md`), and (ii) an independent verification
and species-specific extension of the genealogy-conditioned neutral reference
for tract occupancy (`analysis/molecular_origins_stage1/`).

## 1. Initial research inventory

The inventory classifies established mathematical results, checked Lean
results, paper-level proofs awaiting formalization, numerical/empirical
results, calibration assumptions, invalidated results, open questions and
manuscript-integration targets. Key conclusions from the audit:

- The single-site W/S bound and the transmission-martingale / marginal-
  coalescent invariance are established and Lean-checked. The old
  conversion-homogenization ceiling \(\pi=\mu/(cL)\) is refuted.
- Linked-passenger and whole-tract calculations are established in Lean and
  paper analyses; sparse calibrated effects are far smaller than required for
  the survey compression.
- The four-base hidden-identity obstruction and finite-population plateaus are
  not yet fully formalized; exact saturation asymptotics and
  sequence-dependent stationary laws are major open frontiers.
- The current Lean guard passes (`no sorry/admit/axiom`); a local Stage 1
  `lean/ci.sh` run timed out fetching prebuilt Mathlib oleans, so a full fresh
  Lean build was not independently completed in this stage (see inventory §B).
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
using a stable large-\(a\) expansion; `checks.py` verifies them against
adaptive quadrature (error \(<2e-9\)) and 200,000 fixed-seed Monte Carlo
draws (q_any 0.29973 vs exact 0.29944; q_both 0.11452 vs 0.11449).

### 2.3 Species-specific results

Raw histogram recomputation independently reproduces the existing
`both_flanks_by_entry.tsv` values within \(10^{-10}\) for all 514 core
species. Results for the primary model:

| subset | n | observed any | observed both | Poisson any | Poisson both | Gamma any | Gamma both | median fraction of excess explained (any / both) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| all core | 514 | 0.490350 | 0.212967 | 0.240111 | 0.087866 | 0.299443 | 0.114493 | **0.2475 / 0.2309** |
| screened census | 191 | 0.471402 | 0.201582 | 0.241721 | 0.088853 | 0.301613 | 0.115481 | **0.2861 / 0.2630** |

Species-level median fractions of the Poisson-to-observed excess explained by
shared neutral genealogy have IQR 0.1379–0.4023 (any) and 0.1632–0.3165
(both) for all core species. Observed opportunity exceeds the Gamma reference
in 511/514 species (any) and 512/514 (both); it exceeds the homogeneous
Poisson reference in all species. The lower bin bounds still exceed the Gamma
reference for both-side opportunity in 497/514 species (upper bounds:
513/514), so the residual excess is not an artifact of the chosen bin
midpoints for most species. Gamma exceeds Poisson in 508/514 species for any
and all 514 for both. The shared-genealogy correction adds median 0.0593 /
0.0269 to any/both opportunity, compared with median observed excesses
0.2379 / 0.1244 over Poisson.

### 2.4 Sensitivity to the tract mixture

| model | observed any/both | Poisson any/both | Gamma any/both | median fraction explained any/both |
|---|---:|---:|---:|---:|
| human_2comp | 0.4904 / 0.2130 | 0.2401 / 0.0879 | 0.2994 / 0.1145 | 0.2475 / 0.2309 |
| short_only | 0.3920 / 0.1097 | 0.0909 / 0.0022 | 0.1609 / 0.0102 | 0.2410 / 0.0789 |
| long_shift | 0.6422 / 0.3753 | 0.4683 / 0.2189 | 0.5112 / 0.2740 | 0.2753 / 0.3678 |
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

## 3. Highest-value next steps identified

1. **Extend the neutral baseline** with recombination within tracts, local
   tree variability and species-specific demography/mutation heterogeneity;
   quantify how much residual excess survives. This directly tests whether
   observed exposure requires anything beyond neutral history.
2. **Audit calibration and independent evidence** for conversion-rate factor
   of two, tract mixture, mutation class rates and identity-dependent repair;
   construct the evidence matrix linking molecular discrimination to
   transmission bias.
3. **Develop finite-population theory/formulation** for sequence-dependent
   copying and saturation across biologically accessible \(M\), including
   exact random-phase/finite-\(m\) identities and formal Lean results.
4. **Build discriminating data tests** for demographic/linked-selection
   alternatives and sequence-dependent copying; preserve competing
   explanations rather than selecting parameters to reproduce a plateau.
5. **Re-run a full Lean build** in an environment with prebuilt Mathlib cache;
   prove the next saturation and four-base obstruction statements with
   statement audits.

## 4. Reproducibility

Run:

```sh
python3 analysis/molecular_origins_stage1/genealogy_null.py
python3 analysis/molecular_origins_stage1/checks.py
```

`checks.py` independently replays the raw-histogram calculation for all four
models, verifies the closed-form Gamma reference against quadrature and Monte
Carlo, confirms agreement with the legacy `both_flanks_by_entry.tsv` and the
charter's preliminary rounded numbers, and recomputes every aggregate count.
All Stage 1 artifacts are deterministic and require no untracked `.pi` files.
