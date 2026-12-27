# Molecular origins of Lewontin's plateau — Stage 3 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 3, on
`research/plateau-dialectic-2026-12` from the audited Stage 2 baseline
`b4889f3`. Code and outputs are under `analysis/molecular_origins_stage3/`.

## 1. Question and supported conclusion

Can linkage to an explicit neighboring W/S polymorphism and shared tract
transmission rescue a low-diversity molecular plateau without a direct
within-class preference or a population-size-dependent imposed reduction of
effective size?

**Supported conclusion: not under the calibrated minimal model investigated.**
With a single adjacent neighbor (`d=1 bp`, default exploratory vertebrate
recombination `r_bp=1e-8` per bp), the background-selection factor is
`B=0.998947` in the tract-saturating model (`0.999038` direct), suppressing total
diversity relative to the matched unlinked Stage 2 model by at most
`0.0916%` (`0.0842%` direct). The level benchmark (`pi_total<=0.01643`) is met
only for `Nc<=1.778e7` on the grid (22 points), while the elasticity benchmark
(`beta_total in [0,0.1]`) is met only for `Nc>=1e10` (13 points); the two ranges
are disjoint and there are **zero simultaneous qualifying grid points**.
Meeting both benchmarks requires much stronger suppression: the largest
constant `B` satisfying both at any census point is `0.0441` (saturating) or
`0.0501` (direct), and the required `B` falls to `4.34e-8`/`3.90e-8` at high
census; the actual `B` exceeds the required value by at least `22.7x`/`19.3x`
and up to `2.30e7x`/`2.56e7x`. In terms of parameters, at `r=0` this would
require selection `1.81e-10–9.84e-10` (2565–13925x weaker than calibrated
`s_eff`), or mutation rate 2565–15557x larger. Linkage is therefore a
quantitative shortfall of orders of magnitude at the documented calibration,
not a rescue of the low plateau.

## 2. Minimal linked model and assumptions

### 2.1 Focal site and neighboring polymorphism

The focal site is four-nucleotide (`A=W0,T=W1,G=S0,C=S1`). Its class marginal
`H=pi_ch` follows the Stage 2 exact conditional-Dirichlet class diffusion with
`M=2Ne`, `Ne=0.1Nc`, `M=0.2Nc` (proportional mapping; no shallow slope imposed
by construction). Its conditional GC-conserving identity factor is modeled as
a neutral two-state marker \(I\in\{0,1\}\) (symmetric mutation
\(\nu=\mu/3\)) linked to one neighboring W/S polymorphism \(Y\in\{W,S\}\)
(symmetric class mutation \(a=2\mu/3\), genic copying bias \(s_{\rm eff}\)).
No copying rule directly prefers A versus T or G versus C.

The neighbor bias uses the Stage 2 marginal coefficient
\(s_{\rm eff}=2u\delta F(\pi_{\rm ch})\) (direct bias uses \(F=1\)); `F` is
computed once in Stage 2 and is not applied again. The tract mixture
`f=(0.99475,0.00525)`, means `m=(16.9,724.7)` bp, coverage `u=7.87e-6` and
`delta=0.178` are the documented Stage 1–2 calibration inputs. The default
`r_bp=1e-8` per bp per generation is an exploratory typical vertebrate
recombination rate; it is swept from 0 to `1e-5`. The default separation is
`d=1 bp` (adjacent neighbor), with sweeps from 0 to 2000 bp.

### 2.2 Tract coverage, recombination and joint uncoupling

Using covered-base weights \(w_i=f_i m_i/\sum_j f_j m_j\) (the length bias is
retained in the spatial kernel, not applied twice),
\[
 K(d)=\sum_i w_i e^{-q_i d},\qquad q_i=-\log(1-1/m_i).
\]
Physical recombination at separation \(d\) is
\(r_{\rm phys}(d)=\min(1/2,1-(1-r_{\rm bp})^d)\). A neighbor-only conversion
event (not co-covering the focal site) uncouples the pair with probability
\(u(1-K(d))\), giving effective uncoupling
\[
 r_{\rm eff}(d)=\min\!\left(1/2,\ 1-(1-r_{\rm phys}(d))(1-u[1-K(d)])\right).
\]
At `d=1 bp`, `K=0.951494` and `r_eff=3.9174e-7`; at `d=20 bp`,
`K=0.420295`, `r_eff=4.762e-6`. This is the minimal joint specification of
copying bias, mutation, recombination and tract coverage; the neighbor's
marginal W/S bias is \(s_{\rm eff}\), while `K(d)` changes linkage/uncoupling
only. Thus tract saturation is not counted twice.

### 2.3 Focal identity recursion and linkage contribution

Let `q` be focal identity allele frequency and `D` the linkage disequilibrium
between focal identity and neighbor class. For the two-locus diffusion with
mutation rate \(\nu\), genic selection \(s_{\rm eff}\) on the neighbor and
recombination \(r_{\rm eff}\), the exact focal identity heterozygosity
\(Q_{\rm id}=2E[q(1-q)]\) obeys
\[
 L Q_{\rm id}=2\nu(1-2Q_{\rm id})+2s_{\rm eff}(1-2q)D-Q_{\rm id}/M,
\]
so at stationarity
\[
 Q_{\rm id}\left(\frac1M+4\nu\right)=2\nu+2s_{\rm eff}C_{\rm link},
 \qquad C_{\rm link}=E[(1-2q)D].
\]
Linkage-induced suppression occurs precisely when \(C_{\rm link}<0\).
As a controlled background-selection closure for a neutral locus linked to one
selected background with \(s_{\rm eff}\gg a\), recurrent deleterious class
mutation \(a=2\mu/3\) and uncoupling \(r_{\rm eff}\) reduce effective copy
number to \(M_{\rm eff}=B M\) with
\[
 B=\exp\!\left[-\frac{a}{s_{\rm eff}+r_{\rm eff}}\right]\quad(s_{\rm eff}>0),
\]
so with \(\beta=2M\mu/3\),
\[
 Q_{\rm id}^{L}=\frac{B\beta}{2B\beta+1},\qquad
 \pi_{\rm co}^{L}=(1-\pi_{\rm ch})Q_{\rm id}^{L}.
\]
The implied \(C_{\rm link}\) (stored for every linked row) is negative and
satisfies the balance to `1.6e-15` in numerical checks. When \(s_{\rm eff}=0\),
\(B=1\) and neutral recovery is exact. When \(r_{\rm eff}\to1/2\) (linkage off),
`B` approaches 1 (within `3.1e-7` at finite max recombination) and the model
recovers the unlinked control.

### 2.4 Connection to Stage 2 and scope

At `B=1`, the linked expression reduces **exactly** to the Stage 2 unlinked
conditional-Dirichlet result \(\pi_{\rm co}=(1-\pi_{\rm ch})\beta/(2\beta+1)\);
the matched unlinked-biased scenarios are those Stage 2 predictions. No Stage 2
association bound is reused for the linked model: the linked covariance
`C_link` is derived separately and may be negative, which is how linkage can
in principle suppress \(\pi_{\rm co}\). The background-selection formula is a
controlled approximation, not an exact full 8-haplotype linked diffusion; it
assumes weak/diffuse selection (\(s_{\rm eff}\gg a\)), one selected neighbor and
the tract/recombination mapping above. The exact moment balance and the
derived bounds/closure apply only to this specified minimal model. Mechanisms
that change the generator further (asymmetric mutation, direct within-class
preference, identity-dependent repair, context mutation, multi-site linked
selection or population-size-dependent Ne) are outside its scope and are not
bounded by these expressions.

## 3. Matched neutral, unlinked and linked predictions

Selected rows from `stage3_summary.tsv` (full 225-row table in
`stage3_predictions.tsv`; five scenarios × 45 census points). Elasticities are
converged five-point log-Nc derivatives on the continuous model.

| scenario | Nc | pi_ch | pi_co | pi_total | beta_total | B |
|---|---:|---:|---:|---:|---:|---:|
| neutral | 1e2 | 1.229e-7 | 6.145e-8 | 1.843e-7 | 1.000 | 1 |
| neutral | 1e9 | 0.3554 | 0.1777 | 0.5331 | 0.289 | 1 |
| neutral | 1e13 | 0.5000 | 0.2500 | 0.7500 | 4.1e-5 | 1 |
| unlinked direct | 1e9 | 0.002188 | 0.275080 | 0.277268 | 0.4451 | 1 |
| unlinked saturating | 1e9 | 0.002429 | 0.275013 | 0.277442 | 0.4447 | 1 |
| linked direct | 1e9 | 0.002188 | 0.274961 | 0.277149 | 0.4453 | 0.999038 |
| linked saturating | 1e9 | 0.002429 | 0.274883 | 0.277312 | 0.4450 | 0.998947 |
| unlinked saturating | 1e13 | 0.002429 | 0.498745 | 0.501174 | 8.1e-5 | 1 |
| linked saturating | 1e13 | 0.002429 | 0.498745 | 0.501174 | 8.1e-5 | 0.998947 |

Linked and unlinked total diversities are nearly indistinguishable
(`0.277312` vs `0.277442` at `Nc=1e9`; difference `4.7e-4` relative). The
maximum total suppression across the grid is `0.0916%` (saturating) and
`0.0842%` (direct), occurring near `Nc=1e8` (grid point `5.623e7`); it vanishes toward high census as
identity mutation saturation dominates. Figures:
`analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf`
and `fig_stage3_budget_linkage.pdf`.

**Limiting regimes.** As \(M\to\infty\) at fixed `B>0`,
\(Q_{\rm id}\to1/2\) and linked total tends to
`pi_ch + (1-pi_ch)/2`—`0.501174` saturating and `0.501054` direct at `Nc=1e13`:
ordinary four-allele mutation saturation, not a low plateau. At `s_eff=0`,
neutral recovery is exact. As `r_eff->1/2` (linkage off), `B->1` within the
stated tolerance. The suppression fraction
`1-Q_id^L/Q_id^U = (1-B)/(2B beta+1)` is largest at small `beta` (low census)
and decays toward zero at high census; it peaks at only `0.0916%`.

## 4. Suppression budget for simultaneous level and elasticity benchmarks

The benchmarks are `pi_total<=0.01643` and total elasticity in `[0,0.1]`
(diagnostics, not empirical confidence bounds). For each census point we
inverted the linked level equation for the maximum `B` allowing
`pi_total<=0.01643`, scanned constant `B` with the analytic linked elasticity
to find the maximum `B` satisfying both, and compared with the calibrated
`B`. Full table: `stage3_suppression_budget.tsv`.

| bias | Nc | pi_total unlinked / linked | beta_total unlinked / linked | B actual | B required (both) | actual/required | required s at r=0 | actual s / required |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| saturating | 1e8 | 0.057020 / 0.056969 | 0.852620 / 0.852685 | 0.998947 | 0.004359 | 229.2 | 5.65e-10 | 4465 |
| saturating | 1e9 | 0.277442 / 0.277312 | 0.444707 / 0.444963 | 0.998947 | 0.0004309 | 2318 | 3.96e-10 | 6366 |
| saturating | 1e10 | 0.463683 / 0.463647 | 0.074851 / 0.074924 | 0.998947 | 4.26e-5 | 23451 | 3.05e-10 | 8267 |
| saturating | 1e13 | 0.501174 / 0.501174 | 8.10e-5 / 8.11e-5 | 0.998947 | 4.34e-8 | 2.30e7 | 1.81e-10 | 13925 |
| direct | 1e9 | 0.277268 / 0.277149 | 0.445093 / 0.445328 | 0.999038 | 0.0003869 | 2582 | 3.91e-10 | 7165 |
| direct | 1e13 | 0.501054 / 0.501054 | 8.10e-5 / 8.11e-5 | 0.999038 | 3.90e-8 | 2.56e7 | 1.80e-10 | 15557 |

Key ranges (both direct and saturating):
- **Level-only qualifying range:** `Nc=100–1.778e7` (22 grid points).
- **Elasticity-only qualifying range:** `Nc=1e10–1e13` (13 grid points).
- **Disjoint gap:** `1.778e7 < Nc < 1e10`; **simultaneous linked points = 0**
  and simultaneous unlinked points = 0. No contiguous qualifying range exists
  for the calibrated linked model.
- **Required B range for simultaneous benchmarks:** `4.34e-8–0.0441`
  saturating (`3.90e-8–0.0518` direct). Actual/required factor:
  `22.7–2.30e7` saturating (`19.3–2.56e7` direct).
- **Parameter thresholds:** at `r=0`, required selection
  `1.81e-10–9.84e-10` saturating (`1.80e-10–1.04e-9` direct), i.e.
  `2565–13925x` weaker than actual `s_eff`; equivalently required class
  mutation rate `2565–15557x` larger at fixed `s_eff`.

A constant-B sweep (`stage3_constant_B_simultaneous.tsv`) shows that if `B` were
freely imposed as a population-size-independent factor, simultaneous
qualification would require `B<=0.0447` saturating (`<=0.0501` direct), with
the largest qualifying `B` only at `Nc=5.623e6`; qualifying spans require
extreme suppression (e.g. `B<=1e-9` for the full high-census range). This is
orders of magnitude below the calibrated `B=0.9989`. Moreover, even at the
strongest tested calibrated neighbor case (`s_scale=0.01`, `d=1 bp`), the
non-shared tract term `u(1-K)` keeps `r_eff` finite and limits `B` to
`0.9927`. Achieving the required suppression would require either implausibly
weak selection/strong mutation or a population-size-dependent imposed Ne
reduction, which the Stage 3 question excludes.

The continuous inversion gives required `B` range `4.34e-8–0.0441`; the
constant-B grid sweep's largest qualifying `B` is `0.0447`, the difference
being grid quantization of census and `B`. The `r_eff` mapping above counts
neighbor-only conversion tracts as uncoupling; focal-only biased tracts would
also break LD and add up to a comparable `u(1-K)` term. Omitting that term
slightly understates `r_eff` and therefore slightly overstates `B` (suppression);
the effect is only ~`1e-4` relative in `B` and lies in the conservative
direction for the negative conclusion.

## 5. Linkage sensitivity

From `stage3_linkage_sensitivity.tsv` (all at default Nc unless stated):

- **Separation sweep** (`d=0,1,2,5,10,20,37,50,100,300,725,2000 bp`):
  saturating `B` at `Nc=1e9` ranges from `0.998783` (`d=0`) to `0.998947`
  (`d=1`), `0.999578` (`d=20`) and `0.999899` (`d=2000`); maximum total
  suppression across all separations/censuses is `0.094%` (direct) / `0.104%`
  (saturating). `K(d)` and `r_eff` are recorded per row (`K(1)=0.951494`,
  `K(20)=0.420295`).
- **`r_bp` sweep** (`0–1e-5` per bp at `d=1`, `Nc=1e9`): `B` changes only from
  `0.998943` (`r_bp=0`) to `0.999762` (`r_bp=1e-5`); no regime approaches the
  required suppression.
- **`s_scale` sweep** (`0.01–10` at `d=1`, `Nc=1e9`): `B` ranges
  `0.992659–0.999880`; even 100-fold weaker selection at this adjacent
  separation cannot reach `B~1e-4–1e-8`.
- **Linkage-off recovery:** at `r_bp` large or very large separation,
  `r_eff->1/2` and `B->1` (max `|B-1|=3.07e-7` in checks), recovering the
  unlinked control.

## 6. Independent verification, tolerances and discrepancies

`checks.py` writes `stage3_validation.json` and `stage3_small_two_locus.tsv`.
It uses genuinely distinct methods and documents discrepancies:

- **Neutral/unlinked recovery:** exact Stage 2 conditional law at `B=1` for
  all unlinked rows; linked `s_eff=0` gives `B=1`. The covariance balance
  reproduces stored `C_link` to `1.62e-15` by construction (since `C_link` was
  inverted from the balance), which confirms internal algebra rather than
  independently validating the BGS closure; independent corroboration of the
  BGS suppression ratio is limited to the exact small-M two-locus chains below
  (contrived scaled parameters), while high-γ regimes rely on the independent
  quadrature/deterministic limits.
- **Independent evaluator:** separate SciPy/mpmath Kummer moments,
  mpmath-Bessel saturation and 7-point log derivative, compared with production
  5-point `h=1e-3` derivatives (max abs error `3.48e-12`, tolerance `5e-7`).
- **Tract/recombination arithmetic:** independent evaluation of `K(d)` and
  `r_eff(d)`; `K(0)=1`, monotone decay, `K(1)=0.9514938676`,
  `K(20)=0.4202949826`, `r_eff(1)=3.91743258e-7`; double-counting guard checks
  `B=exp[-a/(s_eff+r_eff)]` with `s_eff` used once.
- **Exact finite-M two-locus WF chains** (`M=4,8,12`, scaled `mu=0.02`,
  `s=0.2` or 0, `r=0/0.5`) use a **matched genic selection map**:
  `Y=1` weights `1+s(1-p)`, `Y=0` weights `1-sp`, verified to give exactly
  `p'=p+s p(1-p)` and therefore the same diffusion drift convention as the
  paper model (no normalized-fitness mismatch). Results: neutral finite-M
  discrete/diffusion discrepancy up to `23.95%` at `M=4`; `r=0.5` recovers
  neutral within `1.8%`; `r=0` reduces Q for `s>0`; the BGS suppression ratio
  predicts the exact `r=0`/`r=0.5` suppression ratio within `6.21%` across
  `M=4,8,12` (raw Q BGS error up to `28.9%`, attributable to finite-M
  factors); documented, not hidden.
- **BGS functional sensitivity:** `B=exp(-x)` vs `1/(1+x)` differs by
  `<=5.5e-7` at calibrated `x~0.001`; conclusions unchanged.
- **High-M and linkage-off limits:** `Q_id->1/2`, linked total
  `->H+(1-H)/2`; `B->1` as `r_eff->1/2`.
- **Budget algebra:** required-B inversions and simultaneous flags evaluated
  independently; actual B exceeds required B everywhere; all contiguous range
  endpoints and threshold assertions are hard-coded in `checks.py`.

## 7. Lean formalization and build status

`lean/src/LewontinParadox/Stage3LinkageElasticity.lean` formalizes the new
linkage diagnostics: `log_scale_cancels` (constant multiplicative factors
cancel in log differences), `constant_linkage_scale_invariance` (a
population-size-independent linkage factor changes level but not discrete
log-log elasticity) and `level_ceiling_infeasible` (if the GC-changing
component exceeds a ceiling, no nonnegative GC-conserving component can meet
it). It is imported by `LewontinParadox.lean`.

Local `lake build` passed (`2,123` jobs; log and hash in
`lean_build_evidence.json`). A fresh non-cached build attempt (copying `lean/`
without `.lake` and running `timeout 240 lake build`) timed out after compiling
Mathlib to target `1516/2131`; recorded honestly in
`lean_fresh_build_attempt.log` and `lean_build_evidence.json`. The fresh-build
timeout is an environment limitation, not a claim of completed clean-build
verification.

## 8. Scope, calibration limits and open issues

- The linked model is a minimal one-neighbor two-locus diffusion with a
  background-selection closure; it does not model multi-site linked selection,
  context/strand-dependent mutation, direct within-class repair preference,
  gene conversion tract gradients or population structure. Its quantitative
  negative conclusion is restricted to these mechanisms and calibration inputs.
- `r_bp=1e-8` per bp is exploratory; the sensitivity sweep over 0–1e-5 shows the
  conclusion is insensitive. Tract mixture, `u`, `delta` and `mu` are the
  documented Stage 1–2 proxy calibration, not fitted species parameters.
- BGS assumes weak/diffuse selection and one selected background; exact
  small-M chains document finite-M and BGS approximation errors. The high-γ
  linked regime is covered by independent quadrature and deterministic limits,
  not by exact small-M chains.
- The simultaneous benchmarks are diagnostics, not empirical confidence
  bounds; satisfying them at extreme imposed `B` would require population-size-
  dependent effective-size reduction, which this stage explicitly excludes.
- Open questions: multi-site linked selection/backgrounds, identity-dependent
  repair/mutation, sequence thermodynamics, demographic history and finite
  species ages, and absolute calibration of recombination/conversion maps.

## 9. Independent adversarial review

An independent read-only review by `lunaroute/glm-5.3` (low thinking,
ephemeral no-session) examined the Stage 3 derivation, code, outputs, checks
and Lean module; command, timestamps and hashes are recorded in
`analysis/molecular_origins_stage3/adversarial_review_evidence.json`, with
verbatim output in `adversarial_review_raw.md` and summary in
`adversarial_review.md`. The initial pass returned **REVISE** for one table
error (the "required s at r=0" column had transcription errors) and minor
wording/caveat issues; all code, TSVs, metrics, checks and Lean artifacts were
verified correct. The table values, maximum-suppression location, continuous
vs grid-sweep provenance, `r_eff` asymmetry caveat and `C_link` consistency
caveat were corrected in the packaging commit. Figure PDF tick labels were
verified by text extraction to be distinct readable values (scientific
notation/nonzero ticks). A subsequent confirmation review
(`adversarial_review_round2.md` / `adversarial_review_round2_raw.md`) verified
all table corrections and caveats against the TSVs/metrics/discovery note and
returned **APPROVE** with no remaining issues. Residual limitations are recorded
in §8 and in the review reports.

## 10. Reproduction

```sh
python3 analysis/molecular_origins_stage3/run.py
python3 analysis/molecular_origins_stage3/checks.py
Rscript analysis/molecular_origins_stage3/plot_stage3.R
```
