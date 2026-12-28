# Molecular origins of Lewontin's plateau — Stage 3 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 3, on
`research/plateau-dialectic-2026-12` from the audited Stage 2 baseline
`b4889f3`. Code and outputs are under `analysis/molecular_origins_stage3/`.

## 1. Question and supported conclusion

Can linkage to a neighboring W/S polymorphism and shared tract transmission
rescue a low-diversity molecular plateau without direct within-class preference
or an imposed population-size-dependent reduction of effective size?

**Supported uncertainty-bounded conclusion: no under the calibrated joint model,
even granting a deliberately conservative linkage-suppression envelope.** We
build the explicit eight-haplotype model and derive the exact focal generator
identity (below). Because no closed-form stationary solution exists across
`Nc=1e2–1e13`, we do not impose an unsupported effective-size closure. Instead
we bracket linked predictions between matched unlinked Stage 2 values and a
conservative uncertainty envelope: a two-W/S-site background-selection baseline
`S_base=1-exp[-2a/(s_eff+r_eff)]`, amplified by an explicit **100-fold safety
guard** and capped at `25%` (`S_env=min(0.25,100 S_base)`). Across exact
finite-`M` eight-haplotype chains the largest exact total suppression relative
to `S_base` is `0.0242` (a >40-fold margin before the additional 100-fold
guard), and the exact deterministic infinite-population fixed point has zero
linkage suppression.

At default `d=1 bp`, `r_bp=1e-8` per bp, the calibrated baseline is
`S_base=0.002105` saturating (`0.001922` direct); the nominal linked total at
`Nc=1e9` is `0.276858` saturating versus unlinked `0.277442`, and the full
uncertainty envelope is `[0.219030, 0.277442]`. Even at the envelope's maximum
suppression (`21.05%` saturating / `19.22%` direct), the level benchmark
`pi_total<=0.01643` is met only for `Nc<=3.114e7` on the continuous lower
envelope (22 grid points through `Nc=1.778e7`), while the elasticity band
`beta_total in [0,0.1]` begins only near `Nc=7.28e9` (13 grid points from
`1e10` to `1e13`); there are **zero simultaneous qualifying points** for
upper, nominal, or lower envelope curves. At `Nc=1e9` the required total
suppression for the level benchmark is `94.1%`; at high census it reaches
`96.72%` (`required/envelope` shortfall up to `4.59x` saturating / `5.03x`
direct). The minimum total elasticity attainable anywhere the lower-envelope
level holds is `0.5997` saturating (`0.5876` direct), far above `0.1`, and the
minimum lower-envelope total where elasticity is in band is `0.3661` (`0.3744`
direct), far above `0.01643`.

## 2. Explicit eight-haplotype joint model

### 2.1 State, copying, mutation, recombination and tract coverage

State is the eight haplotypes `(b,y)`, focal base `b in {A,T,G,C}` with
`F=I_c(b)` (S for G,C) and neighbor W/S class `y in {W,S}` with `Y=I_y(y)`.
Let `p_h` be haplotype frequencies, `x_b=sum_y p_{b,y}`, focal class
`p=x_G+x_C`, neighbor class `y_S=sum_b p_{b,S}`, and
`d_b=p_{b,S}-x_b y_S`. The joint diffusion generator has:

1. **Copying/transmission drift (class-only, no within-class preference):**
   \[
   b_h^{\rm sel}=s_{\rm eff}p_h[(F_h-p)+(Y_h-y_S)],
   \qquad s_{\rm eff}=2u\delta F(\pi_{\rm ch})
   \]
   with `F` evaluated once in the Stage 2 saturation fixed point. The exact
   finite-`M` chain uses the matched linear genic map
   `p_h -> p_h[1+s_eff((F_h-p)+(Y_h-y_S))]`.
2. **Mutation:** focal symmetric Jukes-Cantor mutation (each other base
   `mu/3`; class flip `a=2mu/3`, within-class `nu=mu/3`) and neighbor
   symmetric class flip `a=2mu/3`.
3. **Shared-tract recombination/uncoupling:** with corrected event-weighted
   mixture `f=(0.99475,0.00525)`, means `m=(16.9,724.7) bp`, covered-base
   weights `w_i=f_i m_i/sum f m`, `q_i=-log(1-1/m_i)`,
   \[
   K(d)=\sum_i w_i e^{-q_i d},\quad
   r_{\rm phys}(d)=\min(1/2,1-(1-r_{\rm bp})^d),
   \]
   \[
   r_{\rm eff}(d)=\min(1/2,\ 1-(1-r_{\rm phys}(d))(1-u[1-K(d)])).
   \]
   Reassortment drift is `-r_eff(p_h-x_b y_y)` with target product
   `x_b y_y` (neighbor W/S marginals); `r_eff` is in `[0,1/2]`.
   Default `d=1 bp`, `r_bp=1e-8` (exploratory vertebrate rate, swept
   0–1e-5); at `d=1`, `K=0.951494`, `r_eff=3.9174e-7`.

### 2.2 Valid focal identity recursion/generator

For any focal-only observable `f(x)` (where `x=(x_A,x_T,x_G,x_C)`), the full
joint generator reduces **exactly** to the Stage 2 four-allele operator plus a
linkage covariance term:
\[
 L_{\rm full} f(x)
 = L_{\rm Stage2}^{(s_{\rm eff},\mu)} f(x)
 + s_{\rm eff}\sum_{b} d_b\,\frac{\partial f}{\partial x_b}.
\]
The single-site operator `L_Stage2` contains focal symmetric mutation, genetic
drift with coefficient `1/(2M)`, and focal class selection
`s_eff x_b(F_b-p)`. The extra term is the only linkage contribution. This avoids
the rejected scalar exact-balance claim and avoids conditioning identity on a
class: we use unconditional observables
\[
 H=2p(1-p),\qquad Q_{\rm co}=2(x_Ax_T+x_Gx_C),\qquad T=H+Q_{\rm co}.
\]
For example, the exact stationary identity for `Q_co` is
\[
 E[L_{\rm Stage2}Q_{\rm co}] + 2s_{\rm eff} E[d_Ax_T+d_Tx_A+d_Gx_C+d_Cx_G]=0,
\]
and for the focal class `p`, the exact class drift is
\[
 L_{\rm full} p = s_{\rm eff}[p(1-p)+D_{f,y}] + a(1-2p),
 \qquad D_{f,y}=d_G+d_C.
\]
`checks.py` verifies the decomposition symbolically for `H`, `Q_co`, `T` and
class drift (`symbolic_generator_identity`, all residuals exactly zero), and
evaluates the linkage covariance term directly from joint stationary haplotype
ensembles of exact eight-haplotype chains, not by inverting an assumed scalar
balance. At `M=4, mu=.001, s=.01, r=0` the joint-haplotype linkage forcing is
`-2.987e-10` for `Q_co` and `-5.968e-10` for `H`; at
`M=4, mu=.02, s=.2, r=0` it is `-2.342e-5` (`Q_co`) and `-3.327e-5` (`H`),
opposite in sign to the positive Stage 2 mutation/drift terms. The exact
discrete-WF stationary law has residual `O(mu,s,r)` relative to the continuous
generator (e.g. `1.66e-4` at the weak test), which is why the exact identity is
verified at generator level symbolically and the joint covariance term is
measured directly rather than asserted to cancel in the discrete chain.

**No double-counting.** `F(pi_ch)` is evaluated once and enters only `s_eff`;
`K(d)` enters only `r_eff`; there is no second saturation/coverage factor.
**Connection to Stage 2.** Dropping the linkage term (or `s_eff=0`) recovers
the Stage 2 four-allele generator exactly; the matched unlinked-biased
predictions are the audited Stage 2 conditional-Dirichlet model with the same
`s_eff`. Stage 2 association bounds are not reused.

### 2.3 Conservative linkage uncertainty envelope (replaces M_eff closure)

No population-size-dependent effective-size reduction is imposed as an exact
prediction. To make the negative decision controlled, we use the classical
two-W/S-site background-selection baseline and an explicit safety envelope:
\[
 S_{\rm base}(M,d)=\begin{cases}
 1-\exp[-2a/(s_{\rm eff}+r_{\rm eff})],& s_{\rm eff}>0\\
 0,& s_{\rm eff}=0,
 \end{cases}
 \quad S_{\rm nominal}=S_{\rm base},\quad
 S_{\rm env}=\min(0.25,\ 100\,S_{\rm base}).
\]
The factor `2a` accounts for both selected W/S classes (focal and neighbor);
`S_base->0` as `r_eff->1` or `s_eff->0`; `S_env` is deliberately constant in
`M` (conservative, since the exact deterministic `M->infinity` limit has zero
suppression). Linked predictions are reported as intervals
\[
 [(1-S_{\rm env})X_{\rm unlinked},\ X_{\rm unlinked}]
\]
for `X in {pi_ch,pi_co,pi_total}`, with nominal `(1-S_nominal)X_unlinked`.
This is a **bounded decision envelope, not an exact solution** of the joint
diffusion. It is controlled by: (i) exact finite-`M` eight-haplotype chains
(ten cases, weak to strong selection; maximum exact total suppression is
`0.0242 S_base`, and all exact suppressions lie below `S_env`); (ii) exact
symbolic focal generator identity; (iii) exact deterministic infinite-population
fixed point (below); and (iv) independent Kummer/Bessel pointwise and
elasticity checks (max errors `4.95e-13`, `1.27e-12`). The envelope is the
explicit uncertainty statement; the calibrated mechanism is not claimed to
predict exact linked diversity beyond this envelope.

## 3. Matched predictions and limiting regimes

Full 225-row table: `stage3_predictions.tsv` (neutral and unlinked-biased
Stage 2 curves plus linked nominal/envelope for direct and saturating; 45
census points `Nc=1e2–1e13`, `Ne=0.1Nc`, `M=0.2Nc`; five-point log-`Nc`
elasticities). Selected rows (`stage3_summary.tsv`):

| scenario | Nc | pi_ch | pi_co | pi_total | beta_total | total lower–upper |
|---|---:|---:|---:|---:|---:|---:|
| neutral | 1e9 | 0.355407 | 0.177703 | 0.533110 | 0.28919 | exact |
| unlinked direct | 1e9 | 0.002188 | 0.275080 | 0.277268 | 0.44509 | exact |
| linked direct nominal | 1e9 | 0.002184 | 0.274551 | 0.276735 | 0.44509 | 0.223967–0.277268 |
| unlinked saturating | 1e9 | 0.002429 | 0.275013 | 0.277442 | 0.44471 | exact |
| linked saturating nominal | 1e9 | 0.002424 | 0.274434 | 0.276858 | 0.44471 | 0.219030–0.277442 |
| unlinked saturating | 1e13 | 0.002429 | 0.498745 | 0.501174 | 8.10e-5 | exact |
| linked saturating nominal | 1e13 | 0.002424 | 0.497695 | 0.500119 | 8.10e-5 | 0.395658–0.501174 |

**Exact limiting regimes (distinct from finite-grid endpoints).**
(i) `M->0`/weak selection: relative suppression is `O(s^2)`; exact chains at
`M=4, mu=.001, r=0` give ratio `3.99998` for `s=.001` vs `s=.0005`.
(ii) `s_eff=0` neutral recovery: `S_base=S_env=0`, linked interval collapses to
neutral (`checks` exact).
(iii) `r_eff->1` linkage-off recovery: `S_base` vanishes; at maximal physical
`r_bp=.5`, `r_eff=.5000008`, `S_env=1.2e-6` and the envelope collapses within
`2e-6` relative.
(iv) **Exact infinite-population deterministic limit** (`M->infinity` at fixed
`s_eff,mu,r>0`): the unique product fixed point
`p_{b,y}=x_b^* y_y^*` with `D_{f,y}=0` satisfies the full deterministic
8-haplotype ODE for both linked and unlinked models, giving
`pi_ch=0.002188468`, `pi_co=0.498905766`, `pi_total=0.501094234` direct and
`pi_ch=0.002428813`, `pi_co=0.498785593`, `pi_total=0.501214407` saturating
(`stage3_deterministic_limits.tsv`). Finite-grid `Nc=1e13` totals
`0.501054`/`0.501174` are distinct from these exact limits; no finite endpoint
is reported as the infinite limit.
(v) **Saturation:** finite-M linked totals at high `Nc` approach ordinary
four-allele mutation saturation (neutral `0.75`, biased about `0.501`), not a
low plateau.

## 4. Suppression budget and continuous threshold ranges

Benchmarks `pi_total<=0.01643` and total elasticity in `[0,0.1]` are diagnostic,
not empirical confidence bounds. `stage3_suppression_budget.tsv` reports, for
all 90 mode×census rows, required total suppression
`S_req=max(0,1-0.01643/pi_total_unlinked)`, shortfall
`S_req/S_env`, and upper/nominal/lower level and elasticity flags. Continuous
roots (`brentq` on continuous models, not grid quantization):

| quantity (continuous root Nc) | direct | saturating |
|---|---:|---:|
| level upper root (`T_unlinked=0.01643`) | 2.390971e7 | 2.350055e7 |
| level lower-envelope root (`T_lower=0.01643`) | 3.072201e7 | 3.113609e7 |
| elasticity unlinked root (`beta=0.1`) | 7.283615e9 | 7.279289e9 |
| elasticity nominal root | 7.283615e9 | 7.279288e9 |
| elasticity lower-envelope root | 7.283616e9 | 7.279288e9 |

Key ranges and gaps:
- **Level-only qualifying range:** 22 grid points `Nc=100–1.778e7` for both
  upper and lower envelope; lower-envelope continuous boundary extends only to
  `3.07–3.11e7`.
- **Elasticity-only qualifying range:** 13 grid points `Nc=1e10–1e13` for all
  curves; continuous boundary near `7.28e9`.
- **Disjoint gap:** from `~3.1e7` to `~7.28e9`; **zero simultaneous qualifying
  points** for unlinked, nominal, and lower-envelope curves. Minimum total
  elasticity where the lower-envelope level holds is `0.5997` saturating
  (`0.5876` direct); minimum lower-envelope total where elasticity is in band
  is `0.3661` saturating (`0.3744` direct).
- **Required vs envelope:** maximum `S_req=0.967217` saturating
  (`0.967209` direct); maximum `S_env=0.210538` saturating (`0.192237`
  direct); minimum positive `S_req/S_env=1.049` (`1.103` direct), maximum
  ratio `4.594` (`5.031` direct). Level alone fails by these factors; even the
  most optimistic constant-suppression envelope cannot make total diversity
  shallow enough to satisfy elasticity simultaneously.
- **Constant total suppression diagnostic:** for any constant positive factor
  `lambda` multiplying total diversity, log-log elasticity is unchanged
  (checks/Lean); thus at `Nc` where unlinked `beta_total>0.1`, no constant
  suppression can satisfy the elasticity benchmark, and where
  `beta_total<=0.1`, level requires `lambda<=0.01643/pi_total`, i.e. at least
  `96.3%` suppression at the elasticity crossover and `96.72%` at `Nc=1e13`.
  The calibrated baseline supplies only `0.21%`, and the safety envelope at
  most `21.1%`.
- **Necessary parameter threshold under the uncapped envelope formula:** the
  declared `S_env` is capped at `25%`, so within the declared envelope no
  parameter choice reaches the required `96.7%` level. Ignoring the cap, making
  `100*S_base>=.967` would require
  `s_eff+r_eff <= 2a/(-ln(1-.967/100)) = 6.32e-7`, about 5.0-fold smaller than
  calibrated `s_eff+r_eff=3.19e-6`; this is a formal envelope inversion (and
  would push selection into a weak regime where the envelope is conservative),
  not a proposed biological mechanism.

## 5. Linkage sensitivity (matched controls)

`stage3_linkage_sensitivity.tsv` uses the **same scaled `s_eff`** in the
unlinked denominator for every row (fixing the prior unscaled-denominator bug).
At `Nc=1e9`:

- **Separation** (`d=0..2000 bp`, `r_bp=1e-8`): saturating nominal
  `S_base/S_nominal` = `0.002432` at `d=0`, `0.002105` at `d=1`,
  `0.000843` at `d=20`, `0.000203` at `d=2000`; maximum envelope across
  separation sweep `0.2432` (saturating; cap approached only at `d=0` where
  `k` and `r_eff` are smallest). Direct analogous (`0.002191, 0.001922,
  0.000812, 0.000201`; envelope max `0.2191`).
- **Recombination rate** (`r_bp=0,1e-8,1e-5` at `d=1`): saturating nominal
  `0.002113, 0.002105, 0.000476`; direct `0.001928, 0.001922, 0.000466`.
  Shared-tract conversion keeps `r_eff` non-negligible even at `r_bp=0`.
- **Selection scale** (`s_scale=0.01,0.1,0.3,1,3,10`, `Nc=1e9`, saturating):
  matched unlinked total `0.504066, 0.298401, 0.282119, 0.277442, 0.276237,
  0.275841`; nominal `S_base` `0.015256, 0.010515, 0.005689, 0.002105,
  0.000730, 0.000220`; nominal linked total `0.496376, 0.295263, 0.280514,
  0.276736, 0.276019, 0.275782`. At `s_scale=0.01` the matched nominal
  suppression is `1.526%` (not the erroneous `-47.7%` from the old unscaled
  denominator; the matched envelope lower bound is `0.378049` at
  `Nc=1e9` and cap `25%`), and all sensitivity rows are positive and bounded.

## 6. Exact small-population validation and high-population control

`checks.py` runs exact finite-`M` eight-haplotype Wright–Fisher chains with the
matched additive genic selection convention and sym-JC/class mutation and
reassortment (`stage3_small_eight_haplotype.tsv` and
`stage3_small_eight_haplotype_validation.tsv`). Ten cases cover weak,
intermediate and strong selection, `M=4,5`, `mu=0.0005–0.02`, `s=0–0.2`,
`r=0–1`:
- The auditor's weak-selection case `M=4, mu=.001, s=.01, r=0` has exact
  relative `Q_co` suppression `7.3768e-7` and total suppression `7.3670e-7`;
  the envelope there is `0.25`. There is no near-unity ratio comparison: both
  exact suppression magnitudes are reported, and weak-selection scaling is
  verified as `O(s^2)` (`ratio=3.99998` for `s` vs `s/2`).
- Maximum exact total suppression / `S_base` over the validation grid is
  `0.02417`; all exact cases lie below `S_env`; neutral chains are invariant
  to `r` to `6.9e-18`.
- Maximum absolute suppression error is not claimed to be zero; exact chains
  are discrete-WF stationary solutions, and their `O(mu,s,r)` residual against
  the continuous generator is reported (`checks.py` exact-chain generator
  moments). The envelope is deliberately wider than these errors.

**High-population control.** The exact deterministic 8-haplotype ODE product
fixed point is solved independently (`stage3_deterministic_limits.tsv`):
`D_{f,y}=0`, focal and neighbor S frequencies equal, total matching the Stage 2
unlinked algebraic limits above; linkage suppression is exactly zero in this
`M->infinity` limit. This is not a closure repeat and avoids conflating finite
`Nc=1e13` totals with the infinite-population limits. The finite-`M` envelope
is intentionally conservative and does not shrink at high `M`; this is stated
as a limitation of the uncertainty model, not an exact prediction.

## 7. Interpretation, scope and reproducibility

Within this explicit joint model and its conservative envelope, linkage to one
neighboring W/S polymorphism and shared tract transmission **cannot** rescue the
molecular plateau without direct within-class preference or a population-size-
dependent reduction of effective size. Exact focal-generator identities show
linkage forcing is negative (suppressive) but far too small under calibrated
parameters; even an explicit 100× safety envelope leaves required suppression
short by `1.05–5.03×` where the level benchmark is active, and the level and
elasticity ranges are disjoint by orders of magnitude. Mechanisms changing the
generator (direct within-class preference, asymmetric/context mutation,
identity-dependent repair, multi-site linked selection or imposed Ne-dependent
reduction) are outside these bounds and not ruled out. Claims are model-relative
and diagnostic; the envelope is not an exact diffusion solution.

Artifacts: `analysis/molecular_origins_stage3/` contains `model.py`, `run.py`,
`checks.py`, `plot_stage3.R`, `README.md`, `stage3_design.json`,
`stage3_predictions.tsv`, `stage3_summary.tsv`,
`stage3_suppression_budget.tsv`, `stage3_linkage_sensitivity.tsv`,
`stage3_metrics.json`, `stage3_validation.json`,
`stage3_small_eight_haplotype*.tsv`, `stage3_deterministic_limits.tsv`,
figures `fig_stage3_diversity_suppression.{pdf,png}` and
`fig_stage3_budget_linkage.{pdf,png}`, exact-chain/generator evidence, Lean
build evidence and adversarial reviews. Local Lean build succeeded (2,123 jobs);
fresh non-cached build attempt is recorded honestly with log hash. Clean-archive
reproducibility evidence is regenerated after the final packaging commit.
