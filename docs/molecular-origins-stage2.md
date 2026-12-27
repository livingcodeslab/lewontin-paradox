# Molecular origins of Lewontin's plateau — Stage 2 report

Dialectic run `d-20261227T124609-d028f4ff`, Stage 2, on
`research/plateau-dialectic-2026-12` from the audited Stage 1 baseline
`0ce93ac`. All code and outputs are under `analysis/molecular_origins_stage2/`.

## 1. Question and conclusion

Can tract-saturating W/S transmission bias alone generate a low-diversity
total plateau in finite populations, when copying has no direct within-class
preference and mutation is symmetric over the four nucleotides?

**Supported conclusion: no, within the explicit four-nucleotide model below.**
Tract-saturating W/S bias bounds GC-changing diversity at
`0.242881%` (direct bias: `0.218847%`) at high population size, but it does
**not** suppress GC-conserving identity diversity. Under the stated
identity-blind copying and symmetric-mutation assumptions, π_co is at least
its neutral value at the same `M` (and up to about `2.0×` larger because
selection concentrates pairs in the same GC class). Total diversity therefore
continues to grow across the biologically relevant range: at `Nc=10^9`,
direct and tract-saturating models give `pi_total=0.2773`/`0.2774` with total
elasticity `0.445`, far above the observed vertebrate upper range. Continuous
roots where total elasticity crosses `0.1` are `Nc=3.6616×10^9` neutral,
`7.2836×10^9` direct and `7.2793×10^9` saturating (`0.09188`/`0.09183` already
at `Nc=8×10^9`); on the output grid, both-condition ranges begin at
`5.62×10^9` neutral and `10^10` direct/saturating. There total diversity is
already `0.46–0.70`, driven by ordinary four-allele mutation saturation within
classes. The low observed plateau is not explained by this mechanism alone.

**Within the specified four-state diffusion generator**, indirect suppression
of π_co requires the identity–class association term
\[
  \Delta=E[(1-p)q_S-p q_W],\qquad q_W=x_Ax_T,\ q_S=x_Gx_C
\]
to be negative. Under the exact conditional-Dirichlet law of this diffusion
(identity-blind copying and symmetric within-class mutation), Δ is non-negative
for the positive S-favouring bias: write `g(p)=H(1-2p)`, which is antisymmetric
(`g(1-p)=-g(p)`, positive below 1/2 and negative above). The positive tilt
`e^{γp}` (`γ>0`) gives more weight to `p>1/2`, so
`E_γ[g]=C∫_0^{1/2} g(p)f_0(p)(e^{γp}-e^{γ(1-p)})dp<0`; hence
`Δ=-(k/2)E[H(1-2p)]>0` for positive bias and `=0` at `γ=0` (also verified
across all 135 rows). Selection **raises** π_co relative to the neutral value
at the same `M`, while lowering π_ch. Thus no low total plateau arises inside
this generator.

Mechanisms such as asymmetric within-class mutation, direct within-class
sequence preference, identity-dependent repair, context-dependent mutation, or
linked hitchhiking/background selection **change the generator** (or introduce
additional linked terms) and are outside the Stage 2 model. The exact balance,
Δ criterion and association bounds derived below therefore do not
automatically apply to them; they are hypotheses for separately derived models,
not established results or passive consequences of the Stage 2 bounds.

## 2. Four-nucleotide model and assumptions

A haploid Wright–Fisher diffusion with `M=2N_e` gene copies at a focal site
uses the encoding `A=W0, T=W1, G=S0, C=S1`, with W={A,T} and S={G,C}.

1. **Mutation.** Each copy mutates to each of the other three bases with rate
   `μ/3` per generation (symmetric four-allele mutation). W/S class flips occur
   at rate `a=2μ/3`, and identity flips within a class at rate `ν=μ/3`.
2. **Copying.** Transmission bias favours S with effective genic selection
   coefficient `s_eff=2uδF`, where `u` is conversion coverage and `δ` the
   GC bias. The model compares:
   - `neutral`: `s_eff=0`;
   - `direct`: `s_eff=s_0=2uδ`, `F=1`;
   - `saturating`: `s_eff=s_0F(π_ch)`, with `F` the corrected Stage 1
     event-frequency tract-saturation factor, solved self-consistently.
   No copying preference distinguishes A from T or G from C.
3. **Tract mixture and calibration.** Event frequencies
   `f=(0.99475,0.00525)` and mean tract lengths `m=(16.9,724.7)` bp from Stage 1;
   `μ=4.608702686559481×10^-9` (bird/fish geometric mean calibration),
   `u=7.87×10^-6`, `δ=0.178`, hence `s_0=2.80172×10^-6`. The long component is
   18.455% of covered bases. Saturation is event-weighted:
   `F(ρ)=Σ f_i E|D_{λ_i}| / Σ f_i λ_i`, `λ_i=ρ m_i`,
   `E|D_λ|=λ e^{-λ}[I_0(λ)+I_1(λ)]=λ[\operatorname{ive}_0(λ)+\operatorname{ive}_1(λ)]`.
4. **Population mapping.** `Ne=0.1 Nc` and `M=0.2 Nc` (proportional). This mapping
   cannot impose a shallow total-diversity slope by construction. The census
   grid is 45 log-spaced points from `10^2` to `10^13`.
5. **Ancestry/stationary assumptions.** Constant-size Wright–Fisher diffusion,
   stationary class frequencies, symmetric mutation, and conditional
   identity-class distribution specified by the exact conditional-Dirichlet law below.

## 3. Derivation of the π_co recursion and indirect-suppression criterion

### 3.1 Exact class diffusion and identity balance

The class frequency `p=x_G+x_C` has stationary density
\[
 f(p)\propto p^{\alpha-1}(1-p)^{\alpha-1}e^{\gamma p},\qquad
 \alpha=2Ma=\frac{4M\mu}{3},\quad \gamma=2M s_{\rm eff},
\]
with `π_ch=E[H]`, `H=2p(1-p)`. Exact moments are evaluated with
confluent-hypergeometric Kummer ratios (50-digit `mpmath`).

Let `q_W=x_Ax_T`, `q_S=x_Gx_C`, `A=1-p`, and `Q=π_co=2E[q_W+q_S]`. The
four-allele diffusion generator gives the exact stationary moment balance
\[
  Q\left(\frac1M+\frac{8\mu}{3}\right)
  = \frac{2\mu}{3} + 4s_{\rm eff}\Delta,\qquad
  \Delta=E[A q_S-p q_W].
\]
This is the recursion/ancestry representation used in place of assigning π_co
neutral behavior. The first term is ordinary mutation–drift balance; the
`4s_eff Δ` term is the exact indirect coupling through identity–class
association. At `s_eff=0`, Δ=0 and the solution is
`Q=2Mμ/(3+8Mμ)`, matching the exact symmetric four-allele neutral expectation
(and `π_ch=4Mμ/(3+8Mμ)`, total `6Mμ/(3+8Mμ)`).

### 3.2 Exact conditional-Dirichlet stationary law and exact bounds

For the specified symmetric four-allele mutation and genic class-selection
diffusion, the stationary density on the simplex is exactly proportional to
\[
  f(x_A,x_T,x_G,x_C)\propto
  e^{\gamma p}(x_Ax_Tx_Gx_C)^{\beta-1},\qquad
  \beta=\frac{2M\mu}{3},\quad p=x_G+x_C,\quad \gamma=2Ms_{\rm eff}.
\]
Integrating out the within-class compositions gives the class density
`p^{α-1}(1-p)^{α-1}e^{γp}` with `α=2β=4Mμ/3`. Conditional on `p`, the S and W
within-class identity proportions are therefore **exactly independent
`Beta(β,β)`**, with `k=E[u(1-u)]=β/[2(2β+1)]`. This is a derived property of
the diffusion, not an assumed closure. It gives exactly
\[
  \pi_{\rm co}=2k(1-E[H]),\qquad H=2p(1-p),
\]
and `Δ=-(k/2)E[H(1-2p)]`, equivalent to the moment recursion
\[
  \pi_{\rm co}=
  \frac{\frac{2\mu}{3}-2s_{\rm eff}k\,E[H(1-2p)]}
       {\frac1M+\frac{8\mu}{3}},
\]
with `E[H(1-2p)]=2E[p]-6E[p^2]+4E[p^3]`. The resulting diffusion prediction is
compared with an exact finite-M four-allele Wright–Fisher Markov chain in §6
(discrepancies there quantify diffusion vs discrete-WF approximation, not the
conditional law).
For arbitrary identity–class association, `q_W≤A²/4` and `q_S≤p²/4`, so
\[
  \Delta_{\min}=-\frac{E[pA^2]}4,\qquad
  \Delta_{\max}=\frac{E[Ap^2]}4,
\]
which gives exact algebraic bounds on `Q` at every grid point (Table outputs
`pi_co_association_lower/upper`). Under positive S bias and identity-blind
copying, the exact conditional-law term is non-negative (`E[H(1-2p)]≤0` across
all 135 rows), and `π_co` lies between the neutral value and the upper
association bound; it is never below the neutral value at the same `M`.

### 3.3 Which assumptions permit or prevent indirect suppression

- **Prevents suppression:** copying depends only on W/S class; mutation is
  symmetric within and between classes; identity is conditionally independent
  of class (the exact conditional-Dirichlet stationary law). Then `Δ≥0`, so
  W/S bias cannot reduce π_co relative to neutral; it increases the same-class
  component while reducing π_ch.
- **Within-generator formal sensitivity:** if one imposed an arbitrary
  identity–class association `Δ<0` while keeping the same mutation/selection
  operator, the balance would allow lower π_co. However, the exact conditional-
  Dirichlet law of the specified symmetric diffusion produces `Δ≥0`; achieving
  `Δ<0` requires changing the generator or adding linked terms, not merely
  rearranging identities under the same dynamics.
- **Outside this generator:** asymmetric within-class mutation, direct A/T or
  G/C transmission preference, identity-dependent repair, context-dependent
  mutation, and linked hitchhiking/background selection can introduce new terms
  into the moment balance. Their effect is not bounded by `Δ_min/Δ_max` and is
  not an established result of Stage 2; each requires a separately derived
  recursion/ancestry model and calibration. The exact balance and bounds below
  apply only to the specified four-state genic diffusion (constant size,
  symmetric mutation, identity-blind class-only copying).

## 4. Matched component diversity and elasticities

Selected grid points (`analysis/molecular_origins_stage2/stage2_summary.tsv`;
full 135-row table in `stage2_predictions.tsv`). Elasticities are converged
five-point central log-`Nc` derivatives (`h=10^-3`) on the continuous model,
independently checked by an independent exact-law evaluator with a 7-point
central stencil at a different step/evaluation points (§6).

| scenario | Nc | π_ch | π_co | π_total | β_ch | β_co | β_total | F |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| neutral | 10^2 | 1.229e-7 | 6.145e-8 | 1.843e-7 | 1.000 | 1.000 | 1.000 | 1 |
| neutral | 10^6 | 1.226e-3 | 6.130e-4 | 1.839e-3 | 0.998 | 0.998 | 0.998 | 1 |
| neutral | 10^9 | 0.3554 | 0.1777 | 0.5331 | 0.289 | 0.289 | 0.289 | 1 |
| neutral | 10^10 | 0.4805 | 0.2402 | 0.7207 | 0.039 | 0.039 | 0.039 | 1 |
| direct | 10^6 | 1.112e-3 | 6.131e-4 | 1.725e-3 | 0.816 | 0.998 | 0.881 | 1 |
| direct | 10^9 | 2.188e-3 | 0.2751 | 0.2773 | 2.0e-6 | 0.449 | 0.445 | 1 |
| direct | 10^10 | 2.188e-3 | 0.4614 | 0.4636 | 2.0e-7 | 0.075 | 0.075 | 1 |
| direct | 10^13 | 2.188e-3 | 0.4989 | 0.5011 | 2.0e-10 | 8.1e-5 | 8.1e-5 | 1 |
| saturating | 10^6 | 1.124e-3 | 6.130e-4 | 1.737e-3 | 0.841 | 0.998 | 0.896 | 0.940 |
| saturating | 10^9 | 2.429e-3 | 0.2750 | 0.2774 | 2.6e-6 | 0.449 | 0.445 | 0.901 |
| saturating | 10^10 | 2.429e-3 | 0.4613 | 0.4637 | 2.6e-7 | 0.075 | 0.075 | 0.901 |
| saturating | 10^13 | 2.429e-3 | 0.4987 | 0.5012 | 2.6e-10 | 8.1e-5 | 8.1e-5 | 0.901 |

The component identity
`β_total=(π_ch/π_total)β_ch+(π_co/π_total)β_co` holds to
`1.73×10^-12` absolute residual across all 135 rows (maximum per-scenario value in metrics). Figures:
`analysis/molecular_origins_stage2/figures/fig_stage2_diversity_elasticity.pdf`
(total/components/elasticities) and `fig_stage2_interval_diagnostic.pdf`
(total target region and admissible π_co interval).

**Ordinary mutation saturation vs molecular plateau.** At `Nc=10^13`, neutral
total is `0.74997` (`π_ch→1/2`, `π_co→1/4`). Direct and saturating finite-grid
totals are `0.501054`/`0.501174`. Because reversible mutation maintains
positive W/S diversity (`π_ch→0.218847%` direct, `0.242881%` saturating), the
exact infinite-M conditional-Dirichlet limits are
\[
  \pi_{\mathrm{co}}\to \tfrac{1}{2}(1-\pi_{\mathrm{ch}}^{\lim})
  =0.498906\ \text{(direct)},\qquad
  0.498786\ \text{(saturating)},
\]
with total limits `0.501094`/`0.501214`—not `1/2` exactly, and not S fixation.
The selected models' high plateau is an ordinary finite-allele
mutation-saturation ceiling at ~50% diversity, not a low observed-scale
plateau (~1–5%). The tract-saturation
factor decreases from 0.999991 at `Nc=10^2` to 0.900827 at high diversity in
the calibrated model (`F<0.95` first at `Nc=10^6`, `F<0.999` first at
`Nc=1.78×10^4`); at the Stage 1 observed median `ρ=0.0029757307` it is
`F=0.889137` (below 0.90), so the `F≥0.90` statement is restricted to calibrated
model predictions/grid. The direct
and W/S crossover scale `M s_0=1` corresponds to `Nc=1.78×10^6`, while
`Mμ=1` is `Nc=1.08×10^9`. Near the biologically relevant low-diversity range
(`Nc≤10^8`), `π_co` in the direct and saturating models rises with elasticity
`0.891` or more (neutral minimum `0.803` at `10^8`), preventing a total
plateau.

## 5. Admissible π_co elasticity interval and departures

From the component identity, for target total elasticity `[0,0.1]`, the
admissible interval for the GC-conserving elasticity is
\[
  \beta_{\rm co}^{\rm adm}(N_c)=
  \left[
   \frac{0-f_{\rm ch}\beta_{\rm ch}}{1-f_{\rm ch}},\
   \frac{0.1-f_{\rm ch}\beta_{\rm ch}}{1-f_{\rm ch}}
  \right],\qquad f_{\rm ch}=\frac{\pi_{\rm ch}}{\pi_{\rm total}}.
\]
This is an algebraic **diagnostic**, not an empirical confidence interval.
`stage2_interval_diagnostics.tsv` records both bounds, signed departures,
which side the model lies on, and whether both the model β_co is inside the
interval and β_total lies in `[0,0.1]`.

- **Contiguous grid ranges satisfying β_total∈[0,0.1] and model β_co inside
  the admissible interval:** neutral `Nc=5.623×10^9–10^13` (14 grid points);
  direct and saturating `Nc=10^10–10^13` (13 grid points each). These are
  grid-point endpoints; continuous roots where β_total crosses 0.1 are
  `Nc=3.6616×10^9` (neutral), `7.2836×10^9` (direct) and `7.2793×10^9`
  (saturating). At `Nc=8×10^9`, direct and saturating total elasticities are
  already `0.09188`/`0.09183` (π_co elasticities `0.09232`, totals
  `0.45504`/`0.45517`), inside the target. No grid point with `Nc≤10^9`
  satisfies the target range in any scenario.
- **Degrees of departure:** at `Nc=10^9`, model β_co exceeds the admissible
  upper bound by `0.568` (neutral), `0.348` (direct) and `0.348`
  (saturating); at `Nc=1e8`, model β_co exceeds the upper bound by `0.786`
  (direct) and `0.786` (saturating); at `Nc=1e6` the interval itself is
  negative while β_co≈0.998 (departures: neutral 2.693, direct 2.197,
  saturating 2.257). The maximum absolute departure across the grid is 2.70 at
  `Nc=10^2`, where both component elasticities are ~1 and the interval is far
  below them.
- **What satisfaction means:** at the first in-range grid points, total
  diversity is already `0.6994` (neutral, `Nc=5.62×10^9`), `0.4636` (direct,
  `Nc=10^10`) and `0.4637` (saturating, `Nc=10^10`). Relative to the
  manuscript's `1.643%` observed maximum, the direct/saturating first-point
  values are ~`28.2×` higher (neutral ~`42.5×`), not >30-fold. The diagnostic
  is satisfied only after ordinary four-allele mutation saturation has
  compressed both components, not by a low-diversity molecular plateau.

## 6. Independent numerical verification

`checks.py` writes `stage2_validation.json` and asserts all reported quantities.
It uses genuinely distinct methods and documents tolerances and discrepancies:

- **Neutral recovery:** exact symmetric four-allele formula
  `π_ch=4Mμ/(3+8Mμ)`, `π_co=2Mμ/(3+8Mμ)`, total `6Mμ/(3+8Mμ)` for every
  neutral grid row; maximum relative error `4.97×10^-12` (tolerance `2e-10`).
- **Independent moments:** `scipy.special.hyp1f1` Kummer moments for 89 rows
  with `γ<20` (max absolute error `4.95×10^-13`); endpoint-stabilised
  high-precision `mpmath` quadrature at high-γ rows (`M=2×10^8` and
  `2×10^12` direct/saturated; max absolute error `4.83×10^-13`, tolerance
  `2e-8`).
- **Saturation factor:** independent direct Poisson-binomial sum for every
  saturated row (max error `5.33×10^-13`) and mpmath Bessel evaluation
  (max error `2.33×10^-13`); event weighting verified with long-component share
  `18.455%`; monotone `F(ρ)` from `1` at zero density.
- **Elasticities:** genuinely independent evaluator using the exact
  conditional-law form `Q=2k(1-H)`, independent Kummer evaluation (SciPy where
  safe, mpmath otherwise), independent mpmath-Bessel saturation fixed points,
  and a 7-point central stencil at `h=2×10^-3` on different evaluation points
  from production's 5-point `h=10^-3` stencil; agreement across all 135 rows
  has max absolute error `3.48×10^-12` (tolerance `5e-8`). Exact conditional-law
  identity max error is below `2×10^-12`; component identity max residual
  `1.73×10^-12` (or `1.67×10^-12` global recomputation in checks.py); interval algebra max error `9.11×10^-12`.
- **Exact small-population four-allele Wright–Fisher Markov chains**
  (`stage2_small_markov_validation.tsv`): exact stationary distributions for
  `M=4,8,12`, scaled `μ=0.01`, `s=0` and `s=1`. The diffusion prediction
  matches exact-chain π_co to `1.80%` relative (tolerance 3%), and confirms the
  sign claim: at matched M the exact-chain π_co is higher for `s=1` than `s=0`
  at every tested M (`exact_Q_selected_minus_neutral>0`, saved as a table
  column). The exact chain applies normalized fitness weights `1+s` for S before
  mutation, whereas the diffusion uses genic drift `s p(1-p)`. At `s=1,
  μ=0.01`, their deterministic large-population equilibria already differ by
  `49.66%` (`H_WF=0.026137` vs `H_diffusion=0.013157`); the maximum exact-chain
  class-H discrepancy is `53.3%` at `M=4, s=1` (~`51%` at `M=12, s=1`), so it
  is predominantly a selection-model difference, not merely tiny-population
  error. At `s=0`, the finite-M discrepancy is `≤1.80%`, and diffusion
  conditional-law π_co agrees within `1.80%` across tested scaled cases.
- **High-population limits and crossover:** neutral `M→∞` limit `(π_ch,π_co,total)
  →(1/2,1/4,3/4)` recovered; direct deterministic limit
  `H_det=x(√(1+x²)-x)` with `x=2a/s_0=2μ/(3uδ)`, giving
  `π_ch=0.218847%`; independent high-M saturating fixed point gives
  `π_ch=0.242881%` and `F=0.900827`. Exact conditional-Dirichlet limits are
  `π_co→(1/2)(1-π_ch)` = `0.498906` direct / `0.498786` saturating (totals
  `0.501094`/`0.501214`), and finite-grid last values approach them within
  `≤10^-4`; checks assert these values rather than loose `1/2` tolerances.
- **Programmatic assertions:** `checks.py` hard-asserts the headline numbers,
  contiguous range endpoints, departures, counts, high-M limits, saturation
  threshold and the exact weight share, so the report cannot silently drift
  from the TSVs.

## 7. Lean formalization and build status

`lean/src/LewontinParadox/Stage2ComponentElasticity.lean` formalizes the
component-elasticity identity and the affine interval-membership criterion
(`component_elasticity_share`, `component_elasticity_identity`,
`interval_membership_iff`, `admissible_interval_sound`), and is imported by
`LewontinParadox.lean`.

- Local `lake build` completed successfully: 2,122 jobs, `Stage2ComponentElasticity`
  built, log with hash in `analysis/molecular_origins_stage2/lean_build_stage2.log`
  and `lean_build_evidence.json`. It used prebuilt/replayed Mathlib jobs, so it
  is not an independent fresh-checkout build.
- A **fresh non-cached build attempt** copied `lean/` without `.lake` to
  `/tmp/lean_fresh_stage2` and ran `timeout 240 lake build`; it began compiling
  Mathlib from source and reached target 1257/2130 before timeout (exit 124).
  The log is `lean_fresh_build_attempt.log`; this environment limitation is
  recorded accurately. The new Stage 2 module itself compiled in the local
  build and uses only standard Mathlib algebra tactics.

## 8. Scope, calibration limitations and open issues

- The model is a one-focal-site diffusion with effective genic class selection;
  it does not simulate full tract haplotypes jointly with all linked W/S sites,
  context-dependent mutation, identity-dependent repair or direct within-class
  preference. Those mechanisms change the generator and are not constrained by
  the Stage 2 moment balance or association bounds; they are future-model
  hypotheses, not established results or bounds here.
- The conditional-Dirichlet law is exact for the specified four-allele
  diffusion. Exact small-M WF chains use normalized fitness `1+s` rather than
  genic drift, which contributes a deterministic 49.66% class-H difference at
  `s=1, μ=0.01`; combined with finite-M/diffusion error this gives up to 53.3%
  at `M=4, s=1`, while π_co differs by ≤1.80% in tested scaled cases. The
  production high-γ regime (`γ` up to ~`10^7`) cannot be reached by exact
  small-M Markov chains and is covered by independent quadrature and
  deterministic high-M limit checks.
- Calibration is scenario-based: bird/fish geometric mean mutation and human
  conversion/bias proxies; `μ`, `u`, `δ` and tract mixture are not fitted
  species parameters. The Stage 1 event-weighting correction is retained.
- The `[0,0.1]` elasticity interval is a diagnostic, not a confidence interval;
  marginal fitted slopes in the empirical survey are exploratory and
  component-incompatible.
- A low total-diversity plateau from tract-saturating W/S bias alone is
  rejected within this model. A positive molecular explanation would need one
  of the symmetry/independence breaks in §3.3, or a demographic/linked-selection
  mechanism outside this model.

## 9. Independent adversarial review

An independent read-only review was run with `lunaroute/glm-5.3` (low
thinking, ephemeral no-session) against commit `6c7d849`; command, timestamps,
prompt/output hashes and inspected files are recorded in
`analysis/molecular_origins_stage2/adversarial_review_evidence.json`; the
verbatim report is `adversarial_review_raw.md` and its summary
`adversarial_review.md`.

The first reviewer returned **APPROVE** with no blocking errors. It
independently re-derived the neutral balance, selection term, conditional-
Dirichlet algebra, association bounds, deterministic ceiling
`H_det=x(√(1+x²)-x)`, crossover scales (`Nc=1.78×10^6` for `Ms0=1`,
`1.08×10^9` for `Mμ=1`) and high-M limits, and confirmed the matched-table
values, contiguous ranges/departures, distinct checks, Lean scope and honest
fresh-build/gamma blocker statements. Three minor suggestions were adopted in
the first packaging commit: explicit assertions for the departures and
`β_co≥0.89` via `Nc≤10^8`, an exact-chain column confirming the π_co sign at
matched `M`, and a note that the high-γ regime is covered by
quadrature/deterministic limits rather than the small-M chain.

After the independent completion auditor identified five remaining errors
(tract formula missing `e^{-λ}`, high-M limit stated as `1/2` instead of
`(1/2)(1-π_ch^lim)` and conditional law merely assumed, reviewer-equivalent
elasticity stencil, grid-vs-continuous threshold and M=4 vs M=12 discrepancy,
and unreadable log-axis `0.000` ticks), a second independent adversarial review
(`adversarial_review_round2.md` / `adversarial_review_round2_raw.md`, recorded in
`adversarial_review_evidence.json`) verified all five repairs and returned
**REVISE** solely for one corrupted LaTeX control-character block in the high-M
display formula. That block and two minor wording values were corrected in the
packaging commit; PDF text extraction confirms the regenerated log-axis tick
labels are distinct scientific notation (`1e-06`, `1e-04`, `1e-02`, `1e+00`),
not `0.000`. A third independent review after the final scope-of-bounds,
discovery-note and small-population interpretation repairs
(`adversarial_review_round3.md` / `adversarial_review_round3_raw.md`) returned
**APPROVE** with no blockers, independently confirming that the balance/bounds
are explicitly restricted to the specified generator, the discovery note
separates `x=0.219327%` from `H_det=0.218847%` and the F/limit claims, and the
normalized-fitness vs genic-drift deterministic difference (`49.66%`) together
with the 53.3% M=4 discrepancy and F observed-median checks are documented and
asserted. Residual limitations (one-site diffusion, no calibrated linked-tract
hitchhiking model, proxy calibration, discrete-WF vs diffusion small-M
discrepancy, cached local Lean build) are stated in §8 and in the reviewer
reports.

## 10. Reproduction

```sh
python3 analysis/molecular_origins_stage2/run.py
python3 analysis/molecular_origins_stage2/checks.py
Rscript analysis/molecular_origins_stage2/plot_stage2.R
```
