# Stage 2 — finite-population robustness map and focal-mixture feasibility

This report accompanies the Stage 2 code in
`analysis/biological_plateau_stage2/`.  It extends the Stage 1 90-combination
high-census screen to finite-population stationary calculations over
`Nc=10^8–10^13`, and tests whether a matched-denominator fixed-site mixture
of copying-affected and mutation-only background sites can jointly explain
moderate GC composition and the diversity plateau.  It makes no manuscript,
supplement, release or archival changes.

## Scope and reference reproduction

The model retains the four-base copying/plateau structure read from
`DIRECTION.md` and `docs/molecular-origins-dialectic-charter.md`: symmetric
mutation `mu`, copying-event budget `U`, antisymmetric copying preference
with `b[S,W]=delta`, within-S bias `g` with shared symmetric sign flips
`lambda`, `Ne=0.1 Nc` (`M=0.2 Nc`) and the biologically resolved plateau
criterion `T <= 0.01643`, `|beta| <= 0.1`, `beta=d log T/d log Nc`, over
`Nc=10^8–10^13` including numerical and approximation uncertainty.  The 90
combinations use the Stage 1 grid: `delta` in `{0.08, 0.09, 0.176, 0.178,
0.18, 0.28}`, `mu` in `{3.2532279809856056e-9, 4.608702686559481e-9,
5.91050439148e-9, 7.97e-9, 1.17e-8}`, and `U` in `{7.0e-6, 7.87e-6,
8.75e-6}`.

Each combination defines permanent `g=0.014, 0.05, 0.178` and half-root/full-root
switching cases at `g=0.05, 0.178`.  Switching roots are row-specific
large-census roots over `n=128, 256, 512, 2048`; **11 roots are missing**
(10 at g=.05 and 1 at g=.178, all because the static high-census total is
already at or above the cap), so 22 switching scenario-combinations are
listed in `stage2_missing_scenarios.tsv`.  This leaves **608 defined cases**
(270 permanent and 338 switching), each evaluated on the 45-point `Nc` grid
(27,360 stationary rows).

The eight audited Stage 1 reference classifications are reproduced exactly
from the generalized finite-population calculations:
`permanent_g0.014/0.05/0.178` and `sw_g0.05_half`/`sw_g0.178_half`
supported; `sw_g0.05_full`/`sw_g0.178_full` and `ws_only` excluded.  Old
one-sided statuses also match.  Baseline stationary `T` matches the Stage 7 table to `2.49e-11` on the
exact/low-Nc paths and to `2.815e-7` max at high-census switching rows, where
the Stage 7 biased power-law extrapolation is replaced by the Nseg=16384
solver; all eight reference classifications still match exactly.  Baseline
scale-1 coherent coupling statuses match the Stage 1 reference table.  At coupling scales
above 1, the corrected coherent propagation intentionally differs from the
Stage 1/7 convention (which evaluated the slope allowance at nominal `T`);
that difference is quantified below.  Across the eight reference scenarios
the corrected sign counts are **181 below-controlled, 0 above-controlled and
179 unresolved**, versus **183/0/177** in the historical Stage 1 diagnostics;
the two shifts are one high-census point each in `sw_g0.05_half` and
`sw_g0.05_full`.  Full-grid correction-sign rows total 11,398 below-controlled,
0 above-controlled and 15,962 unresolved.

## Finite-population method and coherent uncertainty

The autonomous W/S class frequency `p=x_G+x_C` has stationary density
`p^(beta-1)(1-p)^(beta-1) exp(c p)` with `beta=4M mu/3` and `c=4M U delta`.
Its moments are integrated with generalized Gauss-Laguerre (`beta <= 100`) or
Gauss-Hermite (`beta > 100`) quadrature after support masking and log-weight
normalization.  Permanent within-S diversity uses the exact confluent-
hypergeometric solution (`q_s_exact_1d`) integrated over p nodes.  For
switching cases the conditional-slice fixed-p telegraph Fokker-Planck
equation is solved with the converged fixed-order `N=160` Jacobi spectral
method at `log10 Nc <= 9.5` and, above `9.5`, a vectorized finite-volume
solver at `Nseg=16384` with a conservative truncation floor `1e-6`.  This
replaces the previous Chebyshev power-law fit over `Nseg=512..8192`, whose
finest-grid-biased values exceeded the stated error by up to ~5e-7 in
high-census switching rows; the new floor is propagated through all
classifications and diagnostics.

The non-coupling uncertainty budget uses the implemented error terms:
high-census switching rows use the single `Nseg=16384` finite-volume solve
with its explicit conservative truncation floor `1e-6` (there is no
power-law extrapolation or fit-spread term in the current budget); exact
controls and low-census spectral rows carry their exact/spectral solver
floors; p-marginal quadrature error
`max(1e-9, 0.01*H_quad_err + QW_quad_err)`; propagated root half-range times
`|dT/dlog lambda|` plus the Gauss-Legendre quadrature allowance
`8*|T(1024)-T(512)| + 1e-10`; and interpolation floors `2e-7/2e-5` in
`T`/`beta` for switching cases and `2e-5/5e-5` for exact controls.  Stationary central
derivatives use central finite differences where the spectral/exact solvers
apply, with spline plus local-polynomial diagnostics otherwise.

The transferred conditional-slice coupling envelope is treated as a coherent
perturbation of `T` and its denominator uncertainty.  At scale `s` a
permitted perturbation obeys

`|Delta T(x)| <= s*3e-6`,  `|d Delta T / d log10 Nc| <= s*1e-6` (in `T` units).

For each dense point the non-coupling `T` interval is `T ± e_T`;
the non-coupling beta interval is `beta ± e_beta`; all four `T*beta` corner
products are combined, the coupling derivative bound
`D = s*1e-6/ln(10)` is added to the numerator interval, and beta is bounded
by dividing numerator corners by the perturbed denominator interval
`[T-e_T-s*3e-6, T+e_T+s*3e-6]`.  It is **not** evaluated at nominal `T`.
This is a conservative interval propagation, not a calibrated confidence
bound.  Two-sided classifications use dense 4001-point cubic-spline `T` and
`beta` envelopes; an independent linear-interpolation classification agrees
on all 608 cases.  The old one-sided `0 <= beta <= 0.1` criterion and the
controlled finite-M correction sign (`T(Nc)-T_inf`) are retained separately.
The coupling-envelope transfer remains an assumption, not an empirically
calibrated quantity.

## Finite-population robustness map

| scenario | supported | excluded | unresolved | total |
|---|---:|---:|---:|---:|
| permanent_g0.014 | 27 | 63 | 0 | 90 |
| permanent_g0.05 | 80 | 10 | 0 | 90 |
| permanent_g0.178 | 89 | 1 | 0 | 90 |
| sw_g0.05_half | 70 | 9 | 1 | 80 |
| sw_g0.05_full | 0 | 31 | 49 | 80 |
| sw_g0.178_half | 77 | 12 | 0 | 89 |
| sw_g0.178_full | 0 | 42 | 47 | 89 |
| **all defined cases** | **343** | **168** | **97** | **608** |

The old one-sided criterion gives 440 unresolved, 168 excluded and 0
supported grid cases (retained separately, not substituted).  Controlled
correction-sign rows total 11,398 below-controlled, 0 above-controlled and
15,962 unresolved out of 27,360; 410 cases contain at least one controlled
below-limit point (the corrected high-census solver shifts 114 high-census
points from below-controlled to unresolved relative to the old extrapolation).

**Finite versus asymptotic separation.**  The 169 full-root switching cases
are constructed so that their large-census limit equals the target; their
recorded residuals at quadrature order 512 have max absolute value `9.93e-9`.
The switching-root allowance now explicitly includes a conservative
Gauss-Legendre convergence allowance `8*|T(n=1024)-T(n=512)| + 1e-10`
(in addition to the lambda-root halfrange propagation); for combination 77
(`g=0.178`) the allowance exceeds `1.1e-8` and covers the independent
order-8192 and converged recurrence residual `1.129e-8`.  All 169 full-root
recorded residuals lie within the enlarged root uncertainty (max ratio
`0.51`; raw residual check `9.93e-9`).  They are therefore recorded
as `full_root_high_census_limit` and are **not** counted as above or below
the cap.  Among the 439 non-full-root cases, all 343 supported cases have
`T_inf <= cap`; of the 95 excluded non-full-root cases, 21 have `T_inf <= cap`
and 74 have `T_inf > cap`; the single unresolved non-full-root case has
`T_inf <= cap`.  These high-census level counts are reported in
`stage2_high_census_comparison.tsv` and are not the finite-interval
classification.

## Coupling-envelope sensitivity

Coherent denominator-aware propagation changes the sensitivity counts
materially relative to the earlier nominal-denominator calculation:

| scale | supported | excluded | unresolved |
|---:|---:|---:|---:|
| 0 | 343 | 168 | 97 |
| 0.5 | 343 | 168 | 97 |
| 1 | 343 | 168 | 97 |
| 2 | 343 | 168 | 97 |
| 10 | 341 | 168 | 99 |
| 100 | 338 | 161 | 109 |
| 1000 | 111 | 92 | 405 |

Critical support-loss scales among the 343 baseline supported cases span
`4.717–1565.191` (median `784.134`).  At 1000x the permitted perturbation
`Delta T = -0.003 + 0.001(log10 Nc - 8)` gives a conservative beta upper
bound of `0.14235` at the low endpoint for baseline permanent `g=0.05`, so
that case is unresolved rather than supported.  The earlier nominal-T
calculation reported 199 supported cases at 1000x; the coherent propagation
reduces that to 111.  No independence from the coupling-transfer assumption
is claimed.

## Fixed-site mixture: equations, mutation-only background and finite composition

Let a copying-affected fraction `f` of sites have copying-model class
frequency `p_c(Nc)` and finite-population total `T_c(Nc)`, and let the
remaining `1-f` background sites be mutation-only with class frequency
`p_bg` and total `T_bg(Nc,p_bg)`.  With matched site weights for composition,
diversity and slope:

`p_agg(Nc) = f p_c(Nc) + (1-f) p_bg`,

`T_agg(Nc) = f T_c(Nc) + (1-f) T_bg(Nc,p_bg)`,

`beta_agg(Nc) = [f T_c beta_c + (1-f) T_bg beta_bg] / T_agg`.

The same `f` and parameter choices are required over the full census
interval; all finite-interval composition calculations use the available
finite-population mean `p_c(Nc) = p_mean`, not the high-census `pstar`
(`p_mean` range across the 90 models is `0.9929236–0.9995576`; stationary
`p_mean` is stored and recomputed against `p_moments` to `<3.5e-13`).

**Corrected asymmetric mutation-only control.**  The mutation process is
explicit parent-independent mutation with target rates
`theta_S = (2mu/3) p_bg` for G and C and
`theta_W = (2mu/3)(1-p_bg)` for A and T.  Its total target mutation rate is
`4mu/3`, its class drift is `(2mu/3)(1+eta-2p)` with `eta=2p_bg-1`, and the
stationary four-allele diffusion law is
Dirichlet(`alpha_W,alpha_W,alpha_S,alpha_S`) with
`alpha_S = beta_p p_bg`, `alpha_W = beta_p(1-p_bg)`,
`beta_p = 4M mu/3`.  Conditional on class frequency, the within-S and
within-W neutral diversity factors are distinct:

`qid_S = alpha_S/(2 alpha_S+1)`,  `qid_W = alpha_W/(2 alpha_W+1)`.

The vectorised implementation was independently checked against the full
Dirichlet total `1 - [alpha_W(alpha_W+1)+alpha_S(alpha_S+1)] /
[beta_p(2beta_p+1)]` (max error `3.3e-16`), against explicit drift
(`8.3e-25`), and against independent moment reconstruction (`1.1e-16`).
The old common-qid reuse was incorrect for `p_bg != 1/2`.

For observed `GC in [0.386,0.457]`, at `p_bg=0` finite composition permits
`f` from `0.38617–0.38875` to `0.45720–0.46018` across cases.  Any positive
`p_bg` raises the aggregate composition and reduces the permitted upper `f`;
the symmetric `p_bg=0.5` control is infeasible for composition in every case
because `0.5 > GC_high` and `p_c>0.99`.  The ordinary neutral background at
`p_bg=0` gives finite diversity-required `f >= 0.97025–1.25097`; the gap
`f_comp_max - f_required` is negative in all 608 cases (maximum gap
`-0.51305`).

**Ordinary neutral backgrounds fail robustly over the full interval.**  The
mutation-only background is pointwise non-decreasing in `p_bg` over
`[0,GC_high]` in every case (`bg_min` attained at `p_bg=0`, minimum
`0.07393–0.19212`).  Since composition permits `f <= f_comp_max` for every
`p_bg>=0`, any ordinary neutral background satisfies

`T_agg_hi >= (1-f_comp_max) * bg_min`,

which is `0.04008–0.10418 > 0.01643` in all 608 cases.  Thus all ordinary
asymmetric backgrounds fail the diversity cap regardless of the chosen
`p_bg` and `f`; direct sampled backgrounds also fail all cases.  This proof
does not rely on evaluating only the composition endpoint.

## Full-interval background constraints and the corrected feasibility conclusion

The earlier endpoint-only background ceiling was misleading.  Over the
*full* permitted `p_bg=0` fraction interval `[f_min,f_max]`, the
constant-background diversity ceiling is
`c(f) = min_x (TARGET - f*T_c_hi(x))/(1-f)`.  Its maximum over the interval
ranges `-0.00620–0.02892`; at the endpoint `f_max` it ranges
`-0.01390–0.02892`, with 16 negative endpoints and 9 cases where a negative
endpoint coexists with a positive maximum at `f_min`.  In 243/608 cases the
full-interval maximum occurs at `f_min` and exceeds the `f_max` endpoint value.

For a **constant** background diversity `c`, its elasticity is necessarily
zero (`beta_bg=0`); a constant-diversity background cannot have a free
nonzero constant slope.  The conservative independent-corner aggregate-slope
constraint then imposes a *minimum* background diversity

`c >= c_zero_min(f) = f*M_eff / (0.1*(1-f))`,
`c <= c_T_max(f)`,

with the independent-corner propagation
`M_eff=max(0, max_x[prod_hi - 0.1*T_lo], max_x[-prod_lo - 0.1*T_lo])`
(and the paired-corner version gives the slightly smaller diagnostic value
`M_pair=max(0, max_{T_c,beta_c,x} T_c*(|beta_c|-0.1))`).  This replaces the
earlier free-slope formula, which was inconsistent with constant diversity and
understated the minimum in 95 cases (including 92 reported as zero).  At the
combination 77 (`sw_g0.178_full`) endpoint `f_max=0.4572023`, the paired-corner
minimum is `0.0146706942722` and the conservative binding minimum is `0.0146761194916`;
constant diversity `0.005` gives aggregate elasticity about `0.1613` at
`Nc=10^8`, far above 0.1.  Feasibility uses case-specific bounds
`c_zero_min(f)` for each model and fraction, not a universal threshold;
`0.0146761194916` is the largest case-specific minimum (combination 77), and
50 of the 601 jointly feasible cases have their maximum compatible constant
background diversity below that value.  **601/608 cases admit some joint constant-background
solution** over the full permitted interval; the 7 cases without one are all
permanent `g=0.014`.  Where joint feasibility exists, the maximum compatible
constant background diversity is `0.000160–0.028919` (median `0.0193125`),
with background elasticity fixed at zero.  Allowing all composition-permitted
`f` including the pure-background `f=0` boundary, the maximizing
constant-background ceiling is attained at the pure-background boundary in
243 cases (`const_max_at_zero_copying`), but this labels only where the
maximum is attained, not a feasibility restriction: **all 608 cases** admit a
nondegenerate fixed example with `f=0.10`, `p_bg=0.35` and constant background
diversity `0.005` (composition `0.414292–0.414956`, maximum aggregate
diversity `0.009701`, and `|beta|<=0.0523`).

For a neutral `p_bg=0` background scaled by `s` while retaining its original
census elasticity (`T_bg=s*T_bg0`, `beta_bg=beta_bg0`), the maximum `s` is
computed by continuous linear programming over the full permitted `f`
interval (with `t=1/(1-f)` and background weight `Z=(1-f)s`).  The
conservative independent-corner aggregate-slope inequalities use `T_lo` in
the denominator for both the positive and negative numerator bounds (the
negative-numerator lower bound must not use `T_hi`); enumeration of all four
`(T,beta)` corners in the evaluator therefore agrees with the analytic
bounds.  Endpoint fractions reconstructed as `f=1-1/t` can fall one ulp
outside the closed composition interval; the LP fraction is clamped to the
permitted interval and composition is checked with a `1e-12` roundoff
tolerance.  Without this clamp/tolerance, the verification loop shrank `s`
without changing `f` and falsely declared 126 endpoint-optimal cases
infeasible; the corrected values are **506/608 positive**, with
`s_max = 3.17e-5–0.0196945` (median among positive `0.007684`), **154
cases** reaching `s=0.01`, and none reaching `s=1`.  The implied suppression
factor `1/s_max` among feasible cases is `50.78–31549` (median `130.15`),
with 102 cases having no positive feasible `s`.  For combination 55
(`permanent_g0.014`), the continuous maximum is `s=0.01800396` at
`f=0.4050932`, exceeding the auditor's feasible point `f=0.405089,
s=0.01799`; combination 7 (`permanent_g0.014`) reaches `s=0.01969450` at
`f=0.4584300`, exceeding the auditor's `f=0.45842, s=0.01968`.  An
independent reconstruction across all 4001 dense points and a full LP solve
verify **all 608 rows** with zero positive-status disagreements, zero
direct-feasibility failures, and maximum absolute `s_max` difference
`1.17e-8` (`stage2_scaled_neutral_audit.tsv`).  Thus a further mechanism
suppressing background diversity is conditionally required for the copying
mixture to survive; **a change in background elasticity/slope is not required
in general**, because constant zero-slope backgrounds and scaled neutral
backgrounds retaining the original elasticity can both satisfy the joint
conditions.  This is a conditional necessity statement under matched
denominators, not an empirical identification of a mechanism.

Two explicit audit counterexamples are feasible in the corrected envelopes
and are recorded in `stage2_mixture_examples.tsv`:

* Combination 9, permanent `g=0.014`, `f=0.39`, `p_bg=0`, constant background
  diversity `0.004`: aggregate composition `0.388116–0.388159`, max
  diversity `0.016406`, beta interval `[-5.3e-5, 0.009071]`, jointly
  feasible.
* Combination 49, permanent `g=0.014`, `f=0.45`, neutral background scaled by
  `s=0.01` retaining its original elasticity: aggregate composition
  `0.449503–0.449507`, max diversity `0.009933`, beta interval
  `[-4.5e-5, 0.081552]`, jointly feasible.

**High-census asymptotic mixture (separate).**  Using asymptotic `pstar`
composition and neutral high-census background `T_bg=0.5`, at
`f_comp_max=GC_high/pstar` the aggregate high-census diversity is
`0.27212–0.29383 > cap` for all 608 cases (allowed high-census background
ceiling `-0.01388–0.02894`; suppression factor at high census median `25.82`,
range `17.28–14227`, 16 infinite).  This analytical high-census failure is
reported separately and never substituted for the finite-interval
classification.

## Empirical denominator audit

The actual 89-species genome-wide GC comparison in the manuscript was
reconstructed from the session artifacts and committed inputs; its
provenance and per-species mapping are in `stage2_empirical_*` tables and
`stage2_empirical_gc_provenance.json`.  Joins resolve each frozen GC assembly
pair to its uniquely owning species through `variant_classes/full.tsv` rather
than a non-unique first-two-word key; this identifies the frozen wolf GC
measurement as *Canis lupus baileyi* (`GCA_048164845.1`), not *Canis lupus*,
and rebuilds its core denominator from the matching windows.  The GC values were computed from
**one selected haplotype assembly FASTA per species** (the first
`asm_query` occurrence in `variant_classes/all.tsv`): the denominator is all
FASTA characters, including ambiguous bases and unaligned sequence, while
the numerator is the count of G/C characters.  The source column named
`callable_bases` is in fact the total FASTA character count, not a callable
ACGT count.  Of the 89 audited species, 52 use the a-query assembly and 37
the alt-query assembly; 72 FASTA files came from the `asm_alt` directory and
17 from `asm_ncbi` (54.46 GB compressed total).  The frozen GC range is
`0.386310–0.457133`, rounding to `0.386–0.457`.

The diversity denominators are completely different: the plateau benchmark
uses the **core-masked aligned denominator** from the windowed
two-compartment classification (`analysis/two_compartment.R`), not the raw
`variant_classes/full.tsv` target columns (`target_cols`) and not whole-assembly
bases.  Reconstructing the core mask directly from the 187 window files for the
89 GC species reproduces `two_compartment_1mb.tsv` exactly (max relative
`pi_core` difference `4.77e-12`; max aligned relative difference `1.77e-15`;
max `f_core` difference `4.44e-16`).  For *Aegotheles albertisi*, the actual
core denominators are `991,990,865` and `991,624,786` bases, whereas the raw
target-column values are `758,306,759` and `760,902,506`.  Across the 89
species, genome FASTA denominators are `311,325,839–8,945,609,516` bases while
per-direction core-aligned denominators span `86,002,732–5,906,298,072`;
core/genome-FASTA fractions span `0.1728–0.9634` (median species minimum
`0.7971`, median species maximum `0.8169`; 88 species below 0.95).  For the
corrected *Canis lupus baileyi* row, the core denominators are
`2,057,082,135` and `2,063,916,362` bases (not the other wolf pair values
`1,079,195,458` and `1,340,249,395`).  For all 82
figure-data species, the benchmark `pi_core` is outside the directional
`pi_snv` range of the exact GC pair.  There is no matched site set available
for GC and diversity in this sample, so genome-wide GC cannot be substituted
for `p_agg` in the matched-denominator mixture; the empirical GC range is
descriptive context only.

The frozen GC table and provenance now label the raw `target_cols` ratios as
`raw_target_cols_over_genome_min/max` (and the provenance keys as
`raw_target_cols_over_genome_*`); the earlier `aligned_core_*` labels on those
raw-target ratios were incorrect and have been removed.  The valid core-masked
denominators remain in `stage2_empirical_core_denominators.tsv`,
`stage2_empirical_core_directions.tsv` and the summary fields above.

The 89 species are all present in the full 514 survey table and
`variant_classes/full.tsv`; 82 are in the primary 463 table and figure data,
and 51 in the screened 192.  Seven species lack primary-table class/census
mapping (`Latimeria chalumnae`, `Macrochelys suwanniensis`, `Megaderma
spasma`, `Mustela lutreola`, `Notamacropus eugenii`, `Patagioenas fasciata`,
`Saccopteryx leptura`); assigning class from the full table changes the
mammal count from 36 to 40 but not the qualitative slopes.  The pooled PGLS
slope with the explicit assembly-species identity is `0.0007932` (p=0.0758;
88 contrasts), mammalian `0.0009134` (p=0.0332, n=36), birds `0.0003305`
(p=0.8017, n=33).  The actual
frozen 89-species subset spans `Nc=100–1.6187e9`, i.e. **7.209 orders of
magnitude**, not the eleven stated in the manuscript wording; this is an
audit finding recorded here without altering the manuscript.

## Validation, Lean and reproducibility

`validation.py` passes 111 independent checks, including generalized model vs
Stage 7 baseline `T` (`2.815e-7` max; low-Nc exact paths `2.49e-11`), p-marginal moments vs mpmath
integration (`5.46e-17` combined in the validation sample), explicit
asymmetric mutation drift (`8.27e-25`), full Dirichlet total identity
(`3.33e-16`), independent background moment error (`1.11e-16`), coherent
beta-bound identity on the stationary grid (`9.50e-13`), spectral `N=160` vs
`N=200` (`2.23e-12` max), spectral vs FV at `Nc=1e9` (`1.79e-6` max),
direct interpolation audits (`T` `2.74e-8`, `beta` `7.79e-6`; high-Nc
switching Nseg=16384 `T` `1.52e-9`, `beta` `1.38e-5`), linear-vs-spline classification
agreement (608/608), full-root high-census residual containment, empirical
denominator audit reproductions, mixture example checks, independent
continuous-LP/scaled-neutral and constant-background zero-slope checks, the
all-608-row independent scaled-neutral audit and the explicit 1000x
coherent-counterexample check (`beta_hi=0.14235`).  `checks.py` passes
all report-level assertions.

The Lean file `lean/src/LewontinParadox/BiologicalPlateauStage2.lean`
formalizes exact fixed-site composition/diversity/slope algebra and the
incompatibility theorem for matched-denominator constant-component weights;
it does not formalize the finite-population envelopes, coherent coupling
propagation, empirical denominator audit or numerical feasibility maps.

**Successor research objective.** Stage 2 is closed as a model-relative
result: it establishes the matched-denominator incompatibility and the
conditional requirement for an additional background-suppressing mechanism,
but it does **not** require an empirically calibrated explanation of the
background component as a completion condition.  Empirical calibration of
that mechanism is a successor research objective, to be pursued alongside
joint four-base tract-copying models rather than single-base approximations.  The
cached Mathlib build succeeds (2,129 jobs); the fresh non-cached attempt
timed out at 60 s while cloning dependencies and is honestly recorded in
`lean_build_evidence.json`.

The full calculation is deterministic and reproducible with
`analysis/biological_plateau_stage2/reproduce_all.sh`; clean-checkout
reproduction evidence is in `clean_checkout_evidence.json`.  Principal
limitations are the conditional-slice approximation and transferred coupling
envelope (not empirically calibrated), the fixed-site matched-denominator
idealization, the non-comparable empirical GC/diversity denominators, and
the exploratory status of within-class copying parameters.
