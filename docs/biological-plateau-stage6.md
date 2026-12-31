# Biological plateau Stage 6: spectrum-aware nested feasibility and exact-target rework

Dialectic run `d-20261229T121003-2056f532`, Stage 6 (goal `myah7416-94fclo`).
This report documents the sharp GC-changing mutation-share bounds, the nested
q extension, exact-target E04 and exact-q Williams feasibility, solver and
uncertainty validation, and the auditor-objection resolutions. No historical
Stage 1--5 file was changed.

## 1. Scope and inherited assumptions

Primary criterion `T <= 0.01643`, `|beta| <= 0.1` on all 4,002 census points
`Nc=10^8..10^13` including exact endpoint 1,618,744,682, including uncertainty.
All classifications are model-relative and conditional on Stage 2/3
conservative envelopes and the uncalibrated conditional-slice coupling-transfer
assumption (3e-6 T, 1e-6/dex slope, baseline scale 1). It is not a biological
validation; suppressed backgrounds `s<1` remain uncalibrated, E04 aggregate
coverage is distinct from unidentified component U, p_bg is a model parameter,
and focal non-identifiability plus the unmatched residual (7,607,199,763 bases;
frozen 7,534,432,461 /177 directions) are retained.

## 2. Sharp GC-changing-share bounds

With `t=(2p_bg-1)^2`, background event weight is `r=1-t/3`, background
GC-changing share is `b=2(1-t)/(3-t)`, and `r*b=2(1-t)/3`. For copying fraction
f and copy spectrum q,

`S(f,t,q)=[fq+(1-f)rb]/[f+(1-f)r]=[3fq+2(1-f)(1-t)]/[3-(1-f)t]`.

`dS/dt=(1-f)(3fq-4-2f)/[3-(1-f)t]^2`. Since `3fq-4-2f <= -3 < 0`, the
derivative is strictly negative for `0 <= f < 1` and is identically zero at
`f = 1` (the prefactor `1-f` vanishes). Thus fixed-f extrema are at
`p_bg=1/2` and `p_bg in {0,1}`:
`S_min=3fq/(2+f)`, `S_max=fq+(1-f)2/3`; global range is `[0,max(2/3,q)]`,
and the symmetric (`q=2/3`) sharp range is `[0,2/3]`.

E25 comparisons (separate targets):

| Target | fraction | exceedance over 2/3 |
|---|---:|---:|
| all substitutions 520,763/618,192 | 0.84239686 (84.24%) | 0.17573019 |
| excluding CpG-to-TpG 407,157/504,586 | 0.80691299 (80.69%) | 0.14024633 |

Both exceed 2/3, establishing a structural discrepancy under the symmetric
mixture for any admissible f/p_bg. Denominator differences (618,192 vs
504,586), CpG context conditioning, and single-population de novo detection
context limit cross-population comparability; comparison with fitted q is
hypothetical spectrum fitting, not independent validation.

## 3. Nested q extension, symmetric recovery and boundary handling

At fixed total copying-component mutation rate mu, fraction q changes GC class
(split q/2 to each opposite-class base) and 1-q goes to the other same-class
base. Class marginal uses `beta_q=2M q mu`, `c=4M U delta`, `M=0.2 Nc`;
within-class parameters are `b_S=M mu[2p(1-q)+q(1-p)]` and
`b_W=M mu[2(1-p)(1-q)+q p]`. At q=2/3 these recover Stage 2 exactly
(`beta_q=4M mu/3`, `b_S=b_W=2M mu/3`). Recomputed q=2/3 T/beta/p_mean/T_err_base
match stored Stage 2 with max absolute differences 4.80e-9/9.23e-7/5.00e-13/
4.72e-9; baseline 343 feasible cases and aggregate GC 0.9853552148008142
reproduce to 4.6e-13; the q=2/3 scan reproduces 37,424 model rows, 10,344
empirical rows, 309 E04 screen, 42 E05 exceptions, 267 compatible with
57.14--59.55%, and 3,188 Williams rows (339 E05-below).

At q=0 both fixed GC classes are absorbing; because mutation cannot switch
classes, the stationary class measure is not unique (any mixture of
absorbing-class boundary states is stationary) and positive copying bias alone
does not select a unique fixation. `stationary_point(q=0)` therefore returns
`T=NaN` with `degenerate_q0=True`, `stationary_measure_nonunique=True`, finite
boundary T values for p=0/p=1, boundary weights and the q->0+ right-limit T,
rather than asserting fixation; tiny positive q (e.g. 1e-18) evaluates
without crashing. The stationary solver hybrid uses Jacobi spectral at low Nc,
singularity-factored FVM for small within-class beta, and banded Stage-2 FVM
for larger beta; cross-method checks agree within 1.4e-7. For within-S class
quadrature, an adaptive order scheme detects small within-class beta
(`min b_S < 0.02`) and increases quadrature until consecutive change <=
5e-8; at combo14 `sw_g0.178_full`, q=1, Nc=1e8, using 64 nodes changes T by
2.07e-10, while the updated grid reports `qs_quad_err=2.00e-6` (conservative
2e-6 floor covering the observed 7.97e-7 max 4-vs-16-node discrepancy),
`T_err_base=3.32e-6` (including `pquad_err=2.11e-6`), and total allowance T_err_base + coupling = 6.32e-6. This resolves the
auditor quadrature objection. A direct finite-difference cross-check of generalized high-Nc switching
beta against grid spline derivatives found discrepancies up to 3.59e-4, so a
conservative 1e-3 beta-interpolation allowance is added for generalized
q!=2/3 switching at log10Nc>9.5; this places the auditor row10627 converged
spectral copying beta 0.000951757 and its aggregate slope inside the reported
envelopes. Generalized high-Nc switching additionally uses a 5e-6 T truncation
floor (1e-6 Stage-2 floor plus a 4e-6 generalized allowance): for auditor
combo75 (`sw_g0.05_full`, q=0.93, log10Nc=9.75), stored T differs from
converged spectral N=300/N=500 by 1.575e-06/
1.575e-06, inside the stored numerical
T_err_base=7.220e-06 excluding coupling. At
near-zero q=2.5e-13 the repaired quadrature retains the dominant boundary
nodes and gives H=1.157e-15 <= stationary balance
1.194e-15 (instead of 3.8e-4). The inherited coupling allowance is scaled coherently with its
derivative allowance (0x/1x/2x: slope 0/1e-6/2e-6 per dex).

## 4. Exact-target E04 feasibility and local continuous-minimum estimates

`stage6_feasibility.py` intersects conservative, nominal and full-envelope
optimistic model intervals with empirical GC containment, E04 coverage and E05
aggregate mutation range at every recomputed q. It accepts a target only when
the exact continuous solution `S(f,p_bg,q)=target` lies in the feasible f
interval, solving f in closed form (with bisection fallback); exceeding the
target is rejected. The q grid has 956340 recomputed rows with no solver
failures. Because feasibility can be non-monotone in q and the committed q-grid is
irregular (gaps up to 0.02 among relevant rows), `stage6_e04_continuous_min.py`
does **not** perform a global exhaustive q search. On every reproduction it
deletes any existing minima file, bisects the lower crossing of each of the
1,240 grid-witnessed entries from its preceding q-grid coordinate (tolerance
3e-6), and applies a four-level 25-point local zoom (16x refinement per level)
to the 35 non-witness entries whose coarse-grid observed share range contains
or lies within margin 0.01 of the target. Local crossing estimates are not
claimed as global minima or as completeness beyond that targeted candidate set
and local zoom. Row8053 local refined witness q values are
0.941497 raw and
0.902046 excluding CpG, each satisfying all
4,002 points and inside their local bisection brackets.

Conservative E04 witnesses:

| Target | screen witness rows | all-design witness rows | q range | bracket width | strata |
|---|---:|---:|---:|---:|---|
| raw | 169 | 198 | 0.9415--0.9817 | <3e-6 local | p_bg=0, suppressed s<1, all_recovered only |
| exclCpG | 186 | 212 | 0.9020--0.9346 | <3e-6 local | p_bg=0, suppressed s<1, all_recovered only |

Nominal and full-envelope optimistic witness counts are raw 200/200 and
exclCpG 215/216. Ordinary `s=1` and representative-envelope strata have zero
witnesses across all bases. Every witness's share equals its target to
<=2.2e-16. There are **no E04 structural exclusions**: because feasibility can
vary non-monotonically in q, a q=1 failure is never generalized to the q
region; non-witness E04 rows are explicitly unresolved (excluding CpG has three
nominal-only rows 5259, 11859 and 51437, and one optimistic-only row 26005,
all remaining unresolved conservative non-certifications).

**Auditor false-exclusion resolution:** row 8229 raw E25 is now a certified
conservative exact-target witness at q=0.981650,
f=0.8013080623; direct recomputation gives exact share and
direct nominal max T=0.016421805 (|beta|<=0.044850) and conservative primary maximum T=0.016429982 within T<=0.01643. Under doubled coupling the conservative maximum rises to 0.016432386, so the refined row8229 witness is not certified at 2x; an alternative doubled-coupling witness at q=0.9825, f=0.8003378502 remains valid (conservative max T=0.016424409, conservative |beta|<=0.046823), and independently identified lost coarse-grid row 5501 is currently unresolved nominal-only at 1x for raw target rather than a current primary witness; certification of the refined witness at 1x is marginal in the inherited coupling allowance. The former q=1
coverage-failure classification is no longer used to exclude any row.

## 5. Exact-q Williams fixed-f feasibility

At fixed Williams fraction `f_w=5.9e-6/U_component` and `p_bg`, each E25 target
determines a unique exact `q_req(f_w,p_bg,target)`. `stage6_williams_exact.py`
evaluates all common constraints at that exact q_req, never accepting a q that
overshoots the target. It recomputes the exact-q model grid (10,200 tasks,
cached compactly) and evaluates 81,600 candidate row-targets. Every Williams
witness has populated `witness_share` (=target) and `witness_q_req` (=q_req),
and exact-q diagnostics are stored under explicit `_at_qreq` fields rather
than mislabeled as q=1.

Conservative Williams witnesses:

| Target | Stage-5 3,188-screen | all-design | q range | strata |
|---|---:|---:|---:|---|
| raw | 1374 | 1707 | 0.907734--0.955925 | suppressed s<1, all_recovered only |
| exclCpG | 1753 | 2072 | 0.860606--0.986531 | suppressed s<1, all_recovered only |

Nominal/optimistic witness counts: raw 1,716/1,722, exclCpG 2,080/2,094.
Ordinary and representative strata have zero witnesses. Structural exclusions
are only q-independent algebraic failures: E05 aggregate mutation out of range
at fixed f_w (10,080/target) and target above q=1 share at fixed f_w (3,936 raw
/1,312 exclCpG); all other non-witness rows are unresolved with failure reason
(model interval empty, f outside model interval, or f outside empirical GC at
exact q). **Auditor false-witness resolution:** row 7529 now has no conservative,
nominal or full-envelope witness; at its required q_req=0.907734 (raw) and
0.860606 (exclCpG), central max T is 0.021814 and 0.024777, both well above
0.01643, with reason `williams_f_outside_model_interval_at_exact_q`.

## 6. Direct checks, coupling sensitivity and exclusions

`stage6_direct_checks.py` independently recomputed 12 boundary conservative
witnesses from `model_q` at their q: 12/12 feasible, max nominal T
0.016421805 <= 0.01643, max |beta|
0.089449189 <= 0.1, max share-target error
3.33e-16; auditor row 8229 was checked and passed. The dense beta Akima interpolation check passes for combo10 q=0.9925 at log10Nc=10.845 (both direct and converged quadrature inside the conservative beta interval) and for combo35 q=1 at log10Nc=9.625 (direct interior peak inside interval) and combo32 q=1 at log10Nc=10.65 (direct and +3e-6 coupling shift inside interval) and combo12 q=1 at log10Nc=13 (converged quadrature beta and slope-coupled value inside interval); the dense beta error also includes a conservative 1e-4 quadrature-derivative floor, and cached Williams error columns match executable model_q recomputation. The continuous-minimum zoom score uses the correct (1-f) background GC weights.

Coupling sensitivity (`stage6_coupling_sensitivity.py`) scales both the T
allowance and its slope allowance coherently for 0x/1x/2x (slope 0/1e-6/2e-6
per dex). Coarse-grid witness counts change by at most 2;
the recorded max_abs_grid_coordinate_shift=0.0025 compares coarse grid
coordinates only, not refined continuous minima. In particular the refined row 8229 witness becomes 0.016432386 >0.01643 at 2x, but an alternative q=0.9825 witness remains valid at 2x; the earlier auditor-identified lost coarse-grid row 5501 is currently unresolved nominal-only at 1x for raw target; E04 and Williams results are reported separately in
`stage6_coupling_sensitivity.tsv`/comparison. No witness is
classified excluded; all structural exclusions are q-independent algebraic
Williams checks; E04 non-certifications remain unresolved.

## 7. Limitations and historical preservation

E25 comparison is hypothetical spectrum fitting, not independent validation;
raw and CpG-excluding denominators and single-population detection context are
kept distinct. E04 aggregate coverage, unidentified component U, conditional
Williams sensitivity, aggregate mutation mapping E05, Palamara E26
non-independence, and E06 assumed non-empirical context remain as documented
in Stage 5. Background suppression s<1 is uncalibrated; no witness rescues
ordinary neutral s=1 or representative envelopes. Focal non-identifiability,
strict focal-boundary equality and unmatched residual limitations are
preserved; historical Stage 1--5 files and hashes are unchanged. All checks
pass: validation 75/75, headline checks
38/38.
