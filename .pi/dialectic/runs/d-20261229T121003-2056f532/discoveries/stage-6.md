# Stage 6 discoveries: mutation-spectrum bounds and nested q feasibility (corrected)

Run `d-20261229T121003-2056f532`, Stage 6 goal `myah7416-94fclo`.

**Plateau criterion and assumptions:** `T <= 0.01643` and `|beta| <= 0.1` on
the 4,002-point census grid `Nc=10^8..10^13` including exact endpoint
1,618,744,682, with Stage 2/3 conservative envelopes and the uncalibrated
conditional-slice coupling-transfer assumption (3e-6 T, 1e-6/dex slope,
baseline scale 1; both scaled coherently in coupling sensitivity). Suppressed
neutral backgrounds `s<1` remain uncalibrated alternatives; no biological
validation is claimed.

Primary artifacts: `analysis/biological_plateau_stage6/`,
`docs/biological-plateau-stage6.md`, `stage6_spectrum_bounds.json`,
`stage6_min_q_scan.tsv`, `stage6_williams_exact_results.tsv`,
`stage6_feasibility_classifications.tsv`,
`stage6_coupling_sensitivity.json`, `stage6_direct_witness_checks.json`,
`stage6_validation.json`, `stage6_checks.json`.

## Findings

1. **Sharp symmetric spectrum ceiling is structural.** Writing
   `t=(2p_bg-1)^2`, `r=1-t/3`, background GC-changing share
   `b=2(1-t)/(3-t)` and `r*b=2(1-t)/3`, the mixture share
   `S(f,t,q)=[3fq+2(1-f)(1-t)]/[3-(1-f)t]` has
   `dS/dt=(1-f)(3fq-4-2f)/[3-(1-f)t]^2`. The numerator is `<= -3 < 0`, so
   `dS/dt<0` for every `0<=f<1` and is identically zero at `f=1` because the
   prefactor `1-f` vanishes (corrected equality boundary). Fixed-f sharp
   bounds are `[3fq/(2+f), fq+(1-f)2/3]`, global range `[0,max(2/3,q)]`, and
   symmetric (`q=2/3`) ceiling exactly 2/3. E25
   `520,763/618,192=0.8423968605` and excluding CpG-to-TpG
   `407,157/504,586=0.8069129940` both exceed 2/3 by 0.175730/0.140246;
   numerical bound errors are 3.33e-16/0. Denominator, CpG-exclusion and
   single-population detection context limit cross-population comparability.

2. **Nested q extension, exact recovery and robust solvers.** The hypothetical
   fixed-total-mu extension uses class marginal `beta_q=2M q mu`,
   `c=4M U delta` and within-class
   `b_S=M mu[2p(1-q)+q(1-p)]`, `b_W=M mu[2(1-p)(1-q)+q p]`. At q=2/3 it
   reproduces Stage 2: max T/beta/p_mean/T_err_base differences
   4.80e-9/9.23e-7/5.00e-13/4.72e-9; 343 ordinary feasible cases and GC
   baseline 0.9853552148008142 reproduce to 4.6e-13; the q=2/3 scan recovers
   37,424 model rows, 10,344 empirical rows, 309 E04 screen configs, 42 E05
   exceptions, 267 compatible configs with 57.14--59.55% prediction, and 3,188
   Williams rows with 339 E05-below. Switching Q uses Jacobi spectral low Nc,
   singularity-factored FVM for small within-class beta, and banded Stage-2 FVM
   for larger beta (cross-checks <=1.4e-7). Adaptive within-S class quadrature
   resolves the q=1 small-beta integration issue: at combo14
   `sw_g0.178_full`, q=1, Nc=1e8, T=0.017290516155 and 64-node versus adaptive
   T differs by 2.07e-10, under total allowance 3.18e-6 (reported
   `qs_quad_err=1.08e-7` included in T_err_base). The q=0 boundary is handled
   documented as non-unique: both fixed GC classes are absorbing and positive
   copying bias does not uniquely select fixation; `stationary_point(q=0)`
   returns `T=NaN`, `degenerate_q0=True`,
   `stationary_measure_nonunique=True`, finite boundary T values/weights and
   the q->0+ right-limit. Tiny positive q (e.g. 1e-18) is finite and does not
   crash. Near-zero quadrature now retains dominant boundary nodes: at the
   auditor point q=2.5e-13, Nc=1e9, mu=1.17e-8, U=8.75e-6, delta=0.28,
   H=1.157e-15 <= stationary balance 1.194e-15 (previously 3.839e-4).

3. **Exact-target E04 feasibility and minimum departures.** At each q the
   feasible common-f interval (conservative/nominal/full-envelope optimistic,
   GC containment, E04 coverage, E05 mutation range) must contain the
   continuous exact solution `S(f,p_bg,q)=target`; target overshoot is rejected.
   qgrid has 956,340 recomputed rows with no solver failures, including
   iterative fine q around near maxima. Conservative exact-target E04
   witnesses: 200 raw (171 in Stage-5 309 screen, 29 additional), q
   0.9425--0.9825, brackets <=0.0025; 214 excluding-CpG (188 screen, 26
   additional), q 0.9025--0.9350; nominal/optimistic counts are 200/200 and
   215/215. All E04 witnesses are p_bg=0, suppressed `s<1`, all-recovered,
   exact-target (max share error 2.2e-16); ordinary `s=1` and representative
   envelopes have zero. There are **no E04 structural exclusions**; E04
   non-certifications are explicitly unresolved (one exclCpG nominal-only
   boundary row retained unresolved).

4. **Exact-q Williams feasibility.** At fixed `f_w=5.9e-6/U`, each target
   determines one exact `q_req(f_w,p_bg,target)`; evaluating at that exact q
   rejects overshoot witnesses. Conservative witnesses: 1,712 raw (1,379
   Stage-5 screen, 333 additional), q 0.907734--0.955925; 2,077 excluding-CpG
   (1,758 screen, 319 additional), q 0.860606--0.986531; nominal/optimistic
   counts 1,716/1,718 and 2,080/2,085. All witnesses are suppressed `s<1`,
   all-recovered; ordinary and representative strata remain zero. Structural
   exclusions are only q-independent algebraic checks: E05 out of range at
   fixed f_w (10,080/target) and target above q=1 share (3,936 raw / 1,312
   excluding-CpG); all other non-witness rows are unresolved with failure
   reasons (model interval, f outside interval, empirical GC at exact q).

5. **Auditor objections resolved.** Row 8229 raw E25 is now a certified
   conservative exact witness at q=0.9825, f=0.8003378502, direct recomputed
   share 0.842396860522297 and T=0.016414 <=0.01643 (|beta|<=0.04559),
   replacing the former false q=1 generalized exclusion. Row 7529 now has no
   witness under any basis: its required q_req=0.907734 (raw) / 0.860606
   (exclCpG) gives central max T=0.021814/0.024777>0.01643, resolving the
   false-witness objection. Direct recomputation of 12 selected boundary
   conservative witnesses is 12/12 feasible: max T=0.016413842, max
   |beta|=0.089449189, max |share-target|=3.33e-16; row8229 is checked.
   The modified beta envelope now includes a conservative 1e-3
   beta-interpolation allowance for generalized q!=2/3 switching at
   log10Nc>9.5, grounded in direct finite-difference cross-checks (sample max
   3.59e-4): the auditor row10627 converged spectral copying beta 0.000951757
   and its aggregate slope both fall inside the corrected envelopes. All
   Williams witness fields `witness_share` and `witness_q_req` are populated,
   and exact-q diagnostics are stored under explicit `_at_qreq` fields rather
   than mislabeled q=1. Coupling sensitivity scales both T and slope
   allowances coherently 0x/1x/2x (0/1e-6/2e-6 per dex); witness counts shift
   by at most 3 and grid q by <=0.0025. No witness is classified excluded.

6. **Historical and scope preservation.** Source manifest hashes 15 Stage
   2/3/5/provenance files unchanged. Focal non-identifiability, strict
   focal-boundary equality, unmatched residual 7,607,199,763 bases (frozen
   7,534,432,461 /177 directions), aggregate E04 vs unidentified component U,
   conditional Williams denominator sensitivity, uncalibrated suppression and
   E25 comparability limits remain. E25 comparison is hypothetical spectrum
   fitting, not independent validation. Validation 52/52 and headline checks
   38/38 pass.

## Surprises

- The symmetric mixture maximum is exactly 2/3 for all admissible f and p_bg,
  so both E25 observations exceed it without any q fit.
- The q->1 generalized dynamics hit both a solver regime transition (small
  within-class beta) and a within-S class quadrature convergence failure: 4 vs
  64 nodes changes T by 1.585e-5 at combo14 q=1 Nc=1e8. Adaptive quadrature
  and factored FVM were required; naive Stage-2 4/4 quadrature and unfactored
  FVM understate uncertainty or diverge.
- Feasibility can open in narrow non-monotone q windows: row 8229 is infeasible
  at q=1 and near q=.98 but feasible near q=.9825. A single q=1 failure or
  coarse q grid cannot certify exclusion; iterative fine q near maximum was
  necessary and no E04 structural exclusions survived.
- Accepting `share >= target` produced false Williams witnesses (row 7529
  predicted 90.62% while its exact-target T exceeded the plateau ceiling);
  exact equality in continuous f and exact `q_req` for fixed f are essential.
- Grid-sampled preceding q coordinates are not global minima under
  non-monotone feasibility: row8053's true continuous minima are 0.941496 and
  0.902046 versus sampled 0.9425/0.9025, requiring the global uniform scan
  and bisection. High-Nc switching beta spline interpolation can err by up to
  3.59e-4, requiring the 1e-3 beta allowance to cover the auditor row10627
  spectral beta and aggregate slope.

## Open questions

- Are E25 cross-population/context-conditioned spectrum fractions sufficient
  to identify a copy-component q separately from mutation-context
  heterogeneity? Current q values are hypothetical feasibility parameters, not
  empirical estimates.
- What tract-resolved, context-stratified mutation-spectrum and independent
  component-U/coverage measurements can distinguish q, p_bg and uncalibrated
  suppression `s<1`, and replace the conditional-slice coupling-transfer
  assumption with a calibrated generalized-q error model?
- Do the 29/26 additional E04 and 333/319 additional Williams witnesses have
  independent biological support beyond uncalibrated suppressed `s<1`
  all-recovered envelopes? Ordinary neutral backgrounds remain zero.
- How should future work resolve focal annotation, conditional mixture mapping
  and the 7,607,199,763 unmatched residual bases without inferring focal
  composition from aggregate GC?
