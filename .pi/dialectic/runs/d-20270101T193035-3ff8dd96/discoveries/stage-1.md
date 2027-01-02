## Findings

- Read `DIRECTION.md` and `docs/molecular-origins-dialectic-charter.md` in full
  and preserved all completed biological-plateau Stages 1–6 and molecular-origins
  Stages 1–7. New Stage 1 code is in `analysis/four_base_plateau_stage1/`;
  report `docs/four-base-plateau-stage1.md`.
- Unified four-base model: basis A,T,G,C; W={A,T}, S={G,C}; antisymmetric
  donor/recipient copying preference `q(a,r)=1/2+B[a,r]`, `B[r,a]=-B[a,r]`,
  physical bound `|B[a,r]|<=1/2`; structured contrasts alpha (`B[A,T]`),
  gamma (`B[G,C]`), delta (`B[S,W]`), plus a general six-contrast matrix.
  Copy event map `M_i=x_i(1+2(Bx)_i)`, copy drift `2U x_i(Bx)_i`.
- Mutation is an explicit non-negative 4x4 target-by-source rate matrix R with
  `P=I+R-diag(sum(R,axis=0))`, drift `(P-I)x`; constructors nest symmetric JC,
  Stage 6 q spectrum (`q=2/3` equals JC), class-target background `p_bg`
  (`p_bg=.5` equals JC), and arbitrary directed mutation. Copying preference and
  mutation asymmetry are kept separate.
- Diffusion generator (`M=2Ne=0.2Nc`) and exact finite-M Wright-Fisher
  transition matrix on integer compositions are specified and implemented.
  At M=4 (35 states) the exact chain has row-sum error `2.22e-16`, stationary
  residual `8.33e-17`, minimum probability `1.23e-10`, and neutral base-mean
  spread `1.03e-14`; scaled stationary moments p=0.5054474117, H=0.03680683575,
  Q=0.01840405095, T=0.05521088671.
- Exact class/within reductions: for structured B the class copy drift is
  `2U delta p(1-p)`, independent of alpha,gamma; general unequal cross entries
  break this autonomy (observed variation 2.62e-8–4.09e-8 over within-class
  coordinates). Class stationary exponents: JC beta=`4Mmu/3`, c=`4MU delta`
  (at Nc=1e8, beta=0.122898738308); Stage 6 q has beta=`2M q mu`; class-target
  background has Beta exponents `8Mmu p_bg/3`, `8Mmu(1-p_bg)/3` (stage-2
  alpha_S convention `4Mmu p_bg/3`). Zero-flux density residuals <=2.84e-14.
- Exact Q generator identity verified against molecular-origins Stage 5 for
  copy and JC mutation terms (max error `1.06e-22`), with closed forms for
  Stage 6 q mutation and class-target mutation (errors `3.10e-25` and
  `4.14e-25`). The one-generation map/drift residual scales quadratically with
  scaled rates (8.77e-8, 8.77e-10, 8.77e-12 at eps=.1,.01,.001).
- Deterministic nesting comparisons match molecular-origins Stage 5 to <1e-12:
  neutral T=.75; W/S-only delta=.178 T=0.501094233930; within-S gamma=.178
  T=0.003284499774; within-W+S alpha=.05,gamma=.178 T=0.003284499774;
  Stage 6 q=2/3 gamma=.05 T=0.006077848858 (reproducing Stage 7 permanent g=.05
  total) and q=0.5 T=0.007462000756; mutation-only class-target p_bg=.4215
  gives p=.4215, T=.74383775; general unequal-cross example converges with
  residual 3.11e-21.
- Admissibility: 27 structured and 64 general six-contrast corners validated;
  all simplex-grid event maps nonnegative with max sum error 0; |b|>1/2
  rejected. q=0 class mutation vanishes and p=0,1 are absorbing/non-unique;
  q=1 same-class mutation vanishes.
- Identifiability: state observables `(p,u_W,v_S)` have rank 3 for structured
  bias, but aggregate `(p,H,Q,T)` have rank 2 with one null direction. At
  high-GC calibrated copying (p=.9989), implicit differentiation gives T
  sensitivity to alpha vs gamma `7.31679166072e-12` (aggregate null vector
  `[-0,1,-7.317e-12]`, essentially alpha); at observed-GC mutation-only
  occupancy with within-class biases (p=.4215, alpha=gamma=.05), the ratio is
  `1.386` and the aggregate null vector mixes alpha/gamma (`[-0.585, 0.811]`).
  At genuine zero copying bias (alpha=gamma=delta=0), state rank is3 but
  aggregate rank is1 (nullity2) with zero alpha/gamma T sensitivity. Target-rate
  mutation regime uses class-biased rates at p_bg=.4215. Deterministic interior
  roots at p_bg=0 are ODE roots, not ergodic finite-population stationary
  classes (p=0 remains absorbing); conditional-slice coupling transfer remains an
  explicit uncalibrated assumption. General six-bias matrix
  has state rank 3 and nullity 3; four target-rate mutation parameters have
  rank 3 with class-biased scale null vector proportional to `[theta_W,theta_W,theta_S,theta_S]` at p_bg=.4215 (not uniform .5). At fixed p, delta and
  p_bg are exactly degenerate: `dp_bg/ddelta = -(3 U p(1-p))/(2 mu) =
  -624.58024` at p=.4215 (numeric -624.57934, absolute error 8.98e-4).
- Directed mutation regression: B=0 uses 100-digit mpmath linear stationary
  solution (method `mutation_linear_stationary`) with structural decoupled-family
  recognition. The auditor's nearly reducible matrices return
  (0.45,0.05,0.45,0.05) T=0.59 and (0.81,0.09,0.09,0.01) p=0.1,T=0.3276;
  with copying alpha=gamma=.05,delta=0 the second matrix gives
  p=.00069491387,T=.00265068005 via arbitrary-precision Newton. The M=4 exact
  finite WF stationary distribution gives mean GC .1 (residual 1.11e-16), fixing
  the high-precision diagonal-renormalized stationary solve.
- Boundary regressions: ten cases include exact-grid roots p=.995/T=.0099625
  and boundary-adjacent p=.0045/T=.0167063, p_bg=1e-14/delta=.178 gives
  v_S=.5,T=.5021884626, plus q=0/1e-9/1e-7 and class-target endpoints; all
  finite with relative residual <1e-12; q=0 at delta=0 and .178 flag non-unique
  class measure; p_bg=0/delta=.178 flags v_S_nonunique=True; p_bg=1e-14,
  gamma=1e-15, delta=.178 gives v_S=.9980432401,T=.0082680779; q=1 zero-bias
  gives unique u_W=v_S=.5; directional mutation A,T,C->G returns boundary
  fixation G; q=1e-12 and q=1e-13 give symmetric p=.5 without false
  non-uniqueness. The >300-state WF stationary fallback uses GTH elimination;
  neutral M=11 mean GC=.5 (residual 2.8e-17); terminal-SCC decomposition
  makes reducible stationary distributions ordering-independent (G→A,C→T
  rates μ with A↔T 1e-17 gives mean .5/.5/0/0). Tiny gamma=1e-15 copying
  with directional mutation gives T=.0052500128, not mutation-only .500998;
  q=1e-10 with delta=.178 is interior (boundary_class=False); NaN rates,
  inadmissible B and negative M are rejected. Exact structured dispatch sends
  unequal cross-class contrasts 4e-13 to the full solver (p=.9976894465,
  T=.0078843347); high-census fast switching now uses the normalized Jacobi moment recurrence
  (adaptive order convergence; Q=.49979991 at Nc=1e13/g=.178/lambda=1); directional mutation-only linear
  stationarity has terminal support A/T (p=0); q=1e-12/1e-13 with delta=.178
  keep u_W=.5 and interior flags; negative M and -1e-19 mutation rates reject.
  Latest round: fast high-census q=.9 gives normalized moment recurrence Q=.4993351336
  (generator bound .49933161; q=2/3→+1e-10 continuous); tiny-beta point
  Nc=1e9,q=.99999999,lambda=1e-8 gives positive Q=1.8434839e-8; directed slow
  rates (A→T,G→C μ/1000; reverses μ; T↔C 1e-25) give p=.5,T=.5009980;
  G→A,C→T linear-mutation boundary flags boundary_class/v_S_undefined/
  u_W_nonunique true. Latest round: small-beta factored dispatch before coupled
  switching gives q=.9999,Nc=1e10,lambda=1 Q=.00183678 (bound .00379192) and
  continuous Nc=3.17e9→3.18e9 (.00058370→.00058554); U=0 invariances and q=0
  unequal-cross class flag pass; negative Nc and mu=1.5 reject. Latest round: low-Nc unconverged spectral
  uses normalized Jacobi moment recurrence (Q=.0167317824 at Nc=3e9,U=5e-4,g=.5,q=.9,
  lambda=5.5e-6); high-Nc q=.999 recurrence converges to Q=.0880244; A↔G/T↔C mutation flags u_W/v_S nonunique under copying and
  class_stationary_nonunique=False without copying; static/spectral negative
  Nc, mu=1.5 and NaN delta reject. All 19 admissibility probes raise ValueError (U outside
  [0,1], exponent functions, zero-switching spectral path, JC/q mu=1.5, negative
  q, p_bg>1 and out-of-bound bias in deterministic map).
- Finite-rate switching: `switching_bias_pair_stage6` reproduces molecular
  Stage 5 bias matrices exactly; shared sign flip rate lambda has one-generation
  flip probability (1-exp(-2 lambda))/2 and class drift copy 2U delta p(1-p)
  independent of sign/lambda. Jacobi spectral fixed-p solver matches molecular
  Stage 6 JC switching to 8.24e-13, Stage 5 static Q exactly, neutral fast limit
  to 5.94e-09; at auditor q point Nc=1e8,p=.998,q=.9,g=.05,lambda=1e-8
  `reduced_fixed_p_telegraph_Q` matches biological Stage 6 switching_Q
  (0.0108374956) to 1.67e-11; an independent uniform logit-grid FVM validation with
  corrected transformed flux b/g and exponential fitting (Y=30) agrees with
  the high-Nc moment-recurrence/local solver at Nc=1e11/1e13 to 4.80e-07
  (Q=0.02271041/0.02272379)
  with nonnegative mass; exchanging bias layers leaves Q unchanged;
  small-beta q=.999999999 and q=.9999999999 at Nc=1e9/lambda=1e-5 return
  positive finite Q; all finite switching uses normalized Jacobi moment recurrence with adaptive
  order provenance (Q=.0164808282 at the latest high-census target); g=0 high census returns exact neutral Q; equal-sign bias
  matrices return static result independent of lambda; U=0 gives finite static
  limit without overflow. Exact two-layer M=4 WF chain has 70 states, residual
  <=8.9e-16 and lambda=0 block disconnection.
- Mixture identifiability (parameters delta,alpha,gamma,f,p_bg,s): Jacobian
  ranks/nullities (of 6) are p-only 1/5, p+T 2/4, p+H+T 3/3, and all four
  aggregate p,H,Q,T 3/3; aggregate mixture constraints leave at least three
  unidentifiable directions. All JSON outputs parse under strict no-NaN
  parsing.
- Validation: 113/113 checks pass; 21/21 headline checks pass. All historical
  files and manuscripts unchanged; no empirical validation or census
  reclassification claimed at Stage 1.

## Surprises

- The aggregate diversity Jacobian loses a full parameter direction even when
  all three equilibrium state coordinates are locally identifiable; at high GC
  the missing direction is almost purely A/T bias alpha (implicit leverage ratio
  7.31679166072e-12), whereas at moderate GC alpha and gamma are mixed. This quantifies
  why the reduced GC-rich model can ignore alpha yet a full four-base model
  must keep it when class occupancy changes.
- Unequal cross-class entries break the exact autonomy of GC class frequency;
  the class copy drift depends on within-class coordinates once the four
  S/W pair preferences differ. The structured three-contrast model is a special
  symmetry, not a generic four-base property.
- At the baseline structured orientation test, event-wise orientation averaging
  and pooled frequencies both give T=0.50109423393, while persistent opposite
  sign sites retain T=0.003284499774—the within-site average preserves low
  diversity while the pooled/event-wise calculations erase it.
- Exact deterministic equilibria and multiple moments can agree while parameter
  directions remain unidentifiable: all four target mutation rates can be
  scaled uniformly without changing the deterministic equilibrium, and W/S
  delta can be traded against mutation class bias with slope -624.58 at p=.4215.

## Open questions

- Full finite-population four-base classifications over the 4,002-point census
  grid (Nc=1e8–1e13 including endpoint 1,618,744,682) remain for subsequent
  stages; Stage 1 establishes the model and identifiability map only.
- Which independent data constrain `alpha` (A/T bias), `gamma` (G/C bias),
  `delta` (W/S bias), mutation spectrum/asymmetry and class composition
  separately? Aggregate GC and total T alone leave exact degeneracies and
  GC-occupancy-dependent leverage.
- Does enabling both within-class biases and general directional mutation shift
  the feasible plateau region relative to the reduced biological Stage 6 model,
  and can the four-base model jointly reconcile observed GC composition,
  diversity and mutation-class fractions without implausible parameters?
- What general cross-class asymmetry or strand/orientation structure is
  biologically justified, and when does the orientation/context average justify
  collapsing the six-contrast matrix back to three contrasts?
- Empirical calibration of mutation asymmetry, coverage and background
  suppression remains absent; no Stage 1 claim resolves that.
