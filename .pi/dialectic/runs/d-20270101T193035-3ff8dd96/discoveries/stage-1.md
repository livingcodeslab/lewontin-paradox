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
  sensitivity to alpha vs gamma `7.31679e-12` (aggregate null vector
  `[-0,1,-7.317e-12]`, essentially alpha); at observed-GC mutation-only
  occupancy (p=.4215), the ratio is `1.386` and the aggregate null vector
  mixes alpha/gamma (`[-0.585, 0.811]`). General six-bias matrix
  has state rank 3 and nullity 3; four target-rate mutation parameters have
  rank 3 with uniform scale null vector `[.5,.5,.5,.5]`. At fixed p, delta and
  p_bg are exactly degenerate: `dp_bg/ddelta = -(3 U p(1-p))/(2 mu) =
  -624.58024` at p=.4215 (numeric -624.57934, absolute error 8.98e-4).
- Directed mutation regression: B=0 with an explicit admissible directed R gives
  exact linear stationary solution (method `mutation_linear_stationary`), x
  matching independent eigenvector solution to 1.30e-15 and T=0.715564662422;
  non-decoupled R with copying uses the full 3-coordinate nonlinear solver
  (method `numeric_full`, relative drift residual 7.53e-17), not the sequential
  class/within assumption.
- Boundary regressions: eight cases at q=0, 1e-9, 1e-7, class-target p_bg=0/1
  (delta=0 and .178) and q=0/delta=0 return finite state with relative residual
  <1e-12; q=0/delta=0 reports non-unique class measure, class-target boundaries
  report boundary/undefined-within flags. All eight U outside [0,1] probes
  across drift/map/fixed-point/Q-generator raise ValueError.
- Finite-rate switching: `switching_bias_pair_stage6` reproduces molecular
  Stage 5 bias matrices exactly; shared sign flip rate lambda has one-generation
  flip probability (1-exp(-2 lambda))/2 and class drift copy 2U delta p(1-p)
  independent of sign/lambda. Jacobi spectral fixed-p solver matches molecular
  Stage 6 Q at lambda=1e-8..1 to 6.05e-11, slow limit matches Stage 5 static Q
  to 2.34e-8, fast limit matches neutral W/S-only Beta Q to 5.88e-9; exact
  two-layer M=4 WF chain has 70 states, row-sum/stationary residual <=8.9e-16
  and lambda=0 block disconnection.
- Mixture identifiability (parameters delta,alpha,gamma,f,p_bg,s): Jacobian
  ranks/nullities (of 6) are p-only 1/5, p+T 2/4, p+H+T 3/3, and all four
  aggregate p,H,Q,T 3/3; aggregate mixture constraints leave at least three
  unidentifiable directions. All JSON outputs parse under strict no-NaN
  parsing.
- Validation: 58/58 checks pass; 20/20 headline checks pass. All historical
  files and manuscripts unchanged; no empirical validation or census
  reclassification claimed at Stage 1.

## Surprises

- The aggregate diversity Jacobian loses a full parameter direction even when
  all three equilibrium state coordinates are locally identifiable; at high GC
  the missing direction is almost purely A/T bias alpha (implicit leverage ratio
  7.31679e-12), whereas at moderate GC alpha and gamma are mixed. This quantifies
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
