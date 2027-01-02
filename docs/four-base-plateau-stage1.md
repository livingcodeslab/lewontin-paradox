# Four-base plateau Stage 1: unified copying/mutation model, nesting and identifiability

Dialectic run `d-20270101T193035-3ff8dd96`, Stage 1 (goal `myde13vv-uhpgtu`).
This directory starts the unified four-base programme requested by the
dialectic objective. It does not modify the completed biological-plateau
Stages 1–6 or molecular-origins Stages 1–7, and it makes no biological
validation or empirical calibration claim.

## 1. Scope and model

The state is a four-nucleotide frequency vector `x=(x_A,x_T,x_G,x_C)` in the
order A,T,G,C, with classes W={A,T} and S={G,C}, GC frequency
`p=x_G+x_C`, within-W A fraction `u_W=x_A/(1-p)` and within-S G fraction
`v_S=x_G/p`. Copying preference is an antisymmetric matrix
`q(a,r)=1/2+B[a,r]`, `B[r,a]=-B[a,r]`, `|B[a,r]|<=1/2`. The structured
three-contrast matrix has `B[A,T]=alpha`, `B[G,C]=gamma` and all four
`B[S,W]=delta`; the general six-contrast matrix allows all six upper-triangle
entries independently.

For one copy event, `M_i(x)=x_i(1+2(Bx)_i)`. For conversion coverage U the copy
drift is `2U x_i (Bx)_i`. Mutation is specified by an arbitrary non-negative
off-diagonal rate matrix R (rows target, columns source; diagonal zero), with
one-generation transition matrix `P=I+R-diag(sum(R,axis=0))` and drift
`m(x)=(P-I)x=Rx-out*x`. Thus mutation asymmetry is explicitly separate from
copying preference. Supported constructors are symmetric JC (`mu/3` to each
other base), the Stage 6 q spectrum (probability q of GC-class change split
equally between the two opposite-class bases, `1-q` to the other same-class
base; `q=2/3` equals JC), parent-independent class-target mutation with
background GC `p_bg`, and arbitrary directed 4x4 R.

The Wright-Fisher diffusion generator (`M=2Ne=0.2Nc`) is
`Lf = sum_i b_i df/dx_i + (1/(2M)) sum_ij x_i(delta_ij-x_j) d2f/dx_i dx_j`,
where `b_i = 2U x_i(Bx)_i + (Rx-out*x)_i`. The exact small-M discrete
Wright-Fisher transition matrix is also implemented on integer compositions,
using `F(x)=P@((1-U)x+U M(x))` and multinomial sampling.

#### Weak-rate derivation from the exact discrete sampling kernel

Let `C_i(x)=x_i(1+2(Bx)_i)` denote the normalized copy-event map (antisymmetry
of `B` makes its entries sum to one) and let `P=I+R-diag(out)` with
`out=sum(R,axis=0)`, so the implemented one-generation deterministic probability
map is `F(x)=P[(1-U)x+U C(x)]`. For `M=2Ne` integer gene copies the exact
discrete kernel is `K | x ~ Multinomial(M, F(x))`, `x'=K/M`. Write
`Delta=x'-x=m+eta`, where `m=F(x)-x` is the deterministic mean displacement
and `eta=x'-F(x)` is the centered multinomial sampling error. Its moments are
`E[eta]=0`, `Cov(eta)=M^-1 Sigma_F` with
`Sigma_F=diag(F)-F F^T`, third central moments `E[eta_i eta_j eta_k]=O(M^-2)`,
fourth central moments `E[eta_i eta_j eta_k eta_l]=O(M^-2)`, and higher
central moments decaying at least as fast. The exact one-step Taylor expansion
is therefore

`A_M f(x) = E[f(x+Delta)-f(x)|x]
 = sum_i m_i df/dx_i
 + (1/2) sum_ij (Sigma_F,ij/M + m_i m_j) d2f/dx_i dx_j + R_3`,

where the second-derivative term explicitly includes both the multinomial
covariance and the squared mean displacement `m_i m_j=O(epsilon^2)`, and

`R_3 = O(epsilon^3 + epsilon/M + M^-2)`

collects third- and higher-derivative terms. In particular, the raw third
moment is `m^3+3m Cov(eta)+E[eta^3]=O(epsilon^3+epsilon/M+M^-2)`, while the
fourth-derivative contribution contains
`m^4+6m^2 Cov(eta)+4m E[eta^3]+E[eta^4]=O(epsilon^4+epsilon^2/M+M^-2)`;
the fourth central moment is `O(M^-2)` and is not an `O(M^-3)` remainder.
Since `(1-U)x+U C(x)=x+2U x*(Bx)` exactly and `(P-I)z=Rz-out*z`, the
discrete mean is

`F_i-x_i = b_i + 2U[(P-I)(x*(Bx))]_i
 = b_i + O(U*epsilon_R)`,

where `epsilon_R=max_j out_j` bounds the mutation outflow, and
`Sigma_F=Sigma_x+O(epsilon)` with
`epsilon=max(epsilon_R, U*||B||_inf)`. Substituting into the expansion gives
the displayed diffusion generator with per-generation remainder

`O(epsilon^2 + epsilon/M + M^-2)`.

Under the weak-rate scaling `epsilon=O(1/M)`, the squared mean displacement
`O(epsilon^2)`, the covariance correction `O(epsilon/M)`, the third/fourth
multinomial terms and the fourth central moment are all `O(M^-2)`; the leading
remainder is therefore `O(M^-2)` per generation, not `O(M^-3)` (and over
`O(M)` generations accumulates to `O(M^-1)` for fixed scaled rates). This
derivation assumes independent multinomial sampling of `M` copies with no
recombination or spatial structure; the implemented copy-then-mutation map
`F`; weak per-generation copy and mutation rates (`epsilon_R` and
`U*||B||_inf` small) and large `M`; smooth `f`; and no boundary/rare-event
claim where the diffusion approximation loses accuracy (the exact discrete
chain is retained for small-M validation). If a continuous-time mutation
matrix `exp(P-I)` replaces `P`, the change is `O(epsilon_R^2)` and enters the
same remainder. In standard diffusion time `tau=t/M` the coefficients multiply
by `M` (`M b_i df/dx_i + (1/2) sum_ij x_i(delta_ij-x_j) d2f/dx_i dx_j`); the
stationary exponents in Section 2 are invariant under this time rescaling.

## 2. Exact reductions and generator identities

With B=0, an arbitrary directed mutation matrix is solved by the exact linear
stationary system `(P-I)x=0, sum x=1` in 100-digit mpmath precision (method
`mutation_linear_stationary`); the auditor's nearly reducible directed matrix
(internal 4e-9, coupling 1e-17/9e-17) returns `(0.45,0.05,0.45,0.05)`,
T=0.59 exactly. Nonzero general copying/mutation uses a
full three-coordinate nonlinear solve judged on relative drift residual.  This
fixes the earlier sequential-solver error for non-decoupled directed mutation.
All public entry points enforce `0 <= U <= 1`.

For a general antisymmetric matrix, the GC-class copy drift is
`dp/dt|copy = 2U[x_A(x_G B_GA+x_C B_CA)+x_T(x_G B_GT+x_C B_CT)]`.
When all four S-over-W entries equal `delta`, this reduces to `2U delta
p(1-p)` and is independent of alpha, gamma and within-class coordinates.
With class-symmetric mutation, the class drift is closed in p:

- JC: `dp/dt = (2mu/3)(1-2p) + 2U delta p(1-p)`.
- Stage 6 q spectrum: `dp/dt = mu q(1-2p) + 2U delta p(1-p)`.
- Class-target background: `dp/dt = (4mu/3)(p_bg-p) + 2U delta p(1-p)`.

For structured copying with JC mutation, the within-class coordinates obey the
Stage 5 equations
`dv_S/dt = 2U gamma p v_S(1-v_S) + (mu/(3p))(1-2v_S)` and
`du_W/dt = 2U alpha (1-p) u_W(1-u_W) + (mu/(3(1-p)))(1-2u_W)`.
The class stationary density is
`p^(beta-1)(1-p)^(beta-1) exp(c p)` with `beta=4Mmu/3`, `c=4MU delta` for JC,
and `beta=2M q mu` for the q spectrum; class-target mutation gives Beta
exponents `a_S=8Mmu p_bg/3`, `a_W=8Mmu(1-p_bg)/3` plus `exp(c p)`. At
`Nc=1e8`, `M=2e7`, the q=2/3 exponents reproduce Stage 2:
`beta=0.122898738308`, `beta_error=0`,
and `c=112.0688`.

For `Q=2(x_A x_T+x_G x_C)`, the exact diffusion generator is
`LQ = copy_Q + mutation_Q - Q/M`, with structured-JC copying term
`4U[alpha q_W(x_T-x_A)+gamma q_S(x_C-x_G)+2 delta((1-p)q_S-p q_W)]`,
JC mutation term `2mu/3-(8mu/3)Q`, Stage 6 q mutation term
`2mu[(1-q)(p^2+w^2)+q p w-(2-q)Q]`, and class-target mutation term
`2(theta_W w+theta_S p)-4(theta_W+theta_S)Q`. For arbitrary R the mutation
term is `grad Q . (Rx-out*x)`. Numerical check residuals are in
`stage1_generator_checks.tsv`: maximum LQ-identity residual
`1.05879118407e-22`, maximum
class-copy-formula error `4.23516473627e-22`,
and class zero-flux density residuals
`2.84217094304e-14`.
The one-generation map differs from `x+drift` quadratically in scaled rates
(errors at eps=.1/.01/.001:
`8.77066666722e-08`,
`8.77066701887e-10`,
`8.77067911179e-12`).

### 2.1 Finite-rate temporal switching and historical nesting

The shared two-state sign process `sigma(t) in {+1,-1}` has generator
`L_sw f(x,sigma)=L_{B_sigma} f(x,sigma)+lambda(f(x,-sigma)-f(x,sigma))`,
with `B_plus=structured(0,+g,delta)`, `B_minus=structured(0,-g,delta)` and
one-generation flip probability `(1-exp(-2 lambda))/2`.  The copying
contribution to class drift is unchanged by sign when cross-class copying
preferences are equal, but λ-independence of the full GC-class composition
additionally requires the mutation class drift to be independent of
within-class coordinates (for example JC, the q-spectrum, or parent-independent
class-target mutation).  With directional mutation, class composition can
depend on λ: an exact M=4 chain with U=1, g=.5, δ=.178, JC(.03) modified to
C→A,C→T=.2 each gives mean GC .570445 at λ=.005 vs .583406 at λ=100.  At fixed p=1 the within-S coordinate is the coupled
telegraph diffusion; a Jacobi spectral solver (`reduced_p1_switching_Q_spectral`)
reproduces molecular-origins Stage 6 to
`8.24416923617e-13` over lambda=1e-8..1; its slow
limit matches molecular-origins Stage 5 static Q to
`4.33680868994e-19` and its diffusion fast-switching limit
matches the neutral W/S-only Beta expectation to
`5.93942835886e-09`; this averaged-bias limit is a diffusion
statement only, not a general law of the exact shared-sign finite-M WF chain
(M=4,U=1,g=.5,JC mu=.01 gives Q=.012744 versus averaged-bias .018545).  At the
auditor q-spectrum point (`Nc=1e8,p=.998,q=.9,g=.05,lambda=1e-8`) the spectral
reduced solver returns `reduced_fixed_p_telegraph_Q` Q=0.0108374956, matching
biological Stage 6 `switching_Q` to `1.66904285531e-11`;
at Nc=1e11 and 1e13 an independent uniform logit-grid finite-volume
discretization (correct transformed flux b/g and exponential fitting, Y=30)
agrees with the normalized shifted-Jacobi moment-recurrence solver to
`4.80443144824e-07`; the public solver reports actual
method and adaptive order metadata (e.g. order 1,200,001 for the latest
high-census target, not a fixed N=160 label); the q static limit matches
biological Stage 6 to `0`, and the p=1 JC
static limit matches molecular Stage 5 exactly to
`4.33680868994e-19`. Equal-sign bias matrices return the
static bias result independent of lambda (error
`0`), and U=0 returns the finite neutral
static limit (error `0`).  The exact
two-layer small-M WF switching chain has
35 composition states x2 signs (70 matrix),
row-sum/stationary residual <=8.9e-16, and lambda=0 disconnects the two
persistent-sign layers.  This nests molecular-origins Stages 6–7
(`alpha=0`, `gamma=g sigma(t)`) and biological Stage 6 (same bias pair with
optional q-spectrum mutation) without conflating switching with event-wise
orientation averaging.

## 3. Admissibility and finite-population boundary

The physical copying bound `|B[a,r]|<=1/2` guarantees `q(a,r) in [0,1]` and
`M_i(x)=x_i[1+2 sum_j B_ij x_j] >= x_i[1-sum_{j!=i}x_j] = x_i^2 >= 0`,
while `sum_i M_i=1` follows from antisymmetry. All 27 structured corners and
64 general six-contrast corners passed the simplex-grid check:
minimum event frequency `0`, maximum sum error
`0`; every tested |b|>1/2 was rejected.
Mutation matrices require non-negative off-diagonal rates, zero diagonal and
non-negative transition entries. At q=0 class mutation vanishes and p=0 and
p=1 are absorbing (non-unique class stationary measure); at q=1 same-class
mutation vanishes; at q=2/3 the spectrum is symmetric JC.  Twelve explicit
boundary cases (including q=0, 1e-9, 1e-7, class-target p_bg=0/1 at
delta=0/.178, q=0/delta=0, exact-grid roots p=0.995/T=0.0099625 and
p=0.0045/T=0.0167063, p_bg=1e-14/delta=.178 giving v_S=.5/T=.5021884626,
and p_bg=1e-14, gamma=1e-15, delta=.178 giving v_S=.9980432401 and
T=.0082680779) all return finite state with high-precision/analytic
within-coordinate solves, with non-uniqueness/undefined-coordinate flags
where appropriate. At exactly p_bg=0, delta=.178, within-S mutation is absent
and the table flags v_S_nonunique=True; its v_S=.5 is an arbitrary
representative, not a unique equilibrium. For q=1 with zero copying bias both
within coordinates are unique (u_W=v_S=.5) because symmetric incoming mutation
determines them. General directional mutation into G is solved on the
simplex boundary and returns fixation G with zero residual. Tiny copying bias
gamma=1e-15 is preserved (no absolute zero-bias shortcut): the directional
A/T->G, G->A/T, G<->C case gives T=.0052500128 rather than the mutation-only
.500998. The >300-state WF stationary fallback decomposes terminal SCCs and
solves them by GTH/arbitrary precision; M=11 neutral mean GC is .5 to <1e-14
and reducible chains are independent of state ordering (mean .5/.5/0/0).
Positive q=1e-10 with delta=.178 is interior (not an absorbing-class boundary);
NaN mutation rates, inadmissible B and negative M are rejected. Structured
solver dispatch now requires exact structural equality: unequal cross-class
biases 4e-13 in the six-contrast matrix go through the full high-precision
solver (p=.9976894465,T=.0078843347). High-census fast switching uses the normalized shifted-Jacobi
moment recurrence with adaptive convergence, giving Q=.49979991 at Nc=1e13,
U baseline, g=.178, lambda=1 (generator lower bound .49979895). Mutation-only
linear stationarity decomposes terminal classes (G→A,C→T gives p=0 with
mean .5/.5/0/0); q=1e-12 and q=1e-13 with delta=.178 preserve u_W=.5 and
remain interior. Negative M in diffusion_covariance/exponent helpers and
negative off-diagonal mutation rates are rejected. The A,G-over-T,C continuum
flags both within coordinates nonunique (and preserves both flags at its
endpoints; T spans .003285851–.501642249); class-target nesting is qualified:
delta=0 suffices for class-marginal agreement with the mutation-only background
regardless of alpha/gamma, while full four-base mutation-only equivalence
requires inactive within-class biases alpha=gamma=0; at p_bg=.4215
alpha=gamma=.05 gives T=.495363 vs .743838;
C→G 1e-18 fixation G keeps T=0 zero residual; U=0 ignores inactive copying in
class_stationary_nonunique. Multistability at b=(.178,0,.005,-.005,0,.014),
q=.005 is reported (multiple_stable_equilibria=True; T=.009648,.056021) and
honors x0; the C=0 boundary-face continuum flags u_W nonunique but not
class_stationary_nonunique (fixation T is the unique absorbing finite-population
state), reports zero strictly stable deterministic roots, and preserves exact
stationary x0 (t=.006 gives T=.015173288, residual <1e-18) with the same
u_W_nonunique flag as default; committed general_unequal_cross x0 keeps
n_stable_equilibria=1; fixation-G and structured q=0 W-only x0 states stay
at T=0 and .5; weak C→G 1e-20 from equal G/C returns fixation G, not T=.5; p_bg=1e-14
symmetric x0 for gamma=1e-15 returns T=.008268078; p_bg=0 x0 keeps
v_S_nonunique; slow 1e-19 within mutation is strictly stable (nstable=1,
flags false, T=.50163955); U=0 mutation-only fixation x0 stays T=0;
parity-reduced
Jacobi moment recurrence gives Q=.0169203394 at Nc=1e13,q=.99999905,g=.178,
lambda=1e4 (order 512). Weak gamma=.05/q=1e-10 x0 returns T=.011575708;
absorbing C-fixation x0 is preserved at T=0; p_bg=0,delta=0,alpha=.05 gives
u_W=.9961112 with only v_S_undefined. Absorbing W-only equilibrium
(0.5,0.5,0,0) at p_bg=0,gamma=.05 is preserved at T=.5; B=0 restricted-class
x0 (1,0,255,0)/256 stays T=.007782; conserved within-class v_S=.999
at p_bg=0 gives T=.006369; transient W->S mutation gives T=.49995/0.130068;
inaccessible C fixation A reaches G fixation T=0; cyclic copying x0 is not
reported converged (residual .176); q=1e-12 boundary init stays interior;
multistable x0=.018,.018,.482,.482 converges to T=.0096477; alpha=.3
transient W->S gives T=.49995; dynamically attained G/C=.999/.001 is retained
(T=.001998); q=1e-13 boundary init is interior; slow multistable x0 converges
to T=.00456078; slow alpha transient W->S (mu/200) gives T=.49995; repelling
near-boundary x0 reaches interior T=.00437933; symmetric six-contrast uniform
trajectory stays at p=.5/T=.5031717; very slow alpha transient (mu/200000)
gives T=.49995; repelling x0 at p=1e-14 reaches interior T=.00437933;
symmetry x0=(.1,.4,.1,.4) stays at p=.5/T=.5031717; directional slow W->S
mutation converges to p~1/G=C=.5/T=.5; directional mutation with 1000:1
G:C asymmetry gives T=.001996; near-symmetric x0=(.1+4e-12,.4,.1-4e-12,.4)
is not projected and reaches T=.0108655; gamma=.05 fixation C leaves G=0; symmetric
A↔G/T↔C continuum x0 follows dynamics to T=.005271; q=1e-10 boundary init
stays interior; q=0 gamma=delta=.178 from p=1e-13 reaches T=.003279; fixation A with W-only invariant support
returns p=0 (T=.5); restricted A↔G/T↔C linear x0 gives T=.007782; conserved
q=δ=0 class p=.997 gives T=.009255; uniform multistable x0 follows dynamics
to T=.009648; positive q=1e-6/4e-6 boundary cases remain interior (no
absorbing-boundary report or infeasible-x0 error);
double-root boundary gamma=.0005 is unique (no false v_S_nonunique); slow-rate mutation
x0 returns unique symmetric T=.500998; gamma=.05/q=1e-10 equilibrium passback
keeps boundary_class/u_W_undefined false; C1 continuum endpoints preserve both
u_W/v_S nonunique flags and C2 concerns v_S_nonunique. Directional G→A,C→A,T→A
mutation preserves the G/C continuum v_S_nonunique flag (u_W_nonunique remains
false; T spans .00328450–.50164090); weak 1e-14 within-class mutation stays
unique at .5. Fixation G from A,T,C→G
has no false nonunique flags; fixation G with alpha=0,gamma=-.0003,delta=.001
and C→A leakage returns G with zero residual (no stale .5 replacement); A↔G μ/T↔C μ/100 has distinct GC-frequency
stationary distributions (T=.134689 vs .001837 at Nc=1e8) and flags
class_stationary_nonunique=True, while equal rates remain False (updated μ/4 vs μ/100 check). λ=1e-17 flip
probability is positive (1e-17); switching TSV reports actual adaptive
moment-recurrence orders/methods (no fixed N=128). Fast high-census switching
uses normalized moment recurrence for q=.9 too (Q=.4993351336 at
Nc=1e13, g=.178, lambda=1; bound .49933161) with continuity from q=2/3.
Tiny-beta high-selection switching is positive (Q=1.8434839e-8 at Nc=1e9,
q=.99999999, lambda=1e-8). Directed slow-rate mutation gives symmetric
p=.5,T=.5009980; the G→A,C→T linear path flags boundary_class,
v_S_undefined and u_W_nonunique. Small-beta high-census dispatch uses the
same normalized moment recurrence, so q=.9999,Nc=1e10,lambda=1 gives
Q=.00183678 (bound .00379192) and Nc=3.17e9→3.18e9 changes continuously
(.00058370→.00058554). With U=0 inactive copying bias leaves T=.5 and flags
unchanged; q=0 unequal cross-class bias flags class_stationary_nonunique.
Negative Nc and mutation rate 1.5 are rejected by switching and exponent
helpers. All 19
admissibility probes (U outside [0,1] in drift, map, fixed-point, Q-generator,
class/q stationary exponents and zero-switching spectral path; JC mu=1.5,
q-spectrum mu=1.5, negative q, p_bg>1 and out-of-bound bias in map) raise
`ValueError`.

The exact discrete WF transition matrix at M=4 has 35 states, row-sum error
`2.22044604925e-16`, stationary residual
`5.55111512313e-17`, minimum transition probability
`1.23456790123e-10`, and neutral base-mean spread
`5.55111512313e-17`. At the scaled validation point,
expected stationary moments are p=0.505447411692, H=0.036806835754,
Q=0.018404050954, T=0.055210886708.

## 4. Nesting map and deterministic limit cases

| Model case | Bias family | Mutation | Class autonomous | Nested reference | Verification value |
|---|---|---|---|---|---|
| `neutral_jc` | structured 0,0,0 | JC | true | Stage2 neutral / Stage5 neutral | `reference_error_x`=0 |
| `ws_only_jc` | structured 0,0,delta | JC | true | Stage2/6 W/S-only (g=0); Stage5 alpha=gamma=0 | `reference_error_x`=0 |
| `within_S_jc` | structured 0,gamma,delta | JC | true | Stage2/6 permanent within-S g=gamma | `reference_error_x`=0 |
| `within_WS_jc` | structured alpha,gamma,delta | JC | true | molecular-origins Stage5 persistent within-class model | `reference_error_x`=0 |
| `stage6_q_2of3` | structured 0,gamma,delta | q-spectrum q=2/3 (=JC) | true | Stage2/6 symmetric mutation baseline | `reference_error_x`=0 |
| `stage6_q_general` | structured alpha=0,gamma,delta | q-spectrum q in [0,1] | true | Stage6 nested q mutation extension with alpha=0 | `class_drift_error`=6.20385459415e-25 |
| `class_target_mutation` | structured any | class-target p_bg | true | delta=0 suffices for class-marginal agreement with the Stage2 mutation-only background regardless of alpha/gamma; full four-base mutation-only equivalence requires inactive within-class biases alpha=gamma=0; at p_bg=.4215 alpha=gamma=.05 gives T=.495363 vs mutation-only .743838; p_bg=.5 gives JC | `class_drift_error`=4.13590306277e-25 |
| `general_six_bias` | general six contrasts | JC | false | strict generalization of Stage5 structured matrix | `drift_residual`=4.2765237669e-22 |
| `general_directed_mutation` | structured or general | arbitrary 4x4 R | false | strict generalization of JC/q/class-target mutation | `target_rate_rank`=3 |
| `switching_molecular_stage6_7` | structured 0,g*sigma(t),delta | JC | true | molecular-origins Stages 6-7 finite-rate telegraph switching | `spectral_vs_stage6_error`=8.24416923617e-13 |
| `switching_biological_stage6_q` | structured 0,g*sigma(t),delta | q-spectrum with alpha=0 | true | biological-plateau Stage 6 finite-rate switching q extension | `q_stage6_switching_error`=1.66904285531e-11 |

Deterministic equilibria (baseline `mu=4.608702686559481e-09`,
`U=7.87e-06`, `delta=0.178`):

| Case | p (GC) | u_W | v_S | H | Q | T | drift residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| `neutral_jc` | 0.5 | 0.5 | 0.5 | 0.5 | 0.25 | 0.75 | 0 |
| `ws_only_jc` | 0.998904566095 | 0.5 | 0.5 | 0.00218846785936 | 0.49890576607 | 0.50109423393 | 4.99823885135e-22 |
| `within_S_jc` | 0.998904566095 | 0.5 | 0.999450780447 | 0.00218846785936 | 0.00109603191461 | 0.00328449977397 | 4.40887266491e-22 |
| `within_WS_jc` | 0.998904566095 | 0.500076842176 | 0.999450780447 | 0.00218846785936 | 0.00109603191459 | 0.00328449977395 | 4.40887266491e-22 |
| `stage6_q_2of3_g` | 0.998904566095 | 0.5 | 0.998047530445 | 0.00218846785936 | 0.00388938099847 | 0.00607784885783 | 1.75362289861e-22 |
| `stage6_q_0.5_g` | 0.999178199082 | 0.5 | 0.997076961569 | 0.0016422511223 | 0.00581974963414 | 0.00746200075644 | 7.80031317638e-22 |
| `class_target_pbg0.5` | 0.998904566095 | 0.5 | 0.5 | 0.00218846785936 | 0.49890576607 | 0.50109423393 | 4.99823885135e-22 |
| `mutation_only_pbg0.4215` | 0.4215 | 0.5 | 0.5 | 0.4876755 | 0.25616225 | 0.74383775 | 2.06795153138e-25 |
| `class_target_copying` | 0.998732364923 | 0.500088936991 | 0.998352994782 | 0.0025320563568 | 0.00328105646502 | 0.00581311282182 | 3.97046694025e-22 |
| `general_unequal_cross` | 0.997971096401 | 0.599743762124 | 0.999449702963 | 0.00404957429932 | 0.00109750572524 | 0.00514708002456 | 4.2765237669e-22 |

All ten equilibria converged with maximum drift residual
`7.80031317638e-22`. Reference
comparisons to the molecular-origins Stage 5 deterministic fixed point are
below `1e-12` in both frequencies and T, including JC, W/S-only, within-S and
within-W+S cases and the Stage 6 q=2/3 reduction. The q=2/3 W/S + gamma=.05
case gives T=0.00607784885783, reproducing the Stage 7
permanent g=.05 high-census total; within-S gamma=.178 gives
T=0.00328449977397, reproducing the Stage 7 permanent g=.178
total. W/S-only gives T=0.50109423393.

Symmetry checks (`stage1_symmetry_checks.tsv`): A<->T flips alpha, G<->C flips
gamma, reverse complement flips both while preserving delta; max frequency
invariance error is
`9.43255890062e-18`.
Event-wise reverse-complement orientation averages alpha, gamma to zero and
recovers W/S-only exactly. Persistent opposite-sign sites retain within-site
T=0.00328449977395, whereas event-wise orientation gives
T=0.50109423393 and pooled-frequency diversity gives
T=0.50109423393.

## 5. Identifiability and degeneracies

State observables `(p,u_W,v_S)` are compared with aggregate equilibrium
observables `(p,H,Q,T)`. For structured copying:

| Regime | Rank (state) | Rank (aggregate) | Singular values (state) | Nullspace (aggregate) | T alpha/gamma leverage ratio |
|---|---:|---:|---|---|---:|
| `high_gc_structured_jc` | 3 | 2 | 0.0389728576245, 0.00621147507416, 0.00152098149237 | [-0, 1, -7.31681382149e-12] | 7.31679166072e-12 |
| `observed_gc_within_biases` | 3 | 2 | 625.326283773, 0.181644737938, 0.133113776679 | [0, -0.584978667557, 0.811048678257] | 1.38645855522 |
| `observed_gc_mutation_only` | 3 | 1 | 624.580241886, 370.450914523, 269.913674108 | [0, 0, 1]; [0, 1, 0] | — |
| `general_six_bias_observed_gc` | 3 | — | 458.337033829, 458.333515765, 312.278893936 | — | — |
| `general_target_rates_observed_gc` | 3 | — | 273004618.682, 198913477.573, 164729026.371 | — | — |

- In the high-GC calibrated-copying regime (`p≈0.9989`), `alpha` changes
  `T` only at relative leverage `7.31679166072e-12`
  of `gamma`; the aggregate Jacobian has rank 2 and its null vector is
  essentially pure `alpha` (`[-0.0, 1.0, -7.316813821489632e-12]`).
- At observed-GC occupancy with within-class biases (`p=0.4215`,
  `alpha=gamma=.05`, class-target mutation), the leverage ratio is
  `1.38645855522`; the aggregate null vector
  mixes alpha and gamma
  `[0.0, -0.584978667557406, 0.8110486782572066]`.
- At genuine zero copying bias (`alpha=gamma=delta=0`, p=.4215), the state
  Jacobian has rank 3 but aggregate `(p,H,Q,T)` has rank
  1 with nullity 2; both T alpha and T gamma sensitivities
  are zero to machine precision (`0`,
  `0`). This is the symmetry-protected
  A<->T/G<->C neutrality of the mutation-only neutral point, distinct from the
  within-bias regime.
- The general six-contrast copying matrix has state rank
  `3` with nullity `3` at zero base:
  at most three independent equilibrium state coordinates constrain six copying
  contrasts.
- Four general target-rate mutation parameters at B=0 have state rank
  `3` and one exact null direction
  `[0.5714994318847267, 0.5714994319037616, 0.4163993267843754, 0.41639932677975244]`: uniform
  scaling of all mutation rates leaves the deterministic equilibrium unchanged.
- W/S copying delta and mutation class bias p_bg are exactly degenerate at fixed
  class p: `dp_bg/ddelta|_p = -(3 U p (1-p))/(2 mu)`. At p=0.4215 this is
  `-624.580241886`; numerical Jacobian gives
  `-624.579343733` (absolute check error
  `0.000898152992249`). Aggregate composition alone therefore cannot
  identify delta without an independent mutation-asymmetry constraint.

### 5.1 Mixture constraints and aggregate observations

A deterministic focal-copying + neutral-background mixture with six parameters
`(delta, alpha, gamma, f, p_bg, s)` was differentiated analytically at
`f=0.4, p_bg=0.4215, s=0.5` (focal high-GC equilibrium).  Even with
component-separated aggregate observations, the Jacobian ranks are:

| Observables | Rank | Nullity (of 6) |
|---|---:|---:|
| `p_agg` only | 1 | 5 |
| `p_agg, T_agg` | 2 | 4 |
| `p_agg, H_agg, T_agg` | 3 | 3 |
| `p_agg, H_agg, Q_agg, T_agg` | 3 | 3 |

Thus available aggregate composition/diversity observations and unknown mixture
fraction/background composition/suppression cannot identify all four-base bias
and mutation contrasts; component-resolved or independent calibration is
required.

## 6. Validation and reproduction

- `analysis/four_base_plateau_stage1/analysis.py` writes all machine-readable
  tables and JSON; `validation.py` passes **158/158**
  independent checks; `checks.py` passes **21/21**
  headline assertions.
- Reproduce from repository root:
  `bash analysis/four_base_plateau_stage1/reproduce_all.sh`.
- Outputs: `stage1_model_spec.json`, `stage1_admissibility.tsv`,
  `stage1_mutation_nesting.tsv`, `stage1_limit_cases.tsv`,
  `stage1_nesting_map.tsv`, `stage1_class_autonomy.tsv`,
  `stage1_generator_checks.tsv`, `stage1_symmetry_checks.tsv`,
  `stage1_identifiability.tsv/.json`, `stage1_stationary_exponents.json`,
  `stage1_boundary_cases.tsv`, `stage1_switching_checks.tsv`,
  `stage1_mixture_identifiability.tsv`, `stage1_validation.tsv/.json`,
  `stage1_checks.json`, `stage1_source_manifest.json`, `stage1_evidence.json`.

## 6.1 Interpretation limits retained

At `p_bg=0` with class-target mutation, the interior deterministic roots
(for example p=.995/T=.0099625 and p=.0045/T=.0167063) are deterministic ODE
fixed points under strong W/S copying balance, **not** evidence of an ergodic
interior finite-population stationary class.  The class boundary p=0 remains
absorbing when no mutation target enters S; finite-population stationary
analysis must keep boundary mass and must not equate a deterministic interior
root with a finite-population interior stationary mean.

The conditional-slice coupling-transfer envelope inherited from Stage 2/5
(`3e-6` T allowance and `1e-6`/dex slope allowance) remains an uncalibrated
assumption throughout Stage 1 and subsequent feasibility work; Stage 1 neither
calibrates nor removes it.  Full 4,002-point finite-population reclassification
and empirical calibration remain deferred to later stages.

## 7. What Stage 1 establishes and what remains

Established: an executable unified four-base model specification that nests
symmetric JC, W/S-only, Stage 5/6 within-class bias (including both alpha and
gamma), Stage 6 q-spectrum mutation, and class-target mutation; exact
admissibility bounds; exact class/within-coordinate drift and Q-generator
identities; an exact small-M Wright-Fisher generator; and quantified
identifiability limits.

Not established in Stage 1: finite-population plateau classifications across
the full 4,002-point census grid for the general four-base model, empirical
parameter calibration, biological validation, or a claim that additional A/T
bias or asymmetric mutation resolves Lewontin's paradox. Those are the tasks of
subsequent stages; historical Stage 1–6 and molecular-origins results remain
unchanged and serve as nested controls.
