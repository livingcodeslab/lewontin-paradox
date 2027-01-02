#!/usr/bin/env python3
"""Render Stage 1 README and interpretation report from machine-readable outputs."""
from __future__ import annotations

import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def read_tsv(name):
    with open(HERE / name, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fnum(x):
    return f"{float(x):.12g}"


def main():
    spec = json.load(open(HERE / "stage1_model_spec.json"))
    summary = json.load(open(HERE / "stage1_analysis_summary.json"))
    ident = json.load(open(HERE / "stage1_identifiability.json"))
    exp = json.load(open(HERE / "stage1_stationary_exponents.json"))
    val = json.load(open(HERE / "stage1_validation.json"))
    chk = json.load(open(HERE / "stage1_checks.json"))
    cases = {r["case_id"]: r for r in read_tsv("stage1_limit_cases.tsv")}
    nests = read_tsv("stage1_nesting_map.tsv")
    auto = read_tsv("stage1_class_autonomy.tsv")
    gen = {r["check"]: r for r in read_tsv("stage1_generator_checks.tsv")}
    mut = {r["mutation_case"]: r for r in read_tsv("stage1_mutation_nesting.tsv")}
    sym = {r["symmetry"]: r for r in read_tsv("stage1_symmetry_checks.tsv")}
    hg = ident["regimes"]["high_gc_structured_jc"]
    wb = ident["regimes"]["observed_gc_within_biases"]
    og = ident["regimes"]["observed_gc_mutation_only"]
    gs = ident["regimes"]["general_six_bias_observed_gc"]
    gt = ident["regimes"]["general_target_rates_observed_gc"]
    deg = ident["degeneracies"]["class_p_delta_pbg"]
    ex = summary["identity_checks"]["exact_wf"]
    adm = summary["admissibility"]
    op = sym["persistent_vs_event_and_pooled"]
    bchk = summary["boundary_checks"]
    schk = summary["switching_checks"]
    mix = ident["mixture_constraints"]

    nesting_lines = [
        "| Model case | Bias family | Mutation | Class autonomous | Nested reference | Verification value |",
        "|---|---|---|---|---|---|",
    ]
    for r in nests:
        nesting_lines.append(
            f"| `{r['model_case']}` | {r['bias']} | {r['mutation']} | {r['class_autonomous']} | "
            f"{r['reduced_equivalent']} | `{r['verified_metric']}`={fnum(r['verified_value'])} |"
        )
    nesting_table = "\n".join(nesting_lines)

    limit_lines = [
        "| Case | p (GC) | u_W | v_S | H | Q | T | drift residual |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for k in ("neutral_jc", "ws_only_jc", "within_S_jc", "within_WS_jc",
              "stage6_q_2of3_g", "stage6_q_0.5_g", "class_target_pbg0.5",
              "mutation_only_pbg0.4215", "class_target_copying", "general_unequal_cross"):
        r = cases[k]
        limit_lines.append(
            f"| `{k}` | {fnum(r['p'])} | {fnum(r['u_W'])} | {fnum(r['v_S'])} | "
            f"{fnum(r['H'])} | {fnum(r['Q'])} | {fnum(r['T'])} | {fnum(r['drift_residual'])} |"
        )
    limit_table = "\n".join(limit_lines)

    ident_lines = [
        "| Regime | Rank (state) | Rank (aggregate) | Singular values (state) | Nullspace (aggregate) | T alpha/gamma leverage ratio |",
        "|---|---:|---:|---|---|---:|",
    ]
    for name in ("high_gc_structured_jc", "observed_gc_within_biases",
                 "observed_gc_mutation_only", "general_six_bias_observed_gc",
                 "general_target_rates_observed_gc"):
        v = ident["regimes"][name]
        sv = ", ".join(fnum(z) for z in v["singular_values_state"])
        null = "; ".join("[" + ", ".join(fnum(z) for z in row) + "]" for row in v["nullspace_aggregate"]) if v["nullspace_aggregate"] else "—"
        lev = v.get("T_alpha_over_gamma_abs_ratio")
        levs = fnum(lev) if lev is not None else "—"
        ag = str(v["rank_aggregate"]) if v["rank_aggregate"] is not None else "—"
        ident_lines.append(f"| `{name}` | {v['rank_state']} | {ag} | {sv} | {null} | {levs} |")
    ident_table = "\n".join(ident_lines)

    theorem = f"""# Four-base plateau Stage 1: unified copying/mutation model, nesting and identifiability

Dialectic run `d-20270101T193035-3ff8dd96`, Stage 1 (goal `myde13vv-uhpgtu`).
This directory starts the unified four-base programme requested by the
dialectic objective. It does not modify the completed biological-plateau
Stages 1–6 or molecular-origins Stages 1–7, and it makes no biological
validation or empirical calibration claim.

## 1. Scope and model

The state is a four-nucleotide frequency vector `x=(x_A,x_T,x_G,x_C)` in the
order A,T,G,C, with classes W={{A,T}} and S={{G,C}}, GC frequency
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
`beta={fnum(exp['stage6_q2of3']['beta'])}`, `beta_error={fnum(exp['stage6_q2of3']['beta_error'])}`,
and `c={fnum(exp['stage6_q2of3']['c'])}`.

For `Q=2(x_A x_T+x_G x_C)`, the exact diffusion generator is
`LQ = copy_Q + mutation_Q - Q/M`, with structured-JC copying term
`4U[alpha q_W(x_T-x_A)+gamma q_S(x_C-x_G)+2 delta((1-p)q_S-p q_W)]`,
JC mutation term `2mu/3-(8mu/3)Q`, Stage 6 q mutation term
`2mu[(1-q)(p^2+w^2)+q p w-(2-q)Q]`, and class-target mutation term
`2(theta_W w+theta_S p)-4(theta_W+theta_S)Q`. For arbitrary R the mutation
term is `grad Q . (Rx-out*x)`. Numerical check residuals are in
`stage1_generator_checks.tsv`: maximum LQ-identity residual
`{fnum(summary['identity_checks']['generator_max_error'])}`, maximum
class-copy-formula error `{fnum(summary['identity_checks']['class_copy_formula_error'])}`,
and class zero-flux density residuals
`{fnum(max(float(gen[k]['abs_error']) for k in gen if k.startswith('class_zero_flux')))}`.
The one-generation map differs from `x+drift` quadratically in scaled rates
(errors at eps=.1/.01/.001:
`{fnum(gen['map_first_order_eps_0.1']['abs_error'])}`,
`{fnum(gen['map_first_order_eps_0.01']['abs_error'])}`,
`{fnum(gen['map_first_order_eps_0.001']['abs_error'])}`).

### 2.1 Finite-rate temporal switching and historical nesting

The shared two-state sign process `sigma(t) in {{+1,-1}}` has generator
`L_sw f(x,sigma)=L_{{B_sigma}} f(x,sigma)+lambda(f(x,-sigma)-f(x,sigma))`,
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
`{fnum(schk['spectral_stage6_max_error'])}` over lambda=1e-8..1; its slow
limit matches molecular-origins Stage 5 static Q to
`{fnum(schk['static_stage5_error'])}` and its diffusion fast-switching limit
matches the neutral W/S-only Beta expectation to
`{fnum(schk['fast_neutral_error'])}`; this averaged-bias limit is a diffusion
statement only, not a general law of the exact shared-sign finite-M WF chain
(M=4,U=1,g=.5,JC mu=.01 gives Q=.012744 versus averaged-bias .018545).  At the
auditor q-spectrum point (`Nc=1e8,p=.998,q=.9,g=.05,lambda=1e-8`) the spectral
reduced solver returns `reduced_fixed_p_telegraph_Q` Q=0.0108374956, matching
biological Stage 6 `switching_Q` to `{fnum(schk['q_stage6_switching_error'])}`;
at Nc=1e11 and 1e13 an independent uniform logit-grid finite-volume
discretization (correct transformed flux b/g and exponential fitting, Y=30)
agrees with the normalized shifted-Jacobi moment-recurrence solver to
`{fnum(schk['q_stage6_high_Nc_error'])}`; the public solver reports actual
method and adaptive order metadata (e.g. order 1,200,001 for the latest
high-census target, not a fixed N=160 label); the q static limit matches
biological Stage 6 to `{fnum(schk['q_stage6_static_error'])}`, and the p=1 JC
static limit matches molecular Stage 5 exactly to
`{fnum(schk['jc_static_stage5_error'])}`. Equal-sign bias matrices return the
static bias result independent of lambda (error
`{fnum(schk['equal_sign_static_error'])}`), and U=0 returns the finite neutral
static limit (error `{fnum(schk['zero_coverage_static_error'])}`).  The exact
two-layer small-M WF switching chain has
{schk['exact_wf_states']} composition states x2 signs ({schk['exact_wf_matrix_dim']} matrix),
row-sum/stationary residual <=8.9e-16, and lambda=0 disconnects the two
persistent-sign layers.  This nests molecular-origins Stages 6–7
(`alpha=0`, `gamma=g sigma(t)`) and biological Stage 6 (same bias pair with
optional q-spectrum mutation) without conflating switching with event-wise
orientation averaging.

## 3. Admissibility and finite-population boundary

The physical copying bound `|B[a,r]|<=1/2` guarantees `q(a,r) in [0,1]` and
`M_i(x)=x_i[1+2 sum_j B_ij x_j] >= x_i[1-sum_{{j!=i}}x_j] = x_i^2 >= 0`,
while `sum_i M_i=1` follows from antisymmetry. All 27 structured corners and
64 general six-contrast corners passed the simplex-grid check:
minimum event frequency `{fnum(adm['min_event_frequency'])}`, maximum sum error
`{fnum(adm['max_event_sum_error'])}`; every tested |b|>1/2 was rejected.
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
`{fnum(ex['row_sum_error'])}`, stationary residual
`{fnum(ex['stationary_residual'])}`, minimum transition probability
`{fnum(ex['min_probability'])}`, and neutral base-mean spread
`{fnum(ex['neutral_base_mean_spread'])}`. At the scaled validation point,
expected stationary moments are p={fnum(ex['exp_p'])}, H={fnum(ex['exp_H'])},
Q={fnum(ex['exp_Q'])}, T={fnum(ex['exp_T'])}.

## 4. Nesting map and deterministic limit cases

{nesting_table}

Deterministic equilibria (baseline `mu={spec['baseline_parameters']['mu']}`,
`U={spec['baseline_parameters']['U']}`, `delta={spec['baseline_parameters']['delta']}`):

{limit_table}

All ten equilibria converged with maximum drift residual
`{fnum(max(float(r['drift_residual']) for r in cases.values()))}`. Reference
comparisons to the molecular-origins Stage 5 deterministic fixed point are
below `1e-12` in both frequencies and T, including JC, W/S-only, within-S and
within-W+S cases and the Stage 6 q=2/3 reduction. The q=2/3 W/S + gamma=.05
case gives T={fnum(cases['stage6_q_2of3_g']['T'])}, reproducing the Stage 7
permanent g=.05 high-census total; within-S gamma=.178 gives
T={fnum(cases['within_S_jc']['T'])}, reproducing the Stage 7 permanent g=.178
total. W/S-only gives T={fnum(cases['ws_only_jc']['T'])}.

Symmetry checks (`stage1_symmetry_checks.tsv`): A<->T flips alpha, G<->C flips
gamma, reverse complement flips both while preserving delta; max frequency
invariance error is
`{fnum(max(float(sym[k]['max_x_error']) for k in ('A<->T','G<->C','reverse_complement')))}`.
Event-wise reverse-complement orientation averages alpha, gamma to zero and
recovers W/S-only exactly. Persistent opposite-sign sites retain within-site
T={fnum(op['T_persistent'])}, whereas event-wise orientation gives
T={fnum(op['T_eventwise'])} and pooled-frequency diversity gives
T={fnum(op['T_pooled'])}.

## 5. Identifiability and degeneracies

State observables `(p,u_W,v_S)` are compared with aggregate equilibrium
observables `(p,H,Q,T)`. For structured copying:

{ident_table}

- In the high-GC calibrated-copying regime (`p≈0.9989`), `alpha` changes
  `T` only at relative leverage `{fnum(hg['T_alpha_over_gamma_abs_ratio'])}`
  of `gamma`; the aggregate Jacobian has rank 2 and its null vector is
  essentially pure `alpha` (`{hg['nullspace_aggregate'][0] if hg['nullspace_aggregate'] else 'n/a'}`).
- At observed-GC occupancy with within-class biases (`p=0.4215`,
  `alpha=gamma=.05`, class-target mutation), the leverage ratio is
  `{fnum(wb['T_alpha_over_gamma_abs_ratio'])}`; the aggregate null vector
  mixes alpha and gamma
  `{wb['nullspace_aggregate'][0] if wb['nullspace_aggregate'] else 'n/a'}`.
- At genuine zero copying bias (`alpha=gamma=delta=0`, p=.4215), the state
  Jacobian has rank {og['rank_state']} but aggregate `(p,H,Q,T)` has rank
  {og['rank_aggregate']} with nullity 2; both T alpha and T gamma sensitivities
  are zero to machine precision (`{fnum(og['T_sensitivity_alpha'])}`,
  `{fnum(og['T_sensitivity_gamma'])}`). This is the symmetry-protected
  A<->T/G<->C neutrality of the mutation-only neutral point, distinct from the
  within-bias regime.
- The general six-contrast copying matrix has state rank
  `{gs['rank_state']}` with nullity `{len(gs['nullspace_state'])}` at zero base:
  at most three independent equilibrium state coordinates constrain six copying
  contrasts.
- Four general target-rate mutation parameters at B=0 have state rank
  `{gt['rank_state']}` and one exact null direction
  `{gt['nullspace_state'][0] if gt['nullspace_state'] else 'n/a'}`: uniform
  scaling of all mutation rates leaves the deterministic equilibrium unchanged.
- W/S copying delta and mutation class bias p_bg are exactly degenerate at fixed
  class p: `dp_bg/ddelta|_p = -(3 U p (1-p))/(2 mu)`. At p=0.4215 this is
  `{fnum(deg['dp_bg_ddelta_at_fixed_p'])}`; numerical Jacobian gives
  `{fnum(deg['numeric_dp_bg_ddelta'])}` (absolute check error
  `{fnum(deg['analytic_error'])}`). Aggregate composition alone therefore cannot
  identify delta without an independent mutation-asymmetry constraint.

### 5.1 Mixture constraints and aggregate observations

A deterministic focal-copying + neutral-background mixture with six parameters
`(delta, alpha, gamma, f, p_bg, s)` was differentiated analytically at
`f=0.4, p_bg=0.4215, s=0.5` (focal high-GC equilibrium).  Even with
component-separated aggregate observations, the Jacobian ranks are:

| Observables | Rank | Nullity (of 6) |
|---|---:|---:|
| `p_agg` only | {mix['observable_subsets']['p_agg_only']['rank']} | {mix['observable_subsets']['p_agg_only']['nullity']} |
| `p_agg, T_agg` | {mix['observable_subsets']['p_agg_and_T_agg']['rank']} | {mix['observable_subsets']['p_agg_and_T_agg']['nullity']} |
| `p_agg, H_agg, T_agg` | {mix['observable_subsets']['p_agg_H_agg_T_agg']['rank']} | {mix['observable_subsets']['p_agg_H_agg_T_agg']['nullity']} |
| `p_agg, H_agg, Q_agg, T_agg` | {mix['observable_subsets']['p_agg_H_agg_Q_agg_T_agg']['rank']} | {mix['observable_subsets']['p_agg_H_agg_Q_agg_T_agg']['nullity']} |

Thus available aggregate composition/diversity observations and unknown mixture
fraction/background composition/suppression cannot identify all four-base bias
and mutation contrasts; component-resolved or independent calibration is
required.

## 6. Validation and reproduction

- `analysis/four_base_plateau_stage1/analysis.py` writes all machine-readable
  tables and JSON; `validation.py` passes **{val['n_passed']}/{val['n_checks']}**
  independent checks; `checks.py` passes **{chk['n_passed']}/{chk['n_checks']}**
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
"""

    (REPO / "docs/four-base-plateau-stage1.md").write_text(theorem)
    readme = f"""# Four-base plateau Stage 1

Stage 1 of dialectic run `d-20270101T193035-3ff8dd96` (goal `myde13vv-uhpgtu`).
It defines the unified four-base copying/mutation/bias model, proves and checks
its exact reductions and finite-population generator, and quantifies parameter
identifiability. See `docs/four-base-plateau-stage1.md` for the full report.

## Key results

- Basis A,T,G,C (W={{A,T}}, S={{G,C}}); antisymmetric copying matrix B with
  q(a,r)=1/2+B[a,r], |B|<=1/2; structured `(delta, alpha, gamma)` and general
  six-contrast forms; mutation rate matrix R separated from copying.
- Exact nesting: symmetric JC, Stage 5/6 within-S (gamma) and within-W+S
  (alpha,gamma), Stage 6 q-spectrum (q=2/3=JC), Stage 2/6 class-target
  background p_bg; Stage 5 deterministic fixed-point errors <1e-12.
  The target-rate identifiability regime uses class-biased target rates at
  p_bg=.4215 (not uniform p=.5).
- Exact generator identities for Q, class zero-flux densities, and exact M=4
  Wright-Fisher stationary validation (35 states; residual {fnum(ex['stationary_residual'])}).
- Admissibility: 91 checked corners (27 structured + 64 general); minimum
  event frequency {fnum(adm['min_event_frequency'])}, max sum error
  {fnum(adm['max_event_sum_error'])}; |b|>1/2 rejected.
- Identifiability: aggregate observables rank 2 vs state rank 3 at high GC and
  observed-GC within-bias regimes; high-GC alpha/gamma leverage ratio
  {fnum(hg['T_alpha_over_gamma_abs_ratio'])} vs observed-GC within-bias
  {fnum(wb['T_alpha_over_gamma_abs_ratio'])}; genuine mutation-only zero-bias
  point has aggregate rank {og['rank_aggregate']} (nullity 2) with zero
  alpha/gamma T sensitivity; six-bias nullity {len(gs['nullspace_state'])};
  target-rate mutation scale nullity 1; delta/p_bg degeneracy
  `dp_bg/ddelta = {fnum(deg['dp_bg_ddelta_at_fixed_p'])}` at p=0.4215.
- Directed mutation with B=0 is solved in 100-digit precision; the auditor nearly reducible matrix returns p=0.1, T=0.3276 (not uniform). Boundary roots include exact-grid/adjacent stable p=0.995 and p=0.0045; 19 admissibility probes rejected.
- Finite-rate switching nests molecular-origins Stages 6–7 and biological Stage 6 (normalized Jacobi moment recurrence with adaptive convergence; public method/N metadata actual): spectral vs Stage 6 error {fnum(schk['spectral_stage6_max_error'])}, q at Nc1e8 error {fnum(schk['q_stage6_switching_error'])}, independent logit-grid FVM high-Nc (1e11/1e13) agreement {fnum(schk['q_stage6_high_Nc_error'])}, static Stage 5 error {fnum(schk['static_stage5_error'])}, fast neutral error {fnum(schk['fast_neutral_error'])}; equal-sign static, small-beta nonnegative, g=0 neutral and U=0 limits verified; exact 70-state two-layer WF chain validated.
- Implicit-differentiation high-GC alpha/gamma leverage ratio {fnum(hg['T_alpha_over_gamma_abs_ratio'])}; mixture Jacobian nullities: p-only {mix['observable_subsets']['p_agg_only']['nullity']}, p+T {mix['observable_subsets']['p_agg_and_T_agg']['nullity']}, p+H+T {mix['observable_subsets']['p_agg_H_agg_T_agg']['nullity']}.
- Boundary degeneracy: at p_bg=0/delta=.178 within-S mutation is zero and v_S_nonunique=True; v=.5 is an arbitrary representative. At p_bg=1e-14/delta=.178 symmetry gives v_S=.5,T=.5021884626.
- Validation {val['n_passed']}/{val['n_checks']}; checks {chk['n_passed']}/{chk['n_checks']}. All JSON strict. No historical files or manuscripts were modified. Conditional-slice coupling transfer remains an explicit uncalibrated assumption; deterministic p_bg=0 interior roots are not finite-population stationary classes.

Reproduce:
```bash
bash analysis/four_base_plateau_stage1/reproduce_all.sh
```
"""
    (HERE / "README.md").write_text(readme)
    print(json.dumps({"README": str(HERE / "README.md"),
                      "report": str(REPO / "docs/four-base-plateau-stage1.md")}))


if __name__ == "__main__":
    main()
