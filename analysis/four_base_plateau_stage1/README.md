# Four-base plateau Stage 1

Stage 1 of dialectic run `d-20270101T193035-3ff8dd96` (goal `myde13vv-uhpgtu`).
It defines the unified four-base copying/mutation/bias model, proves and checks
its exact reductions and finite-population generator, and quantifies parameter
identifiability. See `docs/four-base-plateau-stage1.md` for the full report.

## Key results

- Basis A,T,G,C (W={A,T}, S={G,C}); antisymmetric copying matrix B with
  q(a,r)=1/2+B[a,r], |B|<=1/2; structured `(delta, alpha, gamma)` and general
  six-contrast forms; mutation rate matrix R separated from copying.
- Exact nesting: symmetric JC, Stage 5/6 within-S (gamma) and within-W+S
  (alpha,gamma), Stage 6 q-spectrum (q=2/3=JC), Stage 2/6 class-target
  background p_bg; Stage 5 deterministic fixed-point errors <1e-12.
  The target-rate identifiability regime uses class-biased target rates at
  p_bg=.4215 (not uniform p=.5).
- Exact generator identities for Q, class zero-flux densities, and exact M=4
  Wright-Fisher stationary validation (35 states; residual 5.55111512313e-17).
- Admissibility: 91 checked corners (27 structured + 64 general); minimum
  event frequency 0, max sum error
  0; |b|>1/2 rejected.
- Identifiability: aggregate observables rank 2 vs state rank 3 at high GC and
  observed-GC within-bias regimes; high-GC alpha/gamma leverage ratio
  7.31679166072e-12 vs observed-GC within-bias
  1.38645855522; genuine mutation-only zero-bias
  point has aggregate rank 1 (nullity 2) with zero
  alpha/gamma T sensitivity; six-bias nullity 3;
  target-rate mutation scale nullity 1; delta/p_bg degeneracy
  `dp_bg/ddelta = -624.580241886` at p=0.4215.
- Directed mutation with B=0 is solved in 100-digit precision; the auditor nearly reducible matrix returns p=0.1, T=0.3276 (not uniform). Boundary roots include exact-grid/adjacent stable p=0.995 and p=0.0045; 19 admissibility probes rejected.
- Finite-rate switching nests molecular-origins Stages 6–7 and biological Stage 6 (normalized Jacobi moment recurrence with adaptive convergence; public method/N metadata actual): spectral vs Stage 6 error 8.24416923617e-13, q at Nc1e8 error 1.66904285531e-11, independent logit-grid FVM high-Nc (1e11/1e13) agreement 4.80443144713e-07, static Stage 5 error 4.33680868994e-19, fast neutral error 5.93942835886e-09; equal-sign static, small-beta nonnegative, g=0 neutral and U=0 limits verified; exact 70-state two-layer WF chain validated.
- Implicit-differentiation high-GC alpha/gamma leverage ratio 7.31679166072e-12; mixture Jacobian nullities: p-only 5, p+T 4, p+H+T 3.
- Boundary degeneracy: at p_bg=0/delta=.178 within-S mutation is zero and v_S_nonunique=True; v=.5 is an arbitrary representative. At p_bg=1e-14/delta=.178 symmetry gives v_S=.5,T=.5021884626.
- Validation 110/110; checks 21/21. All JSON strict. No historical files or manuscripts were modified. Conditional-slice coupling transfer remains an explicit uncalibrated assumption; deterministic p_bg=0 interior roots are not finite-population stationary classes.

Reproduce:
```bash
bash analysis/four_base_plateau_stage1/reproduce_all.sh
```
