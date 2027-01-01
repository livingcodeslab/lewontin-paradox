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
- Exact generator identities for Q, class zero-flux densities, and exact M=4
  Wright-Fisher stationary validation (35 states; residual 8.32667268469e-17).
- Admissibility: 91 checked corners (27 structured + 64 general); minimum
  event frequency 0, max sum error
  0; |b|>1/2 rejected.
- Identifiability: aggregate observables rank 2 vs state rank 3; high-GC
  alpha/gamma leverage ratio 2.23918156625e-11 vs
  observed-GC 1.38645857415; six-bias nullity
  3; target-rate mutation scale nullity 1;
  delta/p_bg degeneracy `dp_bg/ddelta = -624.580241886`
  at p=0.4215.
- Validation 47/47; checks
  17/17. No historical files or manuscripts were
  modified.

Reproduce:
```bash
bash analysis/four_base_plateau_stage1/reproduce_all.sh
```
