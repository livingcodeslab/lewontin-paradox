## Verdict: REVISE

### Blocking defect

**B1. `analysis/molecular_origins_stage7/full2d_validation.py` crashes as a script, so `reproduce_all.sh` fails at its first step.** The module imports `os` only as `_os` (`import importlib.util as _ilu, os as _os`) and never binds the bare name `os`, but its final `__main__` block calls

```python
pd.DataFrame(rows).to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stage7_full2d_validation.tsv"), ...)
```

Running `python3 full2d_validation.py` (the first command in `reproduce_all.sh` under `set -euo pipefail`) executes both `__main__` blocks, spends the full mpmath 2D-solve time in `validate_points()`, then raises `NameError: name 'os' is not defined` before writing the TSV. Consequences:

- The committed `stage7_full2d_validation.tsv` — the sole empirical basis for the 3.0e-6 coupling envelope that gates every switching-row classification and the entire "high-census sign unresolved" result — **cannot be regenerated from the committed script**.
- `README.md` ("The full run takes several minutes on 24 workers (deterministic...)") and the clean-checkout reproduction claim are false as committed; `validation.py` and `checks.py` then also fail or run against stale inputs (validation.py reads the full2d TSV for the envelope check).

This is a one-line fix (`import os`), but it is blocking because the audit criterion is reproduction consistency and the artifact chain for the headline error budget is currently broken. The fix must be verified by actually running `reproduce_all.sh` end-to-end (or at minimum `full2d_validation.py` → `validation.py` → `checks.py`) and confirming the regenerated TSV reproduces `conditional_minus_full` = 2.196e-6 / 1.722e-6 within the stated precision.

### Non-blocking notes

1. **Coupling-envelope transferability.** The 2D full-joint validation was run only for `sw_g0.05_half` at Nc=1e8 and 1e9. The constant 3.0e-6 T-envelope and 1e-6/dex slope budget are charged unchanged to `sw_g0.178_*` and both full-root scenarios without any direct 2D evidence. I checked robustness: controlled-sign corrections are ≥1e-6-scale only below Nc≈10.0–10.5 where they are ~1e-4 (≫3e-6), T-classification margins are ~6e-3, and the unresolved-at-high-census conclusion is insensitive to envelope errors of a few e-6. So no current claim flips, but the doc should state explicitly that the envelope's transfer across g and λ is an assumption, and it belongs in "what remains unresolved".
2. **Doc/TSV mismatch on root budget.** `docs/molecular-origins-stage7.md` says root uncertainty is "at most ~1e-9 in T near the cap", but `stage7_scenarios.tsv` reports `root_max = 4.21e-9` for `sw_g0.178_full` (and 2.31e-9 for `sw_g0.178_half`). Update the doc number.
3. **Doc/evidence mismatch on Lean build.** The doc says "979 jobs"; `lean_build_evidence.json` and the findings file say 2127 jobs completed. Reconcile.
4. **Truncation charged as 0 for spectral rows.** For Nc≤1e9.5 switching rows, `trunc_err=0` for the converged N=160 Jacobi solve. The independent FV cross-check (`reduced_p1_jacobi_vs_fv`, 1.57e-7 difference with 7.5e-8 FV truncation) suggests a residual ~1e-7-scale solver disagreement that is not charged on those rows. It is subsumed by the 3e-6 coupling envelope for switching rows (and exact controls carry exact static solves), so no result changes, but a sentence justifying trunc=0 via the N=160/256/320 convergence evidence rather than "0 by method" would be more honest.
5. **`full2d_validation.py` hygiene.** The obfuscated dead expression `p=1.0-if0 if False else 1.0-y/c_p` works only by accident of Python conditional-expression precedence and should be rewritten; the first `__main__` block runs an extra debug 2D solve (pN=6, vN=40) that wastes runtime in reproduction and should be removed or guarded.
6. **M=4 chain validation parameterization.** `validation.py` builds the exact four-allele chains with μ=0.05, u=0.50 — not the calibrated rates. It is a valid check of the switching event-map semantics and stationarity machinery, but the doc's "exact M=4 chains" bullet could mislead a reader into thinking it validates the calibrated regime; state that it is a semantics-level check at inflated rates.
7. **`fast_switching_limit_monotone` row.** The recorded `error` is `|vals[-1]−vals[−2]|` (a last-gap magnitude), not a check of monotonicity itself; monotonicity is only implicit in the value list. Trivial, but the check name promises more than the assertion verifies.

### Positive findings (no defect)

- The autonomous W/S reduction, exact p-marginal quadrature (4 vs 12 nodes <1e-16, exact H <1e-15, asserted in `checks.py` at five Nc values including 1e13), and the explicit refusal of a fixed-p substitution are all correctly implemented and consistent with the Lean `p_mixture_le_cap` lemma.
- The conditional-slice approximation is honestly labeled throughout (design JSON `approximation_warning`, doc, README), and the conditional-slice vs full-joint distinction is maintained; the regular large-census expansion failure is explained on plausible grounds (endpoint singularities with γ=λ/A plus M^{-1/2} boundary layers) rather than hand-waved.
- Root-uncertainty propagation (n=128/256/512 half-range × |dT/dlogλ|) is implemented as described and its constants are pinned in `checks.py` to 1e-18.
- Classification logic is exactly as claimed: supported requires full-interval dense containment, excluded requires controlled (error-inclusive) violation, everything else unresolved with quantified remaining precision (30–300× envelope reduction for sign; 1e-6/dex → 1e-8/dex for β). No above-limit overclaim: high-census positive corrections (~3e-9–5e-8 in the TSV) are correctly marked `unresolved` inside the 3e-6 envelope. Spans, endpoint statuses, and Stage-6 change labels in `stage7_scenarios.tsv` match the doc table exactly.
- `checks.py` assertions are substantive (exact root values, per-scenario statuses, `beta_lo>0.1` at Nc=1e8 for both full-root scenarios, span equalities, 6% linear-response agreement at x=10, error-budget constants), not vacuous.
- Lean scope is honestly limited to algebra/convexity/interval lemmas; the fresh non-cached build timeout is documented transparently rather than hidden.
- Figures (`plot_stage7.R`) use the same TSV columns, scenario palette/labels, cap line 0.01643, and error ribbons including the coupling envelope — consistent with the tables.

Fix B1 (the `os` import plus a verified end-to-end `reproduce_all.sh` run regenerating `stage7_full2d_validation.tsv`), and address the doc mismatches (notes 2–3) in the same pass; the rest are at the authors' discretion.
