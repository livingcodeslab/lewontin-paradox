## Verdict: APPROVE

### B1 (blocking defect from Round 1) — FIXED
- `analysis/molecular_origins_stage7/full2d_validation.py` now has a bare `import os` (line 5), used correctly in the `__main__` block (`os.path.join`, `os.path.dirname`, `os.path.abspath`). No debug scaffolding remains; the file is clean end-to-end (mpmath block-tridiagonal 2D solve → `validate_points` → `pd.DataFrame(...).to_csv`).
- `stage7_full2d_validation.tsv` regenerated consistently: `conditional_minus_full` = 2.1963093299e-6 (Nc=1e8) and 1.72187737532e-6 (Nc=1e9), matching `stage7_validation_summary.json` (`full_joint_max_abs_diff` 2.1963093299e-6) and `stage7_validation.tsv`. Both are inside the 3.0e-6 envelope asserted in `validation.py` and `checks.py`.
- `reproduce_all.sh` syntax and command sequence are correct: `set -euo pipefail`, repo-root `cd`, `PYTHONPATH` export (also needed for `import model as s7` inside `validate_points`), and the order full2d → run → validation → checks → Rscript is dependency-consistent (validation.py reads the full2d TSV; checks.py reads all artifacts). The `import model` in `validate_points` also resolves via script-dir sys.path insertion, so the script works standalone as well as under the shell driver.

### Notes 2–7 — all addressed
- **Root budget 4.21e-9**: documented in `docs/molecular-origins-stage7.md` ("at most 4.21e-9 in T for sw_g0.178_full") and realized in `stage7_scenarios.tsv` (`root_max` 4.2103e-9 for sw_g0.178_full). ✓
- **Lean 2127 jobs**: `analysis/molecular_origins_stage7/lean_build_evidence.json` records `jobs_completed: 2127`, exit 0, sha256-tracked logs, "no sorry/admit", plus the documented non-cached fresh-build timeout (non-blocking, correctly framed). The Lean file's five theorems match the doc claims and the declared scope (no PDE-convergence claims). ✓
- **Spectral trunc=0 justification**: docs error-budget section explains trunc=0 by construction for the fixed-order N=160 Jacobi solve, backed by order convergence (64/96/128/160/200) and the independent FV cross-check (1.57e-7, subsumed by the 3e-6 coupling envelope). Also in README and discoveries. ✓
- **full2d cleanup**: debug block gone; file is a clean self-contained validation script. ✓
- **M=4 inflated-rate caveat**: disclosed in docs, README, and discoveries as a semantics-level check at inflated rates (mu=.05, u=.5), explicitly not the calibrated regime. ✓
- **Fast-limit monotone check**: `validation.py` now asserts both monotone increase and decreasing |·| across λ=1e-5..1e-2 for g=.05 and .178; `fast_switching_monotone_check: true` in the summary; the validation TSV values are indeed monotone toward 0.5010942339. ✓
- **Coupling envelope transfer assumption**: disclosed in four places (docs "explicit assumption... unresolved-precision ledger", README, `stage7_design.json` `approximation_warning`, discoveries), with the measured envelope explicitly tied to sw_g0.05_half at Nc=1e8/1e9 only. ✓

### Objective-criteria recheck
- `checks.py` asserts all principal classifications, dense-point spans, endpoint statuses, controlled low-census violations (β_lo>0.1 at Nc=1e8 for full-root), T decomposition, error-envelope identity (T_lo/hi, beta_lo/hi), exact p-marginal H vs Stage 2 (<1e-15), root values, and envelope bounds. `stage7_metrics.json`: `all_checks_passed: true`, 360 rows = 8×45. ✓
- `stage7_scenarios.tsv` numbers match the docs table exactly (statuses, spans, T_max_hi, beta bounds, stage6_change set). Classifications: 3 supported / 2 unresolved / 3 excluded, all consistent with the correction-sign narrative (controlled below-limit approach; high-census positive ~1e-8–1e-7 correctly reported unresolved under the 3e-6 envelope). ✓
- No new blocking defect found in code, docs, Lean, error budgets, or checks.

### Non-blocking notes (no action required for approval)
1. `full2d_validation.py`: `time` and `curve_fit` imports are unused leftovers; could be trimmed in a future pass.
2. `stage7_design.json` uses key `stage6_n128` for g=0.05 but `n128` for g=0.178 — harmless schema inconsistency (checks only touch `n512`).
3. The Lean evidence file lives at `analysis/molecular_origins_stage7/lean_build_evidence.json`, not at the repository root as the review request listed; docs reference it correctly under the stage-7 artifacts, so this is only a path expectation nit.
4. The 2D validation still measures the envelope at only two census points for one scenario — already explicitly disclosed as an assumption; the open-questions ledger correctly flags the pN/vN error separation as the main remaining precision requirement.
