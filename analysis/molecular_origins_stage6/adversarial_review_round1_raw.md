## Stage 6 Adversarial Review

I have now read the full Stage 6 package: manuscript section, discovery notes, `model.py`, `simulate.py`, `wf_mc6.cpp`, `run.py`, `checks.py`, `plot_stage6.R`, `README.md`, `stage6_design.json`, `stage6_metrics.json`, `stage6_validation.json`, all key TSVs (persistence boundaries, predictions, qualifying ranges, large-census curve, cancellation controls, range validation, perturbation validation, static recovery, exact chain validation, evidence assessment, stream manifest), the three figures, `Stage6Switching.lean`, and `lean_build_evidence.json`.

### Objective compliance

- **Model spec**: four-nucleotide focal model with `b_AT=0`, `b_GC=gσ(t)`, shared symmetric two-state sign flip rate `λ`, `U/μ/Ne/M` retained, `g` and `λ` independent of `Nc` — all present in `model.py` and `wf_mc6.cpp` and confirmed in `checks.py` (sign-swap G/C symmetry, event-map positivity/normalization).
- **Exact joint generator / LQ separation / noncommuting average**: the sympy `symbolic_LQ()` in `checks.py` returns residual `0`; the identities (class drift sign-independence, switching annihilation on `Q`, sign-average of switching operator, event-wise map averaging, `LQ` sign-average separation) are formalized in `Stage6Switching.lean` with no `sorry`/`admit`, and the noncommutation is witnessed algebraically.
- **Limits**: slow limit matches Stage 5 permanent `single_S` values; fast limit `0.50109423`; large-census telegraph ODE quadrature with flux-balance; `p*`, roots, and quadrature are explicit in `model.py:large_census_limit`.
- **λ_max / monotonicity**: `stage6_persistence_boundaries.tsv` gives λ_max, residence, and U/λ for all three `g` values, matching the expected constants to the stated precision; 241-point scan with `min dT/dlogλ > 0` (monotone); n128/n256 refinement ≤5.7e-7 relative.
- **Nc=1e4–1e13 comparisons**: 37-point grid; static reuse of audited Stage 5 R256 tables; R512 spot recovery max|z|=1.607; direct switching R128 for `g=.05,.178` at `.5/1/2λ_max` and `g=.014` at `10λ_max` (≥20 flips enforced via `Tgen`); cancellation controls distinct and asserted.
- **Five-decade simultaneous test**: all 15 scenarios fail central and inner over `1e8–1e13`; endpoint classification and spans computed by dense interpolation on simultaneous bands; range procedure calibrated on the known Stage 5 reduced `γ=.014` curve with 400 noise injections (coverage .9525/.93, inner false-positive 0, outer containment .98, central span RMSE .350 dex) — honestly justifying reliance on inner/outer bands.
- **Streams**: 311 jobs, 311 unique seeds, disjoint across direct/transient/spot scans, asserted.
- **Small-M joint chains**: M=4, 70 joint states, 3 `(g,λ)` cases vs C++ simulator, max|z|=1.6875, exact sign mean 0.
- **Figures**: all three figures are readable — distinguishable colors/linetypes, correct axis labels, cap lines at 0.01643 and β bounds, and clear captions/legends.
- **Evidence assessment**: preference magnitude and residence time separated; biological plausibility explicitly unsupported; benchmark-only vs conditional anchor kept distinct; mathematical sufficiency vs unresolved numerical uncertainty vs biological plausibility all addressed.
- **Lean**: local build passes (2126 jobs), fresh non-cached attempt timed out at 240 s at target 1899/2134 — documented honestly as a build artifact, not a theorem failure.

### The g=.014 bracket limitation

The replacement of direct full WF brackets at `.5/1/2λ_max` for `g=.014` with first-order transient perturbation is honestly and consistently scoped: labeled in `stage6_design.json`, README, metrics note, discovery, and manuscript, with a direct `10λ_max` validation (max rel diff 4.98% at Nc=5.6e7, 0.6% at 1e13) and an exact reduced-linearity bound ≤2.67e-4 at `2λ_max`. The affected endpoint classifications (`perturb_g014_lam1/lam2`) are excluded and `perturb_g014_lam05` remains outer-possible exactly as the underlying permanent row does, so no conclusion depends on the approximation. Given that direct runs would require ~10–50× longer rescaled trajectories (residence ~1.7e10 generations), this is a defensible limitation, not a blocking defect.

## Verdict: APPROVE

### Blocking defects

None.

### Non-blocking notes

1. `stage6_metrics.json` reports `lambda_max` for `g=0.014` rounded to `1e-10` (default pandas `to_json` precision) while `stage6_validation.json` and the TSVs carry full precision — cosmetic; consider `double_precision` in `to_json`.
2. Two no-op/dead lines in `checks.py` (the dangling `for c in (...)` loop constructing unused `lo` variable, and the `if ... else True` inert assertion) — cosmetic cleanup only.
3. `stage6_stream_manifest.tsv` covers direct/transient/spot parts only; the redraw control part (R64) is run but not manifest-tracked — the manifest's 311 jobs are internally consistent and disjoint as asserted, so no integrity concern.
4. `perturbation_validation` max|z|=7.3 at Nc=5.6e7 is small in absolute terms (9.1e-4) and flagged in metrics as a higher-order finite-M effect; it would be slightly stronger to also report the corresponding exact reduced-model second-order prediction there, but the reduced nonlinearity bound (2.67e-4) already brackets it.
5. Clean-checkout reproduction pending final commit, per the stated workflow.
