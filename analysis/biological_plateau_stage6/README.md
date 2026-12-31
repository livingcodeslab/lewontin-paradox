# Biological plateau Stage 6: spectrum-aware nested copying model and exact-target feasibility

Stage 6 of dialectic run `d-20261229T121003-2056f532` (goal `myah7416-94fclo`).
It tests whether the Stage 5 E25 mutation-spectrum discrepancy is structural,
derives sharp GC-changing-share bounds, reproduces the symmetric Stage 5
screen, and evaluates an explicitly hypothetical nested q extension with
**exact-target equality** (not target overshoot) and the unique exact-q
Williams fixed-f calculation. All affected equilibrium, diversity, slope and
composition quantities were recomputed; no historical Stage 1--5 result was
changed.

**Criterion and assumption:** primary criterion `T <= 0.01643` and
`|beta| <= 0.1` over the 4,002-point census grid `Nc=10^8..10^13` including
exact endpoint `1,618,744,682`, including uncertainty. Results are
model-relative and conditional on Stage 2/3 conservative envelopes and the
uncalibrated conditional-slice coupling-transfer assumption (`3e-6` T,
`1e-6`/dex slope, scaled coherently in sensitivity). Suppressed backgrounds
`s<1` remain uncalibrated alternatives; no biological validation is claimed.

## Reproduce

```bash
bash analysis/biological_plateau_stage6/reproduce_all.sh
```

Default reproduction regenerates all downstream artifacts from the committed
compact recomputed q-grid artifact (`stage6_q_grid_compact.tsv.gz`) and the
committed Williams exact-q grid (`stage6_williams_exact_qgrid_compact.tsv.gz`).
`S6_REBUILD_GRID=1 bash analysis/biological_plateau_stage6/reproduce_all.sh`
recomputes the full generalized dynamics at all committed q coordinates and
rebuilds the Williams exact-q grid from the analytical q_required values.
The script runs spectrum bounds, exact-target E04 feasibility, exact-q Williams
feasibility, bracket assembly, classification, predictions, coupling
sensitivity, direct witness checks, validation (75 checks),
headline checks (38 checks), report rendering and evidence
hashing. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-6.md`.

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Sharp spectrum bounds | `spectrum_bounds.py`, `stage6_spectrum_bounds.tsv/.json`, `stage6_E25_targets.tsv` | With `t=(2p_bg-1)^2`, `r=1-t/3`, `b=2(1-t)/(3-t)` and `S=[3fq+2(1-f)(1-t)]/[3-(1-f)t]`, `dS/dt=(1-f)(3fq-4-2f)/(3-(1-f)t)^2` is strictly negative for `0<=f<1` (numerator <=-3) and identically zero at `f=1` (prefactor vanishes). Fixed-f bounds are `[3fq/(2+f), fq+(1-f)2/3]`; symmetric global range is `[0,2/3]`. E25 `520,763/618,192=0.84239686` and excluding CpG `407,157/504,586=0.80691299` exceed 2/3 by 0.17573019/0.14024633; numeric bound error 3.33e-16. |
| Nested q model and solvers | `model_q.py`, `compute_q_grid.py`, `stage6_rebuild_qgrid.py`, `stage6_q_grid_compact.tsv.gz` | Hypothetical fixed-mu extension with class marginal `beta_q=2M q mu`, within-class `b_S=M mu[2p(1-q)+q(1-p)]`, `b_W=M mu[2(1-p)(1-q)+q p]`; q=2/3 recovers Stage 2 (T/beta/p_mean/T_err_base max diffs 4.8e-9/9.2e-7/5.0e-13/4.7e-9; baseline GC 0.9853552148008142 to 4.6e-13). Solvers: Jacobi spectral low Nc, singularity-factored FVM for small within-class beta, banded Stage-2 FVM for large beta; cross-checks <=1.4e-7. Within-S class quadrature uses adaptive orders for small within-class beta and a conservative 2e-6 floor for generalized q (covering observed 4-vs-16-node discrepancy up to 7.97e-7 at Nc=1e13); at combo14 `sw_g0.178_full`, q=1, Nc=1e8, T=0.017290516155 and moving to 64-node quadrature changes T by 2.07e-10, under the updated total allowance 6.32e-6 (qs_quad_err=2.00e-6, T_err_base=3.32e-6, coupling=3e-6). q=0 boundary is documented as non-unique: both fixed GC classes are absorbing and positive copying bias does not select a unique stationary distribution; the solver returns boundary T values, boundary weights and the q->0+ right-limit explicitly (finite tiny-q e.g. q=1e-18 evaluates without crashing). qgrid has 956340 rows, no solver failures. For generalized high-Nc switching beta interpolation, a conservative 1e-3 beta allowance was added after direct spectral/finite-difference cross-checks (max observed interpolation discrepancy 3.59e-4), grounding the row10627 spectral-beta and aggregate-slope envelope checks. |
| Stage 5 reproduction | `stage6_min_q_scan.tsv`, `stage6_reproduction_and_status.json` | q=2/3 reproduces 37,424 model-feasible rows, 10,344 empirical containment rows, 309 E04 common-f configs, 42 E05 exceptions, 267 compatible configs with 57.14--59.55% calibrated-mixture prediction, and 3,188 Williams rows with 339 E05-below. |
| Exact-target E04 feasibility | `stage6_feasibility.py`, `stage6_min_q_scan.tsv`, `stage6_refined_min_q.tsv` | At each q the feasible f interval (conservative/nominal/full-envelope optimistic, GC containment, E04 coverage, E05 mutation range) must contain the continuous exact solution `S(f,p_bg,q)=target`; exceeding the target is rejected. Conservative E04 witnesses: 198 raw (169 in Stage-5 309 screen, 29 additional), q 0.9415--0.9817; 212 excluding-CpG (186 screen, 26 additional), q 0.9020--0.9346. E04 continuous minima are now regenerated freshly on every reproduction: every run deletes any existing continuous-minima table, bisects the lower crossing of all 1,240 grid-witnessed entries from the preceding q-grid coordinate (tolerance 3e-6), and runs a targeted four-level 25-point local zoom over the 35 near-target non-witness candidates within the coarse q-grid neighbourhood (16x refinement per level; these candidates are selected by the explicit margin 0.01 criterion on coarse-grid observed share bounds, not a global scan). This independent path recovers the narrow raw conservative witness row 42373 (q≈0.945105) and the narrow nominal/optimistic row 53197 (q≈0.945195), reproducing all 1241 continuous witness entries (198/212 conservative); under the increased uncertainty floor row 53197 raw is unresolved nominal-only (not excluded) while row 42373 remains a conservative witness. The reported bisection brackets are local crossing estimates (max width <3e-6); no global-minimum or global-completeness claim is made: the committed grid is irregular (gaps up to 0.02 among relevant rows) and the search covers only grid-witnessed entries plus the stated targeted candidate set/local zooms. Witnesses are exact-target and p_bg=0, suppressed s<1, all-recovered only. Row8053 continuous minima: raw q=0.941497, excluding-CpG q=0.902046. |
| Exact-q Williams feasibility | `stage6_williams_exact.py`, `stage6_williams_exact_qgrid_compact.tsv.gz`, `stage6_williams_exact_results.tsv` | Fixed f_w=5.9e-6/U determines one exact `q_req(f_w,p_bg,target)`. Conservative witnesses: 1707 raw (1374 Stage-5 screen, 333 outside), q 0.907734--0.955925; 2072 excluding-CpG (1753 screen, 319 outside), q 0.860606--0.986531. Ordinary s=1 and representative envelopes have zero witnesses. Structural exclusions are only q-independent Williams E05 failures (10,080/target) and target-above-q1-share (3,936 raw /1,312 excluding-CpG); E04 has no structural exclusions and non-certifications are unresolved. |
| Dense grid, exact endpoint, direct checks | `stage6_direct_witness_checks.tsv/.json`, `validation.py` | All evaluations use 4,002 points including 1,618,744,682 (`EMP_MASK=969`). 12 boundary witnesses independently recomputed: 12 feasible, max T=0.016421805 <=0.01643, max |beta|=0.089449189 <=0.1, max |share-target|=3.33e-16; auditor row8229 included and feasible. |
| Uncertainty / auditor regressions | `stage6_coupling_sensitivity.tsv/.json`, `stage6_validation.tsv`, `validation.py` | Recomputed p-quadrature/QS adaptive allowance, switching quadrature/truncation, lambda sensitivity, interpolation and beta-step errors, plus the conservative 1e-3 generalized high-Nc switching beta-interpolation allowance (row10627 converged spectral beta 0.000951757 and aggregate slope fall inside the corrected envelopes); only the uncalibrated coupling transfer is inherited, with both T and slope allowance scaled 0x/1x/2x (max coarse-grid witness count delta 2; grid-coordinate shift diagnostic 0.0025, not a refined-minimum shift; refined row8229 conservative T rises from 0.016429982 at 1x to 0.016432386 at 2x (>0.01643), so that refined witness is not certified at 2x; however an alternative doubled-coupling witness at q=0.9825, f=0.8003378502 has conservative max T=0.016424409 <=0.01643 and conservative |beta|<=0.046823, and the independent auditor's previously identified lost coarse-grid row 5501 is currently unresolved nominal-only at 1x for the raw target under the stricter numerical envelope, so the current scale-2 coarse-grid E04 loss list is empty). Row 8229 is now a certified exact witness at continuous q=0.981650, f=0.8013080623, direct feasible. Row 7529 has no exact witness; at required q_req its central max T is 0.021814 raw/0.024777 excluding CpG (>0.01643), resolving the false-witness objection. Williams witness `witness_share`/`witness_q_req` fields are populated for every witness and exact-q results are stored under explicit `_at_qreq` fields (not q=1). For combo10 `permanent_g0.014`, q=0.9925, log10Nc=10.845, dense beta interpolation now uses Akima1DInterpolator with a conservative Akima-vs-PCHIP interpolation discrepancy added to the dense beta error; the conservative interval [-0.000184572, 0.000182623] covers both direct recomputation (-0.000000928) and converged 32-node quadrature (-0.000000151), removing the quadrature-transition cubic overshoot. For combo35 `sw_g0.178_full`, q=1, log10Nc=9.625, the Akima-plus-discrepancy interval [0.391532054, 0.412220241] covers the direct interior peak (0.402071570). For combo32 `sw_g0.05_full`, q=1, log10Nc=10.65, the interval [0.225402011, 0.232104348] covers both direct beta (0.227134936) and the +3e-6 constant coupling perturbation (0.227071948). For combo12 `permanent_g0.014`, q=1, Nc=1e13, the interval [-0.000108784, 0.000233037] covers converged quadrature beta (-0.000000002) and the slope-allowance value (-0.000020555); cached Williams error columns match executable model_q recomputation for combo0 q=0.833060614. |
| Scope preservation | `stage6_source_manifest.json`, `stage6_predictions_vs_E25.tsv` | 15 source hashes preserved; focal non-identifiability, strict bounding equality, unmatched residual 7,607,199,763 bases (frozen 7,534,432,461 /177 directions), aggregate-vs-component coverage and uncalibrated suppression retained; E25 comparison is hypothetical spectrum fitting, not independent validation; raw vs excluding-CpG denominators documented separately. |

## Principal conclusions

- **Structural discrepancy:** symmetric mixture ceiling is exactly 2/3; E25
  84.24% and 80.69% both exceed it.
- **Exact-target joint feasibility:** attained conservative E04 witness minima (local
  refined estimates, not design-wide necessary lower bounds) are
  q=0.9020 (excluding CpG)
  / 0.9415 (raw); only the per-row analytic
  coverage/E05 q_analytic_lower values are necessary lower bounds, and these
  local witness values are not asserted as design-wide necessary minima. They exist only
  for suppressed `s<1`, p_bg=0, all-recovered rows; Williams fixed-f exact-q
  conservative witnesses span q=0.907734--
  0.955925 (raw) and
  q=0.860606--
  0.986531 (excluding CpG). Ordinary neutral and
  representative-envelope strata have zero witnesses under all bases.
- **No false exclusions or overshoot:** E04 search evaluates exact target
  equality continuously over feasible f; q=1 failures are never generalized to
  exclusions; row 8229 is certified and row 7529 is unresolved with plateau
  violation at its unique required q.
- **Uncertainty is explicit:** adaptive class quadrature addresses the
  q->1 small-beta integration error; coupling transfer and slope are scaled
  coherently; all numerical checks and direct witness checks pass
  (validation 75/75, headline checks
  38/38).
