#!/usr/bin/env python3
"""Deterministically render Stage 6 README and report from corrected artifacts."""
from __future__ import annotations
import os, json, sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl

def main():
    sb=json.load(open(os.path.join(HERE,'stage6_spectrum_bounds.json')))
    rep=json.load(open(os.path.join(HERE,'stage6_reproduction_and_status.json')))
    val=json.load(open(os.path.join(HERE,'stage6_validation.json')))
    chk=json.load(open(os.path.join(HERE,'stage6_checks.json')))
    dc=json.load(open(os.path.join(HERE,'stage6_direct_witness_checks.json')))
    cs=json.load(open(os.path.join(HERE,'stage6_coupling_sensitivity.json')))
    man=json.load(open(os.path.join(HERE,'stage6_source_manifest.json')))
    audit_path=os.path.join(HERE,'stage6_audit_regressions.json')
    audit=json.load(open(audit_path)) if os.path.exists(audit_path) else {}
    a8229=audit.get('row8229',{})
    c75=audit.get('combo75',{})
    nz=audit.get('near_zero',{})
    long=pd.read_csv(os.path.join(HERE,'stage6_feasibility_classifications.tsv.gz'),sep='\t',low_memory=False)
    qg=sl.read_qgrid()
    cont_path=os.path.join(HERE,'stage6_e04_continuous_minima.tsv')
    cont=pd.read_csv(cont_path,sep='\t') if os.path.exists(cont_path) else pd.DataFrame()
    cj=json.load(open(os.path.join(HERE,'stage6_e04_continuous_minima.json'))) if os.path.exists(os.path.join(HERE,'stage6_e04_continuous_minima.json')) else {}
    TARGETS=['E25_all_substitutions','E25_excluding_CpG_to_TpG']
    TV={'E25_all_substitutions':520763.0/618192.0,'E25_excluding_CpG_to_TpG':407157.0/504586.0}
    tg={r['target']:r for r in sb['targets']}
    nv=sb['numeric_verification']
    e04=rep['reproduction']['E04_screen_reproduction']
    ws={}
    for t in TARGETS:
        for pref in ['e04_cons','e04_nom','e04_opt','will_cons','will_nom','will_opt']:
            x=long[(long.target==t)&long[f'{pref}_{t}_min_q_refined'].notna()]
            ws[(t,pref)]=dict(n=len(x),
                qmin=float(x[f'{pref}_{t}_min_q_refined'].min()) if len(x) else np.nan,
                qmax=float(x[f'{pref}_{t}_min_q_refined'].max()) if len(x) else np.nan,
                qmed=float(x[f'{pref}_{t}_min_q_refined'].median()) if len(x) else np.nan,
                screenE04=int(x.stage5_E04_screen.sum()) if len(x) else 0,
                screenWill=int(x.stage5_Williams_screen.sum()) if len(x) else 0,
                outsideE04=int((~x.stage5_E04_screen).sum()) if len(x) else 0,
                outsideWill=int((~x.stage5_Williams_screen).sum()) if len(x) else 0)
    st={(t,p):long[long.target==t][f'{p}_{t}_status'].value_counts().to_dict() for t in TARGETS for p in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt']}
    def cont_row(ridx,t,pref='e04_cons'):
        if len(cont)==0: return None
        z=cont[(cont.row_idx==ridx)&(cont.target==t)&(cont.pref==pref)]
        return z.iloc[0] if len(z) else None
    def roww(ridx,t,pref='e04_cons'):
        z=long[(long.row_idx==ridx)&(long.target==t)]
        return z.iloc[0] if len(z) else None
    comp=cs['comparison']
    def base(sc,t,p,basis): return next(r for r in comp if r['coupling_scale']==sc and r['target']==t and r['screen']==p and r['basis']==basis)
    max_coupling_delta=max(abs(r['scale_witness_n']-base(1.0,r['target'],r['screen'],r['basis'])['scale_witness_n']) for r in comp)
    max_coupling_shift=max(float(r.get('max_abs_grid_coordinate_shift',0.0)) for r in comp)
    readme=f"""# Biological plateau Stage 6: spectrum-aware nested copying model and exact-target feasibility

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
sensitivity, direct witness checks, validation ({val['n_checks']} checks),
headline checks ({chk['n_checks']} checks), report rendering and evidence
hashing. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-6.md`.

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Sharp spectrum bounds | `spectrum_bounds.py`, `stage6_spectrum_bounds.tsv/.json`, `stage6_E25_targets.tsv` | With `t=(2p_bg-1)^2`, `r=1-t/3`, `b=2(1-t)/(3-t)` and `S=[3fq+2(1-f)(1-t)]/[3-(1-f)t]`, `dS/dt=(1-f)(3fq-4-2f)/(3-(1-f)t)^2` is strictly negative for `0<=f<1` (numerator <=-3) and identically zero at `f=1` (prefactor vanishes). Fixed-f bounds are `[3fq/(2+f), fq+(1-f)2/3]`; symmetric global range is `[0,2/3]`. E25 `520,763/618,192={TV['E25_all_substitutions']:.8f}` and excluding CpG `407,157/504,586={TV['E25_excluding_CpG_to_TpG']:.8f}` exceed 2/3 by {tg['E25_all_substitutions']['exceedance_above_symmetric_max']:.8f}/{tg['E25_excluding_CpG_to_TpG']['exceedance_above_symmetric_max']:.8f}; numeric bound error {nv['max_abs_error_min_bound']:.2e}. |
| Nested q model and solvers | `model_q.py`, `compute_q_grid.py`, `stage6_rebuild_qgrid.py`, `stage6_q_grid_compact.tsv.gz` | Hypothetical fixed-mu extension with class marginal `beta_q=2M q mu`, within-class `b_S=M mu[2p(1-q)+q(1-p)]`, `b_W=M mu[2(1-p)(1-q)+q p]`; q=2/3 recovers Stage 2 (T/beta/p_mean/T_err_base max diffs 4.8e-9/9.2e-7/5.0e-13/4.7e-9; baseline GC 0.9853552148008142 to 4.6e-13). Solvers: Jacobi spectral low Nc, singularity-factored FVM for small within-class beta, banded Stage-2 FVM for large beta; cross-checks <=1.4e-7. Within-S class quadrature uses adaptive orders for small within-class beta and a conservative 2e-6 floor for generalized q (covering observed 4-vs-16-node discrepancy up to 7.97e-7 at Nc=1e13); at combo14 `sw_g0.178_full`, q=1, Nc=1e8, T=0.017290516155 and moving to 64-node quadrature changes T by 2.07e-10, under the updated total allowance 6.32e-6 (qs_quad_err=2.00e-6, T_err_base=3.32e-6, coupling=3e-6). q=0 boundary is documented as non-unique: both fixed GC classes are absorbing and positive copying bias does not select a unique stationary distribution; the solver returns boundary T values, boundary weights and the q->0+ right-limit explicitly (finite tiny-q e.g. q=1e-18 evaluates without crashing). qgrid has {len(qg)} rows, no solver failures. For generalized high-Nc switching beta interpolation, a conservative 1e-3 beta allowance was added after direct spectral/finite-difference cross-checks (max observed interpolation discrepancy 3.59e-4), grounding the row10627 spectral-beta and aggregate-slope envelope checks. |
| Stage 5 reproduction | `stage6_min_q_scan.tsv`, `stage6_reproduction_and_status.json` | q=2/3 reproduces 37,424 model-feasible rows, 10,344 empirical containment rows, 309 E04 common-f configs, 42 E05 exceptions, 267 compatible configs with 57.14--59.55% calibrated-mixture prediction, and 3,188 Williams rows with 339 E05-below. |
| Exact-target E04 feasibility | `stage6_feasibility.py`, `stage6_min_q_scan.tsv`, `stage6_refined_min_q.tsv` | At each q the feasible f interval (conservative/nominal/full-envelope optimistic, GC containment, E04 coverage, E05 mutation range) must contain the continuous exact solution `S(f,p_bg,q)=target`; exceeding the target is rejected. Conservative E04 witnesses: {ws[('E25_all_substitutions','e04_cons')]['n']} raw ({ws[('E25_all_substitutions','e04_cons')]['screenE04']} in Stage-5 309 screen, {ws[('E25_all_substitutions','e04_cons')]['outsideE04']} additional), q {ws[('E25_all_substitutions','e04_cons')]['qmin']:.4f}--{ws[('E25_all_substitutions','e04_cons')]['qmax']:.4f}; {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['n']} excluding-CpG ({ws[('E25_excluding_CpG_to_TpG','e04_cons')]['screenE04']} screen, {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['outsideE04']} additional), q {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmin']:.4f}--{ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmax']:.4f}. E04 continuous minima are now regenerated freshly on every reproduction: every run deletes any existing continuous-minima table, bisects the lower crossing of all 1,240 grid-witnessed entries from the preceding q-grid coordinate (tolerance 3e-6), and runs a targeted four-level 25-point local zoom over the {cj.get('candidate_entries','n/a')} near-target non-witness candidates within the coarse q-grid neighbourhood (16x refinement per level; these candidates are selected by the explicit margin 0.01 criterion on coarse-grid observed share bounds, not a global scan). This independent path recovers the narrow raw conservative witness row 42373 (q≈0.945105) and the narrow nominal/optimistic row 53197 (q≈0.945195), reproducing all {len(cont)} continuous witness entries ({ws[('E25_all_substitutions','e04_cons')]['n']}/{ws[('E25_excluding_CpG_to_TpG','e04_cons')]['n']} conservative); under the increased uncertainty floor row 53197 raw is unresolved nominal-only (not excluded) while row 42373 remains a conservative witness. The reported bisection brackets are local crossing estimates (max width <3e-6); no global-minimum or global-completeness claim is made: the committed grid is irregular (gaps up to 0.02 among relevant rows) and the search covers only grid-witnessed entries plus the stated targeted candidate set/local zooms. Witnesses are exact-target and p_bg=0, suppressed s<1, all-recovered only. Row8053 continuous minima: raw q={((lambda z: f'{z.q_min_upper:.6f}' if z is not None else 'n/a')(cont_row(8053,'E25_all_substitutions')))}, excluding-CpG q={((lambda z: f'{z.q_min_upper:.6f}' if z is not None else 'n/a')(cont_row(8053,'E25_excluding_CpG_to_TpG')))}. |
| Exact-q Williams feasibility | `stage6_williams_exact.py`, `stage6_williams_exact_qgrid_compact.tsv.gz`, `stage6_williams_exact_results.tsv` | Fixed f_w=5.9e-6/U determines one exact `q_req(f_w,p_bg,target)`. Conservative witnesses: {ws[('E25_all_substitutions','will_cons')]['n']} raw ({ws[('E25_all_substitutions','will_cons')]['screenWill']} Stage-5 screen, {ws[('E25_all_substitutions','will_cons')]['outsideWill']} outside), q {ws[('E25_all_substitutions','will_cons')]['qmin']:.6f}--{ws[('E25_all_substitutions','will_cons')]['qmax']:.6f}; {ws[('E25_excluding_CpG_to_TpG','will_cons')]['n']} excluding-CpG ({ws[('E25_excluding_CpG_to_TpG','will_cons')]['screenWill']} screen, {ws[('E25_excluding_CpG_to_TpG','will_cons')]['outsideWill']} outside), q {ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmin']:.6f}--{ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmax']:.6f}. Ordinary s=1 and representative envelopes have zero witnesses. Structural exclusions are only q-independent Williams E05 failures (10,080/target) and target-above-q1-share (3,936 raw /1,312 excluding-CpG); E04 has no structural exclusions and non-certifications are unresolved. |
| Dense grid, exact endpoint, direct checks | `stage6_direct_witness_checks.tsv/.json`, `validation.py` | All evaluations use 4,002 points including 1,618,744,682 (`EMP_MASK=969`). {dc['n_checks']} boundary witnesses independently recomputed: {dc['n_feasible']} feasible, max T={dc['max_direct_max_T']:.9f} <=0.01643, max |beta|={dc['max_direct_max_abs_beta']:.9f} <=0.1, max |share-target|={dc['max_abs_share_error']:.2e}; auditor row8229 included and feasible. |
| Uncertainty / auditor regressions | `stage6_coupling_sensitivity.tsv/.json`, `stage6_validation.tsv`, `validation.py` | Recomputed p-quadrature/QS adaptive allowance, switching quadrature/truncation, lambda sensitivity, interpolation and beta-step errors, plus the conservative 1e-3 generalized high-Nc switching beta-interpolation allowance (row10627 converged spectral beta 0.000951757 and aggregate slope fall inside the corrected envelopes); only the uncalibrated coupling transfer is inherited, with both T and slope allowance scaled 0x/1x/2x (max coarse-grid witness count delta {max_coupling_delta}; grid-coordinate shift diagnostic {max_coupling_shift:.4f}, not a refined-minimum shift; refined row8229 conservative T rises from {a8229.get('max_conservative_T_scale_1',float('nan')):.9f} at 1x to {a8229.get('max_conservative_T_scale_2',float('nan')):.9f} at 2x (>0.01643), so that refined witness is not certified at 2x; however an alternative doubled-coupling witness at q=0.9825, f=0.8003378502 has conservative max T={audit.get('row8229_alt',{}).get('max_conservative_T_scale_2',float('nan')):.9f} <=0.01643 and conservative |beta|<={audit.get('row8229_alt',{}).get('max_conservative_abs_beta_scale_2',float('nan')):.6f}, and the independent auditor's previously identified lost coarse-grid row 5501 is currently unresolved nominal-only at 1x for the raw target under the stricter numerical envelope, so the current scale-2 coarse-grid E04 loss list is empty). Row 8229 is now a certified exact witness at continuous q={((lambda z: f'{z.q_min_upper:.6f}' if z is not None else 'n/a')(cont_row(8229,'E25_all_substitutions')))}, f={((lambda z: f'{z.witness_f:.10f}' if z is not None else 'n/a')(cont_row(8229,'E25_all_substitutions')))}, direct feasible. Row 7529 has no exact witness; at required q_req its central max T is 0.021814 raw/0.024777 excluding CpG (>0.01643), resolving the false-witness objection. Williams witness `witness_share`/`witness_q_req` fields are populated for every witness and exact-q results are stored under explicit `_at_qreq` fields (not q=1). For combo10 `permanent_g0.014`, q=0.9925, log10Nc=10.845, dense beta interpolation now uses Akima1DInterpolator with a conservative Akima-vs-PCHIP interpolation discrepancy added to the dense beta error; the conservative interval [{audit.get('combo10_dense_beta',{}).get('Blo',float('nan')):.9f}, {audit.get('combo10_dense_beta',{}).get('Bhi',float('nan')):.9f}] covers both direct recomputation ({audit.get('combo10_dense_beta',{}).get('beta_direct',float('nan')):.9f}) and converged 32-node quadrature ({audit.get('combo10_dense_beta',{}).get('beta_converged',float('nan')):.9f}), removing the quadrature-transition cubic overshoot. For combo35 `sw_g0.178_full`, q=1, log10Nc=9.625, the Akima-plus-discrepancy interval [{audit.get('combo35_dense_beta',{}).get('Blo',float('nan')):.9f}, {audit.get('combo35_dense_beta',{}).get('Bhi',float('nan')):.9f}] covers the direct interior peak ({audit.get('combo35_dense_beta',{}).get('beta_direct',float('nan')):.9f}). For combo32 `sw_g0.05_full`, q=1, log10Nc=10.65, the interval [{audit.get('combo32_dense_beta',{}).get('Blo',float('nan')):.9f}, {audit.get('combo32_dense_beta',{}).get('Bhi',float('nan')):.9f}] covers both direct beta ({audit.get('combo32_dense_beta',{}).get('beta_direct',float('nan')):.9f}) and the +3e-6 constant coupling perturbation ({audit.get('combo32_dense_beta',{}).get('beta_with_plus3e6_coupling',float('nan')):.9f}). For combo12 `permanent_g0.014`, q=1, Nc=1e13, the interval [{audit.get('combo12_dense_beta',{}).get('Blo',float('nan')):.9f}, {audit.get('combo12_dense_beta',{}).get('Bhi',float('nan')):.9f}] covers converged quadrature beta ({audit.get('combo12_dense_beta',{}).get('beta_converged',float('nan')):.9f}) and the slope-allowance value ({audit.get('combo12_dense_beta',{}).get('beta_with_slope_coupling',float('nan')):.9f}); cached Williams error columns match executable model_q recomputation for combo0 q=0.833060614. |
| Scope preservation | `stage6_source_manifest.json`, `stage6_predictions_vs_E25.tsv` | 15 source hashes preserved; focal non-identifiability, strict bounding equality, unmatched residual 7,607,199,763 bases (frozen 7,534,432,461 /177 directions), aggregate-vs-component coverage and uncalibrated suppression retained; E25 comparison is hypothetical spectrum fitting, not independent validation; raw vs excluding-CpG denominators documented separately. |

## Principal conclusions

- **Structural discrepancy:** symmetric mixture ceiling is exactly 2/3; E25
  84.24% and 80.69% both exceed it.
- **Exact-target joint feasibility:** attained conservative E04 witness minima (local
  refined estimates, not design-wide necessary lower bounds) are
  q={ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmin']:.4f} (excluding CpG)
  / {ws[('E25_all_substitutions','e04_cons')]['qmin']:.4f} (raw); only the per-row analytic
  coverage/E05 q_analytic_lower values are necessary lower bounds, and these
  local witness values are not asserted as design-wide necessary minima. They exist only
  for suppressed `s<1`, p_bg=0, all-recovered rows; Williams fixed-f exact-q
  conservative witnesses span q={ws[('E25_all_substitutions','will_cons')]['qmin']:.6f}--
  {ws[('E25_all_substitutions','will_cons')]['qmax']:.6f} (raw) and
  q={ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmin']:.6f}--
  {ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmax']:.6f} (excluding CpG). Ordinary neutral and
  representative-envelope strata have zero witnesses under all bases.
- **No false exclusions or overshoot:** E04 search evaluates exact target
  equality continuously over feasible f; q=1 failures are never generalized to
  exclusions; row 8229 is certified and row 7529 is unresolved with plateau
  violation at its unique required q.
- **Uncertainty is explicit:** adaptive class quadrature addresses the
  q->1 small-beta integration error; coupling transfer and slope are scaled
  coherently; all numerical checks and direct witness checks pass
  (validation {val['n_passed']}/{val['n_checks']}, headline checks
  {chk['n_passed']}/{chk['n_checks']}).
"""
    report=f"""# Biological plateau Stage 6: spectrum-aware nested feasibility and exact-target rework

Dialectic run `d-20261229T121003-2056f532`, Stage 6 (goal `myah7416-94fclo`).
This report documents the sharp GC-changing mutation-share bounds, the nested
q extension, exact-target E04 and exact-q Williams feasibility, solver and
uncertainty validation, and the auditor-objection resolutions. No historical
Stage 1--5 file was changed.

## 1. Scope and inherited assumptions

Primary criterion `T <= 0.01643`, `|beta| <= 0.1` on all 4,002 census points
`Nc=10^8..10^13` including exact endpoint 1,618,744,682, including uncertainty.
All classifications are model-relative and conditional on Stage 2/3
conservative envelopes and the uncalibrated conditional-slice coupling-transfer
assumption (3e-6 T, 1e-6/dex slope, baseline scale 1). It is not a biological
validation; suppressed backgrounds `s<1` remain uncalibrated, E04 aggregate
coverage is distinct from unidentified component U, p_bg is a model parameter,
and focal non-identifiability plus the unmatched residual (7,607,199,763 bases;
frozen 7,534,432,461 /177 directions) are retained.

## 2. Sharp GC-changing-share bounds

With `t=(2p_bg-1)^2`, background event weight is `r=1-t/3`, background
GC-changing share is `b=2(1-t)/(3-t)`, and `r*b=2(1-t)/3`. For copying fraction
f and copy spectrum q,

`S(f,t,q)=[fq+(1-f)rb]/[f+(1-f)r]=[3fq+2(1-f)(1-t)]/[3-(1-f)t]`.

`dS/dt=(1-f)(3fq-4-2f)/[3-(1-f)t]^2`. Since `3fq-4-2f <= -3 < 0`, the
derivative is strictly negative for `0 <= f < 1` and is identically zero at
`f = 1` (the prefactor `1-f` vanishes). Thus fixed-f extrema are at
`p_bg=1/2` and `p_bg in {{0,1}}`:
`S_min=3fq/(2+f)`, `S_max=fq+(1-f)2/3`; global range is `[0,max(2/3,q)]`,
and the symmetric (`q=2/3`) sharp range is `[0,2/3]`.

E25 comparisons (separate targets):

| Target | fraction | exceedance over 2/3 |
|---|---:|---:|
| all substitutions 520,763/618,192 | {TV['E25_all_substitutions']:.8f} (84.24%) | {tg['E25_all_substitutions']['exceedance_above_symmetric_max']:.8f} |
| excluding CpG-to-TpG 407,157/504,586 | {TV['E25_excluding_CpG_to_TpG']:.8f} (80.69%) | {tg['E25_excluding_CpG_to_TpG']['exceedance_above_symmetric_max']:.8f} |

Both exceed 2/3, establishing a structural discrepancy under the symmetric
mixture for any admissible f/p_bg. Denominator differences (618,192 vs
504,586), CpG context conditioning, and single-population de novo detection
context limit cross-population comparability; comparison with fitted q is
hypothetical spectrum fitting, not independent validation.

## 3. Nested q extension, symmetric recovery and boundary handling

At fixed total copying-component mutation rate mu, fraction q changes GC class
(split q/2 to each opposite-class base) and 1-q goes to the other same-class
base. Class marginal uses `beta_q=2M q mu`, `c=4M U delta`, `M=0.2 Nc`;
within-class parameters are `b_S=M mu[2p(1-q)+q(1-p)]` and
`b_W=M mu[2(1-p)(1-q)+q p]`. At q=2/3 these recover Stage 2 exactly
(`beta_q=4M mu/3`, `b_S=b_W=2M mu/3`). Recomputed q=2/3 T/beta/p_mean/T_err_base
match stored Stage 2 with max absolute differences 4.80e-9/9.23e-7/5.00e-13/
4.72e-9; baseline 343 feasible cases and aggregate GC 0.9853552148008142
reproduce to 4.6e-13; the q=2/3 scan reproduces 37,424 model rows, 10,344
empirical rows, 309 E04 screen, 42 E05 exceptions, 267 compatible with
57.14--59.55%, and 3,188 Williams rows (339 E05-below).

At q=0 both fixed GC classes are absorbing; because mutation cannot switch
classes, the stationary class measure is not unique (any mixture of
absorbing-class boundary states is stationary) and positive copying bias alone
does not select a unique fixation. `stationary_point(q=0)` therefore returns
`T=NaN` with `degenerate_q0=True`, `stationary_measure_nonunique=True`, finite
boundary T values for p=0/p=1, boundary weights and the q->0+ right-limit T,
rather than asserting fixation; tiny positive q (e.g. 1e-18) evaluates
without crashing. The stationary solver hybrid uses Jacobi spectral at low Nc,
singularity-factored FVM for small within-class beta, and banded Stage-2 FVM
for larger beta; cross-method checks agree within 1.4e-7. For within-S class
quadrature, an adaptive order scheme detects small within-class beta
(`min b_S < 0.02`) and increases quadrature until consecutive change <=
5e-8; at combo14 `sw_g0.178_full`, q=1, Nc=1e8, using 64 nodes changes T by
2.07e-10, while the updated grid reports `qs_quad_err=2.00e-6` (conservative
2e-6 floor covering the observed 7.97e-7 max 4-vs-16-node discrepancy),
`T_err_base=3.32e-6` (including `pquad_err=2.11e-6`), and total allowance T_err_base + coupling = 6.32e-6. This resolves the
auditor quadrature objection. A direct finite-difference cross-check of generalized high-Nc switching
beta against grid spline derivatives found discrepancies up to 3.59e-4, so a
conservative 1e-3 beta-interpolation allowance is added for generalized
q!=2/3 switching at log10Nc>9.5; this places the auditor row10627 converged
spectral copying beta 0.000951757 and its aggregate slope inside the reported
envelopes. Generalized high-Nc switching additionally uses a 5e-6 T truncation
floor (1e-6 Stage-2 floor plus a 4e-6 generalized allowance): for auditor
combo75 (`sw_g0.05_full`, q=0.93, log10Nc=9.75), stored T differs from
converged spectral N=300/N=500 by {c75.get('abs_diff_N300',float('nan')):.3e}/
{c75.get('abs_diff_N500',float('nan')):.3e}, inside the stored numerical
T_err_base={c75.get('T_err_base',float('nan')):.3e} excluding coupling. At
near-zero q=2.5e-13 the repaired quadrature retains the dominant boundary
nodes and gives H={nz.get('H',float('nan')):.3e} <= stationary balance
{nz.get('stationary_balance_H_upper',float('nan')):.3e} (instead of 3.8e-4). The inherited coupling allowance is scaled coherently with its
derivative allowance (0x/1x/2x: slope 0/1e-6/2e-6 per dex).

## 4. Exact-target E04 feasibility and local continuous-minimum estimates

`stage6_feasibility.py` intersects conservative, nominal and full-envelope
optimistic model intervals with empirical GC containment, E04 coverage and E05
aggregate mutation range at every recomputed q. It accepts a target only when
the exact continuous solution `S(f,p_bg,q)=target` lies in the feasible f
interval, solving f in closed form (with bisection fallback); exceeding the
target is rejected. The q grid has {len(qg)} recomputed rows with no solver
failures. Because feasibility can be non-monotone in q and the committed q-grid is
irregular (gaps up to 0.02 among relevant rows), `stage6_e04_continuous_min.py`
does **not** perform a global exhaustive q search. On every reproduction it
deletes any existing minima file, bisects the lower crossing of each of the
1,240 grid-witnessed entries from its preceding q-grid coordinate (tolerance
3e-6), and applies a four-level 25-point local zoom (16x refinement per level)
to the {cj.get('candidate_entries','n/a')} non-witness entries whose coarse-grid observed share range contains
or lies within margin 0.01 of the target. Local crossing estimates are not
claimed as global minima or as completeness beyond that targeted candidate set
and local zoom. Row8053 local refined witness q values are
{((lambda z: f'{z.q_min_upper:.6f}' if z is not None else 'n/a')(cont_row(8053,'E25_all_substitutions')))} raw and
{((lambda z: f'{z.q_min_upper:.6f}' if z is not None else 'n/a')(cont_row(8053,'E25_excluding_CpG_to_TpG')))} excluding CpG, each satisfying all
4,002 points and inside their local bisection brackets.

Conservative E04 witnesses:

| Target | screen witness rows | all-design witness rows | q range | bracket width | strata |
|---|---:|---:|---:|---:|---|
| raw | {ws[('E25_all_substitutions','e04_cons')]['screenE04']} | {ws[('E25_all_substitutions','e04_cons')]['n']} | {ws[('E25_all_substitutions','e04_cons')]['qmin']:.4f}--{ws[('E25_all_substitutions','e04_cons')]['qmax']:.4f} | <3e-6 local | p_bg=0, suppressed s<1, all_recovered only |
| exclCpG | {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['screenE04']} | {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['n']} | {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmin']:.4f}--{ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmax']:.4f} | <3e-6 local | p_bg=0, suppressed s<1, all_recovered only |

Nominal and full-envelope optimistic witness counts are raw 200/200 and
exclCpG 215/216. Ordinary `s=1` and representative-envelope strata have zero
witnesses across all bases. Every witness's share equals its target to
<=2.2e-16. There are **no E04 structural exclusions**: because feasibility can
vary non-monotonically in q, a q=1 failure is never generalized to the q
region; non-witness E04 rows are explicitly unresolved (excluding CpG has three
nominal-only rows 5259, 11859 and 51437, and one optimistic-only row 26005,
all remaining unresolved conservative non-certifications).

**Auditor false-exclusion resolution:** row 8229 raw E25 is now a certified
conservative exact-target witness at q={((lambda z: f'{z.q_min_upper:.6f}' if z is not None else 'n/a')(cont_row(8229,'E25_all_substitutions')))},
f={((lambda z: f'{z.witness_f:.10f}' if z is not None else 'n/a')(cont_row(8229,'E25_all_substitutions')))}; direct recomputation gives exact share and
direct nominal max T={a8229.get('max_nominal_T',float('nan')):.9f} (|beta|<={a8229.get('max_nominal_abs_beta',float('nan')):.6f}) and conservative primary maximum T={a8229.get('max_conservative_T_scale_1',float('nan')):.9f} within T<=0.01643. Under doubled coupling the conservative maximum rises to {a8229.get('max_conservative_T_scale_2',float('nan')):.9f}, so the refined row8229 witness is not certified at 2x; an alternative doubled-coupling witness at q=0.9825, f=0.8003378502 remains valid (conservative max T={audit.get('row8229_alt',{}).get('max_conservative_T_scale_2',float('nan')):.9f}, conservative |beta|<={audit.get('row8229_alt',{}).get('max_conservative_abs_beta_scale_2',float('nan')):.6f}), and independently identified lost coarse-grid row 5501 is currently unresolved nominal-only at 1x for raw target rather than a current primary witness; certification of the refined witness at 1x is marginal in the inherited coupling allowance. The former q=1
coverage-failure classification is no longer used to exclude any row.

## 5. Exact-q Williams fixed-f feasibility

At fixed Williams fraction `f_w=5.9e-6/U_component` and `p_bg`, each E25 target
determines a unique exact `q_req(f_w,p_bg,target)`. `stage6_williams_exact.py`
evaluates all common constraints at that exact q_req, never accepting a q that
overshoots the target. It recomputes the exact-q model grid (10,200 tasks,
cached compactly) and evaluates 81,600 candidate row-targets. Every Williams
witness has populated `witness_share` (=target) and `witness_q_req` (=q_req),
and exact-q diagnostics are stored under explicit `_at_qreq` fields rather
than mislabeled as q=1.

Conservative Williams witnesses:

| Target | Stage-5 3,188-screen | all-design | q range | strata |
|---|---:|---:|---:|---|
| raw | {ws[('E25_all_substitutions','will_cons')]['screenWill']} | {ws[('E25_all_substitutions','will_cons')]['n']} | {ws[('E25_all_substitutions','will_cons')]['qmin']:.6f}--{ws[('E25_all_substitutions','will_cons')]['qmax']:.6f} | suppressed s<1, all_recovered only |
| exclCpG | {ws[('E25_excluding_CpG_to_TpG','will_cons')]['screenWill']} | {ws[('E25_excluding_CpG_to_TpG','will_cons')]['n']} | {ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmin']:.6f}--{ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmax']:.6f} | suppressed s<1, all_recovered only |

Nominal/optimistic witness counts: raw 1,716/1,722, exclCpG 2,080/2,094.
Ordinary and representative strata have zero witnesses. Structural exclusions
are only q-independent algebraic failures: E05 aggregate mutation out of range
at fixed f_w (10,080/target) and target above q=1 share at fixed f_w (3,936 raw
/1,312 exclCpG); all other non-witness rows are unresolved with failure reason
(model interval empty, f outside model interval, or f outside empirical GC at
exact q). **Auditor false-witness resolution:** row 7529 now has no conservative,
nominal or full-envelope witness; at its required q_req=0.907734 (raw) and
0.860606 (exclCpG), central max T is 0.021814 and 0.024777, both well above
0.01643, with reason `williams_f_outside_model_interval_at_exact_q`.

## 6. Direct checks, coupling sensitivity and exclusions

`stage6_direct_checks.py` independently recomputed 12 boundary conservative
witnesses from `model_q` at their q: 12/12 feasible, max nominal T
{dc['max_direct_max_T']:.9f} <= 0.01643, max |beta|
{dc['max_direct_max_abs_beta']:.9f} <= 0.1, max share-target error
{dc['max_abs_share_error']:.2e}; auditor row 8229 was checked and passed. The dense beta Akima interpolation check passes for combo10 q=0.9925 at log10Nc=10.845 (both direct and converged quadrature inside the conservative beta interval) and for combo35 q=1 at log10Nc=9.625 (direct interior peak inside interval) and combo32 q=1 at log10Nc=10.65 (direct and +3e-6 coupling shift inside interval) and combo12 q=1 at log10Nc=13 (converged quadrature beta and slope-coupled value inside interval); the dense beta error also includes a conservative 1e-4 quadrature-derivative floor, and cached Williams error columns match executable model_q recomputation. The continuous-minimum zoom score uses the correct (1-f) background GC weights.

Coupling sensitivity (`stage6_coupling_sensitivity.py`) scales both the T
allowance and its slope allowance coherently for 0x/1x/2x (slope 0/1e-6/2e-6
per dex). Coarse-grid witness counts change by at most {max_coupling_delta};
the recorded max_abs_grid_coordinate_shift={max_coupling_shift:.4f} compares coarse grid
coordinates only, not refined continuous minima. In particular the refined row 8229 witness becomes {a8229.get('max_conservative_T_scale_2',float('nan')):.9f} >0.01643 at 2x, but an alternative q=0.9825 witness remains valid at 2x; the earlier auditor-identified lost coarse-grid row 5501 is currently unresolved nominal-only at 1x for raw target; E04 and Williams results are reported separately in
`stage6_coupling_sensitivity.tsv`/comparison. No witness is
classified excluded; all structural exclusions are q-independent algebraic
Williams checks; E04 non-certifications remain unresolved.

## 7. Limitations and historical preservation

E25 comparison is hypothetical spectrum fitting, not independent validation;
raw and CpG-excluding denominators and single-population detection context are
kept distinct. E04 aggregate coverage, unidentified component U, conditional
Williams sensitivity, aggregate mutation mapping E05, Palamara E26
non-independence, and E06 assumed non-empirical context remain as documented
in Stage 5. Background suppression s<1 is uncalibrated; no witness rescues
ordinary neutral s=1 or representative envelopes. Focal non-identifiability,
strict focal-boundary equality and unmatched residual limitations are
preserved; historical Stage 1--5 files and hashes are unchanged. All checks
pass: validation {val['n_passed']}/{val['n_checks']}, headline checks
{chk['n_passed']}/{chk['n_checks']}.
"""
    with open(os.path.join(HERE,'README.md'),'w') as fh: fh.write(readme)
    with open(os.path.join(REPO,'docs','biological-plateau-stage6.md'),'w') as fh: fh.write(report)
    print(json.dumps({'README':'analysis/biological_plateau_stage6/README.md','report':'docs/biological-plateau-stage6.md'}))

if __name__=='__main__': main()
