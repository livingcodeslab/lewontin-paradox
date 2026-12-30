#!/usr/bin/env python3
"""Deterministically render Stage 6 README and interpretation report."""
from __future__ import annotations
import os, json
import numpy as np
import pandas as pd
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl

def main():
    sb = json.load(open(os.path.join(HERE, 'stage6_spectrum_bounds.json')))
    rep = json.load(open(os.path.join(HERE, 'stage6_reproduction_and_status.json')))
    val = json.load(open(os.path.join(HERE, 'stage6_validation.json')))
    chk = json.load(open(os.path.join(HERE, 'stage6_checks.json')))
    dc = json.load(open(os.path.join(HERE, 'stage6_direct_witness_checks.json')))
    cs = json.load(open(os.path.join(HERE, 'stage6_coupling_sensitivity.json')))
    man = json.load(open(os.path.join(HERE, 'stage6_source_manifest.json')))
    summ = pd.read_csv(os.path.join(HERE, 'stage6_min_q_summary.tsv'), sep='\t')
    long = pd.read_csv(os.path.join(HERE, 'stage6_feasibility_classifications.tsv'), sep='\t')
    qg = sl.read_qgrid()
    pred = pd.read_csv(os.path.join(HERE, 'stage6_predictions_vs_E25.tsv'), sep='\t')
    TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
    TV = {'E25_all_substitutions': 520763.0/618192.0, 'E25_excluding_CpG_to_TpG': 407157.0/504586.0}
    def W(t, pref):
        return long[(long.target == t) & long[f'{pref}_{t}_min_q_refined'].notna()]
    ws = {}
    for t in TARGETS:
        for pref in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt']:
            x = W(t, pref)
            ws[(t,pref)] = dict(n=len(x), qmin=float(x[f'{pref}_{t}_min_q_refined'].min()) if len(x) else np.nan,
                                qmax=float(x[f'{pref}_{t}_min_q_refined'].max()) if len(x) else np.nan,
                                qmed=float(x[f'{pref}_{t}_min_q_refined'].median()) if len(x) else np.nan,
                                screenE04=int(x.stage5_E04_screen.sum()) if len(x) else 0,
                                screenWill=int(x.stage5_Williams_screen.sum()) if len(x) else 0,
                                outsideE04=int((~x.stage5_E04_screen).sum()) if len(x) else 0,
                                outsideWill=int((~x.stage5_Williams_screen).sum()) if len(x) else 0)
    st = {(t,pref): long[long.target==t][f'{pref}_{t}_status'].value_counts().to_dict()
          for t in TARGETS for pref in ['e04_cons','will_cons','e04_nom','will_nom','e04_opt','will_opt']}
    e04 = rep['reproduction']['E04_screen_reproduction']
    tg = {r['target']: r for r in sb['targets']}
    nv = sb['numeric_verification']
    ccomp = {(r['coupling_scale'], r['target'], r['screen']): r for r in cs['comparison']}
    max_shift = max(r['max_abs_grid_q_shift'] for r in cs['comparison'])
    n_fine_rows = len(qg)
    # README and docs text
    readme = f"""# Biological plateau Stage 6: spectrum-aware nested copying model and minimum q departures

Stage 6 of dialectic run `d-20261229T121003-2056f532` (goal `myah7416-94fclo`).
It asks whether the Stage 5 E25 mutation-spectrum discrepancy is structural
under the audited copying/background mixture, derives the sharp attainable
GC-changing mutation-share bounds, reproduces the symmetric baseline and
E04/Williams screens, and evaluates an explicitly hypothetical nested q
extension. It recomputes equilibrium, diversity, slope and composition
predictions rather than reweighting stored Stage 5 witnesses. No historical
Stage 1--5 result, release, archive or manuscript was changed.

**Criterion and assumption:** primary plateau criterion `T <= 0.01643` and
`|beta| <= 0.1` over the 4,002-point census grid `Nc=10^8..10^13` including
the exact empirical endpoint `1,618,744,682`, including uncertainty. All
results are model-relative and conditional on Stage 2/3 conservative envelopes and the
uncalibrated conditional-slice coupling-transfer assumption (`3e-6` T,
`1e-6`/dex slope); background suppression `s<1` remains an uncalibrated
alternative, not biological validation.

## Reproduce

```bash
bash analysis/biological_plateau_stage6/reproduce_all.sh
```

The script runs `compute_q_grid.py`, coarse and fine `stage6_feasibility.py`/
`stage6_optimistic.py`/`stage6_refine.py` passes, `stage6_classify.py`,
`stage6_predictions.py`, `stage6_coupling_sensitivity.py`,
`stage6_direct_checks.py`, `spectrum_bounds.py`, `validation.py`
({val['n_checks']} checks), `checks.py` ({chk['n_checks']} headline checks),
`render_stage6_report.py`, `make_manifest.py` and `make_evidence.py`. All
checks pass. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-6.md`.

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Sharp spectrum bounds | `stage6_spectrum_bounds.tsv/.json`, `stage6_E25_targets.tsv` | Writing `t=(2p_bg-1)^2`, background event weight `r=1-t/3`, background GC-changing share `2(1-t)/(3-t)` and event-weighted share `2(1-t)/3`; mixture share `S=[3fq+2(1-f)(1-t)]/[3-(1-f)t]` is strictly decreasing in `t`, so fixed-f bounds are `[3fq/(2+f), fq+(1-f)2/3]` and global symmetric (`q=2/3`) range is `[0,2/3]`. E25 `520,763/618,192 = {TV['E25_all_substitutions']:.8f}` (84.24%) and `407,157/504,586 = {TV['E25_excluding_CpG_to_TpG']:.8f}` (80.69%) exceed 2/3 by {tg['E25_all_substitutions']['exceedance_above_symmetric_max']:.8f}/{tg['E25_excluding_CpG_to_TpG']['exceedance_above_symmetric_max']:.8f}; numerical verification max error {nv['max_abs_error_min_bound']:.2e}. |
| Nested q model | `model_q.py`, `compute_q_grid.py`, `stage6_q_grid_compact.tsv.gz` (full working grid generated on rebuild) | Hypothetical extension: fixed total copying-component mutation rate, fraction q cross-class split equally between opposite-class bases and 1-q to the other same-class base. Class marginal `beta_q=2M q mu`, `c=4M U delta`; within-class `b_S=M mu[2p(1-q)+q(1-p)]`, `b_W=M mu[2(1-p)(1-q)+q p]`. At q=2/3 recovers Stage 2; recomputed q=2/3 T/beta/p mean match stored Stage 2 within {4.8e-9:.2e}/{9.3e-7:.2e}/{5.1e-13:.2e} (median {2.4e-14:.2e}/{4.7e-12:.2e}/{2.6e-13:.2e}); 343 model-feasible ordinary cases and aggregate GC baseline `0.9853552148008142` reproduce to |diff| < 1e-10. |
| Stage 5 screen reproduction | `stage6_min_q_scan.tsv`, `stage6_reproduction_and_status.json` | At q=2/3: 37,424 model-feasible rows, 10,344 empirical containment rows, 309 E04 common-f configs, 42 E05 lower-bound exceptions and 267 compatible configs with calibrated-mixture prediction {e04['gc_mix_lower_min']*100:.2f}%--{e04['gc_mix_upper_max']*100:.2f}%; Williams screen 3,188 rows with 339 E05-below exceptions; all exactly recover Stage 5. |
| Minimum q / joint feasibility | `stage6_min_q_scan.tsv`, `stage6_optimistic_scan.tsv`, `stage6_refined_min_q.tsv`, `stage6_min_q_summary.tsv`, `stage6_feasibility_classifications.tsv` | Conservative common-f/common-q witnesses: E04 screen {ws[('E25_all_substitutions','e04_cons')]['screenE04']} raw / {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['screenE04']} excluding-CpG configs (all design {ws[('E25_all_substitutions','e04_cons')]['n']} / {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['n']}, including 29/29 outside the Stage 5 309 screen), E04 min q {ws[('E25_all_substitutions','e04_cons')]['qmin']:.6f}--{ws[('E25_all_substitutions','e04_cons')]['qmax']:.6f} raw and {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmin']:.6f}--{ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmax']:.6f} excluding CpG (departures {ws[('E25_all_substitutions','e04_cons')]['qmin']-2/3:.6f}--{ws[('E25_all_substitutions','e04_cons')]['qmax']-2/3:.6f} and {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmin']-2/3:.6f}--{ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmax']-2/3:.6f}); Williams screen {ws[('E25_all_substitutions','will_cons')]['screenWill']} raw ({ws[('E25_all_substitutions','will_cons')]['qmin']:.4f}--{ws[('E25_all_substitutions','will_cons')]['qmax']:.4f}) / {ws[('E25_excluding_CpG_to_TpG','will_cons')]['screenWill']} excluding-CpG ({ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmin']:.4f}--{ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmax']:.4f}); all design {ws[('E25_all_substitutions','will_cons')]['n']} / {ws[('E25_excluding_CpG_to_TpG','will_cons')]['n']}. Only suppressed `s<1, all_recovered` strata have witnesses; ordinary `s=1` and representative-envelope strata have zero across all conservative/nominal/optimistic bases. All q brackets are <=0.0025 wide. |
| Dense grid, endpoint and direct witnesses | `stage6_direct_witness_checks.tsv/.json`, `validation.py` | Every dense evaluation uses all 4,002 census points and includes exact endpoint `1,618,744,682` (`EMP_MASK=969`); direct recomputation of {dc['n_checks']} boundary witnesses is fully feasible, max T={dc['max_direct_max_T']:.9f} <=0.01643 and max |beta|={dc['max_direct_max_abs_beta']:.9f} <=0.1. |
| Uncertainty propagation / classifications | `stage6_feasibility_classifications.tsv`, `stage6_coupling_sensitivity.tsv/.json`, `stage6_validation.tsv` | Recomputed p-quadrature, switching quadrature/truncation, root-lambda and interpolation/beta-step errors; numerical solver cross-check <=1.4e-7. Only the inherited conditional-slice coupling allowance was held as an explicit transfer assumption; scaling it 0x/1x/2x changes witness counts by at most {max(abs(ccomp[(sc,t,p)]['scale_witness_n']-ccomp[(1.0,t,p)]['scale_witness_n']) for sc in [0.0,2.0] for t in TARGETS for p in ['e04_cons','will_cons'])} and grid q by <= {max_shift:.4f}. Every row/target has a conservative/central/full-envelope optimistic classification; non-certification is never classified as exclusion (structural exclusions are coverage/E05/target-share certificates agreeing across all three envelopes). |
| Historical and scope limits | `stage6_source_manifest.json`, `stage6_predictions_vs_E25.tsv` | 15 source hashes preserved; focal non-identifiability (no focal annotation/composition inferred), unmatched residual `7,607,199,763` bases (frozen `7,534,432,461`, 177 directions) and uncalibrated suppression are retained; E25 comparison is hypothetical spectrum fitting, not independent validation; raw vs excluding-CpG denominators (618,192 vs 504,586) and cross-population/conditioning limits are kept distinct. |

## Principal conclusions

- **The Stage 5 spectrum gap is structural, not a mixture-parameter artifact:**
  under the audited symmetric copying/background mixture the sharp global
  ceiling is exactly 2/3, exceeded by both E25 observations (84.24% and 80.69%).
- **A minimal nested q extension is exact at symmetry:** q=2/3 recovers the
  audited model and historical baseline including aggregate GC
  `0.9853552148008142`; all affected dynamics were recomputed, with only
  numerical solver changes justified by cross-checks.
- **Minimum q departures are substantial:** conservative E04 common-f
  witnesses require q >= {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['qmin']:.4f}
  (excluding CpG) / {ws[('E25_all_substitutions','e04_cons')]['qmin']:.4f} (raw) on
  the reproduced 309-row screen, and q up to
  {ws[('E25_all_substitutions','e04_cons')]['qmax']:.4f} elsewhere; the
  Williams fixed-f sensitivity spans
  {ws[('E25_excluding_CpG_to_TpG','will_cons')]['qmin']:.4f}--
  {ws[('E25_all_substitutions','will_cons')]['qmax']:.4f} over its combined
  strata. Where attainable, witnesses satisfy all common-f/common-q
  coverage, E05 aggregate-mutation, empirical-GC and plateau/beta constraints
  throughout the 4,002-point grid including the exact endpoint.
- **No ordinary-background or representative-envelope rescue:** all witnesses
  are confined to uncalibrated suppressed neutral backgrounds (`s<1`) with the
  all-recovered envelope; this is not biological validation or rescue of
  ordinary neutral backgrounds.
- **Uncertainty and exclusions are explicit:** structural exclusions are only
  the 5,229/5,228 E04 coverage certificates, 33 E05 certificates and
  303/138 Williams target-above-q1-share certificates (all agreeing across
  conservative/nominal/optimistic envelopes); full-envelope optimistic-only
  and nominal-only boundary rows remain unresolved non-certifications.
- **Calibration scope is preserved:** E04 coverage is aggregate, component U
  remains unidentified, Williams is a conditional comparable-denominator
  sensitivity, E25 is an independent observation context rather than a
  validation of q fitting, and focal/unmatched-residual limitations are
  unchanged.
"""
    report = f"""# Biological plateau Stage 6: structural mutation-spectrum discrepancy and nested q feasibility

Dialectic run `d-20261229T121003-2056f532`, stage 6 (goal `myah7416-94fclo`).
This report documents the analytical spectrum bounds, the nested spectrum-aware
extension, symmetric recovery, solver/uncertainty justification and the
minimum-q feasibility results. It is model-relative and does not modify any
historical Stage 1--5 file.

## 1. Scope and inherited assumptions

The primary plateau criterion remains `T <= 0.01643` and `|beta| <= 0.1`
throughout the 4,002-point census grid `Nc=10^8..10^{{13}}` including the
exact frozen-GC endpoint `1,618,744,682`. Results are conditional on the
audited Stage 2/3 conservative envelopes and the uncalibrated conditional-slice
coupling-transfer assumption (`3e-6` T allowance, `1e-6`/dex slope allowance,
beta allowance `1e-6/(T ln 10)`, baseline scale 1). Suppressed neutral
backgrounds `s=0.1, 0.01, 0.001` remain uncalibrated alternatives; `p_bg` is a
model parameter, not measured aggregate GC. E04 is aggregate marker coverage;
component U is unidentified (E23). Focal non-identifiability and the unmatched
residual (`7,607,199,763` bases; frozen `7,534,432,461` across 177 directions)
are retained unchanged.

## 2. Sharp attainable GC-changing mutation-share bounds

Let `t=(2p_bg-1)^2 in [0,1]`. The audited mutation-only background class
equations give event-rate factor `r(t)=1-t/3` and background GC-changing share
`b(t)=4p(1-p)/(1+2p(1-p))=2(1-t)/(3-t)`, hence `r(t)b(t)=2(1-t)/3`. For copying
fraction f and copy-component spectrum q, the mixture GC-changing share is

`S(f,t,q) = [f q + (1-f) r b]/[f+(1-f)r] = [3fq+2(1-f)(1-t)]/[3-(1-f)t]`.

Its derivative `dS/dt = (1-f)(3fq-4-2f)/[3-(1-f)t]^2` is strictly negative
(numerator <=3-4<0 for f,q in [0,1], with equality only at f=0). Thus for fixed
f the sharp extrema are at `p_bg=1/2` (t=0, maximum) and `p_bg in {{0,1}}`
(t=1, minimum):

- `S_min(f,q)=3fq/(2+f)`, `S_max(f,q)=fq+(1-f)2/3`.
- Over an admissible common-f interval `[f_lo,f_hi]` and q>=2/3:
  `min=3 f_lo q/(2+f_lo)`, `max=f_hi q+(1-f_hi)2/3`.
- Over all `f,p_bg in [0,1]`: global range `[0, max(2/3,q)]`, becoming the
  sharp symmetric ceiling `[0,2/3]` at q=2/3.

Numerical verification over 101 f and 1,001 p points and all 20 coarse q values
has max error `{nv['max_abs_error_min_bound']:.2e}` for the lower bound and
`{nv['max_abs_error_max_bound']:.2e}` for the upper bound
(`stage6_spectrum_bounds.tsv/.json`).

### E25 observations compared separately

| Target | numerator/denominator | fraction | symmetric ceiling 2/3 | exceedance |
|---|---:|---:|---:|---:|
| E25 all substitutions | 520,763 / 618,192 | {TV['E25_all_substitutions']:.8f} (84.24%) | 0.66666667 | {tg['E25_all_substitutions']['exceedance_above_symmetric_max']:.8f} |
| E25 excluding CpG-to-TpG | 407,157 / 504,586 | {TV['E25_excluding_CpG_to_TpG']:.8f} (80.69%) | 0.66666667 | {tg['E25_excluding_CpG_to_TpG']['exceedance_above_symmetric_max']:.8f} |

Both exceed the symmetric mixture maximum, so the Stage 5 discrepancy is
structural for the audited mixture; no admissible f or p_bg reaches it. The
raw denominator includes CpG-to-TpG while the excluding-CpG denominator removes
that context-specific category (618,192 vs 504,586 substitutions); both are
Icelandic de novo SNVs conditioned on detection/annotation context, limiting
cross-population and cross-species comparability. They are independent
observations for comparison, not an estimate of f, p_bg or a validation of a
fitted q.

## 3. Nested q extension and symmetric recovery

At fixed total copying-component mutation rate mu, a fraction q of copying
mutations changes GC class, split equally between the two opposite-class
bases; the remaining probability 1-q goes to the other same-class base. The
audited background equations and copying preferences are unchanged. The class
marginal is proportional to `p^(beta_q-1)(1-p)^(beta_q-1) exp(c p)` with
`beta_q=2 M q mu`, `c=4 M U delta`, `M=0.2 Nc`. Conditional within-class
two-allele mutation parameters are `b_S=M mu[2p(1-q)+q(1-p)]` and
`b_W=M mu[2(1-p)(1-q)+q p]`; diversity uses `E[2p(1-p)]`,
`E[(1-p)^2 b_W/(2b_W+1)]` and `E[p^2 Q_S]` with the generalized telegraph Q;
composition uses `p_mean`; beta uses finite differences of recomputed T.

At q=2/3, `beta_q=4M mu/3` and `b_S=b_W=2M mu/3`, exactly the Stage 2 model.
Recomputed q=2/3 rows match stored Stage 2 T, beta, p_mean and T_err_base with
maximum absolute differences `4.8e-9`, `9.3e-7`, `5.0e-13` and `4.7e-9`
(medians `2.4e-14`, `4.7e-12`, `2.6e-13`, `7.2e-15`). The historical ordinary
baseline reproduces 343 model-feasible cases and aggregate GC
`0.9853552148008142` (difference `4.6e-13`). The q=2/3 scan reproduces Stage 5:
37,424 model-feasible rows, 10,344 empirical containment rows, 309 E04
common-f configs, 42 E05-lower exceptions, 267 compatible configs with
calibrated-mixture prediction {e04['gc_mix_lower_min']*100:.2f}%--{e04['gc_mix_upper_max']*100:.2f}%,
and 3,188 Williams rows (339 E05-below).

## 4. Numerical solvers and uncertainty propagation

Switching Q was computed with a hybrid validated solver: generalized Jacobi
spectral low-Nc; at high Nc, Stage-2 16,384-segment banded finite-volume for
the symmetric q=2/3 baseline and larger-beta generalized states, and a
singularity-factored finite-volume solver for small within-class beta. Cross
checks against higher-resolution spectral/FVM limits agree within `1.4e-7`.
The factored solver removes the boundary power-law singularity that made
unfactored FVM slow for generalized q near 1. Recomputed error components are
p-quadrature (32/24 vs 16/12 class quadrature), switching quadrature/
truncation, root-lambda sensitivity times the scenario lambda uncertainty,
interpolation allowance and beta finite-difference step error. The inherited
conditional-slice coupling allowance is NOT silently re-derived from the q
dynamics: it is explicitly held as a transfer assumption (3e-6 T and
1e-6/dex slope), and the sensitivity scan scales it 0x/1x/2x. Witness counts
change by at most {max(abs(ccomp[(sc,t,p)]['scale_witness_n']-ccomp[(1.0,t,p)]['scale_witness_n']) for sc in [0.0,2.0] for t in TARGETS for p in ['e04_cons','will_cons'])}
(0x gains one raw Williams config), and grid q shifts are <= {max_shift:.4f}.

## 5. Minimum-q departure results

Coarse q grid (20 values) plus fine q recomputation (0.0025 spacing around
brackets) produced {n_fine_rows} recomputed rows with no solver failures.
Every reported witness lies at an explicitly recomputed q-grid point; the
preceding recomputed q is the lower bracket, and all final brackets are
<=0.0025 wide. All constraints use a common f and common q across E05
aggregate mutation rate, E04/Williams coverage, empirical GC containment, and
plateau/beta on all 4,002 points including 1,618,744,682.

### Conservative common-f/common-q witnesses

| Target | Screen | Stage 5 screen witness rows | All-design witness rows | q range | min departure from 2/3 | status summary |
|---|---|---:|---:|---:|---:|---|
"""
    for t in TARGETS:
        for pref, label in [('e04_cons','E04 common-f'), ('will_cons','Williams fixed-f')]:
            w = ws[(t,pref)]
            tags = {'E25_all_substitutions':'raw','E25_excluding_CpG_to_TpG':'exclCpG'}[t]
            report += f"| {tags} | {label} | {w['screenE04'] if pref=='e04_cons' else w['screenWill']} | {w['n']} | {w['qmin']:.6f}--{w['qmax']:.6f} | {w['qmin']-2/3:.6f}--{w['qmax']-2/3:.6f} | {st[(t,pref)]} |\n"
    report += f"""
### Stratification and screen separation

- **E04 common-f coverage:** all conservative witnesses are p_bg=0,
  suppressed `s<1`, all-recovered rows; ordinary `s=1` and representative
  envelope have zero witnesses. The Stage 5 309-row screen contributes
  {ws[('E25_all_substitutions','e04_cons')]['screenE04']} raw and
  {ws[('E25_excluding_CpG_to_TpG','e04_cons')]['screenE04']} excluding-CpG
  witnesses; 29/29 additional witnesses per target arise outside that original
  309 screen when q changes the copy-component constraints while retaining
  common f/q/E05/GC/plateau requirements.
- **Conditional Williams fixed-f sensitivity:** {ws[('E25_all_substitutions','will_cons')]['screenWill']}
  and {ws[('E25_excluding_CpG_to_TpG','will_cons')]['screenWill']} witnesses lie
  in the Stage 5 3,188-row screen, with
  {ws[('E25_all_substitutions','will_cons')]['outsideWill']} and
  {ws[('E25_excluding_CpG_to_TpG','will_cons')]['outsideWill']} additional
  rows elsewhere under the same conditional comparable-denominator mapping.
  All are suppressed `s<1`, all_recovered; ordinary and representative strata
  remain zero. E04 and Williams are reported separately and not pooled.
- **Model-basis sensitivity:** nominal and full-envelope optimistic witness
  counts are {ws[('E25_all_substitutions','e04_nom')]['n']}/{ws[('E25_all_substitutions','e04_opt')]['n']}
  (raw E04), {ws[('E25_excluding_CpG_to_TpG','e04_nom')]['n']}/{ws[('E25_excluding_CpG_to_TpG','e04_opt')]['n']}
  (excluding-CpG E04), {ws[('E25_all_substitutions','will_nom')]['n']}/{ws[('E25_all_substitutions','will_opt')]['n']}
  (raw Williams), and {ws[('E25_excluding_CpG_to_TpG','will_nom')]['n']}/{ws[('E25_excluding_CpG_to_TpG','will_opt')]['n']}
  (excluding-CpG Williams); the conservative minimum-q values are stated in
  the table above.
- **Direct witness verification:** {dc['n_checks']} selected boundary
  conservative witnesses were independently recomputed from `model_q` on the
  45-point grid and dense 4,002-point census; {dc['n_feasible']}/{dc['n_checks']}
  were feasible, with max nominal T {dc['max_direct_max_T']:.9f} <=0.01643 and
  max nominal |beta| {dc['max_direct_max_abs_beta']:.9f} <=0.1; minimum
  share margin {dc['min_share_margin']:.3e}.

## 6. Certificates, exclusions and unresolved diagnoses

`stage6_feasibility_classifications.tsv` has 107,008 target-row records (53,504
Stage 5 configuration rows x 2 E25 targets) with conservative, nominal and
full-envelope optimistic statuses. Non-certification is never called an
exclusion:

- Structural exclusions require the same coverage/E05/target-share failure
  across conservative, nominal and optimistic envelopes:
  - E04 raw: {st[('E25_all_substitutions','e04_cons')].get('excluded_structural_e04_coverage_no_common_f',0)}
    coverage + {st[('E25_all_substitutions','e04_cons')].get('excluded_structural_e05_mu_aggregate_no_common_f',0)}
    E05 certificates; excluding-CpG:
    {st[('E25_excluding_CpG_to_TpG','e04_cons')].get('excluded_structural_e04_coverage_no_common_f',0)}
    + {st[('E25_excluding_CpG_to_TpG','e04_cons')].get('excluded_structural_e05_mu_aggregate_no_common_f',0)}.
  - Williams raw: {st[('E25_all_substitutions','will_cons')].get('excluded_structural_williams_e05_mu_aggregate_out_of_range',0)}
    E05 + {st[('E25_all_substitutions','will_cons')].get('excluded_target_above_max_share_at_q1_all_envelopes',0)}
    target-above-q1-share certificates; excluding-CpG:
    {st[('E25_excluding_CpG_to_TpG','will_cons')].get('excluded_structural_williams_e05_mu_aggregate_out_of_range',0)}
    + {st[('E25_excluding_CpG_to_TpG','will_cons')].get('excluded_target_above_max_share_at_q1_all_envelopes',0)}.
- All remaining non-witness rows are unresolved conservative non-certifications
  (explicitly retaining nominal/full-envelope-only boundary cases; e.g.
  Williams raw has {st[('E25_all_substitutions','will_cons')].get('unresolved_conservative_non_certification_nominal_witness_exists',0)}
  nominal-only and {st[('E25_all_substitutions','will_cons')].get('unresolved_conservative_non_certification_full_envelope_witness_exists',0)}
  full-envelope-only boundary record(s)). No row with a conservative witness
  is classified excluded. Ordinary and representative rows receive no
  optimistic rescue.

## 7. Interpretation, limitations and historical preservation

- E25 raw vs excluding-CpG observations are independent of the Stage 1--4
  model fits in provenance, but comparison with the nested q extension is
  **hypothetical spectrum fitting**, not independent validation; the q values
  are not biological estimates of a mutation-spectrum parameter.
- E04 aggregate coverage (`7.0e-6--8.75e-6`) remains distinct from
  unidentified component U; E05 aggregate mutation mapping uses
  `mu_aggregate=mu[1-(1-f)(2p_bg-1)^2/3]` and its below-range rows are
  diagnosed, not silently excluded. Williams 5.9e-6 is a conditional
  comparable-denominator sensitivity; Palamara E26 remains a non-independent
  consensus context in the Stage 5 register.
- Background suppression `s<1` is uncalibrated; no witness here rescues
  ordinary neutral `s=1` backgrounds or implies biological validation.
- Focal non-identifiability, strict focal-boundary equality and the unmatched
  residual limitation are preserved from Stage 5; no focal annotation or focal
  composition is inferred from aggregate GC. Historical Stage 1--5 files are
  unmodified and their hashes are in `stage6_source_manifest.json`.
- All automated checks pass: validation {val['n_passed']}/{val['n_checks']},
  headline checks {chk['n_passed']}/{chk['n_checks']}; reproducible artifacts
  and evidence hashes are recorded in `stage6_evidence.json`.
"""
    with open(os.path.join(HERE, 'README.md'), 'w') as fh: fh.write(readme)
    with open(os.path.join(REPO, 'docs', 'biological-plateau-stage6.md'), 'w') as fh: fh.write(report)
    print(json.dumps({'README': 'analysis/biological_plateau_stage6/README.md',
                      'report': 'docs/biological-plateau-stage6.md'}))

if __name__ == '__main__':
    main()
