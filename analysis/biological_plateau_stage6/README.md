# Biological plateau Stage 6: spectrum-aware nested copying model and minimum q departures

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
(48 checks), `checks.py` (51 headline checks),
`render_stage6_report.py`, `make_manifest.py` and `make_evidence.py`. All
checks pass. Required discovery note:
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-6.md`.

## Key artifacts and findings

| Area | Files | Key results |
|---|---|---|
| Sharp spectrum bounds | `stage6_spectrum_bounds.tsv/.json`, `stage6_E25_targets.tsv` | Writing `t=(2p_bg-1)^2`, background event weight `r=1-t/3`, background GC-changing share `2(1-t)/(3-t)` and event-weighted share `2(1-t)/3`; mixture share `S=[3fq+2(1-f)(1-t)]/[3-(1-f)t]` is strictly decreasing in `t`, so fixed-f bounds are `[3fq/(2+f), fq+(1-f)2/3]` and global symmetric (`q=2/3`) range is `[0,2/3]`. E25 `520,763/618,192 = 0.84239686` (84.24%) and `407,157/504,586 = 0.80691299` (80.69%) exceed 2/3 by 0.17573019/0.14024633; numerical verification max error 3.33e-16. |
| Nested q model | `model_q.py`, `compute_q_grid.py`, `stage6_q_grid_compact.tsv.gz` (full working grid generated on rebuild) | Hypothetical extension: fixed total copying-component mutation rate, fraction q cross-class split equally between opposite-class bases and 1-q to the other same-class base. Class marginal `beta_q=2M q mu`, `c=4M U delta`; within-class `b_S=M mu[2p(1-q)+q(1-p)]`, `b_W=M mu[2(1-p)(1-q)+q p]`. At q=2/3 recovers Stage 2; recomputed q=2/3 T/beta/p mean match stored Stage 2 within 4.80e-09/9.30e-07/5.10e-13 (median 2.40e-14/4.70e-12/2.60e-13); 343 model-feasible ordinary cases and aggregate GC baseline `0.9853552148008142` reproduce to |diff| < 1e-10. |
| Stage 5 screen reproduction | `stage6_min_q_scan.tsv`, `stage6_reproduction_and_status.json` | At q=2/3: 37,424 model-feasible rows, 10,344 empirical containment rows, 309 E04 common-f configs, 42 E05 lower-bound exceptions and 267 compatible configs with calibrated-mixture prediction 57.14%--59.55%; Williams screen 3,188 rows with 339 E05-below exceptions; all exactly recover Stage 5. |
| Minimum q / joint feasibility | `stage6_min_q_scan.tsv`, `stage6_optimistic_scan.tsv`, `stage6_refined_min_q.tsv`, `stage6_min_q_summary.tsv`, `stage6_feasibility_classifications.tsv` | Conservative common-f/common-q witnesses: E04 screen 166 raw / 186 excluding-CpG configs (all design 195 / 215, including 29/29 outside the Stage 5 309 screen), E04 min q 0.942500--0.972500 raw and 0.902500--0.970000 excluding CpG (departures 0.275833--0.305833 and 0.235833--0.303333); Williams screen 1370 raw (0.9100--0.9950) / 1753 excluding-CpG (0.8625--0.9950); all design 1810 / 2234. Only suppressed `s<1, all_recovered` strata have witnesses; ordinary `s=1` and representative-envelope strata have zero across all conservative/nominal/optimistic bases. All q brackets are <=0.0025 wide. |
| Dense grid, endpoint and direct witnesses | `stage6_direct_witness_checks.tsv/.json`, `validation.py` | Every dense evaluation uses all 4,002 census points and includes exact endpoint `1,618,744,682` (`EMP_MASK=969`); direct recomputation of 15 boundary witnesses is fully feasible, max T=0.016411501 <=0.01643 and max |beta|=0.086360342 <=0.1. |
| Uncertainty propagation / classifications | `stage6_feasibility_classifications.tsv`, `stage6_coupling_sensitivity.tsv/.json`, `stage6_validation.tsv` | Recomputed p-quadrature, switching quadrature/truncation, root-lambda and interpolation/beta-step errors; numerical solver cross-check <=1.4e-7. Only the inherited conditional-slice coupling allowance was held as an explicit transfer assumption; scaling it 0x/1x/2x changes witness counts by at most 1 and grid q by <= 0.0025. Every row/target has a conservative/central/full-envelope optimistic classification; non-certification is never classified as exclusion (structural exclusions are coverage/E05/target-share certificates agreeing across all three envelopes). |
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
  witnesses require q >= 0.9025
  (excluding CpG) / 0.9425 (raw) on
  the reproduced 309-row screen, and q up to
  0.9725 elsewhere; the
  Williams fixed-f sensitivity spans
  0.8625--
  0.9950 over its combined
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
