# Biological plateau Stage 6: structural mutation-spectrum discrepancy and nested q feasibility

Dialectic run `d-20261229T121003-2056f532`, stage 6 (goal `myah7416-94fclo`).
This report documents the analytical spectrum bounds, the nested spectrum-aware
extension, symmetric recovery, solver/uncertainty justification and the
minimum-q feasibility results. It is model-relative and does not modify any
historical Stage 1--5 file.

## 1. Scope and inherited assumptions

The primary plateau criterion remains `T <= 0.01643` and `|beta| <= 0.1`
throughout the 4,002-point census grid `Nc=10^8..10^{13}` including the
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
f the sharp extrema are at `p_bg=1/2` (t=0, maximum) and `p_bg in {0,1}`
(t=1, minimum):

- `S_min(f,q)=3fq/(2+f)`, `S_max(f,q)=fq+(1-f)2/3`.
- Over an admissible common-f interval `[f_lo,f_hi]` and q>=2/3:
  `min=3 f_lo q/(2+f_lo)`, `max=f_hi q+(1-f_hi)2/3`.
- Over all `f,p_bg in [0,1]`: global range `[0, max(2/3,q)]`, becoming the
  sharp symmetric ceiling `[0,2/3]` at q=2/3.

Numerical verification over 101 f and 1,001 p points and all 20 coarse q values
has max error `3.33e-16` for the lower bound and
`0.00e+00` for the upper bound
(`stage6_spectrum_bounds.tsv/.json`).

### E25 observations compared separately

| Target | numerator/denominator | fraction | symmetric ceiling 2/3 | exceedance |
|---|---:|---:|---:|---:|
| E25 all substitutions | 520,763 / 618,192 | 0.84239686 (84.24%) | 0.66666667 | 0.17573019 |
| E25 excluding CpG-to-TpG | 407,157 / 504,586 | 0.80691299 (80.69%) | 0.66666667 | 0.14024633 |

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
calibrated-mixture prediction 57.14%--59.55%,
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
change by at most 1
(0x gains one raw Williams config), and grid q shifts are <= 0.0025.

## 5. Minimum-q departure results

Coarse q grid (20 values) plus fine q recomputation (0.0025 spacing around
brackets) produced 876285 recomputed rows with no solver failures.
Every reported witness lies at an explicitly recomputed q-grid point; the
preceding recomputed q is the lower bracket, and all final brackets are
<=0.0025 wide. All constraints use a common f and common q across E05
aggregate mutation rate, E04/Williams coverage, empirical GC containment, and
plateau/beta on all 4,002 points including 1,618,744,682.

### Conservative common-f/common-q witnesses

| Target | Screen | Stage 5 screen witness rows | All-design witness rows | q range | min departure from 2/3 | status summary |
|---|---|---:|---:|---:|---:|---|
| raw | E04 common-f | 166 | 195 | 0.942500--0.972500 | 0.275833--0.305833 | {'unresolved_no_witness_in_conservative_nominal_or_full_envelope': 48047, 'excluded_structural_e04_coverage_no_common_f': 5229, 'certified_conservative_witness': 195, 'excluded_structural_e05_mu_aggregate_no_common_f': 33} |
| raw | Williams fixed-f | 1370 | 1810 | 0.910000--0.995000 | 0.243333--0.328333 | {'unresolved_no_witness_in_conservative_nominal_or_full_envelope': 51168, 'certified_conservative_witness': 1810, 'excluded_target_above_max_share_at_q1_all_envelopes': 303, 'excluded_structural_williams_e05_mu_aggregate_out_of_range': 222, 'unresolved_conservative_non_certification_nominal_witness_exists': 1} |
| exclCpG | E04 common-f | 186 | 215 | 0.902500--0.970000 | 0.235833--0.303333 | {'unresolved_no_witness_in_conservative_nominal_or_full_envelope': 48028, 'excluded_structural_e04_coverage_no_common_f': 5228, 'certified_conservative_witness': 215, 'excluded_structural_e05_mu_aggregate_no_common_f': 33} |
| exclCpG | Williams fixed-f | 1753 | 2234 | 0.862500--0.995000 | 0.195833--0.328333 | {'unresolved_no_witness_in_conservative_nominal_or_full_envelope': 50907, 'certified_conservative_witness': 2234, 'excluded_structural_williams_e05_mu_aggregate_out_of_range': 222, 'excluded_target_above_max_share_at_q1_all_envelopes': 138, 'unresolved_conservative_non_certification_full_envelope_witness_exists': 2, 'unresolved_conservative_non_certification_nominal_witness_exists': 1} |

### Stratification and screen separation

- **E04 common-f coverage:** all conservative witnesses are p_bg=0,
  suppressed `s<1`, all-recovered rows; ordinary `s=1` and representative
  envelope have zero witnesses. The Stage 5 309-row screen contributes
  166 raw and
  186 excluding-CpG
  witnesses; 29/29 additional witnesses per target arise outside that original
  309 screen when q changes the copy-component constraints while retaining
  common f/q/E05/GC/plateau requirements.
- **Conditional Williams fixed-f sensitivity:** 1370
  and 1753 witnesses lie
  in the Stage 5 3,188-row screen, with
  440 and
  481 additional
  rows elsewhere under the same conditional comparable-denominator mapping.
  All are suppressed `s<1`, all_recovered; ordinary and representative strata
  remain zero. E04 and Williams are reported separately and not pooled.
- **Model-basis sensitivity:** nominal and full-envelope optimistic witness
  counts are 195/195
  (raw E04), 215/215
  (excluding-CpG E04), 1811/1811
  (raw Williams), and 2235/2237
  (excluding-CpG Williams); the conservative minimum-q values are stated in
  the table above.
- **Direct witness verification:** 15 selected boundary
  conservative witnesses were independently recomputed from `model_q` on the
  45-point grid and dense 4,002-point census; 15/15
  were feasible, with max nominal T 0.016411501 <=0.01643 and
  max nominal |beta| 0.086360342 <=0.1; minimum
  share margin 6.964e-05.

## 6. Certificates, exclusions and unresolved diagnoses

`stage6_feasibility_classifications.tsv` has 107,008 target-row records (53,504
Stage 5 configuration rows x 2 E25 targets) with conservative, nominal and
full-envelope optimistic statuses. Non-certification is never called an
exclusion:

- Structural exclusions require the same coverage/E05/target-share failure
  across conservative, nominal and optimistic envelopes:
  - E04 raw: 5229
    coverage + 33
    E05 certificates; excluding-CpG:
    5228
    + 33.
  - Williams raw: 222
    E05 + 303
    target-above-q1-share certificates; excluding-CpG:
    222
    + 138.
- All remaining non-witness rows are unresolved conservative non-certifications
  (explicitly retaining nominal/full-envelope-only boundary cases; e.g.
  Williams raw has 1
  nominal-only and 0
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
- All automated checks pass: validation 48/48,
  headline checks 51/51; reproducible artifacts
  and evidence hashes are recorded in `stage6_evidence.json`.
