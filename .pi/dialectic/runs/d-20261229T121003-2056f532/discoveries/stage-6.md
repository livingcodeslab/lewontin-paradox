# Stage 6 discoveries: mutation-spectrum bounds and nested q feasibility

Run `d-20261229T121003-2056f532`, Stage 6 goal `myah7416-94fclo`.

**Plateau criterion and assumptions:** retained `T <= 0.01643` and `|beta| <= 0.1`
on the 4,002-point census grid `Nc=10^8..10^13` including exact endpoint
1,618,744,682, with Stage 2/3 conservative envelopes and the uncalibrated
conditional-slice coupling-transfer assumption (3e-6 T, 1e-6/dex slope,
baseline scale 1). Suppressed neutral backgrounds `s<1` remain uncalibrated
alternatives; no biological validation is claimed.

Primary artifacts: `analysis/biological_plateau_stage6/`,
`docs/biological-plateau-stage6.md`,
`analysis/biological_plateau_stage6/stage6_spectrum_bounds.json`,
`stage6_feasibility_classifications.tsv`,
`stage6_coupling_sensitivity.json`, `stage6_direct_witness_checks.json`.

## Findings

1. **Sharp symmetric spectrum ceiling is structural.** Writing
   `t=(2p_bg-1)^2`, background event factor is `r=1-t/3`, background
   GC-changing share is `2(1-t)/(3-t)`, and event-weighted background share
   `r*b=2(1-t)/3`. The mixture share
   `S(f,t,q)=[3fq+2(1-f)(1-t)]/[3-(1-f)t]` has
   `dS/dt=(1-f)(3fq-4-2f)/[3-(1-f)t]^2<0`; hence fixed-f extrema are
   `[3fq/(2+f), fq+(1-f)2/3]` and the global symmetric (`q=2/3`) range is
   `[0,2/3]`. Both E25 Icelandic de novo fractions,
   `520,763/618,192=0.84239686` and excluding CpG-to-TpG
   `407,157/504,586=0.80691299`, exceed 2/3 by 0.17573/0.14025, so the Stage 5
   discrepancy is structural under the audited mixture rather than an
   admissible-f or p_bg artifact. Numerical verification max error 3.33e-16
   (`stage6_spectrum_bounds.tsv/.json`).

2. **Nested q extension and exact symmetric recovery.** The hypothetical
   extension keeps total copying-component mutation rate fixed, sends fraction
   `q` cross-class equally to the two opposite bases and `1-q` to the other
   same-class base, and retains the background equations. Generalized class
   marginal has `beta_q=2M q mu`, `c=4M U delta`; within-class parameters are
   `b_S=M mu[2p(1-q)+q(1-p)]` and `b_W=M mu[2(1-p)(1-q)+q p]`. At `q=2/3` the
   recomputed q-grid matches stored Stage 2 T/beta/p_mean/T_err_base with max
   absolute differences 4.80e-9/9.23e-7/5.00e-13/4.72e-9 (medians
   2.37e-14/4.66e-12/2.55e-13/7.17e-15); 343 ordinary model-feasible cases and
   aggregate GC baseline `0.9853552148008142` reproduce to 4.6e-13. The q=2/3
   scan exactly recovers 37,424 model-feasible rows, 10,344 empirical
   containment rows, the 309 E04 common-f screen, 42 E05-lower exceptions,
   267 compatible configs with 57.14--59.55% calibrated-mixture prediction,
   and the 3,188 Williams screen with 339 E05-below rows.

3. **Minimum departures needed for E25 under common f and q.** On the
   recomputed coarse-plus-fine q grid (876,285 rows, no solver failures;
   brackets <=0.0025), all conservative E04 common-f witnesses are p_bg=0,
   suppressed `s<1`, all-recovered: 166 raw and 186 excluding-CpG inside the
   Stage 5 309 screen, and 195/215 all-design (29/29 additional rows outside
   that screen). E04 q ranges are 0.9425--0.9725 raw (departures
   0.2758--0.3058) and 0.9025--0.9700 excluding CpG (0.2358--0.3033); on the
   309 screen ranges are 0.9425--0.9475 and 0.9025--0.9125. Williams fixed-f
   conservative witnesses are 1,370 raw and 1,753 excluding-CpG in the Stage 5
   3,188 screen, and 1,810/2,234 all-design (q 0.91--0.995 raw, 0.8625--0.995
   excluding CpG); 440/481 additional Williams witnesses arise outside the
   original Stage 5 screen under q-dependent constraints. No ordinary `s=1` or
   representative-envelope row has a conservative, nominal or full-envelope
   optimistic witness. Fifteen independently recomputed boundary witnesses
   are all feasible: max nominal T 0.016411501 <=0.01643, max |beta|
   0.086360342 <=0.1, minimum share margin 6.96e-5
   (`stage6_direct_witness_checks.tsv/.json`).

4. **Uncertainty and exclusion discipline.** Switching Q uses generalized
   Jacobi spectral at low Nc, Stage-2 16,384-segment banded finite volume for
   symmetric and larger-beta states, and a singularity-factored finite-volume
   solver for small within-class beta; cross-method checks agree within 1.4e-7.
   Recomputed errors cover p-quadrature, switching quadrature/truncation,
   root-lambda sensitivity, interpolation and beta step. The inherited
   conditional-slice coupling allowance is explicitly held as a transfer
   assumption; scaling it 0x/1x/2x changes witness counts by at most one
   (0x gains one raw Williams config) and grid q by <=0.0025. Structural
   exclusions require identical coverage/E05/target-share failure across
   conservative, nominal and optimistic envelopes: E04 5,229/5,228 coverage +
   33 E05; Williams raw 222 E05 + 303 target-above-q1-share, exclCpG 222 + 138.
   No conservative witness is labeled excluded; nominal-only and full-envelope
   optimistic-only boundary rows are retained unresolved.

5. **Historical and scope preservation.** Source manifest hashes 15 Stage 2/3/5
   and provenance files unchanged. Historical focal non-identifiability,
   strict focal-boundary equality, unmatched residual `7,607,199,763` bases
   (frozen `7,534,432,461`, 177 directions), aggregate E04 vs unidentified
   component U, conditional Williams denominator sensitivity, uncalibrated
   suppression and E25 comparability limits (618,192 vs 504,586 denominators,
   single-population detection conditioning) are retained. E25 comparison is
   hypothetical spectrum fitting, not independent validation.

## Surprises

- The symmetric mixture maximum is exactly 2/3 for all admissible f and p_bg,
  not merely a range boundary at one parameter corner; both E25 observations
  exceed it, making the discrepancy structural without needing a q fit to
  establish it.
- The generalized q dynamics are non-smooth in numerical solution difficulty
  near q=1: within-class mutation beta can become small even at high Nc, where
  the unfactored Stage-2 FVM converges slowly and a naive Jacobi spectral
  expansion needs large N. Factoring the mutation-only singular weight
  `v^(beta-1)(1-v)^(beta-1)` out of the unknown removed that boundary
  singularity and gave fast convergence; factoring was required for credible
  q>0.93 results.
- The q extension makes 29/29 additional E04 and 440/481 additional Williams
  configurations feasible outside the original Stage 5 reported screens, yet
  still produces zero witnesses for ordinary neutral backgrounds or the
  representative envelope; it does not rescue those strata.
- All high-q minimum brackets required a second fine q recomputation around
  brackets; direct checks exposed that naive cubic interpolation in q near the
  steep q->1 endpoint could place a claimed witness below the true feasible
  threshold. Grid-only recomputed witnesses with <=0.0025 brackets removed
  that interpolation artifact.

## Open questions

- Is a spectrum-aware q extension biologically justified, or is E25
  cross-population/context-conditioned evidence insufficient to identify a
  copy-component q separately from mutation-context heterogeneity? The current
  q values are hypothetical feasibility parameters, not empirical estimates.
- Can tract-resolved, context-stratified mutation-spectrum measurements and
  independent component-U/coverage calibrations distinguish q from background
  spectrum, p_bg, and uncalibrated background suppression `s<1`?
- What empirical measurements could test the conditional-slice coupling-transfer
  allowance (currently 3e-6 T and 1e-6/dex slope) or replace it with a calibrated
  error model for generalized q dynamics?
- Do any of the 29/29 newly q-feasible E04 or 440/481 Williams configurations
  have independent biological support beyond the uncalibrated suppressed
  `s<1` all-recovered envelopes; ordinary neutral background witness rows
  remain zero.
- How should future work resolve focal annotation, conditional mixture mapping
  and the 7,607,199,763 unmatched residual bases without inferring focal
  composition from aggregate GC?
