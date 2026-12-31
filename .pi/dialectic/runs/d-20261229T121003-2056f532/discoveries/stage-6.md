# Stage 6 discoveries: mutation-spectrum bounds and nested q feasibility (final rework)

Run `d-20261229T121003-2056f532`, Stage 6 goal `myah7416-94fclo`.

**Criterion and assumptions:** `T <= 0.01643` and `|beta| <= 0.1` on the
4,002-point census grid `Nc=10^8..10^13` including exact endpoint
1,618,744,682, including uncertainty. All results are model-relative,
conditional on Stage 2/3 conservative envelopes and the uncalibrated
conditional-slice coupling-transfer assumption (`3e-6` T, `1e-6`/dex slope,
scaled coherently in sensitivity). Suppressed backgrounds `s<1` are
uncalibrated alternatives; no biological validation is claimed.

Primary files: `analysis/biological_plateau_stage6/`,
`docs/biological-plateau-stage6.md`, `stage6_spectrum_bounds.json`,
`stage6_e04_continuous_minima.tsv/.json`, `stage6_williams_exact_results.tsv`,
`stage6_feasibility_classifications.tsv.gz`,
`stage6_coupling_sensitivity.json`, `stage6_audit_regressions.json`,
`stage6_validation.json`, `stage6_checks.json`.

## Findings

1. **Structural spectrum ceiling.** With `t=(2p_bg-1)^2`, `r=1-t/3`,
   background GC-changing share `b=2(1-t)/(3-t)`, and
   `S(f,t,q)=[3fq+2(1-f)(1-t)]/[3-(1-f)t]`,
   `dS/dt=(1-f)(3fq-4-2f)/[3-(1-f)t]^2` is strictly negative for `0<=f<1`
   (numerator <=-3) and zero at `f=1` (prefactor vanishes). Fixed-f sharp
   bounds are `[3fq/(2+f), fq+(1-f)2/3]`; global symmetric (`q=2/3`) range is
   exactly `[0,2/3]`. E25 raw `520,763/618,192=0.8423968605` and excluding
   CpG-to-TpG `407,157/504,586=0.8069129940` exceed 2/3; bound numeric error
   is 3.33e-16. Denominator/CpG conditioning and single-population detection
   context limit cross-population comparability.

2. **Nested q model, recovery and numerical boundaries.** The hypothetical
   fixed-total-mu extension uses `beta_q=2M q mu`, `c=4M U delta`, and
   within-class `b_S=M mu[2p(1-q)+q(1-p)]`, `b_W=M mu[2(1-p)(1-q)+q p]`.
   At q=2/3 it recovers Stage 2: max T/beta/p_mean/T_err_base differences
   4.80e-9/9.23e-7/5.00e-13/4.72e-9; 343 ordinary feasible cases and GC
   baseline 0.9853552148008142 reproduce to 4.6e-13; the q=2/3 screen
   reproduces 37,424 model rows, 10,344 empirical rows, 309 E04 common-f
   configs, 42 E05 exceptions, 267 compatible configs with 57.14--59.55%
   prediction, and 3,188 Williams rows with 339 E05-below.

   Switching Q uses Jacobi spectral low Nc, singularity-factored FVM for
   small within-class beta, and banded Stage-2 FVM for larger beta. Adaptive
   within-S quadrature plus a 1e-3 generalized switching beta-interpolation
   allowance and a 5e-6 generalized high-Nc switching truncation floor
   (1e-6 Stage-2 floor + 4e-6 allowance) cover direct spectral checks:
   - combo14 q=1 Nc=1e8: 64-node vs adaptive T change 2.07e-10, under
     allowance; reported qs_quad_err 1.08e-7 included in T_err_base;
   - combo75 sw_g0.05_full q=0.93 Nc=1e9.75: stored T differs from spectral
     N=300/500 by 1.575e-6, inside numerical T_err_base 5.22e-6 excluding
     coupling;
   - combo29 sw_g0.178_full q=1 Nc=1e9.35: stored T differs from converged
     quadrature by 2.333e-7, inside T_err_base 1.230e-6, and slope true
     0.022520 vs stored 0.022475 is inside beta_err_base 1.022e-3;
   - at q=2.5e-13, Nc=1e9, mu=1.17e-8, U=8.75e-6, delta=0.28, retaining
     dominant boundary quadrature nodes gives H=1.157e-15 <= stationary
     balance 1.194e-15 (previously 3.839e-4);
   - q=0 is non-unique: both fixed GC classes are absorbing and positive
     copying bias does not select a unique stationary distribution;
     `stationary_point(q=0)` returns T=NaN, degenerate_q0 and
     stationary_measure_nonunique flags, finite boundary T/weights and the
     q->0+ right-limit; tiny q=1e-18 is finite and does not crash.

3. **Exact-target E04 feasibility and qualified minimum search.**
   Feasibility requires the continuous exact solution `S(f,p_bg,q)=target`
   inside the conservative/nominal/full-envelope interval intersected with
   empirical GC, E04 coverage and E05 mutation range; target overshoot is
   rejected. Conservative exact-target witnesses are 198 raw and 212
   excluding-CpG (nominal counts 200/215, optimistic 200/216), all p_bg=0,
   suppressed `s<1`, all-recovered, with exact share error <=2.2e-16;
   ordinary `s=1` and representative envelopes have zero. There are no E04
   structural exclusions; non-certifications remain unresolved.

   The fresh continuous-minima path deletes any existing minima file and does
   not claim a global exhaustive q search: committed q-grid gaps reach 0.02
   among relevant rows. It bisects the lower crossing of each of 1,240
   grid-witnessed entries from its preceding q-grid coordinate (tolerance
   3e-6), and runs a four-level 25-point local zoom (16x refinement/level) on
   35 non-witness candidates selected by an explicit coarse-grid share-range
   margin-0.01 criterion. This targeted local search recovers narrow raw
   conservative witness row 42373 (q≈0.945105) and nominal/optimistic row
   53197 (q≈0.945195), reproducing 1,241 continuous witness entries (198/212
   conservative under the increased uncertainty floor; row 53197 raw is
   unresolved nominal-only, not excluded). Local brackets are estimates, not proofs of global
   minimality or completeness beyond the targeted candidates and local zoom.
   Row 8053 has local estimates q=0.941497 raw (f=0.850009) and q=0.902046
   excluding CpG (f=0.849729), each exact-target and satisfying all 4,002
   points.

4. **Exact-q Williams feasibility.** At fixed `f_w=5.9e-6/U`, each target
   determines unique `q_req(f_w,p_bg,target)`. Conservative exact-q witnesses:
   1,707 raw (nominal 1,716, optimistic 1,722) and 2,072 excluding-CpG
   (nominal 2,080, optimistic 2,094), all suppressed `s<1`, all-recovered;
   ordinary/representative zero. Every witness has populated
   `witness_share` (=target) and `witness_q_req` (=q_req); exact-q diagnostics
   use explicit `_at_qreq` fields, not q=1. Structural exclusions are only
   q-independent Williams E05 failures (10,080/target) and target-above-q1
   share (3,936 raw / 1,312 excluding-CpG); all other non-witnesses are
   unresolved with failure reasons.

5. **Coupling sensitivity and row8229/5501 correction.** Coupling sensitivity
   scales both T and slope allowances coherently 0x/1x/2x. The refined
   row8229 witness (q=0.981650, f=0.801308) has nominal max T=0.016421805,
   conservative max T=0.016429982 at 1x and 0.016432386>0.01643 at 2x, so
   that refined witness is not certified at 2x. However an alternative
   doubled-coupling witness exists at q=0.9825, f=0.8003378502 with
   conservative max T=0.016424409 and conservative |beta|<=0.046823, so row 8229 is not
   itself lost at doubled coupling. The previous
   auditor-identified lost coarse-grid row 5501 is currently unresolved
   nominal-only at primary 1x for the raw target under the stricter numerical
   envelope, and the current coarse-grid coupling E04 loss list is empty. Coarse-grid
   coordinate shifts are labeled diagnostics, not refined-minimum shifts.
   Direct recomputation of 12 selected boundary witnesses is 12/12 feasible:
   max T=0.016421828, max |beta|=0.089449189, max |share-target|=3.33e-16.
   The fresh continuous-minima path deletes any existing minima file, uses the corrected (1-f) background GC violation score in its zoom search, bisects all 1,240 grid-witness lower crossings and applies a four-level 25-point local zoom to the 35 margin-0.01 targeted candidates, independently recovering narrow witness row 42373 (q≈0.945105) and nominal/optimistic row 53197 (q≈0.945195), as well as all 1,241 continuous entries; under the increased uncertainty floor row 53197 raw is unresolved nominal-only (not excluded), while row 42373 remains conservative. The search is explicitly local/targeted—not a global exhaustive scan—because committed grid gaps reach 0.02; local brackets are not global-minimum proofs. Dense beta interpolation now uses Akima1DInterpolator with a conservative Akima-vs-PCHIP interpolation discrepancy added to dense beta uncertainty; for combo10 permanent_g0.014 q=0.9925 at log10Nc=10.845 the conservative beta interval covers both direct recomputation (-9.283e-7) and converged 32-node quadrature (-1.514e-7), for combo35 sw_g0.178_full q=1 at log10Nc=9.625 it covers the interior direct peak (0.402072), and for combo32 sw_g0.05_full q=1 at log10Nc=10.65 it covers both direct beta (0.227135) and the +3e-6 coupling perturbation (0.227072), and for combo12 permanent_g0.014 q=1 at Nc=1e13 it covers both converged quadrature beta (-2.04e-9) and the slope allowance perturbation (-2.056e-5). A conservative 1e-4 dense beta quadrature-derivative floor is added, and the cached Williams pquad/T_err for combo0 q=0.833060614 match executable model_q recomputation. Attained E04 local witness minima (0.902046 excluding CpG, 0.941497 raw) are qualified as local attained values, not design-wide necessary lower bounds; only per-row analytic coverage/E05 q_analytic_lower is necessary. The continuous-search summary records the actual last-level evaluated spacing (about 5.09e-8), not spacing after the final bracket update. Within-S quadrature uses a conservative 2e-6 floor for generalized q (covering the observed 7.97e-7 max 4-vs-16-node discrepancy); raising this allowance moved raw Williams conservative witnesses from 1,708 to 1,707 and excluding-CpG from 2,074 to 2,072, with rows 32275, 40553 and 40559 becoming unresolved nominal-only at q_req (not exclusions), while E04 counts become 198/212 conservative (row53197 raw moves to unresolved nominal-only, not excluded). Combo14 q=1 Nc=1e8 updated total allowance is 6.32e-6 (qs_quad_err 2e-6, T_err_base 3.32e-6 including pquad_err 2.11e-6, coupling 3e-6). Williams conservative q maxima are 0.955925 raw and 0.986531 excluding CpG; the E04 classification has three excluding-CpG nominal-only rows (5259, 11859, 51437) and one optimistic-only row (26005). Validation 75/75 and headline checks 38/38 pass, and scripts now exit non-zero on failed checks. Report counts were reconciled to E04 optimistic excluding-CpG 216 (nominal 215) and Williams nominal/optimistic 1,716/1,722 raw and 2,080/2,094 excluding-CpG; the doubled-coupling alternative row 8229 slope is reported conservatively as <=0.046823 (nominal 0.045593).

6. **Scope/history preserved.** Source manifest hashes 15 Stage 2/3/5 and
   provenance files unchanged. Focal non-identifiability, strict boundary
   equality, unmatched residual 7,607,199,763 bases (frozen 7,534,432,461 /
   177 directions), aggregate E04 vs unidentified component U, conditional
   Williams sensitivity, uncalibrated suppression and E25 comparability
   limits are retained. E25 comparison is hypothetical spectrum fitting, not
   independent validation.

## Surprises

- The symmetric mixture ceiling is exactly 2/3 independent of f and p_bg;
  both E25 observations exceed it without any q fit.
- Non-monotone q feasibility means a sampled grid point just above a row's
  minimum can hide a lower exact crossing (row8053 0.941496/0.902046 versus
  sampled 0.9425/0.9025); minimum claims require explicit scan resolution.
- Numerical error can be non-negligible in two opposite regimes: high-Nc
  switching FVM/quadrature differences of 1.575e-6 (combo75) and tiny
  beta quadrature filtering of dominant boundary nodes causing H=3.8e-4
  instead of ~1e-15. Both required explicit allowances/fixes.
- Fixed-q Williams target overshoot previously created false witnesses
  (row7529); exact equality at unique q_req removes them. Refined row8229
  failing at 2x coupling does not remove row8229 because a coarser valid
  doubled-coupling witness exists.

## Open questions

- Are E25 cross-population/context-conditioned spectrum fractions sufficient
  to identify copy-component q separately from mutation-context heterogeneity?
  Current q values are hypothetical feasibility parameters, not empirical
  estimates.
- What tract-resolved, context-stratified spectra and independent component
  U/coverage measurements distinguish q, p_bg and uncalibrated suppression
  `s<1`, and replace the conditional-slice coupling-transfer allowance with a
  calibrated generalized-q error model?
- Do additional E04/Williams witness rows (198/212 E04 conservative;
  1,707/2,072 Williams conservative; Williams nominal 1,716/2,080 and
  optimistic 1,722/2,094) have biological support beyond uncalibrated
  suppressed `s<1` all-recovered envelopes? Ordinary neutral backgrounds
  remain zero.
- How should future work resolve focal annotation, conditional mixture mapping
  and the 7,607,199,763 unmatched residual bases without inferring focal
  composition from aggregate GC?
