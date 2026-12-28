# Stage 4 molecular-origins analysis: exact coverage-dependent collective tract transmission

Stage 4 on `research/plateau-dialectic-2026-12` from audited Stage 3 baseline
`2497408`. Minimal tract-level model: four-nucleotide focal site plus two
flanking W/S neighbour polymorphisms (16 states; single-neighbour 8;
focal-only 4), exact microscopic coverage-dependent joint copying with fixed
event budget `U=7.87e-6`, `delta=0.178`, focal JC mutation, neighbour flips
`2mu/3`, physical recombination `r_phys(d)` and interval-break mixture;
`Ne=0.1Nc`, `M=0.2Nc`.

**Coverage-dependent joint copying.** Conditional on focal coverage and mask
`C` (`none/left/right/both`), weights are `w0=1-2K(d)+K(2d)`,
`wL=wR=K(d)-K(2d)`, `wB=K(2d)` for kmax=2 and `(1-K(d),K(d))` for kmax=1.
An ordered donor/recipient pair replaces recipient covered alleles by donor
covered alleles with probability `q_C(a,r)=1/2+delta*sgn(S_C(a)-S_C(r))`,
otherwise the recipient is unchanged. The expected event map
`M_C(h)=sum_{a,r} p_a p_r[q_C(a,r)1_{c=h}+(1-q_C(a,r))1_{r=h}]` retains both
the unbiased half replacement flux and directional flux, is nonnegative for
`0<=delta<=1/2` and sums to one; the one-generation map is
`g=(1-u)p+u sum_C w_C M_C(p)` with no frequency clipping. The first-order
generator copy term is `u*(sum_C w_C M_C(p)-p)`. At d=1 `K(2d)=0.905843`,
d=20 `0.245724`, d=2000 `0.000736817`.

Recombination uses the **physical crossover probability** `r_phys(d)` only
with explicit coverage masks encoding tract uncoupling, avoiding double
counting the Stage 3 tract-mixture uncoupling term; interval-break mixture is
exploratory. All-site mismatch (`H_focal+H_n1+H_n2`) and event-weighted
covered mismatch (`H_focal+cov1*H_n1+cov2*H_n2`) are reported separately;
all-site absD/D2 and covered-event absD_covered/D2_covered are also separate.
Per-mask drift B_b^C, C_Q^C, B_p^C and collective increments are provided in
`model.collective_decomposition` / `stage4_collective_decomposition.tsv`,
with faithful per-mask definitions and reinforce/cancel/saturate regimes
for d_F!=0. The central d_F=0 GC-conserving case has zero class drift all
masks but phase-linked within-class copying: 70%A11/30%T00 gives
C_Q=-4.693449e-7; swapping frequencies gives +4.693449e-7 (common favoured
identity loses diversity, rare favoured identity gains it); the A11/G00
example has C_Q=0 throughout because partner bases are absent.
Empirical calibration inputs (MU, tract f/m, U, delta) are distinguished
from exploratory collective-rule/projection/recombination/control choices
(including exploratory physical crossover scale r_bp=1e-8) in
`stage4_design.json` and the report; quantitative collective predictions are
model-relative exploratory consequences.

Seven primary scenarios: `neutral`, `neutral_linkage_off`, `unlinked_biased`
(focal-only; not retained-neighbour linkage-off), `single_neighbor`,
`multi_site`, `phase_independent` (post-sampling product projection;
exploratory control, not linkage-off), and `linkage_off` (both neighbours
retained in mutation and coverage-dependent copying; compressed-M_sim
`r_sim=0.5`, no post-sampling projection; not claimed conservative actual-M
sampling LD).

- `model.py` — coverage weights, exact event maps `M_C`, coverage drift
  `g=(1-u)p+u sum w M`, phase decomposition with `p0=x_b q_y`, fair-phase
  factor `G_k`, universal Q bound/target-specific thresholds, exact generator
  and product-manifold deterministic fixed points, deterministic map fixed
  points, Stage 2 exact baselines.
- `wf_mc4.cpp`, `simulate.py` — rescaled 16/8/4-state WF primary simulations
  (R=128, 37 Nc, seven scenarios; exact coverage event map, unbiased half flux,
  no clipping; GSL binomial; splitmix seeds; time-weighted monomorphic
  intervals; bounded Cauchy–Schwarz phase correlation; signed and unsigned
  phase covariance moments; all-site and covered mismatch; raw replicates).
- `simulate_extras4.py` — half-rate convergence (35 comparisons), duration
  (five linked scenarios at Nc=1e9) and distance/recombination sensitivity
  (d=1,20,2000 bp; coverage weights and r_phys vary together) with both mismatch
  statistics.
- `run.py` — component control-variate spline calibration, joint replicate
  bootstrap (H,Q together; total/elasticity per draw), coverage weights table,
  predictions, mismatch/phase tables, suppression budget, separate
  level-versus-anchor amplification table (`stage4_amplification.tsv`),
  benchmark-only vs conditional anchor-profile thresholds, exact generator
  and uncompressed deterministic tables, sampling-LD separation
  (`stage4_sampling_ld.tsv`) with all 111 compressed baselines solved by the
  60-digit symmetric map solver and `det_success`/`det_residual` retained.
- `checks.py` — independent ordered-pair event-map implementation, exact small
  chains with correct CLI (including coverage weights), coverage-event
  conservation/nonnegativity/A00-G11/full-mask checks, phase decomposition and
  product-manifold checks, d_F=0 A11/T00 zero-class-drift sign reversal and
  A11/G00 C_Q=0 validation, bounds/threshold/budget assertions, sampling-LD
  all-grid convergence and independent compressed linkage-off Nc1e4 mpmath
  validation (relative agreement 1.0e-13), separate level-vs-anchor amplification assertions,
  convergence/duration/recombination, seed audit.
- Covered-mismatch ratio: adding the second neighbour roughly doubles the
  neighbour contribution, while total covered mismatch increases `1.464-1.514x`;
  all-site and covered-event absD/D2 are separate columns; `r_bp=1e-8` is
  exploratory (as in Stage 3).
- `plot_stage4.R`, `figures/` — three figures: diversity/elasticity;
  covered mismatch/phase/budget; site-density, distance/recombination and
  coverage-class weights.
- `stage4_design.json`, `stage4_metrics.json`, `stage4_validation.json`,
  `stage4_simulation_manifest.json`, `clean_checkout_evidence.json`,
  `lean_build_evidence.json`.

Run all from repository root:
```sh
bash analysis/molecular_origins_stage4/reproduce_all.sh
```
Benchmarks `pi_total<=0.01643` and total elasticity in `[0,0.1]` are diagnostic
thresholds. Level requirement uses `max(0, 1-0.01643/U_ex(Nc))`; elasticity
interval overlap counts (13) are distinguished from strict containment
(13/12/12/12; `Nc=1e13` overlaps but is not contained in three scenarios).
Raw-MC elasticity comparison is explicitly assessed: single-neighbour Nc1e13
endpoint differs by 3.03 raw SE; calibrated FD checks are separate. The 6.36–6.51× event-rate values apply only to the auxiliary
control-anchored profile; the benchmark-only threshold is `8.74e-8`
(`0.0111x U` at delta_max=1/2), and the universal bound alone does not rule out
the level benchmark or exclude rescue. Amplification ratios in the report/table
identify numerator separately: diagnostic level requirement at Nc1e8 multi-site
is 54.69x local upper-95 suppression, whereas the conditional auxiliary anchor
is 76.89x local; the stronger anchor is not necessary for a benchmark rescue.
