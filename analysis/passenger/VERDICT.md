# Linked conversion pseudoselection: verdict (research branch)

All numbers are **synthetic fixtures**, not estimates of real rates. `M = 2N`
is the model copy number, not a census size.

## Two distinct calculations (do not conflate)

* **Eight-haplotype three-site model** (`tract` in `passenger_reference.py`):
  two W/S flanks, GC-conserving A/T centre, shared uniform draw, original
  `INTERVALS`, symmetric centre mutation. At M = 4 the neutral and
  biased-flank controls both give centre heterozygosity 0.0707901; sharing
  the winning tract gives 0.0684876, a **3.25%** reduction.
* **Two-locus solver** (`reduced`): one W/S marker and a permanently
  GC-conserving passenger. At M = 4 full coupling gives 0.0696376, a
  **1.63%** reduction. The event rules differ.

Reference checks: 40 full-chain comparisons pass; all scaling rows
reproduced; largest absolute discrepancy in mean pair time < 2e-11.

## Scaling in the two-locus solver

Command: `python3 analysis/passenger/scaling_study.py`
Outputs: `results/vgp500/v1/passenger_scaling.tsv`,
`results/vgp500/v1/figs/fig_passenger_scaling.pdf`.

Fixed synthetic rates s = 0.25, alpha = 1/8, beta = 1/16, nu = 0.01.

| arm | M=32 T/M | M=256 T/M | M=512 T/M | slope 32-256 | slope 256-512 |
|---|---:|---:|---:|---:|---:|
| neutral | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| gBGC control (k=0) | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| linked (k=1, r=0) | 0.8495 | 0.7978 | 0.7939 | 0.9701 | 0.9930 |
| linked (k=1, r=0.125) | 0.9087 | 0.8843 | 0.8825 | 0.9871 | 0.9970 |

Neutral and biased-flank controls give T = M exactly (T/M = 1). Full
coupling reduces T by a slowly growing fraction of M; T/M is still decreasing
at M = 512 (0.7939) while the log-log slope rises toward 1 (0.993 over
256-512). T keeps growing roughly linearly in M: no finite limit; consistent
with a constant fractional reduction near ~0.79-0.80, but the asymptotic
margin T/M -> c is not proved.

Outcome scale. T = lim_{nu->0} H_*/(2 nu) at fixed M. At M = 256, linked T
falls 20.2% relative to neutral while H_* at nu = 0.01 falls only 1.79%
(neutral binary control H_* = 0.4567, on its way to 0.5). A flattening T/M
means a proportional change if it stabilises above zero; a plateau in T would
require T/M to fall roughly as 1/M.

Recombination. The r step mixes with the product of post-drive marginals,
multiplying LD by 1-r. It is a model operation, not a calibrated distance
effect; r = 0.125 has no distance calibration here. r = 0 disables this
extra step; partial copying can still change linkage. Conversion, unbiased
breakup by partial tracts and background crossover are modelled once each.

Dimensionless rates. Track Ms, Malpha, Mbeta, Mnu, Mr jointly (columns in the
TSV); changing one rate alone does not match regimes. The fixed rates above
are stress tests: with u delta = 1.40e-6 the corresponding s = 2 u delta is
about 89,000 times smaller; at M = 256, Ms = 64 versus about 0.00072.

Spacing (two-locus solver, M=256, r=0, k=K(d) from the human tract-length
mixture, geometric components f=(0.99475,0.00525), m=(16.9,724.7)):

| d (bp) | k = K(d) | T/M |
|---:|---:|---:|
| 1 | 0.9515 | 0.818 |
| 5 | 0.7844 | 0.879 |
| 10 | 0.6251 | 0.926 |
| 20 | 0.4203 | 0.969 |
| 30 | 0.3079 | 0.984 |
| 50 | 0.2109 | 0.993 |
| 100 | 0.1626 | 0.996 |

These are synthetic one-neighbour results; the human length distribution only
supplies K(d). Effects are not negligible at short distances; there is no
calibrated distance mapping.

## Not done / unresolved

* Scaling the original eight-haplotype `tract` model beyond M = 2,3,4 (needs
  the four flank-haplotype counts plus two ancestral centre lineages, or
  replicated simulations); the table above is the two-locus solver.
* Distance-dependent masks from the inclusion-exclusion law
  (111: uC; 110/011: u(A-C), u(B-C); 100/001: u(1-A), u(1-B);
  010: u(1-A-B+C); 000: 1-u(3-A-B)); joint distance distribution; pooling
  across spacings with appropriate focal-site weights.
* Asymptotic proof for T/M -> c. The two-locus coalescence-time bound
  epsilon M/(1+sk) <= E[T] <= M/epsilon^2 (epsilon = min(alpha, beta,
  1-alpha, 1-beta)) is formalised in
  `lean/src/LewontinParadox/TwoLocusCoalescence.lean`; its one-step
  assumptions and structural inequalities are checked against this
  solver by `analysis/passenger/verify_bounds.py` (21,952 structural
  cases, 400 exact solver cases, plus 24 symmetric four-nucleotide
  cases; no violations). The bound is conditional on those checks and
  does not establish the asymptotic limit T/M -> c.
* Mapping M to census size; event-level conversion bias versus
  marker-level rates. Real nucleotides that switch GC class reduce to
  the two-state GC-class process when mutation is symmetric and tract
  choice depends only on GC content (see Supplementary theory).

## Eight-haplotype simulation scaling (original tract() model)

`analysis/passenger/tract_scaling.py` (forward multinomial WF simulation of
the original tract() rule, same INTERVALS, shared uniform draw, mutation
matrix alpha=.125 beta=.0625 nu=.01; R=300 replicates, burn=100M, gens=100M,
replicate-level SE) gives `results/vgp500/v1/tract_scaling.tsv`:

| M | neutral H_center | gBGC control H_center | linked H_center | linked reduction |
|---:|---:|---:|---:|---:|
| 4 | 0.0686 (exact 0.07079) | 0.0710 | 0.06854 (exact 0.06849) | 3.2% (exact) |
| 8 | 0.1253 | 0.1243 | 0.1163 | 6.2% |
| 16 | 0.1994 | 0.1985 | 0.1791 | 9.9% |
| 32 | 0.2845 | 0.2868 | 0.2578 | 9.4% |
| 64 | 0.3630 | 0.3624 | 0.3375 | 7.0% |

(M=4 neutral simulation is ~3 SE below the exact enumeration; exact M=4
values remain the reference.) Flank diversities HL, HR are in the TSV: they
are identical between gBGC control and linked arms, and larger than neutral
in both.

Small-ν runs (nu=1e-3, R=200) give T=H_*/(2 nu) estimates: neutral T/M
0.90-0.93, linked 0.87 (M=8), 0.81 (M=16), 0.76 (M=32), 0.64 (M=64).
These are noisy (SE ~0.2-0.4 T units) and downward-biased at small M; they
are consistent with a growing fractional reduction with M but do not yet
give a clean slope.

## Shared-interval mask law and empirical spacing

`analysis/passenger/tract_experiment.py`:
* inclusion-exclusion mask law (111: uC; 110/011: u(A-C), u(B-C);
  100/001: u(1-A), u(1-B); 010: u(1-A-B+C); 000: 1-u(3-A-B)) sums to 1 and
  is nonnegative on the tested spacings (u=0.1, 0.25, 0.3);
* empirical joint spacing from `tract_opportunity.tsv.gz` (core_tract,
  1.2e9 counts over 576 bins; 15.0% of mass has both flank distances <=10 bp)
  gives, at u = 0.25, an average mask law
  [000: .465, 001: .143, 010: .103, 011: .040, 100: .142, 101: 0, 110: .040,
  111: .068];
* at M=32/64 with this empirical-average law (u=0.25, fixture rates) linked
  and neutral center diversity are within simulation noise (M=32: 0.2829 vs
  0.2859; M=64: 0.3635 vs 0.3620); individual spacing examples (5/5, 30/30,
  100/100 bp) give linked-neutral differences within noise at M=16.
  A u=0.25 fixture stress test is not a biological coverage estimate;
  the Figure 4 opportunity probabilities are not an event rate and were
  not converted into one.

## Constraints carried forward

* Fixed-rate scaling only; matched scaled-rate (Ms, Malpha, Mbeta, Mnu, Mr)
  sweeps are not done for the three-site model.
* No exact-enumeration check beyond M=4; simulation SEs assume independent
  replicates and may understate autocorrelation in the linked arm.
* The model keeps the passenger GC-conserving; real nucleotides switching GC
  class are not represented.

## Corrections and final experiment run (d5dd595 review)

Credit: review found (i) replicate-dimension reshape bug in tract_scaling.py
(SE ~2x too small), (ii) apparent T/M from H/(2nu) at nu=0.001 confounded by
mutation saturation (neutral apparent T/M 0.798 at M=64), (iii) mean-mask
averaging destroys fixed-spacing heterogeneity.

Fixes committed:
* `tract_scaling.simulate`: `S.reshape(gens, R, 8).transpose(1,0,2)`; flank
  heterozygosities also multiplied by M/(M-1). SE now replicate-level
  (corrected values ~2x larger).
* T no longer read from H/(2nu) at a single nu. `tract_final.py` computes
  H_*/(2nu) at nu = .001, .0005, .00025 and extrapolates quadratically to
  nu = 0. Neutral validation: M=64 gives T0 = 64.21 (true 64); M=32 gives
  33.95 (true 32; noisy); M=16 gives 19.06 (true 16; noisy). Linked: M=32
  T0 = 22.31 (T/M 0.70), M=64 T0 = 51.91 (T/M 0.81), M=16 T0 = 16.96.
  Extrapolation noise is large at M<=32; only M=64 neutral validation is
  tight.
* Empirical spacing heterogeneity is preserved in `tract_final.py`: fixed
  (a,b) configurations (top six empirical bins, weights 0.15-0.19 each,
  u=0.25, M=32) simulated separately and aggregated with empirical weights:
  neutral 0.285026, linked 0.282934 (0.7% reduction). The mean-mask
  calculation is retained as a separate sensitivity analysis. The empirical
  histogram conditions on focal sites observed to be polymorphic; no
  correction for that conditioning has been applied.
* Matched scaled-rate experiments with explicit recombination
  (`tract_final.py`, `rrec` mixes with the three-locus product marginals):
  targets from u*delta = 1.4e-6 (s = 2.8e-6), mu = 1e-8, r = 1e-8, simulated
  at M = 32,64,128 with rates = target/M (rates are scaled, not biological
  per-generation values).
  Ne=1e5 (Ms=0.56, Mmu=0.002, Mr=0.002): linked H vs neutral 0.00748 vs
  0.00906 (M=32), 0.00670 vs 0.00866 (M=64), 0.00839 vs 0.00825 (M=128,
  noise).
  Ne=1e6 (Ms=5.6, Mmu=0.02, Mr=0.02): linked vs neutral 0.0483 vs 0.0755
  (M=32), 0.0571 vs 0.0709 (M=64), 0.0599 vs 0.0678 (M=128).
  Neutral H itself drifts with M by ~10% in the matched family (finite-M
  corrections), so these are qualitative only.

Corrected fixture scaling table (nu=0.01, R=300, replicate SE):
M=4: neutral .06859±.00117 (exact .070790), gbgc .07098±.00134, linked
.06854±.00135 (exact .068488).
M=8: .12530±.00142, .12428±.00135, .11629±.00124.
M=16: .19945±.00120, .19850±.00121, .17914±.00115.
M=32: .28448±.00102, .28677±.00093, .25783±.00088.
M=64: .36295±.00059, .36236±.00062, .33748±.00064.
So the linked reduction is 6.2% (M=8), 9.9% (M=16), 9.4% (M=32), 7.0%
(M=64), with the M=4 exact reference 3.25%.

Reproduce all: `python3 analysis/passenger/passenger_reference.py`,
`python3 analysis/passenger/scaling_study.py` (two-locus),
`python3 analysis/passenger/tract_final.py` (three-site; log in
`analysis/passenger/tract_final.log`).

The earlier VERDICT entries that quote naive SEs, the single-nu T estimates
at nu=1e-3, and the mean-mask-only spacing statement are superseded by this
section.

## Corrections after review of 07c0138 (recombination bug; scaled tract opportunity)

* `tract_scaling.recombine_dist`: product distribution had been written in
  reverse haplotype order (index bit order 4=left, 2=centre, 1=right), which
  amounted to extra mutation (monomorphic 000 produced 111). Fixed; added
  `test_recombination` asserting preservation of all three marginals and
  that every monomorphic haplotype is fixed by recombination.
* Matched scaled-rate experiments redone with the corrected recombination
  and with the actual tract-opportunity law: keep delta = 0.178 fixed and
  scale u, mutation and crossover together (s = M_target/M):
  u_s = s*7.87e-6, alpha=beta=nu = s*1e-8, r = s*1e-8,
  masks from the inclusion-exclusion law at u_s, a = b = 20 bp.
  `tract_matched.py` -> `results/vgp500/v1/tract_matched.tsv`:
  Ne=1e5: M=32 neutral .00353, gbgc .00367, linked .00464; M=64 .00372,
  .00381, .00331; M=128 .00359, .00429, .00344.
  Ne=1e6: M=64 neutral .03663, gbgc .03853, linked .03566;
  M=128 .03633, .03783, .03779. (Neutral H ~ 0.0366 at both M, matching the
  reviewer's ~0.037 expectation.) None of the linked-neutral differences is
  statistically convincing (differences are ~0.5-1.5 SE).
* Full empirical spacing distribution via unbiased probability-weighted
  Monte Carlo (`tract_empirical_mc.py`; K=60 draws from the core_tract
  histogram, fixed (a,b) configurations simulated separately, M=32,
  u=0.25): neutral 0.28417±0.00060, gBGC control 0.28455±0.00053,
  linked 0.28364±0.00045; linked-neutral = -0.00053 (-0.19%, not
  significant). All three arms included. This supersedes the six-bin
  subset result (which covered 10.6% of mass and was renormalized).
* The earlier matched Ne=1e5/1e6 table (from tract_final.py) is invalid
  because of the recombination order bug and because INTERVALS were held
  fixed while only delta was scaled; it is superseded and must not be used.
* Direct ancestry tracking was not implemented; T/M values still rest on
  low-nu quadratic extrapolation (validated only at M=64 neutral).

## Evolving-sequence pilot (response to 54bb9c2 review)

Reproduced the reviewer's opportunity audit at 54bb9c2 (linked Ne=1e6):
M=64 H=0.035661, any W/S 0.563%, both 0.00155%; M=128 H=0.037785,
any 0.617%, both 0.00103%; if both flanks differ, any = 2K(20)-K(40)
= 0.5949.

`tract_empirical_mc.py` fixed: draws are now equally averaged (samples were
already probability-weighted), independent stream per draw, arms paired
within draw, per-draw contrasts retained. Rerun (60 draws, M=32, u=0.25):
neutral 0.284229, gBGC 0.284627, linked 0.281506, paired contrast
-0.002723 +- 0.000643 (-0.96%, ~4 SE). (Reviewer's -0.29% used a common
seed for all draws; the equal-weight result with independent streams is
-0.96%.)

New pilot `sequence_sim.py`: 4-nucleotide evolving sequence (L=200, M=64,
mu=5e-4 per site/gen, per-site coverage u=0.01, delta=0.18, crossover
r=1e-3), overlapping tracts, mutation across nucleotide classes, three arms
(neutral; linked whole-tract bias; independent per-mismatch bias toward S).
`results/vgp500/v1/sequence_pilot.tsv`, 5 seeds:

arm          mean GC-class H   SE
neutral      0.03789           0.00113
linked       0.03775           0.00112
independent  0.03472           0.00105

Opportunity measured from the simulated pairs (nearest W/S differences,
tract-reach law K): any = 0.69, both = 0.27, comparable to the survey's
0.49 / 0.21 (so the evolving sequence does generate the linked-variation
landscape the sparse three-site model lacked). Under these pilot rates the
linked whole-tract bias changes GC-class heterozygosity by -0.00014
(negligible; difference SE ~0.0016), while independent per-mismatch bias
reduces it by ~8%. PILOT ONLY: one parameter set, small L and M; not a test
of the plateau asymptote.

## Sequence pilot audit (c42c712 review)

Corrections applied to `sequence_sim.py`:
* coverage denominator: pconv = u*L / E[min(L, geom)] =
  u*L / (F @ (MLEN*(1-(1-1/MLEN)^L))) (was dividing by unweighted MLEN.mean());
* independent per-mismatch rule orientation fixed (W branch now takes the
  W-bearing parent). `test_independent_rule()` asserts P(S)=0.50 at delta=0
  and 0.68 at delta=0.18 for both W/S orientations, and matches joint copying
  at a single informative difference (same probabilities).
* when a crossover occurred inside the tract and parent 1 wins, child[a:b]
  is explicitly set to parent 1's sequence.

Audited 12-seed summaries (identical to review):
arm                 GC content  W/S      conserving  total
fair whole tract    49.52%      3.869%   1.862%      5.731%
GC-biased whole     53.69%      3.813%   1.890%      5.704%
independent (fixed) 59.13%      4.069%   2.018%      6.087%
paired linked-neutral: GC +4.17 pp (SE .59), total -0.0276 pp (SE .0449),
W/S -0.0557 pp (SE .0348), conserving +0.0281 pp (SE .0297).

The earlier quoted independent-vs-tract contrast is withdrawn (independent
rule was wrong and coverage mis-scaled). The pilot remains a time average,
not demonstrated equilibrium; the corrected coverage gives 2 M u delta = 0.23
at M=64 (not 0.011), and the isolated-site scale (mu_SW=2mu/3) is 18.5%,
well above the ~4% neutral W/S diversity: the pilot sits above its crossover
and is not yet in the low-diversity regime.

Important semantic distinction: the three-site calculation at Ne=1e6
(fair 3.922% -> GC-biased 0.733% W/S heterozygosity) is a direct W/S
transmission-bias effect (matches the single-site scale ~0.71%); the
tract_empirical_mc paired difference -0.003121 +- 0.000584 (1.10% relative
vs biased-flank control; -0.96% vs neutral) is the linked-passenger effect
at synthetic parameters; neither establishes a diversity limit.

## Sequence scaling sweep (2 M u delta = 0.1 .. 10)

Correction: 2 M u delta = 0.2304 corresponds to 4 N_e u delta = 0.2304,
which is BELOW the crossover (approx 1), not above. The earlier "above the
crossover" statement is wrong.

`sequence_scaling.py` (M=64, L=400 sites, delta=0.178, mu/u=r/u=0.00127,
multiple conversion events by Poisson draw, burn=300, gens=300, seeds 1-3;
`results/vgp500/v1/sequence_scaling.tsv`): Q=2Mu delta swept 0.1..10.

Q     arm          GC%    H_WS%  H_cons%  H_total%
0.1   neutral      51.2   0.062  0.035    0.096
0.1   linked       52.0   0.071  0.029    0.101
0.1   independent  51.3   0.129  0.059    0.188
0.25  neutral      53.3   0.180  0.086    0.266
0.25  linked       54.5   0.196  0.066    0.262
0.25  independent  60.7   0.179  0.078    0.257
0.5   neutral      48.6   0.279  0.147    0.427
0.5   linked       53.1   0.239  0.170    0.410
0.5   independent  57.4   0.265  0.198    0.463
1.0   neutral      50.9   0.547  0.287    0.834
1.0   linked       57.2   0.510  0.293    0.803
1.0   independent  71.4   0.434  0.278    0.713
2.0   neutral      49.8   1.029  0.527    1.556
2.0   linked       63.7   0.744  0.547    1.291
2.0   independent  88.6   0.709  0.423    1.132
5.6   neutral      51.3   2.586  1.230    3.816
5.6   linked       84.6   1.237  1.342    2.579
5.6   independent  98.8   0.607  1.131    1.738
10.0  neutral      48.1   4.492  1.955    6.447
10.0  linked       94.3   1.194  2.095    3.289
10.0  independent  99.4   0.735  2.212    2.947

Observation: neutral total H grows roughly with Q up to 10; linked total H
is below neutral for Q>=1 (3.29% vs 6.45% at Q=10, ~49% reduction) and its
GC content rises to ~94-99%, i.e. the linked arm is driven toward GC
saturation at strong Q. H_WS shrinks while H_conserving rises (GC-conserving
sites dominate the residual diversity). The independent arm also falls at
larger Q.

Caveats: M=64 fixed; u varied to sweep Q; mu and r scale with u; L=400;
only 3 seeds; burn=300/gens=300 is not a demonstrated equilibrium (no
split-half stationarity test or multi-start check was run); no direct
ancestry tracking; opportunity of actual tracts not yet instrumented in this
sweep. Preliminary, not a final test of the plateau.

## check_eb7 reproduction and ancestry (review of eb7d42f)

`check_eb7.py` reproduces the committed window (seeds 1-3, burn 300, gens 300):
Q=5.6 linked: GC 84.61%, WS 1.237%, cons 1.342%, total 2.579%; neutral
51.32/2.586/1.230/3.816. Q=10 linked 94.26/1.194/2.095/3.289; neutral
48.07/4.492/1.955/6.447. (Mean over seeds; earlier single-seed check noted.)

Extended windows (1800 gens, same seeds): pair-coalescence T by window
(Q=5.6 linked/neutral): 58.79/61.25, 60.72/63.33, 60.49/62.74; Q=10:
60.06/63.07, 61.89/62.69, 61.84/63.05. Linked-minus-neutral differences
-2 to -3 generations (modest); switch fraction 20 bp: 11.87% (Q=5.6),
18.5% (Q=10), identical across arms. T still << M (64) because the census
window is finite; T/M ~ 0.94-0.99 with linked slightly lower.

Realized coverage at Q=5.6 and 10: nominal u = 24.58% and 43.89%; using
clipped-geometric tract-hit probability with Poisson thinning gives
19.65% and 32.25% (as reviewer computed). Clipped mean length 18.426 bp,
Poisson denominator 20.616.

Not yet run: M=128/256 at fixed Q, fixed-per-generation-rate M sweep,
two neutral ancestry labels (winner vs fair), and δ=0 control pairs.

## Component integrity check (review note)

Simulation (linked, Q=10, 1201-1800) yields W/S share of total ~26%; the
18 census entries with total >=1% have median W/S share 0.799 (range
0.728-0.858). Fitted total scale 1.4973%, W/S scale 1.2176%; dividing the
latter by 0.799 gives 1.524% (internal consistency only; same observations).
Empirical free quantile slopes (256 entries, Nc>=1e4): total .117/.054/.039/.003;
W/S .114/.066/.046/.003; conserving .150/.090/.057/.018. The simulator's
uniform 3-alternative mutation rule and full-excess whole-tract choice are
unvalidated for this composition; composition is an outcome to predict.
