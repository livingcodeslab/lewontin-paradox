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
* Asymptotic proof for T/M -> c; the proposed bound epsilon M/(1+b) <= E[T]
  <= M/epsilon^2 (epsilon = min(alpha, beta, 1-alpha, 1-beta), b = s k) is
  a verification target, not in Lean.
* Real nucleotides that switch GC class; mapping M to census size.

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
