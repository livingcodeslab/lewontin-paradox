# Linked conversion pseudoselection: scaling verdict (research branch)

All numbers below are **synthetic fixtures**, not estimates of real rates.
`M = 2N` is the model copy number, not a census size.

## What the reference checks show

* `python3 analysis/passenger/passenger_reference.py`
  - two-locus pair-genealogy solver matches full four-haplotype forward
    enumeration in 40 comparisons (M = 2,3,4,6);
  - three-site eight-haplotype fixture: center A transmission is .75 / .25 /
    .50 for ATT/GAC, AAT/GTC, ATC/GAT at delta = 0.25; the gBGC control and
    the linked arm share the identical flank law;
  - M = 4 stationary center diversities: 0.0707901323 (neutral), 0.0707901323
    (gBGC control), 0.0684876070 (linked);
  - M = 32, s = 0.25, r = 0, alpha = 0.125, beta = 0.0625: mean ancestry time
    32 for k = 0 and 27.18391488 for k = 1.

## Scaling (two-locus pair system, exact finite-state solve)

Command: `python3 analysis/passenger/scaling_study.py`
Outputs: `results/vgp500/v1/passenger_scaling.tsv`,
`results/vgp500/v1/figs/fig_passenger_scaling.pdf`.

Fixed per-generation rates s = 0.25, alpha = 1/8, beta = 1/16, nu = 0.01.

| arm | M=32 T/M | M=256 T/M | M=512 T/M | log-log slope 32-256 |
|---|---:|---:|---:|---:|
| neutral | 1.000000 | 1.000000 | 1.000000 | 1.000 |
| gBGC control (k=0) | 1.000000 | 1.000000 | 1.000000 | 1.000 |
| linked (k=1, r=0) | 0.849497 | 0.797816 | 0.793942 | 0.9701 |
| linked (k=1, r=0.125) | 0.908701 | 0.884307 | - | 0.9871 |

* Controls give T = M exactly (T/M = 1).
* Full coupling (k = 1, r = 0) gives a **constant fractional reduction** of
  the center pair-coalescence time: T/M falls from 0.98 (M=4) to 0.794
  (M=512), and the gap M - T is proportional to M at large M (doubling ratio
  -> ~2.04 at M=512; slope 0.970 over 32-256 and 0.985 over 256-512). T
  keeps growing linearly in M, so there is **no finite limit**; the data so
  far are consistent with T ~ c·M, c ~ 0.79, not with slower-than-linear
  growth. An asymptotic argument for the constant c is still missing.
* With recombination r = 0.125 the reduction is smaller (T/M 0.884 at 256,
  slope 0.987).
* Using the paper's human tract-length mixture to set the coupling
  k = K(d) (conditional co-coverage at spacing d) gives only tiny effects:
  T/M = 0.993 at d = 50 bp (k = 0.211), 0.996 at 100 bp, 0.998 at 300 bp,
  0.9997 at 1 kb, ~1.000 at 3 kb. Event coverage is separate from this
  conditional co-coverage; no joint-coverage/interval-start integration over
  arbitrary spacings is implemented yet.

## What remains unresolved

* Asymptotic status of T/M for k ~ 1 (constant fraction vs slowly vanishing).
* The full three-site/interval model with arbitrary spacing and shared
  interval starts (the two-locus pair solver only uses a scalar k).
* Real nucleotides that can switch GC class (the model keeps the passenger
  GC-conserving; W/S sites can mutate class).
* Mutation-selection-drift at W/S sites is reduced to the given marker
  rates; no nucleotide-level mutation model is included.
* Mapping the model's M to survey census size N_c is not attempted.
