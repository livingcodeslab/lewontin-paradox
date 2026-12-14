# Phase 2 review findings

This is a review handoff for commit `82f8a211f5f6c475eae5b0a88a765696d47dcaeb`. The four supplied files are preserved unchanged. The patch is staged here as a review artifact, not applied to the analysis. No laboratory jobs were changed.

## Checks beyond the patch

1. **Finite-draw sign stability.** In the supplied synthetic example, a focal W allele has a GC advantage in each flank 16 bp away. Its exact directional exposure is about −0.0244. The supplied calculation gives probabilities of wrongly estimating positive exposure of 42.6%, 36.8%, 24.1%, and 8.2% at 16, 64, 256, and 1,024 draws per component, respectively. The mean-square correction does not correct thresholding at zero. This example does not estimate how often near-zero exposures arise in real data. Compare on fixed callable sites across seeds and investigate exact integration over tract boundaries.
2. **Match denominators.** In the original 125-entry results, the review reports the following linear mean-square exposure summaries. These are snapshots from the uncorrected run, not corrected results.

   | Site class | All callable sites | Eligible for sign analysis |
   |---|---:|---:|
   | GC-conserving | 0.846 | 0.345 |
   | GC-changing | 2.069 | 1.442 |

   Use the same eligible sites for model comparison; differences in boundary treatment can remain even on the shared set.
3. **Reciprocal alignment sensitivity.** Target-contig/window bootstrap keys may split overlapping biological information between reciprocal directions. Repeat the bootstrap separately by direction or use shared biological blocks before drawing conclusions about precision.

## Interpretation

The original 125/125 enrichment result is pending a corrected rerun. Even if that enrichment disappears, tract-level exposure under random arrangements remains possible. The open questions are its prevalence, its consistency, and what repeated biased transmission does to genealogies. This analysis does not change the empirical diversity plateau.

See the [supplied README](README.md) for the three patch fixes, reported calibration, and rerun order. Check any concurrent changes and use a separate checkout and fresh production output paths.
