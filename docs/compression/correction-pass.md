# Final correction pass (2026-12-16)

Applied after the author's read of `9238a2e`:

1. **Main §4 parameter sentence restored.** Immediately before the
   comparison with the empirical W/S scale:
   "Taking the midpoints of the human conversion-coverage and
   transmission-bias estimates gives $u = 7.875 × 10^{-6}$ and
   $δ = 0.178$. With $μ_{S→W} = 10^{-8}$, these values yield an expected
   heterozygosity bound of 0.71% and a crossover near $N_e = 178,000$."
2. **§5 slope rounding.** `+0.124` → `+0.125` (committed source value
   `0.1249`).
3. **Methods fringe threshold.** "within 0.05 of the low-density baseline"
   → "at least the low-density baseline minus 0.05" (one-sided
   implementation).
4. **Supplement heading cleanup.** Removed "Table moved from the main text"
   and its explanatory paragraph; renamed the section
   "Phylogenetic regressions of core heterozygosity".
5. **Unfinished height-budget sentence repaired.** Completed the GC→AT
   sentence with the implied central bound, about 0.51–0.62%.
6. **British spelling consistency.** Corrected remaining prose and caption
   spellings in both documents; corrected figure labels in `fig02_theory`,
   `fig05_exposure`, `fig_s_phase_pilot` and `fig_passenger_scaling` and
   regenerated those figures; corrected "Formalisation" wording and the
   corresponding supplement heading pointer.
7. **Bibliography audit.** Recorded in `docs/reference-audit.md`; six
   verified orphan entries removed (46 entries remain).
8. **Historical reference and cap language harmonised.** Supplement now
   calls `L = 0.0165` the historical reference (screened census maximum plus
   a margin), uses "screened frontier maxima" for the observed stratum
   maxima instead of "caps", and reports the fitted total-core asymptote as
   `A = 0.01497 (1.497%)` in the upper-quantile details. The median-share
   conversions use `f_ch = 0.835` and are compared with `0.01497`.
