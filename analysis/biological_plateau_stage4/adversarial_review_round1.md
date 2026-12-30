# Stage 4 local adversarial review, round 1

Model: `lunaroute/glm-5.3` (read-only, low thinking). Verdict: **REJECT** on
three localized defects; all mathematics and headline numbers verified
consistent with Stage 3 tables.

1. `stage4_benchmark_sensitivity.tsv` column `<def>_matched_over_exact`
   actually stored matched/benchmark ratio; JSON summary name was correct.
   Fixed to `<def>_matched_over_benchmark`.
2. `endpoint_explicitly_in_grid` was a tautology (`L == L`). Replaced by
   grid-specific `contains_exact_endpoint` computed as `np.any(X == L)` and
   summary flags for truncated/exact/refined grids; checks assert
   `[False, True, True]`.
3. `stage4_focal_bounds.json` model string overstated point identification
   at `f=1`; at `f=1` the interval is the aggregate envelope `[E_lo,E_hi]`.
   Reworded consistently with the report and disposition.

All three fixes are local and require no change to conclusions.
