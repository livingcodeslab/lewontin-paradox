# Stage 3 omnibus calibration and joint compatibility

Frozen protocol: `stage3_design.json` (commit before new outcome analysis).
Base: audited Stage 2 at `52d2cc3` / protocol `f46af5e` on `research/plateau-dialectic-2026-12`.

Stage 3 constructs a simulation-calibrated omnibus test over the five Stage 2
core statistics, preserving their dependence and refitting the shared location
in every simulation. It compares calibrated and original rules, inverts tests
into fixed-reference and free-scatter compatibility regions, evaluates composite
model adequacy, simulates shared cohorts to assess the original full-empty /
nested-nonempty pattern, and reports cohort contrast, leave-one-species-out,
phylogenetic, mutation/observation sensitivity and statistic contributions.
