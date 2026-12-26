# Stage 2 level-matched generative analysis

Frozen protocol: `stage2_design.json` (commit this file before new fitting or outcome analysis).
Base: audited Stage 1 at `45a7049` on `research/plateau-dialectic-2026-12`.

The Stage 2 analysis extends Stage 1 with a level-matched generative model of
high-census heterozygosity using the symmetric four-nucleotide transform
`Y = log10(H/(4*(1-4H/3)))`, `X = log10(Nc)`, bird/fish mutation calibration,
shared high-census location adjustment, paired-mask simulation, lower-census
birds/fish residual-scatter references, mutation/observation/census/phylogeny
sensitivity, and frozen compatibility, compensation, upper-edge and validation
rules. Both high-census thresholds are exploratory and previously inspected.
The protocol was frozen before new fitting; executable analysis, outputs,
checks and report follow in subsequent commits.
