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

## Reproduction

Run from the repository root with the Stage 1 inputs and R/ape available:

```sh
python3 analysis/plateau_level_matched_stage2/run.py
python3 analysis/plateau_level_matched_stage2/checks.py
```

`run.py` reads the frozen `stage2_design.json`, Stage 1 primary frames, tracked
mutation calibration and sensitivity inputs, and writes all `stage2_*.tsv`
outputs and `stage2_validation.json` in this directory. `checks.py` independently
recomputes cohorts, transforms, reference scatter, observed statistics,
compatibility summaries, interval/technical/phylogeny/validation consistency
from source inputs and does not require the untracked `.pi/` directory on a
fresh checkout. Full report: `docs/plateau-level-matched-stage2.md`.

Clean-checkout evidence is recorded in `clean_checkout_evidence.json` (Git
archive of commit 25f7b29; `run.py` and `checks.py` both pass; 17/17 file
hashes match). Model assignment evidence is in `model_routing_evidence.json`.
