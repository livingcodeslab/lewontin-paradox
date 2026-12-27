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

## Run and outputs

```sh
python3 analysis/plateau_joint_calibration_stage3/run.py
python3 analysis/plateau_joint_calibration_stage3/checks.py
```

`run.py` reads the frozen `stage3_design.json`, Stage 2 audited inputs and
mutation/reference data, and writes all `stage3_*.tsv` outputs plus
`stage3_validation.json`. `checks.py` independently replays the 1,824-cell
primary calibration grid, 180 validation rows, four-member regions, composite
adequacy, 15 cohort-discrepancy rows, all 1,344 sensitivity cells, direct
cohort contrasts, 56 leave-one-out rows and phylogenetic PIC/PGLS-style
contrasts (R/ape), and has no mandatory `.pi` dependency on a fresh checkout.
Report: `docs/plateau-joint-calibration-stage3.md`.

Model-routing evidence is in `model_routing_evidence.json` and the read-only
writing-worker review is in `writing_worker_review.md`. Clean-checkout evidence
is recorded in `clean_checkout_evidence.json`.
