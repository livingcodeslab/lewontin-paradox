# Stage 3 omnibus calibration and joint compatibility

Frozen protocol: `stage3_design.json` (commit before new outcome analysis).
Base: audited Stage 2 at `52d2cc3` / protocol `f46af5e` on `research/plateau-dialectic-2026-12`.

Stage 3 constructs a simulation-calibrated omnibus test over the five Stage 2
core statistics, preserving their dependence and refitting the shared location
in every simulation. It compares calibrated and original rules, inverts tests
into fixed-reference and free-scatter compatibility regions, evaluates composite
model adequacy, simulates shared cohorts to assess the original full-empty / nested-nonempty
pattern and the prespecified calibrated-rule pattern, and reports cohort
contrast, leave-one-species-out, phylogenetic, mutation/observation sensitivity
and statistic contributions. Post-audit corrections are recorded in
`stage3_protocol_amendment.json`; the frozen `stage3_design.json` is unchanged.

## Run and outputs

```sh
python3 analysis/plateau_joint_calibration_stage3/run.py
python3 analysis/plateau_joint_calibration_stage3/checks.py
```

`run.py` reads the frozen `stage3_design.json`, Stage 2 audited inputs and
mutation/reference data, and writes all `stage3_*.tsv` outputs plus
`stage3_validation.json`. `checks.py` independently replays the 1,824-cell
primary calibration grid, 180 validation rows, four-member regions, four
lower-tail composite p-values, all 81 cohort-discrepancy rows (two faithful
Stage 2 original-grid rules across frozen and exploratory supported models plus
the frozen calibrated rule; shared both-mask empty counts, observed-level notes, all tied is_min_p flags and free-scatter beta=1 tie counts), 32 census endpoint results with matched
innovations and paired draws, all 1,344 sensitivity cells, direct cohort
contrasts with corrected MCSE, 56 leave-one-out rows with component deltas and
phylogenetic PIC/PGLS-style contrasts (R/ape); it has no mandatory `.pi`
dependency on a fresh checkout.
Report: `docs/plateau-joint-calibration-stage3.md`.

Model-routing evidence is in `model_routing_evidence.json` and the read-only
writing-worker review is in `writing_worker_review.md`. Clean-checkout evidence
is recorded in `clean_checkout_evidence.json`.
