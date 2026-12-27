# Stage 4: mask influence and deletion stability

Frozen protocol: `stage4_design.json` (committed before new outcome analysis).
Base: audited Stage 3 at `56a24ed` (`28c14b6` plus `stage3_protocol_amendment.json`;
`docs/plateau-joint-calibration-stage3.md`) on `research/plateau-dialectic-2026-12`;
Stage 2 base `52d2cc3` / protocol `f46af5e`; Stage 1 base `45a7049`.

Stage 4 extends Stage 3 by (i) reproducing the audited 1,824-cell primary grid
and baseline region summaries; (ii) performing complete fixed-reference and
free-scatter calibrated-omnibus grid rescans for all 28 mask-cohort-specific
species deletions (2 masks × (9 full-cohort deletions + 5 nested-cohort
deletions)), refitting shared location and recalibrating every changed design;
(iii) reconciling all 56 previous fixed-candidate influence checks, including
the 13 prior flips, with region-level changes; (iv) inventorying mask-specific
inputs and comparing both masks under the pooled, legacy-only and current-only
reference-scatter calibrations and the 17 common absolute sigma values;
(v) performing paired, order-aware substitutions of the two permitted primary
model inputs (high-census H and lower-reference H) and an observation-variance
proxy sensitivity; (vi) independently confirming consequential boundary cells;
(vii) validating held-out size for every deletion/substitution/baseline
dataset; and (viii) ranking species-specific measurement priority from
reproducible design influence.

The model, transform, five core statistics, calibrated omnibus (`p_omni` > 0.05
compatible), beta grid (19 values), paired-mask `rho_mask`, mutation calibration
and Gaussian shared-location nuisance refit are retained from audited Stage 3.
The Stage 4 sigma grid adds the two per-mask reference calibrations to the
24-value Stage 3 grid (26 values total). New deletion and substitution grids
use matched master paired innovations across masks, deletions and nested
subsets (`B_cal=B_test=2000`); consequential boundary cells use independent
confirmation (`B_cal=B_test=4000`). Held-out size validation uses `B_val=2000`
and the frozen tolerance `|rate-0.05| <= 0.02`.

Region emptiness is calibrated compatibility under a specified model and grid;
it is not composite-model adequacy or rejection. Both cohorts and masks are
exploratory, previously inspected samples. H substitutions combine the whole
legacy/current window-mask definition and upstream covariates are inventoried
rather than substituted; hybrid input states are functional counterfactuals,
not biological samples. No causal mechanism, asymptotic ceiling or new
species-specific recombination/demography calibration is inferred.

## Run and outputs

```sh
python3 analysis/plateau_mask_influence_stage4/run.py
python3 analysis/plateau_mask_influence_stage4/checks.py
```

`run.py` reads the frozen protocol, audited Stage 3 baseline outputs and Stage 2
audited inputs, validates species/input alignment and baseline reproduction,
then writes all `stage4_*` TSVs and JSON outputs listed in
`stage4_design.json`. `checks.py` independently replays baseline reproduction,
all 28 deletion grids, mask-reference and substitution grids, boundary
confirmation cells and held-out validation rows, verifies the 56-row LOO
reconciliation and every structural invariant, and has no mandatory `.pi`
dependency on a clean checkout.

Post-audit corrections are recorded transparently in `stage4_protocol_amendment.json`; the frozen `stage4_design.json` is retained unchanged.
Report: `docs/plateau-mask-influence-stage4.md`.
Discovery note: `.pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-4.md`.
Model-routing evidence is in `model_routing_evidence.json`, writing-worker
review in `writing_worker_review.md`, and clean-checkout reproduction evidence
in `clean_checkout_evidence.json`.
