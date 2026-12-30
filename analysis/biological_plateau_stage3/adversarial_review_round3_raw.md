agent-comms: identity slot pi (/moosefs/erikg/lewontin-paradox) is held by live pid 2167777; running with an ephemeral identity
Agent Comms web UI: http://127.0.0.1:19885
To pair the hosted dashboard with this bridge, open http://127.0.0.1:19885/pair in the browser you use
All five material defects plus the two environment points have been verified as corrected in code, outputs, and prose. Raw review:

## Verified corrections

1. **Shared full-SweepGA repeat masking** — `exact_branch.py` now passes the complete SweepGA PAF (`r.paf_path`) as `repeat1` for shared-coordinate C tasks; `matched_site_stats.c` accepts optional full-alignment repeat PAFs (`collect_spans` over `repeat1`/`repeat2`) so uniqueness is evaluated against the complete branch alignment, not the extracted subset. A dedicated synthetic regression (`synthetic_repeat_mask_from_full_paf`, expected `repeat_excluded=10`) exercises exactly this. Outputs confirm forward Aegotheles: 9,169,504 repeat-excluded, 732,531,693 callable, 4,333,330 mismatches among 741,701,197 raw shared bases; totals 6,783,527,273 excluded / 248,112,146,503 callable / 767,417,056 mismatches over 185 directions. `validation.py` asserts these exact values and the identity `repeat_excluded == raw_matched − unique_matched`.

2. **Consistent denominators** — `discrepancy.py` computes all-187 ratios from all-187 direction sums (callable fraction 0.9747040915510914, mismatch reduction 0.15354129268544303) and frozen-pair ratios from frozen sums (0.9737142525342922 / 0.15289841840707885) with matching legacy denominators (290,918,036,364/784,842,767 vs 275,853,322,355/778,129,115). `validation.py` independently recomputes all four ratios from the direction table; docs report 97.47%/15.35% (all-187) and 97.37%/15.29% (frozen) — the prior 92.33%/16.01% mixing is gone. Species legacy benchmarks use the frozen-pair denominator (`legacy_benchmark_pi_core = legacy_benchmark_pi_core_frozen`, verified per-species in `species_frozen_legacy_benchmark_error`), with the all-187 benchmark retained as a sensitivity column (Tursiops 5.4843e-4 vs frozen 4.4746e-7 both asserted).

3. **All-185 exact-pair source mask reconciliation** — `exact_mask_reconcile.py` reproduces matches, masked columns/runs, mismatches (X minus masked), `target_cols` (matches + unmasked mismatches + gap_target) and `pi_snv` for all 185 directions: 28,909 columns, 1,028 runs, 147 directions, forward Aegotheles 776/28, all classified `recovered_source_mask_x20_and_target_cols_rule` with zero max pi reconstruction error. The C-side `mask_x_run=20` token counter implements the run rule (with the carry-over across adjacent X tokens); validation asserts both summary and per-row identities.

4. **Site-set union includes exact/shared** — `bounds.py` unions ten envelopes (legacy species all/core/primary, directional, exact all/core/primary, shared all/core/primary); exact primary max 0.458008461589 (above the prior 0.457615 direct max) now sets the union upper endpoint; union `0.3857109430713801–0.458008461589` is read by `model_requirements.py` (`empirical_matched_gc_envelope`) and `scaled_neutral_stage3.py` (`gc_bound_hi` asserted = 0.458008461589). Conservative upper 0.8259873393877184 propagated consistently.

5. **Pointwise relaxation** — `eval_bounds(..., pointwise=True)` computes per-x feasible `f_x` intervals with no constant-aggregate-GC coupling; grid output records 14,063 rows with 0 joint-but-not-pointwise; validation verifies the implication, the symmetric/asymmetric common-envelope formula (independent recomputation, <1e-12), the direct feasible replay, and 0 empirical overlaps/witnesses. Docs/discovery note describe it correctly as a necessary relaxation.

6. **Environment points** — `run_empirical.py` resolves current masks to tracked relative paths under `analysis/biological_plateau_stage3/current_masks/` (185 files, asserted to start with that prefix and to exist); the original-checkout absolute-path dependency is gone. Lean wording in docs and the discovery note states the fresh non-cached build timed out during Mathlib dependency compilation (~287/1,398 jobs), not cloning.

**Cross-artifact consistency**: README, `stage3_design.json`, docs, discovery note, and all summary JSONs agree on the headline numbers (2665888 shared records, 608/343/265 case split, scenario failure counts summing to 265, suppression 50.57–31421 median 129.62, Canis/Aegotheles/Tursiops regressions, 191-row unavailable table with 102 nonidentifiable + 89 recoverable). Validation (225 checks, raising on failure, including independent recomputations) and `checks.py` (asserting headline numbers against the TSVs) are non-vacuous and both pass.

## Non-blocking notes

- `bounds.py` and `discrepancy.py` both write `stage3_unavailable_comparisons.tsv` (90-row then 191-row versions). Execution order leaves the correct 191-row file (asserted by checks), but the duplicate writer is a latent hazard if script order changes.
- The exact-branch C tasks use the exact PAF itself for uniqueness ("-" repeat args); this is sound given the verified zero exact repeat exclusions, but the claim rests on the dataset property rather than a structural guarantee.
- `discrepancy.py` summary stores `tursiops.matched_core_pi` with reduced precision (4.474623345e-07) due to `%.12g` float formatting; harmless since full-precision values are asserted elsewhere.
- Figures were not inspected (no directory listing available with read-only tooling); heading fixes are claimed in the design note and docs but unverified here.

**VERDICT: APPROVE**
Extension error (<boundary>): turn_end could not resolve the persisted assistant entry ID
Extension error (/home/erikg/.pi/agent/npm/node_modules/@narumitw/pi-btw/dist/index.ts): This extension ctx is stale after session replacement or reload. Do not use a captured pi or command ctx after ctx.newSession(), ctx.fork(), ctx.switchSession(), or ctx.reload(). For newSession, fork, and switchSession, move post-replacement work into withSession and use the ctx passed to withSession. For reload, do not use the old ctx after await ctx.reload().
