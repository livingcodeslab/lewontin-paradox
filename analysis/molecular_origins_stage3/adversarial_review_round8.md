# Stage 3 adversarial review round8: APPROVE

Reviewer: lunaroute/glm-5.3 (thinking low, read-only; ephemeral session).

Raw output: `adversarial_review_round8_raw.md`.

## Verdict: APPROVE

I read the round-7 review and the changed files (`docs/molecular-origins-stage3.md`, `checks.py`, `README.md`, `lean/src/LewontinParadox/Stage3LinkageElasticity.lean`, `plot_stage3.R`, `lean_build_evidence.json`, plus `stage3_design.json` and `run.py` for cross-checking). Both blockers and the listed minor fixes are confirmed:

**Blocker 1 — withdrawn envelope in Lean module: fixed.** The header now reads only that intermediate linked predictions and linked elasticity are "explicitly unresolved in analysis/molecular_origins_stage3"; no envelope clause. Theorem statements/proofs are untouched (the evidence file records that only the header comment changed after the fresh build attempt, and the local rebuild passed 2,123 jobs, consistent with the unchanged source hash of the theorems).

**Blocker 2 — O(s/M) / "decreases with M" claim: fixed.** Report §3 now states the four-base vs eight-haplotype discrepancy is `5.49e-5` at M=4, `6.84e-5` at M=5, "at most `6.9e-5` and its M-scaling is undetermined" — no order claim. The `checks.py` comment above the `diffs` loop says the same, and the code asserts only `max(diffs) < 1e-4`.

**Minor fixes verified:** dead `if False else` conditional gone (plain metrics load); only `stage3_small_eight_haplotype_validation.tsv` is written and referenced (README, report §3); §1 counterexample is explicitly "(auditor-supplied illustration; no current-tree artifact)"; §5/figure descriptions now match panel D (required suppression vs Nc) and panel B includes the neutral `pi_co` curve (plot pB plots all three scenarios); `stage3_design.json` retains `no_envelope: true` and the unresolved status consistently with the report.

**Two non-blocking notes (no action required for approval):**
1. `README.md` and report §4 still list `stage3_summary.tsv` among `run.py` outputs, but `run.py` does not write that file. This is the residual of round 7's minor README item — a documentation inaccuracy, not a scientific contradiction, so it does not block.
2. I could not locate the "discovery note" file at any path I tried (`discovery_note.{md,txt}`, `stage3_discovery_note.md`, several `research/plateau-dialectic-2026-12/` variants, etc.). If you give me its exact path I'll confirm it too, but all substantive artifacts are mutually consistent.

No blocking contradiction remains.
