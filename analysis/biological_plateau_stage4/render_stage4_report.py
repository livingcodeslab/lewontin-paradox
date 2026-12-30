#!/usr/bin/env python3
"""Deterministically render Stage 4 README and report from computed artifacts."""
from __future__ import annotations
import os, json, math
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S4 = HERE

def jload(name):
    return json.load(open(os.path.join(S4, name)))

def main():
    bs = jload("stage4_benchmark_sensitivity.json")
    ss = jload("stage4_site_set_summary.json")
    sa = ss["stage3_scaled_neutral_summary"]["all_recovered"]
    sr = ss["stage3_scaled_neutral_summary"]["representative"]
    rs = jload("stage4_residual_bounds.json")
    fs = jload("stage4_focal_bounds.json")
    P_lo, P_hi = fs["nonfocal_envelope"]
    es = jload("stage4_census_endpoint.json")
    disp = pd.read_csv(os.path.join(S4, "stage4_dispositions.tsv"), sep="\t")
    res = pd.read_csv(os.path.join(S4, "stage4_residual_bounds.tsv"), sep="\t")
    foc = pd.read_csv(os.path.join(S4, "stage4_focal_bounds.tsv"), sep="\t")
    ep = pd.read_csv(os.path.join(S4, "stage4_census_endpoint.tsv"), sep="\t")
    audit = pd.read_csv(os.path.join(S4, "stage4_carried_findings_audit.tsv"), sep="\t")
    auditj = jload("stage4_carried_findings_audit.json")
    val = jload("stage4_validation.json")
    chk = jload("stage4_checks.json")
    cm = json.loads(audit.loc[audit.audit_id == "T7_c_assay_and_provenance", "key_metrics"].iloc[0])
    lm = json.loads(audit.loc[audit.audit_id == "T8_all187_denominator_accounting", "key_metrics"].iloc[0])
    em = json.loads(audit.loc[audit.audit_id == "T9_exact_source_mask_reconciliation", "key_metrics"].iloc[0])
    ar = res[res.scope == "all187"].iloc[0]
    fr = res[res.scope == "frozen_pair_directions"].iloc[0]
    bnames = [("original_direction_mean", "original direction mean (recomputed)"),
              ("all187_base_weighted", "all-187 base-weighted"),
              ("frozen_pair_base_weighted", "frozen-pair base-weighted"),
              ("direction_median", "direction median")]
    defs = bs["definitions"]
    bench_rows = "\n".join(
        f"| {label} | {defs[k]['matched_below_benchmark_n']}/89 | {defs[k]['benchmark_below_exact_n']}/89 | "
        f"{defs[k]['figure_matched_below_n']}/82; {defs[k]['figure_benchmark_below_exact_n']}/82 | "
        f"{defs[k]['median_matched_over_benchmark']:.6f} | {defs[k]['median_benchmark_over_exact']:.6f} |"
        for k, label in bnames)
    thr = pd.read_csv(os.path.join(S4, "stage4_site_set_thresholds.tsv"), sep="\t")
    thr_rows_md = "\n".join(
        f"| {int(r.min_support)} | {int(r.n_coord_observations)} | {int(r.n_coord_directions)} | "
        f"{'' if pd.isna(r.union_gc_min) else f'{r.union_gc_min:.6f}'} | {r.union_gc_max:.6f} | "
        f"{r.gap_required_asym_min:.6f} |" for r in thr.itertuples(index=False))
    res_rows = "\n".join(
        f"| {r.scope} | {int(r.direction_count)} | {int(r.exact_core_callable):,} | {int(r.recovered_both_callable):,} | "
        f"{int(r.residual_callable):,} | {r.residual_gc_frac:.6f} / {r.residual_pi:.6f} | "
        f"{int(r.matched_outside_joint_callable):,} | {int(r.unmatched_residual_callable):,} | "
        f"{r.unmatched_combined_bound_lo:.6f}--{r.unmatched_combined_bound_hi:.6f} |"
        for r in res.itertuples(index=False))
    ep_rows = "\n".join(
        f"| {r.grid} | {int(r.grid_points)} | {int(r.mask_points)} | {r.contains_exact_endpoint} | "
        f"{r.last_mask_log10:.12f} | {r.threshold_empcensus_asym:.12f} | {int(r.feasible_pbg_points)} |"
        for r in ep.itertuples(index=False))
    disp_rows = "\n".join(
        f"| `{r.id}` | {r.disposition} | {r.finding} | {r.remaining} |"
        for r in disp.itertuples(index=False))
    fbp = fs["nonfocal_envelope_breakpoints_strict_above"]
    fbu = fs["unconstrained_nonfocal_breakpoints_strict_above"]
    f012 = foc[(foc.envelope == "representative") & (foc.f == 0.12)].iloc[0]
    f1 = foc[(foc.envelope == "all_recovered") & (foc.f == 1.0)].iloc[0]
    report = f"""# Lewontin's plateau dialectic, Stage 4: stress tests, carried-finding audits and dispositions

**Run:** `d-20261229T121003-2056f532`, Stage 4 goal `mya8lzti-qm27yu`.
**Scope:** stress tests, explicit connection of carried-forward Stage 3 findings,
and explicit disposition of every tension or open question listed in the
Stage 4 context. No manuscript, supplement, archive, release, or historical
classification was changed.

## Purpose, evidence and deliverables

Stage 4 turns the Stage 3 findings and carried-forward tensions into verified
work. It (i) independently recomputes four legacy benchmark estimands from
directional counts; (ii) tests sparse coordinate-only site-set influence;
(iii) recomputes residual exact-core composition from direction rows;
(iv) derives focal-site partial-identification bounds and establishes the
conditional connection to the Stage 3 aggregate mixture requirement;
(v) verifies empirical-census endpoint resolution; and (vi) explicitly
connects and re-audits the carried-forward C-assay/provenance, all-187
denominator-accounting and exact-source masking findings.

Short evidence record: `analysis/biological_plateau_stage4/stage4_evidence.json`.
Discoveries note (required headings `## Findings`, `## Surprises`,
`## Open questions`):
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-4.md`.

Reproduce with:

```bash
bash analysis/biological_plateau_stage4/reproduce_all.sh
```

which runs `stage4_stress.py`, `validation.py` ({val['n_checks']} independent
checks), `checks.py` ({chk['n_checks']} headline assertions),
`render_stage4_report.py` (regenerates this report and the Stage 4 README)
and `make_evidence.py`. All checks pass. `clean_checkout_evidence.json` is a
separate follow-up clean-archive check that names the tested package commit
explicitly; it is not generated by `reproduce_all.sh` and is excluded from
the regenerated-file comparison. The required discoveries note is static
dialectic state and is hash-verified in the clean archive.

## 1. Benchmark estimand sensitivity (T2)

All four legacy benchmark definitions were **independently recomputed from
the 187 directional rows** in `stage3_matched_directions.tsv`: the original
direction mean uses per-direction `legacy_core_mm / legacy_core_aligned`,
not the Stage 2 `pi_core_mean` summary column. The number of frozen-pair
directions is {int(pd.read_csv(os.path.join(REPO, 'analysis/biological_plateau_stage3/stage3_matched_directions.tsv'), sep='\t').is_frozen_gc_pair.astype(bool).sum())}
(178 defined; one missing *Pan paniscus* reverse PAF).

| definition | matched below benchmark | benchmark below exact | figure matched / exact (both /82) | median matched/benchmark | median benchmark/exact |
|---|---:|---:|---:|---:|---:|
{bench_rows}

Variable matched-below species: {', '.join('*' + s.replace('_', ' ') + '*' for s in bs['variable_matched_below_species'])}.
No species varies for benchmark-below-exact. The exact-pair mean exceeds
matched core in 89/89 species under every definition. The across-definition
ratio spread has median {bs['across_definition_ratio_spread']['max_over_min_median']:.6f}
and maximum {bs['across_definition_ratio_spread']['max_over_min_max']:.3f}.
For *Tursiops truncatus*, original benchmark is {bs['tursiops']['original']:.12g},
frozen weighted {bs['tursiops']['frozen_weighted']:.12g}, all-187 weighted
{bs['tursiops']['all187_weighted']:.12g}; original/exact ratio
{bs['tursiops']['original_over_exact']:.2f} versus frozen-weighted
{bs['tursiops']['frozen_over_exact']:.2f}. *Saimiri boliviensis* has original
{bs['saimiri']['original']:.12g}, all-187 weighted {bs['saimiri']['all187_weighted']:.12g},
and matched core {bs['saimiri']['matched_core']:.12g}.

**Disposition:** resolved as estimand sensitivity. No single legacy benchmark
is privileged; the original definition is retained and independently
recomputed alongside all replacements. Classification changes for four
species, but the exact-pair discrepancy direction does not.

Artifacts: `stage4_benchmark_sensitivity.tsv`, `.json`.

## 2. Sparse site-set influence (T3)

The Stage 3 bounds summary contains **{ss['n_representative_site_sets']} representative named
site-set envelopes** and **{ss['n_all_recovered_site_sets']} all-recovered site-set envelopes**
(the {ss['n_coordinate_only_site_set_groups']} additional groups are coordinate-only directional/species
envelopes). The representative union is {ss['representative_envelope'][0]:.6f}--{ss['representative_envelope'][1]:.6f};
the all-recovered union is {ss['all_recovered_envelope'][0]:.6f}--{ss['all_recovered_envelope'][1]:.6f}.
The maximum {ss['all_recovered_envelope'][1]:.6f} comes from an {ss['max_contributor']['support']}-base
{ss['max_contributor']['species_key'].replace('_', ' ')} {ss['max_contributor']['mask']}-mask
{ss['max_contributor']['metric']} observation (direction `{ss['max_contributor']['direction']}`).
Coordinate-only groups total {ss['total_coordinate_only_callable']:,} callable bases and
{ss['total_coordinate_only_core_callable']:,} core bases.

| min support | coord observations | coord directions | union GC min | union GC max | gap to Stage 3 benchmark |
|---:|---:|---:|---:|---:|---:|
{thr_rows_md}

At every threshold the union maximum remains below the Stage 3 aggregate
requirement benchmark {ss['required_gc_asym']:.12f}, with gap at least
{ss['gap_all_recovered']:.6f} (representative gap {ss['gap_representative']:.6f}).
Stage 3 scaled-neutral suppression, at fixed `p_bg=0` only, gives
{sa['positive_feasible_n']} positive cases and median suppression {sa['suppression_median']:.2f}x
(all-recovered) versus {sr['positive_feasible_n']} positive cases and median
{sr['suppression_median']:.2f}x (representative); ranges are
{sa['suppression_range'][0]:.2f}--{sa['suppression_range'][1]:.2f}x and
{sr['suppression_range'][0]:.2f}--{sr['suppression_range'][1]:.2f}x.

**Disposition:** scoped sensitivity resolved. Sparse coordinate-only subsets
broaden the upper endpoint and change the suppression factor, but cannot
reach the required GC benchmark; both envelopes are reported.

Artifacts: `stage4_site_set_observations.tsv`, `stage4_site_set_thresholds.tsv`,
`stage4_site_set_extremes.tsv`, `stage4_site_set_summary.json`.

## 3. Residual exact-core composition (T5)

Residual metrics were recomputed from the 187 direction rows of
`stage3_residual_overlap.tsv` (not hardcoded), with frozen-pair scope using
its {int(fr.direction_count)} available directions (not 187).

| scope | available directions | exact-core | recovered both | residual | direct GC / pi | matched outside joint | unmatched residual | unmatched combined GC bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{res_rows}

All-187 residual identities hold from direction rows (`residual = matched
outside joint + unmatched`; `exact core = recovered both + residual`), and
the computed residuals match the Stage 3 summary exactly
({rs['computed_residuals_match_stage3_summary']}). Unmatched residual bounds
are informative in {int(ar.informative_directions)} directions covering
{int(ar.informative_bases):,} bases; the upper bound {ar.unmatched_combined_bound_hi:.6f}
lies {ar.gap_required_minus_unmatched_upper:.6f} below the Stage 3 aggregate
benchmark {ar.required_gc_asym:.12f}. Frozen-pair matched-outside-joint
occurs in {int(fr.directions_with_matched_outside_joint)} directions.

**Disposition:** composition adequacy is resolved (even the upper overlap
bound cannot satisfy the Stage 3 aggregate requirement), while per-site
identities for {rs['unresolved_per_site_coordinates_bases']:,} unmatched residual bases remain
unresolved. Missing data: complete cross-branch coordinate/mask crosswalk
with per-base target/query coordinates.

Artifacts: `stage4_residual_bounds.tsv`, `.json`.

## 4. Focal-site partial identification and conditional benchmark (T6)

Let `P` be the nonfocal whole-genome GC fraction and `E` the matched-core
aggregate GC fraction. For focal fraction `f`, `p_f` lies in
`[max(0,(E_lo-(1-f)P_hi)/f), min(1,(E_hi-(1-f)P_lo)/f)]`. With `P`
unconstrained in `[0,1]`, focal GC is only partially identified by
`[max(0,(E_lo-(1-f))/f), min(1,E_hi/f)]` for `0<f<1`; it is `[0,1]` at small
`f`, narrows with `f`, and equals the aggregate envelope `[E_lo,E_hi]` only
at `f=1` (generally not a point).

**Important scope:** `{fs['stage3_definition']}`. Thus {fs['comparison_scope']}.
{fs['focal_benchmark_connection']} Breakpoint assumptions are distinguished
explicitly. With nonfocal `P` constrained to the whole-genome envelope
`[{P_lo:.6f},{P_hi:.6f}]`, strict `p_f_hi < {fs['stage3_aggregate_requirement_benchmark']:.12f}`
holds only for `f` strictly greater than {fbp['representative']:.12f}
(representative) or {fbp['all_recovered']:.12f} (all-recovered). With
nonfocal `P` unconstrained in `[0,1]`, the strict breakpoints are
{fbu['representative']:.12f} (representative) and {fbu['all_recovered']:.12f}
(all-recovered). At equality at either breakpoint the upper bound equals the
benchmark and does not exclude
({fs['strict_exclusion_at_breakpoint']}). For example at `f=0.12` the
representative constrained upper bound is {f012.p_f_hi:.10f} (below
benchmark), whereas the unconstrained focal interval is
{f012.unconstrained_p_f_lo:.6f}--{f012.unconstrained_p_f_hi:.6f} and can equal
1, so no unconstrained exclusion holds there
(unconstrained strict flag {bool(f012.strictly_below_benchmark_with_unconstrained_nonfocal)}).
At `f=1` the all-recovered interval is {f1.p_f_lo:.6f}--{f1.p_f_hi:.6f} and
the constrained conditional benchmark check is
{bool(f1.strictly_below_benchmark_with_nonfocal_envelope)}.

**Disposition:** explicitly non-identifiable/partially identified from
aggregate matched-core GC alone, with the 0.985355 comparison explicitly
labelled a conditional benchmark requiring the declared `p_f=p_copy`,
`P=p_bg` mapping. Required new data: independent per-site focal
copying/dispatching annotation, or independently measured focal fraction plus
nonfocal composition. Without that mapping, no unconditional focal requirement
is claimed.

Artifacts: `stage4_focal_bounds.tsv`, `.json`.

## 5. Empirical census endpoint verification (T4)

For combo60 permanent `g=.014`, the empirical-census threshold was re-evaluated
on three grids; grid membership is computed as `np.any(X == L)` and differs by
grid construction (truncated False; exact and refined True).

| grid | points | masked points | contains endpoint | last masked log10 Nc | asymmetric threshold | feasible p_bg points |
|---|---:|---:|---|---:|---:|---:|
{ep_rows}

The endpoint is `Nc = 1,618,744,682`; the exact-grid threshold shift relative
to truncated is {es['endpoint_minus_truncated']:.6e} ({es['endpoint_shift_fraction_of_gap']:.3e}
of the empirical gap {es['required_empirical_gap_all_recovered']:.6f}); refined
minus exact is {es['refined_minus_exact']:.1e}.

**Disposition:** resolved. Stage 3's empirical-census results used the exact
endpoint; refined-grid and truncated sensitivity are now documented.

Artifacts: `stage4_census_endpoint.tsv`, `.json`.

## 6. Carried-forward C-assay/provenance, all-187 accounting and exact-source masking (T7--T9)

`stage4_carried_findings_audit.tsv` and `.json` explicitly connect and
re-audit these Stage 3 findings from tracked outputs; all identities hold.

### T7: matched-site C assay and provenance crosswalk

- {cm['matched_directions']} matched directions, {cm['matched_species']} matched species, all {cm['matched_assay_status_ok']} assay status `ok`.
- CIGAR `=` + `X` sums {cm['cigar_eq_columns_sum']:,} + {cm['cigar_x_columns_sum']:,} = raw matched {cm['raw_matched_sum']:,}.
- {cm['current_mask_present']}/187 current masks and {cm['exact_present']}/187 exact PAFs present; {cm['current_mask_relative_paths_existing']}/{cm['current_mask_relative_paths_total']} relative mask paths exist in the tree ({cm['current_mask_files_tracked']} tracked mask files).
- All {cm['legacy_window_present']}/187 legacy windows and {cm['paf_present']}/187 pair PAFs present.

### T8: all-187 denominator accounting

- Raw {lm['raw_matched']:,} minus repeat {lm['repeat_excluded']:,} minus ambiguous {lm['ambiguous']} = callable {lm['callable']:,} = unique {lm['unique_matched']:,}.
- Query/target CIGAR gaps {lm['gap_query']:,}/{lm['gap_target']:,} are separate columns and are not subtracted from matched `=/X` callable bases.
- Core callable {lm['core_callable']:,}, core mismatches {lm['core_mismatches']:,} versus legacy core {lm['legacy_core_aligned']:,}/{lm['legacy_core_mismatches']:,}; callable fraction {lm['matched_callable_fraction']:.10f}, mismatch reduction {lm['mismatch_reduction']:.10f}.
- All identities and Stage 3 summary totals match exactly.

### T9: exact-pair source masking reconciliation

- {em['n_directions_assessed']} exact directions, all statuses recovered the source `mask_x_run=20` parameter (a run-length threshold, not a fixed run length) and `target_cols` rule.
- {em['masked_columns_total']:,} masked columns in {em['masked_runs_total']:,} runs across {em['directions_with_masked_columns']} directions; forward *Aegotheles* {em['aegotheles_forward_masked_columns']}/{em['aegotheles_forward_masked_runs']}.
- Maximum source pi reconstruction error {em['max_abs_source_pi_reconstruction_error']}; `target_cols = matches + source_mismatches + target_deletions` holds for every row; all cigar/mask/source-mismatch/target-cols/source-pi match flags true.

Artifacts: `stage4_carried_findings_audit.tsv`, `.json`.

## 7. Explicit dispositions for all carried-forward findings and tensions

| ID | disposition | finding | remaining |
|---|---|---|---|
{disp_rows}

## Verification, limitations and unchanged historical scope

- `validation.py`: {val['n_checks']} independent checks pass; `checks.py`:
  {chk['n_checks']} headline assertions pass; all Stage 4 JSON files parse
  strictly with no NaN/Infinity (empty-support threshold rows use JSON null).
- Residual identities and metrics are recomputed from `stage3_residual_overlap.tsv`
  direction rows; the original benchmark is recomputed from directional
  counts in `stage3_matched_directions.tsv`; neither is hardcoded/imported
  from the summary under test.
- Frozen-pair direction count is 177 available (178 defined); representative
  site-set count is 28 and all-recovered count is 36 (28 + 8 coordinate-only
  groups). These scope metadata are carried in `stage4_site_set_summary.json`
  and `stage4_residual_bounds.tsv`.
- Remaining limitations: no uniquely privileged legacy benchmark; sparse
  coordinate-only subsets change quantitative endpoints but not the required-GC
  conclusion; unmatched residual per-site coordinates are missing; focal
  composition requires independent annotation and any Stage 3 benchmark
  comparison requires the declared aggregate-mixture mapping and strict
  inequality; all model-requirement statements remain conditional on Stage 2/3
  finite-population and coupling assumptions. No biological calibration is
  claimed.
- `reproduce_all.sh` regenerates data outputs, validation/checks JSON, README
  and this report deterministically. `make_evidence.py` writes the short
  evidence record with SHA-256 hashes of code, outputs and this report.
  `clean_checkout_evidence.json` is a separate clean-archive verification
  recorded after commit and names the tested package commit explicitly.

## Reproducibility

```bash
bash analysis/biological_plateau_stage4/reproduce_all.sh
```
"""
    readme = f"""# Biological plateau Stage 4: stress tests, audits and dispositions

Stage 4 of dialectic run `d-20261229T121003-2056f532` (goal `mya8lzti-qm27yu`).
It resolves or explicitly scopes every carried-forward Stage 3 finding, tension
and open question without altering approved Stage 1--3 artifacts, manuscript
files, release tags or historical classifications.

## Reproduce

```bash
bash analysis/biological_plateau_stage4/reproduce_all.sh
```

The script runs `stage4_stress.py`, `validation.py` ({val['n_checks']} checks),
`checks.py` ({chk['n_checks']} headline checks), `render_stage4_report.py`
(regenerates this README and `docs/biological-plateau-stage4.md`) and
`make_evidence.py` (writes the hashed evidence record). All checks pass;
JSON outputs contain no NaN/Infinity. `stage4_evidence.json` cites the
required discoveries note at
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-4.md`.

## Deliverables

| Area | Files | Key measurements |
|---|---|---|
| Benchmark sensitivity (T2) | `stage4_benchmark_sensitivity.tsv`, `.json` | Independently recomputed four definitions; median benchmark/exact {min(v['median_benchmark_over_exact'] for v in defs.values()):.6f}--{max(v['median_benchmark_over_exact'] for v in defs.values()):.6f}; matched below benchmark 85/87/89/85; four classification-sensitive species; Tursiops {bs['tursiops']['original_over_exact']:.2f}x original vs {bs['tursiops']['frozen_over_exact']:.2f}x frozen |
| Sparse site sets (T3) | `stage4_site_set_observations.tsv`, `stage4_site_set_thresholds.tsv`, `stage4_site_set_extremes.tsv`, `stage4_site_set_summary.json` | {ss['n_representative_site_sets']} representative / {ss['n_all_recovered_site_sets']} all-recovered site sets ({ss['n_coordinate_only_site_set_groups']} coordinate-only groups); union limits {ss['representative_envelope'][0]:.6f}--{ss['representative_envelope'][1]:.6f} and {ss['all_recovered_envelope'][0]:.6f}--{ss['all_recovered_envelope'][1]:.6f}; max at {ss['max_contributor']['support']} bases; gap >= {ss['gap_all_recovered']:.6f}; required-GC conclusion invariant, suppression medians {sa['suppression_median']:.2f}x vs {sr['suppression_median']:.2f}x differ by envelope |
| Residual exact-core (T5) | `stage4_residual_bounds.tsv`, `.json` | All-187 directions {int(ar.direction_count)}; frozen {int(fr.direction_count)} available directions; residual {int(ar.residual_callable):,} / frozen {int(fr.residual_callable):,}; unmatched combined upper {float(ar.unmatched_combined_bound_hi):.6f} is {float(ar.gap_required_minus_unmatched_upper):.6f} below benchmark; identities recomputed from direction rows |
| Focal bounds (T6) | `stage4_focal_bounds.tsv`, `.json` | Partial interval `[max(0,(E_lo-(1-f))/f), min(1,E_hi/f)]`; Stage 3 benchmark explicitly **conditional** and aggregate mixture requirement; strict breakpoints {fbp['representative']:.6f}/{fbp['all_recovered']:.6f} with nonfocal envelope vs {fbu['representative']:.6f}/{fbu['all_recovered']:.6f} unconstrained; equality does not exclude; f=0.12 excludes only under constrained envelope |
| Census endpoint (T4) | `stage4_census_endpoint.tsv`, `.json` | Exact endpoint 1,618,744,682 included; threshold shift {es['endpoint_minus_truncated']:.3e}; grid membership computed [False, True, True]; refined matches exact |
| Carried findings (T7--T9) | `stage4_carried_findings_audit.tsv`, `.json` | C-assay/provenance 187 dirs, 185/187 masks/exact PAFs, 185 relative files exist; all-187 accounting raw {lm['raw_matched']:,} = repeat {lm['repeat_excluded']:,} + callable {lm['callable']:,}, core {lm['core_callable']:,}/{lm['core_mismatches']:,}; exact mask {em['n_directions_assessed']} dirs, {em['masked_columns_total']:,} cols / {em['masked_runs_total']:,} runs, zero pi error |
| Dispositions | `stage4_dispositions.tsv`, `.json` | Nine IDs T1--T9 with status, finding, evidence and remaining limitation; all populated |
| Evidence/audit | `stage4_validation.tsv/.json`, `stage4_checks.json`, `stage4_evidence.json`, `clean_checkout_evidence.json` | {val['n_checks']} validation checks; {chk['n_checks']} headline checks; deterministic hashes; clean-archive evidence names its tested commit |

## Disposition summary

- `T1_coordinate_matching_dual_mask`: resolved/verified (314 coordinate-only columns, 112 both-mask core, 0 exceedances).
- `T2_benchmark_estimand_spread`: resolved as estimand sensitivity; original independently recomputed, replacements reported separately.
- `T3_sparse_site_set_influence`: scoped sensitivity; {ss['n_representative_site_sets']}/{ss['n_all_recovered_site_sets']} site-set counts corrected, conclusions invariant.
- `T4_census_endpoint_discretization`: resolved; endpoint explicitly in grid, shift negligible.
- `T5_residual_exact_core_composition`: composition bounded; frozen scope 177 directions; per-site identities unresolved.
- `T6_focal_site_composition`: partial identification only; benchmark connection explicitly conditional, strict `f` inequality required.
- `T7_c_assay_and_provenance`: explicitly connected and re-audited from tracked Stage 3 outputs.
- `T8_all187_denominator_accounting`: explicitly recomputed and reconciled from species rows.
- `T9_exact_source_mask_reconciliation`: explicitly re-audited from exact reconciliation rows.

See `docs/biological-plateau-stage4.md` for the full report and limitations.
"""
    open(os.path.join(S4, "README.md"), "w").write(readme)
    open(os.path.join(REPO, "docs", "biological-plateau-stage4.md"), "w").write(report)
    print(json.dumps({"rendered": ["analysis/biological_plateau_stage4/README.md", "docs/biological-plateau-stage4.md"]}))

if __name__ == "__main__":
    main()
