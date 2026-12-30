# Biological plateau Stage 4: stress tests, audits and dispositions

Stage 4 of dialectic run `d-20261229T121003-2056f532` (goal `mya8lzti-qm27yu`).
It resolves or explicitly scopes every carried-forward Stage 3 finding, tension
and open question without altering approved Stage 1--3 artifacts, manuscript
files, release tags or historical classifications.

## Reproduce

```bash
bash analysis/biological_plateau_stage4/reproduce_all.sh
```

The script runs `stage4_stress.py`, `validation.py` (136 checks),
`checks.py` (69 headline checks), `render_stage4_report.py`
(regenerates this README and `docs/biological-plateau-stage4.md`) and
`make_evidence.py` (writes the hashed evidence record). All checks pass;
JSON outputs contain no NaN/Infinity. `stage4_evidence.json` cites the
required discoveries note at
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-4.md`.

## Deliverables

| Area | Files | Key measurements |
|---|---|---|
| Benchmark sensitivity (T2) | `stage4_benchmark_sensitivity.tsv`, `.json` | Independently recomputed four definitions; median benchmark/exact 0.399204--0.412453; matched below benchmark 85/87/89/85; four classification-sensitive species; Tursiops 231.30x original vs 2.12x frozen |
| Sparse site sets (T3) | `stage4_site_set_observations.tsv`, `stage4_site_set_thresholds.tsv`, `stage4_site_set_extremes.tsv`, `stage4_site_set_summary.json` | 28 representative / 36 all-recovered site sets (8 coordinate-only groups); union limits 0.385711--0.458027 and 0.304000--0.843373; max at 83 bases; gap >= 0.141982; required-GC conclusion invariant, suppression medians 30.45x vs 129.61x differ by envelope |
| Residual exact-core (T5) | `stage4_residual_bounds.tsv`, `.json` | All-187 directions 187; frozen 177 available directions; residual 19,531,263,137 / frozen 18,507,470,274; unmatched combined upper 0.818749 is 0.166606 below benchmark; identities recomputed from direction rows |
| Focal bounds (T6) | `stage4_focal_bounds.tsv`, `.json` | Partial interval `[max(0,(E_lo-(1-f))/f), min(1,E_hi/f)]`; Stage 3 benchmark explicitly **conditional** and aggregate mixture requirement; strict breakpoints 0.119718/0.762987 with nonfocal envelope vs 0.464834/0.855908 unconstrained; equality does not exclude; f=0.12 excludes only under constrained envelope |
| Census endpoint (T4) | `stage4_census_endpoint.tsv`, `.json` | Exact endpoint 1,618,744,682 included; threshold shift 2.824e-06; grid membership computed [False, True, True]; refined matches exact |
| Carried findings (T7--T9) | `stage4_carried_findings_audit.tsv`, `.json` | C-assay/provenance 187 dirs, 185/187 masks/exact PAFs, 185 relative files exist; all-187 accounting raw 350,727,852,239 = repeat 16,760,000,145 + callable 333,967,852,094, core 283,559,000,350/664,336,994; exact mask 185 dirs, 28,909 cols / 1,028 runs, zero pi error |
| Dispositions | `stage4_dispositions.tsv`, `.json` | Nine IDs T1--T9 with status, finding, evidence and remaining limitation; all populated |
| Evidence/audit | `stage4_validation.tsv/.json`, `stage4_checks.json`, `stage4_evidence.json`, `clean_checkout_evidence.json` | 136 validation checks; 69 headline checks; deterministic hashes; clean-archive evidence names its tested commit |

## Disposition summary

- `T1_coordinate_matching_dual_mask`: resolved/verified (314 coordinate-only columns, 112 both-mask core, 0 exceedances).
- `T2_benchmark_estimand_spread`: resolved as estimand sensitivity; original independently recomputed, replacements reported separately.
- `T3_sparse_site_set_influence`: scoped sensitivity; 28/36 site-set counts corrected, conclusions invariant.
- `T4_census_endpoint_discretization`: resolved; endpoint explicitly in grid, shift negligible.
- `T5_residual_exact_core_composition`: composition bounded; frozen scope 177 directions; per-site identities unresolved.
- `T6_focal_site_composition`: partial identification only; benchmark connection explicitly conditional, strict `f` inequality required.
- `T7_c_assay_and_provenance`: explicitly connected and re-audited from tracked Stage 3 outputs.
- `T8_all187_denominator_accounting`: explicitly recomputed and reconciled from species rows.
- `T9_exact_source_mask_reconciliation`: explicitly re-audited from exact reconciliation rows.

See `docs/biological-plateau-stage4.md` for the full report and limitations.
