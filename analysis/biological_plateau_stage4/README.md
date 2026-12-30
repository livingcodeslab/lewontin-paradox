# Biological plateau Stage 4: stress tests and dispositions

Stage 4 of dialectic run `d-20261229T121003-2056f532` (goal `mya8lzti-qm27yu`).
It resolves or explicitly scopes each tension and open question carried from
Stage 3 without altering approved Stage 1--3 artifacts, manuscript files,
release tags, or historical classifications.

## Reproduce

```bash
bash analysis/biological_plateau_stage4/reproduce_all.sh
```

which runs, in order:

```bash
python3 analysis/biological_plateau_stage4/stage4_stress.py
python3 analysis/biological_plateau_stage4/validation.py
python3 analysis/biological_plateau_stage4/checks.py
python3 analysis/biological_plateau_stage4/make_evidence.py
```

`validation.py` performs 65 independent checks; `checks.py` performs 43
headline assertions. All checks pass. `stage4_evidence.json` is the short
deterministic evidence record tying every deliverable to file paths, commands
and measurements, and cites the discoveries note at
`.pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-4.md`.

## Deliverables and outputs

| Area | Files | Key measurements |
|---|---|---|
| Benchmark estimand sensitivity | `stage4_benchmark_sensitivity.tsv`, `.json` | Four definitions; median benchmark/exact 0.399204--0.412453; matched-below-benchmark 85/87/89/85 of 89; benchmark below exact 87/89 in every definition; four classification-sensitive species; Tursiops 231.30x original vs 2.12x frozen-weighted; Saimiri original 0.000492659 vs weighted 0.000699753 and matched core 0.000681618 |
| Sparse coordinate-only subset influence | `stage4_site_set_observations.tsv`, `stage4_site_set_thresholds.tsv`, `stage4_site_set_extremes.tsv`, `stage4_site_set_summary.json` | Representative envelope 0.385711--0.458027; all-recovered 0.304000--0.843373 (max at 83-base *Pelecanus crispus* target observation); all thresholds leave union max < required 0.985355 (gap >= 0.141982); coordinate-only total 23,876 callable / 3,450 core; Stage 3 scaled-neutral suppression unchanged |
| Residual exact-core composition | `stage4_residual_bounds.tsv`, `.json` | All-187 residual 19,531,263,137 bases (GC 0.444633, pi 0.011695); matched-outside-joint 11,924,063,374 + unmatched 7,607,199,763; unmatched combined bound 0.130176--0.818749 (upper 0.166606 below required); 79 informative directions covering 4,026,979,042 bases; frozen residual 18,507,470,274 |
| Focal-site partial identification | `stage4_focal_bounds.tsv`, `.json` | Nonfocal unconstrained => focal GC only partially identified by `[max(0,(E_lo-(1-f))/f), min(1,E_hi/f)]` (not point-identified for f<1); with whole-genome nonfocal envelope 0.38631--0.457133, upper bound excludes required GC only for f >= 0.119718 (representative) or f >= 0.762987 (all-recovered) |
| Census endpoint resolution | `stage4_census_endpoint.tsv`, `.json` | Endpoint 1,618,744,682 at log10 9.2091783547; exact 4002-point grid threshold 0.988627583271 vs truncated 0.988624759330 (shift 2.824e-6, 1.99e-5 of gap); refined 8002-point grid equals exact |
| Explicit tension dispositions | `stage4_dispositions.tsv`, `.json` | Six IDs T1--T6, each with status, finding, evidence path and remaining limitation |
| Audit trail | `stage4_validation.tsv/.json`, `stage4_checks.json`, `stage4_evidence.json` | 65/65 validation checks; 43/43 headline checks; evidence hashes of 17 outputs and 5 code files |

## Disposition summary

- `T1_coordinate_matching_dual_mask`: **resolved** (verified from Stage 3; 314
  unique shared columns in forward *Aegotheles*, 112 both-mask core; all 37
  previous shared-core exceedances removed by dual-mask intersection).
- `T2_benchmark_estimand_spread`: **resolved as estimand sensitivity**; all
  four definitions preserve the direction of the discrepancy; original and
  replacements are reported separately and four species change the
  matched-below flag.
- `T3_sparse_site_set_influence`: **scoped sensitivity resolved**; sparse
  coordinate-only subsets alter the union endpoint but no tested support
  threshold or envelope can reach the required GC; suppression remains at
  least 14.49x (median 30.45x) at fixed `p_bg=0` only.
- `T4_census_endpoint_discretization`: **resolved**; exact endpoint is in the
  grid; grid-resolution shift is 2.824e-6 versus empirical gap 0.141982.
- `T5_residual_exact_core_composition`: **composition bounded; per-site
  unresolved**; unmatched combined upper 0.818749 is 0.166606 below required
  0.985355; per-site coordinates for 7,607,199,763 bases remain missing.
- `T6_focal_site_composition`: **explicitly non-identifiable without new
  data**; focal GC is only partially identified as
  `[max(0,(E_lo-(1-f))/f), min(1,E_hi/f)]` under unconstrained nonfocal
  composition and known focal fraction `f` would be required to exclude the
  requirement, with thresholds 0.119718 (representative) and 0.762987
  (all-recovered).

See `docs/biological-plateau-stage4.md` for the full report and limitations.
