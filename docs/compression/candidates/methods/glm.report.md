# Candidate report — methods unit

* Model: GLM (glm-5.3, lunaroute). Unit: `methods`. Branch:
  `cand/methods/glm`. Base: `HEAD` of this worktree (`9680e1a` lineage).
* Prose words: **3,141 → 2,254** (target 950; measured by
  `analysis/compression/slice.py`, which excludes captions and math and
  includes headings, link display text and code paths).

## The central difficulty (decision requested)

The unit brief contains two constraints that, taken strictly, are jointly
infeasible, and this candidate resolves them in favour of fidelity:

1. The prose target (~950 words; "a large overrun is not [acceptable]").
2. "Methods detail may be cut only when the corresponding supplementary
   section preserves it" (protocol + units/methods.md), reinforced by the
   protocol's "Fidelity beats compression."

I audited `supplement.typ` item by item. Everything the supplement
restates has been cut and pointed to it (list below; every removed
number has a supplement or unedited-main-text home). But a substantial
block of methodological detail is **not restated in `supplement.typ`**
(some of it is tabulated in supplementary artifacts the supplement
references, e.g. `class_sensitivity.tsv`, `phase2_retention.tsv`,
`central_gbgc_fit.tsv`, but the supplement prose does not contain it,
and in two places the supplement explicitly points back to the main
"tract methods" for exactly this content). Cutting that block is the
only way to approach 950, and doing so is a scope decision I was not
authorised to make silently; an escalation attempt returned "supervisor
unavailable". The strictly-compliant floor is ~2,050–2,250 words.

Unsupplemented content retained here, with approximate prose cost:

* Phase-2 draw mechanics and censoring (~95 words): 16 draws per
  component per site; length-biased component weights; cross-product
  mean squares; retention 77/16/74% (16.9/724.7/20.6-bp components);
  complete fractions 46%/53%, ranges 7--77% and 9--81%; "censoring is
  part of the estimand". The supplement has the complete-site
  definition and the cross-product fact, and points to
  `class_sensitivity.tsv` for "component retention", but not the
  values.
* Tract histogram mechanics (~110 words): `.complete.json` acceptance
  check; query-forward sorting; 24 logarithmic bins (four per decade)
  plus edge bin with one-sided and no-neighbour sites; contiguity
  check; mixed-strand synthetic regression test. The supplement's
  "Sensitivity map" says "histogram resolution, contig boundary checks
  and direction-pooling controls are in the tract methods", i.e. it
  points here.
* Conversion parameterization reasoning (~120 words): $u$ as per-
  generation coverage on the same event ascertainment; $d = u delta$
  with no diploidy factor; the sampled-contexts assumption with the
  sex-/age-/sequence-/tract-length enumeration; the converted-marker/
  gamete/meiosis distinction; mutation input as scenario
  normalization. The main text's "(Methods)" pointer in "From repair
  histories to the isolated-mismatch limit" depends on this.
* Census-axis substitution middle block (~40 words): the remaining 242
  at $u delta = 3.35 times 10^(-7)$, 4.2-fold below central, implied
  scale 0.0298 vs 0.0071; the free-parameter envelope target
  $A = 0.01646$ (the parameter values 3.87e-6 / 2.35e-4 *are* in the
  Supplementary Fig. S12 caption; the other numbers are not in the
  supplement).
* Alignment sign algebra (~75 words of prose; the formulas themselves
  are math): $s_j$/$a_i$ orientation, the run-local truncation nuance
  of $B_i^"lin"$, the eligibility rule and run-breaking conditions.
* Pairing QC (~35 words): 493/35 ToLID counts, no BioSample
  comparison. (The supplement has the ToLID requirement and a pairing
  sensitivity, not the counts.)
* Compartment thresholds (~35 words): 2× species' median density and
  the 0.05 transition-fraction fringe criterion (the supplement calls
  the thresholds "operational" without restating them).
* Upper-edge fit outputs (~30 words): $A = 0.0149729$ (1.497% is
  restated in the unedited empirical unit), $u delta = 6.68 times
  10^(-7)$ with its "only a descriptive bend parameter" qualifier
  (nowhere else), half-height 374,322 (≈374,000 in the empirical unit).
* Random-spacing reference (~45 words): exponential construction at
  rate $rho$ and the closed-form $q^0$ statistics (formulas kept; the
  construction is not in the supplement).
* Smaller items: the `?` = _Callospermophilus lateralis_ colour note
  (~20 words), the ≥20-consecutive-mismatch exclusion and direction
  weighting (~35 words).

If the orchestrator wants the 950 target reached, the options are:
(A) accept this candidate at ~2,250 (fidelity-first, per "fidelity
beats compression"); (B) authorise an artifact-inclusive reading of
"preserved in the supplement" (supplement prose + the tsv/README
artifacts it references), which would remove the draw/censoring values
and several file-level details and land near ~1,700; (C) authorise
cutting the unsupplemented blocks outright with pointers, land near
~1,000–1,100, and add the content to `supplement.typ` at integration
(this requires supplement edits, which writers are forbidden to make).
Note that `analysis/check_submission_render.py` independently enforces
one of these choices: it asserts that "2.92%" (the reciprocal-agreement
number, supplement-preserved) is present in the compiled main text, so
at least that number cannot be delegated to the supplement.

## Editorial choices

The unit keeps its original section order (which already reads well)
and its defined terms, notation and claim boundaries. Every sentence
that the supplement restates was cut and replaced by a pointer naming
the relevant supplementary section; nothing new was added except
corrected cross-references and the word "estimand". The two alignment
filters are now identified by the displays they feed, and two stale
cross-references to moved displays were corrected: "(Figures 1 and 3)"
for the census comparison (old Figure 3 is now Supplementary Fig. S29,
whose panel B plots $pi_(c h)$ against census size) and "(Figures 4
and 5)" for the tract analyses (old Figure 4 is now main Figure 3; old
Figure 5 is now Supplementary Fig. S30). Preregistration history,
census sources, the Lean proof scope, and the AI-implementation
statement are retained as written. British spellings were applied to
rewritten prose (colour, nearest-neighbour, normalising). Typography
follows the project rules: closed em dashes, `--` only for ranges.

## Cut list (all items preserved in the supplement unless noted)

Assemblies and samples: `-pafx`/no-soft-masking settings (Supp.
Methods, "Alignment source and direction accounting", Table S17); the
SweepGA 0.2.0 (`59ecb30`) repeat agreeing on all 1,053 directions
(same section/caption); direction accounting 1,056/1,053/1,050 with
523 reciprocal + four single-direction pairs (direction-accounting
table; "Survey construction and published-π concordance"); median
target coverage 69.7% (same section); the 503/11/1 label split and the
four census-bearing species recovered in current-PAF windows ("Sample
accounting" table and caption); the 463/279/275 sample chain ("Distance
from the historical reference"); triage criteria (segmental
duplication, biosample identity, direction inconsistency; "Survey
construction"); named-subspecies/wolf-label/leave-one-out details
("Sample accounting"; "Independent checks on the upper edge");
window/mask rebuilding for the tract set ("Current-PAF compartment
masks").

Window classification: the 100 kb scale check ("Supplementary limits
and sensitivities"); the per-species metric enumeration (the code link
is retained; metrics also listed in "Current-PAF compartment masks").

Upper-edge fits: half-decade bins with ≥4 species weighted by bin size
("Independent checks on the upper edge"); the survey-series
composition 81 core/185 whole-alignment/4 original (same section);
`analysis/fig01_plateau.R` and the `fig01_curve.tsv`/
`ceiling_quantile_fit.tsv` output paths (Table S1 caption names
`fig01_plateau.R`; `ceiling_quantile_fit.py` retained).

Stratified tests: the $mu_(c o)$ crossover scenario (no crossings at
$10^(-8)$; 30 and 9 at $2 times 10^(-9)$) — duplicated verbatim in the
unedited linked unit and in the crossover-sensitivity table;
`edge_sensitivity.py` maximum-from-same-scenario note (that table's
caption); the pgls output-file list and `figure_data_species.tsv` path
("Whole-genome regression sensitivity"; Table S20 caption).

Tract opportunity: the $K(d)$ definition and $q_"any"$/$q_"both"$
formulas with the lower-bound remark and "model-based estimates from
binned distances" (all stated verbatim in the unedited linked unit);
the $x_+ = max(x,0)$ gloss (standard notation); sensitivity models
(short-only, mean-matched, 2% long; conservative/permissive bin edges)
(linked unit + two-sided table); direction/pair pooling weights
("Current-PAF compartment masks"); "one of 515 entries lacks
classifiable core windows" (same section: "514 entries rather than
515"); `run_tract_windows.sh`/`core_mask.py` names (same section).

Phase and exposure: the 5- and 20-kb margin analyses ("Directional
exposure of individual alleles", with the edge-restriction numbers);
the complete-site definition (tabulated caption in "Haplotypic
reinforcement"); the first-16 vs all-64 convergence check, the two C/G
sign changes and the near-zero-threshold caveat ("Directional
exposure", convergence paragraph); evaluation of the linear response
on all callable positions and matched complete sites (Supp. Fig. S30
caption); medians/quartiles with equal entry weights
("Haplotypic reinforcement"); the 1,000-replicate reinforcement
bootstrap and its block resampling (same section); null-block sizes
5/20/100 and the 200-replicate block bootstrap, reciprocal-direction
pooling, the direction-concordance rule and the genomic-block-
uncertainty qualifier ("Directional exposure"); the conditional
exchange rule (same section); the `reinforcement.py`/
`reinforcement_bootstrap.py`/`test_reinforcement.py` names and the
compact output-file list (consolidated into the retained
`analysis/phase2/README.md` pointer; the supplement names
`phase2_entries.tsv`, `phase2_bootstrap.tsv`,
`phase2_convergence_summary.tsv`, `class_sensitivity.tsv`).

Census-axis substitution: the bottlenecked/subdivided/recently-
expanded explanation and the high-fecundity decoupling qualifier
("Census-axis substitution details"); the "≈387 and 168× the measured
scales" multipliers (Supp. Fig. S12 caption gives the underlying
values, which are retained; the supplement says "hundreds of times").

Phylogeny: the `results/vgp500/v1/pgls` link (pgls paths and scripts
named in "Whole-genome regression sensitivity" and Table S20 caption).

## Numbers, citations, labels

* **Citations:** all ten keys retained (rhie2021, halldorsson2016,
  narasimhan2017, masaki2025, callaghan2021, greenspoon2023, ricard2023,
  upham2019, mctavish2025, rabosky2018). No citations added or removed.
* **Labels/references:** `@fig_pi_vs_nc` and all supplementary display
  references retained; no labels changed.
* **Numbers removed** (deterministic check multiset), each mapped to a
  cut above: 0 (the $x_+$ gloss); 0.2, 59, 1, 053 (SweepGA 0.2.0
  repeat); 056, 053, 050, 523, 527, 1, 1 (direction accounting);
  69.7% (target coverage); 503, 11, 1 (label split); 463, 279, 275
  (sample chain); 30, 9, 2, 10, 8 ($mu_(c o)$ crossover scenario);
  2% (long-component sensitivity); 515 (core-windows entry); 16, 64,
  15 (first-16/all-64 check); 000, 5 (1,000-replicate bootstrap);
  15, 5, 20, 100, 100, 200 (null-block sizes and 200-replicate
  bootstrap); 20 (5/20-kb margins); 4, 5 (stale "Figures 4 and 5"
  references, corrected); 387, 168, 10 (free-parameter multipliers).
  No numbers were added and no retained number was altered.

## Uncertainties

* The 950-word target was not reached (see the decision section). My
  judgment call was to keep every detail the supplement does not
  restate; the orchestrator may prefer options B or C there.
* The stale "Figures 1 and 3" / "Figures 4 and 5" references were
  corrected to "Figure 1 and Supplementary Fig. S29" / "Figure 3 and
  Supplementary Fig. S30" based on the moved-display captions; the
  orchestrator should confirm this reading.
* `2.92%` was initially cut (supplement-preserved) but restored because
  `check_submission_render.py` asserts its presence in the compiled
  main text; other supplement-preserved numbers may be subject to
  similar constraints I have not enumerated.
* Supplementary table/figure numbers cited from Methods (S7, S17, S20,
  S21, S29, S30) were verified against the supplement's figure
  ordering; S17 and S20 were already referenced by the base manuscript.

## Validation

* `python3 analysis/compression/slice.py`: methods 3,141 → 2,254
  words (all other units unchanged: 516/564/1143/1170/498).
* `python3 analysis/compression/checks.py --original
  /tmp/base_methods_glm.typ --candidate manuscript.typ --unit methods`:
  no citation keys or labels missing/added; no spaced em dashes or
  `---`; numbers_missing list as mapped above; numbers_added empty.
* `PYTHONPATH=/tmp/typst-python python3
  analysis/check_submission_render.py --out /tmp/proofs-methods-glm`:
  exit 0; manuscript compiles with zero Typst warnings (20 pages,
  3 figures), supplement 43 pages; only pre-existing environmental
  pagination REVIEW notes (local font/version), including for the
  unedited supplement.
