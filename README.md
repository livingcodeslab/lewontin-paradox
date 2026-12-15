# Lewontin’s Plateau

The [manuscript](manuscript.typ) and [supplement](supplement.typ)
describe an exploratory upper edge of within-individual core
heterozygosity in a survey of 275 vertebrate taxa with census estimates.
Typical diversity rises with census size. The original plan predicted a flat
high-census segment. A subsequent test of the survey's binned
90th percentile instead gave a positive slope. The inferred upper edge depends on the sample,
alignment compartment and choice of upper-tail statistic.

We propose that the stability of a repair intermediate after synthesis
begins could affect which haplotype is transmitted. The paired assemblies
measure opportunities for linked variants to share a tract and the
distribution of phase. The survey has no direct transmission observations.

## Contents

| Path | What |
|---|---|
| `manuscript.typ` / `manuscript.pdf` | the draft manuscript (Typst) with the math |
| `review.md` | full literature review + mathematical analysis |
| `lean/` | Lean 4 algebra, assumptions and proof boundaries |
| `main.md` / `main.pdf` | the original research document that motivated the project |
| `docs/alignment-provenance.md` | source alignments, the three filtered representations and direction accounting |
| `docs/upstream-alignment-record/` | vendored producer record: pairing rules, FastGA runs, SweepGA filtering and the 1,056-row file inventory |
| `docs/ai-use.md` | draft AI-use record and verification status |
| `results/vgp500/v1/alignment_manifest.tsv` | direction-level source, checksum and branch manifest |

## The isolated-site result

Let `u` denote conversion coverage and `δ` the conditional excess
probability of transmitting S. With positive `uδ` the genic coefficient
is `2uδ`. In the isolated-site model the stationary-mean balance gives
`E[2f(1−f)] ≤ μ(S→W)/(uδ)`. In the symmetric weak-bias approximation
the crossover is near `1/(4uδ)`. Extending this bound to total diversity
requires a model of linked genealogies.

## The Lean formalization

The [root file](lean/src/LewontinParadox.lean) imports 27 modules.
They check algebra under specified assumptions, including a per-mismatch
orientation calculation, the stationary-mean bound on expected W/S
heterozygosity, the two-locus biased tract-transmission kernel and its
sampling moments, the tract reach kernel, the whole-tract choice rule and
a lineage-concentration bound. Tract-level passenger bias and a
genome-wide limit remain hypotheses. See Supplementary Methods for the
proof inventory.

### Build

```sh
cd lean && lake build      # fetches+builds the Mathlib slice once (~15 min first time)
```

## Comparative analyses

The main assembly survey and phase analyses use [VGP tables](results/vgp500/v1).
See the [phase analysis](analysis/phase2/README.md) for commands.
The [original analysis plan](docs/vgp500_preregistration.md) and
[amendment](docs/vgp500_preregistration_amendment_2026-12-12.md)
record the changes in estimands and normalization. In the pairwise
phylogenetic analysis, the historical count of 325 denotes independent
contrasts from 326 pairs.

In Buffalo’s separate 172-taxon compilation, the power law and saturating
power law have similar AIC. The map-length subset is inconclusive.
The following earlier analysis concerns a different sample.

- **Tier 3 (new exact-species run):** 135 checksum-validated assemblies have
  whole-genome GC and 90 have GC3 from annotation native to the exact
  accession. The class-fixed GC3 effect is +0.00892 per log census-size unit
  (95% species-bootstrap interval −0.00123 to +0.02149; n=90; BH q=0.217).
  Results conflict across groups: positive in birds, uncertain in insects,
  negative in mammals, and null within *Drosophila*. The quadratic shape is
  convex rather than the predicted saturation concavity. Biological recovery
  adds three corrected alignment-conditioned H1/H2 coding-panel assembly pairs
  and two 20-individual *Anopheles coluzzii* populations, all with callable
  denominators and genomic uncertainty. Coding diversity is strongly
  heterogeneous across assembly pairs; the two populations differ in π, and
  their reference-conditioned πS/πW intervals lie below one. These modalities
  are kept separate and do not identify a cross-species diversity slope;
  deposited-individual heterozygosity and SFS-B remain unavailable/deferred.
  See `analysis/TIER3_RESULTS.md`, `analysis/tier3_results.tsv`, and
  `results/tier3/recovery_evidence_summary.md`.

**Current bottom line:** the mathematical saturation mechanism remains a
testable candidate, but the completed Tier-3 run does not establish its
predicted composition shape or a causal contribution to Lewontin's paradox.
Measurement precision, cross-species identification, and causal uncertainty
are reported separately; recovered assembly, population, and composition
values are not borrowed across modalities.

Open empirical questions: the effective per-site conversion rate `u_eff`
(the "silent-conversion" measurement problem), the W/S fraction under strong
gBGC, the linked neutral reduction from gBGC, and the within-recombination-class
B–Ne correlation test.

## Author

Erik Garrison — erik.garrison@gmail.com
