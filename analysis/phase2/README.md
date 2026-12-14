# Directional exposure pilot (phase 2)

**Exploratory analysis.** This directory replaces the original
`analysis/phase/` summary as the main local-phase analysis. The original
probe and its pair-sign summaries are retained as a sensitivity baseline.
No alignments are regenerated and no transmission direction is inferred.

## Estimand

For a focal variant $i$ and a sampled covering tract $T$, let

\[
 D_i(T)=\sum_{j\in T}s_{ij},\qquad s_{ij}\in\{-1,+1\},
\]

where $s_{ij}=+1$ when the query carries G/C at W/S difference $j$
and $-1$ when the target carries it. At a W/S focal variant the
contrast is reoriented to the local W allele:
$D_i^{(W)}=-s_{ii}D_i(T)$. At an A/T or C/G focal variant the query
orientation is arbitrary; only absolute exposure is used.

The directional exposure of the focal allele is

\[
 B_i=P(D_i>0\mid i\in T)-P(D_i<0\mid i\in T)
\]

under the component-weighted tract distribution, with the sign response
$\operatorname{sign}(D)$. We also report two other responses:

- linear: $B_i^{\rm linear}=\sum_j s_{ij}K(|x_i-x_j|)$ under the same
  geometric tract kernel;
- bounded saturation: $E[D/(1+|D|)]$, a descriptive response with no
  fitted molecular parameter.

For W/S variants, a positive W-oriented $B_i$ means that the local W
allele lies on the GC-richer tract, opposing the single-site direction.
A/T and C/G variants use the query orientation and absolute exposure,
which is invariant to the arbitrary homolog label.

## What the C probe measures

`phase2` is an instrumented translation unit compiled from the
unchanged `analysis/vc_count_tract.c` through `instrument2.py`. It:

- samples independent geometric tracts for the 16.9-, 724.7- and
  20.6-bp components, recombined into human, short-only, long-shift and
  mean-only models;
- requires the complete tract to lie in one contiguous, unmasked,
  ungapped core run of one PAF record;
- accumulators per-site sums and U-statistics over replicate draws, so
  mean squared exposure is not estimated as the square of a one-draw
  effect;
- computes the linear response directly from signed W/S positions and
  the same kernel, without tract-span rejection; callable core-run
  boundaries are a separate truncation;
- assigns sites to 5-Mb genomic blocks for block-bootstrap intervals;
 - builds a local sign-permutation reference within blocks of 20
  consecutive W/S variants and 5-Mb genomic blocks. This preserves
  local W/S positions, variant density and per-haplotype GC counts while
  destroying phase order beyond that scale. The focal W/S genotype is
  held fixed by exchanging the displaced label back to the focal
  destination, including equal-sign exchanges. An earlier version
  overwrote the focal sign and was biased. The exact independent
  fair-swap reference is retained as a secondary check.
- emits an additional first-16-draw sufficient-statistics set in runs
  with more than 16 draws. The full and early sets use the same sites
  and the same first-16 tract spans. This separates Monte Carlo error
  from changes in site eligibility. Runs with at most 16 draws do not
  emit the extra set.

The complete-case requirement is at least two valid draws in every
component used by a model. Complete fractions and component retention
are reported, because they differ sharply between the short and long
components. Direct linear statistics use every callable site but are
labeled as run-local. Edge-margin sensitivity runs can be requested
with `--edge`.

## Build and synthetic checks

```bash
export HTS_PREFIX=/home/shuoc/tool/miniconda3/envs/BG
export PATH="$HTS_PREFIX/bin:$PATH"
bash analysis/phase2/build2.sh
python3 analysis/phase2/test_phase2.py
python3 docs/phase2-review-82f8a21/null_check.py
python3 docs/phase2-review-82f8a21/draw_check.py
```

The synthetic suite checks phase swaps, exact cancellation, direction
invariance, record boundaries, non-core windows, indels, component
weights, the linear recurrence against a direct pairwise sum, and the
local-permutation construction. Explicit checks require preserved
focal-genotype/censoring denominators and histogram totals, and require
opposite orientations in adjacent genomic blocks to stay in their
blocks under permutation. The review's independent null calibration
centers the conditional null on random input; a match-only prefix test
protects alignment-record boundaries.

The review archived in `docs/phase2-review-82f8a21/` found two production
defects in the first 125-pair run: the focal-sign overwrite described
above and failure to clear a match-only run's valid length at a record
boundary. Both are fixed in `phase_probe2.h`; the production reruns use
fresh output directories and a versioned binary so later development
cannot change jobs already started. The frozen 16-draw binary is
byte-identical to the current source on randomized synthetic cases;
the freeze prevents mid-run version drift. Outputs from the old binary
are local audit artifacts under `uncorrected_82f8a21/`, ignored by git,
not sources for current claims.

## Running and collecting

```bash
export PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
export MASK_DIR="$PWD/results/vgp500/v1/tract_work/core_masks"
export PHASE2_BIN="$PWD/analysis/phase2/bin/phase2_fixed_0230632"
python3 analysis/phase2/run_phase2.py \
  --pairs $(cat results/vgp500/v1/phase2_pilot/parents.ids) \
  --run --raw-only --jobs 4 --reps 16 --bootstrap 0 \
  --out results/vgp500/v1/phase2_pilot/parents
python3 analysis/phase2/collect_phase2.py \
  results/vgp500/v1/phase2_pilot/parents --bootstrap 200
python3 analysis/phase2/bootstrap_summary.py \
  results/vgp500/v1/phase2_pilot/parents \
  --ids results/vgp500/v1/phase2_pilot/parents.ids \
  --out results/vgp500/v1/phase2_pilot/parents/phase2_bootstrap_summary.tsv
```

Raw `GCA_*.tsv` direction files contain per-block sufficient statistics
and are local-storage artifacts. Compact `phase2_entries.tsv`,
`phase2_response_summary.tsv`, `phase2_retention.tsv`, histogram tables,
block-bootstrap intervals and `phase2_bootstrap_summary.tsv` are retained. `collect_phase2.py` also
accepts the other assembly strata selected with
`analysis/phase/collect.py`.

The 125-pair run used the union of `parents.ids` and `numbered.ids`,
16 draws per component and a 200-replicate block bootstrap at collection.
The complete command is:

```bash
mapfile -t pairs < results/vgp500/v1/phase2_pilot/hap125.ids
python3 analysis/phase2/run_phase2.py --pairs "${pairs[@]}" --run \
  --raw-only --jobs 6 --reps 16 --bootstrap 0 \
  --out results/vgp500/v1/phase2_pilot/hap125
python3 analysis/phase2/collect_phase2.py \
  results/vgp500/v1/phase2_pilot/hap125 --bootstrap 200
python3 analysis/phase2/bootstrap_summary.py \
  results/vgp500/v1/phase2_pilot/hap125 \
  --ids results/vgp500/v1/phase2_pilot/hap125.ids \
  --out results/vgp500/v1/phase2_pilot/hap125/phase2_bootstrap_summary.tsv
Rscript analysis/fig05_exposure.R results/vgp500/v1/phase2_pilot/hap125
python3 analysis/phase2/validate_collection.py \
  results/vgp500/v1/phase2_pilot/hap125 \
  results/vgp500/v1/phase2_pilot/hap125.ids --raw
```

Edge-margin and permutation-block sensitivities use the same
`run_phase2.py` entry point with `--edge 5000`, `--edge 20000`,
`--null-block 5` and `--null-block 100`. Their compact summaries are
`edge_sensitivity.tsv` and `null_block_sensitivity.tsv` under
`results/vgp500/v1/phase2_pilot/`.

Figure 5 uses the sign-response histogram, mean squared exposure against
GC-changing heterozygosity with its local permutation reference, the
fraction of W/S variants whose local W allele is on the GC-richer tract,
and tract-length sensitivity. The three responses are distinct:
sign(D), D/(1+|D|), and D. They should not be compared as if they had
the same units.

## Haplotypic reinforcement

A complementary calculation asks whether the sequence surrounding a
W/S variant reinforces the GC allele's local advantage rather than
reversing it. The W-oriented linear response includes the focal W
contribution $-1$ through $K(0)=1$. Removing it and reversing
orientation gives

```
R_obs  = -1 - lin_meanB
R_null = -1 - null_lin_meanB
delta  = R_obs - R_null = null_lin_meanB - lin_meanB
```

For complete-site eligibility use `lin_complete_meanB` and
`null_lin_complete_meanB`. The operation is exact for the existing
run-local linear estimator and needs no new alignments or C-probe
draws. It is not a transmission statistic.

```bash
python3 analysis/phase2/reinforcement.py \
  results/vgp500/v1/phase2_pilot \
  --out-dir results/vgp500/v1/phase2_pilot/reinforcement
python3 analysis/phase2/reinforcement_bootstrap.py \
  results/vgp500/v1/phase2_pilot \
  --out-dir results/vgp500/v1/phase2_pilot/reinforcement --samples 1000
python3 analysis/phase2/test_reinforcement.py
python3 analysis/phase2/verify_reinforcement.py
Rscript analysis/figS_reinforcement.R
```

The first command writes per-entry contrasts, four-model and
complete-site summaries, model consistency, clade and retention
stratifications, and permutation-block/edge sensitivities. The
bootstrap reads `lin_all_sumB`, `lin_all_n`, `lin_complete_sumB` and
`lin_complete_n` from the raw W/S block rows and resamples identical
5-Mb blocks within assembly pair and alignment direction. It keeps
reciprocal directions separate and reports direction-concordant
intervals. All directions use 1,000 replicates; matrix operations are
chunked for fragmented assemblies.

The reinforcement output directory contains entry-level contrasts,
class/model summaries, model consistency, clade and complete-fraction
strata, null-block and edge summaries, and direction-level and
summary bootstrap tables. `reinforcement_retention.tsv` uses the
sampled-tract-complete fraction because the direct linear estimator's
callable fraction is one at every W/S site.

## Interpretation boundary

The measured object is **exposure**, not transmission. The local
permutation reference preserves regional GC counts, variant positions
and density; it removes phase order beyond the chosen block scale. It
is complementary to the exact fair-swap reference and can give a
different answer because regional GC asymmetry is itself part of the
biology. Block bootstrap intervals quantify genomic-block sampling
within an entry, not population or phylogenetic uncertainty. They are
stratified by assembly pair and alignment direction; reciprocal
directions are not independent biological blocks. A positive exposure
at a W allele does not show that the allele is transmitted more often. Establishing transmission requires informative meioses or
direct molecular observations.

## Assembly-class sensitivity

For each remaining class, the raw run uses the corresponding `.ids`
file and `--out .../pseudo` or `--out .../other`. Recollect the
resulting raw direction files with the common bootstrap convention and
validate the source-direction inventory:

```bash
for class in pseudo other; do
  python3 analysis/phase2/collect_phase2.py \
    results/vgp500/v1/phase2_pilot/$class --bootstrap 200
  python3 analysis/phase2/validate_collection.py \
    results/vgp500/v1/phase2_pilot/$class \
    results/vgp500/v1/phase2_pilot/$class.ids --raw
  python3 analysis/phase2/key_metrics.py \
    results/vgp500/v1/phase2_pilot/$class \
    --out results/vgp500/v1/phase2_pilot/$class/phase2_key_metrics.tsv
done
```

Then write the stratified and sensitivity summaries:

```bash
python3 analysis/phase2/collect_class_sensitivity.py \
  results/vgp500/v1/phase2_pilot \
  --out results/vgp500/v1/phase2_pilot/class_sensitivity.tsv
python3 analysis/phase2/sensitivity_summaries.py \
  results/vgp500/v1/phase2_pilot
python3 analysis/phase2/correction_check.py \
  results/vgp500/v1/phase2_pilot/uncorrected_82f8a21/hap125 \
  results/vgp500/v1/phase2_pilot/hap125 \
  --ids results/vgp500/v1/phase2_pilot/parents.ids \
  --out results/vgp500/v1/phase2_pilot/correction_comparison.tsv
```

After collection, run `bootstrap_summary.py` on each class to write
`phase2_bootstrap_summary.tsv`. Bootstrap intervals are stratified by
assembly pair and alignment direction. The summary reports
entry-direction intervals and a conservative direction-concordant entry
count; reciprocal alignments are not treated as independent genomic
samples.

The summary is not pooled. It reports both pair counts and
unique-species entry counts; duplicate assemblies of one species in the
other class are not independent entries. Five other-class pairs have no
callable phase blocks, so they remain in the pair inventory but have no
bootstrap intervals. The old-versus-corrected 15-entry comparison is
kept in `correction_comparison.tsv`.

The corrected edge and permutation-block summaries are regenerated by
`sensitivity_summaries.py` after collecting the `parents_null5`,
`parents_null100`, `parents_edge5k` and `parents_edge20k` directories.
The 20-W/S-variant and 0-kb conditions come from the corrected 125-entry
run's 15-parent subset.

## Fixed-site draw convergence

The sign response is a threshold of a finite-draw estimate. A separate
64-draw run uses the same fixed 15-parent set and seed. Its first-16
statistics are accumulated only where both 16 and 64 draws are
eligible, so early and full estimates use the same sites and tract
spans. `convergence_check.py` compares the responses without changing
the production 16-draw estimand:

```bash
mapfile -t pairs < results/vgp500/v1/phase2_pilot/parents.ids
export PHASE2_BIN="$PWD/analysis/phase2/bin/phase2"
python3 analysis/phase2/run_phase2.py --pairs "${pairs[@]}" --run \
  --raw-only --jobs 4 --reps 64 --seed 20261213 \
  --out results/vgp500/v1/phase2_pilot/convergence64_parents
python3 analysis/phase2/convergence_check.py \
  results/vgp500/v1/phase2_pilot/convergence64_parents \
  --out results/vgp500/v1/phase2_pilot/convergence64_parents/phase2_convergence.tsv \
  --summary results/vgp500/v1/phase2_pilot/convergence64_parents/phase2_convergence_summary.tsv
```

The 16-draw sign response remains a finite-draw estimator; the
independent-draw mean-square correction does not remove threshold
uncertainty. `draw_check.py` quantifies that uncertainty in a
single-variant exact example, not its frequency in vertebrate genomes.
