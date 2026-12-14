# Local phase and two-sided tract opportunity

**Exploratory analysis, 13 December 2026.** These scripts do not realign
anything and do not modify `analysis/vc_count_tract.c`. The phase probe
is a read-only instrumented translation unit built through
`instrument.py`.

## Inputs and invariants

- Git baseline: `e2205e557cf6ac96ee5a2cf821dfaaadca814d30`.
- `results/vgp500/v1/tract_opportunity.tsv.gz` and the committed
  one-to-one PAFs are the inputs for `both_flanks.py`.
- Phase runs use the current PAFs and the same 1 Mb current-PAF core
  masks as the tract census (`results/vgp500/v1/tract_work/core_masks`).
- `analysis/fasta_paths.sh` resolves indexed assemblies. Existing masks
  and indices are checked before a run starts.
- Source shell variables used on the lab mount:

```bash
export PAIR_ROOT=/moosefs/erikg/vgp/pri_alt/results/pairs
export MASK_DIR="$PWD/results/vgp500/v1/tract_work/core_masks"
export HTS_PREFIX=/home/shuoc/tool/miniconda3/envs/BG
export PATH="$HTS_PREFIX/bin:$PATH"
```

## Two-sided opportunity from the committed histograms

```bash
python3 analysis/phase/both_flanks.py \
  --out results/vgp500/v1/swdef_audit/phase
Rscript analysis/fig4_phase.R results/vgp500/v1/swdef_audit/phase
```

`both_flanks.py` checks per-direction denominators and reproduces the
legacy any-W/S statistic for all four tract-length models before
computing the intersection $K(a+b)$. Its outputs include the 514-row
entry table, the four-model summary and bin-edge sensitivities. The
histograms are binned; these are model-based estimates, not confidence
intervals. The two-sided statistic misses multiple W/S differences on
one side and is a lower bound on modeled multi-W/S configurations.

## Build and synthetic checks

```bash
bash analysis/phase/build.sh
BIN="$PWD/analysis/bin/phase_pilot" bash analysis/test_vc_count_tract.sh
python3 analysis/phase/test_phase.py
```

The synthetic suite checks matched phase swaps, sign symmetry, exact
cancellation, reverse-complement orientation, core and record edges,
gaps, CG passengers, the geometric kernel, end conflicts and the exact
fair-swap reference. It also checks the repository's mixed-strand and
mask regression against the instrument binary.

## Three-pair pilot

```bash
python3 analysis/phase/run_pilot.py --run --jobs 2 --reps 2 \
  --out results/vgp500/v1/phase_pilot/pilot-1
python3 analysis/phase/run_pilot.py --run --jobs 2 --reps 8 \
  --seed 4513 --out results/vgp500/v1/phase_pilot/pilot-2
```

The default pairs are the whooping crane, zebra finch and _Coilia
mystus_. Each directory is created fresh, validated and summarized.
Direction files contain legacy counters and sparse `phase_draw`
histograms, `phase_qc` retention counters and `phase_settings`.

## Maternal/paternal-labelled stratum

These are haplotype labels, not parent–offspring trios.

```bash
python3 analysis/phase/collect.py parents \
  > results/vgp500/v1/phase_pilot/parents.ids
mapfile -t pairs < results/vgp500/v1/phase_pilot/parents.ids
python3 analysis/phase/run_pilot.py --pairs "${pairs[@]}" \
  --jobs 4 --reps 2 --run \
  --out results/vgp500/v1/phase_pilot/run-parents
python3 analysis/phase/collect.py parents \
  results/vgp500/v1/phase_pilot/run-parents \
  --out results/vgp500/v1/phase_pilot/parents.entries.tsv
python3 analysis/phase/direction_check.py \
  results/vgp500/v1/phase_pilot/run-parents/summary.tsv \
  results/vgp500/v1/phase_pilot/parents-direction-check.tsv
python3 analysis/phase/run_pilot.py --pairs "${pairs[@]}" \
  --jobs 4 --reps 8 --seed 4513 --run \
  --out results/vgp500/v1/phase_pilot/run-parents-seed4513
python3 analysis/phase/collect.py parents \
  results/vgp500/v1/phase_pilot/run-parents-seed4513 \
  --out results/vgp500/v1/phase_pilot/parents-seed4513.entries.tsv
Rscript analysis/fig_s_phase_pilot.R
```

The 15 entries include 14 with two validated directions and one
(_Camelus dromedarius_) with one. Raw direction files stay on lab
storage. The compact entry tables and figure are the tracked outputs.
Per-entry `any_ws` and `both_sides` are recomputed after censoring and
must not be compared directly with the uncensored legacy 0.490.

For additional strata, `collect.py numbered`, `collect.py pseudo`, and
`collect.py other` list pair IDs. Run into fresh directories, then
collect each stratum separately. Do not merge assembly classes without
labeling the sensitivity.

## Interpretation boundary

The pilot measures local arrangement, not donor choice or transmission.
The exact fair-swap reference keeps positions, genotypes, sampled
boundaries and mismatch count fixed. A positive pair-sign product or
excess one-path contrast can also arise from ancestry, local GC
structure, demography, alignment artifacts and collapse/polishing
errors. Long contigs are not proof of long-range phase. Assembly-class
stratification, independent switch-error evidence, long-block
uncertainty and phase-set boundaries are required before a population
or evolutionary interpretation.

## Directional-exposure successor

The current exposure-focused analysis is in `analysis/phase2/`. The
older pair-sign and one-path summaries remain here as a sensitivity
baseline. The phase2 probe measures signed per-allele exposure,
component-specific censoring, a local-GC-preserving null, and genomic
block uncertainty. See `analysis/phase2/README.md`.
