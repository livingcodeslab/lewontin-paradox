# Tract-opportunity and core-stratification pipeline

The tract calculation is a **re-processing of existing exact-1:1 PAFs**, not
an alignment generation step. All scripts needed for the window masks and
tract histograms live in this directory. Large alignments and FASTAs remain
at the paths shown below.

## 1. Build the two counters

```bash
bash analysis/build_vc_count_tract.sh
bash analysis/build_window_classes.sh
```

## 2. Build the window census from the current PAFs

```bash
bash analysis/run_tract_windows.sh results/vgp500/v1/tract_work/windows 16
```

`run_tract_windows.sh` uses the authoritative directions in each pair's
`.complete.json`, resolves the same assemblies as the tract pass, and calls
`swdef_win_worker.sh` with `WINDOW_BASES=1000000` and
`WINDOW_SUFFIX=.win`. One `.win` file is written per direction. Do not use
the older `rows_win1` files here: they were generated from
`results/pairs_swdef`, a different alignment set with incomplete coverage
of the current PAFs.

## 3. Classify windows and make core masks

```bash
python3 analysis/core_mask.py \
  --all-dir results/vgp500/v1/tract_work/windows \
  --outdir results/vgp500/v1/tract_work/core_masks \
  --summary results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv
python3 analysis/compare_core_masks.py
```

`core_mask.py` applies the `two_compartment.R` rule to each direction:
`core = density <= 2*d0`, `fringe = density > 2*d0 and ts >= ts0-0.05`,
otherwise `junk`. The comparison file
`swdef_audit/core_mask_current_vs_legacy.tsv` reports how the current-PAF
compartments differ from the legacy summary; they are not silently
substituted for one another.

The classifier itself was checked against the legacy window files
(`results/vgp500/v1/swdef_audit/core_mask_validation.txt`): all 511 legacy
species and all 14 compartment metrics agree to better than
$1.3\times10^{-13}$ relative error.

## 4. Recompute all-site and core-only tract histograms

```bash
PARTS=results/vgp500/v1/tract_work/parts \
MASK_DIR=results/vgp500/v1/tract_work/core_masks \
  bash analysis/run_tract_opportunity.sh \
  results/vgp500/v1/tract_work/tract_opportunity.tsv 16
cp results/vgp500/v1/tract_work/tract_opportunity.tsv.gz \
   results/vgp500/v1/tract_opportunity.tsv.gz
```

The runner validates every direction against `.complete.json`, checks that
core sites do not exceed all sites, and writes both `tract` and
`core_tract` histograms. A mixed-strand/two-contig synthetic regression test
(`analysis/test_vc_count_tract.sh`) guards the coordinate and contig-boundary
logic, including the core mask channel.

## 5. Aggregate and plot

```bash
python3 analysis/edge_sensitivity.py
python3 analysis/ceiling_quantile_fit.py
python3 analysis/ceiling_percentile.py
Rscript analysis/alignment_sensitivity.R
Rscript analysis/tract_opportunity.R
Rscript analysis/ws_stratified_core.R
Rscript analysis/pgls_census_core.R
Rscript analysis/fig01_plateau.R
# Figure 1 uses ggrepel for the two flagship labels. Figure 2 is an
# editable SVG exported as vector PDF by Inkscape.
Rscript analysis/fig02_theory.R
python3 analysis/validate_figure2_svg.py
Rscript analysis/fig03_ceiling_quantile_fit.R
Rscript analysis/fig18_tract_opportunity.R
Rscript analysis/fig_s_upper_edge.R
Rscript analysis/fig_s_single_site_diagnostics.R
Rscript analysis/fig_s_tract_sensitivity.R
python3 analysis/phase/both_flanks.py \
  --out results/vgp500/v1/swdef_audit/phase
Rscript analysis/fig4_phase.R results/vgp500/v1/swdef_audit/phase
Rscript analysis/fig_s_phase_pilot.R
# Local-phase baseline and directional-exposure commands are in
# analysis/phase/README.md and analysis/phase2/README.md.
# Raw direction draws remain on lab storage; compact entries, response
# summaries, retention and block-bootstrap outputs are tracked.
# Corrected flow: recollect each raw direction directory with
# --bootstrap 200, then validate it with validate_collection.py --raw.
# Direction-stratified bootstrap summaries are written by
# bootstrap_summary.py for each class. The 64-draw fixed-site comparison
# is checked by convergence_check.py. See analysis/phase2/README.md.
python3 analysis/phase2/sensitivity_summaries.py \
  results/vgp500/v1/phase2_pilot
python3 analysis/phase2/collect_class_sensitivity.py \
  results/vgp500/v1/phase2_pilot \
  --out results/vgp500/v1/phase2_pilot/class_sensitivity.tsv
Rscript analysis/fig05_exposure.R results/vgp500/v1/phase2_pilot/hap125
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

`leave_one_out_q99.tsv` retains full species identities; the two wolves
are not collapsed to their shared short label.
`threshold_sensitivity.tsv` records sample sizes and slopes over census
cutoffs. `crossover_sensitivity.tsv` computes `max_Ne` from the same
scenario's proxy values, including the lower-mutation scenario.
`flagship_census_sensitivity.tsv` varies the NatureServe toad category
midpoint and removes both flagship species. `upper_scale_jackknife.tsv`
refits the total upper scale with one full-identity entry omitted at a
time; it is a sensitivity description, not a confidence interval.

`ws_stratified_core.R` and `pgls_census_core.R` use only the committed
figure table and official tree. The legacy whole-genome analyses are
`run_pgls_vgptree_swdef.R` (input snapshot
`results/vgp500/v1/dataset/analysis_dataset_swdef_legacy.tsv`) and
`ws_stratified_ceiling.R`; their numbers are sensitivities, not core-stratum
estimates.
