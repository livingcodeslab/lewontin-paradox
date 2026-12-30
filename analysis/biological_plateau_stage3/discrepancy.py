#!/usr/bin/env python3
"""Benchmark vs exact-pair vs matched-site diversity discrepancy table."""
from __future__ import annotations
import os, json
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = HERE

def main():
    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    coreden = pd.read_csv(os.path.join(S2, "stage2_empirical_core_denominators.tsv"), sep="\t")
    missing = pd.read_csv(os.path.join(S2, "stage2_missing_scenarios.tsv"), sep="\t")
    # missing roots are retained separately, never in the 608 defined case tables
    miss = missing.copy(); miss["stage3_status"] = "not_assessed_missing_switching_root"
    miss.to_csv(os.path.join(S3, "stage3_missing_scenarios.tsv"), sep="\t", index=False)

    out = ms[ms.matched_assay_status == "ok"].copy()
    out["matched_core_below_legacy_benchmark"] = out.matched_core_pi < out.legacy_benchmark_pi_core
    out["legacy_benchmark_below_exact_pair"] = out.legacy_benchmark_pi_core < out.exact_pair_pi_snv_mean
    out["matched_core_outside_exact_pair_range"] = (
        (out.matched_core_pi < out.exact_pair_pi_snv_min) | (out.matched_core_pi > out.exact_pair_pi_snv_max))
    out["legacy_outside_exact_pair_range"] = (
        (out.legacy_benchmark_pi_core < out.exact_pair_pi_snv_min) | (out.legacy_benchmark_pi_core > out.exact_pair_pi_snv_max))
    out["matched_core_over_legacy_pi_core"] = out.matched_core_pi / out.legacy_benchmark_pi_core
    out["matched_core_minus_legacy_pi_core"] = out.matched_core_pi - out.legacy_benchmark_pi_core
    out["legacy_over_exact_pair_mean"] = out.legacy_benchmark_pi_core / out.exact_pair_pi_snv_mean
    out["matched_core_over_exact_pair_mean"] = out.matched_core_pi / out.exact_pair_pi_snv_mean
    out["matched_gc_minus_genome_gc"] = out.matched_all_gc_frac - out.genome_gc_over_all_fasta_bases
    out.to_csv(os.path.join(S3, "stage3_discrepancy.tsv"), sep="\t", index=False, float_format="%.12g")
    fig = out[out.in_figure_data.astype(bool)]
    canis = out[out.species_key == "canis_lupus_baileyi"].iloc[0]
    aeg = out[out.species_key == "aegotheles_albertisi"].iloc[0]
    cd2 = pd.read_csv(os.path.join(S2, "stage2_empirical_core_directions.tsv"), sep="\t")
    chk = md.merge(cd2[["pair_id", "aligned_total"]], left_on="direction", right_on="pair_id", how="left")
    raw_gap_legacy_err = float((chk.raw_matched + chk.gap_target - chk.aligned_total).abs().max()) if len(chk) else np.nan
    summary = dict(
        n_species=int(len(out)),
        n_figure_data=int(len(fig)),
        matched_core_below_legacy_benchmark_n=int(out.matched_core_below_legacy_benchmark.sum()),
        legacy_benchmark_below_exact_pair_n=int(out.legacy_benchmark_below_exact_pair.sum()),
        matched_core_outside_exact_pair_range_n=int(out.matched_core_outside_exact_pair_range.sum()),
        figure_data_matched_core_outside_exact_pair_range_n=int(fig.matched_core_outside_exact_pair_range.sum()),
        figure_data_legacy_outside_exact_pair_range_n=int(fig.legacy_outside_exact_pair_range.sum()),
        matched_core_minus_legacy_range=[float(out.matched_core_minus_legacy_pi_core.min()),
                                         float(out.matched_core_minus_legacy_pi_core.max())],
        matched_core_over_legacy_range=[float(out.matched_core_over_legacy_pi_core.min()),
                                        float(out.matched_core_over_legacy_pi_core.max())],
        matched_core_over_legacy_median=float(out.matched_core_over_legacy_pi_core.median()),
        legacy_over_exact_median=float(out.legacy_over_exact_pair_mean.median()),
        matched_core_over_exact_median=float(out.matched_core_over_exact_pair_mean.median()),
        legacy_pi_core_median=float(out.legacy_benchmark_pi_core.median()),
        exact_pair_pi_median=float(out.exact_pair_pi_snv_mean.median()),
        matched_core_pi_median=float(out.matched_core_pi.median()),
        matched_all_pi_median=float(out.matched_all_pi.median()),
        legacy_aligned_core_total=int(md.legacy_core_aligned.sum()),
        legacy_core_mm_total=int(md.legacy_core_mm.sum()),
        matched_core_callable_total=int(md.core_callable.sum()),
        matched_core_mm_total=int(md.core_mismatches.sum()),
        matched_core_mm_below_legacy_fraction=float(1.0 - md.core_mismatches.sum() / md.legacy_core_mm.sum()),
        matched_core_callable_fraction_of_legacy=float(md.core_callable.sum() / md.legacy_core_aligned.sum()),
        raw_plus_target_gaps_equals_legacy_aligned_max_error=raw_gap_legacy_err,
        canis=dict(core_aligned=[int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_min"].iloc[0]),
                                 int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_max"].iloc[0])],
                   gc_pair_id=str(canis.gc_pair_id), legacy_pi_core=float(canis.legacy_benchmark_pi_core),
                   exact_pair_pi_mean=float(canis.exact_pair_pi_snv_mean), matched_core_pi=float(canis.matched_core_pi),
                   matched_all_gc=float(canis.matched_all_gc_frac)),
        aegotheles=dict(core_aligned=[int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_min"].iloc[0]),
                                     int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_max"].iloc[0])],
                        legacy_pi_core=float(aeg.legacy_benchmark_pi_core), exact_pair_pi_mean=float(aeg.exact_pair_pi_snv_mean),
                        matched_core_pi=float(aeg.matched_core_pi), matched_all_gc=float(aeg.matched_all_gc_frac)),
        note=("SweepGA legacy benchmark pi_core and exact 1:1 branch pi_snv use different alignments/masks; "
              "they are not on shared coordinates.  Matched-coordinate SweepGA assay removes repeated coordinates, "
              "gaps and non-ACGT bases, explaining the systematic lowering of matched core pi."),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_discrepancy_summary.json"), "w"), indent=2)
    print(json.dumps(summary, indent=2)[:3500])

if __name__ == "__main__":
    main()
