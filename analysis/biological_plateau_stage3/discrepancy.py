#!/usr/bin/env python3
"""Benchmark vs SweepGA-matched vs exact-pair vs shared-coordinate discrepancy."""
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
    coredir = pd.read_csv(os.path.join(S2, "stage2_empirical_core_directions.tsv"), sep="\t")
    missing = pd.read_csv(os.path.join(S2, "stage2_missing_scenarios.tsv"), sep="\t")
    miss = missing.copy(); miss["stage3_status"] = "not_assessed_missing_switching_root"
    miss.to_csv(os.path.join(S3, "stage3_missing_scenarios.tsv"), sep="\t", index=False)

    exact_sp = pd.read_csv(os.path.join(S3, "stage3_exact_matched_species.tsv"), sep="\t")
    shared_sp = pd.read_csv(os.path.join(S3, "stage3_shared_matched_species.tsv"), sep="\t")
    cross = pd.read_csv(os.path.join(S3, "stage3_cross_branch_crosswalk.tsv"), sep="\t")
    shared_rec = pd.read_csv(os.path.join(S3, "stage3_shared_record_summary.tsv"), sep="\t")
    exact_sum = json.load(open(os.path.join(S3, "stage3_exact_summary.json")))
    ed = pd.read_csv(os.path.join(S3, "stage3_exact_matched_directions.tsv"), sep="\t")
    emask_sum = json.load(open(os.path.join(S3, "stage3_exact_mask_summary.json")))
    emask = pd.read_csv(os.path.join(S3, "stage3_exact_mask_reconciliation.tsv"), sep="\t")
    fdir = pd.read_csv(os.path.join(S3, "stage3_crosswalk_frozen_pair_directions.tsv"), sep="\t")

    out = ms[ms.matched_assay_status == "ok"].copy()
    fmd = md[md.is_frozen_gc_pair.astype(bool)]
    # attach exact-branch and shared-coordinate species estimates
    exact_sp2 = exact_sp.rename(columns={"n_directions": "exact_n_directions",
        "n_shared_records_total": "exact_n_shared_records_total"})
    shared_sp2 = shared_sp.rename(columns={"n_directions": "shared_n_directions",
        "n_shared_records_total": "shared_n_shared_records_total"})
    ecols = ["species_key", "exact_status", "exact_all_callable", "exact_all_pi", "exact_all_gc_frac",
             "exact_core_callable", "exact_core_pi", "exact_core_gc_frac", "exact_primary_assembly_gc",
             "exact_n_directions", "exact_n_shared_records_total"]
    out = out.merge(exact_sp2[[c for c in ecols if c in exact_sp2.columns]], on="species_key", how="left")
    scols = ["species_key", "shared_status", "shared_all_callable", "shared_all_pi", "shared_all_gc_frac",
             "shared_core_callable", "shared_core_pi", "shared_core_gc_frac", "shared_n_directions",
             "shared_n_shared_records_total"]
    out = out.merge(shared_sp2[[c for c in scols if c in shared_sp2.columns]], on="species_key", how="left")
    out["matched_core_below_legacy_benchmark"] = out.matched_core_pi < out.legacy_benchmark_pi_core
    out["legacy_benchmark_below_exact_pair"] = out.legacy_benchmark_pi_core < out.exact_pair_pi_snv_mean
    out["matched_core_outside_exact_pair_range"] = (
        (out.matched_core_pi < out.exact_pair_pi_snv_min) | (out.matched_core_pi > out.exact_pair_pi_snv_max))
    out["legacy_outside_exact_pair_range"] = (
        (out.legacy_benchmark_pi_core < out.exact_pair_pi_snv_min) | (out.legacy_benchmark_pi_core > out.exact_pair_pi_snv_max))
    out["exact_core_outside_exact_pair_range"] = (
        (out.exact_core_pi < out.exact_pair_pi_snv_min) | (out.exact_core_pi > out.exact_pair_pi_snv_max))
    out["matched_core_over_legacy_pi_core"] = out.matched_core_pi / out.legacy_benchmark_pi_core
    out["matched_core_minus_legacy_pi_core"] = out.matched_core_pi - out.legacy_benchmark_pi_core
    out["legacy_over_exact_pair_mean"] = out.legacy_benchmark_pi_core / out.exact_pair_pi_snv_mean
    out["matched_core_over_exact_pair_mean"] = out.matched_core_pi / out.exact_pair_pi_snv_mean
    out["exact_core_over_exact_pair_mean"] = out.exact_core_pi / out.exact_pair_pi_snv_mean
    out["exact_all_over_exact_pair_mean"] = out.exact_all_pi / out.exact_pair_pi_snv_mean
    out["matched_gc_minus_genome_gc"] = out.matched_all_gc_frac - out.genome_gc_over_all_fasta_bases
    out["exact_gc_minus_genome_gc"] = out.exact_all_gc_frac - out.genome_gc_over_all_fasta_bases
    out["exact_core_minus_matched_core_pi"] = out.exact_core_pi - out.matched_core_pi
    out["shared_core_minus_matched_core_pi"] = out.shared_core_pi - out.matched_core_pi
    out["shared_core_minus_legacy_pi_core"] = out.shared_core_pi - out.legacy_benchmark_pi_core
    out["exact_core_status"] = np.where(out.exact_core_pi.notna(), "ok",
                                        "no_callable_core_under_current_mask")
    out["shared_recoverable"] = out.shared_status.astype(str).eq("ok") & (out.shared_n_shared_records_total.fillna(0) > 0)
    out.to_csv(os.path.join(S3, "stage3_discrepancy.tsv"), sep="\t", index=False, float_format="%.12g")

    fig = out[out.in_figure_data.astype(bool)]
    canis = out[out.species_key == "canis_lupus_baileyi"].iloc[0]
    aeg = out[out.species_key == "aegotheles_albertisi"].iloc[0]
    turs = out[out.species_key == "tursiops_truncatus"].iloc[0]

    # Explicitly classify every cross-branch comparison by species/direction.
    un = []
    # focal-site composition is nonidentifiable for all species
    for r in ms.sort_values("species_key").itertuples(index=False):
        un.append(dict(comparison=f"focal_site_GC:{r.species_key}", species_key=r.species_key,
            comparison_type="focal_site_composition", status="nonidentifiable_without_independent_focal_annotation",
            identifiability="nonidentifiable", shared_records=np.nan,
            reason="matched aggregate is over all representative aligned-core sites, not copying-affected focal sites",
            missing_data="independent per-site focal copying/dispatching annotation and matched base counts at focal coordinates"))
    # missing frozen-pair source direction
    for r in fdir[~fdir.matched_source_available].itertuples(index=False):
        un.append(dict(comparison=f"frozen_pair_direction:{r.direction}", species_key=r.species_key,
            comparison_type="frozen_pair_direction", status="nonidentifiable_unavailable_coordinates",
            identifiability="nonidentifiable", shared_records=0, reason=r.unavailable_reason,
            missing_data="PAF/window matched coordinates and assembly-pair site counts"))
    # exact source/mask unavailable directions
    for r in cross[cross.exact_assay_status.astype(str) != "ok"].itertuples(index=False):
        un.append(dict(comparison=f"exact_branch_direction:{r.direction}", species_key=r.species_key,
            comparison_type="exact_branch_direction", status=str(r.exact_assay_status),
            identifiability="nonidentifiable", shared_records=int(getattr(r, "shared_records", 0)),
            reason="exact one-to-one PAF or current mask unavailable in synchronized source",
            missing_data="exact one-to-one PAF and current core-mask coordinates"))
    # exact-branch core windows with zero callable sites under current masks
    for r in ed[(ed.exact_assay_status == "ok") & (ed.core_callable == 0)].itertuples(index=False):
        un.append(dict(comparison=f"exact_branch_core_direction:{r.direction}", species_key=r.species_key,
            comparison_type="exact_branch_core_direction", status="no_callable_core_under_current_mask",
            identifiability="nonidentifiable", shared_records=0,
            reason="current core mask yields zero callable aligned core bases for this exact direction",
            missing_data="current core-mask classification with a positive mismatch-density baseline, or matched core sequences"))
    # species-level exact core diversity unavailable when both frozen directions lack core callable sites
    ex_core_nan = sorted(ms.loc[~ms.species_key.isin(out.loc[out.exact_core_pi.notna(), "species_key"]), "species_key"].tolist())
    for sp in ex_core_nan:
        un.append(dict(comparison=f"exact_branch_core_diversity:{sp}", species_key=sp,
            comparison_type="exact_branch_core_diversity", status="no_callable_core_under_current_mask",
            identifiability="nonidentifiable", shared_records=0,
            reason="current exact-branch core masks produce zero callable core bases for frozen directions",
            missing_data="exact-branch core callable sites or a core classification with an estimable mismatch-density baseline"))
    # per-species shared-coordinate recovery status (not blanket irreconcilable)
    sr = exact_sp.set_index("species_key")["n_shared_records_total"].to_dict()
    exact_map = exact_sp.set_index("species_key")["exact_status"].to_dict()
    for r in ms.sort_values("species_key").itertuples(index=False):
        nsh = int(sr.get(r.species_key, 0))
        exact_ok = str(exact_map.get(r.species_key, "")) == "ok"
        if nsh > 0:
            status = "partially_recoverable_shared_coordinates"; ident = "identified_on_shared_subset_only"
            reason = "exact and SweepGA share identical coordinate/strand/CIGAR records; shared subset assay computed"
            need = "non-shared records and complete cross-branch coordinate/mask crosswalk"
        elif exact_ok:
            status = "no_shared_coordinate_records_nonidentifiable"; ident = "nonidentifiable"
            reason = "no exact record shares coordinates, strand and CIGAR with SweepGA"
            need = "coordinate-matched alignment records between exact and SweepGA branches"
        else:
            status = "exact_source_unavailable_nonidentifiable"; ident = "nonidentifiable"
            reason = "exact branch source/mask unavailable"
            need = "exact one-to-one PAF and mask"
        un.append(dict(comparison=f"cross_branch_diversity:{r.species_key}", species_key=r.species_key,
            comparison_type="cross_branch_diversity", status=status, identifiability=ident,
            shared_records=nsh, reason=reason, missing_data=need))
    udf = pd.DataFrame(un)
    udf.to_csv(os.path.join(S3, "stage3_unavailable_comparisons.tsv"), sep="\t", index=False,
               float_format="%.12g")

    summary = dict(
        n_species=int(len(out)), n_figure_data=int(len(fig)),
        matched_core_below_legacy_benchmark_n=int(out.matched_core_below_legacy_benchmark.sum()),
        legacy_benchmark_below_exact_pair_n=int(out.legacy_benchmark_below_exact_pair.sum()),
        matched_core_outside_exact_pair_range_n=int(out.matched_core_outside_exact_pair_range.sum()),
        figure_data_matched_core_outside_exact_pair_range_n=int(fig.matched_core_outside_exact_pair_range.sum()),
        figure_data_legacy_outside_exact_pair_range_n=int(fig.legacy_outside_exact_pair_range.sum()),
        exact_core_outside_exact_pair_range_n=int(out.exact_core_outside_exact_pair_range.fillna(False).sum()),
        exact_branch_species_ok=int((out.exact_status.astype(str) == "ok").sum()),
        exact_branch_core_available_species_n=int(out.exact_core_pi.notna().sum()),
        shared_recoverable_species_n=int(out.shared_recoverable.sum()),
        directions_with_shared_records=int((shared_rec.shared_records > 0).sum()),
        total_shared_records=int(shared_rec.shared_records.sum()),
        total_exact_records=int(shared_rec.exact_records.sum()),
        total_sweepga_records=int(shared_rec.sweepga_records.sum()),
        matched_core_minus_legacy_range=[float(out.matched_core_minus_legacy_pi_core.min()),
                                         float(out.matched_core_minus_legacy_pi_core.max())],
        matched_core_over_legacy_range=[float(out.matched_core_over_legacy_pi_core.min()),
                                        float(out.matched_core_over_legacy_pi_core.max())],
        matched_core_over_legacy_median=float(out.matched_core_over_legacy_pi_core.median()),
        legacy_over_exact_median=float(out.legacy_over_exact_pair_mean.median()),
        matched_core_over_exact_median=float(out.matched_core_over_exact_pair_mean.median()),
        exact_core_over_exact_median=float(out.exact_core_over_exact_pair_mean.median()),
        exact_all_over_exact_median=float(out.exact_all_over_exact_pair_mean.median()),
        legacy_pi_core_median=float(out.legacy_benchmark_pi_core.median()),
        exact_pair_pi_median=float(out.exact_pair_pi_snv_mean.median()),
        matched_core_pi_median=float(out.matched_core_pi.median()),
        matched_all_pi_median=float(out.matched_all_pi.median()),
        exact_core_pi_median=float(out.exact_core_pi.median()),
        exact_all_pi_median=float(out.exact_all_pi.median()),
        shared_core_pi_median=float(out.shared_core_pi.median()),
        shared_all_pi_median=float(out.shared_all_pi.median()),
        legacy_aligned_core_total=int(md.legacy_core_aligned.sum()),
        legacy_core_mm_total=int(md.legacy_core_mm.sum()),
        matched_core_callable_total=int(md.core_callable.sum()),
        matched_core_mm_total=int(md.core_mismatches.sum()),
        matched_core_mm_below_legacy_fraction=float(1.0 - md.core_mismatches.sum() / md.legacy_core_mm.sum()),
        matched_core_callable_fraction_of_legacy=float(md.core_callable.sum() / md.legacy_core_aligned.sum()),
        frozen_legacy_aligned_core_total=int(fmd.legacy_core_aligned.sum()),
        frozen_legacy_core_mm_total=int(fmd.legacy_core_mm.sum()),
        frozen_matched_core_callable_total=int(fmd.core_callable.sum()),
        frozen_matched_core_mm_total=int(fmd.core_mismatches.sum()),
        frozen_matched_core_mm_below_legacy_fraction=float(1.0 - fmd.core_mismatches.sum() / fmd.legacy_core_mm.sum()),
        frozen_matched_core_callable_fraction_of_legacy=float(fmd.core_callable.sum() / fmd.legacy_core_aligned.sum()),
        raw_plus_target_gaps_equals_legacy_aligned_max_error=float((md.set_index("direction").raw_matched + md.set_index("direction").gap_target - coredir.set_index("pair_id").aligned_total.reindex(md.direction).to_numpy()).abs().max()),
        exact_summary=exact_sum,
        exact_mask_summary=emask_sum,
        exact_mask_reconciled_directions_n=int((emask.reconciliation_status == "recovered_source_mask_x20_and_target_cols_rule").sum()) if len(emask) else 0,
        canis=dict(core_aligned=[int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_min"].iloc[0]),
                                 int(coreden.loc[coreden.species_key == "canis_lupus_baileyi", "core_aligned_max"].iloc[0])],
                   gc_pair_id=str(canis.gc_pair_id), legacy_pi_core=float(canis.legacy_benchmark_pi_core),
                   exact_pair_pi_mean=float(canis.exact_pair_pi_snv_mean), matched_core_pi=float(canis.matched_core_pi),
                   exact_core_pi=float(canis.exact_core_pi), shared_core_pi=float(canis.shared_core_pi),
                   matched_all_gc=float(canis.matched_all_gc_frac), exact_all_gc=float(canis.exact_all_gc_frac)),
        aegotheles=dict(core_aligned=[int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_min"].iloc[0]),
                                     int(coreden.loc[coreden.species_key == "aegotheles_albertisi", "core_aligned_max"].iloc[0])],
                        legacy_pi_core=float(aeg.legacy_benchmark_pi_core), exact_pair_pi_mean=float(aeg.exact_pair_pi_snv_mean),
                        matched_core_pi=float(aeg.matched_core_pi), exact_core_pi=float(aeg.exact_core_pi),
                        shared_core_pi=float(aeg.shared_core_pi), matched_all_gc=float(aeg.matched_all_gc_frac),
                        exact_all_gc=float(aeg.exact_all_gc_frac),
                        exact_forward_records=exact_sum.get("aegotheles_forward_exact_records"),
                        shared_forward_records=exact_sum.get("aegotheles_forward_shared_records")),
        tursiops=dict(matched_core_pi=float(turs.matched_core_pi), exact_core_pi=(float(turs.exact_core_pi) if np.isfinite(turs.exact_core_pi) else None),
                      shared_core_pi=float(turs.shared_core_pi), legacy_pi_core=float(turs.legacy_benchmark_pi_core),
                      exact_pair_pi_mean=float(turs.exact_pair_pi_snv_mean),
                      n_matched_directions=int(turs.n_matched_directions), n_extra_legacy_directions=int(turs.n_extra_legacy_directions),
                      legacy_all187_matched_core_pi=float(turs.get("legacy_all187_matched_core_pi", np.nan))),
        exact_core_unavailable_species=ex_core_nan,
        exact_core_zero_callable_directions=int(((ed.exact_assay_status == "ok") & (ed.core_callable == 0)).sum()),
        unavailable_status_breakdown=udf.comparison_type.value_counts().to_dict(),
        unavailable_or_nonidentifiable_n=int((udf.status.astype(str) != "partially_recoverable_shared_coordinates").sum()),
        recoverable_shared_comparison_n=int((udf.status.astype(str) == "partially_recoverable_shared_coordinates").sum()),
        note=("Cross-branch exact-vs-SweepGA comparison is recovered on shared identical coordinate/strand/CIGAR records "
              "(185 directions with shared records; 2 exact-source/mask unavailable directions recorded explicitly); "
              "full branch assays are also reported separately with their own masks. Exact-pair source masking "
              "(mask_x_run=20) and target_cols denominator conventions are reconciled in "
              "stage3_exact_mask_reconciliation.tsv."),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_discrepancy_summary.json"), "w"), indent=2, default=lambda x: None)
    print(json.dumps(summary, indent=2)[:4500])


if __name__ == "__main__":
    main()
