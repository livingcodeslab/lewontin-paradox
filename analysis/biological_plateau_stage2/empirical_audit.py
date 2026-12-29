#!/usr/bin/env python3
"""Audit denominator comparability of the empirical 89-species GC comparison.

The 89-species genome-wide GC comparison used one haplotype assembly FASTA per
species (all FASTA characters in the denominator; GC characters in the
numerator).  The diversity measurements use aligned one-to-one core columns
(target_cols) from paired assemblies.  This script reconstructs the frozen
89-species table from committed survey/alignment summaries, quantifies the
denominator mismatch, and reproduces the published phylogenetic slopes.
"""
from __future__ import annotations
import os, sys, json, hashlib, subprocess
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = HERE
GC_LO, GC_HI = 0.386, 0.457


def key_of(s):
    w = [t for t in __import__("re").split(r"[ _]+", __import__("re").sub(r"[()]", "", str(s).strip().lower())) if t]
    return w[0] + "_" + w[1] if len(w) >= 2 else None


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    frozen = pd.read_csv(os.path.join(OUT, "stage2_empirical_gc_89.tsv"), sep="\t")
    all162 = pd.read_csv(os.path.join(OUT, "stage2_empirical_gc_all162_frozen.tsv"), sep="\t")
    prov = json.load(open(os.path.join(OUT, "stage2_empirical_gc_provenance.json")))
    ref_script = os.path.join(OUT, "empirical_gc_reference.sh")
    assert sha256(ref_script) == prov["generated_from"]["script_sha256"], "reference GC script hash mismatch"
    # Verify frozen 89 values are a subset of frozen all-162 table (6-dp GC)
    m = frozen.merge(all162[["species_key", "genome_gc_over_all_fasta_bases", "genome_fasta_total_bases"]],
                     on="species_key", suffixes=("", "_raw"), how="left")
    assert len(m) == 89 and m.genome_gc_over_all_fasta_bases_raw.notna().all()
    assert (m.genome_fasta_total_bases == m.genome_fasta_total_bases_raw).all()
    assert np.max(np.abs(m.genome_gc_over_all_fasta_bases - m.genome_gc_over_all_fasta_bases_raw)) < 1e-12
    # Reconstruct denominator columns from committed tables
    allv = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/all.tsv"), sep="\t")
    allv["key"] = allv.species.map(key_of)
    full = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/full.tsv"), sep="\t")
    full["key"] = full.species.map(key_of)
    ad = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/analysis_dataset.tsv"), sep="\t")
    ad["key"] = ad.species.map(key_of)
    adp = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/analysis_dataset_primary.tsv"), sep="\t")
    adp["key"] = adp.species.map(key_of)
    fd = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/figure_data_species.tsv"), sep="\t")
    fd["key"] = fd.species.map(key_of)
    per = []
    for _, r in frozen.iterrows():
        k = r.species_key
        assert k in set(allv.key) and k in set(full.key) and k in set(ad.key)
        first = allv[allv.key == k].iloc[0]
        fpair = full[full.pair_id == r.gc_pair_id]
        assert len(fpair) >= 1
        assert first.asm_query == r.gc_query_assembly
        assert first.asm_target == r.gc_target_assembly
        assert first.direction == r.gc_direction_all_tsv
        adr = ad[ad.key == k].iloc[0]
        adpr = adp[adp.key == k]
        fdr = fd[fd.key == k]
        t_min = int(fpair.target_cols.min()); t_max = int(fpair.target_cols.max())
        assert int(r.gc_pair_target_cols_min) == t_min and int(r.gc_pair_target_cols_max) == t_max
        assert abs(float(r.aligned_core_over_genome_min) - t_min / r.genome_fasta_total_bases) < 1e-12
        assert abs(float(r.aligned_core_over_genome_max) - t_max / r.genome_fasta_total_bases) < 1e-12
        assert abs(float(r.survey_pi_snv_514) - float(adr.pi_snv)) < 1e-12
        per.append(dict(
            species_key=k, species_label=str(adr.species),
            clade_reported_primary=(str(adpr.iloc[0]["class"]).lower() if len(adpr) else ""),
            clade_full_514=str(adr["class"]).lower(),
            census_nc=float(r.census_nc), log10_nc=float(r.log10_nc),
            gc_query_assembly=r.gc_query_assembly, gc_assembly_role=r.gc_assembly_role,
            gc_pair_id=r.gc_pair_id,
            gc_fasta_source=(str(r.gc_fasta_source) if "gc_fasta_source" in r and pd.notna(r.gc_fasta_source) else ""),
            gc_fasta_path=(str(r.gc_fasta_path) if "gc_fasta_path" in r and pd.notna(r.gc_fasta_path) else ""),
            gc_fasta_gz_bytes=(int(r.gc_fasta_gz_bytes) if "gc_fasta_gz_bytes" in r and pd.notna(r.gc_fasta_gz_bytes) else 0),
            genome_fasta_total_bases=int(r.genome_fasta_total_bases),
            genome_gc_over_all_fasta_bases=float(r.genome_gc_over_all_fasta_bases),
            gc_pair_directions_n=int(len(fpair)),
            aligned_core_target_cols_min=t_min, aligned_core_target_cols_max=t_max,
            aligned_core_target_cols_mean=float(fpair.target_cols.mean()),
            aligned_core_matches_plus_mismatches_min=int((fpair.matches + fpair.mismatches).min()),
            aligned_core_matches_plus_mismatches_max=int((fpair.matches + fpair.mismatches).max()),
            aligned_core_pi_snv_min=float(fpair.pi_snv.min()),
            aligned_core_pi_snv_max=float(fpair.pi_snv.max()),
            aligned_core_over_genome_min=float(t_min / r.genome_fasta_total_bases),
            aligned_core_over_genome_max=float(t_max / r.genome_fasta_total_bases),
            in_analysis_dataset_514=True,
            in_primary_463=bool(len(adpr) > 0),
            in_figure_data_458=bool(len(fdr) > 0),
            figure_flag=(float(fdr.iloc[0]["flag"]) if len(fdr) and pd.notna(fdr.iloc[0]["flag"]) else np.nan),
            figure_has_census=(bool(fdr.iloc[0]["has_census"]) if len(fdr) else False),
            in_screened_192=(bool(len(fdr) and bool(fdr.iloc[0]["has_census"]) and fdr.iloc[0]["flag"] == 0)),
            survey_pi_snv_514=float(adr.pi_snv), survey_pi_total_514=float(adr.pi_total),
        ))
    perdf = pd.DataFrame(per).sort_values("species_key").reset_index(drop=True)
    perdf.to_csv(os.path.join(OUT, "stage2_empirical_denominator_per_species.tsv"),
                 sep="\t", index=False, float_format="%.12g")
    # Run R phylogenetic reproduction from frozen table (uses ape; tree is committed)
    pgls_out = os.path.join(OUT, "stage2_empirical_pgls.tsv")
    subprocess.run(["Rscript", os.path.join(HERE, "empirical_pgls.R"),
                    os.path.join(OUT, "stage2_empirical_gc_89.tsv"), pgls_out],
                   check=True, cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    pg = pd.read_csv(pgls_out, sep="\t")
    g = pg[(pg.clade_source == "clade_rep2")]
    allrow = g[g.group == "all"].iloc[0]
    mam = g[g.group == "mammalia"].iloc[0]
    aves = g[g.group == "aves"].iloc[0]
    # exact reproduction of the published rounded values
    assert abs(allrow.slope - 0.0007944668) < 1e-9 and abs(allrow.p - 0.07501575) < 1e-6
    assert abs(mam.slope - 0.0009148001) < 1e-9 and abs(mam.p - 0.03274620) < 1e-6
    assert abs(aves.slope - 0.0003304653) < 1e-9 and abs(aves.p - 0.80171536) < 1e-6
    # denominator summary
    f_over = perdf.aligned_core_over_genome_min.to_numpy(float)
    f_over_max = perdf.aligned_core_over_genome_max.to_numpy(float)
    counts = dict(
        gc_computed_assemblies=int(len(all162)),
        gc_comparison_species=int(len(perdf)),
        tree_contrasts_pooled=int(allrow.n_contrasts),
        species_in_analysis_dataset_514=int(perdf.in_analysis_dataset_514.sum()),
        species_in_primary_463=int(perdf.in_primary_463.sum()),
        species_in_figure_data_458=int(perdf.in_figure_data_458.sum()),
        species_in_screened_192=int(perdf.in_screened_192.sum()),
        species_missing_from_primary_463=int((~perdf.in_primary_463).sum()),
        species_with_reported_clade=int((perdf.clade_reported_primary != "").sum()),
        species_missing_reported_clade=int((perdf.clade_reported_primary == "").sum()),
    )
    summary = dict(
        counts=counts,
        missing_primary_species=sorted(perdf.loc[~perdf.in_primary_463, "species_key"].tolist()),
        missing_reported_clade_species=sorted(perdf.loc[perdf.clade_reported_primary == "", "species_key"].tolist()),
        gc_assembly_role_counts={str(k): int(v) for k, v in perdf.gc_assembly_role.value_counts().items()},
        gc_fasta_source_counts={str(k): int(v) for k, v in perdf.gc_fasta_source.value_counts().items()},
        gc_fasta_gz_total_bytes=int(perdf.gc_fasta_gz_bytes.sum()) if "gc_fasta_gz_bytes" in perdf else 0,
        genome_gc_range=[float(perdf.genome_gc_over_all_fasta_bases.min()),
                         float(perdf.genome_gc_over_all_fasta_bases.max())],
        genome_gc_rounded_to_3dp=[round(float(perdf.genome_gc_over_all_fasta_bases.min()), 3),
                                  round(float(perdf.genome_gc_over_all_fasta_bases.max()), 3)],
        census_nc_range=[float(perdf.census_nc.min()), float(perdf.census_nc.max())],
        census_orders_of_magnitude=float(perdf.log10_nc.max() - perdf.log10_nc.min()),
        genome_fasta_bases=dict(min=int(perdf.genome_fasta_total_bases.min()),
                                median=float(perdf.genome_fasta_total_bases.median()),
                                max=int(perdf.genome_fasta_total_bases.max())),
        aligned_core_target_cols=dict(min=int(perdf.aligned_core_target_cols_min.min()),
                                      median=float(perdf.aligned_core_target_cols_mean.median()),
                                      max=int(perdf.aligned_core_target_cols_max.max())),
        aligned_core_over_genome_min=dict(min=float(f_over.min()), median=float(np.median(f_over)), max=float(f_over.max())),
        aligned_core_over_genome_any_direction=dict(min=float(np.minimum(f_over, f_over_max).min()),
                                                    median=float(np.median(np.minimum(f_over, f_over_max))),
                                                    max=float(np.maximum(f_over, f_over_max).max())),
        n_species_with_aligned_fraction_below_095=int((f_over < 0.95).sum()),
        n_species_with_aligned_fraction_below_080=int((f_over < 0.80).sum()),
        pgls_reproduced=dict(
            all=dict(n=int(allrow.n), contrasts=int(allrow.n_contrasts),
                     slope=float(allrow.slope), p=float(allrow.p)),
            mammalia=dict(n=int(mam.n), contrasts=int(mam.n_contrasts),
                          slope=float(mam.slope), p=float(mam.p)),
            aves=dict(n=int(aves.n), contrasts=int(aves.n_contrasts),
                      slope=float(aves.slope), p=float(aves.p)),
            clade_full_514_all=dict(n=int(pg[(pg.clade_source == "clade_full2") & (pg.group == "all")].iloc[0].n),
                                    slope=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "all")].iloc[0].slope),
                                    p=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "all")].iloc[0].p)),
            clade_full_514_mammalia=dict(n=int(pg[(pg.clade_source == "clade_full2") & (pg.group == "mammalia")].iloc[0].n),
                                         slope=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "mammalia")].iloc[0].slope),
                                         p=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "mammalia")].iloc[0].p)),
        ),
        denominator_comparability=dict(
            gc_denominator="all characters in one selected haplotype assembly FASTA (includes ambiguous/N and unaligned sequence; source column mislabeled callable_bases)",
            diversity_denominator="aligned one-to-one core columns target_cols from the paired assembly alignment, averaged/retained across directions; excludes masked mismatch runs and noncore genome; includes deletions",
            comparable=False,
            matched_site_set_available=False,
            consequence=("f_GC and f_div are different-weight site fractions; genome-wide GC cannot be substituted for p_agg "
                         "in the fixed-site mixture without a denominator conversion. The finite-interval mixture test is "
                         "therefore conditional on matched denominators and does not use the 89-species genome-wide GC value."),
            gc_numerator="count of G/C characters in the selected assembly FASTA",
            diversity_numerator="single-base mismatches in the aligned core (GC-changing or GC-conserving components; not GC counts)",
        ),
        provenance=prov,
    )
    json.dump(summary, open(os.path.join(OUT, "stage2_empirical_denominator_summary.json"), "w"), indent=2)
    # compact narrative TSV table
    rows = [
        dict(item="GC species sample", value=f"{counts['gc_comparison_species']} species / {counts['tree_contrasts_pooled']} contrasts", comparable="", note="89 tips selected from 162 computed assemblies with census+tree; 7 lack primary-table clade label"),
        dict(item="Genome-wide GC denominator", value=f"{summary['genome_fasta_bases']['min']}–{summary['genome_fasta_bases']['max']} bases", comparable="no", note="full FASTA of one selected haplotype; all characters including ambiguous bases counted"),
        dict(item="Diversity denominator", value=f"{summary['aligned_core_target_cols']['min']}–{summary['aligned_core_target_cols']['max']} aligned core columns", comparable="no", note="paired-assembly one-to-one core columns target_cols (matches+unmasked mismatches+deletions)"),
        dict(item="Aligned core / genome FASTA fraction", value=f"{f_over.min():.4f}–{f_over.max():.4f} (median {np.median(f_over):.4f})", comparable="no", note="minimum direction fraction; species with <0.95: %d, <0.80: %d" % (summary["n_species_with_aligned_fraction_below_095"], summary["n_species_with_aligned_fraction_below_080"])),
        dict(item="Empirical GC span vs census", value=f"GC {summary['genome_gc_range'][0]:.6f}–{summary['genome_gc_range'][1]:.6f}; Nc {summary['census_nc_range'][0]:g}–{summary['census_nc_range'][1]:g}; span {summary['census_orders_of_magnitude']:.3f} orders", comparable="audit", note="actual frozen 89-species subset; the manuscript wording 'eleven orders' is not reproduced by this sample"),
        dict(item="Species overlap", value=f"full 514: {counts['species_in_analysis_dataset_514']}; primary 463: {counts['species_in_primary_463']}; figure data: {counts['species_in_figure_data_458']}; screened 192: {counts['species_in_screened_192']}", comparable="audit", note="7 GC species lack primary-table/census mapping; 89 all have variant_classes full-alignment records"),
        dict(item="PGLS reproduction", value=f"all slope {allrow.slope:.8f} (p={allrow.p:.6f}); mammals {mam.slope:.8f} (p={mam.p:.6f}); birds {aves.slope:.8f} (p={aves.p:.6f})", comparable="audit", note="exact reproduction of published rounded slopes using primary-table clade labels"),
        dict(item="Matched-denominator availability", value="False", comparable="no", note="no paired-assembly aligned-core GC fraction computed; genome-wide GC is not a same-site composition estimate for diversity"),
    ]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "stage2_empirical_denominator_audit.tsv"),
                              sep="\t", index=False)
    print("empirical audit:", len(perdf), "species;",
          "aligned fraction", f_over.min(), f_over.max(),
          "PGLS", allrow.slope, allrow.p)


if __name__ == "__main__":
    main()
