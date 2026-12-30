#!/usr/bin/env python3
"""Audit denominator comparability of the empirical 89-species GC comparison.

GC uses one haplotype assembly FASTA per species (all FASTA characters in the
denominator).  The plateau benchmark diversity denominator is the core-masked
aligned denominator reconstructed from the windowed compartment classification
of analysis/two_compartment.R, not the raw variant_classes target_cols.
"""
from __future__ import annotations
import os, json, hashlib, subprocess, re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = HERE


def key_of(s):
    if pd.isna(s): return None
    w = [t for t in re.split(r"[ _]+", re.sub(r"[()]", "", str(s).strip().lower())) if t]
    return w[0] + "_" + w[1] if len(w) >= 2 else None


def clean_name(s):
    return re.sub(r"\s*\([^)]*\)", "", str(s)).strip().lower()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    frozen = pd.read_csv(os.path.join(OUT, "stage2_empirical_gc_89.tsv"), sep="\t")
    all162 = pd.read_csv(os.path.join(OUT, "stage2_empirical_gc_all162_frozen.tsv"), sep="\t")
    coreden = pd.read_csv(os.path.join(OUT, "stage2_empirical_core_denominators.tsv"), sep="\t")
    coredir = pd.read_csv(os.path.join(OUT, "stage2_empirical_core_directions.tsv"), sep="\t")
    prov = json.load(open(os.path.join(OUT, "stage2_empirical_gc_provenance.json")))
    ref_script = os.path.join(OUT, "empirical_gc_reference.sh")
    assert sha256(ref_script) == prov["generated_from"]["script_sha256"]
    m = frozen.merge(all162[["species_key", "genome_gc_over_all_fasta_bases", "genome_fasta_total_bases"]],
                     on="species_key", suffixes=("", "_raw"), how="left")
    assert len(m) == 89 and m.genome_gc_over_all_fasta_bases_raw.notna().all()
    assert (m.genome_fasta_total_bases == m.genome_fasta_total_bases_raw).all()
    assert np.max(np.abs(m.genome_gc_over_all_fasta_bases - m.genome_gc_over_all_fasta_bases_raw)) < 1e-12
    allv = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/all.tsv"), sep="\t")
    allv["key"] = allv.species.map(key_of); allv["clean"] = allv.species.map(clean_name)
    full = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/full.tsv"), sep="\t")
    full["key"] = full.species.map(key_of)
    dir_pair_species = {}
    for _, rr0 in full[["asm_query", "asm_target", "species"]].drop_duplicates().iterrows():
        kk0 = tuple(sorted((str(rr0.asm_query), str(rr0.asm_target))))
        dir_pair_species.setdefault(kk0, set()).add(str(rr0.species))

    ad = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/analysis_dataset.tsv"), sep="\t")
    ad["key"] = ad.species.map(key_of)
    adp = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/analysis_dataset_primary.tsv"), sep="\t")
    adp["key"] = adp.species.map(key_of)
    fd = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/figure_data_species.tsv"), sep="\t")
    fd["key"] = fd.species.map(key_of)
    pair_species = full.groupby("pair_id").species.agg(lambda s: sorted(set(s)))
    # Explicit assembly-identity resolution: map each frozen GC pair to its
    # uniquely owning species, never through a nonunique first-two-word key.
    resolved = []
    for _, r0 in frozen.iterrows():
        sp = pair_species.get(str(r0.gc_pair_id))
        assert sp is not None and len(sp) == 1, (r0.species_key, r0.gc_pair_id, sp)
        assert clean_name(sp[0]) == clean_name(r0.species_label), (r0.species_key, r0.species_label, sp[0])
        resolved.append(sp[0])
    frozen = frozen.copy()
    frozen["assembly_species_label"] = resolved
    for _, r0 in frozen.iterrows():
        pdirs = coredir[coredir.species_key == r0.species_key]
        assert len(pdirs) >= 1, r0.species_key
        for pid in pdirs.pair_id:
            aa0, bb0 = str(pid).split("_vs_")
            spp = dir_pair_species.get(tuple(sorted((aa0, bb0))), set())
            assert len(spp) == 1, (pid, spp)
            assert clean_name(next(iter(spp))) == clean_name(r0.species_label), (r0.species_key, pid, spp)
    assert int((coredir.species_key == "canis_lupus").sum()) == 0
    canis_dirs = coredir[coredir.species_key == "canis_lupus_baileyi"]
    assert len(canis_dirs) == 2
    assert sorted(int(x) for x in canis_dirs.aligned_core) == [2057082135, 2063916362]

    per = []
    for _, r in frozen.iterrows():
        k = r.species_key
        clean_sp = clean_name(r.species_label)
        first_rows = allv[allv.clean == clean_sp]
        assert len(first_rows) >= 1, k
        fpair = full[full.pair_id == r.gc_pair_id]
        assert len(fpair) >= 1 and any((row.asm_query == r.gc_query_assembly and row.asm_target == r.gc_target_assembly)
                                       for _, row in fpair.iterrows())
        adr_rows = ad[ad.species.map(clean_name) == clean_sp]
        assert len(adr_rows) == 1, (k, len(adr_rows))
        adr = adr_rows.iloc[0]
        adpr = adp[adp.species.map(clean_name) == clean_sp]
        fdr = fd[fd.species.map(clean_name) == clean_sp]
        assert len(adpr) <= 1 and len(fdr) <= 1, (k, len(adpr), len(fdr))
        t_min = int(fpair.target_cols.min()); t_max = int(fpair.target_cols.max())
        assert int(r.gc_pair_target_cols_min) == t_min and int(r.gc_pair_target_cols_max) == t_max
        assert abs(float(r.survey_pi_snv_514) - float(adr.pi_snv)) < 1e-12
        per.append(dict(species_key=k, species_label=str(adr.species),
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
                        raw_target_cols_min=t_min, raw_target_cols_max=t_max,
                        raw_target_pi_snv_min=float(fpair.pi_snv.min()), raw_target_pi_snv_max=float(fpair.pi_snv.max()),
                        in_analysis_dataset_514=True, in_primary_463=bool(len(adpr) > 0),
                        in_figure_data_458=bool(len(fdr) > 0),
                        figure_flag=(float(fdr.iloc[0]["flag"]) if len(fdr) and pd.notna(fdr.iloc[0]["flag"]) else np.nan),
                        figure_has_census=(bool(fdr.iloc[0]["has_census"]) if len(fdr) else False),
                        in_screened_192=(bool(len(fdr) and bool(fdr.iloc[0]["has_census"]) and fdr.iloc[0]["flag"] == 0)),
                        survey_pi_snv_514=float(adr.pi_snv), survey_pi_total_514=float(adr.pi_total)))
    perdf = pd.DataFrame(per).sort_values("species_key").reset_index(drop=True)
    # attach benchmark core-masked denominators
    cden = coreden[["species_key", "n_core_directions", "core_aligned_min", "core_aligned_max",
                    "core_aligned_mean", "pi_core_mean", "pi_core_min", "pi_core_max",
                    "aligned_total_mean", "f_core_mean"]].copy()
    perdf = perdf.merge(cden, on="species_key", how="left")
    assert len(perdf) == 89 and perdf.core_aligned_min.notna().all()
    perdf["core_over_genome_min"] = perdf.core_aligned_min / perdf.genome_fasta_total_bases
    perdf["core_over_genome_max"] = perdf.core_aligned_max / perdf.genome_fasta_total_bases
    perdf.to_csv(os.path.join(OUT, "stage2_empirical_denominator_per_species.tsv"),
                 sep="\t", index=False, float_format="%.12g")
    # verify exact reproduction of two_compartment benchmark
    tc = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv"), sep="\t")
    tc["clean"] = tc.species.map(clean_name)
    assert not tc.clean.duplicated().any()
    c2 = coreden.copy(); c2["clean"] = c2.species_label.map(clean_name)
    bm = c2.merge(tc[["clean", "species", "pi_core", "aligned", "f_core"]],
                  on="clean", how="left")
    assert bm.species.notna().all() and len(bm) == 89
    pi_rel = float(np.max(np.abs(bm.pi_core_mean - bm.pi_core) / bm.pi_core))
    al_rel = float(np.max(np.abs(bm.aligned_total_mean - bm.aligned) / bm.aligned))
    fc_diff = float(np.max(np.abs(bm.f_core_mean - bm.f_core)))
    assert pi_rel < 1e-11 and al_rel < 1e-10 and fc_diff < 1e-10
    # exact-pair directional pi_snv range for figure-data species
    rng = full[full.pair_id.isin(frozen.gc_pair_id)][["pair_id", "pi_snv"]].groupby("pair_id").pi_snv.agg(
        pisnv_min="min", pisnv_max="max").reset_index()
    fdp = frozen[["species_key", "gc_pair_id"]].merge(
        rng, left_on="gc_pair_id", right_on="pair_id", how="left")
    assert len(fdp) == 89 and fdp.pisnv_min.notna().all()
    fd2 = fd[["species", "pi_core", "aligned", "f_core"]].copy()
    fd2["clean"] = fd2.species.map(clean_name)
    c3 = coreden[["species_key", "species_label", "pi_core_mean"]].copy(); c3["clean"] = c3.species_label.map(clean_name)
    fig = c3.merge(fd2[["clean", "pi_core", "aligned", "f_core"]], on="clean", how="inner").merge(
        fdp[["species_key", "pisnv_min", "pisnv_max"]], on="species_key", how="left")
    assert len(fig) == 82 and fig.pisnv_min.notna().all(), len(fig)
    fig["outside"] = (fig.pi_core_mean < fig.pisnv_min) | (fig.pi_core_mean > fig.pisnv_max)
    assert int(fig.outside.sum()) == 82
    # R PGLS reproduction
    pgls_out = os.path.join(OUT, "stage2_empirical_pgls.tsv")
    subprocess.run(["Rscript", os.path.join(HERE, "empirical_pgls.R"),
                    os.path.join(OUT, "stage2_empirical_gc_89.tsv"), pgls_out],
                   check=True, cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    pg = pd.read_csv(pgls_out, sep="\t"); g = pg[pg.clade_source == "clade_rep2"]
    allrow = g[g.group == "all"].iloc[0]; mam = g[g.group == "mammalia"].iloc[0]; aves = g[g.group == "aves"].iloc[0]
    assert abs(allrow.slope - 0.000793180205611919) < 1e-9 and abs(allrow.p - 0.0757567709862141) < 1e-6
    assert abs(mam.slope - 0.000913417421688279) < 1e-9 and abs(mam.p - 0.0331817189673206) < 1e-6
    assert abs(aves.slope - 0.00033046525720857) < 1e-9 and abs(aves.p - 0.801715361776654) < 1e-6
    f_over_min = perdf.core_over_genome_min.to_numpy(float); f_over_max = perdf.core_over_genome_max.to_numpy(float)
    counts = dict(gc_computed_assemblies=162, gc_comparison_species=89, tree_contrasts_pooled=88,
                  species_in_analysis_dataset_514=89, species_in_primary_463=82,
                  species_in_figure_data_458=82, species_in_screened_192=51,
                  species_missing_from_primary_463=7, species_with_reported_clade=82,
                  species_missing_reported_clade=7, benchmark_core_directions=int(len(coredir)),
                  benchmark_core_unique_window_files=int(coredir.window_file.nunique()),
                  benchmark_exact_species_matches=int(bm.species.notna().sum()),
                  benchmark_pi_core_outside_exact_pair_directional_pisnv_range=int(fig.outside.sum()))
    summary = dict(
        counts=counts,
        missing_primary_species=sorted(perdf.loc[~perdf.in_primary_463, "species_key"].tolist()),
        missing_reported_clade_species=sorted(perdf.loc[perdf.clade_reported_primary == "", "species_key"].tolist()),
        gc_assembly_role_counts={str(k): int(v) for k, v in perdf.gc_assembly_role.value_counts().items()},
        gc_fasta_source_counts={str(k): int(v) for k, v in perdf.gc_fasta_source.value_counts().items()},
        gc_fasta_gz_total_bytes=int(perdf.gc_fasta_gz_bytes.sum()),
        genome_gc_range=[float(perdf.genome_gc_over_all_fasta_bases.min()),
                         float(perdf.genome_gc_over_all_fasta_bases.max())],
        genome_gc_rounded_to_3dp=[round(float(perdf.genome_gc_over_all_fasta_bases.min()), 3),
                                  round(float(perdf.genome_gc_over_all_fasta_bases.max()), 3)],
        census_nc_range=[float(perdf.census_nc.min()), float(perdf.census_nc.max())],
        census_orders_of_magnitude=float(perdf.log10_nc.max() - perdf.log10_nc.min()),
        genome_fasta_bases=dict(min=int(perdf.genome_fasta_total_bases.min()),
                                median=float(perdf.genome_fasta_total_bases.median()),
                                max=int(perdf.genome_fasta_total_bases.max())),
        benchmark_core_denominator=dict(directions=int(len(coredir)),
            core_aligned_direction_min=int(coredir.aligned_core.min()),
            core_aligned_direction_max=int(coredir.aligned_core.max()),
            core_aligned_species_min=int(coreden.core_aligned_min.min()),
            core_aligned_species_max=int(coreden.core_aligned_max.max()),
            core_over_genome_min=float(f_over_min.min()), core_over_genome_min_median=float(np.median(f_over_min)),
            core_over_genome_max_median=float(np.median(f_over_max)), core_over_genome_max=float(f_over_max.max()),
            n_species_core_frac_below_095=int((f_over_max < 0.95).sum()),
            max_benchmark_pi_core_rel_diff=pi_rel, max_benchmark_aligned_rel_diff=al_rel,
            max_benchmark_f_core_abs_diff=fc_diff,
            aegotheles_core_aligned=[int(coreden.loc[coreden.species_key == 'aegotheles_albertisi', 'core_aligned_min'].iloc[0]),
                                     int(coreden.loc[coreden.species_key == 'aegotheles_albertisi', 'core_aligned_max'].iloc[0])],
            aegotheles_pi_core=float(coreden.loc[coreden.species_key == 'aegotheles_albertisi', 'pi_core_mean'].iloc[0]),
            aegotheles_exact_pair_directional_pisnv=[float(fig.loc[fig.species_key == 'aegotheles_albertisi', 'pisnv_min'].iloc[0]),
                                                     float(fig.loc[fig.species_key == 'aegotheles_albertisi', 'pisnv_max'].iloc[0])],
            canis_lupus_baileyi_core_aligned=[int(coreden.loc[coreden.species_key == 'canis_lupus_baileyi', 'core_aligned_min'].iloc[0]),
                                              int(coreden.loc[coreden.species_key == 'canis_lupus_baileyi', 'core_aligned_max'].iloc[0])],
            canis_lupus_baileyi_gc_pair_id=str(frozen.loc[frozen.species_key == 'canis_lupus_baileyi', 'gc_pair_id'].iloc[0]),
            canis_lupus_baileyi_pi_core=float(coreden.loc[coreden.species_key == 'canis_lupus_baileyi', 'pi_core_mean'].iloc[0]),
            median_core_over_genome_min=float(np.median(f_over_min)),
            median_core_over_genome_max=float(np.median(f_over_max))),
        pgls_reproduced=dict(all=dict(n=int(allrow.n), contrasts=int(allrow.n_contrasts), slope=float(allrow.slope), p=float(allrow.p)),
            mammalia=dict(n=int(mam.n), contrasts=int(mam.n_contrasts), slope=float(mam.slope), p=float(mam.p)),
            aves=dict(n=int(aves.n), contrasts=int(aves.n_contrasts), slope=float(aves.slope), p=float(aves.p)),
            clade_full_514_all=dict(n=int(pg[(pg.clade_source == "clade_full2") & (pg.group == "all")].iloc[0].n),
                                    slope=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "all")].iloc[0].slope),
                                    p=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "all")].iloc[0].p)),
            clade_full_514_mammalia=dict(n=int(pg[(pg.clade_source == "clade_full2") & (pg.group == "mammalia")].iloc[0].n),
                                         slope=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "mammalia")].iloc[0].slope),
                                         p=float(pg[(pg.clade_source == "clade_full2") & (pg.group == "mammalia")].iloc[0].p))),
        denominator_comparability=dict(
            gc_denominator="all characters in one selected haplotype assembly FASTA (includes ambiguous/N and unaligned sequence; source column mislabeled callable_bases)",
            diversity_denominator="core-masked aligned denominator from the two_compartment.R window classification (sum aligned windows classified core, then averaged across directions); reconstructed from rows_win1 and verified against two_compartment_1mb.tsv",
            raw_target_denominator="variant_classes/full.tsv target_cols (matches+unmasked mismatches+deletions) is not the benchmark core-masked denominator",
            comparable=False, matched_site_set_available=False,
            consequence=("f_GC and f_div are different-weight site fractions; genome-wide GC cannot be substituted for p_agg "
                         "in the fixed-site mixture without a denominator conversion. The matched-denominator mixture test uses "
                         "neither the genome-wide GC range nor the raw target_cols range."),
            gc_numerator="count of G/C characters in the selected assembly FASTA",
            diversity_numerator="single-base mismatches in the aligned core; benchmark pi_core"),
        provenance=prov)
    json.dump(summary, open(os.path.join(OUT, "stage2_empirical_denominator_summary.json"), "w"), indent=2)
    rows = [
        dict(item="GC species sample", value=f"{counts['gc_comparison_species']} species / {counts['tree_contrasts_pooled']} contrasts", comparable="", note="89 tips selected from 162 computed assemblies with census+tree; 7 lack primary-table clade label"),
        dict(item="Genome-wide GC denominator", value=f"{summary['genome_fasta_bases']['min']}–{summary['genome_fasta_bases']['max']} bases", comparable="no", note="full FASTA of one selected haplotype; all characters including ambiguous bases counted"),
        dict(item="Benchmark core-masked diversity denominator", value=f"{summary['benchmark_core_denominator']['core_aligned_direction_min']}–{summary['benchmark_core_denominator']['core_aligned_direction_max']} core aligned bases per direction", comparable="no", note="reconstructed two_compartment.R core mask from 187 window files; matches two_compartment_1mb.tsv pi_core/aligned/f_core to <1e-11 relative for all 89 exact species"),
        dict(item="Core / genome FASTA fraction", value=f"{f_over_min.min():.4f}–{f_over_max.max():.4f} (median species min {np.median(f_over_min):.4f}, max {np.median(f_over_max):.4f})", comparable="no", note="core-masked aligned denominator divided by assembly FASTA bases; 88 species below 0.95"),
        dict(item="Empirical GC span vs census", value=f"GC {summary['genome_gc_range'][0]:.6f}–{summary['genome_gc_range'][1]:.6f}; Nc {summary['census_nc_range'][0]:g}–{summary['census_nc_range'][1]:g}; span {summary['census_orders_of_magnitude']:.3f} orders", comparable="audit", note="actual frozen 89-species subset; the manuscript wording 'eleven orders' is not reproduced"),
        dict(item="Species overlap", value=f"full 514: 89; primary 463: 82; figure data: 82; screened 192: 51", comparable="audit", note="7 GC species lack primary-table/census mapping; all 89 have variant_classes full records"),
        dict(item="PGLS reproduction", value=f"all slope {allrow.slope:.8f} (p={allrow.p:.6f}); mammals {mam.slope:.8f} (p={mam.p:.6f}); birds {aves.slope:.8f} (p={aves.p:.6f})", comparable="audit", note="exact reproduction of published rounded slopes"),
        dict(item="Core pi_core vs directional pi_snv", value=f"{int(fig.outside.sum())}/82 outside exact-pair directional range", comparable="no", note="for all 82 figure-data species the benchmark pi_core is outside the pi_snv range of the exact GC-pair directions"),
        dict(item="Matched-denominator availability", value="False", comparable="no", note="genome-wide GC is not a same-site composition estimate for core-masked diversity"),
    ]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "stage2_empirical_denominator_audit.tsv"), sep="\t", index=False)
    print("empirical audit:", len(perdf), "species; core dirs", len(coredir), "files", coredir.window_file.nunique(),
          "pi_core match", pi_rel, "outside", int(fig.outside.sum()))


if __name__ == "__main__":
    main()
