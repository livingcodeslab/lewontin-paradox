#!/usr/bin/env python3
"""Stage 3 matched-site empirical assay and provenance crosswalk.

Uses the compiled matched_site_stats C helper over the 187 legacy two-compartment
window directions, with explicit assembly and FASTA resolution.  All matched-base
counts exclude CIGAR gaps, non-ACGT bases, and coordinates whose query or target
base is covered by more than one PAF alignment span in that direction.
"""
from __future__ import annotations
import os, sys, json, math, subprocess, tempfile, shutil, re, hashlib
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = HERE
BIN = os.path.join(REPO, "analysis", "bin", "matched_site_stats")
ROWS = "/moosefs/erikg/vgp/pri_alt/results/windowed_swdef/rows_win1"
PAIRS = "/moosefs/erikg/vgp/pri_alt/results/pairs_swdef"
ALT = "/moosefs/erikg/vgp/pri_alt/asm_alt"
NCBI = "/moosefs/erikg/vgp/pri_alt/asm_ncbi"
WORK = os.environ.get("S3_WORK", "/tmp/bioplat_stage3_work")
JOBS = int(os.environ.get("S3_WORKERS", "64"))
WCOLS = ["seq", "start", "end", "aligned", "AT", "CG", "AG", "CT", "AC", "GT",
         "cpg", "cpgAT", "cpgCG"]


def clean_name(s):
    return re.sub(r"\s*\([^)]*\)", "", str(s)).strip().lower()


def find_fasta(acc):
    for p in (f"{ALT}/{acc}.fna.gz", f"{ALT}/{acc}.genomic.fna.gz",
              f"{ALT}/{acc}.genomic.fna", f"{ALT}/{acc}.fna",
              f"{NCBI}/{acc}.genomic.fna.gz", f"{NCBI}/{acc}.genomic.fna",
              f"{NCBI}/{acc}.fna.gz", f"{NCBI}/{acc}.fna"):
        if os.path.exists(p):
            return p
    return ""


def write_core_windows(direction, outpath):
    wpath = os.path.join(ROWS, direction + ".win")
    if not os.path.exists(wpath):
        return None
    w = pd.read_csv(wpath, sep="\t", header=None, names=WCOLS)
    w["mm"] = w[["AT", "CG", "AG", "CT", "AC", "GT"]].sum(axis=1)
    w["dens"] = w.mm / np.maximum(1, w.aligned)
    good = w.aligned > 10000
    d0 = w.loc[good, "dens"].median()
    if not np.isfinite(d0) or d0 <= 0:
        core = np.zeros(len(w), dtype=bool)
        status = "no_baseline"
    else:
        core = w.dens <= 2.0 * d0
        status = "ok"
    cw = w.loc[core, ["seq", "start", "end"]]
    cw.to_csv(outpath, sep="\t", index=False, header=False)
    return dict(window_file=direction + ".win", n_windows=int(len(w)),
                n_core_windows=int(core.sum()), d0=float(d0) if np.isfinite(d0) else np.nan,
                legacy_core_aligned_sum=int(w.loc[core, "aligned"].sum()),
                legacy_core_mm_sum=int(w.loc[core, "mm"].sum()),
                core_window_status=status)


def build_crosswalk():
    gc89 = pd.read_csv(os.path.join(S2, "stage2_empirical_gc_89.tsv"), sep="\t")
    coredir = pd.read_csv(os.path.join(S2, "stage2_empirical_core_directions.tsv"), sep="\t")
    coreden = pd.read_csv(os.path.join(S2, "stage2_empirical_core_denominators.tsv"), sep="\t")
    per = pd.read_csv(os.path.join(S2, "stage2_empirical_denominator_per_species.tsv"), sep="\t")
    fig = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/figure_data_species.tsv"), sep="\t")
    man = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/alignment_manifest.tsv"), sep="\t")
    full = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/variant_classes/full.tsv"), sep="\t")
    fig_clean = set(fig.species.map(clean_name))
    gc_by_key = gc89.set_index("species_key")
    core_by_key = coreden.set_index("species_key")
    full_pair_by_set = {}
    for pid in full["pair_id"].astype(str).unique():
        parts = pid.split("__")
        if len(parts) == 2:
            full_pair_by_set[frozenset(parts)] = pid
    man_by_dir = {str(r.raw_direction): r for r in man.itertuples(index=False)} if "raw_direction" in man.columns else {}
    mask_pkg_rel = "analysis/biological_plateau_stage3/current_masks"
    def mask_path_for(mr, present):
        if not present:
            return ""
        base = os.path.basename(str(mr.current_mask_path))
        rel = mask_pkg_rel + "/" + base
        if os.path.exists(os.path.join(REPO, rel)):
            return rel
        return os.path.relpath(str(mr.current_mask_path), REPO) if str(mr.current_mask_path).startswith(REPO + os.sep) else str(mr.current_mask_path)
    def stable_provenance_path(p):
        # Deterministic relative provenance path independent of checkout root.
        s = str(p)
        marker = "/results/"
        if marker in s:
            return "results/" + s.split(marker, 1)[1]
        if s.startswith(REPO + os.sep):
            return s[len(REPO) + 1:]
        return os.path.basename(s)

    dir_rows = []
    for r in coredir.sort_values(["species_key", "window_file"]).itertuples(index=False):
        pair_id = str(r.pair_id)
        a, b = pair_id.split("_vs_")
        qfa, tfa = find_fasta(a), find_fasta(b)
        paf = os.path.join(PAIRS, pair_id + ".paf")
        win = os.path.join(ROWS, r.window_file)
        g = gc_by_key.loc[r.species_key]
        frozen_pair = str(g.gc_pair_id)
        frozen_set = set(frozen_pair.split("__"))
        is_frozen = ({a, b} == frozen_set)
        # assembly role from full.tsv if available
        fp = full[full.pair_id.astype(str).isin([frozen_pair, pair_id.replace("_vs_", "__")])]
        if len(fp):
            frow = fp.iloc[0]
            role = str(frow.direction)
        else:
            role = ""
        dir_rows.append(dict(
            species_key=str(r.species_key), species_label=str(g.species_label),
            direction=pair_id, assembly_pair_id=(frozen_pair if is_frozen else full_pair_by_set.get(frozenset([a, b]), pair_id.replace("_vs_", "__"))),
            query_assembly=a, target_assembly=b, query_fasta=qfa, target_fasta=tfa,
            query_fasta_present=bool(qfa), target_fasta_present=bool(tfa),
            paf_path=paf, paf_present=bool(os.path.exists(paf)),
            legacy_window_file=win, legacy_window_present=bool(os.path.exists(win)),
            legacy_core_aligned=r.aligned_core, legacy_core_mm=r.core_mm,
            legacy_pi_core=r.pi_core, legacy_f_core=r.f_core,
            is_frozen_gc_pair=bool(is_frozen), gc_direction_role=role,
            in_figure_data=bool(clean_name(g.species_label) in fig_clean),
            current_window_present=bool(man_by_dir[pair_id].current_window_present) if pair_id in man_by_dir else False,
            current_mask_present=(bool(man_by_dir[pair_id].current_mask_present) and os.path.exists(os.path.join(REPO, mask_path_for(man_by_dir[pair_id], True)))) if pair_id in man_by_dir else False,
            current_window_path=(stable_provenance_path(man_by_dir[pair_id].current_window_path) if pair_id in man_by_dir else ""),
            current_mask_path=(mask_path_for(man_by_dir[pair_id], bool(man_by_dir[pair_id].current_mask_present)) if pair_id in man_by_dir else ""),
            exact_paf_path=(str(man_by_dir[pair_id].exact_paf_path) if pair_id in man_by_dir else ""),
            exact_present=bool(man_by_dir[pair_id].exact_present) if pair_id in man_by_dir else False,
            exact_direction=(str(man_by_dir[pair_id].exact_direction) if pair_id in man_by_dir else ""),
        ))
    ddf = pd.DataFrame(dir_rows)

    # assemble exact frozen-pair direction status (including unavailable directions)
    frows = []
    for r in gc89.sort_values("species_key").itertuples(index=False):
        pairset = {str(r.gc_query_assembly), str(r.gc_target_assembly)}
        frozen_pair = str(r.gc_pair_id)
        sub = ddf[ddf.species_key == r.species_key]
        for a, b in [(r.gc_query_assembly, r.gc_target_assembly),
                     (r.gc_target_assembly, r.gc_query_assembly)]:
            pair_id = f"{a}_vs_{b}"
            paf = os.path.join(PAIRS, pair_id + ".paf")
            qfa, tfa = find_fasta(a), find_fasta(b)
            present = bool(os.path.exists(paf) and qfa and tfa)
            reason = "" if present else ("paf_missing" if not os.path.exists(paf) else "fasta_missing")
            # matching legacy window row if present
            lr = sub[sub.direction == pair_id]
            frows.append(dict(
                species_key=str(r.species_key), species_label=str(r.species_label),
                gc_pair_id=frozen_pair, direction=pair_id, query_assembly=a,
                target_assembly=b, query_fasta=qfa, target_fasta=tfa,
                paf_path=paf, paf_present=bool(os.path.exists(paf)),
                matched_source_available=present, unavailable_reason=reason,
                legacy_window_file=(str(lr.iloc[0].legacy_window_file) if len(lr) else ""),
                legacy_window_present=bool(len(lr) and lr.iloc[0].legacy_window_present),
                is_forward_query=(a == str(r.gc_query_assembly)),
                in_legacy_187=bool(len(lr)),
                in_figure_data=bool(clean_name(r.species_label) in fig_clean)))
    fdir = pd.DataFrame(frows)

    # species-level crosswalk
    sp_rows = []
    for r in gc89.sort_values("species_key").itertuples(index=False):
        sub = ddf[ddf.species_key == r.species_key]
        fsub = fdir[fdir.species_key == r.species_key]
        fig_match = clean_name(r.species_label) in fig_clean
        sp_rows.append(dict(
            species_key=str(r.species_key), species_label=str(r.species_label),
            clade_reported_primary=str(r.clade_reported_primary),
            census_nc=float(r.census_nc), log10_nc=float(r.log10_nc),
            gc_pair_id=str(r.gc_pair_id), gc_query_assembly=str(r.gc_query_assembly),
            gc_target_assembly=str(r.gc_target_assembly),
            genome_fasta_total_bases=int(r.genome_fasta_total_bases),
            genome_gc_over_all_fasta_bases=float(r.genome_gc_over_all_fasta_bases),
            gc_fasta_path=str(r.gc_fasta_path),
            in_analysis_dataset_514=bool(r.in_analysis_dataset_514),
            in_primary_463=bool(r.in_primary_463),
            in_figure_data_458=bool(r.in_figure_data_458),
            in_figure_data_clean=bool(fig_match),
            in_screened_192=bool(r.in_screened_192),
            n_frozen_pair_directions_total=int(len(fsub)),
            n_frozen_pair_directions_available=int(fsub.matched_source_available.sum()),
            missing_frozen_pair_directions=";".join(fsub.loc[~fsub.matched_source_available, "direction"].tolist()),
            n_legacy_window_directions=int(len(sub)),
            legacy_window_files=";".join(sub.legacy_window_file.tolist()),
            n_legacy_core_directions=int(len(sub)),
            legacy_core_aligned_min=int(core_by_key.loc[r.species_key, "core_aligned_min"]),
            legacy_core_aligned_max=int(core_by_key.loc[r.species_key, "core_aligned_max"]),
            legacy_pi_core_mean=float(core_by_key.loc[r.species_key, "pi_core_mean"]),
            legacy_f_core_mean=float(core_by_key.loc[r.species_key, "f_core_mean"]),
            n_extra_legacy_directions_same_species=int((~sub.is_frozen_gc_pair).sum()),
            matched_assay_status="pending",
        ))
    sdf = pd.DataFrame(sp_rows)
    return gc89, coredir, coreden, per, fig, man, full, ddf, fdir, sdf


def run_one(direction, qfa, tfa, paf, corefile):
    cmd = [BIN, paf, qfa, tfa, corefile, direction]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        return None, f"rc={res.returncode}:{res.stderr[-300:]}"
    lines = [x for x in res.stdout.splitlines() if x.strip()]
    if len(lines) < 2:
        return None, "no_output"
    hdr = lines[0].split("\t")
    vals = lines[1].split("\t")
    if len(vals) != len(hdr):
        return None, "output_width_mismatch"
    out = {}
    for k, v in zip(hdr, vals):
        if k == "direction":
            out[k] = v
        else:
            out[k] = int(v)
    return out, ""


def main():
    os.makedirs(WORK, exist_ok=True)
    gc89, coredir, coreden, per, fig, man, full, ddf, fdir, sdf = build_crosswalk()
    # write core window files and crosswalk
    core_meta = []
    for r in ddf.itertuples(index=False):
        cf = os.path.join(WORK, "core_" + r.direction + ".tsv")
        meta = write_core_windows(r.direction, cf)
        rdict = r._asdict(); rdict["core_windows_path"] = os.path.basename(cf)
        if meta:
            rdict.update(meta)
        else:
            rdict.update(dict(window_file="", n_windows=0, n_core_windows=0, d0=np.nan,
                              legacy_core_aligned_sum=0, legacy_core_mm_sum=0,
                              core_window_status="missing"))
        core_meta.append(rdict)
    dmeta = pd.DataFrame(core_meta)
    dmeta.to_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t",
                 index=False, float_format="%.12g")
    fdir.to_csv(os.path.join(S3, "stage3_crosswalk_frozen_pair_directions.tsv"), sep="\t",
                index=False, float_format="%.12g")

    # run C matched-site tool over available legacy directions
    tasks = []
    for r in dmeta.itertuples(index=False):
        if (r.paf_present and r.query_fasta_present and r.target_fasta_present and
                r.n_core_windows >= 0 and r.core_window_status in ("ok", "no_baseline")):
            tasks.append(r)
        else:
            print("SKIP no source", r.direction, flush=True)
    results = {}
    errors = {}
    print(f"matched-site C jobs: {len(tasks)} directions at {JOBS} workers", flush=True)
    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        futs = {ex.submit(run_one, r.direction, r.query_fasta, r.target_fasta,
                          r.paf_path, os.path.join(WORK, os.path.basename(r.core_windows_path))): r.direction for r in tasks}
        done = 0
        for fut in as_completed(futs):
            d = futs[fut]
            try:
                out, err = fut.result()
            except Exception as e:
                out, err = None, repr(e)
            if out is None:
                errors[d] = err
            else:
                results[d] = out
            done += 1
            if done % 10 == 0 or done == len(tasks):
                print(f"  matched-site jobs {done}/{len(tasks)}", flush=True)
    rows = []
    for r in dmeta.itertuples(index=False):
        row = r._asdict()
        res = results.get(r.direction)
        if res is None:
            row["matched_assay_status"] = "unavailable"
            row["matched_assay_error"] = errors.get(r.direction, "not_run")
        else:
            row.update(res)
            row["matched_assay_status"] = "ok"
            row["matched_assay_error"] = ""
        rows.append(row)
    md = pd.DataFrame(rows)
    md.to_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t",
              index=False, float_format="%.12g")
    print("directions written", len(md), "ok", int((md.matched_assay_status == "ok").sum()), flush=True)

    # aggregate matched stats to species using base-weighted sums over available directions
    num_cols = [c for c in ["raw_matched", "query_repeat_excluded", "target_repeat_excluded",
        "repeat_excluded", "unique_matched", "gap_query", "gap_target", "ambiguous",
        "callable", "query_gc", "target_gc", "mismatches", "gc_changing", "gc_conserving",
        "core_callable", "core_query_gc", "core_target_gc", "core_mismatches",
        "core_gc_changing", "core_gc_conserving"] if c in md.columns]
    srows = []
    # precompute exact-pair directional pi_snv range from frozen full pair rows
    frozen_full_keys = set(gc89.gc_pair_id)
    fm = full[full.pair_id.astype(str).isin(frozen_full_keys)].copy()
    pair_pi = fm.groupby("pair_id").pi_snv.agg(["mean", "min", "max"]).to_dict("index")
    for r in gc89.sort_values("species_key").itertuples(index=False):
        sub_all = md[(md.species_key == r.species_key) & (md.matched_assay_status == "ok")]
        sub = sub_all[sub_all.is_frozen_gc_pair.astype(bool)]
        base = dict(species_key=r.species_key, species_label=r.species_label,
                    clade_reported_primary=r.clade_reported_primary,
                    census_nc=float(r.census_nc), log10_nc=float(r.log10_nc),
                    gc_pair_id=r.gc_pair_id, gc_query_assembly=r.gc_query_assembly,
                    gc_target_assembly=r.gc_target_assembly,
                    genome_fasta_total_bases=int(r.genome_fasta_total_bases),
                    genome_gc_over_all_fasta_bases=float(r.genome_gc_over_all_fasta_bases),
                    in_figure_data=bool(clean_name(r.species_label) in set(fig.species.map(clean_name))),
                    n_matched_directions=int(len(sub)),
                    n_legacy_matched_directions=int(len(sub_all)),
                    n_extra_legacy_directions=int(len(sub_all) - len(sub)),
                    n_frozen_pair_directions_available=int(fdir[(fdir.species_key == r.species_key) & fdir.matched_source_available].shape[0]),
                    n_legacy_window_directions=int((dmeta.species_key == r.species_key).sum()))
        if len(sub) == 0:
            base.update(dict(matched_assay_status="unavailable",
                             unavailable_reason="no_frozen_pair_direction_with_paf_and_fasta"))
            srows.append(base); continue
        sums = {c: int(sub[c].sum()) for c in num_cols}
        sums_all = {c: int(sub_all[c].sum()) for c in num_cols}
        base.update(sums)
        base.update({"legacy_all187_" + c: sums_all[c] for c in num_cols})
        base["matched_assay_status"] = "ok"
        # frozen-pair primary estimates: base-weighted sums over frozen pair directions only
        for pref, call_col, qgc_col, tgc_col, mm_col, ch_col, co_col in [
            ("matched_all", "callable", "query_gc", "target_gc", "mismatches", "gc_changing", "gc_conserving"),
            ("matched_core", "core_callable", "core_query_gc", "core_target_gc", "core_mismatches", "core_gc_changing", "core_gc_conserving")]:
            den = sums[call_col]
            base[pref + "_callable"] = den
            base[pref + "_query_gc_frac"] = sums[qgc_col] / den if den else np.nan
            base[pref + "_target_gc_frac"] = sums[tgc_col] / den if den else np.nan
            base[pref + "_gc_frac"] = (sums[qgc_col] + sums[tgc_col]) / (2.0 * den) if den else np.nan
            base[pref + "_target_minus_query_gc"] = (sums[tgc_col] - sums[qgc_col]) / den if den else np.nan
            base[pref + "_pi"] = sums[mm_col] / den if den else np.nan
            base[pref + "_pi_gc_changing"] = sums[ch_col] / den if den else np.nan
            base[pref + "_pi_gc_conserving"] = sums[co_col] / den if den else np.nan
            base[pref + "_gc_changing_share"] = sums[ch_col] / sums[mm_col] if sums[mm_col] else np.nan
            # legacy all187 pooled sensitivity columns
            dena = sums_all[call_col]
            base["legacy_all187_" + pref + "_gc_frac"] = ((sums_all[qgc_col] + sums_all[tgc_col]) / (2.0 * dena)) if dena else np.nan
            base["legacy_all187_" + pref + "_pi"] = (sums_all[mm_col] / dena) if dena else np.nan
            base["legacy_all187_" + pref + "_callable"] = dena
        # primary forward direction (query = frozen GC assembly) among frozen pair directions
        fwd = sub[sub.query_assembly == r.gc_query_assembly]
        if len(fwd):
            fr = fwd.iloc[0]
            base["matched_primary_assembly_gc"] = fr.query_gc / fr.callable if fr.callable else np.nan
            base["matched_primary_assembly_callable"] = int(fr.callable)
        else:
            base["matched_primary_assembly_gc"] = np.nan
            base["matched_primary_assembly_callable"] = 0
        base["matched_gc_minus_genome_gc"] = base["matched_all_gc_frac"] - float(r.genome_gc_over_all_fasta_bases)
        base["matched_primary_gc_minus_genome_gc"] = base["matched_primary_assembly_gc"] - float(r.genome_gc_over_all_fasta_bases)
        # legacy benchmark / exact-pair comparisons
        cden = coreden[coreden.species_key == r.species_key].iloc[0]
        leg_aln_frozen = int(sub["legacy_core_aligned"].sum()) if "legacy_core_aligned" in sub.columns else 0
        leg_mm_frozen = int(sub["legacy_core_mm"].sum()) if "legacy_core_mm" in sub.columns else 0
        leg_aln_all = int(sub_all["legacy_core_aligned"].sum()) if "legacy_core_aligned" in sub_all.columns else 0
        leg_mm_all = int(sub_all["legacy_core_mm"].sum()) if "legacy_core_mm" in sub_all.columns else 0
        base["legacy_core_aligned_frozen"] = leg_aln_frozen
        base["legacy_core_mm_frozen"] = leg_mm_frozen
        base["legacy_core_aligned_all187"] = leg_aln_all
        base["legacy_core_mm_all187"] = leg_mm_all
        # Original Stage 2/figure-data benchmark: unweighted mean of directional legacy pi_core.
        base["legacy_benchmark_pi_core"] = float(cden.pi_core_mean)
        base["legacy_benchmark_pi_core_original"] = float(cden.pi_core_mean)
        base["legacy_benchmark_pi_core_frozen_weighted"] = (leg_mm_frozen / leg_aln_frozen) if leg_aln_frozen else np.nan
        base["legacy_benchmark_pi_core_all187_weighted"] = (leg_mm_all / leg_aln_all) if leg_aln_all else np.nan
        base["legacy_benchmark_pi_core_frozen"] = base["legacy_benchmark_pi_core_frozen_weighted"]
        base["legacy_benchmark_pi_core_all187"] = base["legacy_benchmark_pi_core_all187_weighted"]
        base["matched_core_minus_legacy_pi_core"] = base["matched_core_pi"] - base["legacy_benchmark_pi_core_original"]
        base["matched_core_over_legacy_pi_core"] = base["matched_core_pi"] / base["legacy_benchmark_pi_core_original"] if base["legacy_benchmark_pi_core_original"] else np.nan
        base["matched_core_over_legacy_pi_core_frozen_weighted"] = base["matched_core_pi"] / base["legacy_benchmark_pi_core_frozen_weighted"] if base["legacy_benchmark_pi_core_frozen_weighted"] else np.nan
        base["matched_core_over_legacy_pi_core_all187_weighted"] = base["matched_core_pi"] / base["legacy_benchmark_pi_core_all187_weighted"] if base["legacy_benchmark_pi_core_all187_weighted"] else np.nan
        pp = pair_pi.get(str(r.gc_pair_id))
        if pp:
            base["exact_pair_pi_snv_mean"] = float(pp["mean"]); base["exact_pair_pi_snv_min"] = float(pp["min"]); base["exact_pair_pi_snv_max"] = float(pp["max"])
            base["legacy_pi_core_over_exact_pair_mean"] = base["legacy_benchmark_pi_core_original"] / float(pp["mean"]) if pp["mean"] else np.nan
            base["legacy_frozen_weighted_over_exact_pair_mean"] = base["legacy_benchmark_pi_core_frozen_weighted"] / float(pp["mean"]) if pp["mean"] else np.nan
            base["legacy_all187_weighted_over_exact_pair_mean"] = base["legacy_benchmark_pi_core_all187_weighted"] / float(pp["mean"]) if pp["mean"] else np.nan
            base["matched_core_over_exact_pair_mean"] = base["matched_core_pi"] / float(pp["mean"]) if pp["mean"] else np.nan
        else:
            base["exact_pair_pi_snv_mean"] = np.nan; base["exact_pair_pi_snv_min"] = np.nan; base["exact_pair_pi_snv_max"] = np.nan
            base["legacy_pi_core_over_exact_pair_mean"] = np.nan; base["matched_core_over_exact_pair_mean"] = np.nan
        base["legacy_core_over_denominator"] = int(cden.core_aligned_mean)
        srows.append(base)
    ms = pd.DataFrame(srows)
    ms.to_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t", index=False, float_format="%.12g")

    # final species crosswalk with status and matched availability
    sc = sdf.copy()
    mstat = ms.set_index("species_key")["matched_assay_status"].to_dict()
    sc["matched_assay_status"] = sc.species_key.map(lambda k: mstat.get(k, "unavailable"))
    sc["figure_data_89_check"] = sc.in_figure_data_clean
    sc.to_csv(os.path.join(S3, "stage3_crosswalk_species.tsv"), sep="\t", index=False, float_format="%.12g")

    # summary counts
    summary = dict(
        species_total=int(len(gc89)),
        species_figure_data=int(sc.in_figure_data_clean.sum()),
        species_primary_463=int(sc.in_primary_463.sum()),
        species_screened_192=int(sc.in_screened_192.sum()),
        legacy_window_directions_total=int(len(dmeta)),
        legacy_window_directions_available=int(len(tasks)),
        legacy_window_directions_ok=int((md.matched_assay_status == "ok").sum()),
        frozen_pair_directions_total=int(len(fdir)),
        frozen_pair_directions_available=int(fdir.matched_source_available.sum()),
        frozen_pair_missing=[dict(species_key=x.species_key, direction=x.direction, reason=x.unavailable_reason)
                             for x in fdir[~fdir.matched_source_available].itertuples(index=False)],
        matched_species_ok=int((ms.matched_assay_status == "ok").sum()),
        matched_species_unavailable=[str(k) for k in ms.loc[ms.matched_assay_status != "ok", "species_key"]],
        names_ok=int((md.get("paf_records", pd.Series(dtype=int)) > 0).sum()),
        n_frozen_pair_directions_matched=int(md.loc[(md.matched_assay_status == "ok") & md.is_frozen_gc_pair.astype(bool)].shape[0]),
        n_legacy_directions_matched=int(md.loc[md.matched_assay_status == "ok"].shape[0]),
        total_callable_matched_bases=int(ms.loc[ms.matched_assay_status == "ok", "callable"].sum()),
        total_unique_matched_bases=int(ms.loc[ms.matched_assay_status == "ok", "unique_matched"].sum()),
        total_raw_matched_bases=int(ms.loc[ms.matched_assay_status == "ok", "raw_matched"].sum()),
        total_repeat_excluded=int(ms.loc[ms.matched_assay_status == "ok", "repeat_excluded"].sum()),
        total_gap_query=int(ms.loc[ms.matched_assay_status == "ok", "gap_query"].sum()),
        total_gap_target=int(ms.loc[ms.matched_assay_status == "ok", "gap_target"].sum()),
        total_ambiguous=int(ms.loc[ms.matched_assay_status == "ok", "ambiguous"].sum()),
        total_core_callable=int(ms.loc[ms.matched_assay_status == "ok", "core_callable"].sum()),
        total_core_mismatches=int(ms.loc[ms.matched_assay_status == "ok", "core_mismatches"].sum()),
        legacy_all187_total_callable=int(md.loc[md.matched_assay_status == "ok", "callable"].sum()),
        legacy_all187_total_unique=int(md.loc[md.matched_assay_status == "ok", "unique_matched"].sum()),
        legacy_all187_total_raw=int(md.loc[md.matched_assay_status == "ok", "raw_matched"].sum()),
        legacy_all187_total_repeat_excluded=int(md.loc[md.matched_assay_status == "ok", "repeat_excluded"].sum()),
        legacy_all187_total_gap_query=int(md.loc[md.matched_assay_status == "ok", "gap_query"].sum()),
        legacy_all187_total_gap_target=int(md.loc[md.matched_assay_status == "ok", "gap_target"].sum()),
        legacy_all187_total_core_callable=int(md.loc[md.matched_assay_status == "ok", "core_callable"].sum()),
        legacy_all187_total_core_mismatches=int(md.loc[md.matched_assay_status == "ok", "core_mismatches"].sum()),
        matched_gc_range=[float(ms.loc[ms.matched_assay_status == "ok", "matched_all_gc_frac"].min()),
                          float(ms.loc[ms.matched_assay_status == "ok", "matched_all_gc_frac"].max())],
        matched_core_gc_range=[float(ms.loc[ms.matched_assay_status == "ok", "matched_core_gc_frac"].min()),
                               float(ms.loc[ms.matched_assay_status == "ok", "matched_core_gc_frac"].max())],
        matched_primary_gc_range=[float(ms.loc[ms.matched_assay_status == "ok", "matched_primary_assembly_gc"].min()),
                                  float(ms.loc[ms.matched_assay_status == "ok", "matched_primary_assembly_gc"].max())],
        matched_primary_median_gc=float(ms.loc[ms.matched_assay_status == "ok", "matched_primary_assembly_gc"].median()),
        matched_all_gc_range_direction=[float(md.loc[(md.matched_assay_status == "ok") & md.is_frozen_gc_pair.astype(bool), "query_gc"].div(md.loc[(md.matched_assay_status == "ok") & md.is_frozen_gc_pair.astype(bool), "callable"]).min()),
                                        float(md.loc[(md.matched_assay_status == "ok") & md.is_frozen_gc_pair.astype(bool), "query_gc"].div(md.loc[(md.matched_assay_status == "ok") & md.is_frozen_gc_pair.astype(bool), "callable"]).max())],
        matched_pi_range=[float(ms.loc[ms.matched_assay_status == "ok", "matched_all_pi"].min()),
                          float(ms.loc[ms.matched_assay_status == "ok", "matched_all_pi"].max())],
        matched_core_pi_range=[float(ms.loc[ms.matched_assay_status == "ok", "matched_core_pi"].min()),
                               float(ms.loc[ms.matched_assay_status == "ok", "matched_core_pi"].max())],
        canis_lupus_baileyi=ms[ms.species_key == "canis_lupus_baileyi"].iloc[0].to_dict() if (ms.species_key == "canis_lupus_baileyi").any() else {},
        aegotheles_albertisi=ms[ms.species_key == "aegotheles_albertisi"].iloc[0].to_dict() if (ms.species_key == "aegotheles_albertisi").any() else {},
    )
    json.dump(summary, open(os.path.join(S3, "stage3_matched_summary.json"), "w"), indent=2, default=lambda x: None)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("canis_lupus_baileyi", "aegotheles_albertisi")}, indent=2)[:2500], flush=True)


if __name__ == "__main__":
    main()
