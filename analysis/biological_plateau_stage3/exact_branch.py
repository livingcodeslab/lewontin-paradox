#!/usr/bin/env python3
"""Exact one-to-one branch matched-site assay and SweepGA-shared coordinates.

Uses manifest raw_direction mapping (not the exact_direction label) to recover
current masks (185/187) and exact 1:1 PAFs (185/187), runs the same C assay on
exact PAFs with current masks, extracts alignment records shared identically
(query/target coordinates, strand and CIGAR) between exact and SweepGA PAFs,
and runs the assay on those shared coordinates with the legacy core mask.
Species primary aggregates use frozen-pair directions only (base-weighted).
"""
from __future__ import annotations
import os, sys, json, gzip, subprocess, time
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = HERE
BIN = os.path.join(REPO, "analysis", "bin", "matched_site_stats")
WORK = os.environ.get("S3_WORK", "/tmp/bioplat_stage3_work")
JOBS = int(os.environ.get("S3_WORKERS", "64"))


def clean_name(s):
    import re
    return re.sub(r"\s*\([^)]*\)", "", str(s)).strip().lower()


def paf_key(line):
    a = line.rstrip("\n").split("\t")
    if len(a) < 12:
        return None
    cg = ""
    for x in a[12:]:
        if x.startswith("cg:Z:"):
            cg = x[5:]
            break
    return (a[0], a[2], a[3], a[4], a[5], a[7], a[8], cg)


def extract_shared(task):
    direction, exact_path, sweep_path, out_path = task
    if not (exact_path and sweep_path and os.path.exists(exact_path) and os.path.exists(sweep_path)):
        return dict(direction=direction, status="exact_or_sweepga_paf_missing",
                    exact_records=0, sweepga_records=0, shared_records=0, shared_path="")
    exact_keys = set()
    n_exact = 0
    with gzip.open(exact_path, "rt") as fh:
        for line in fh:
            if not line.strip():
                continue
            n_exact += 1
            k = paf_key(line)
            if k is not None:
                exact_keys.add(k)
    n_sweep = 0; n_shared = 0
    used_out = ""
    with open(sweep_path, "r") as fi, open(out_path, "w") as fo:
        for line in fi:
            if not line.strip():
                continue
            n_sweep += 1
            k = paf_key(line)
            if k is not None and k in exact_keys:
                n_shared += 1
                fo.write(line)
    if n_shared > 0:
        used_out = os.path.basename(out_path)
    else:
        try:
            os.remove(out_path)
        except OSError:
            pass
    return dict(direction=direction,
                status=("recoverable_shared_coordinates" if n_shared > 0 else "no_shared_coordinate_records"),
                exact_records=int(n_exact), sweepga_records=int(n_sweep),
                shared_records=int(n_shared),
                shared_fraction_of_exact=(n_shared / n_exact if n_exact else np.nan),
                shared_fraction_of_sweepga=(n_shared / n_sweep if n_sweep else np.nan),
                shared_path=used_out)


def make_exact_core(mask_path, outpath):
    mask = pd.read_csv(mask_path, sep="\t", header=None,
                       names=["seq", "start", "end", "flag"])
    mask["flag"] = pd.to_numeric(mask["flag"], errors="coerce")
    core = mask[mask.flag == 1][["seq", "start", "end"]].sort_values(["seq", "start"])
    core.to_csv(outpath, sep="\t", index=False, header=False)
    return len(core)


def read_core_windows(path, has_flag):
    rows = []
    if has_flag:
        d = pd.read_csv(path, sep="\t", header=None, names=["seq", "start", "end", "flag"])
        d["flag"] = pd.to_numeric(d["flag"], errors="coerce")
        d = d[d.flag == 1][["seq", "start", "end"]]
    else:
        d = pd.read_csv(path, sep="\t", header=None, names=["seq", "start", "end"])
    for r in d.itertuples(index=False):
        seq = str(r.seq).rsplit("#", 1)[-1]
        a = int(r.start); b = int(r.end)
        if b > a:
            rows.append((seq, a, b))
    return rows


def merge_intervals(iv):
    iv = sorted(iv)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1]:
            if b > out[-1][1]:
                out[-1] = (out[-1][0], b)
        else:
            out.append((a, b))
    return out


def intersect_intervals(a, b):
    out = []; i = j = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0]); e = min(a[i][1], b[j][1])
        if e > s:
            out.append((s, e))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def make_intersection_mask(current_mask_path, legacy_core_path, outpath):
    """Intersect current exact-branch core mask with legacy SweepGA core mask (target coordinates)."""
    cur = {}; leg = {}
    for seq, a, b in read_core_windows(current_mask_path, True):
        cur.setdefault(seq, []).append((a, b))
    for seq, a, b in read_core_windows(legacy_core_path, False):
        leg.setdefault(seq, []).append((a, b))
    out = []
    for seq in sorted(set(cur) & set(leg)):
        for a, b in intersect_intervals(merge_intervals(cur[seq]), merge_intervals(leg[seq])):
            out.append((seq, a, b))
    with open(outpath, "w") as fh:
        for seq, a, b in out:
            fh.write(f"{seq}\t{a}\t{b}\n")
    return len(out), sum(b - a for _, a, b in out)


def run_c(direction, paf, qfa, tfa, core, tag, repeat1="-", repeat2="-"):
    cmd = [BIN, paf, qfa, tfa, core, direction, str(repeat1), str(repeat2)]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        return tag, None, f"rc={res.returncode}:{res.stderr[-300:]}"
    lines = [x for x in res.stdout.splitlines() if x.strip()]
    if len(lines) < 2:
        return tag, None, "no_output"
    hdr = lines[0].split("\t"); vals = lines[1].split("\t")
    if len(vals) != len(hdr):
        return tag, None, "width_mismatch"
    out = {}
    for k, v in zip(hdr, vals):
        out[k] = v if k == "direction" else int(v)
    return tag, out, ""


def main():
    os.makedirs(WORK, exist_ok=True)
    ddf = pd.read_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t")
    frozen_gc = pd.read_csv(os.path.join(S2, "stage2_empirical_gc_89.tsv"), sep="\t")
    fig = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/figure_data_species.tsv"), sep="\t")
    fig_clean = set(fig.species.map(clean_name))
    # prepare exact core masks and shared-extraction tasks
    shared_tasks = []
    for r in ddf.itertuples(index=False):
        direction = str(r.direction)
        shared_out = os.path.join(WORK, "shared_" + direction + ".paf")
        exact_path = str(r.exact_paf_path) if "exact_paf_path" in ddf.columns and pd.notna(r.exact_paf_path) else ""
        sweep_path = str(r.paf_path)
        shared_tasks.append((direction, exact_path, sweep_path, shared_out))
    t0 = time.time()
    shared_rows = []
    print(f"shared-record extraction for {len(shared_tasks)} directions", flush=True)
    # process-level concurrency; cap workers to limit key-set memory
    n_proc = min(16, max(1, JOBS))
    with ProcessPoolExecutor(max_workers=n_proc) as ex:
        futs = [ex.submit(extract_shared, t) for t in shared_tasks]
        for fut in as_completed(futs):
            shared_rows.append(fut.result())
    shared_df = pd.DataFrame(shared_rows).sort_values("direction").reset_index(drop=True)
    shared_df.to_csv(os.path.join(S3, "stage3_shared_record_summary.tsv"), sep="\t",
                     index=False, float_format="%.12g")
    smap = {str(r.direction): r for r in shared_df.itertuples(index=False)}
    print("shared extraction done", round(time.time()-t0, 1), "s; shared dirs",
          int((shared_df.shared_records > 0).sum()), "total shared",
          int(shared_df.shared_records.sum()), flush=True)

    # prepare exact masks and collect C tasks
    exact_meta = []
    c_tasks = []  # (tag, direction, paf, qfa, tfa, core)
    for r in ddf.itertuples(index=False):
        direction = str(r.direction)
        exact_present = bool(r.exact_present) if "exact_present" in ddf.columns else False
        mask_present = bool(r.current_mask_present) if "current_mask_present" in ddf.columns else False
        row = r._asdict()
        row["shared_records"] = int(smap[direction].shared_records) if direction in smap else 0
        row["shared_fraction_of_exact"] = float(smap[direction].shared_fraction_of_exact) if direction in smap else np.nan
        row["shared_fraction_of_sweepga"] = float(smap[direction].shared_fraction_of_sweepga) if direction in smap else np.nan
        row["shared_extraction_status"] = str(smap[direction].status) if direction in smap else "missing"
        if exact_present and mask_present:
            exact_core = os.path.join(WORK, "exactcore_" + direction + ".tsv")
            mask_path = str(r.current_mask_path)
            if mask_path and not os.path.isabs(mask_path):
                mask_path = os.path.join(REPO, mask_path)
            nc = make_exact_core(mask_path, exact_core)
            row["exact_core_windows"] = int(nc)
            row["exact_core_windows_path"] = os.path.basename(exact_core)
            # intersection of exact current core mask with legacy core mask
            intersect_core = os.path.join(WORK, "intersectcore_" + direction + ".tsv")
            legacy_core_path = os.path.join(WORK, os.path.basename(str(r.core_windows_path)))
            ni, nbi = make_intersection_mask(mask_path, legacy_core_path, intersect_core)
            row["intersect_core_windows"] = int(ni)
            row["intersect_core_bases"] = int(nbi)
            row["intersect_core_windows_path"] = os.path.basename(intersect_core)
            # exact branch: repeats evaluated on full exact PAF (same file)
            c_tasks.append(("exact", direction, str(r.exact_paf_path), str(r.query_fasta),
                            str(r.target_fasta), exact_core, "-", "-"))
            if row["shared_records"] > 0:
                # both core masks intersection for shared-identical records;
                # uniqueness evaluated against COMPLETE SweepGA alignment.
                c_tasks.append(("shared", direction, os.path.join(WORK, smap[direction].shared_path),
                                str(r.query_fasta), str(r.target_fasta), intersect_core,
                                str(r.paf_path), "-"))
            row["exact_assay_status"] = "queued"
        else:
            row["exact_core_windows"] = 0
            row["exact_core_windows_path"] = ""
            row["intersect_core_windows"] = 0
            row["intersect_core_bases"] = 0
            row["intersect_core_windows_path"] = ""
            row["exact_assay_status"] = ("exact_source_unavailable" if not exact_present else "current_mask_unavailable")
        exact_meta.append(row)
    print(f"exact/shared C jobs: {len(c_tasks)}", flush=True)
    exact_results = {}; shared_results = {}; errors = {}
    def run_wrap(tag, direction, paf, qfa, tfa, core, repeat1="-", repeat2="-"):
        t, out, err = run_c(direction, paf, qfa, tfa, core, tag, repeat1, repeat2)
        return tag, direction, out, err
    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        futs = [ex.submit(run_wrap, *t) for t in c_tasks]
        done = 0
        for fut in as_completed(futs):
            tag, direction, out, err = fut.result()
            if out is None:
                errors[(tag, direction)] = err
            elif tag == "exact":
                exact_results[direction] = out
            else:
                shared_results[direction] = out
            done += 1
            if done % 20 == 0 or done == len(c_tasks):
                print(f"  exact/shared C jobs {done}/{len(c_tasks)}", flush=True)
    exact_rows = []; shared_rows_c = []
    for row in exact_meta:
        d = str(row["direction"])
        row = dict(row)
        if d in exact_results:
            row.update(exact_results[d])
            row["exact_assay_status"] = "ok"
            row["exact_assay_error"] = ""
        else:
            err = errors.get(("exact", d), str(row.get("exact_assay_status", "")))
            if not (bool(row.get("exact_present", False)) and bool(row.get("current_mask_present", False))):
                row["exact_assay_status"] = "exact_source_or_mask_unavailable"
            else:
                row["exact_assay_status"] = "failed"
            row["exact_assay_error"] = err
        exact_rows.append(row)
        if d in shared_results:
            srow = dict(row)
            # overwrite matched count fields with shared subset stats
            for k, v in shared_results[d].items():
                if k != "direction":
                    srow[k] = v
            srow["shared_assay_status"] = "ok"
            shared_rows_c.append(srow)
    ed = pd.DataFrame(exact_rows)
    ed.to_csv(os.path.join(S3, "stage3_exact_matched_directions.tsv"), sep="\t",
              index=False, float_format="%.12g")
    sd = pd.DataFrame(shared_rows_c)
    sd.to_csv(os.path.join(S3, "stage3_shared_matched_directions.tsv"), sep="\t",
              index=False, float_format="%.12g") if len(sd) else pd.DataFrame().to_csv(
                  os.path.join(S3, "stage3_shared_matched_directions.tsv"), sep="\t", index=False)

    # species aggregation on frozen-pair directions only
    num_cols = ["raw_matched", "query_repeat_excluded", "target_repeat_excluded",
        "repeat_excluded", "unique_matched", "gap_query", "gap_target", "ambiguous",
        "callable", "query_gc", "target_gc", "mismatches", "gc_changing", "gc_conserving",
        "core_callable", "core_query_gc", "core_target_gc", "core_mismatches",
        "core_gc_changing", "core_gc_conserving", "cigar_eq_columns", "cigar_x_columns",
        "masked_x20_columns", "masked_x20_runs"]
    def aggregate_dir_table(df, status_col, tag):
        out_rows = []
        for r in frozen_gc.sort_values("species_key").itertuples(index=False):
            sub_all = df[(df.species_key == r.species_key) & (df[status_col] == "ok")] if len(df) else pd.DataFrame()
            sub = sub_all[sub_all.is_frozen_gc_pair.astype(bool)] if len(sub_all) else pd.DataFrame()
            base = dict(species_key=r.species_key, species_label=r.species_label,
                clade_reported_primary=r.clade_reported_primary,
                census_nc=float(r.census_nc), log10_nc=float(r.log10_nc),
                gc_pair_id=r.gc_pair_id, gc_query_assembly=r.gc_query_assembly,
                gc_target_assembly=r.gc_target_assembly,
                genome_fasta_total_bases=int(r.genome_fasta_total_bases),
                genome_gc_over_all_fasta_bases=float(r.genome_gc_over_all_fasta_bases),
                in_figure_data=bool(clean_name(r.species_label) in fig_clean),
                n_directions=int(len(sub)), n_legacy_directions=int(len(sub_all)),
                n_shared_records_total=int(sub.shared_records.sum()) if len(sub) and "shared_records" in sub.columns else 0)
            if len(sub) == 0:
                base[f"{tag}_status"] = "unavailable"
                out_rows.append(base); continue
            sums = {c: int(sub[c].sum()) for c in num_cols}
            base.update({tag + "_" + c: sums[c] for c in num_cols})
            base[tag + "_repeat_excluded_total"] = int(sub["repeat_excluded"].sum()) if "repeat_excluded" in sub.columns else 0
            base[tag + "_unique_matched_total"] = int(sub["unique_matched"].sum()) if "unique_matched" in sub.columns else 0
            base[f"{tag}_status"] = "ok"
            for pref, call_col, qgc_col, tgc_col, mm_col, ch_col, co_col in [
                ("all", "callable", "query_gc", "target_gc", "mismatches", "gc_changing", "gc_conserving"),
                ("core", "core_callable", "core_query_gc", "core_target_gc", "core_mismatches", "core_gc_changing", "core_gc_conserving")]:
                den = sums[call_col]
                base[f"{tag}_{pref}_callable"] = den
                base[f"{tag}_{pref}_gc_frac"] = (sums[qgc_col] + sums[tgc_col]) / (2.0 * den) if den else np.nan
                base[f"{tag}_{pref}_query_gc_frac"] = sums[qgc_col] / den if den else np.nan
                base[f"{tag}_{pref}_target_gc_frac"] = sums[tgc_col] / den if den else np.nan
                base[f"{tag}_{pref}_pi"] = sums[mm_col] / den if den else np.nan
                base[f"{tag}_{pref}_pi_gc_changing"] = sums[ch_col] / den if den else np.nan
                base[f"{tag}_{pref}_pi_gc_conserving"] = sums[co_col] / den if den else np.nan
            fwd = sub[sub.query_assembly == r.gc_query_assembly] if "query_assembly" in sub.columns else sub.iloc[0:0]
            base[f"{tag}_primary_assembly_gc"] = (float(fwd.iloc[0].query_gc) / float(fwd.iloc[0].callable)) if len(fwd) and fwd.iloc[0].callable else np.nan
            base[f"{tag}_primary_assembly_callable"] = int(fwd.iloc[0].callable) if len(fwd) else 0
            out_rows.append(base)
        return pd.DataFrame(out_rows)
    ex_species = aggregate_dir_table(ed, "exact_assay_status", "exact")
    ex_species.to_csv(os.path.join(S3, "stage3_exact_matched_species.tsv"), sep="\t", index=False, float_format="%.12g")
    sh_species = aggregate_dir_table(sd, "shared_assay_status", "shared") if len(sd) else aggregate_dir_table(pd.DataFrame(), "shared_assay_status", "shared")
    sh_species.to_csv(os.path.join(S3, "stage3_shared_matched_species.tsv"), sep="\t", index=False, float_format="%.12g")
    exact_meta_df = ed
    exact_meta_df.to_csv(os.path.join(S3, "stage3_cross_branch_crosswalk.tsv"), sep="\t",
                         index=False, float_format="%.12g")
    summary = dict(
        legacy_directions_total=int(len(ddf)),
        exact_paf_present=int(ddf.exact_present.astype(bool).sum()) if "exact_present" in ddf.columns else 0,
        current_mask_present=int(ddf.current_mask_present.astype(bool).sum()) if "current_mask_present" in ddf.columns else 0,
        exact_assay_ok=int((ed.exact_assay_status == "ok").sum()),
        exact_assay_failed=int((ed.exact_assay_status == "failed").sum()),
        exact_source_or_mask_unavailable=int((ed.exact_assay_status == "exact_source_or_mask_unavailable").sum()),
        directions_with_shared_records=int((shared_df.shared_records > 0).sum()),
        directions_without_shared_records=int((shared_df.shared_records == 0).sum()),
        total_shared_records=int(shared_df.shared_records.sum()),
        shared_assay_ok=int((sd.shared_assay_status == "ok").sum()) if len(sd) else 0,
        exact_species_ok=int((ex_species.exact_status == "ok").sum()),
        shared_species_ok=int((sh_species.shared_status == "ok").sum()),
        aegotheles_forward_exact_records=int(shared_df.loc[shared_df.direction == "GCA_039906465.1_vs_GCA_039906565.1", "exact_records"].iloc[0]) if (shared_df.direction == "GCA_039906465.1_vs_GCA_039906565.1").any() else None,
        aegotheles_forward_shared_records=int(shared_df.loc[shared_df.direction == "GCA_039906465.1_vs_GCA_039906565.1", "shared_records"].iloc[0]) if (shared_df.direction == "GCA_039906465.1_vs_GCA_039906565.1").any() else None,
        tursiops_frozen_exact_core_pi=(float(ex_species.loc[ex_species.species_key == "tursiops_truncatus", "exact_core_pi"].iloc[0]) if (ex_species.species_key == "tursiops_truncatus").any() and np.isfinite(ex_species.loc[ex_species.species_key == "tursiops_truncatus", "exact_core_pi"].iloc[0]) else None),
        tursiops_frozen_exact_all_pi=(float(ex_species.loc[ex_species.species_key == "tursiops_truncatus", "exact_all_pi"].iloc[0]) if (ex_species.species_key == "tursiops_truncatus").any() else None),
        tursiops_frozen_shared_core_pi=(float(sh_species.loc[sh_species.species_key == "tursiops_truncatus", "shared_core_pi"].iloc[0]) if (sh_species.species_key == "tursiops_truncatus").any() and np.isfinite(sh_species.loc[sh_species.species_key == "tursiops_truncatus", "shared_core_pi"].iloc[0]) else None),
        tursiops_frozen_shared_all_pi=(float(sh_species.loc[sh_species.species_key == "tursiops_truncatus", "shared_all_pi"].iloc[0]) if (sh_species.species_key == "tursiops_truncatus").any() and np.isfinite(sh_species.loc[sh_species.species_key == "tursiops_truncatus", "shared_all_pi"].iloc[0]) else None),
        directions_with_all_core_callable_zero=int((ed.core_callable == 0).sum()),
        directions_with_exact_core_windows_zero=int((ed.exact_core_windows == 0).sum()),
        shared_total_callable=int(sd["callable"].sum()) if len(sd) else 0,
        shared_total_repeat_excluded=int(sd["repeat_excluded"].sum()) if len(sd) else 0,
        shared_total_mismatches=int(sd["mismatches"].sum()) if len(sd) else 0,
        shared_directions_with_repeat_exclusion=int((sd["repeat_excluded"] > 0).sum()) if len(sd) else 0,
        aegotheles_forward_shared_repeat_excluded=(int(sd.loc[sd.direction == "GCA_039906465.1_vs_GCA_039906565.1", "repeat_excluded"].iloc[0]) if len(sd) and (sd.direction == "GCA_039906465.1_vs_GCA_039906565.1").any() else None),
        aegotheles_forward_shared_callable=(int(sd.loc[sd.direction == "GCA_039906465.1_vs_GCA_039906565.1", "callable"].iloc[0]) if len(sd) and (sd.direction == "GCA_039906465.1_vs_GCA_039906565.1").any() else None),
        aegotheles_forward_shared_mismatches=(int(sd.loc[sd.direction == "GCA_039906465.1_vs_GCA_039906565.1", "mismatches"].iloc[0]) if len(sd) and (sd.direction == "GCA_039906465.1_vs_GCA_039906565.1").any() else None),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_exact_summary.json"), "w"), indent=2, default=lambda x: None)
    print(json.dumps(summary, indent=2)[:3500], flush=True)


if __name__ == "__main__":
    main()
