#!/usr/bin/env python3
"""Residual exact-core composition and overlap bounds after recovery.

Partitions exact-branch callable core bases into:
  recovered shared-identical + coordinate-only columns under BOTH core masks;
  residual exact-core columns that have coordinate matches but lie outside the
  joint core mask (measured under the exact core mask only);
  remaining unmatched residual exact-core columns, with overlap-based bounds
  and direct subtracted aggregate measurements.
"""
from __future__ import annotations
import os, json, subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S3 = HERE
BIN = os.path.join(REPO, "analysis", "bin", "matched_site_stats")
WORK = os.environ.get("S3_WORK", "/tmp/bioplat_stage3_work")
JOBS = int(os.environ.get("S3_WORKERS", "64"))


def parse_c_out(text):
    lines = [x for x in text.splitlines() if x.strip()]
    hdr = lines[0].split("\t"); vals = lines[1].split("\t")
    return {k: (v if k == "direction" else int(v)) for k, v in zip(hdr, vals)}


def run_target(t):
    direction = t["direction"]
    if not t["available"]:
        return dict(direction=direction, species_key=t["species_key"],
                    shared_exactmask_core_callable=0, shared_exactmask_core_query_gc=0,
                    shared_exactmask_core_target_gc=0, shared_exactmask_core_mismatches=0,
                    coord_exactmask_core_callable=0, coord_exactmask_core_query_gc=0,
                    coord_exactmask_core_target_gc=0, coord_exactmask_core_mismatches=0)
    qfa, tfa = t["qfa"], t["tfa"]
    exactcore = os.path.join(WORK, t["exactcore"])
    out = dict(direction=direction, species_key=t["species_key"],
               shared_exactmask_core_callable=0, shared_exactmask_core_query_gc=0,
               shared_exactmask_core_target_gc=0, shared_exactmask_core_mismatches=0,
               coord_exactmask_core_callable=0, coord_exactmask_core_query_gc=0,
               coord_exactmask_core_target_gc=0, coord_exactmask_core_mismatches=0)
    if t["shared_exists"]:
        spaf = os.path.join(WORK, t["shared_path"])
        cmd = [BIN, spaf, qfa, tfa, exactcore, direction, t["sweep_paf"], "-"]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"shared-exactmask C failed {direction}: {res.stderr[-300:]}")
        o = parse_c_out(res.stdout)
        for k, c in [("core_callable", "shared_exactmask_core_callable"),
                     ("core_query_gc", "shared_exactmask_core_query_gc"),
                     ("core_target_gc", "shared_exactmask_core_target_gc"),
                     ("core_mismatches", "shared_exactmask_core_mismatches")]:
            out[c] = int(o[k])
    if t["coord_exists"]:
        cpaf = os.path.join(WORK, t["coord_path"])
        cmd = [BIN, cpaf, qfa, tfa, exactcore, direction, "-", "-"]
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"coord-exactmask C failed {direction}: {res.stderr[-300:]}")
        o = parse_c_out(res.stdout)
        for k, c in [("core_callable", "coord_exactmask_core_callable"),
                     ("core_query_gc", "coord_exactmask_core_query_gc"),
                     ("core_target_gc", "coord_exactmask_core_target_gc"),
                     ("core_mismatches", "coord_exactmask_core_mismatches")]:
            out[c] = int(o[k])
    return out


def safe_div(a, b):
    return float(a) / float(b) if b else np.nan


def main():
    os.makedirs(WORK, exist_ok=True)
    cw = pd.read_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t")
    ex = pd.read_csv(os.path.join(S3, "stage3_exact_matched_directions.tsv"), sep="\t")
    sh = pd.read_csv(os.path.join(S3, "stage3_shared_matched_directions.tsv"), sep="\t")
    co = pd.read_csv(os.path.join(S3, "stage3_coordinate_overlap.tsv"), sep="\t")
    cwx = cw.set_index("direction").to_dict("index")
    exm = ex.set_index("direction").to_dict("index")
    shm = sh.set_index("direction").to_dict("index")
    com = co.set_index("direction").to_dict("index")
    tasks = []
    for row in cw.itertuples(index=False):
        d = str(row.direction)
        er = exm.get(d, {}); sr = shm.get(d, {}); cr = com.get(d, {})
        avail = bool(er) and er.get("exact_assay_status") == "ok" and bool(er.get("exact_core_windows_path"))
        spath = f"shared_{d}.paf"
        cpath = f"coordonly_{d}.paf"
        tasks.append(dict(species_key=str(row.species_key), direction=d, available=avail,
                          qfa=str(row.query_fasta), tfa=str(row.target_fasta), sweep_paf=str(row.paf_path),
                          exactcore=str(er.get("exact_core_windows_path", "")),
                          shared_path=spath, shared_exists=bool(avail and (sr.get("shared_assay_status") == "ok") and os.path.exists(os.path.join(WORK, spath))),
                          coord_path=cpath, coord_exists=bool(avail and (cr.get("coordinate_only_status") == "ok") and int(cr.get("callable", 0)) > 0 and os.path.exists(os.path.join(WORK, cpath)))))
    rows = []
    with ProcessPoolExecutor(max_workers=JOBS) as pool:
        futs = [pool.submit(run_target, t) for t in tasks]
        done = 0
        for f in as_completed(futs):
            rows.append(f.result()); done += 1
            if done % 20 == 0 or done == len(tasks):
                print(f"  residual-overlap jobs {done}/{len(tasks)}", flush=True)
    res = pd.DataFrame(rows).sort_values("direction").reset_index(drop=True)
    # Join direction-level exact/shared/coord both-mask values
    keep = ["direction", "core_callable", "core_query_gc", "core_target_gc", "core_mismatches"]
    exr = ex[keep].rename(columns={"core_callable": "exact_core_callable",
        "core_query_gc": "exact_core_query_gc", "core_target_gc": "exact_core_target_gc",
        "core_mismatches": "exact_core_mismatches"})
    shr = sh[keep].rename(columns={"core_callable": "shared_both_core_callable",
        "core_query_gc": "shared_both_core_query_gc", "core_target_gc": "shared_both_core_target_gc",
        "core_mismatches": "shared_both_core_mismatches"})
    cor = co[keep].rename(columns={"core_callable": "coord_both_core_callable",
        "core_query_gc": "coord_both_core_query_gc", "core_target_gc": "coord_both_core_target_gc",
        "core_mismatches": "coord_both_core_mismatches"})
    res = res.merge(exr, on="direction", how="left")
    res = res.merge(shr, on="direction", how="left")
    res = res.merge(cor, on="direction", how="left")
    for c in ["exact_core_callable", "exact_core_query_gc", "exact_core_target_gc", "exact_core_mismatches",
              "shared_both_core_callable", "shared_both_core_query_gc", "shared_both_core_target_gc", "shared_both_core_mismatches",
              "coord_both_core_callable", "coord_both_core_query_gc", "coord_both_core_target_gc", "coord_both_core_mismatches"]:
        res[c] = res[c].fillna(0).astype("int64")
    res["recovered_both_core_callable"] = res.shared_both_core_callable + res.coord_both_core_callable
    res["residual_exact_core_callable"] = res.exact_core_callable - res.recovered_both_core_callable
    res["residual_exact_core_query_gc"] = res.exact_core_query_gc - res.shared_both_core_query_gc - res.coord_both_core_query_gc
    res["residual_exact_core_target_gc"] = res.exact_core_target_gc - res.shared_both_core_target_gc - res.coord_both_core_target_gc
    res["residual_exact_core_mismatches"] = res.exact_core_mismatches - res.shared_both_core_mismatches - res.coord_both_core_mismatches
    # Exact-mask-only coordinate matched exact-core columns outside the joint mask
    res["matched_outside_joint_callable"] = (res.shared_exactmask_core_callable - res.shared_both_core_callable) + \
                                             (res.coord_exactmask_core_callable - res.coord_both_core_callable)
    res["matched_outside_joint_query_gc"] = (res.shared_exactmask_core_query_gc - res.shared_both_core_query_gc) + \
                                             (res.coord_exactmask_core_query_gc - res.coord_both_core_query_gc)
    res["matched_outside_joint_target_gc"] = (res.shared_exactmask_core_target_gc - res.shared_both_core_target_gc) + \
                                              (res.coord_exactmask_core_target_gc - res.coord_both_core_target_gc)
    res["matched_outside_joint_mismatches"] = (res.shared_exactmask_core_mismatches - res.shared_both_core_mismatches) + \
                                               (res.coord_exactmask_core_mismatches - res.coord_both_core_mismatches)
    res["unmatched_residual_callable"] = res.residual_exact_core_callable - res.matched_outside_joint_callable
    res["unmatched_residual_query_gc"] = res.residual_exact_core_query_gc - res.matched_outside_joint_query_gc
    res["unmatched_residual_target_gc"] = res.residual_exact_core_target_gc - res.matched_outside_joint_target_gc
    res["unmatched_residual_mismatches"] = res.residual_exact_core_mismatches - res.matched_outside_joint_mismatches
    # diagnostic flags; values must be nonnegative
    bad = res[(res[["residual_exact_core_callable", "matched_outside_joint_callable", "unmatched_residual_callable",
                     "residual_exact_core_query_gc", "residual_exact_core_target_gc", "residual_exact_core_mismatches"]].min(axis=1) < 0)]
    if len(bad):
        print("WARNING negative residual components:", bad[["direction", "exact_core_callable", "shared_both_core_callable",
              "coord_both_core_callable", "shared_exactmask_core_callable", "coord_exactmask_core_callable"]].head().to_string())
    for name, mc, qc, tc, mm in [
        ("residual", "residual_exact_core_callable", "residual_exact_core_query_gc", "residual_exact_core_target_gc", "residual_exact_core_mismatches"),
        ("matched_outside_joint", "matched_outside_joint_callable", "matched_outside_joint_query_gc", "matched_outside_joint_target_gc", "matched_outside_joint_mismatches"),
        ("unmatched_residual", "unmatched_residual_callable", "unmatched_residual_query_gc", "unmatched_residual_target_gc", "unmatched_residual_mismatches")]:
        res[f"{name}_gc_frac"] = ((res[qc] + res[tc]) / (2.0 * res[mc])).where(res[mc] > 0, np.nan)
        res[f"{name}_pi"] = (res[mm] / res[mc]).where(res[mc] > 0, np.nan)
    # Overlap bounds for unmatched residual subset relative to residual exact-core:
    # exact-core residual has known target/query GC count; unmatched is a subset.
    m0 = res.residual_exact_core_callable.astype(float); m1 = res.unmatched_residual_callable.astype(float)
    for pref, G in [("query", res.residual_exact_core_query_gc.astype(float)),
                    ("target", res.residual_exact_core_target_gc.astype(float))]:
        lo = (np.maximum(0.0, G - (m0 - m1)) / m1.replace(0, np.nan))
        hi = (np.minimum(G, m1) / m1.replace(0, np.nan))
        res[f"unmatched_residual_{pref}_gc_bound_lo"] = lo
        res[f"unmatched_residual_{pref}_gc_bound_hi"] = hi
    res["unmatched_residual_direct_inside_target_bound"] = (
        (res.unmatched_residual_target_gc.astype(float) == 0) & (res.unmatched_residual_callable == 0)
    ) | ((res.unmatched_residual_target_gc.astype(float) / res.unmatched_residual_callable.replace(0, np.nan) >=
          res.unmatched_residual_target_gc_bound_lo - 1e-12) &
         (res.unmatched_residual_target_gc.astype(float) / res.unmatched_residual_callable.replace(0, np.nan) <=
          res.unmatched_residual_target_gc_bound_hi + 1e-12))
    res.to_csv(os.path.join(S3, "stage3_residual_overlap.tsv"), sep="\t", index=False, float_format="%.12g")
    # Species aggregation over frozen-pair directions
    resm = res.merge(cw[["direction", "is_frozen_gc_pair"]], on="direction", how="left")
    resm["is_frozen_gc_pair"] = resm.is_frozen_gc_pair.fillna(False).astype(bool)
    sums = ["exact_core_callable", "exact_core_query_gc", "exact_core_target_gc", "exact_core_mismatches",
            "shared_both_core_callable", "shared_both_core_query_gc", "shared_both_core_target_gc", "shared_both_core_mismatches",
            "coord_both_core_callable", "coord_both_core_query_gc", "coord_both_core_target_gc", "coord_both_core_mismatches",
            "residual_exact_core_callable", "residual_exact_core_query_gc", "residual_exact_core_target_gc", "residual_exact_core_mismatches",
            "matched_outside_joint_callable", "matched_outside_joint_query_gc", "matched_outside_joint_target_gc", "matched_outside_joint_mismatches",
            "unmatched_residual_callable", "unmatched_residual_query_gc", "unmatched_residual_target_gc", "unmatched_residual_mismatches"]
    sp = []
    for sk, grp in resm.groupby("species_key", sort=True):
        fr = grp[grp.is_frozen_gc_pair]
        row = dict(species_key=sk, n_directions=int(len(grp)), n_frozen_directions=int(len(fr)))
        for c in sums:
            row[c] = int(fr[c].sum())
        for name, mc, qc, tc, mm in [
            ("residual", "residual_exact_core_callable", "residual_exact_core_query_gc", "residual_exact_core_target_gc", "residual_exact_core_mismatches"),
            ("matched_outside_joint", "matched_outside_joint_callable", "matched_outside_joint_query_gc", "matched_outside_joint_target_gc", "matched_outside_joint_mismatches"),
            ("unmatched_residual", "unmatched_residual_callable", "unmatched_residual_query_gc", "unmatched_residual_target_gc", "unmatched_residual_mismatches")]:
            row[f"{name}_gc_frac"] = safe_div(row[qc] + row[tc], 2.0 * row[mc])
            row[f"{name}_pi"] = safe_div(row[mm], row[mc])
        sp.append(row)
    spdf = pd.DataFrame(sp)
    spdf.to_csv(os.path.join(S3, "stage3_residual_species.tsv"), sep="\t", index=False, float_format="%.12g")
    def agg_summary(x):
        def frac(mc, qc, tc, mm):
            return dict(callable=int(x[mc].sum()), gc_frac=safe_div(x[qc].sum() + x[tc].sum(), 2.0 * x[mc].sum()),
                        pi=safe_div(x[mm].sum(), x[mc].sum()))
        rec_M = int(x.recovered_both_core_callable.sum())
        rec_Q = int((x.shared_both_core_query_gc + x.coord_both_core_query_gc).sum())
        rec_T = int((x.shared_both_core_target_gc + x.coord_both_core_target_gc).sum())
        rec_MM = int((x.shared_both_core_mismatches + x.coord_both_core_mismatches).sum())
        return dict(
            exact_core=frac("exact_core_callable", "exact_core_query_gc", "exact_core_target_gc", "exact_core_mismatches"),
            recovered_both=dict(callable=rec_M, gc_frac=safe_div(rec_Q + rec_T, 2.0 * rec_M), pi=safe_div(rec_MM, rec_M)),
            residual=frac("residual_exact_core_callable", "residual_exact_core_query_gc", "residual_exact_core_target_gc", "residual_exact_core_mismatches"),
            matched_outside_joint=frac("matched_outside_joint_callable", "matched_outside_joint_query_gc", "matched_outside_joint_target_gc", "matched_outside_joint_mismatches"),
            unmatched_residual=frac("unmatched_residual_callable", "unmatched_residual_query_gc", "unmatched_residual_target_gc", "unmatched_residual_mismatches"),
            directions_with_matched_outside=int((x.matched_outside_joint_callable > 0).sum()))
    allsum = agg_summary(res)
    frsum = agg_summary(res[res.is_frozen_gc_pair] if "is_frozen_gc_pair" in res.columns else resm[resm.is_frozen_gc_pair])
    ae = res[res.direction == "GCA_039906465.1_vs_GCA_039906565.1"].iloc[0]
    summary = dict(
        n_directions_total=int(len(res)),
        all187=allsum,
        frozen_species_direction_sums=frsum,
        aegotheles_forward=dict(exact_core_callable=int(ae.exact_core_callable),
            shared_both_core_callable=int(ae.shared_both_core_callable),
            coord_both_core_callable=int(ae.coord_both_core_callable),
            residual_exact_core_callable=int(ae.residual_exact_core_callable),
            matched_outside_joint_callable=int(ae.matched_outside_joint_callable),
            matched_outside_joint_gc_frac=float(ae.matched_outside_joint_gc_frac) if np.isfinite(ae.matched_outside_joint_gc_frac) else None,
            matched_outside_joint_pi=float(ae.matched_outside_joint_pi) if np.isfinite(ae.matched_outside_joint_pi) else None,
            unmatched_residual_callable=int(ae.unmatched_residual_callable),
            residual_gc_frac=float(ae.residual_gc_frac) if np.isfinite(ae.residual_gc_frac) else None,
            residual_pi=float(ae.residual_pi) if np.isfinite(ae.residual_pi) else None,
            unmatched_residual_gc_frac=float(ae.unmatched_residual_gc_frac) if np.isfinite(ae.unmatched_residual_gc_frac) else None,
            unmatched_residual_pi=float(ae.unmatched_residual_pi) if np.isfinite(ae.unmatched_residual_pi) else None),
        note=("Residual exact-core = exact-core callable minus shared-identical both-mask core minus coordinate-only both-mask core. "
              "matched_outside_joint = exact-core bases unique in both branches with identical coordinates but excluded by the legacy core mask "
              "(measured under exact core mask); unmatched residual is the remainder and is bounded from residual exact-core counts."),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_residual_summary.json"), "w"), indent=2, default=lambda x: None)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
