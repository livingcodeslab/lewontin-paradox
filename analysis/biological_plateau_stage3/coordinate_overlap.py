#!/usr/bin/env python3
"""Recoverable coordinate-only exact/SweepGA overlap and core-mask intersection.

Identical complete alignment records are assayed by exact_branch.py.  This
script recovers additional columns shared by exact and SweepGA alignments
outside those records via base-level coordinate matching: same query contig
and coordinate, target contig and coordinate, orientation/offset, unique in
both complete branch alignments, and with both core-mask intersection
annotations.  It also records unmatched exact-core columns explicitly.
"""
from __future__ import annotations
import os, sys, re, gzip, glob, json, subprocess, tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S3 = HERE
BIN = os.path.join(REPO, "analysis", "bin", "matched_site_stats")
WORK = os.environ.get("S3_WORK", "/tmp/bioplat_stage3_work")
JOBS = int(os.environ.get("S3_WORKERS", "64"))
CIG_RE = re.compile(r"(\d+)([=XIDNSHP])")


def read_fai(path):
    fai = path + ".fai"
    if not os.path.exists(fai):
        raise FileNotFoundError(fai)
    names = []; lens = {}
    with open(fai) as fh:
        for line in fh:
            a = line.rstrip("\n").split("\t")
            if len(a) >= 2:
                names.append(a[0]); lens[a[0]] = int(a[1])
    keys = set(names); canon = {}
    for n in names:
        c = n.rsplit("#", 1)[-1]
        canon.setdefault(c, n)
    return lens, keys, canon


def resolve_name(name, keys, canon):
    if name in keys:
        return name
    c = name.rsplit("#", 1)[-1]
    if c in keys:
        return c
    return canon[c]


def interval_merge(iv):
    if not iv:
        return []
    iv = sorted(iv)
    out = [iv[0]]
    for a, b in iv[1:]:
        if a <= out[-1][1]:
            if b > out[-1][1]:
                out[-1] = (out[-1][0], b)
        else:
            out.append((a, b))
    return out


def unique_intervals_from_events(evdict):
    out = {}
    for c, ev in evdict.items():
        ev.sort()
        cov = 0; prev = None; iv = []
        for pos, delta in ev:
            if prev is not None and pos > prev and cov == 1:
                iv.append((prev, pos))
            cov += delta; prev = pos
        out[c] = interval_merge(iv)
    return out


def clip_iv(a, b):
    """Intersection of two sorted disjoint interval lists."""
    out = []; i = j = 0
    while i < len(a) and j < len(b):
        s = a[i][0] if a[i][0] > b[j][0] else b[j][0]
        e = a[i][1] if a[i][1] < b[j][1] else b[j][1]
        if e > s:
            out.append((s, e))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def map_qunique_to_target(qiv, sign, c):
    if sign == 1:
        return [(s - c, e - c) for s, e in qiv]
    # q = c - t for integer coordinates; q in [ql,qh) -> t in [c-qh+1, c-ql+1)
    return [(c - e + 1, c - s + 1) for s, e in qiv]


def paf_pass_keys_events(path, qkeys, qcanon, tkeys, tcanon):
    op = gzip.open if str(path).endswith(".gz") else open
    keys = set(); nrec = 0
    qev = defaultdict(list); tev = defaultdict(list)
    with op(path, "rt") as fh:
        for line in fh:
            if not line.strip():
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 12:
                continue
            cg = ""
            for x in a[12:]:
                if x.startswith("cg:Z:"):
                    cg = x[5:]; break
            key = hash((a[0], a[2], a[3], a[4], a[5], a[7], a[8], cg))
            keys.add(key); nrec += 1
            qn = resolve_name(a[0], qkeys, qcanon)
            tn = resolve_name(a[5], tkeys, tcanon)
            qs = int(a[2]); qe = int(a[3]); ts = int(a[7]); te = int(a[8])
            qev[qn].append((qs, 1)); qev[qn].append((qe, -1))
            tev[tn].append((ts, 1)); tev[tn].append((te, -1))
    return keys, qev, tev, nrec


def paf_pass_groups(path, other_keys, qkeys, qcanon, tkeys, tcanon):
    op = gzip.open if str(path).endswith(".gz") else open
    groups = defaultdict(list); n_nonident = 0
    with op(path, "rt") as fh:
        for line in fh:
            if not line.strip():
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 12:
                continue
            cg = ""
            for x in a[12:]:
                if x.startswith("cg:Z:"):
                    cg = x[5:]; break
            if not cg:
                continue
            key = hash((a[0], a[2], a[3], a[4], a[5], a[7], a[8], cg))
            if key in other_keys:
                continue
            n_nonident += 1
            qn = resolve_name(a[0], qkeys, qcanon)
            tn = resolve_name(a[5], tkeys, tcanon)
            qs = int(a[2]); qe = int(a[3]); ts = int(a[7]); rev = a[4] == "-"
            qi = ti = 0
            for nn, o in CIG_RE.findall(cg):
                L = int(nn)
                if o in "=X":
                    if not rev:
                        c = qs + qi - ts - ti
                        groups[(qn, tn, 1, c)].append((ts + ti, ts + ti + L))
                    else:
                        c = qe - 1 - qi + ts + ti
                        groups[(qn, tn, -1, c)].append((ts + ti, ts + ti + L))
                    qi += L; ti += L
                elif o == "I":
                    qi += L
                elif o == "D":
                    ti += L
    return {k: interval_merge(v) for k, v in groups.items()}, n_nonident


def parse_c_out(text):
    lines = [x for x in text.splitlines() if x.strip()]
    hdr = lines[0].split("\t"); vals = lines[1].split("\t")
    return {k: (v if k == "direction" else int(v)) for k, v in zip(hdr, vals)}


def worker(task):
    direction = task["direction"]
    species_key = task["species_key"]
    if not task["available"]:
        return dict(species_key=species_key, direction=direction,
                    coordinate_only_status=task["status"],
                    exact_nonident_records=0, sweepga_nonident_records=0,
                    coordinate_only_columns_raw=0, ambiguous=0, callable=0,
                    query_gc=0, target_gc=0, mismatches=0, gc_changing=0, gc_conserving=0,
                    core_callable=0, core_query_gc=0, core_target_gc=0,
                    core_mismatches=0, core_gc_changing=0, core_gc_conserving=0)
    qlens, qkeys, qcanon = read_fai(task["qfa"])
    tlens, tkeys, tcanon = read_fai(task["tfa"])
    ek, eqev, etev, _ = paf_pass_keys_events(task["exact_paf"], qkeys, qcanon, tkeys, tcanon)
    sk, sqev, stev, _ = paf_pass_keys_events(task["sweep_paf"], qkeys, qcanon, tkeys, tcanon)
    eq = unique_intervals_from_events(eqev); et = unique_intervals_from_events(etev)
    sq = unique_intervals_from_events(sqev); st = unique_intervals_from_events(stev)
    eg, ne = paf_pass_groups(task["exact_paf"], sk, qkeys, qcanon, tkeys, tcanon)
    sg, ns = paf_pass_groups(task["sweep_paf"], ek, qkeys, qcanon, tkeys, tcanon)
    qmap_cache = {}
    intervals = []
    for key in set(eg) & set(sg):
        qn, tn, sign, c = key
        inter = clip_iv(eg[key], sg[key])
        if not inter:
            continue
        inter = clip_iv(inter, et.get(tn, []))
        inter = clip_iv(inter, st.get(tn, []))
        if not inter:
            continue
        qk = (qn, sign, c)
        if qk not in qmap_cache:
            qe_mapped = map_qunique_to_target(eq.get(qn, []), sign, c)
            qs_mapped = map_qunique_to_target(sq.get(qn, []), sign, c)
            qmap_cache[qk] = clip_iv(interval_merge(qe_mapped), interval_merge(qs_mapped))
        inter = clip_iv(inter, qmap_cache[qk])
        for a, b in inter:
            intervals.append((qn, tn, sign, c, a, b))
    zero = dict(coordinate_only_status="ok", exact_nonident_records=ne, sweepga_nonident_records=ns,
                coordinate_only_columns_raw=0, ambiguous=0, callable=0, query_gc=0, target_gc=0,
                mismatches=0, gc_changing=0, gc_conserving=0, core_callable=0, core_query_gc=0,
                core_target_gc=0, core_mismatches=0, core_gc_changing=0, core_gc_conserving=0)
    if not intervals:
        return dict(species_key=species_key, direction=direction, **zero)
    # Write pseudo-PAF of disjoint coordinate-matched intervals; matched_site_stats
    # compares actual FASTA bases and accumulates all and both-core-mask stats.
    paf = os.path.join(WORK, "coordonly_" + direction + ".paf")
    n_raw = 0
    with open(paf, "w") as fh:
        for qn, tn, sign, c, a, b in intervals:
            L = b - a; n_raw += L
            if sign == 1:
                qs = a + c; qe = b + c; strand = "+"
            else:
                qs = c - b + 1; qe = c - a + 1; strand = "-"
            if qs < 0 or qe > qlens[qn] or a < 0 or b > tlens[tn] or qe - qs != L:
                raise RuntimeError(f"bad pseudo interval {direction} {qn} {tn} {sign} {c} {a} {b} qs={qs} qe={qe} qlen={qlens[qn]}")
            fh.write(f"{qn}\t{qlens[qn]}\t{qs}\t{qe}\t{strand}\t{tn}\t{tlens[tn]}\t{a}\t{b}\t0\t0\t255\tcg:Z:{L}=\n")
    cmd = [BIN, paf, task["qfa"], task["tfa"], task["intersect_core"], direction, "-", "-"]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"C failed {direction}: {res.stderr[-500:]}")
    o = parse_c_out(res.stdout)
    return dict(species_key=species_key, direction=direction,
                coordinate_only_status="ok", exact_nonident_records=ne, sweepga_nonident_records=ns,
                coordinate_only_columns_raw=int(o["raw_matched"]), ambiguous=int(o["ambiguous"]),
                callable=int(o["callable"]), query_gc=int(o["query_gc"]), target_gc=int(o["target_gc"]),
                mismatches=int(o["mismatches"]), gc_changing=int(o["gc_changing"]), gc_conserving=int(o["gc_conserving"]),
                core_callable=int(o["core_callable"]), core_query_gc=int(o["core_query_gc"]),
                core_target_gc=int(o["core_target_gc"]), core_mismatches=int(o["core_mismatches"]),
                core_gc_changing=int(o["core_gc_changing"]), core_gc_conserving=int(o["core_gc_conserving"]))


def main():
    os.makedirs(WORK, exist_ok=True)
    cw = pd.read_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t")
    ex = pd.read_csv(os.path.join(S3, "stage3_exact_matched_directions.tsv"), sep="\t")
    sh = pd.read_csv(os.path.join(S3, "stage3_shared_matched_directions.tsv"), sep="\t")
    tasks = []
    mk = cw.set_index("direction").to_dict("index")
    exm = ex.set_index("direction").to_dict("index")
    for row in cw.itertuples(index=False):
        d = str(row.direction)
        exrow = exm.get(d, {})
        avail = bool(row.exact_present) and bool(row.current_mask_present) and \
                bool(row.paf_present) and str(row.query_fasta_present) == "True" and str(row.target_fasta_present) == "True" and \
                os.path.exists(str(row.exact_paf_path)) and os.path.exists(str(row.paf_path)) and \
                bool(exrow) and exrow.get("exact_assay_status") == "ok"
        ip = os.path.join(WORK, str(exrow.get("intersect_core_windows_path", ""))) if exrow.get("intersect_core_windows_path") else ""
        if avail and (not ip or not os.path.exists(ip)):
            avail = False
        tasks.append(dict(species_key=str(row.species_key), direction=d, available=avail,
                          status=("ok" if avail else "exact_source_or_mask_unavailable"),
                          exact_paf=str(row.exact_paf_path), sweep_paf=str(row.paf_path),
                          qfa=str(row.query_fasta), tfa=str(row.target_fasta), intersect_core=ip))
    rows = []
    with ProcessPoolExecutor(max_workers=JOBS) as pool:
        futs = [pool.submit(worker, t) for t in tasks]
        done = 0
        for fut in as_completed(futs):
            rows.append(fut.result()); done += 1
            if done % 20 == 0 or done == len(tasks):
                print(f"  coordinate-overlap jobs {done}/{len(tasks)}", flush=True)
    out = pd.DataFrame(rows).sort_values("direction").reset_index(drop=True)
    # merge identical-record shared and exact core counts; compute recovered/unmatched
    exkeep = ex[["direction", "core_callable", "callable", "core_mismatches", "mismatches"]].rename(
        columns={"core_callable": "exact_core_callable", "callable": "exact_callable",
                 "core_mismatches": "exact_core_mismatches", "mismatches": "exact_mismatches"})
    shkeep = sh[["direction", "core_callable", "callable", "core_mismatches", "mismatches",
                 "query_gc", "target_gc", "core_query_gc", "core_target_gc"]].rename(
        columns={"core_callable": "shared_core_callable", "callable": "shared_callable",
                 "core_mismatches": "shared_core_mismatches", "mismatches": "shared_mismatches",
                 "query_gc": "shared_query_gc", "target_gc": "shared_target_gc",
                 "core_query_gc": "shared_core_query_gc", "core_target_gc": "shared_core_target_gc"})
    out = out.merge(exkeep, on="direction", how="left").merge(shkeep, on="direction", how="left")
    for c in ["shared_core_callable", "shared_callable", "shared_core_mismatches", "shared_mismatches",
              "shared_query_gc", "shared_target_gc", "shared_core_query_gc", "shared_core_target_gc"]:
        out[c] = out[c].fillna(0).astype("int64")
    out["shared_core_exceeds_exact_core"] = out.shared_core_callable > out.exact_core_callable.fillna(0)
    out["recovered_core_callable"] = out.shared_core_callable + out.core_callable
    out["residual_exact_core_callable"] = out.exact_core_callable.fillna(0) - out.recovered_core_callable
    out["residual_exact_callable"] = out.exact_callable.fillna(0) - out.shared_callable - out.callable
    if (out.residual_exact_core_callable < 0).any() or (out.residual_exact_callable < 0).any():
        bad = out[(out.residual_exact_core_callable < 0) | (out.residual_exact_callable < 0)]
        print("WARNING recovered exceeds exact:", bad[["direction", "exact_core_callable", "shared_core_callable", "core_callable"]].head().to_string())
    for pref, qc, tc, cc in [("all", "query_gc", "target_gc", "callable"), ("core", "core_query_gc", "core_target_gc", "core_callable")]:
        den = out[cc]
        out[f"{pref}_gc_combined"] = ((out[qc] + out[tc]) / (2.0 * den)).where(den > 0, np.nan)
        out[f"{pref}_query_gc_frac"] = (out[qc] / den).where(den > 0, np.nan)
        out[f"{pref}_target_gc_frac"] = (out[tc] / den).where(den > 0, np.nan)
        out[f"{pref}_pi"] = (out["mismatches" if pref == "all" else "core_mismatches"] / den).where(den > 0, np.nan)
    out.to_csv(os.path.join(S3, "stage3_coordinate_overlap.tsv"), sep="\t", index=False, float_format="%.12g")
    # species aggregation over frozen-pair directions
    cwf = cw[["direction", "is_frozen_gc_pair"]]
    outm = out.merge(cwf, on="direction", how="left")
    outm["is_frozen_gc_pair"] = outm.is_frozen_gc_pair.fillna(False).astype(bool)
    num = ["coordinate_only_columns_raw", "ambiguous", "callable", "query_gc", "target_gc",
           "mismatches", "gc_changing", "gc_conserving", "core_callable", "core_query_gc",
           "core_target_gc", "core_mismatches", "core_gc_changing", "core_gc_conserving",
           "shared_core_callable", "shared_callable", "shared_query_gc", "shared_target_gc",
           "shared_core_query_gc", "shared_core_target_gc", "shared_core_mismatches", "shared_mismatches",
           "exact_core_callable", "exact_callable",
           "recovered_core_callable", "residual_exact_core_callable",
           "residual_exact_callable"]
    sp = []
    for skey, grp in outm.groupby("species_key", sort=True):
        fr = grp[grp.is_frozen_gc_pair]
        row = dict(species_key=skey, n_directions=int(len(grp)), n_frozen_directions=int(len(fr)),
                   n_directions_with_coordinate_only=int((grp.callable > 0).sum()),
                   n_frozen_with_coordinate_only=int((fr.callable > 0).sum()))
        for c in num:
            row[c] = int(fr[c].sum())
        for pref, cc, qc, tc, mm in [("all", "callable", "query_gc", "target_gc", "mismatches"),
                                      ("core", "core_callable", "core_query_gc", "core_target_gc", "core_mismatches"),
                                      ("shared_core", "shared_core_callable", "shared_core_query_gc", "shared_core_target_gc", "shared_core_mismatches")]:
            den = row[cc]
            row[f"{pref}_gc_combined"] = (row[qc] + row[tc]) / (2.0 * den) if den else np.nan
            row[f"{pref}_pi"] = row[mm] / den if den else np.nan
        sp.append(row)
    spdf = pd.DataFrame(sp)
    spdf.to_csv(os.path.join(S3, "stage3_coordinate_overlap_species.tsv"), sep="\t", index=False, float_format="%.12g")
    ae = out[out.direction == "GCA_039906465.1_vs_GCA_039906565.1"]
    summary = dict(
        n_directions_total=int(len(out)),
        directions_assessed_ok=int((out.coordinate_only_status == "ok").sum()),
        exact_source_or_mask_unavailable=int((out.coordinate_only_status != "ok").sum()),
        directions_with_coordinate_only_columns=int((out.callable > 0).sum()),
        total_coordinate_only_raw=int(out.coordinate_only_columns_raw.sum()),
        total_coordinate_only_ambiguous=int(out.ambiguous.sum()),
        total_coordinate_only_callable=int(out.callable.sum()),
        total_coordinate_only_core_callable=int(out.core_callable.sum()),
        total_coordinate_only_mismatches=int(out.mismatches.sum()),
        total_coordinate_only_core_mismatches=int(out.core_mismatches.sum()),
        species_with_coordinate_only_core=int((spdf.core_callable > 0).sum()),
        species_with_coordinate_only_callable=int((spdf.callable > 0).sum()),
        species_without_coordinate_only_callable=int((spdf.callable == 0).sum()),
        total_exact_core_callable=int(out.exact_core_callable.fillna(0).sum()),
        total_shared_core_callable=int(out.shared_core_callable.sum()),
        total_coordinate_only_core_callable_including_shared=int(out.recovered_core_callable.sum()),
        total_residual_exact_core_callable=int(out.residual_exact_core_callable.sum()),
        shared_core_exceeds_exact_core_directions=int(out.shared_core_exceeds_exact_core.sum()),
        exact_core_recovered_fraction=float(out.recovered_core_callable.sum() / out.exact_core_callable.sum()) if out.exact_core_callable.sum() else None,
        aegotheles_forward=dict(
            status=str(ae.coordinate_only_status.iloc[0]) if len(ae) else None,
            coordinate_only_raw=int(ae.coordinate_only_columns_raw.iloc[0]) if len(ae) else None,
            coordinate_only_callable=int(ae.callable.iloc[0]) if len(ae) else None,
            coordinate_only_core_callable=int(ae.core_callable.iloc[0]) if len(ae) else None,
            coordinate_only_mismatches=int(ae.mismatches.iloc[0]) if len(ae) else None,
            coordinate_only_core_mismatches=int(ae.core_mismatches.iloc[0]) if len(ae) else None,
            shared_core_callable=int(ae.shared_core_callable.iloc[0]) if len(ae) else None,
            exact_core_callable=int(ae.exact_core_callable.iloc[0]) if len(ae) else None,
            residual_exact_core_callable=int(ae.residual_exact_core_callable.iloc[0]) if len(ae) else None),
        note=("Coordinate-only overlap covers base pairs aligned at identical query and target coordinates by non-identical exact/SweepGA records, unique in both full alignments; core subset uses intersection of the current exact core mask and legacy SweepGA core mask. residual_exact_core_callable is exact-core minus shared-identical and coordinate-only both-mask subsets and is further partitioned by residual_overlap.py into matched-outside-joint coordinate matches (11,924,063,374 bases, 177 directions) and unmatched residual bases (7,607,199,763) with per-direction overlap bounds."),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_coordinate_overlap_summary.json"), "w"),
              indent=2, default=lambda x: None)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
