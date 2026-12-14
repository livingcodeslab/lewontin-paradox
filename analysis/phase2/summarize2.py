#!/usr/bin/env python3
"""Parse and aggregate phase2 block output.

The C probe stores per-genomic-block, per-response-model sufficient
statistics, including exact fair-swap and local-sign-permutation
references. This module pools directions and entries without treating
simulation replicates as biological replicates.
"""
from pathlib import Path
from collections import defaultdict
import argparse
import csv
import math
import numpy as np

FIELDS = [
    "kind","block_name","start","end","cat","model","n_sites","n_complete",
    "sign_sumB","sign_sumAbs","sign_sumB2","sign_hist",
    "sat_sumB","sat_sumAbs","sat_sumB2","sat_hist",
    "bw_pos","bw_neg","bw_zero",
    "lin_all_n","lin_all_sumB","lin_all_sumAbs","lin_all_sumB2","lin_all_hist",
    "lin_complete_n","lin_complete_sumB","lin_complete_sumAbs",
    "lin_complete_sumB2","lin_complete_hist",
    "blw_pos","blw_neg","blw_zero",
]
NUM = ["start","end","cat","n_sites","n_complete","sign_sumB","sign_sumAbs",
       "sign_sumB2","sat_sumB","sat_sumAbs","sat_sumB2","bw_pos","bw_neg",
       "bw_zero","lin_all_n","lin_all_sumB","lin_all_sumAbs","lin_all_sumB2",
       "lin_complete_n","lin_complete_sumB","lin_complete_sumAbs",
       "lin_complete_sumB2","blw_pos","blw_neg","blw_zero"]
HISTS = ["sign_hist","sat_hist","lin_all_hist","lin_complete_hist"]

def read_counts(path):
    counts = {}
    with open(path) as fh:
        for line in fh:
            key, *vals = line.rstrip("\n").split("\t")
            if key in {"matches","mismatches","target_cols","con_sites",
                       "core_con_sites","gc_conserving"}:
                counts[key] = int(vals[0])
    return counts

def read_qc(path, pair=None, direction=None, species=None):
    rows=[]
    with open(path) as fh:
        for line in fh:
            key,*vals=line.rstrip("\n").split("\t")
            if key=="phase_qc2":
                j,cat,attempt,valid=map(int,vals)
                rows.append(dict(pair=pair,direction=direction,species=species,
                                 component=j,cat=cat,attempts=attempt,valid=valid))
    return rows

def read_blocks(path, pair=None, direction=None, early=False):
    rows = []
    kinds = {"phase_block", "phase_block_null"}
    if early:
        kinds |= {"phase_block_early", "phase_block_early_null"}
    with open(path) as fh:
        reader = csv.DictReader(fh, fieldnames=FIELDS, delimiter="\t")
        for row in reader:
            if row["kind"] not in kinds:
                continue
            row["null"] = int(row["kind"] in ("phase_block_null",
                                               "phase_block_early_null"))
            if early:
                row["early"] = int(row["kind"].startswith("phase_block_early"))
            for key in NUM:
                row[key] = float(row[key])
            for key in HISTS:
                row[key] = [int(x) for x in row[key].split(",")]
            row["pair"] = pair
            row["direction"] = direction
            rows.append(row)
    return rows

def _sum_hist(series):
    return [int(sum(x)) for x in zip(*series)]

def aggregate_blocks(rows, group_keys):
    """Sum sufficient statistics within groups, retaining histograms."""
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in group_keys)].append(row)
    out = []
    for key, rs in groups.items():
        d = dict(zip(group_keys, key))
        for field in NUM:
            if field in group_keys or field in ("start","end"):
                d[field] = rs[0][field]
            else:
                d[field] = sum(r[field] for r in rs)
        for field in HISTS:
            d[field] = _sum_hist(r[field] for r in rs)
        out.append(d)
    return out

def add_metrics(d):
    """Add per-entry means, RMS, directional and null-contrast metrics."""
    out = dict(d)
    for source in ("obs", "null"):
        pref = "" if source == "obs" else "null_"
        for stat in ("sign", "sat"):
            n = d["n_complete"]
            out[pref + stat + "_meanB"] = d[pref + stat + "_sumB"] / n if n else None
            out[pref + stat + "_meanAbs"] = d[pref + stat + "_sumAbs"] / n if n else None
            out[pref + stat + "_meanB2"] = d[pref + stat + "_sumB2"] / n if n else None
            b2 = out[pref + stat + "_meanB2"]
            out[pref + stat + "_rms"] = math.sqrt(max(0, b2)) if b2 is not None else None
        n = d["lin_all_n"]
        out[pref + "lin_meanB"] = d[pref + "lin_all_sumB"] / n if n else None
        out[pref + "lin_meanAbs"] = d[pref + "lin_all_sumAbs"] / n if n else None
        out[pref + "lin_meanB2"] = d[pref + "lin_all_sumB2"] / n if n else None
        b2 = out[pref + "lin_meanB2"]
        out[pref + "lin_rms"] = math.sqrt(max(0, b2)) if b2 is not None else None
        nc = d["lin_complete_n"]
        out[pref + "lin_complete_meanB"] = d[pref + "lin_complete_sumB"] / nc if nc else None
        out[pref + "lin_complete_meanAbs"] = d[pref + "lin_complete_sumAbs"] / nc if nc else None
        out[pref + "lin_complete_meanB2"] = d[pref + "lin_complete_sumB2"] / nc if nc else None
        b2c = out[pref + "lin_complete_meanB2"]
        out[pref + "lin_complete_rms"] = math.sqrt(max(0, b2c)) if b2c is not None else None
        out[pref + "complete_frac"] = d["n_complete"] / d["n_sites"] if d["n_sites"] else None
        out[pref + "lin_frac"] = d["lin_all_n"] / d["n_sites"] if d["n_sites"] else None
        if d["cat"] == 2 and d["n_complete"]:
            out[pref + "ws_sign_opposes_single"] = d[pref + "bw_pos"] / d["n_complete"]
            out[pref + "ws_sign_favors_single"] = d[pref + "bw_neg"] / d["n_complete"]
        if d["cat"] == 2 and d["lin_all_n"]:
            out[pref + "ws_linear_opposes_single"] = d[pref + "blw_pos"] / d["lin_all_n"]
            out[pref + "ws_linear_favors_single"] = d[pref + "blw_neg"] / d["lin_all_n"]
    if out.get("sign_meanB2") is not None and out.get("null_sign_meanB2") is not None:
        out["sign_B2_minus_null"] = out["sign_meanB2"] - out["null_sign_meanB2"]
    if out.get("lin_meanB2") is not None and out.get("null_lin_meanB2") is not None:
        out["lin_B2_minus_null"] = out["lin_meanB2"] - out["null_lin_meanB2"]
    return out

def blocks_for_entries(rows, species_map):
    keyed = []
    for r in rows:
        d = dict(r)
        d["species"] = species_map[r["pair"]]
        keyed.append(d)
    return aggregate_blocks(
        keyed, ["species", "pair", "direction", "block_name", "start", "end",
                "cat", "model", "null"])

def entries_for_rows(rows, species_map):
    blocks = blocks_for_entries(rows, species_map)
    grouped = defaultdict(list)
    for r in blocks:
        grouped[(r["species"],r["cat"],r["model"],r["null"])].append(r)
    obs, null = {}, {}
    for (species,cat,model,is_null), rs in grouped.items():
        agg = aggregate_blocks(rs, ["species","cat","model","null"])[0]
        (null if is_null else obs)[(species,cat,model)] = agg
    out = []
    for key, obs_row in obs.items():
        null_row = null.get(key)
        merged = dict(obs_row)
        if null_row:
            for field in list(null_row):
                if field in ("species","cat","model","null"):
                    continue
                merged["null_" + field] = null_row[field]
        out.append(add_metrics(merged))
    return out, blocks

def _block_metric_arrays(records, metric):
    """Return denominator and numerator arrays for a block-level metric."""
    n = len(records)
    den = np.zeros(n)
    num = np.zeros(n)
    for i, r in enumerate(records):
        if metric == "sign_B2":
            den[i] = r["n_complete"]; num[i] = r["sign_sumB2"]
        elif metric == "sign_abs":
            den[i] = r["n_complete"]; num[i] = r["sign_sumAbs"]
        elif metric == "sat_B2":
            den[i] = r["n_complete"]; num[i] = r["sat_sumB2"]
        elif metric == "lin_B2":
            den[i] = r["lin_all_n"]; num[i] = r["lin_all_sumB2"]
        elif metric == "ws_sign_opposed":
            den[i] = r["n_complete"]; num[i] = r["bw_pos"]
        elif metric == "ws_linear_opposed":
            den[i] = r["lin_all_n"]; num[i] = r["blw_pos"]
        else:
            raise ValueError(metric)
    return den, num

def bootstrap_key(blocks, samples=200, seed=20261213):
    """Fast genomic-block bootstrap for the reported exposure statistics.

    A/T and C/G are combined within each genomic block. Observed and
    local-permutation rows are resampled together, so the intervals also
    apply to their paired contrast. Resampling is stratified by assembly
    pair and alignment direction: reciprocal target contigs are not
    independent biological blocks.
    """
    by = {}
    for r in blocks:
        if r["model"] != "human_2comp" or r["cat"] not in (0, 1, 2):
            continue
        by.setdefault((r["species"], r["pair"], r["direction"],
                       r["null"], r["cat"]), []).append(r)
    rng = np.random.default_rng(seed)
    fields = ("n_complete", "sign_sumB2", "sign_sumAbs", "sat_sumB2",
              "lin_all_n", "lin_all_sumB2", "bw_pos", "blw_pos")

    def collapse(rs, sp, pair, direction, null_flag, label):
        merged = {}
        for r in rs:
            key = (r["block_name"], r["start"], r["end"])
            d = merged.setdefault(key, {
                "species": sp, "pair": pair, "direction": direction,
                "block_name": key[0], "start": key[1],
                "end": key[2], "cat": label, "model": "human_2comp",
                "null": null_flag,
                **{f: 0 for f in fields},
            })
            for f in fields:
                d[f] += r[f]
        return merged

    out = []
    entries = sorted({(k[0], k[1], k[2]) for k in by})
    for sp, pair, direction in entries:
        for null_flag in (0,):
            for label, cats in (("GC-conserving", (0,1)), ("W/S", (2,))):
                rs = []
                for cat in cats:
                    rs.extend(by.get((sp, pair, direction,
                                      null_flag, cat), []))
                other_rs = []
                for cat in cats:
                    other_rs.extend(by.get((sp, pair, direction,
                                            1-null_flag, cat), []))
                if not rs or not other_rs:
                    continue
                obs_map = collapse(rs, sp, pair, direction, null_flag, label)
                null_map = collapse(other_rs, sp, pair, direction,
                                    1-null_flag, label)
                keys = [k for k in obs_map if k in null_map]
                if len(keys) < 2:
                    continue
                obs = [obs_map[k] for k in keys]
                null = [null_map[k] for k in keys]
                idx = rng.integers(0, len(keys), size=(samples, len(keys)))
                for metric in ("sign_B2", "sign_abs", "sat_B2", "lin_B2",
                               "ws_sign_opposed", "ws_linear_opposed"):
                    if metric.startswith("ws_") and label != "W/S":
                        continue
                    den_o, num_o = _block_metric_pairs(obs, metric)
                    den_n, num_n = _block_metric_pairs(null, metric)
                    if den_o.sum() == 0 or den_n.sum() == 0:
                        continue
                    vals_o = num_o[idx].sum(axis=1) / den_o[idx].sum(axis=1)
                    vals_n = num_n[idx].sum(axis=1) / den_n[idx].sum(axis=1)
                    est_o = num_o.sum()/den_o.sum()
                    est_n = num_n.sum()/den_n.sum()
                    contrast = vals_o - vals_n
                    out.append(dict(species=sp, pair=pair, direction=direction,
                        cat=label, model="human_2comp",
                        metric=metric, blocks=len(keys), estimate=est_o,
                        lo=float(np.quantile(vals_o,.025)),
                        hi=float(np.quantile(vals_o,.975)),
                        null_estimate=est_n,
                        null_lo=float(np.quantile(vals_n,.025)),
                        null_hi=float(np.quantile(vals_n,.975)),
                        contrast=est_o-est_n,
                        contrast_lo=float(np.quantile(contrast,.025)),
                        contrast_hi=float(np.quantile(contrast,.975))))
    return out

def _block_metric_pairs(records, metric):
    den = np.zeros(len(records)); num = np.zeros(len(records))
    for i, r in enumerate(records):
        if metric == "sign_B2":
            den[i] = r["n_complete"]; num[i] = r["sign_sumB2"]
        elif metric == "sign_abs":
            den[i] = r["n_complete"]; num[i] = r["sign_sumAbs"]
        elif metric == "sat_B2":
            den[i] = r["n_complete"]; num[i] = r["sat_sumB2"]
        elif metric == "lin_B2":
            den[i] = r["lin_all_n"]; num[i] = r["lin_all_sumB2"]
        elif metric == "ws_sign_opposed":
            den[i] = r["n_complete"]; num[i] = r["bw_pos"]
        elif metric == "ws_linear_opposed":
            den[i] = r["lin_all_n"]; num[i] = r["blw_pos"]
        else:
            raise ValueError(metric)
    return den, num

def write_tsv(rows, path, extras=None):
    rows = list(rows)
    if not rows:
        return
    keys = []
    preferred = ["species","pair","direction","block_name","start","end","cat","model","null"]
    for k in preferred:
        if k in rows[0] and k not in keys:
            keys.append(k)
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    if extras:
        for k in extras:
            if k not in keys:
                keys.append(k)
    with open(path,"w",newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k:r.get(k) for k in keys})

def histogram_rows(entry_rows, value="sign"):
    """Long-form |B| histogram for plotting, including both references."""
    out=[]
    for r in entry_rows:
        for is_null in (0, 1):
            prefix = "null_" if is_null else ""
            key = prefix + value + "_hist"
            if key not in r:
                continue
            den = (r["lin_all_n"] if value == "lin_all" else
                   r["lin_complete_n"] if value == "lin_complete" else
                   r["n_complete"])
            for i,n in enumerate(r[key]):
                out.append({k:r[k] for k in ("species","cat","model")} |
                           {"null":is_null,"response":value,"bin":i,"n":n,
                            "fraction":n/den if den else None})
    return out

if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--bootstrap", type=int, default=0)
    args=ap.parse_args()
    raise SystemExit("Use run_phase2.py to invoke the parser and collector")
