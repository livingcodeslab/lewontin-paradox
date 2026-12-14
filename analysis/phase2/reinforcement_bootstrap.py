#!/usr/bin/env python3
"""Genomic-block uncertainty for haplotypic reinforcement.

The raw phase2 tables already record the needed sufficient statistics.
This program reads the W/S rows once, forms the matched observed/null
block contrast

    null_lin_sumB - lin_all_sumB

(and its complete-site counterpart), and resamples identical 5-Mb
blocks within each assembly pair and alignment direction. The ratio of
summed contrasts to summed callable W/S counts is the bootstrap
replicate. Reciprocal directions are kept separate, and no raw
block table is written.
"""
import argparse
import csv
import hashlib
import math
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

MODELS = ("human_2comp", "short_only", "mean_only", "long_shift")
AWK = r'''
$1 == "phase_block" && $5 == 2 {
    key = $2 SUBSEP $3 SUBSEP $4 SUBSEP $6
    n[key] = $20; d[key] = $21; nc[key] = $25; dc[key] = $26
    next
}
$1 == "phase_block_null" && $5 == 2 {
    key = $2 SUBSEP $3 SUBSEP $4 SUBSEP $6
    if (key in n) {
        print $2, $3, $4, $6, n[key], $21-d[key], nc[key], $26-dc[key]
        delete n[key]; delete d[key]; delete nc[key]; delete dc[key]
    }
}
'''


def seed_for(text):
    digest = hashlib.sha256(text.encode()).digest()[:8]
    return int.from_bytes(digest, "big")


def block_ratio(n, d, indices):
    """Ratio of summed contrasts to summed W/S counts."""
    n = np.asarray(n)
    d = np.asarray(d)
    indices = np.asarray(indices, dtype=int)
    return float(d[indices].sum() / n[indices].sum())


def intervals(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return (float("nan"),) * 3
    return (float(np.mean(values)),
            float(np.quantile(values, .025)),
            float(np.quantile(values, .975)))


def bootstrap_direction(path, samples, rng):
    command = ["awk", "-F", "\t", "-v", "OFS=\t",
               'BEGIN{OFMT="%.17g";CONVFMT="%.17g"}' + AWK, str(path)]
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, text=True)
    data = {m: {"n": [], "d": [], "nc": [], "dc": []}
            for m in MODELS}
    assert proc.stdout is not None
    reader = csv.reader(proc.stdout, delimiter="\t")
    for fields in reader:
        model = fields[3]
        if model not in data:
            continue
        rec = data[model]
        rec["n"].append(float(fields[4]))
        rec["d"].append(float(fields[5]))
        rec["nc"].append(float(fields[6]))
        rec["dc"].append(float(fields[7]))
    proc.stdout.close()
    if proc.wait() != 0:
        raise RuntimeError(f"awk failed for {path}")
    arrays = {}
    for model, rec in data.items():
        arrays[model] = {
            "all": (np.asarray(rec["n"]), np.asarray(rec["d"])),
            "complete": (np.asarray(rec["nc"]), np.asarray(rec["dc"])),
        }
    if not any(len(v["all"][0]) for v in arrays.values()):
        return []
    reps = samples
    rows = []
    for model in MODELS:
        for eligibility in ("all", "complete"):
            n, d = arrays[model][eligibility]
            if not len(n) or n.sum() <= 0:
                continue
            point = float(d.sum() / n.sum())
            rows.append({
                "model": model, "eligibility": eligibility,
                "blocks": len(n), "n": float(n.sum()),
                "delta": point, "replicates": reps,
            })
    chunk = 10 if max(len(v["all"][0]) for v in arrays.values()) > 20000 \
        else 50
    boot = {(m, e): [] for m in MODELS for e in ("all", "complete")}
    for start in range(0, reps, chunk):
        size = min(chunk, reps - start)
        weights = rng.multinomial(
            len(next(iter(arrays.values()))["all"][0]),
            np.full(len(next(iter(arrays.values()))["all"][0]),
                   1.0 / len(next(iter(arrays.values()))["all"][0])),
            size=size).astype(float)
        for model in MODELS:
            for eligibility in ("all", "complete"):
                n, d = arrays[model][eligibility]
                if not len(n) or n.sum() <= 0:
                    continue
                den = weights @ n
                num = weights @ d
                good = den > 0
                vals = np.full(size, np.nan)
                vals[good] = num[good] / den[good]
                boot[model, eligibility].extend(vals)
    for row in rows:
        vals = boot[row["model"], row["eligibility"]]
        mean, lo, hi = intervals(vals)
        row["bootstrap_mean"] = mean
        row["ci_low"] = lo
        row["ci_high"] = hi
        row["interval_sign"] = 1 if lo > 0 else (-1 if hi < 0 else 0)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--samples", type=int, default=1000)
    ap.add_argument("--classes", nargs="*",
                    default=["hap125", "pseudo", "other"])
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pair_table = pd.read_csv(
        "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv",
        sep="\t")
    pair_to_species = dict(zip(pair_table.pair, pair_table.species))
    all_rows = []
    for label in args.classes:
        directory = args.root / label
        class_rows = []
        for path in sorted(directory.glob("GCA_*.tsv")):
            pair, direction = path.stem.rsplit(".", 1)
            rows = bootstrap_direction(
                path, args.samples, np.random.default_rng(
                    seed_for(label + "/" + pair + "/" + direction)))
            for row in rows:
                row.update({
                    "assembly_class": label,
                    "pair": pair,
                    "direction": direction,
                    "species": pair_to_species[pair],
                })
                class_rows.append(row)
        out = pd.DataFrame(class_rows)
        out.to_csv(args.out_dir / f"{label}_reinforcement_bootstrap_directions.tsv",
                   sep="\t", index=False)
        all_rows.extend(class_rows)
        print("finished", label, len(class_rows), flush=True)
    directions = pd.DataFrame(all_rows)
    directions.to_csv(args.out_dir / "reinforcement_bootstrap_directions.tsv",
                      sep="\t", index=False)

    summaries = []
    for keys, g in directions.groupby(
            ["assembly_class", "model", "eligibility"], sort=False):
        cls, model, eligibility = keys
        by_pair = {pair: z for pair, z in g.groupby("pair")}
        concordant = positive = negative = 0
        for z in by_pair.values():
            if (z.interval_sign > 0).all():
                concordant += 1
                positive += 1
            elif (z.interval_sign < 0).all():
                concordant += 1
                negative += 1
        summaries.append({
            "assembly_class": cls, "model": model,
            "eligibility": eligibility,
            "pairs_with_intervals": len(by_pair),
            "entry_direction_intervals": len(g),
            "intervals_positive": int((g.interval_sign > 0).sum()),
            "intervals_negative": int((g.interval_sign < 0).sum()),
            "intervals_include_zero": int((g.interval_sign == 0).sum()),
            "direction_concordant_pairs": concordant,
            "concordant_positive": positive,
            "concordant_negative": negative,
            "median_direction_delta": g.delta.median(),
            "median_bootstrap_mean": g.bootstrap_mean.median(),
        })
    pd.DataFrame(summaries).to_csv(
        args.out_dir / "reinforcement_bootstrap_summary.tsv",
        sep="\t", index=False)
    print("wrote", args.out_dir)


if __name__ == "__main__":
    main()
