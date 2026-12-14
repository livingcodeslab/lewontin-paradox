#!/usr/bin/env python3
"""Compare first-16 and all-64 draw estimates on a fixed site set.

The 64-draw probe emits first-16 sufficient statistics only for sites
that are eligible at both draw counts. Thus any difference is Monte
Carlo thresholding/response error, not a change in site composition.
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

from summarize2 import read_blocks, entries_for_rows


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def key(row):
    return (row["species"], row["cat"], row["model"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("directory", type=Path,
                    help="64-draw raw direction directory")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--summary", type=Path, required=True)
    args = ap.parse_args()
    pair_to_species = {r["pair"]: r["species"] for r in table(Path(
        "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv"))}
    early_rows, full_rows = [], []
    for path in sorted(args.directory.glob("GCA_*.tsv")):
        pair, direction = path.stem.rsplit(".", 1)
        for row in read_blocks(path, pair, direction, early=True):
            (early_rows if row["early"] else full_rows).append(row)
    early, _ = entries_for_rows(early_rows, pair_to_species)
    full, _ = entries_for_rows(full_rows, pair_to_species)
    emap = {key(r): r for r in early}
    fmap = {key(r): r for r in full}
    assert emap.keys() == fmap.keys()
    fields = ["species", "cat", "model", "n_complete",
              "sign_meanAbs_16", "sign_meanAbs_64",
              "sign_meanB2_16", "sign_meanB2_64",
              "null_sign_meanB2_16", "null_sign_meanB2_64",
              "ws_sign_opposes_single_16", "ws_sign_opposes_single_64",
              "null_ws_sign_opposes_single_16",
              "null_ws_sign_opposes_single_64",
              "sign_B2_contrast_16", "sign_B2_contrast_64",
              "opposition_contrast_16", "opposition_contrast_64"]
    out = []
    for k in sorted(emap):
        e, f = emap[k], fmap[k]
        assert e["n_sites"] == f["n_sites"]
        assert e["n_complete"] == f["n_complete"]
        row = {"species": k[0], "cat": k[1], "model": k[2],
               "n_complete": f["n_complete"]}
        for field in ("sign_meanAbs", "sign_meanB2",
                      "null_sign_meanB2", "ws_sign_opposes_single",
                      "null_ws_sign_opposes_single"):
            row[field + "_16"] = e.get(field)
            row[field + "_64"] = f.get(field)
        row["sign_B2_contrast_16"] = (
            e["sign_meanB2"] - e["null_sign_meanB2"])
        row["sign_B2_contrast_64"] = (
            f["sign_meanB2"] - f["null_sign_meanB2"])
        row["opposition_contrast_16"] = (
            e.get("ws_sign_opposes_single", 0) -
            e.get("null_ws_sign_opposes_single", 0))
        row["opposition_contrast_64"] = (
            f.get("ws_sign_opposes_single", 0) -
            f.get("null_ws_sign_opposes_single", 0))
        out.append(row)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields,
                                delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out)

    summaries = []
    for cat in (0, 1, 2):
        for model in ("human_2comp", "short_only", "long_shift",
                      "mean_only"):
            rs = [r for r in out if int(r["cat"]) == cat
                  and r["model"] == model]
            if not rs:
                continue
            rec = {"cat": cat, "model": model, "entries": len(rs)}
            for field in ("sign_meanAbs", "sign_meanB2",
                          "null_sign_meanB2", "ws_sign_opposes_single",
                          "null_ws_sign_opposes_single",
                          "sign_B2_contrast", "opposition_contrast"):
                a = [abs(float(r[field + "_16"]) - float(r[field + "_64"]))
                     for r in rs if r[field + "_16"] is not None
                     and r[field + "_64"] is not None]
                rec["median_abs_delta_" + field] = (
                    sorted(a)[len(a)//2] if a else None)
            rec["entries_sign_B2_16_lt_null"] = sum(
                r["sign_B2_contrast_16"] < 0 for r in rs)
            rec["entries_sign_B2_64_lt_null"] = sum(
                r["sign_B2_contrast_64"] < 0 for r in rs)
            if cat == 2:
                rec["entries_opposition_16_gt_null"] = sum(
                    r["opposition_contrast_16"] > 0 for r in rs)
                rec["entries_opposition_64_gt_null"] = sum(
                    r["opposition_contrast_64"] > 0 for r in rs)
            summaries.append(rec)
    fields2 = ["cat", "model", "entries",
               "median_abs_delta_sign_meanAbs",
               "median_abs_delta_sign_meanB2",
               "median_abs_delta_null_sign_meanB2",
               "median_abs_delta_ws_sign_opposes_single",
               "median_abs_delta_null_ws_sign_opposes_single",
               "median_abs_delta_sign_B2_contrast",
               "median_abs_delta_opposition_contrast",
               "entries_sign_B2_16_lt_null",
               "entries_sign_B2_64_lt_null",
               "entries_opposition_16_gt_null",
               "entries_opposition_64_gt_null"]
    with open(args.summary, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields2,
                                delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(summaries)
    print("wrote", args.out, args.summary)


if __name__ == "__main__":
    main()
