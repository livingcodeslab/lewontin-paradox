#!/usr/bin/env python3
"""Summarize direction-stratified genomic-block bootstrap intervals.

Each interval belongs to one assembly pair and one alignment direction.
The direction-concordant count is deliberately conservative: every
available direction for an entry must exclude zero in the same direction.
It does not treat reciprocal alignments as independent genomic samples.
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

METRICS = {
    "GC-conserving": {"sign_abs", "sign_B2", "sat_B2", "lin_B2"},
    "W/S": {"sign_abs", "sign_B2", "sat_B2", "lin_B2",
            "ws_sign_opposed", "ws_linear_opposed"},
}


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("directory", type=Path)
    ap.add_argument("--ids", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = read_tsv(args.directory / "phase2_bootstrap.tsv")
    n_pairs = len(args.ids.read_text().split())
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["cat"], row["metric"]].append(row)
    out = []
    for (cat, metric), rs in sorted(grouped.items()):
        by_pair = defaultdict(list)
        for row in rs:
            by_pair[row["pair"]].append(row)
        intervals_pos = intervals_neg = intervals_zero = 0
        concordant = concordant_pos = concordant_neg = 0
        for pair, directions in by_pair.items():
            signs = set()
            all_exclude = True
            for row in directions:
                lo = float(row["contrast_lo"])
                hi = float(row["contrast_hi"])
                if lo > 0:
                    intervals_pos += 1
                    signs.add(1)
                elif hi < 0:
                    intervals_neg += 1
                    signs.add(-1)
                else:
                    intervals_zero += 1
                    all_exclude = False
            if all_exclude and len(signs) == 1:
                concordant += 1
                if 1 in signs:
                    concordant_pos += 1
                else:
                    concordant_neg += 1
        out.append({
            "cat": cat, "metric": metric, "pairs_total": n_pairs,
            "pairs_with_intervals": len(by_pair),
            "entry_direction_intervals": len(rs),
            "intervals_positive": intervals_pos,
            "intervals_negative": intervals_neg,
            "intervals_include_zero": intervals_zero,
            "direction_concordant_pairs": concordant,
            "concordant_positive": concordant_pos,
            "concordant_negative": concordant_neg,
        })
    fields = ["cat", "metric", "pairs_total", "pairs_with_intervals",
              "entry_direction_intervals", "intervals_positive",
              "intervals_negative", "intervals_include_zero",
              "direction_concordant_pairs", "concordant_positive",
              "concordant_negative"]
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
