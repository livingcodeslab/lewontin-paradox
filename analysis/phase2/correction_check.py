#!/usr/bin/env python3
"""Compare pre-review and corrected phase-2 nulls on the 15-parent pilot."""
import argparse
from pathlib import Path
import pandas as pd

PAIR_TABLE = Path(
    "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("old", type=Path)
    ap.add_argument("new", type=Path)
    ap.add_argument("--ids", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    pair_table = pd.read_csv(PAIR_TABLE, sep="\t")
    pairs = args.ids.read_text().split()
    species = set(pair_table[pair_table.pair.isin(pairs)].species)

    def load(path):
        d = pd.read_csv(path / "phase2_entries.tsv", sep="\t")
        return d[(d.model == "human_2comp") & d.species.isin(species)]

    old = load(args.old)
    new = load(args.new)
    rows = []
    comparisons = [
        ("sign_B2", "sign_meanB2", "null_sign_meanB2"),
        ("linear_B2", "lin_meanB2", "null_lin_meanB2"),
        ("sign_opposition", "ws_sign_opposes_single",
         "null_ws_sign_opposes_single"),
        ("linear_opposition", "ws_linear_opposes_single",
         "null_ws_linear_opposes_single"),
    ]
    for cat in (0, 1, 2):
        for label, observed, null in comparisons:
            if cat != 2 and "opposition" in label:
                continue
            o = old[old.cat == cat].set_index("species")
            n = new[new.cat == cat].set_index("species")
            shared = sorted(set(o.index) & set(n.index))
            old_delta = o.loc[shared, observed] - o.loc[shared, null]
            new_delta = n.loc[shared, observed] - n.loc[shared, null]
            rows.append({
                "cat": cat, "response": label, "entries": len(shared),
                "observed_old": o.loc[shared, observed].median(),
                "observed_new": n.loc[shared, observed].median(),
                "null_old": o.loc[shared, null].median(),
                "null_new": n.loc[shared, null].median(),
                "positive_old": int((old_delta > 0).sum()),
                "positive_new": int((new_delta > 0).sum()),
                "negative_old": int((old_delta < 0).sum()),
                "negative_new": int((new_delta < 0).sum()),
            })
    pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
