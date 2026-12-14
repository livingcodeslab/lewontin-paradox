#!/usr/bin/env python3
"""Summarize directional-exposure classes without pooling assemblies."""
import argparse
from pathlib import Path
import pandas as pd

METRICS = [
    "sign_meanAbs", "sign_meanB2", "null_sign_meanB2",
    "lin_meanB2", "null_lin_meanB2",
    "ws_sign_opposes_single", "null_ws_sign_opposes_single",
    "ws_linear_opposes_single", "null_ws_linear_opposes_single",
]


def combined_gc(d):
    d = d[d.cat.isin([0, 1])]
    rows = []
    for (species, model), g in d.groupby(["species", "model"]):
        ns = g.n_complete.sum()
        nl = g.lin_all_n.sum()
        row = {"species": species, "model": model,
               "n_complete": ns, "lin_all_n": nl}
        for c in METRICS:
            if c in ("sign_meanAbs", "sign_meanB2", "null_sign_meanB2"):
                source = {"sign_meanAbs": "sign_sumAbs",
                          "sign_meanB2": "sign_sumB2",
                          "null_sign_meanB2": "null_sign_sumB2"}[c]
                row[c] = g[source].sum() / ns
            elif c in ("lin_meanB2", "null_lin_meanB2"):
                source = {"lin_meanB2": "lin_all_sumB2",
                          "null_lin_meanB2": "null_lin_all_sumB2"}[c]
                row[c] = g[source].sum() / nl
            else:
                row[c] = float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    classes = [
        ("haplotype_labelled_125", args.root / "hap125"),
        ("pseudohaplotype", args.root / "pseudo"),
        ("other", args.root / "other"),
    ]
    rows = []
    for label, directory in classes:
        e = pd.read_csv(directory / "phase2_entries.tsv", sep="\t")
        e = e[e.model == "human_2comp"]
        gc = combined_gc(e)
        gc["response"] = "GC-conserving"
        ws = e[e.cat == 2].copy()
        ws["response"] = "W/S"
        ids = directory.parent / (directory.name + ".ids")
        n_pairs = len(ids.read_text().split())
        for response, d in (("GC-conserving", gc), ("W/S", ws)):
            row = {"assembly_class": label, "response": response,
                   "n_pairs": n_pairs, "n_entries": len(d)}
            for c in METRICS:
                row[c] = (d[c].median() if c in d and d[c].notna().any()
                         else float("nan"))
            for source, prefix in (("sign_meanB2", "sign_B2"),
                                   ("lin_meanB2", "linear_B2")):
                delta = d[source] - d["null_" + source]
                row[prefix + "_greater_n"] = int((delta > 0).sum())
                row[prefix + "_less_n"] = int((delta < 0).sum())
            if response == "W/S":
                for source, prefix in (
                        ("ws_sign_opposes_single", "opposition_sign"),
                        ("ws_linear_opposes_single", "opposition_linear")):
                    delta = d[source] - d["null_" + source]
                    row[prefix + "_greater_n"] = int((delta > 0).sum())
            rows.append(row)
    counts = ["sign_B2_greater_n", "sign_B2_less_n",
              "linear_B2_greater_n", "linear_B2_less_n",
              "opposition_sign_greater_n",
              "opposition_linear_greater_n"]
    columns = (["assembly_class", "response", "n_pairs", "n_entries"]
               + METRICS + counts)
    pd.DataFrame(rows)[columns].to_csv(args.out, sep="\t", index=False)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
