#!/usr/bin/env python3
"""Build corrected local-null-block and run-edge sensitivity tables."""
import argparse
from pathlib import Path
import pandas as pd

PAIR_TABLE = Path(
    "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv")


def gc_combined(d):
    rows = []
    for (species, model), g in d[d.cat.isin([0, 1])].groupby(
            ["species", "model"]):
        ns = g.n_complete.sum()
        nl = g.lin_all_n.sum()
        rows.append({
            "species": species, "model": model, "cat": "GC-conserving",
            "n_complete": ns,
            "sign_B2": g.sign_sumB2.sum() / ns,
            "null_sign_B2": g.null_sign_sumB2.sum() / ns,
            "lin_B2": g.lin_all_sumB2.sum() / nl,
            "null_lin_B2": g.null_lin_all_sumB2.sum() / nl,
        })
    return pd.DataFrame(rows)


def human_ws(d):
    z = d[(d.model == "human_2comp") & (d.cat == 2)].copy()
    z["cat"] = "W/S"
    z["sign_B2"] = z.sign_meanB2
    z["null_sign_B2"] = z.null_sign_meanB2
    z["lin_B2"] = z.lin_meanB2
    z["null_lin_B2"] = z.null_lin_meanB2
    z["ws_sign_opposed"] = z.ws_sign_opposes_single
    z["ws_linear_opposed"] = z.ws_linear_opposes_single
    z["null_ws_sign_opposed"] = z.null_ws_sign_opposes_single
    z["null_ws_linear_opposed"] = z.null_ws_linear_opposes_single
    return z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    args = ap.parse_args()
    root = args.root
    pair_table = pd.read_csv(PAIR_TABLE, sep="\t")
    parent_pairs = (root / "parents.ids").read_text().split()
    parent_species = set(pair_table[pair_table.pair.isin(parent_pairs)].species)

    def load(path):
        d = pd.read_csv(path / "phase2_entries.tsv", sep="\t")
        return d[d.model == "human_2comp"]

    # Local-null block size. The 20-variant condition is the full
    # haplotype-labelled run restricted to the 15-parent subset.
    frames = []
    for block, path in ((20, root / "hap125"),
                        (5, root / "parents_null5"),
                        (100, root / "parents_null100")):
        d = load(path)
        d = d[d.species.isin(parent_species)]
        gc = gc_combined(d)
        gc["null_block"] = block
        ws = human_ws(d)
        ws["null_block"] = block
        frames.extend([gc, ws])
    null = pd.concat(frames, ignore_index=True)
    null = null[["null_block", "species", "cat", "n_complete",
                 "sign_B2", "null_sign_B2", "lin_B2", "null_lin_B2",
                 "ws_sign_opposed", "null_ws_sign_opposed",
                 "ws_linear_opposed", "null_ws_linear_opposed"]]
    null.to_csv(root / "null_block_sensitivity.tsv", sep="\t", index=False)

    # Run-edge sensitivity. The 0-kb condition is the same haplotype-
    # labelled run restricted to the same 15 species.
    rows = []
    for edge, path in ((0, root / "hap125"),
                       (5000, root / "parents_edge5k"),
                       (20000, root / "parents_edge20k")):
        d = load(path)
        d = d[d.species.isin(parent_species)]
        for _, r in d.iterrows():
            rows.append({"edge_bp": edge, "species": r.species,
                         "cat": int(r["cat"]), "lin_B2": r.lin_meanB2,
                         "lin_meanAbs": r.lin_meanAbs,
                         "lin_all_n": r.lin_all_n,
                         "sign_B2": r.sign_meanB2})
    pd.DataFrame(rows).to_csv(root / "edge_sensitivity.tsv", sep="\t",
                              index=False)
    print("wrote", root / "null_block_sensitivity.tsv")
    print("wrote", root / "edge_sensitivity.tsv")


if __name__ == "__main__":
    main()
