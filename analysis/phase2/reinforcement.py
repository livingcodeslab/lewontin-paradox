#!/usr/bin/env python3
"""Haplotypic reinforcement of the focal S allele at W/S sites.

For the run-local linear estimator the focal W allele contributes -1
through K(0)=1. Removing it and reversing orientation gives the
surrounding S-bearing haplotype's weighted GC contrast:

    R_obs  = -1 - lin_meanB
    R_null = -1 - null_lin_meanB
    delta  = R_obs - R_null = null_lin_meanB - lin_meanB.

The same definition uses lin_complete_meanB for the matched complete
site set. Positive delta is excess reinforcement relative to the
conditional local-phase null. It is a description of local haplotype
organization, not a transmission estimate.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PAIR_TABLE = Path(
    "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv")
DENSITY = Path(
    "results/vgp500/v1/swdef_audit/tract_opportunity.tsv")
DATASET = Path(
    "results/vgp500/v1/swdef_audit/analysis_dataset_swdef.tsv")
MODELS = ("human_2comp", "short_only", "mean_only", "long_shift")


def reinforcement_contrasts(lin_obs, lin_null):
    """Return S-oriented surrounding contrasts and their paired excess."""
    r_obs = -1.0 - lin_obs
    r_null = -1.0 - lin_null
    return r_obs, r_null, r_obs - r_null


def rho(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    keep = np.isfinite(x) & np.isfinite(y)
    if keep.sum() < 3 or np.std(x[keep]) == 0 or np.std(y[keep]) == 0:
        return float("nan")
    return float(spearmanr(x[keep], y[keep]).statistic)


def summarize_group(g, keys):
    cls, subgroup, model, eligibility = keys
    return {
        "assembly_class": cls, "subgroup": subgroup,
        "model": model, "eligibility": eligibility,
        "n": len(g), "positive": int((g.delta > 0).sum()),
        "negative": int((g.delta < 0).sum()),
        "zero": int((g.delta == 0).sum()),
        "median_delta": g.delta.median(),
        "q25_delta": g.delta.quantile(.25),
        "q75_delta": g.delta.quantile(.75),
        "mean_delta": g.delta.mean(),
        "median_R_observed": g.R_observed.median(),
        "median_R_null": g.R_null.median(),
        "rho_pi_ch_core": rho(g.pi_ch_core, g.delta),
        "rho_callable_fraction": rho(g.callable_fraction, g.delta),
        "rho_complete_fraction": rho(g.complete_fraction, g.delta),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pair_table = pd.read_csv(PAIR_TABLE, sep="\t")
    parent_species = set(pair_table[pair_table.pair.isin(
        (args.root / "parents.ids").read_text().split())].species)
    density = pd.read_csv(DENSITY, sep="\t")[["species", "pi_ch_core"]]
    clades = pd.read_csv(DATASET, sep="\t")[["species", "class", "order"]]

    frames = []
    for label, directory in (("haplotype_labelled", "hap125"),
                             ("pseudohaplotype", "pseudo"),
                             ("other", "other")):
        e = pd.read_csv(args.root / directory / "phase2_entries.tsv",
                        sep="\t")
        e = e[e.cat == 2].copy()
        e["assembly_class"] = label
        e["subgroup"] = np.where(
            label == "haplotype_labelled",
            np.where(e.species.isin(parent_species),
                     "maternal_paternal", "haplotype_1_2"),
            label)
        frames.append(e)
    entries = pd.concat(frames, ignore_index=True)
    entries = entries.merge(density, on="species", how="left")
    entries = entries.merge(clades, on="species", how="left")

    rows = []
    for _, r in entries.iterrows():
        base = {
            "assembly_class": r.assembly_class,
            "subgroup": r.subgroup,
            "species": r.species,
            "model": r.model,
            "clade": r["class"],
            "order": r.order,
            "pi_ch_core": r.pi_ch_core,
            "callable_fraction": r.lin_frac,
            "complete_fraction": r.complete_frac,
        }
        for eligibility, prefix in (("all", "lin"),
                                    ("complete", "lin_complete")):
            obs_col = prefix + "_meanB"
            null_col = "null_" + prefix + "_meanB"
            r_obs, r_null, delta = reinforcement_contrasts(
                r[obs_col], r[null_col])
            rows.append({**base,
                         "eligibility": eligibility,
                         "R_observed": r_obs,
                         "R_null": r_null,
                         "delta": delta})
    out = pd.DataFrame(rows)
    out.to_csv(args.out_dir / "reinforcement_entries.tsv",
               sep="\t", index=False)

    summaries = []
    for keys, g in out.groupby(["assembly_class", "model", "eligibility"],
                               sort=False):
        summaries.append(summarize_group(
            g, (keys[0], "all", keys[1], keys[2])))
    for keys, g in out.groupby(["assembly_class", "subgroup", "model",
                                "eligibility"], sort=False):
        summaries.append(summarize_group(g, keys))
    summary = pd.DataFrame(summaries)
    summary.to_csv(args.out_dir / "reinforcement_summary.tsv",
                   sep="\t", index=False)

    consistency = []
    for (cls, subgroup, eligibility), g in out.groupby(
            ["assembly_class", "subgroup", "eligibility"], sort=False):
        wide = g.pivot(index="species", columns="model", values="delta")
        wide = wide.dropna()
        consistency.append({
            "assembly_class": cls, "subgroup": subgroup,
            "eligibility": eligibility, "n": len(wide),
            "positive_all_models": int((wide > 0).all(axis=1).sum()),
            "negative_all_models": int((wide < 0).all(axis=1).sum()),
            "median_min_model_delta": wide.min(axis=1).median(),
            "median_max_model_delta": wide.max(axis=1).median(),
        })
    pd.DataFrame(consistency).to_csv(
        args.out_dir / "reinforcement_model_consistency.tsv",
        sep="\t", index=False)

    clade_rows = []
    human = out[(out.model == "human_2comp")]
    for keys, g in human.groupby(["assembly_class", "eligibility",
                                  "clade"], sort=False):
        cls, eligibility, clade = keys
        if pd.isna(clade) or clade == "NA":
            continue
        clade_rows.append({
            "assembly_class": cls, "eligibility": eligibility,
            "clade": clade, "n": len(g),
            "positive": int((g.delta > 0).sum()),
            "median_delta": g.delta.median(),
            "rho_pi_ch_core": rho(g.pi_ch_core, g.delta),
        })
    pd.DataFrame(clade_rows).to_csv(
        args.out_dir / "reinforcement_clades.tsv", sep="\t", index=False)

    retention = []
    for keys, g in human.groupby(["assembly_class", "eligibility"],
                                 sort=False):
        cls, eligibility = keys
        g = g.copy()
        g["retention_quartile"] = pd.qcut(
            g["complete_fraction"], 4, labels=False, duplicates="drop")
        for quartile, z in g.groupby("retention_quartile"):
            retention.append({
                "assembly_class": cls, "eligibility": eligibility,
                "retention_metric": "complete_fraction",
                "retention_quartile": int(quartile), "n": len(z),
                "retention_fraction_median": z.complete_fraction.median(),
                "callable_fraction_median": z.callable_fraction.median(),
                "positive": int((z.delta > 0).sum()),
                "median_delta": z.delta.median(),
            })
    pd.DataFrame(retention).to_csv(
        args.out_dir / "reinforcement_retention.tsv",
        sep="\t", index=False)

    def add_delta(d):
        d = d.copy()
        d["R_observed"] = -1.0 - d.lin_meanB
        d["R_null"] = -1.0 - d.null_lin_meanB
        d["delta"] = d.R_observed - d.R_null
        d["R_complete_observed"] = -1.0 - d.lin_complete_meanB
        d["R_complete_null"] = -1.0 - d.null_lin_complete_meanB
        d["delta_complete"] = (
            d.R_complete_observed - d.R_complete_null)
        return d

    def long_delta(d, label, value):
        d = add_delta(d)
        rows = []
        for _, r in d[d.cat == 2].iterrows():
            for model in MODELS:
                if r.model != model:
                    continue
                rows.append({
                    label: value, "species": r.species, "model": model,
                    "all_delta": r.delta,
                    "complete_delta": r.delta_complete,
                })
        return rows

    if all((args.root / name).is_dir() for name in
           ("parents_null5", "parents_null100")):
        rows = []
        for block, name in ((20, "hap125"), (5, "parents_null5"),
                            (100, "parents_null100")):
            d = pd.read_csv(args.root / name / "phase2_entries.tsv",
                            sep="	")
            d = d[d.species.isin(parent_species)]
            rows.extend(long_delta(d, "null_block", block))
        null_blocks = pd.DataFrame(rows)
        null_blocks.to_csv(args.out_dir / "reinforcement_null_blocks.tsv",
                           sep="	", index=False)
        summary_rows = []
        for keys, g in null_blocks.groupby(
                ["null_block", "model"], sort=False):
            block, model = keys
            for eligibility in ("all", "complete"):
                delta = g[eligibility + "_delta"]
                summary_rows.append({
                    "null_block": block, "model": model,
                    "eligibility": eligibility, "n": len(g),
                    "positive": int((delta > 0).sum()),
                    "median_delta": delta.median(),
                    "q25_delta": delta.quantile(.25),
                    "q75_delta": delta.quantile(.75),
                })
        pd.DataFrame(summary_rows).to_csv(
            args.out_dir / "reinforcement_null_block_summary.tsv",
            sep="	", index=False)

    if all((args.root / name).is_dir() for name in
           ("parents_edge5k", "parents_edge20k")):
        rows = []
        for edge, name in ((0, "hap125"), (5000, "parents_edge5k"),
                           (20000, "parents_edge20k")):
            d = pd.read_csv(args.root / name / "phase2_entries.tsv",
                            sep="	")
            d = d[d.species.isin(parent_species)]
            rows.extend(long_delta(d, "edge_bp", edge))
        edges = pd.DataFrame(rows)
        edges.to_csv(args.out_dir / "reinforcement_edges.tsv",
                     sep="	", index=False)
        summary_rows = []
        for keys, g in edges.groupby(["edge_bp", "model"], sort=False):
            edge, model = keys
            for eligibility in ("all", "complete"):
                delta = g[eligibility + "_delta"]
                summary_rows.append({
                    "edge_bp": edge, "model": model,
                    "eligibility": eligibility, "n": len(g),
                    "positive": int((delta > 0).sum()),
                    "median_delta": delta.median(),
                    "q25_delta": delta.quantile(.25),
                    "q75_delta": delta.quantile(.75),
                })
        pd.DataFrame(summary_rows).to_csv(
            args.out_dir / "reinforcement_edge_summary.tsv",
            sep="	", index=False)
    print("wrote", args.out_dir)


if __name__ == "__main__":
    main()
