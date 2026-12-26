#!/usr/bin/env python3
"""Deterministic held-out scores for fitted growth and cap models.

Uses the frozen Stage 2 training fits and deterministic hybrid quantiles.
Models compared: uncapped deterministic growth, the Stage 2 fitted cap scale
A_hat evaluated deterministically, and the deterministic training-grid best
cap (best_k from stage3_near_optimal.tsv).
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_stage3 as s3
import plateau_target as s1
import plateau_joint as s2

OUT = s3.OUT


def main():
    g = s1.load_primary()
    g_current = s2.current_paf_primary(g)
    fits = pd.read_csv(ROOT / "analysis/plateau_joint/joint_model_fits.tsv", sep="\t")
    near = pd.read_csv(OUT / "stage3_near_optimal.tsv", sep="\t")
    hold = fits[fits.split != "full_sample"].copy()
    rows = []
    for _, fit in hold.iterrows():
        mask, split, group = fit["mask"], fit["split"], fit["heldout_group"]
        df = g if mask == "legacy_primary" else g_current
        train, test = s2.select_test_train(df, split, group)
        model = s3.params_from_fit(fit)
        x = np.log10(test.nc.to_numpy(dtype=float)) - 7.0
        muT, sigT = s3.mu_sig(x, model["params_T"])
        muP, sigP = s3.mu_sig(x, model["params_p"])
        regs = s3._regions(test, train)
        nr = near[(near["mask"] == mask) & (near["split"] == split) &
                  (near["heldout_group"] == group)]
        best_k = float(nr["best_k"].iloc[0]) if len(nr) else 0.0
        A2 = float(fit["A_hat"])
        k_stage2 = 0.0 if not np.isfinite(A2) else 1.0 / A2
        models = {
            "deterministic_growth": 0.0,
            "deterministic_cap_stage2_A": k_stage2,
            "deterministic_cap_grid_best": best_k,
        }
        for mname, k in models.items():
            q = s3.deterministic_quantiles(muT, sigT, muP, sigP, model["rho"],
                                           k, s3.QTAIL)
            for comp in s1.COMPONENTS:
                for j, qq in enumerate(s3.QTAIL):
                    for reg in s3.EXTRAP_REGIONS:
                        sc = s3._score_arrays(test, comp, float(qq), q[comp][:, j], regs[reg])
                        if sc is None:
                            continue
                        rows.append(dict(mask=mask, split=split, heldout_group=group,
                                         region=reg, component=comp, quantile=float(qq),
                                         model=mname, k=k,
                                         pinball_loss=sc["pinball_loss"],
                                         coverage=sc["coverage"], n=sc["n"]))
    scores = pd.DataFrame(rows)
    scores.to_csv(OUT / "stage3_deterministic_heldout_fold_scores.tsv", sep="\t", index=False)
    summ = []
    for keys, d in scores.groupby(["mask", "region", "component", "quantile", "model"]):
        summ.append(dict(mask=keys[0], region=keys[1], component=keys[2],
                         quantile=float(keys[3]), model=keys[4], n_folds=len(d),
                         n_total=int(d.n.sum()),
                         mean_pinball_loss=float(d.pinball_loss.mean()),
                         mean_coverage=float(d.coverage.mean()),
                         weighted_coverage=float(np.average(d.coverage, weights=d.n))))
    summary = pd.DataFrame(summ)
    summary.to_csv(OUT / "stage3_deterministic_heldout_summary.tsv", sep="\t", index=False)
    # Fitted-cap vs deterministic-growth contrasts on loss and coverage.
    cmp_rows = []
    for keys, d in summary.groupby(["mask", "region", "component", "quantile"]):
        base = d[d["model"] == "deterministic_growth"]
        if len(base) != 1:
            continue
        b = base.iloc[0]
        for _, r in d.iterrows():
            if r["model"] == "deterministic_growth":
                continue
            cmp_rows.append(dict(
                mask=keys[0], region=keys[1], component=keys[2],
                quantile=float(keys[3]), model=r["model"],
                mean_pinball_loss=float(r["mean_pinball_loss"]),
                growth_pinball_loss=float(b["mean_pinball_loss"]),
                relative_loss_vs_growth=float((r["mean_pinball_loss"] - b["mean_pinball_loss"]) / b["mean_pinball_loss"]),
                mean_coverage=float(r["mean_coverage"]),
                growth_mean_coverage=float(b["mean_coverage"]),
                weighted_coverage=float(r["weighted_coverage"]),
                growth_weighted_coverage=float(b["weighted_coverage"]),
                delta_weighted_coverage=float(r["weighted_coverage"] - b["weighted_coverage"]),
            ))
    pd.DataFrame(cmp_rows).to_csv(OUT / "stage3_heldout_cap_comparison.tsv", sep="\t", index=False)
    # Dedicated 109-taxon legacy threshold holdout rows.
    th = scores[(scores["mask"] == "legacy_primary") &
                (scores["split"] == "census_holdout") &
                (scores["heldout_group"] == "nc_ge_1e7") &
                (scores["region"] == "all")]
    th.to_csv(OUT / "stage3_deterministic_threshold_holdout.tsv", sep="\t", index=False)
    print("wrote", OUT / "stage3_deterministic_heldout_summary.tsv")


if __name__ == "__main__":
    main()
