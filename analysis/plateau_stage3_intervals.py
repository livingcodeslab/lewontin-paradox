#!/usr/bin/env python3
"""Stage 3 sensitivity to the 89 audited census intervals and four cutoffs.

For the three census-interval endpoint models fitted by Stage 2, the census
values are actually substituted at the documented point/low/high endpoints
before evaluating the deterministic six-quantile profiles.  The four audited
Stage 2 cutoff fits are evaluated on their corresponding Nc >= cutoff subsets.
"""
from __future__ import annotations
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_stage3 as s3
import plateau_target as s1
import plateau_joint as s2


def _profile(df: pd.DataFrame, fit, extra: dict):
    model = s3.params_from_fit(fit)
    rows = []
    for k in s3.K_GRID:
        loss = s3.deterministic_loss(df, model, float(k), s3.LOSS_QS)
        rows.append(dict(**extra, n=len(df), k=float(k),
                         A=(float("inf") if k == 0 else float(1.0 / k)),
                         loss=loss["loss"], pi_total_loss=loss["pi_total"],
                         pi_ch_loss=loss["pi_ch"], pi_co_loss=loss["pi_co"],
                         stage2_A_hat=float(fit["A_hat"])))
    d = pd.DataFrame(rows)
    d["min_loss"] = d.groupby([c for c in extra if c in ("endpoint", "cutoff")]).loss.transform("min")
    d["within_near"] = d.loss <= d.min_loss * (1.0 + s3.NEAR_TOL)
    return d


def main():
    g = s1.load_primary()
    intervals = s1.build_census_intervals(g)
    models = pd.read_csv(ROOT / "analysis/plateau_joint/joint_interval_sensitivity.tsv", sep="\t")
    out_rows = []
    for _, fit in models.iterrows():
        endpoint = str(fit["endpoint"])
        gg = g.copy()
        if endpoint != "point":
            for _, rec in intervals.iterrows():
                gg.loc[gg.species == rec["species"], "nc"] = rec[endpoint]
        out_rows.append(_profile(gg, fit, dict(endpoint=endpoint,
                                               n_intervals=int(fit["n_intervals"]))))
    d = pd.concat(out_rows, ignore_index=True)
    d.to_csv(s3.OUT / "stage3_interval_sensitivity.tsv", sep="\t", index=False)

    cut = pd.read_csv(ROOT / "analysis/plateau_joint/joint_cutoff_sensitivity.tsv", sep="\t")
    crows = []
    for _, fit in cut.iterrows():
        cutoff = float(fit["cutoff"])
        gg = g[g.nc.to_numpy(dtype=float) >= cutoff].copy()
        crows.append(_profile(gg, fit, dict(cutoff=cutoff)))
    dc = pd.concat(crows, ignore_index=True)
    dc.to_csv(s3.OUT / "stage3_cutoff_sensitivity.tsv", sep="\t", index=False)
    print("wrote", s3.OUT / "stage3_interval_sensitivity.tsv")
    print("wrote", s3.OUT / "stage3_cutoff_sensitivity.tsv")


if __name__ == "__main__":
    main()
