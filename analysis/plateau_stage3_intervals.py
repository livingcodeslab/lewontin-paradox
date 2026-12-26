#!/usr/bin/env python3
"""Stage 3 sensitivity to the 89 audited census intervals (point/low/high).

This reuses the three full-sample joint parameter sets fitted by Stage 2 from
the census-interval endpoints and evaluates deterministic k profiles.  It is a
compact inheritance check for Stage 3; the main profiles and bootstrap are in
plateau_stage3.py.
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

OUT = ROOT / "analysis" / "plateau_stage3"

def main():
    g = s1.load_primary()
    g_current = s2.current_paf_primary(g)
    models = pd.read_csv(ROOT / "analysis/plateau_joint/joint_interval_sensitivity.tsv", sep="\t")
    rows = []
    for _, fit in models.iterrows():
        model = s3.params_from_fit(fit)
        endpoint = fit["endpoint"]
        for k in s3.K_GRID:
            loss = s3.deterministic_loss(g, model, float(k), s3.QTAIL)
            rows.append(dict(endpoint=endpoint, n_intervals=int(fit["n_intervals"]),
                             k=float(k), A=(float("inf") if k == 0 else float(1.0 / k)),
                             loss=loss["loss"], pi_total_loss=loss["pi_total"],
                             pi_ch_loss=loss["pi_ch"], pi_co_loss=loss["pi_co"],
                             stage2_A_hat=float(fit["A_hat"])))
    d = pd.DataFrame(rows)
    d["min_loss"] = d.groupby("endpoint").loss.transform("min")
    d["within_near"] = d.loss <= d.min_loss * (1.0 + s3.NEAR_TOL)
    d.to_csv(OUT / "stage3_interval_sensitivity.tsv", sep="\t", index=False)
    print("wrote", OUT / "stage3_interval_sensitivity.tsv")

if __name__ == "__main__":
    main()
