#!/usr/bin/env python3
"""Broad convergence audit over all 30 Stage 2 fitted training sets.

Compares the production hybrid quantile engine with the higher-order
reference rule at representative k values using the six-quantile objective
grid. Writes stage3_numerical_convergence_all_fits.tsv.
"""
from __future__ import annotations
import os
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import numpy as np
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_stage3 as s3
import plateau_target as s1
import plateau_joint as s2

K_CHECK = (50.0, 100.0, 1000.0, 10000.0)


def main():
    g = s1.load_primary()
    gc = s2.current_paf_primary(g)
    fits = pd.read_csv(ROOT / "analysis/plateau_joint/joint_model_fits.tsv", sep="\t")
    tasks = []
    for _, fit in fits.iterrows():
        mask, split, group = fit["mask"], fit["split"], fit["heldout_group"]
        train = s3.get_train_df(mask, split, group, g, gc)
        for k in K_CHECK:
            tasks.append((mask, split, group, fit.to_dict(), train, float(k)))
    with ProcessPoolExecutor(max_workers=min(16, os.cpu_count() or 1)) as ex:
        parts = list(ex.map(s3._conv_task, tasks))
    rows = [r for part in parts for r in part]
    d = pd.DataFrame(rows)
    d.to_csv(s3.OUT / "stage3_numerical_convergence_all_fits.tsv", sep="\t", index=False)
    print("max_rel_diff", d.max_rel_diff.max(), "rows", len(d))


if __name__ == "__main__":
    main()
