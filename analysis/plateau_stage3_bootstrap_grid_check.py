#!/usr/bin/env python3
"""Check sensitivity of bootstrap near-optimal classification to an off-grid k.

Reproduces the legacy full-sample bootstrap replicate 11 draw and compares the
frozen-grid loss profile with the off-grid point k=12.5.  This documents that
the frozen-grid near-optimal fraction is grid-dependent, not free of
discretization effects.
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


def main():
    g = s1.load_primary()
    gc = s2.current_paf_primary(g)
    train = s3.get_train_df("legacy_primary", "full_sample", "full", g, gc).reset_index(drop=True)
    rng = np.random.default_rng(s3.BOOT_SEED)
    idxs = [rng.integers(0, len(train), len(train)) for _ in range(s3.BOOT_B)]
    b = 11
    sample = train.iloc[idxs[b]].copy()
    sample["nc"] = sample["nc"].to_numpy(dtype=float)
    model = s2.fit_joint(sample)
    losses = []
    for k in s3.K_GRID:
        L = s3.deterministic_loss(sample, model, float(k), s3.LOSS_QS)["loss"]
        losses.append((float(k), L))
    best_k, best_loss = min(losses, key=lambda t: t[1])
    k0 = dict(losses)[0.0]
    k125 = s3.deterministic_loss(sample, model, 12.5, s3.LOSS_QS)["loss"]
    row = dict(mask="legacy_primary", split="full_sample", heldout_group="full",
               bootstrap=b, best_k_frozen=float(best_k),
               frozen_min_loss=float(best_loss), loss_k0=float(k0),
               loss_k12_5=float(k125),
               k0_excess_pct_vs_frozen_min=float((k0 - best_loss) / best_loss * 100.0),
               k0_excess_pct_vs_k12_5=float((k0 - k125) / k125 * 100.0),
               k12_5_is_new_min=bool(k125 < best_loss),
               k0_within_1pct_frozen=bool((k0 - best_loss) / best_loss <= 0.01),
               k0_within_1pct_with_k12_5=bool((k0 - k125) / k125 <= 0.01))
    d = pd.DataFrame([row])
    d.to_csv(s3.OUT / "stage3_bootstrap_grid_resolution.tsv", sep="\t", index=False)
    print(d.to_string(index=False))


if __name__ == "__main__":
    main()
