#!/usr/bin/env python3
"""Local fine-log-grid simulations around the beta=0.1 crossovers for calibrated derivative support."""
from __future__ import annotations
import argparse, math, os, subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd
import model as m
import simulate as s

OUT = Path(__file__).resolve().parent
# coarse crossing centers (log10 Nc) from range_uncertainty point estimates; offsets +/-0.4 dex
CENTERS = {
    "single_S_ref": 6.6099, "dual_ref": 6.6224, "gamma_0135": 7.7865,
    "gamma_0140": 7.7274, "gamma_0200": 7.6147, "gamma_0500": 7.1436,
}
ALPHA_GAMMA = {
    "single_S_ref": (0.0, m.DELTA), "dual_ref": (m.DELTA, m.DELTA),
    "gamma_0135": (0.0, 0.0135), "gamma_0140": (0.0, 0.0140),
    "gamma_0200": (0.0, 0.0200), "gamma_0500": (0.0, 0.0500),
}
OFFSETS = [-0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.4]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=1024)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--threads", type=int, default=3)
    args = ap.parse_args()
    binp = s.ensure_bin()
    jobs = []
    for i, (name, center) in enumerate(CENTERS.items()):
        alpha, gamma = ALPHA_GAMMA[name]
        for j, off in enumerate(OFFSETS):
            Nc = 10.0 ** (center + off)
            p = s.params_for(Nc, alpha, gamma, m.DELTA)
            seed = s.splitmix64(300001 + 1000003 * (1000 * i + j + 1) + 551)
            jobs.append((binp, Nc, name, float(alpha), float(gamma), m.DELTA,
                         int(args.replicates), seed, int(args.threads)))
    rows = []; raw_rows = []
    with ThreadPoolExecutor(max_workers=int(args.workers)) as ex:
        futs = [ex.submit(s.run_job, j) for j in jobs]
        for f in as_completed(futs):
            row, raw = f.result(); rows.append(row); raw_rows.extend(raw)
    df = pd.DataFrame(rows).sort_values(["scenario", "Nc"])
    rdf = pd.DataFrame(raw_rows).sort_values(["scenario", "Nc", "replicate"])
    df.to_csv(OUT / "stage5_crossing_validation_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    rdf.to_csv(OUT / "stage5_crossing_validation_replicates.tsv", sep="\t", index=False, float_format="%.12g")
    print("wrote crossing validation", len(df), len(rdf))

if __name__ == "__main__":
    main()
