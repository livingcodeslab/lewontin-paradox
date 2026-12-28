#!/usr/bin/env python3
"""Higher-replicate fixed-parameter simulations for full-model range uncertainty."""
from __future__ import annotations
import argparse
import numpy as np
import simulate as s

SCEN = {
    "gamma_0135": (0.0, 0.0135, s.m.DELTA),
    "gamma_0140": (0.0, 0.0140, s.m.DELTA),
    "gamma_0200": (0.0, 0.0200, s.m.DELTA),
    "gamma_0500": (0.0, 0.0500, s.m.DELTA),
}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=256)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--n-grid", type=int, default=37)
    args = ap.parse_args()
    Ncs = np.logspace(4, 13, args.n_grid)
    s.run_scenarios(SCEN, Ncs, args.replicates, args.workers, args.threads,
                    "stage5_range_validation", seed_base=5501)

if __name__ == "__main__":
    main()
