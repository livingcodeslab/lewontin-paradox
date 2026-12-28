#!/usr/bin/env python3
"""Stage 5 preference-region scan across fixed biases and the full Nc grid."""
from __future__ import annotations
import argparse
import numpy as np
import simulate as s


def scenario_map():
    sc = {}
    gammas = [0.0, 0.002, 0.005, 0.008, 0.010, 0.012, 0.013, 0.0132,
              0.0134, 0.0135, 0.0136, 0.014, 0.016, 0.020, 0.050, 0.100,
              0.178, 0.300, 0.500]
    for g in gammas:
        sc[f"a0_g{g:.4f}"] = (0.0, g, s.m.DELTA)
    for g in [0.005, 0.010, 0.013, 0.0135, 0.014, 0.016, 0.020, 0.050,
              0.100, 0.178, 0.300, 0.500]:
        sc[f"ag_g{g:.4f}"] = (g, g, s.m.DELTA)
    for a in [0.005, 0.010, 0.014, 0.020, 0.050, 0.100, 0.178, 0.300, 0.500]:
        sc[f"aw_a{a:.4f}"] = (a, 0.0, s.m.DELTA)
    # high-alpha rescue probes below otherwise threshold gamma
    sc["a05_g0012"] = (0.5, 0.012, s.m.DELTA)
    sc["a05_g0013"] = (0.5, 0.013, s.m.DELTA)
    sc["a05_g00135"] = (0.5, 0.0135, s.m.DELTA)
    return sc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicates", type=int, default=64)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--n-grid", type=int, default=37)
    args = ap.parse_args()
    Ncs = np.logspace(4, 13, args.n_grid)
    s.run_scenarios(scenario_map(), Ncs, args.replicates, args.workers,
                    args.threads, "stage5_threshold")


if __name__ == "__main__":
    main()
