#!/usr/bin/env python3
"""Validate the core-mask classifier against two_compartment_1mb.tsv."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

REF = Path("results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv")
NEW = Path("results/vgp500/v1/swdef_audit/core_mask_species_summary.tsv")
COLS = ["n_win", "aligned", "mm", "f_core", "f_fringe", "f_junk",
        "pi_core", "pi_fringe", "pi_junk", "ts_core", "ts_fringe",
        "ts_junk", "ratio_core", "ratio_fringe"]
ref = pd.read_csv(REF, sep="\t")
new = pd.read_csv(NEW, sep="\t")
m = ref.merge(new, on="species", suffixes=("_ref", "_new"))
assert len(m) == len(ref), f"matched {len(m)} of {len(ref)} reference species"
worst = 0.0
for c in COLS:
    d = (m[c + "_ref"] - m[c + "_new"]).abs()
    rel = d / (m[c + "_ref"].abs() + 1e-12)
    worst = max(worst, rel.max())
    print(f"{c:12s} max_abs={d.max():.3g} max_rel={rel.max():.3g}")
    assert rel.max() < 1e-8, f"{c} differs"
print(f"CORE MASK VALIDATION PASS: {len(m)} species, worst relative difference {worst:.3g}")
