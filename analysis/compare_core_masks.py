#!/usr/bin/env python3
"""Compare compartment estimates from current-PAF windows with the committed
legacy two_compartment_1mb.tsv summary."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

legacy = pd.read_csv("results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv", sep="\t")
current = pd.read_csv("results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv", sep="\t")
cols = ["f_core", "f_fringe", "f_junk", "pi_core", "pi_fringe", "pi_junk",
        "ratio_core", "ratio_fringe"]
m = legacy.merge(current, on="species", suffixes=("_legacy", "_current"))
rows = []
for c in cols:
    a, b = m[c + "_legacy"], m[c + "_current"]
    ok = np.isfinite(a) & np.isfinite(b)
    rho = pd.Series(a[ok]).corr(pd.Series(b[ok]), method="spearman") if ok.sum() > 2 else np.nan
    rows.append(dict(metric=c, n=ok.sum(), spearman=rho,
                     median_abs_diff=(a[ok]-b[ok]).abs().median(),
                     max_abs_diff=(a[ok]-b[ok]).abs().max()))
out = pd.DataFrame(rows)
out.to_csv("results/vgp500/v1/swdef_audit/core_mask_current_vs_legacy.tsv",
           sep="\t", index=False)
print(f"matched {len(m)} of {len(legacy)} legacy species")
print(out.to_string(index=False))
