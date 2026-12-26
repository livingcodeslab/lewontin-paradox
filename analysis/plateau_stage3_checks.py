#!/usr/bin/env python3
"""Independent checks for the Stage 3 deterministic quantile outputs.

Checks frozen convergence, ordering/nesting, negative control, seed
reconciliation and direct adaptive SciPy integration at selected taxa.  This
script does not refit any model.
"""
from __future__ import annotations
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import expit, ndtr
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_stage3 as s3
import plateau_target as s1

OUT = ROOT / "analysis" / "plateau_stage3"


def direct_component_cdf(c, x, model, component, k):
    muT = model["params_T"][0] + model["params_T"][1] * x
    sigT = np.exp(model["params_T"][2] + model["params_T"][3] * x)
    muP = model["params_p"][0] + model["params_p"][1] * x
    sigP = np.exp(model["params_p"][2] + model["params_p"][3] * x)
    rho = model["rho"]
    sd = sigT * np.sqrt(max(0.0, 1.0 - rho * rho))

    def cond(z):
        p = float(expit(muP + sigP * z))
        r = p if component == "pi_ch" else 1.0 - p
        if c <= 0.0 or r <= 0.0:
            return 0.0
        if k > 0.0 and r <= k * c:
            return 1.0
        yt = c / r if k == 0.0 else c / (r - k * c)
        return float(ndtr((np.log10(yt) - (muT + sigT * rho * z)) / sd))

    # Split at the approximate conditional median and at zero; quad adapts.
    lo, hi = -10.0, 10.0
    val = quad(lambda z: norm.pdf(z) * cond(z), lo, hi,
               epsabs=1e-11, epsrel=1e-11, limit=400,
               points=[0.0])
    return float(val[0])


def main():
    design = json.loads((OUT / "stage3_design.json").read_text())
    val = json.loads((OUT / "stage3_validation.json").read_text())
    conv = pd.read_csv(OUT / "stage3_numerical_convergence.tsv", sep="\t")
    assert val["total_equals_analytic_k0"]
    assert val["component_le_total_k0"]
    assert val["component_nonnegative"]
    assert val["quantiles_nondecreasing"]
    assert val["production_convergence_below_tolerance"]
    assert conv.loc[conv.production, "max_rel_diff"].max() < design["numerical"]["relative_tolerance"]

    neg = pd.read_csv(OUT / "stage3_negative_control.tsv", sep="\t")
    assert float(neg.max_in_support_diff.max()) == 0.0
    seed = pd.read_csv(OUT / "stage3_seed_reconciliation.tsv", sep="\t")
    assert np.all(np.isfinite(seed.deterministic_loss))
    assert np.all(np.isfinite(seed.deterministic_relative_change))

    # Direct adaptive quadrature at selected taxa from the machine-readable
    # full-sample quantiles, across the two quadrature branches.
    q = pd.read_csv(OUT / "stage3_deterministic_quantiles_full.tsv", sep="\t")
    fits = pd.read_csv(ROOT / "analysis/plateau_joint/joint_model_fits.tsv", sep="\t")
    row = fits[(fits["mask"] == "legacy_primary") & (fits["split"] == "full_sample")].iloc[0]
    model = s3.params_from_fit(row)
    chosen = ["Electrona antarctica (ray-finned fishes)",
              "Coregonus lavaretus (common whitefish)",
              "Natator depressus (flatback sea turtle)"]
    check_rows = []
    g = s1.load_primary()
    for sp in chosen:
        rec = g[g.species == sp]
        if len(rec) == 0:
            # species labels in the primary frame may lack parenthetical clade
            continue
        x = float(np.log10(rec.nc.iloc[0]) - 7.0)
        for k in (0.0, 1000.0):
            for comp in s1.COMPONENTS[1:]:
                for qq in s3.QTAIL:
                    sub = q[(q.k == k) & (q.species == sp) & (q.component == comp) &
                            (np.isclose(q["quantile"], qq))]
                    if len(sub) == 0:
                        continue
                    c = float(sub.prediction.iloc[0])
                    F = direct_component_cdf(c, x, model, comp, float(k))
                    check_rows.append(dict(species=sp, k=k, component=comp, quantile=float(qq),
                                           prediction=c, direct_cdf=F, abs_error=abs(F - qq)))
    chk = pd.DataFrame(check_rows)
    chk.to_csv(OUT / "stage3_direct_quadrature_checks.tsv", sep="\t", index=False)
    assert len(chk) > 0
    # Direct checks use the independent conditional formula; the frozen quantile
    # tolerance is 5e-4 relative, and direct CDF agreement is checked at 1e-4.
    assert chk.abs_error.max() < 1e-4, chk.abs_error.max()
    print("stage3 checks PASS")
    print(chk.to_string(index=False))


if __name__ == "__main__":
    main()
