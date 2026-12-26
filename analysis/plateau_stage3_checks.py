#!/usr/bin/env python3
"""Independent checks for the corrected Stage 3 deterministic quantile outputs."""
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
import plateau_joint as s2

OUT = s3.OUT


def direct_component_cdf(c, x, model, component, k):
    muT = model["params_T"][0] + model["params_T"][1] * x
    sigT = np.exp(model["params_T"][2] + model["params_T"][3] * x)
    muP = model["params_p"][0] + model["params_p"][1] * x
    sigP = np.exp(model["params_p"][2] + model["params_p"][3] * x)
    rho = model["rho"]
    sd = sigT * np.sqrt(max(0.0, 1.0 - rho * rho))
    def cond_from_z(z):
        p = float(expit(muP + sigP * z))
        r = p if component == "pi_ch" else 1.0 - p
        if c < 0.0:
            return 0.0
        if r <= 0.0:
            return 1.0  # C = r Q(Y) = 0 <= c for c >= 0
        if c == 0.0:
            return 0.0  # r > 0 and Q(Y) > 0
        if k > 0.0:
            if r <= k * c:
                return 1.0
            denom = r - k * c
        else:
            denom = r
        yt = c / denom
        return float(ndtr((np.log10(yt) - (muT + sigT * rho * z)) / sd))

    # split at zero and at an approximate conditional-probability transition
    # (bounded away from endpoints/singularities; the integrand itself is
    # evaluated by cond_from_z with the exact r<=0 / saturation branches).
    pts = [0.0]
    lo, hi = -10.0, 10.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        val = cond_from_z(mid)
        if val < 0.5:
            lo = mid
        else:
            hi = mid
    pts.append(0.5 * (lo + hi))
    val = quad(lambda z: norm.pdf(z) * cond_from_z(z), -10.0, 10.0,
               epsabs=1e-11, epsrel=1e-11, limit=500, points=pts)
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
    assert conv["max_rel_diff"].max() < design["numerical"]["relative_tolerance"]
    all_conv = OUT / "stage3_numerical_convergence_all_fits.tsv"
    if all_conv.exists():
        ac = pd.read_csv(all_conv, sep="\t")
        assert ac["max_rel_diff"].max() < design["numerical"]["relative_tolerance"]
    neg = pd.read_csv(OUT / "stage3_negative_control.tsv", sep="\t")
    assert float(neg.max_in_support_diff.max()) == 0.0
    seed = pd.read_csv(OUT / "stage3_seed_reconciliation.tsv", sep="\t")
    assert np.all(np.isfinite(seed.deterministic_loss))

    # Direct checks against the full-sample quantile table.
    q = pd.read_csv(OUT / "stage3_deterministic_quantiles_full.tsv", sep="\t")
    fits = pd.read_csv(ROOT / "analysis/plateau_joint/joint_model_fits.tsv", sep="\t")
    full = fits[(fits["mask"] == "legacy_primary") & (fits["split"] == "full_sample")].iloc[0]
    model_full = s3.params_from_fit(full)
    g = s1.load_primary()
    chosen = ["Electrona antarctica (ray-finned fishes)",
              "Coregonus lavaretus (common whitefish)",
              "Natator depressus (flatback sea turtle)"]
    rows = []
    for sp in chosen:
        rec = g[g.species == sp]
        if len(rec) == 0:
            continue
        x = float(np.log10(rec.nc.iloc[0]) - 7.0)
        for k in (0.0, 1000.0):
            for comp in ("pi_ch", "pi_co"):
                for qq in s3.QTAIL:
                    sub = q[(q.k == k) & (q.species == sp) & (q["component"] == comp) &
                            (np.isclose(q["quantile"], qq))]
                    if len(sub) == 0:
                        continue
                    c = float(sub.prediction.iloc[0])
                    F = direct_component_cdf(c, x, model_full, comp, float(k))
                    rows.append(dict(case="full_legacy", species=sp, k=k, component=comp,
                                     quantile=float(qq), prediction=c, direct_cdf=F,
                                     abs_error=abs(F - qq)))
    # Explicit auditor blocker case: current-PAF Greenspoon Coregonus k=100 pi_ch q95.
    blocker = fits[(fits["mask"] == "current_paf_matched") &
                   (fits["split"] == "source_holdout") &
                   (fits["heldout_group"] == "Greenspoon models")].iloc[0]
    gc = s2.current_paf_primary(g)
    sp = "Coregonus lavaretus (common whitefish)"
    rec = gc[gc.species == sp].iloc[0]
    x = float(np.log10(rec.nc) - 7.0)
    m = s3.params_from_fit(blocker)
    muT, sigT = s3.mu_sig(np.array([x]), m["params_T"])
    muP, sigP = s3.mu_sig(np.array([x]), m["params_p"])
    cq = s3.component_quantiles(muT, sigT, muP, sigP, m["rho"], 100.0,
                                np.array([0.95]), "pi_ch")[0, 0]
    F = direct_component_cdf(float(cq), x, m, "pi_ch", 100.0)
    rows.append(dict(case="greenspoon_coregonus_blocker", species=sp, k=100.0,
                     component="pi_ch", quantile=0.95, prediction=float(cq),
                     direct_cdf=F, abs_error=abs(F - 0.95)))
    chk = pd.DataFrame(rows)
    chk.to_csv(OUT / "stage3_direct_quadrature_checks.tsv", sep="\t", index=False)
    assert chk.abs_error.max() < 1e-5, chk.abs_error.max()
    print("stage3 checks PASS")
    print(chk.to_string(index=False))


if __name__ == "__main__":
    main()
