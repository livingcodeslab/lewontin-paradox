#!/usr/bin/env python3
"""Stage 4 reuse of the 89 census intervals and four cutoff fits.

For the three Stage 2 endpoint parameter fits and four cutoff fits, applies
the frozen Stage 4 inner 75% split/slope estimator to the substituted / cutoff
data and reports in-sample slope and decomposition diagnostics.  These are
sensitivity diagnostics only (the audited endpoint/cutoff fits have no
independent outer holdout) and are not used in the favor decision.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_stage4 as s4
import plateau_stage3 as s3
import plateau_target as s1
import plateau_joint as s2


def _evaluate(df: pd.DataFrame, fit, extra: dict):
    model = s4.params_from_fit(fit)
    x = np.log10(df.nc.to_numpy(dtype=float)) - 7.0
    slope = s4.estimate_inner_slope(df.reset_index(drop=True))
    muT, sigT = s3.mu_sig(x, model["params_T"])
    muP, sigP = s3.mu_sig(x, model["params_p"])
    rho = float(model["rho"])
    q6 = s3.deterministic_quantiles(muT, sigT, muP, sigP, rho, 0.0, s4.LOSS_QS)
    # Check that corrected and held_T coincide in-sample (all x <= x_max).
    xmax = float(np.max(x))
    muP_corr = muP + slope["gamma"] * np.maximum(0.0, x - xmax)
    sigT_hold = np.where(x > xmax, np.exp(model["params_T"][2] + model["params_T"][3] * xmax), sigT)
    q6c = s3.deterministic_quantiles(muT, sigT, muP_corr, sigP, rho, 0.0, s4.LOSS_QS)
    q6h = s3.deterministic_quantiles(muT, sigT_hold, muP, sigP, rho, 0.0, s4.LOSS_QS)
    max_diff = 0.0
    for m in (q6c, q6h):
        for c in s1.COMPONENTS:
            max_diff = max(max_diff, float(np.max(np.abs(m[c] - q6[c]))))
    slope.update(extra)
    slope.update(n=len(df), gamma_insample_max_abs_diff=max_diff)
    decomp_rows = []
    for comp in s1.COMPONENTS:
        y = df[comp].to_numpy(dtype=float)
        six_loss = float(s1.pinball_loss(y, q6[comp], s4.LOSS_QS))
        for j, tau in enumerate(s4.QTAIL):
            qi = int(np.where(np.isclose(s4.LOSS_QS, tau))[0][0])
            Q = q6[comp][:, qi]
            loss = float(s1.pinball_loss(y, Q[:, None], np.array([tau])))
            cov = float(np.mean(y <= Q))
            indic = (y > Q).astype(float)
            g = s4.conditional_g(df.pi_total.to_numpy(dtype=float), Q, x,
                                 muT, sigT, muP, sigP, rho, comp)
            ta = g - (1.0 - tau)
            tb = indic - g
            decomp_rows.append(dict(
                component=comp, quantile=float(tau), n=len(df),
                six_quantile_loss=six_loss, q_loss=loss, coverage=cov,
                mean_indicator=float(np.mean(indic)), mean_g=float(np.mean(g)),
                term_conditional=float(np.mean(ta)),
                term_residual=float(np.mean(tb)),
                lhs=float(np.mean(indic) - (1.0 - tau)),
                identity_error=float(np.max(np.abs((indic - (1.0 - tau)) - (ta + tb)))),
            ))
    # Integration check for pi_co q95 (independent panel quadrature).
    qi95 = int(np.where(np.isclose(s4.LOSS_QS, 0.95))[0][0])
    Qco = q6["pi_co"][:, qi95]
    integ, _, step = s4.integrate_g_over_T(muT, sigT, muP, sigP, rho, Qco, "pi_co", 0.95)
    integ_err = float(np.max(np.abs(integ - 0.05)))
    return slope, decomp_rows, integ_err, step


def main():
    g = s1.load_primary()
    intervals = s1.build_census_intervals(g)
    imodels = pd.read_csv(ROOT / "analysis/plateau_joint/joint_interval_sensitivity.tsv", sep="\t")
    cmodels = pd.read_csv(ROOT / "analysis/plateau_joint/joint_cutoff_sensitivity.tsv", sep="\t")
    slope_rows = []
    decomp_rows = []
    for _, fit in imodels.iterrows():
        ep = str(fit["endpoint"])
        gg = g.copy()
        if ep != "point":
            for _, rec in intervals.iterrows():
                gg.loc[gg.species == rec["species"], "nc"] = rec[ep]
        extra = dict(family="interval", label=ep, n_intervals=int(fit["n_intervals"]))
        sl, dr, ierr, istep = _evaluate(gg, fit, extra)
        sl["integration_max_abs_error_co_q95"] = ierr
        sl["integration_step_co_q95"] = istep
        slope_rows.append(sl)
        for r in dr:
            r.update(family="interval", label=ep, n_intervals=int(fit["n_intervals"]),
                     integration_max_abs_error_co_q95=ierr)
            decomp_rows.append(r)
    for _, fit in cmodels.iterrows():
        cutoff = float(fit["cutoff"])
        gg = g[g.nc.to_numpy(dtype=float) >= cutoff].copy()
        extra = dict(family="cutoff", label=str(int(cutoff)), n_intervals=np.nan)
        sl, dr, ierr, istep = _evaluate(gg, fit, extra)
        sl["integration_max_abs_error_co_q95"] = ierr
        sl["integration_step_co_q95"] = istep
        slope_rows.append(sl)
        for r in dr:
            r.update(family="cutoff", label=str(int(cutoff)), n_intervals=np.nan,
                     integration_max_abs_error_co_q95=ierr)
            decomp_rows.append(r)
    pd.DataFrame(slope_rows).to_csv(s4.OUT / "stage4_census_sensitivity_slopes.tsv", sep="\t", index=False)
    pd.DataFrame(decomp_rows).to_csv(s4.OUT / "stage4_census_sensitivity_decomposition.tsv", sep="\t", index=False)
    print("wrote census sensitivity outputs")


if __name__ == "__main__":
    main()
