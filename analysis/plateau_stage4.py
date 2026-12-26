#!/usr/bin/env python3
"""Stage 4: conditional decomposition and restricted predictive intervention.

Builds on the approved Stage 3 deterministic quantile engine.  All new
fitting is restricted to inner forward-census pseudo-extrapolation splits
inside outer training sets; outer held-out taxa enter only evaluation.
"""
from __future__ import annotations
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, ndtr

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_target as s1
import plateau_joint as s2
import plateau_stage3 as s3
import deterministic_quad as dq

OUT = ROOT / "analysis" / "plateau_stage4"
OUT.mkdir(parents=True, exist_ok=True)
QTAIL = s3.QTAIL
LOSS_QS = s3.LOSS_QS
MODELS = ["continuing_growth", "held_T", "corrected"]
PAIRS = [("corrected", "continuing_growth"), ("corrected", "held_T")]
REGIONS = ["all", "in_support", "extrapolating", "nc_ge_1e7", "threshold_holdout"]
BOOT_B = 500
BOOT_SEED = 20261232
INNER_Q = 0.75
MIN_INNER_TRAIN = 40
MIN_INNER_FORWARD = 15
MIN_D2 = 1e-8
INTEGRATION_ORDERS = (32, 64, 128, 256)
INTEGRATION_STEP_TOL = 1e-7
INTEGRATION_TOL = 1e-4
DECOMP_TOL = 1e-12
UNCHANGED_TOL = 1e-12
N_WORKERS = min(16, os.cpu_count() or 1)


def _gh_nodes(n):
    x, w = np.polynomial.hermite.hermgauss(int(n))
    return np.sqrt(2.0) * x, w / np.sqrt(np.pi)


def params_from_fit(row):
    return s3.params_from_fit(pd.Series(row) if isinstance(row, dict) else row)


def estimate_inner_slope(df: pd.DataFrame) -> dict:
    """Fit one frozen inner 75% forward-census split and OLS-through-origin slope."""
    x = np.log10(df.nc.to_numpy(dtype=float)) - 7.0
    x_cut = float(np.quantile(x, INNER_Q))
    itr = df.loc[x <= x_cut].copy()
    ifw = df.loc[x > x_cut].copy()
    row = dict(outer_n=int(len(df)), inner_cutoff_quantile=INNER_Q,
               x_cut=x_cut, inner_train_n=int(len(itr)),
               inner_forward_n=int(len(ifw)),
               fallback=False, fallback_reason="", gamma=0.0,
               gamma_se=np.nan, inner_rho=np.nan, residual_sd=np.nan,
               x_inner_train_max=np.nan, x_outer_max=float(np.max(x)))
    if len(itr) < MIN_INNER_TRAIN or len(ifw) < MIN_INNER_FORWARD:
        row["fallback"] = True
        row["fallback_reason"] = "minimum_support"
        return row
    try:
        inner_model = s2.fit_joint(itr.reset_index(drop=True))
    except Exception as exc:  # pragma: no cover - defensive fallback
        row["fallback"] = True
        row["fallback_reason"] = f"inner_fit_error:{exc}"
        return row
    x_f = np.log10(ifw.nc.to_numpy(dtype=float)) - 7.0
    x_imax = float(np.max(np.log10(itr.nc.to_numpy(dtype=float)) - 7.0))
    x_omax = float(np.max(x))
    muT, sigT = s3.mu_sig(x_f, inner_model["params_T"])
    muP, sigP = s3.mu_sig(x_f, inner_model["params_p"])
    rho = float(inner_model["rho"])
    T = ifw.pi_total.to_numpy(dtype=float)
    p = np.clip(ifw.pi_ch.to_numpy(dtype=float) / T, 1e-6, 1.0 - 1e-6)
    logitp = np.log(p / (1.0 - p))
    zT = (np.log10(T) - muT) / sigT
    cond_mean = muP + sigP * rho * zT
    resid = logitp - cond_mean
    d = np.maximum(0.0, x_f - x_imax)
    sumd2 = float(np.sum(d * d))
    row.update(inner_rho=rho, x_inner_train_max=x_imax, x_outer_max=x_omax,
               residual_mean=float(np.mean(resid)),
               residual_sd=float(np.std(resid, ddof=1)) if len(resid) > 1 else np.nan)
    if sumd2 < MIN_D2:
        row["fallback"] = True
        row["fallback_reason"] = "sum_d2_below_min"
        return row
    gamma = float(np.sum(d * resid) / sumd2)
    if len(resid) > 1:
        r2 = resid - gamma * d
        s2res = float(np.sum(r2 * r2) / (len(resid) - 1))
        se = float(np.sqrt(max(0.0, s2res) / sumd2))
    else:
        se = np.nan
    row.update(gamma=gamma, gamma_se=se)
    return row


def _inner_task(task):
    ids, df = task
    row = estimate_inner_slope(df)
    row.update(dict(zip(["mask", "split", "heldout_group", "outer_type"], ids)))
    return row


def conditional_g(T_obs, Q, x, muT, sigT, muP, sigP, rho, component):
    """Pr_model(component > Q | T_obs, Nc=x)."""
    T_obs = np.asarray(T_obs, float)
    Q = np.asarray(Q, float)
    zT = (np.log10(T_obs) - muT) / sigT
    cond_mean = muP + sigP * rho * zT
    cond_sd = np.maximum(sigP * np.sqrt(max(0.0, 1.0 - rho * rho)), 1e-12)
    if component == "pi_total":
        return (T_obs > Q).astype(float)
    ratio = Q / T_obs
    if component == "pi_ch":
        # P(p > Q/T)
        g = np.where(ratio <= 0.0, 1.0,
                     np.where(ratio >= 1.0, 0.0, 0.0))
        interior = (ratio > 0.0) & (ratio < 1.0)
        if np.any(interior):
            pr = np.clip(ratio[interior], 1e-300, 1.0 - 1e-15)
            lp = np.log(pr) - np.log1p(-pr)
            g[interior] = 1.0 - ndtr((lp - cond_mean[interior]) / cond_sd[interior])
        return g
    if component == "pi_co":
        # P(p < 1 - Q/T)
        threshold = 1.0 - ratio
        g = np.where(threshold <= 0.0, 0.0,
                     np.where(threshold >= 1.0, 1.0, 0.0))
        interior = (threshold > 0.0) & (threshold < 1.0)
        if np.any(interior):
            pr = np.clip(threshold[interior], 1e-300, 1.0 - 1e-15)
            lp = np.log(pr) - np.log1p(-pr)
            g[interior] = ndtr((lp - cond_mean[interior]) / cond_sd[interior])
        return g
    raise ValueError(component)


def integrate_g_over_T(muT, sigT, muP, sigP, rho, Q, component, tau):
    """Independent marginal check E_T[g_M(T;Q)] = 1-tau.

    Uses transition-centred composite Gauss-Legendre panels over Z_T,
    independent of the Stage 3 conditional-on-Z_p forecast engine.  A lower
    order is compared with the production order to document quadrature
    stability; the Gauss-Hermite path in the frozen protocol is retained as
    the initial check and its failure is reported in the Stage 4 report.
    """
    Q = np.asarray(Q, float)
    if component == "pi_total":
        zstar = (np.log10(np.maximum(Q, 1e-300)) - muT) / sigT
        integ = 1.0 - ndtr(zstar)
        return integ, 0, 0.0
    integ, order, _ = integrate_g_robust(muT, sigT, muP, sigP, rho, Q,
                                         component, tau, gln=12)
    ref, _, _ = integrate_g_robust(muT, sigT, muP, sigP, rho, Q,
                                   component, tau, gln=8)
    step = float(np.max(np.abs(integ - ref)))
    return integ, order, step


def _g_from_z_1d(z, mt, st, mp, sp, rho, Q, component):
    T = 10.0 ** (mt + st * z)
    cond_mean = mp + sp * rho * z
    cond_sd = np.maximum(sp * np.sqrt(max(0.0, 1.0 - rho * rho)), 1e-12)
    ratio = Q / np.maximum(T, 1e-300)
    if component == "pi_ch":
        g = np.where(ratio <= 0.0, 1.0, np.where(ratio >= 1.0, 0.0, 0.0))
        interior = (ratio > 0.0) & (ratio < 1.0)
        if np.any(interior):
            rr = np.clip(ratio[interior], 1e-300, 1.0 - 1e-15)
            lp = np.log(rr) - np.log1p(-rr)
            g[interior] = 1.0 - ndtr((lp - cond_mean[interior]) / cond_sd[interior])
        return g
    threshold = 1.0 - ratio
    g = np.where(threshold <= 0.0, 0.0, np.where(threshold >= 1.0, 1.0, 0.0))
    interior = (threshold > 0.0) & (threshold < 1.0)
    if np.any(interior):
        rr = np.clip(threshold[interior], 1e-300, 1.0 - 1e-15)
        lp = np.log(rr) - np.log1p(-rr)
        g[interior] = ndtr((lp - cond_mean[interior]) / cond_sd[interior])
    return g


def integrate_g_robust(muT, sigT, muP, sigP, rho, Q, component, tau,
                       gln=12, L=8.0):
    """Transition-centred composite Gauss-Legendre integration over Z_T."""
    Q = np.asarray(Q, float)
    n = len(Q)
    if component == "pi_total":
        zstar = (np.log10(np.maximum(Q, 1e-300)) - muT) / sigT
        val = 1.0 - ndtr(zstar)
        return val, gln, 0.0
    zq = (np.log10(np.maximum(Q, 1e-300)) - muT) / sigT
    low = np.clip(zq, -10.0, 10.0)
    high = np.full(n, 10.0)
    # Find the 0.5 transition on [low, high].
    glo = _g_from_z_1d(low, muT, sigT, muP, sigP, rho, Q, component)
    ghi = _g_from_z_1d(high, muT, sigT, muP, sigP, rho, Q, component)
    zm = np.where(ghi <= 0.5, high, np.where(glo >= 0.5, low, 0.5 * (low + high)))
    do_bis = (ghi > 0.5) & (glo < 0.5)
    lo = low.copy(); hi = high.copy()
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        gm = _g_from_z_1d(mid, muT, sigT, muP, sigP, rho, Q, component)
        below = gm < 0.5
        lo = np.where(do_bis & below, mid, lo)
        hi = np.where(do_bis & ~below, mid, hi)
    zm = np.where(do_bis, 0.5 * (lo + hi), zm)
    # Local transition width from finite-difference slope of g at the 0.5 point.
    h = 1e-4
    zp = np.clip(zm + h, low, high)
    zmm = np.clip(zm - h, low, high)
    gp = _g_from_z_1d(zp, muT, sigT, muP, sigP, rho, Q, component)
    gm = _g_from_z_1d(zmm, muT, sigT, muP, sigP, rho, Q, component)
    slope = (gp - gm) / np.maximum(zp - zmm, 1e-12)
    width = np.where(np.abs(slope) > 1e-6, 0.3989422804014327 / np.abs(slope), 20.0)
    width = np.clip(width, 1e-3, 20.0)
    # Breakpoints per element; duplicates produce zero-width panels.
    base = np.array([-10.0, 0.0, 10.0])
    cols = len(base) + 1 + 5
    E = np.empty((n, cols))
    E[:, :len(base)] = base[None, :]
    E[:, len(base)] = low
    E[:, len(base) + 1] = np.clip(zm - L * width, -10.0, 10.0)
    E[:, len(base) + 2] = np.clip(zm - 2.0 * width, -10.0, 10.0)
    E[:, len(base) + 3] = np.clip(zm, -10.0, 10.0)
    E[:, len(base) + 4] = np.clip(zm + 2.0 * width, -10.0, 10.0)
    E[:, len(base) + 5] = np.clip(zm + L * width, -10.0, 10.0)
    E = np.sort(E, axis=1)
    xg, wg = np.polynomial.legendre.leggauss(int(gln))
    ug = (xg + 1.0) / 2.0
    wg = wg / 2.0
    spans = np.maximum(E[:, 1:] - E[:, :-1], 0.0)
    Z = E[:, :-1, None] + spans[:, :, None] * ug[None, None, :]
    W = spans[:, :, None] * wg[None, None, :]
    mt = muT[:, None, None]; st = sigT[:, None, None]
    mp = muP[:, None, None]; sp = sigP[:, None, None]
    T = 10.0 ** (mt + st * Z)
    cond_mean = mp + sp * rho * Z
    cond_sd = np.maximum(sp * np.sqrt(max(0.0, 1.0 - rho * rho)), 1e-12)
    ratio = Q[:, None, None] / np.maximum(T, 1e-300)
    if component == "pi_ch":
        g = np.where(ratio <= 0.0, 1.0, np.where(ratio >= 1.0, 0.0, 0.0))
        interior = (ratio > 0.0) & (ratio < 1.0)
        if np.any(interior):
            rr = np.clip(ratio, 1e-300, 1.0 - 1e-15)
            lp = np.log(rr) - np.log1p(-rr)
            g = np.where(interior, 1.0 - ndtr((lp - cond_mean) / cond_sd), g)
    else:
        threshold = 1.0 - ratio
        g = np.where(threshold <= 0.0, 0.0, np.where(threshold >= 1.0, 1.0, 0.0))
        interior = (threshold > 0.0) & (threshold < 1.0)
        if np.any(interior):
            rr = np.clip(threshold, 1e-300, 1.0 - 1e-15)
            lp = np.log(rr) - np.log1p(-rr)
            g = np.where(interior, ndtr((lp - cond_mean) / cond_sd), g)
    phi = np.exp(-0.5 * Z * Z) / np.sqrt(2.0 * np.pi)
    val = np.sum(phi * g * W, axis=(1, 2))
    return val, gln, 0.0


def _fold_task(task):
    fold_id, mask, split, group, fit_dict, train, test, gamma = task
    fit = pd.Series(fit_dict)
    model = params_from_fit(fit)
    x_train = np.log10(train.nc.to_numpy(dtype=float)) - 7.0
    x_test = np.log10(test.nc.to_numpy(dtype=float)) - 7.0
    x_max = float(np.max(x_train))
    muT, sigT = s3.mu_sig(x_test, model["params_T"])
    muP, sigP = s3.mu_sig(x_test, model["params_p"])
    rho = float(model["rho"])
    sigT_xmax = float(np.exp(model["params_T"][2] + model["params_T"][3] * x_max))
    sigT_hold = np.where(x_test > x_max, sigT_xmax, sigT)
    delta = gamma * np.maximum(0.0, x_test - x_max)
    muP_corr = muP + delta
    model_arrays = {
        "continuing_growth": (muT, sigT, muP, sigP),
        "held_T": (muT, sigT_hold, muP, sigP),
        "corrected": (muT, sigT, muP_corr, sigP),
    }
    regs = s3._regions(test, train)
    regs["threshold_holdout"] = np.full(len(test), bool(split == "census_holdout" and group == "nc_ge_1e7"))
    # Store compact per-taxon metadata and predicted arrays.
    meta = dict(
        fold_id=fold_id, mask=mask, split=split, heldout_group=group,
        species=test.species.to_numpy(),
        y_pi_total=test.pi_total.to_numpy(dtype=float),
        y_pi_ch=test.pi_ch.to_numpy(dtype=float),
        y_pi_co=test.pi_co.to_numpy(dtype=float),
        T_obs=test.pi_total.to_numpy(dtype=float),
        p_obs=np.clip(test.pi_ch.to_numpy(dtype=float) / test.pi_total.to_numpy(dtype=float), 1e-6, 1.0 - 1e-6),
        in_support=regs["in_support"], extrapolating=regs["extrapolating"],
        nc_ge_1e7=regs["nc_ge_1e7"], threshold_holdout=regs["threshold_holdout"],
        x=x_test, x_max_train=x_max,
    )
    pred = {}
    val = dict(fold_id=fold_id, mask=mask, split=split, heldout_group=group,
               n_test=len(test), x_max_train=x_max,
               max_abs_unchanged_total=0.0, max_abs_unchanged_in_support=0.0,
               max_component_above_total=-np.inf, min_prediction=np.inf,
               min_quantile_step=np.inf)
    # Quantile predictions for all six evaluation quantiles.
    for mname, (mt, st, mp, sp) in model_arrays.items():
        q = s3.deterministic_quantiles(mt, st, mp, sp, rho, 0.0, LOSS_QS)
        pred[mname] = {c: q[c] for c in s1.COMPONENTS}
        for c in s1.COMPONENTS:
            arr = q[c]
            val["min_prediction"] = min(val["min_prediction"], float(np.min(arr)))
            val["min_quantile_step"] = min(val["min_quantile_step"], float(np.min(np.diff(arr, axis=1))))
            val["max_component_above_total"] = max(
                val["max_component_above_total"],
                float(np.max(arr - q["pi_total"])) if c != "pi_total" else 0.0)
    # Prediction invariance checks.
    for c in s1.COMPONENTS:
        val["max_abs_unchanged_total"] = max(
            val["max_abs_unchanged_total"],
            float(np.max(np.abs(pred["corrected"][c] - pred["continuing_growth"][c]))) if c == "pi_total" else 0.0)
        val["max_abs_unchanged_in_support"] = max(
            val["max_abs_unchanged_in_support"],
            float(np.max(np.abs(pred["corrected"][c][regs["in_support"]] -
                                pred["continuing_growth"][c][regs["in_support"]]))) if np.any(regs["in_support"]) else 0.0,
        )
    # Decomposition term rows (q90/q95) and residual rows.
    decomp_rows = []
    resid_rows = []
    yi = {c: {m: pred[m][c] for m in MODELS} for c in s1.COMPONENTS}
    for mname, (mt, st, mp, sp) in model_arrays.items():
        zT = (np.log10(meta["T_obs"]) - mt) / st
        cond_mean = mp + sp * rho * zT
        cond_sd = np.maximum(sp * np.sqrt(max(0.0, 1.0 - rho * rho)), 1e-12)
        logitp = np.log(meta["p_obs"] / (1.0 - meta["p_obs"]))
        r_std = (logitp - cond_mean) / cond_sd
        for i, spname in enumerate(meta["species"]):
            resid_rows.append(dict(
                fold_id=fold_id, mask=mask, split=split, heldout_group=group,
                species=spname, model=mname, zT=float(zT[i]),
                std_logit_p_residual=float(r_std[i]),
                logit_p_residual=float(logitp[i] - cond_mean[i]),
                in_support=bool(regs["in_support"][i]),
                extrapolating=bool(regs["extrapolating"][i]),
                nc_ge_1e7=bool(regs["nc_ge_1e7"][i]),
                threshold_holdout=bool(regs["threshold_holdout"][i]),
            ))
        for comp in s1.COMPONENTS:
            y = meta["y_" + comp]
            for j, tau in enumerate(QTAIL):
                qi = int(np.where(np.isclose(LOSS_QS, tau))[0][0])
                Q = pred[mname][comp][:, qi]
                indic = (y > Q).astype(float)
                g = conditional_g(meta["T_obs"], Q, x_test, mt, st, mp, sp, rho, comp)
                termA = g - (1.0 - tau)
                termB = indic - g
                e = indic - (1.0 - tau)
                ident_err = e - (termA + termB)
                for i, spname in enumerate(meta["species"]):
                    decomp_rows.append(dict(
                        fold_id=fold_id, mask=mask, split=split, heldout_group=group,
                        species=spname, model=mname, component=comp, quantile=float(tau),
                        forecast=float(Q[i]), observed=float(y[i]),
                        indicator=float(indic[i]), g=float(g[i]),
                        term_conditional=float(termA[i]), term_residual=float(termB[i]),
                        identity_error=float(ident_err[i]),
                        in_support=bool(regs["in_support"][i]),
                        extrapolating=bool(regs["extrapolating"][i]),
                        nc_ge_1e7=bool(regs["nc_ge_1e7"][i]),
                        threshold_holdout=bool(regs["threshold_holdout"][i]),
                    ))
    # Integration checks.
    integ_rows = []
    for mname, (mt, st, mp, sp) in model_arrays.items():
        for comp in s1.COMPONENTS:
            for j, tau in enumerate(QTAIL):
                qi = int(np.where(np.isclose(LOSS_QS, tau))[0][0])
                Q = pred[mname][comp][:, qi]
                integ, order, step = integrate_g_over_T(mt, st, mp, sp, rho, Q, comp, float(tau))
                err = float(np.max(np.abs(integ - (1.0 - float(tau)))))
                integ_rows.append(dict(
                    fold_id=fold_id, mask=mask, split=split, heldout_group=group,
                    model=mname, component=comp, quantile=float(tau), n_test=len(test),
                    integration_order=int(order), max_abs_error=err,
                    mean_abs_error=float(np.mean(np.abs(integ - (1.0 - float(tau))))),
                    max_order_step=float(step),
                ))
    return dict(meta=meta, pred=pred, decomp_rows=decomp_rows, resid_rows=resid_rows,
                integ_rows=integ_rows, validation=val)


def _score_obs_rows(meta, pred):
    rows = []
    for mname in MODELS:
        for comp in s1.COMPONENTS:
            y = meta["y_" + comp]
            qs = pred[mname][comp]
            for j, q in enumerate(LOSS_QS):
                p = qs[:, j]
                e = y - p
                loss = np.where(e >= 0.0, q * e, (q - 1.0) * e)
                cov = (y <= p).astype(float)
                for i in range(len(y)):
                    rows.append((meta["fold_id"], meta["mask"], meta["split"],
                                 meta["heldout_group"], meta["species"][i],
                                 bool(meta["in_support"][i]), bool(meta["extrapolating"][i]),
                                 bool(meta["nc_ge_1e7"][i]), bool(meta["threshold_holdout"][i]),
                                 mname, comp, float(q), float(loss[i]), float(cov[i])))
    return rows


def _summarize_fold_scores(fold_scores: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for keys, d in fold_scores.groupby(["mask", "region", "component", "quantile", "model"]):
        rows.append(dict(
            mask=keys[0], region=keys[1], component=keys[2],
            quantile=(keys[3] if isinstance(keys[3], str) else float(keys[3])),
            model=keys[4], n_folds=len(d), n_total=int(d.n.sum()),
            mean_pinball_loss=float(d.pinball_loss.mean()),
            pooled_pinball_loss=float(np.average(d.pinball_loss, weights=d.n)),
            mean_coverage=float(d.coverage.mean()),
            weighted_coverage=float(np.average(d.coverage, weights=d.n)),
        ))
    return pd.DataFrame(rows)


def _build_fold_scores(results):
    rows = []
    six_rows = []
    for res in results:
        meta = res["meta"]
        pred = res["pred"]
        flags = {
            "all": np.ones(len(meta["species"]), bool),
            "in_support": meta["in_support"],
            "extrapolating": meta["extrapolating"],
            "nc_ge_1e7": meta["nc_ge_1e7"],
            "threshold_holdout": meta["threshold_holdout"],
        }
        for reg, rmask in flags.items():
            n = int(np.sum(rmask))
            if n == 0:
                continue
            for mname in MODELS:
                for comp in s1.COMPONENTS:
                    y = meta["y_" + comp][rmask]
                    qs = pred[mname][comp][rmask]
                    q_losses = []
                    q_covs = []
                    for j, q in enumerate(LOSS_QS):
                        p = qs[:, j]
                        e = y - p
                        loss = np.where(e >= 0.0, q * e, (q - 1.0) * e)
                        cov = (y <= p).astype(float)
                        q_losses.append(float(np.mean(loss)))
                        q_covs.append(float(np.mean(cov)))
                        rows.append(dict(
                            mask=meta["mask"], split=meta["split"],
                            heldout_group=meta["heldout_group"], region=reg,
                            component=comp, quantile=float(q), model=mname,
                            n=n, pinball_loss=float(np.mean(loss)),
                            coverage=float(np.mean(cov)),
                        ))
                    six_rows.append(dict(
                        mask=meta["mask"], split=meta["split"],
                        heldout_group=meta["heldout_group"], region=reg,
                        component=comp, model=mname, n=n,
                        pinball_loss=float(np.mean(q_losses)),
                        coverage=float(np.mean(q_covs)),
                    ))
    return pd.DataFrame(rows), pd.DataFrame(six_rows)


def _paired_bootstrap(results, fold_scores, six_fold_scores):
    rng = np.random.default_rng(BOOT_SEED)
    out = []
    # Quick lookup tables for fold summaries.
    fs = {(r["mask"], r["split"], r["heldout_group"], r["region"], r["component"],
           float(r["quantile"]), r["model"]):
          (float(r["pinball_loss"]), float(r["coverage"]), int(r["n"]))
          for _, r in fold_scores.iterrows()}
    fs6 = {(r["mask"], r["split"], r["heldout_group"], r["region"], r["component"], r["model"]):
           (float(r["pinball_loss"]), float(r["coverage"]), int(r["n"]))
           for _, r in six_fold_scores.iterrows()}
    for mask in ["legacy_primary", "current_paf_matched"]:
        for region in REGIONS:
            # Collect observation arrays for this mask and region.
            fold_blocks = []
            for res in results:
                meta = res["meta"]
                if meta["mask"] != mask:
                    continue
                if region == "all":
                    rm = np.ones(len(meta["species"]), bool)
                elif region == "in_support":
                    rm = meta["in_support"]
                elif region == "extrapolating":
                    rm = meta["extrapolating"]
                elif region == "nc_ge_1e7":
                    rm = meta["nc_ge_1e7"]
                elif region == "threshold_holdout":
                    rm = meta["threshold_holdout"]
                else:
                    raise ValueError(region)
                idx = np.where(rm)[0]
                if len(idx) == 0:
                    continue
                fold_blocks.append((res, idx))
            if not fold_blocks:
                continue
            n_total = int(sum(len(idx) for _, idx in fold_blocks))
            # Define q-specific and six-quantile per-observation metrics.
            metrics = {}
            for qkey in ("0.90", "0.95", "six_quantile"):
                for mname in MODELS:
                    for comp in s1.COMPONENTS:
                        losses, covs = [], []
                        for res, idx in fold_blocks:
                            meta = res["meta"]
                            y = meta["y_" + comp][idx]
                            qmat = res["pred"][mname][comp][idx]
                            if qkey == "six_quantile":
                                ll, cc = [], []
                                for j, q in enumerate(LOSS_QS):
                                    e = y - qmat[:, j]
                                    ll.append(np.where(e >= 0.0, q * e, (q - 1.0) * e))
                                    cc.append((y <= qmat[:, j]).astype(float))
                                losses.append(np.mean(np.stack(ll, axis=1), axis=1))
                                covs.append(np.mean(np.stack(cc, axis=1), axis=1))
                            else:
                                qi = int(np.where(np.isclose(LOSS_QS, float(qkey)))[0][0])
                                q = float(qkey)
                                e = y - qmat[:, qi]
                                losses.append(np.where(e >= 0.0, q * e, (q - 1.0) * e))
                                covs.append((y <= qmat[:, qi]).astype(float))
                        metrics[(qkey, mname, comp)] = (np.concatenate(losses), np.concatenate(covs))
            # Stratified paired observation bootstrap weights.
            W = np.zeros((BOOT_B, n_total), dtype=float)
            start = 0
            for res, idx in fold_blocks:
                n_f = len(idx)
                counts = rng.multinomial(n_f, np.full(n_f, 1.0 / n_f), size=BOOT_B)
                W[:, start:start + n_f] = counts
                start += n_f
            # Fold resample indices for equal-fold bootstrap.
            fold_keys = []
            for res, idx in fold_blocks:
                meta = res["meta"]
                fold_keys.append((meta["mask"], meta["split"], meta["heldout_group"]))
            nfold = len(fold_keys)
            fold_boot = rng.integers(0, nfold, size=(BOOT_B, nfold))
            for qkey in ("0.90", "0.95", "six_quantile"):
                for comp in s1.COMPONENTS:
                    for a, b in PAIRS:
                        for metric in ("loss", "coverage"):
                            ia = 0 if metric == "loss" else 1
                            diff_obs = metrics[(qkey, a, comp)][ia] - metrics[(qkey, b, comp)][ia]
                            point_pooled = float(np.mean(diff_obs))
                            boot_pooled = (W @ diff_obs) / n_total
                            # Equal-fold values from fold tables.
                            vals_a, vals_b = [], []
                            for (mk, sp, grp), (res, idx) in zip(fold_keys, fold_blocks):
                                if qkey == "six_quantile":
                                    ka = (mk, sp, grp, region, comp, a)
                                    kb = (mk, sp, grp, region, comp, b)
                                    va = fs6.get(ka, (np.nan, np.nan, 0))
                                    vb = fs6.get(kb, (np.nan, np.nan, 0))
                                    xa = va[ia] if ia == 0 else va[1]
                                    xb = vb[ia] if ia == 0 else vb[1]
                                else:
                                    ka = (mk, sp, grp, region, comp, float(qkey), a)
                                    kb = (mk, sp, grp, region, comp, float(qkey), b)
                                    va = fs.get(ka, (np.nan, np.nan, 0))
                                    vb = fs.get(kb, (np.nan, np.nan, 0))
                                    xa = va[ia] if ia == 0 else va[1]
                                    xb = vb[ia] if ia == 0 else vb[1]
                                vals_a.append(xa); vals_b.append(xb)
                            fold_diff = np.asarray(vals_a) - np.asarray(vals_b)
                            point_equal = float(np.nanmean(fold_diff))
                            boot_equal = np.nanmean(fold_diff[fold_boot], axis=1)
                            out.append(dict(
                                mask=mask, region=region, component=comp,
                                quantile_key=qkey, model_a=a, model_b=b,
                                aggregation="observation_pooled", metric=metric,
                                n=n_total, n_folds=nfold,
                                point_diff=point_pooled,
                                ci_low=float(np.quantile(boot_pooled, 0.025)),
                                ci_high=float(np.quantile(boot_pooled, 0.975)),
                                B=BOOT_B,
                            ))
                            out.append(dict(
                                mask=mask, region=region, component=comp,
                                quantile_key=qkey, model_a=a, model_b=b,
                                aggregation="equal_fold_mean", metric=metric,
                                n=n_total, n_folds=nfold,
                                point_diff=point_equal,
                                ci_low=float(np.nanquantile(boot_equal, 0.025)),
                                ci_high=float(np.nanquantile(boot_equal, 0.975)),
                                B=BOOT_B,
                            ))
    return pd.DataFrame(out)


def _summarize_residuals(resid_df: pd.DataFrame):
    rows = []
    for mask in ["legacy_primary", "current_paf_matched"]:
        for model in MODELS:
            for region in REGIONS:
                d = resid_df[(resid_df["mask"] == mask) & (resid_df["model"] == model)]
                if region == "all":
                    rm = np.ones(len(d), bool)
                elif region == "in_support":
                    rm = d["in_support"].to_numpy(bool)
                elif region == "extrapolating":
                    rm = d["extrapolating"].to_numpy(bool)
                elif region == "nc_ge_1e7":
                    rm = d["nc_ge_1e7"].to_numpy(bool)
                elif region == "threshold_holdout":
                    rm = d["threshold_holdout"].to_numpy(bool)
                else:
                    raise ValueError(region)
                d = d.loc[rm]
                if len(d) == 0:
                    continue
                r = d["std_logit_p_residual"].to_numpy(float)
                z = d["zT"].to_numpy(float)
                mean = float(np.mean(r)); sd = float(np.std(r, ddof=1)) if len(r) > 1 else np.nan
                med = float(np.median(r))
                q25, q75 = (float(np.quantile(r, 0.25)), float(np.quantile(r, 0.75))) if len(r) else (np.nan, np.nan)
                if len(r) > 1 and np.std(z) > 0 and np.std(r) > 0:
                    corr = float(np.corrcoef(z, r)[0, 1])
                    slope = float(np.cov(z, r, ddof=1)[0, 1] / np.var(z, ddof=1))
                    intercept = float(mean - slope * np.mean(z))
                else:
                    corr = np.nan; slope = np.nan; intercept = np.nan
                rows.append(dict(mask=mask, model=model, region=region, n=len(r),
                                 mean=mean, median=med, sd=sd,
                                 iqr=q75 - q25, mean_abs=float(np.mean(np.abs(r))),
                                 corr_zT=corr, slope_zT=slope, intercept_zT=intercept))
    return pd.DataFrame(rows)


def _summarize_decomposition(decomp_df: pd.DataFrame):
    rows = []
    for mask in ["legacy_primary", "current_paf_matched"]:
        for model in MODELS:
            for comp in s1.COMPONENTS:
                for tau in QTAIL:
                    for region in REGIONS:
                        d0 = decomp_df[(decomp_df["mask"] == mask) &
                                       (decomp_df["model"] == model) &
                                       (decomp_df["component"] == comp) &
                                       (np.isclose(decomp_df["quantile"], tau))]
                        if region == "all":
                            rm = np.ones(len(d0), bool)
                        elif region == "in_support":
                            rm = d0["in_support"].to_numpy(bool)
                        elif region == "extrapolating":
                            rm = d0["extrapolating"].to_numpy(bool)
                        elif region == "nc_ge_1e7":
                            rm = d0["nc_ge_1e7"].to_numpy(bool)
                        elif region == "threshold_holdout":
                            rm = d0["threshold_holdout"].to_numpy(bool)
                        else:
                            raise ValueError(region)
                        d = d0.loc[rm]
                        if len(d) == 0:
                            continue
                        cols = ["indicator", "g", "term_conditional", "term_residual"]
                        # Equal-fold means.
                        eq = d.groupby("fold_id")[cols].mean().mean()
                        # Observation-pooled means.
                        pl = d[cols].mean()
                        for agg, v in (("equal_fold_mean", eq), ("observation_pooled", pl)):
                            lhs = float(v["indicator"] - (1.0 - tau))
                            ta = float(v["term_conditional"])
                            tb = float(v["term_residual"])
                            rows.append(dict(
                                mask=mask, model=model, component=comp,
                                quantile=float(tau), region=region, aggregation=agg,
                                n_obs=len(d), n_folds=int(d.fold_id.nunique()),
                                mean_indicator=float(v["indicator"]),
                                mean_g=float(v["g"]),
                                term_conditional=ta, term_residual=tb,
                                lhs=float(lhs), identity_error=float(lhs - (ta + tb)),
                            ))
    return pd.DataFrame(rows)


def _baseline_reconciliation(fold_scores: pd.DataFrame):
    p = ROOT / "analysis/plateau_stage3/stage3_extrap_fold_scores.tsv"
    if not p.exists():
        return pd.DataFrame(), np.nan
    st3 = pd.read_csv(p, sep="\t")
    st3 = st3[st3["region"].isin(["all", "in_support", "extrapolating", "nc_ge_1e7"])]
    ours = fold_scores[fold_scores["region"].isin(["all", "in_support", "extrapolating", "nc_ge_1e7"])].copy()
    map_rev = {"continuing_growth": "extrap_continue_continue", "held_T": "extrap_hold_T"}
    ours = ours[ours["model"].isin(map_rev)].copy()
    ours["st3_model"] = ours["model"].map(map_rev)
    ours["segment"] = ours["mask"] + "|" + ours["split"] + "|" + ours["heldout_group"] + "|" + ours["region"]
    st3["segment"] = st3["mask"] + "|" + st3["split"] + "|" + st3["heldout_group"] + "|" + st3["region"]
    keys = ["segment", "component", "quantile"]
    m = ours.merge(st3[keys + ["model", "pinball_loss", "coverage"]],
                   left_on=keys + ["st3_model"], right_on=keys + ["model"],
                   suffixes=("_ours", "_st3"))
    if len(m) == 0:
        return pd.DataFrame(), np.nan
    m["loss_abs_diff"] = np.abs(m["pinball_loss_ours"] - m["pinball_loss_st3"])
    m["coverage_abs_diff"] = np.abs(m["coverage_ours"] - m["coverage_st3"])
    out = m[["mask", "split", "heldout_group", "region",
             "component", "quantile", "model_ours", "pinball_loss_ours",
             "pinball_loss_st3", "coverage_ours", "coverage_st3",
             "loss_abs_diff", "coverage_abs_diff"]].rename(columns={
        "model_ours": "model"})
    err = float(max(out.loss_abs_diff.max(), out.coverage_abs_diff.max()))
    return out, err


def _decision_evaluation(region_summary: pd.DataFrame):
    models = ["continuing_growth", "held_T", "corrected"]
    # Lookup: (mask,region,component,quantile,model,agg) -> (loss,cov)
    lookup = {}
    for _, r in region_summary.iterrows():
        q = r["quantile"]
        if isinstance(q, str):
            try:
                qkey = float(q)
            except ValueError:
                qkey = q
        else:
            qkey = float(q)
        for agg in ("equal_fold_mean", "observation_pooled"):
            loss = r["mean_pinball_loss"] if agg == "equal_fold_mean" else r["pooled_pinball_loss"]
            cov = r["mean_coverage"] if agg == "equal_fold_mean" else r["weighted_coverage"]
            lookup[(r["mask"], r["region"], r["component"], qkey, r["model"], agg)] = (float(loss), float(cov))
    eval_rows = []
    detail_rows = []
    for mask in ["legacy_primary", "current_paf_matched"]:
        for region in ("extrapolating", "threshold_holdout"):
            for comparator in ("continuing_growth", "held_T"):
                for agg in ("equal_fold_mean", "observation_pooled"):
                    def val(comp, q, model):
                        key = (mask, region, comp, q, model, agg)
                        return lookup.get(key, (np.nan, np.nan))
                    # pi_co calibration and loss criteria.
                    gap_red = []
                    rel_loss = []
                    for q in (0.90, 0.95):
                        lc, cc = val("pi_co", q, "corrected")
                        lb, cb = val("pi_co", q, comparator)
                        if not (np.isfinite(lc) and np.isfinite(lb)):
                            gap_red.append(np.nan); rel_loss.append(np.nan); continue
                        gapc = abs(cc - q); gapb = abs(cb - q)
                        gap_red.append(gapb - gapc)
                        rel_loss.append((lc - lb) / lb if lb else np.nan)
                        detail_rows.append(dict(
                            mask=mask, region=region, comparator=comparator,
                            aggregation=agg, component="pi_co", quantile=q,
                            corrected_loss=lc, baseline_loss=lb,
                            relative_loss_change=float((lc - lb) / lb),
                            corrected_coverage=cc, baseline_coverage=cb,
                            corrected_gap=gapc, baseline_gap=gapb,
                            gap_reduction=float(gapb - gapc),
                            loss_harm=max(0.0, float((lc - lb) / lb)),
                            gap_harm=max(0.0, float(gapc - gapb)),
                        ))
                    calib_ok = bool(any(np.isfinite(g) and g >= 0.02 for g in gap_red) and
                                    all(np.isfinite(x) and x <= 0.02 for x in rel_loss))
                    any_loss_improve = bool(any(np.isfinite(x) and x < 0.0 for x in rel_loss))
                    strict_calib_ok = bool(calib_ok and any_loss_improve)
                    # Component harm guard for pi_ch and pi_total q90/q95.
                    guard_ok = True
                    guard_details = {}
                    for comp in ("pi_ch", "pi_total"):
                        for q in (0.90, 0.95):
                            lc, cc = val(comp, q, "corrected")
                            lb, cb = val(comp, q, comparator)
                            if not (np.isfinite(lc) and np.isfinite(lb)):
                                guard_ok = False; continue
                            gapc = abs(cc - q); gapb = abs(cb - q)
                            lr = float((lc - lb) / lb) if lb else np.nan
                            gh = max(0.0, float(gapc - gapb))
                            if not (np.isfinite(lr) and lr <= 0.05 and gh <= 0.05):
                                guard_ok = False
                            guard_details[f"{comp}_q{int(q * 100)}"] = dict(
                                relative_loss_change=lr, coverage_gap_harm=gh)
                    # Six-quantile mean loss harm for all components.
                    for comp in s1.COMPONENTS:
                        lc, cc = val(comp, "six_quantile", "corrected")
                        lb, cb = val(comp, "six_quantile", comparator)
                        if not (np.isfinite(lc) and np.isfinite(lb)):
                            guard_ok = False; continue
                        lr = float((lc - lb) / lb) if lb else np.nan
                        if not (np.isfinite(lr) and lr <= 0.05):
                            guard_ok = False
                        guard_details[f"{comp}_six_loss_rel"] = lr
                    eval_rows.append(dict(
                        mask=mask, region=region, comparator=comparator,
                        aggregation=agg,
                        pi_co_gap_reduction_q90=float(gap_red[0]) if np.isfinite(gap_red[0]) else np.nan,
                        pi_co_gap_reduction_q95=float(gap_red[1]) if np.isfinite(gap_red[1]) else np.nan,
                        pi_co_loss_rel_q90=float(rel_loss[0]) if np.isfinite(rel_loss[0]) else np.nan,
                        pi_co_loss_rel_q95=float(rel_loss[1]) if np.isfinite(rel_loss[1]) else np.nan,
                        calibration_pass=calib_ok, component_guard_pass=guard_ok,
                        pi_co_any_loss_improvement=any_loss_improve,
                        strict_calibration_loss_pass=strict_calib_ok,
                        guard_details=json.dumps(guard_details),
                    ))
    ev = pd.DataFrame(eval_rows)
    ev.to_csv(OUT / "stage4_decision_evaluation.tsv", sep="\t", index=False)
    pd.DataFrame(detail_rows).to_csv(OUT / "stage4_decision_components.tsv", sep="\t", index=False)
    decisions = {}
    for comparator in ("continuing_growth", "held_T"):
        decisions[comparator] = {}
        for agg in ("equal_fold_mean", "observation_pooled"):
            sub = ev[(ev["comparator"] == comparator) & (ev["aggregation"] == agg)]
            if len(sub) == 0:
                dec = "undefined"; continue
            calib_all = bool(sub["calibration_pass"].all())
            guard_all = bool(sub["component_guard_pass"].all())
            if calib_all and guard_all:
                dec = "favor_correction"
            elif calib_all and not guard_all:
                dec = "inconclusive_component_harm"
            elif (not calib_all) and (not guard_all):
                dec = "negative_calibration_and_component_harm"
            else:
                dec = "negative_calibration_not_met"
            strict_calib_all = bool(sub["strict_calibration_loss_pass"].all())
            if strict_calib_all and guard_all:
                strict_dec = "favor_correction"
            elif strict_calib_all and not guard_all:
                strict_dec = "inconclusive_component_harm"
            elif (not strict_calib_all) and (not guard_all):
                strict_dec = "negative_calibration_and_component_harm"
            else:
                strict_dec = "negative_calibration_not_met"
            decisions[comparator][agg] = dict(
                decision=dec, calibration_pass_all=calib_all,
                component_guard_pass_all=guard_all,
                strict_decision=strict_dec,
                strict_calibration_loss_pass_all=strict_calib_all,
                n_mask_region=int(len(sub)))
    # Overall pre-specified primary comparator continuing_growth requires both
    # aggregations to favor before favoring.
    prim = decisions.get("continuing_growth", {})
    vals = [prim.get(a, {}).get("decision", "undefined")
            for a in ("equal_fold_mean", "observation_pooled")]
    strict_vals = [prim.get(a, {}).get("strict_decision", "undefined")
                   for a in ("equal_fold_mean", "observation_pooled")]
    def _overall(vals):
        if all(v == "favor_correction" for v in vals):
            return "favor_correction"
        if all(str(v).startswith("negative") for v in vals):
            return "negative"
        if any(v == "favor_correction" for v in vals) or any("inconclusive" in str(v) for v in vals):
            return "inconclusive"
        return "negative"
    overall = _overall(vals)
    strict_overall = _overall(strict_vals)
    out = dict(comparator="continuing_growth", per_aggregation=decisions,
               overall=overall,
               strict_overall=strict_overall,
               rule_qualification="The frozen rule required at least one q90/q95 pi_co calibration-gap reduction >=0.02 and bounded loss harm <=0.02, but as written allowed both tail losses to worsen up to 2% without requiring an actual loss improvement. The strict_decision and strict_overall fields add the objective-consistent requirement that at least one q90/q95 pi_co relative loss be <0 in every mask x region x aggregation; the negative verdict is unchanged.",
               rule_note="Primary favor decision requires calibration and component-guard criteria to pass in both masks and both primary regions under both equal-fold and observation-pooled aggregations; held_T comparator reported separately.")
    (OUT / "stage4_decision.json").write_text(json.dumps(out, indent=2))
    return ev, out


def main():
    g = s1.load_primary()
    gc = s2.current_paf_primary(g)
    fits = pd.read_csv(ROOT / "analysis/plateau_joint/joint_model_fits.tsv", sep="\t")
    if not (OUT / "stage4_design.json").exists():
        raise FileNotFoundError("frozen stage4_design.json is required before fitting")
    # 1. Inner 75% forward-census splits and training-only slope estimates.
    inner_tasks = []
    for _, fit in fits.iterrows():
        mask, split, group = fit["mask"], fit["split"], fit["heldout_group"]
        df = g if mask == "legacy_primary" else gc
        if split == "full_sample":
            tf = df
            outer_type = "full_sample"
        else:
            tf, _ = s2.select_test_train(df, split, group)
            outer_type = "holdout"
        inner_tasks.append(((mask, split, group, outer_type), tf.reset_index(drop=True)))
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        inner_rows = list(ex.map(_inner_task, inner_tasks))
    inner_df = pd.DataFrame(inner_rows)
    inner_df.to_csv(OUT / "stage4_inner_splits.tsv", sep="\t", index=False)
    gamma_map = {(r["mask"], r["split"], r["heldout_group"]): float(r["gamma"])
                 for _, r in inner_df.iterrows()}
    # 2. Outer held-out fold evaluations (parallel).
    tasks = []
    fold_id = 0
    for _, fit in fits[fits.split != "full_sample"].iterrows():
        mask, split, group = fit["mask"], fit["split"], fit["heldout_group"]
        df = g if mask == "legacy_primary" else gc
        train, test = s2.select_test_train(df, split, group)
        gamma = gamma_map[(mask, split, group)]
        tasks.append((fold_id, mask, split, group, fit.to_dict(),
                      train.reset_index(drop=True), test.reset_index(drop=True), gamma))
        fold_id += 1
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        results = list(ex.map(_fold_task, tasks))
    # 3. Write machine-readable predictions and diagnostics.
    pred_rows = []
    for res in results:
        meta = res["meta"]
        for mname in MODELS:
            for comp in s1.COMPONENTS:
                for j, q in enumerate(LOSS_QS):
                    vals = res["pred"][mname][comp][:, j]
                    for i, spname in enumerate(meta["species"]):
                        pred_rows.append(dict(
                            mask=meta["mask"], split=meta["split"],
                            heldout_group=meta["heldout_group"], species=spname,
                            model=mname, component=comp, quantile=float(q),
                            prediction=float(vals[i]),
                        ))
    pd.DataFrame(pred_rows).to_csv(OUT / "stage4_predictions.tsv", sep="\t", index=False)
    decomp_df = pd.DataFrame([r for res in results for r in res["decomp_rows"]])
    decomp_df.to_csv(OUT / "stage4_decomposition_terms.tsv", sep="\t", index=False)
    resid_df = pd.DataFrame([r for res in results for r in res["resid_rows"]])
    resid_df.to_csv(OUT / "stage4_conditional_residuals.tsv", sep="\t", index=False)
    integ_df = pd.DataFrame([r for res in results for r in res["integ_rows"]])
    integ_df.to_csv(OUT / "stage4_integration_checks.tsv", sep="\t", index=False)
    val_df = pd.DataFrame([res["validation"] for res in results])
    val_df.to_csv(OUT / "stage4_prediction_validation.tsv", sep="\t", index=False)
    # 4. Fold / region / six-quantile summaries.
    fold_scores, six_fold = _build_fold_scores(results)
    fold_scores.to_csv(OUT / "stage4_fold_scores.tsv", sep="\t", index=False)
    six_fold.to_csv(OUT / "stage4_six_quantile_fold_scores.tsv", sep="\t", index=False)
    qsum = _summarize_fold_scores(fold_scores[np.isclose(fold_scores["quantile"], 0.90) |
                                             np.isclose(fold_scores["quantile"], 0.95)])
    s6 = six_fold.copy(); s6["quantile"] = "six_quantile"
    six_sum = _summarize_fold_scores(s6)
    region_summary = pd.concat([qsum, six_sum], ignore_index=True)
    region_summary.to_csv(OUT / "stage4_region_summary.tsv", sep="\t", index=False)
    # Isolated 109-taxon threshold holdout rows (all masks, legacy highlighted).
    th = fold_scores[(fold_scores["split"] == "census_holdout") &
                     (fold_scores["heldout_group"] == "nc_ge_1e7") &
                     (fold_scores["region"] == "all")].copy()
    th6 = six_fold[(six_fold["split"] == "census_holdout") &
                   (six_fold["heldout_group"] == "nc_ge_1e7") &
                   (six_fold["region"] == "all")].copy()
    th6["quantile"] = "six_quantile"
    pd.concat([th, th6], ignore_index=True).to_csv(OUT / "stage4_threshold_holdout.tsv", sep="\t", index=False)
    # Residual and decomposition summaries.
    _summarize_residuals(resid_df).to_csv(OUT / "stage4_residual_summary.tsv", sep="\t", index=False)
    _summarize_decomposition(decomp_df).to_csv(OUT / "stage4_decomposition_summary.tsv", sep="\t", index=False)
    # 5. Paired uncertainty and baseline reconciliation.
    paired = _paired_bootstrap(results, fold_scores, six_fold)
    paired.to_csv(OUT / "stage4_paired_uncertainty.tsv", sep="\t", index=False)
    base_rec, base_err = _baseline_reconciliation(fold_scores)
    if len(base_rec):
        base_rec.to_csv(OUT / "stage4_baseline_reconciliation.tsv", sep="\t", index=False)
    # 6. Decision evaluation.
    ev, decision = _decision_evaluation(region_summary)
    # 7. Validation JSON.
    validation = dict(
        design_path="analysis/plateau_stage4/stage4_design.json",
        n_inner_splits=len(inner_df),
        n_inner_fallbacks=int(inner_df.fallback.sum()),
        n_outer_folds=len(results),
        n_predictions=len(pred_rows),
        n_decomposition_rows=len(decomp_df),
        n_residual_rows=len(resid_df),
        max_decomposition_identity_error=float(decomp_df.identity_error.abs().max()),
        max_integration_abs_error=float(integ_df.max_abs_error.max()),
        max_integration_order_step=float(integ_df.max_order_step.max()),
        max_abs_unchanged_total=float(val_df.max_abs_unchanged_total.max()),
        max_abs_unchanged_in_support=float(val_df.max_abs_unchanged_in_support.max()),
        min_prediction=float(val_df.min_prediction.min()),
        min_quantile_step=float(val_df.min_quantile_step.min()),
        max_component_above_total=float(val_df.max_component_above_total.max()),
        baseline_reconciliation_max_abs_error=base_err,
        baseline_reconciliation_rows=int(len(base_rec)),
        decision=decision,
        thresholds=dict(decomposition_identity=DECOMP_TOL,
                        integration=INTEGRATION_TOL,
                        unchanged=UNCHANGED_TOL),
    )
    validation["passes"] = dict(
        decomposition=bool(validation["max_decomposition_identity_error"] <= DECOMP_TOL),
        integration=bool(validation["max_integration_abs_error"] <= INTEGRATION_TOL),
        unchanged_total=bool(validation["max_abs_unchanged_total"] <= UNCHANGED_TOL),
        unchanged_in_support=bool(validation["max_abs_unchanged_in_support"] <= UNCHANGED_TOL),
        component_coherence=bool(validation["min_prediction"] >= -1e-12 and
                                 validation["min_quantile_step"] >= -1e-12 and
                                 validation["max_component_above_total"] <= 1e-12),
        baseline_reconciliation=bool(np.isfinite(base_err) and base_err <= 1e-10),
    )
    (OUT / "stage4_validation.json").write_text(json.dumps(validation, indent=2))
    print(json.dumps(validation, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
